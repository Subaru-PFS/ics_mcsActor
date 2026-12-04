"""The windowed centroid of synthetic frames: positions, moments, peaks, and the merge of its subimages."""
import unittest

import numpy as np

import mcsActor.windowedCentroid.centroid as centroid

SHAPE = (1400, 2000)


def addSpots(image, positions, *, amplitude=5000.0, sigma=2.0, lobe=0.0, lobeOffset=-4.0):
    """Add Gaussian spots to an image, in place, each with an optional second Gaussian displaced along y.

    Parameters
    ----------
    positions : `numpy.ndarray`, shape (n, 2)
        x, y of the spots; a pixel is centred on its indices.
    lobe : `float`
        Amplitude of the second Gaussian, as a fraction of the first.
    lobeOffset : `float`
        Its displacement along y (pix).
    """
    half = 20
    for x, y in positions:
        i0, j0 = int(round(x)), int(round(y))
        rows, cols = np.mgrid[j0 - half:j0 + half + 1, i0 - half:i0 + half + 1]
        spot = np.exp(-((cols - x) ** 2 + (rows - y) ** 2) / (2 * sigma ** 2))
        spot += lobe * np.exp(-((cols - x) ** 2 + (rows - y - lobeOffset) ** 2) / (2 * sigma ** 2))
        image[j0 - half:j0 + half + 1, i0 - half:i0 + half + 1] += np.rint(amplitude * spot).astype(image.dtype)


def gridPositions(seed, *, jitterX=0.5):
    """Spot positions at random sub-pixel offsets, some of them on the seams between the centroid's subimages.

    The spots are at least 45 pixels apart, and every subimage holds several of them, as in a frame of
    the camera.
    """
    rng = np.random.default_rng(seed=seed)
    xs, ys = np.meshgrid(np.arange(60, 1950, step=120), np.arange(60, 1350, step=100))
    grid = np.column_stack([xs.ravel(), ys.ravel()]).astype(float)
    seams = np.array([(500, 310), (1000, 610), (1500, 910), (440, 350), (960, 700), (1560, 1050), (498, 352),
                      (1003, 698), (1502, 1048)], dtype=float)
    apart = np.hypot(grid[:, None, 0] - seams[None, :, 0], grid[:, None, 1] - seams[None, :, 1]).min(axis=1) > 45
    positions = np.vstack([grid[apart], seams])
    return positions + np.column_stack([rng.uniform(low=-jitterX, high=jitterX, size=len(positions)),
                                        rng.uniform(low=-0.5, high=0.5, size=len(positions))])


def matched(spots, positions):
    """Rows of spots nearest to each position, and their distance (pix)."""
    distance = np.hypot(spots['x'][None, :] - positions[:, 0][:, None], spots['y'][None, :] - positions[:, 1][:, None])
    nearest = distance.argmin(axis=1)
    return spots[nearest], distance[np.arange(len(positions)), nearest]


def find(image, *, threshold=50, maxIt=20, **kwargs):
    """centroid_only with the parameters of the actor."""
    return centroid.centroid_only(image, 4, 9, threshold, threshold, 14, 14, 10, maxIt, 0, **kwargs)


def windowedStep(image, x, y, *, box=14, fwhmx=4.0, fwhmy=9.0):
    """Displacement one more iteration of the windowed centroid would apply at (x, y)."""
    rows, cols = np.mgrid[:image.shape[0], :image.shape[1]]
    radius2 = (cols - x) ** 2 + (rows - y) ** 2
    inside = radius2 < box ** 2
    values, radius2 = image[inside].astype(float), radius2[inside]
    weightX = np.exp(-radius2 / (2 * (fwhmx / np.sqrt(8 * np.log(2))) ** 2))
    weightY = np.exp(-radius2 / (2 * (fwhmy / np.sqrt(8 * np.log(2))) ** 2))
    return (2 * np.sum(weightX * values * (cols[inside] - x)) / np.sum(weightX * values),
            2 * np.sum(weightY * values * (rows[inside] - y)) / np.sum(weightY * values))


class CentroidTestCase(unittest.TestCase):

    def testPositions(self):
        """Every spot is found once, at its position, seams between subimages included."""
        positions = gridPositions(seed=1)
        image = np.zeros(SHAPE, dtype='<i4')
        addSpots(image, positions)
        spots = find(image)
        found, distance = matched(spots, positions)

        self.assertEqual(len(spots), len(positions))
        self.assertLess(distance.max(), 0.01)

    def testMoments(self):
        """A spot stretched along y has the larger second moment there, and no cross moment."""
        image = np.zeros(SHAPE, dtype='<i4')
        addSpots(image, gridPositions(seed=10), lobe=0.6, lobeOffset=-3.0)
        spots = find(image)

        np.testing.assert_allclose(spots['x2'], 2.0 ** 2, rtol=0.1)
        self.assertTrue(np.all(spots['y2'] > 1.4 * spots['x2']))
        self.assertLess(np.abs(spots['xy']).max(), 0.1)

    def testFluxIsApertureSum(self):
        """The flux is the sum of the image within the aperture of each centroid."""
        positions = gridPositions(seed=2)
        image = np.zeros(SHAPE, dtype='<i4')
        addSpots(image, positions)
        spots = find(image, aperture=10.0)

        np.testing.assert_array_equal(spots['flux'], centroid.apertureFlux(image, spots['x'], spots['y'], 10.0))
        np.testing.assert_allclose(spots['flux'], 2 * np.pi * 2.0 ** 2 * 5000.0, rtol=2e-3)
        small = find(image, aperture=2.5)
        np.testing.assert_array_equal(small['flux'], centroid.apertureFlux(image, small['x'], small['y'], 2.5))

    def testNoFluxWithoutAperture(self):
        """No aperture, no flux."""
        image = np.zeros(SHAPE, dtype='<i4')
        addSpots(image, gridPositions(seed=3))

        self.assertTrue(np.all(np.isnan(find(image)['flux'])))
        self.assertTrue(np.all(np.isnan(find(image, aperture=0.0)['flux'])))

    def testBothAxesConverge(self):
        """A spot symmetric in x and lopsided in y is iterated until y has settled too."""
        positions = gridPositions(seed=9, jitterX=0.0)
        image = np.zeros(SHAPE, dtype='<i4')
        addSpots(image, positions, lobe=0.3)
        spots = find(image)
        self.assertEqual(len(spots), len(positions))

        for spot in spots:
            stamp = image[int(spot['y']) - 40:int(spot['y']) + 41, int(spot['x']) - 40:int(spot['x']) + 41]
            dx, dy = windowedStep(stamp, spot['x'] - (int(spot['x']) - 40), spot['y'] - (int(spot['y']) - 40))

            self.assertLess(abs(dx), 2e-4)
            self.assertLess(abs(dy), 2e-4)

    def testIterationLimitNotReached(self):
        """Spots two pixels wide settle within the 20 iterations of the actor."""
        positions = gridPositions(seed=4)
        image = np.zeros(SHAPE, dtype='<i4')
        addSpots(image, positions, lobe=0.3)
        short, long = find(image, maxIt=20), find(image, maxIt=200)

        np.testing.assert_allclose(short['x'], long['x'], atol=1e-9)
        np.testing.assert_allclose(short['y'], long['y'], atol=1e-9)

    def testPeak(self):
        """The peak is the highest pixel of the spot."""
        positions = gridPositions(seed=14)
        image = np.zeros(SHAPE, dtype='<i4')
        addSpots(image, positions)
        spots = find(image)
        cols, rows = np.rint(spots['x']).astype(int), np.rint(spots['y']).astype(int)

        np.testing.assert_array_equal(spots['peak'],
                                      [image[j - 3:j + 4, i - 3:i + 4].max() for i, j in zip(cols, rows)])

    def testNoIteration(self):
        """Without iterations, a spot stays where its region puts it."""
        image = np.zeros(SHAPE, dtype='<i4')
        positions = gridPositions(seed=12)
        addSpots(image, positions)
        spots = find(image, maxIt=0)

        self.assertEqual(len(spots), len(positions))
        found, distance = matched(spots, positions)
        self.assertLess(distance.max(), 0.5)


class MergeTestCase(unittest.TestCase):
    """The spots of the 16 subimages joined into those of the frame."""

    def testBrighterOfAPairIsKept(self):
        """Of two spots closer than boxFind + 1 pixels, the one with the higher peak is kept, whichever is higher in
        y."""
        for faintBelow in (True, False):
            image = np.zeros((400, 400), dtype='<i4')
            bright, faint = (200.0, 200.0), (200.0, 189.0 if faintBelow else 211.0)
            addSpots(image, np.array([bright]), amplitude=8000.0, sigma=1.5)
            addSpots(image, np.array([faint]), amplitude=2000.0, sigma=1.5)
            spots = find(image, threshold=200)

            self.assertEqual(len(spots), 1)
            self.assertEqual(spots['peak'][0], 8000)
            self.assertLess(np.hypot(spots['x'][0] - bright[0], spots['y'][0] - bright[1]), 1.0)

    def testSeparatePairs(self):
        """Of two separate spots closer than boxFind + 1 pixels the one with the higher peak is kept, on either side;
        from boxFind + 1 pixels both are."""
        for separation, kept in ((12.0, 1), (14.9, 1), (15.5, 2)):
            for sign in (-1, 1):
                image = np.zeros((400, 400), dtype='<i4')
                bright, faint = np.array([(200.0, 200.0)]), np.array([(200.0, 200.0 + sign * separation)])
                addSpots(image, bright, amplitude=8000.0, sigma=1.3)
                addSpots(image, faint, amplitude=2000.0, sigma=1.3)
                spots = find(image, threshold=500)

                self.assertEqual(len(spots), kept)
                found, distance = matched(spots, bright)
                self.assertGreater(found['peak'][0], 4000)
                self.assertLess(distance[0], 1.0)
                if kept == 2:
                    found, distance = matched(spots, faint)
                    self.assertLess(found['peak'][0], 4000)
                    self.assertLess(distance[0], 1.0)

    def testChainOfSpots(self):
        """Of three spots 12 pixels apart, the brightest at one end, both ends are kept."""
        image = np.zeros((400, 400), dtype='<i4')
        positions = np.array([(200.0, 188.0), (200.0, 200.0), (200.0, 212.0)])
        for position, amplitude in zip(positions, (8000.0, 4000.0, 2000.0)):
            addSpots(image, position[None, :], amplitude=amplitude, sigma=1.3)
        spots = find(image, threshold=500)

        self.assertEqual(len(spots), 2)
        found, distance = matched(spots, positions[[0, 2]])
        np.testing.assert_array_equal(found['peak'], [8000, 2000])
        self.assertLess(distance.max(), 1.0)

    def testFewSpotsInOneSubimage(self):
        """One, two or three spots, all in the first subimage or all in the last, are each found where they are."""
        for corner in ((150.0, 120.0), (1700.0, 1200.0)):
            for n in (1, 2, 3):
                positions = np.array([(corner[0] + 60 * k + 0.3, corner[1] + 40 * k - 0.2) for k in range(n)])
                image = np.zeros(SHAPE, dtype='<i4')
                addSpots(image, positions)
                spots = find(image)

                self.assertEqual(len(spots), n)
                found, distance = matched(spots, positions)
                self.assertLess(distance.max(), 0.05)

    def testSmallFrame(self):
        """A frame smaller than the overlaps of the subimages is measured whole."""
        image = np.zeros((200, 200), dtype='<i4')
        addSpots(image, np.array([(100.2, 99.7)]))
        spots = find(image)

        self.assertEqual(len(spots), 1)
        self.assertLess(np.hypot(spots['x'][0] - 100.2, spots['y'][0] - 99.7), 0.05)

    def testOrderOfTheSubimages(self):
        """Spots come out subimage by subimage, from the first to the last, whatever their peaks."""
        positions = gridPositions(seed=11)
        image = np.zeros(SHAPE, dtype='<i4')
        rng = np.random.default_rng(seed=11)
        for position in positions:
            addSpots(image, position[None, :], amplitude=rng.uniform(low=1000, high=9000))
        spots = find(image)

        self.assertEqual(len(spots), len(positions))
        self.assertTrue(spots['x'][0] < SHAPE[1] / 4 and spots['y'][0] < SHAPE[0] / 4)
        self.assertTrue(spots['x'][-1] > 3 * SHAPE[1] / 4 and spots['y'][-1] > 3 * SHAPE[0] / 4)
        self.assertFalse(np.all(np.diff(spots['peak']) <= 0))

    def testNoBackgroundColumn(self):
        """The back field of the centroid is not measured."""
        image = np.zeros(SHAPE, dtype='<i4')
        addSpots(image, gridPositions(seed=13))

        self.assertTrue(np.all(np.isnan(find(image)['back'])))

    def testApertureByKeyword(self):
        """The aperture cannot be given in place of another argument."""
        image = np.zeros((200, 200), dtype='<i4')
        with self.assertRaises(TypeError):
            centroid.centroid_only(image, 4, 9, 50, 50, 14, 14, 10, 20, 0, 10.0)


if __name__ == '__main__':
    unittest.main()
