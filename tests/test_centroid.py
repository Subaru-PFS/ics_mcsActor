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

    def testPeak(self):
        """The peak is the highest pixel of the spot."""
        positions = gridPositions(seed=14)
        image = np.zeros(SHAPE, dtype='<i4')
        addSpots(image, positions)
        spots = find(image)
        cols, rows = np.rint(spots['x']).astype(int), np.rint(spots['y']).astype(int)

        np.testing.assert_array_equal(spots['peak'],
                                      [image[j - 3:j + 4, i - 3:i + 4].max() for i, j in zip(cols, rows)])


if __name__ == '__main__':
    unittest.main()
