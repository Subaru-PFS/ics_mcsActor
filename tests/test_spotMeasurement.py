"""Background, thresholds, peaks and fluxes of the spots of synthetic frames."""
import unittest

import numpy as np

import mcsActor.mcsRoutines.spotMeasurement as spotMeasurement
import mcsActor.windowedCentroid.centroid as centroid
import backgroundReference as reference
from test_centroid import SHAPE, addSpots, gridPositions

CENT_PARMS = dict(fwhmx=4, fwhmy=9, boxFind=14, boxCent=14, nmin=10, maxIt=20, findSigma=25, findSigmaBckSub=20,
                  centSigma=30, aperture=10)


class FluxErrorTestCase(unittest.TestCase):

    def testBackgroundAndPhotonNoise(self):
        """Pixel noise over the aperture area and photon noise of the flux add in quadrature."""
        error = spotMeasurement.fluxError(np.array([0.0, 22400.0]), 5.0, 10.0, 2.24)

        np.testing.assert_allclose(error, [np.sqrt(np.pi * 100 * 25), np.sqrt(np.pi * 100 * 25 + 10000)])

    def testNegativeAndMissingFlux(self):
        """A negative flux has no photon noise; no flux, no error."""
        error = spotMeasurement.fluxError(np.array([-500.0, np.nan]), 5.0, 10.0, 2.24)

        self.assertAlmostEqual(error[0], np.sqrt(np.pi * 100 * 25))
        self.assertTrue(np.isnan(error[1]))


class RawPeakTestCase(unittest.TestCase):

    def testHighestPixelNearThePosition(self):
        """The peak is the highest pixel within PEAK_REACH of the position, along each axis, and no further; off
        the image there is none."""
        image = np.arange(40 * 60, dtype='<u2').reshape(40, 60) % 97
        image[20, 30], image[24, 30], image[10, 14], image[0, 0] = 5000, 9000, 7000, 65535
        x = np.array([30.2, 29.6, 13.0, 2.4, np.nan, 50.0, -50.0, 1e6, 1e300, 30.0])
        y = np.array([20.4, 21.4, 12.6, 3.0, 20.0, np.inf, 20.0, 20.0, 20.0, 39.6])
        peak = spotMeasurement.rawPeak(image, x, y)

        np.testing.assert_array_equal(peak[:4], [5000, 9000, 7000, 65535])
        self.assertTrue(np.all(np.isnan(peak[4:])))

    def testNoPosition(self):
        """No position, no peak."""
        self.assertEqual(spotMeasurement.rawPeak(np.zeros((40, 60)), np.zeros(0), np.zeros(0)).shape, (0,))


class SpotArrayTestCase(unittest.TestCase):

    def testColumns(self):
        """One row per spot, in the order of SPOT_COLUMNS, numbered from 1."""
        dtype = [(name, '<f8') for name in ('x', 'y', 'x2', 'y2', 'peak', 'xy', 'back', 'flux')]
        spots = np.array([(1., 2., 3., 4., 5., 6., 7., 8.), (11., 12., 13., 14., 15., 16., 17., 18.)], dtype=dtype)
        points = spotMeasurement.spotArray(spots, 1795.0, np.array([100., 200.]), np.array([0.5, 0.6]))

        self.assertEqual(len(spotMeasurement.SPOT_COLUMNS), points.shape[1])
        np.testing.assert_array_equal(points, [[1, 1., 2., 3., 4., 6., 1795., 100., 8., 0.5],
                                               [2, 11., 12., 13., 14., 16., 1795., 200., 18., 0.6]])

    def testNoSpot(self):
        """No spot gives an array of no row."""
        dtype = [(name, '<f8') for name in ('x', 'y', 'x2', 'y2', 'peak', 'xy', 'back', 'flux')]
        points = spotMeasurement.spotArray(np.zeros(0, dtype=dtype), 1795.0, np.zeros(0), np.zeros(0))

        self.assertEqual(points.shape, (0, 10))


class MeasureSpotsTestCase(unittest.TestCase):

    LEVEL, NOISE, AMPLITUDE, SIGMA = 1795, 5.0, 4000.0, 2.0

    def cameraFrame(self, positions, seed):
        """uint16 frame: a level per column, every eighth one lower and noisier, pixel noise, and the spots."""
        rng = np.random.default_rng(seed=seed)
        columns = self.LEVEL + rng.integers(-6, high=7, size=SHAPE[1])
        columns[::8] -= 8
        columns[::5] += 40
        noise = rng.normal(loc=0, scale=self.NOISE, size=SHAPE)
        noise[:, ::8] *= 3
        image = np.rint(columns + noise).astype('<i4')
        addSpots(image, positions, amplitude=self.AMPLITUDE, sigma=self.SIGMA)
        return image.astype('<u2')

    def testFrame(self):
        """Background, noise, thresholds, positions, peaks and fluxes of a frame like the camera's."""
        positions = gridPositions(seed=5)
        image = self.cameraFrame(positions, seed=5)
        original = image.copy()
        points, levels = spotMeasurement.measureSpots(image, CENT_PARMS)
        column = {name: points[:, k] for k, name in enumerate(spotMeasurement.SPOT_COLUMNS)}

        np.testing.assert_array_equal(image, original)
        self.assertEqual(image.dtype, original.dtype)

        expectedNoise = np.sqrt((7 * self.NOISE ** 2 + (3 * self.NOISE) ** 2) / 8)
        self.assertEqual(levels['background'], np.median(reference.subtracted(image)[1]))
        self.assertAlmostEqual(levels['noise'], expectedNoise, delta=0.1 * expectedNoise)
        self.assertEqual(levels['findThresh'], 20 * levels['noise'])
        self.assertEqual(levels['centThresh'], 30 * levels['noise'])

        self.assertEqual(len(points), len(positions))
        np.testing.assert_array_equal(column['spotId'], np.arange(len(positions)) + 1)
        distance = np.hypot(column['x'][None, :] - positions[:, 0][:, None],
                            column['y'][None, :] - positions[:, 1][:, None]).min(axis=1)
        self.assertLess(distance.max(), 0.05)

        flat, columnLevels = reference.subtracted(image)
        cols = np.floor(column['x'] + 0.5).astype(int)
        rows = np.floor(column['y'] + 0.5).astype(int)
        np.testing.assert_array_equal(column['background'], np.floor(columnLevels[cols] + 0.5)
                                      + reference.deviationImage(image)[rows, cols])
        cols, rows = np.rint(column['x']).astype(int), np.rint(column['y']).astype(int)
        np.testing.assert_array_equal(column['peak'],
                                      [image[j - 3:j + 4, i - 3:i + 4].max() for i, j in zip(cols, rows)])
        self.assertTrue(np.all(column['peak'] > self.LEVEL + 0.8 * self.AMPLITUDE))
        np.testing.assert_allclose(column['flux'], 2 * np.pi * self.SIGMA ** 2 * self.AMPLITUDE, rtol=0.03)
        np.testing.assert_allclose(column['fluxerr'], spotMeasurement.fluxError(column['flux'], levels['noise'], 10,
                                                                                spotMeasurement.GAIN))

    def testAperture(self):
        """The flux and its error follow the aperture of centParms."""
        positions = gridPositions(seed=12)
        image = self.cameraFrame(positions, seed=12)
        points, levels = spotMeasurement.measureSpots(image, {**CENT_PARMS, 'aperture': 6})

        work = image.astype('<i4')
        centroid.subtractBackground(work)
        np.testing.assert_array_equal(points[:, 8], centroid.apertureFlux(work, points[:, 1], points[:, 2], 6.0))
        np.testing.assert_allclose(points[:, 9], spotMeasurement.fluxError(points[:, 8], levels['noise'], 6,
                                                                           spotMeasurement.GAIN))

    def testLevelDoesNotMoveTheSpots(self):
        """The same spots on a level 2,000 ADU higher are measured the same."""
        positions = gridPositions(seed=6)
        low = self.cameraFrame(positions, seed=6)
        high = (low.astype('<i4') + 2000).astype('<u2')
        pointsLow, levelsLow = spotMeasurement.measureSpots(low, CENT_PARMS)
        pointsHigh, levelsHigh = spotMeasurement.measureSpots(high, CENT_PARMS)

        self.assertEqual(levelsHigh['background'], levelsLow['background'] + 2000)
        self.assertEqual(levelsHigh['noise'], levelsLow['noise'])
        np.testing.assert_array_equal(pointsHigh[:, [1, 2, 3, 4, 5, 8, 9]], pointsLow[:, [1, 2, 3, 4, 5, 8, 9]])
        np.testing.assert_array_equal(pointsHigh[:, 7], pointsLow[:, 7] + 2000)

    def testRampOfLight(self):
        """Spots under a ramp of light are found and measured as without it, and carry the ramp as background."""
        positions = gridPositions(seed=9)
        image = self.cameraFrame(positions, seed=9)
        rows, cols = np.mgrid[:SHAPE[0], :SHAPE[1]]
        ramp = np.rint(600.0 * rows / SHAPE[0] + 300.0 * cols / SHAPE[1]).astype('<i4')
        lit = (image.astype('<i4') + ramp).astype('<u2')
        points, levels = spotMeasurement.measureSpots(image, CENT_PARMS)
        litPoints, litLevels = spotMeasurement.measureSpots(lit, CENT_PARMS)

        self.assertEqual(len(litPoints), len(points))
        # the region search may meet the same spots in another order on another frame
        nearest = np.hypot(litPoints[:, 1][:, None] - points[:, 1][None, :],
                           litPoints[:, 2][:, None] - points[:, 2][None, :]).argmin(axis=1)
        np.testing.assert_array_equal(np.sort(nearest), np.arange(len(points)))
        points = points[nearest]
        self.assertAlmostEqual(litLevels['noise'] / levels['noise'], 1.0, delta=0.05)
        np.testing.assert_allclose(litPoints[:, 1:3], points[:, 1:3], rtol=0, atol=0.01)
        np.testing.assert_allclose(litPoints[:, 8], points[:, 8], rtol=0.01)
        rampAt = ramp[np.floor(points[:, 2] + 0.5).astype(int), np.floor(points[:, 1] + 0.5).astype(int)]
        np.testing.assert_allclose(litPoints[:, 6] - points[:, 6], rampAt, rtol=0, atol=3)

    def testNoSpot(self):
        """A frame without a spot gives no row."""
        image = self.cameraFrame(np.zeros((0, 2)), seed=7)
        points, levels = spotMeasurement.measureSpots(image, CENT_PARMS)

        self.assertEqual(points.shape, (0, 10))

    def testFrameWithoutNoise(self):
        """A frame without noise is searched at the lowest threshold, not at zero."""
        positions = gridPositions(seed=11)
        image = np.full(SHAPE, self.LEVEL, dtype='<i4')
        addSpots(image, positions)
        points, levels = spotMeasurement.measureSpots(image, CENT_PARMS)

        self.assertEqual(levels['noise'], 0.0)
        self.assertEqual(levels['findThresh'], spotMeasurement.MIN_THRESHOLD)
        self.assertEqual(len(points), len(positions))

    def testAsIs(self):
        """Without column subtraction the spots are found on the raw values and carry no flux."""
        positions = gridPositions(seed=8)
        image = np.full(SHAPE, 300, dtype='<i4')
        addSpots(image, positions)
        original = image.copy()
        points = spotMeasurement.measureSpotsAsIs(image, CENT_PARMS, 400.0, 400.0, 300.0)

        np.testing.assert_array_equal(image, original)
        self.assertEqual(len(points), len(positions))
        np.testing.assert_array_equal(points[:, 6], 300.0)
        cols, rows = np.rint(points[:, 1]).astype(int), np.rint(points[:, 2]).astype(int)
        np.testing.assert_array_equal(points[:, 7], [image[j - 3:j + 4, i - 3:i + 4].max() for i, j in zip(cols, rows)])
        self.assertTrue(np.all(np.isnan(points[:, 8])) and np.all(np.isnan(points[:, 9])))


if __name__ == '__main__':
    unittest.main()
