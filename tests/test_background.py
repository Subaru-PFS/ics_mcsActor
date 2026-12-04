"""Background and noise of an image, and their subtraction, as the compiled code returns them."""
import unittest

import numpy as np

import mcsActor.windowedCentroid.centroid as centroid
import backgroundReference as reference

LOWER_PERCENTILE = 15.865525393145707


def frame(shape, seed, *, noise=6.0, level=1800):
    """int32 image of Gaussian noise about a level that differs from column to column."""
    rng = np.random.default_rng(seed=seed)
    columns = level + rng.integers(-12, high=13, size=shape[1])
    return np.rint(columns + rng.normal(loc=0, scale=noise, size=shape)).astype('<i4')


def expectedNoise(image):
    """Root mean square over the columns of the median minus the lower percentile, with numpy."""
    lower = np.median(image, axis=0) - np.percentile(image, LOWER_PERCENTILE, axis=0)
    return np.sqrt(np.mean(lower ** 2))


def subtractColumnLevels(image):
    """Levels and noise of an image whose smooth background is flat, as subtractBackground returns them."""
    background = centroid.subtractBackground(image)
    assert np.all(np.abs(background['mesh'] - background['meshLevel']) < 0.5), 'the test image is not flat'
    return background['levels'], background['noise']


class ColumnLevelsTestCase(unittest.TestCase):
    """On images one block wide, whose smooth background is flat, the background is the level of each column."""

    def testLevelsAreColumnMedians(self):
        """The levels are numpy's column medians, for an odd and an even number of rows."""
        for shape in ((501, 300), (500, 300)):
            image = frame(shape, seed=1)
            levels, _ = subtractColumnLevels(image.copy())

            np.testing.assert_array_equal(levels, np.median(image, axis=0))

        self.assertTrue(np.any(levels % 1 != 0), 'an even number of rows should give some half-integer medians')

    def testNoiseIsLowerHalfOfColumns(self):
        """The noise is the rms over columns of median minus 15.87th percentile, and close to the true sigma."""
        image = frame((2000, 300), seed=2, noise=6.0)
        _, noise = subtractColumnLevels(image.copy())

        self.assertAlmostEqual(noise, expectedNoise(image), places=9)
        self.assertAlmostEqual(noise, 6.0, delta=0.3)

    def testSubtractionInPlace(self):
        """Every pixel loses floor(level + 0.5) of its column."""
        image = frame((500, 300), seed=3)
        work = image.copy()
        levels, _ = subtractColumnLevels(work)

        np.testing.assert_array_equal(work, image - np.floor(levels + 0.5).astype('<i4'))
        self.assertEqual(work.dtype, image.dtype)

    def testColumnsOutsideTheHistogram(self):
        """Columns far from the level of the image, or split between two levels, still get their median."""
        image = frame((600, 200), seed=4)
        image[:, 10] = 40000
        image[:, 20] = 0
        image[::2, 30] += 5000
        image[:400, 40] -= 3000
        image[:50, 50] += 20000
        work = image.copy()
        levels, noise = subtractColumnLevels(work)

        np.testing.assert_array_equal(levels, np.median(image, axis=0))
        self.assertAlmostEqual(noise, expectedNoise(image), places=9)
        np.testing.assert_array_equal(work, image - np.floor(levels + 0.5).astype('<i4'))

    def testExtremeValues(self):
        """Pixels at the ends of the int32 range do not disturb the columns they are in."""
        image = frame((400, 100), seed=5)
        image[0, 5] = np.iinfo('<i4').max
        image[1, 5] = np.iinfo('<i4').min
        levels, _ = subtractColumnLevels(image.copy())

        np.testing.assert_array_equal(levels, np.median(image, axis=0))

    def testLightLeavesTheNoise(self):
        """Light on a twentieth of the pixels moves the noise by a few percent, their standard deviation far more."""
        rng = np.random.default_rng(seed=6)
        dark = frame((2000, 300), seed=6, noise=6.0)
        lit = dark.copy()
        lit[rng.random(dark.shape) < 0.05] += 3000
        darkNoise = centroid.subtractBackground(dark.copy())['noise']
        litNoise = centroid.subtractBackground(lit.copy())['noise']

        self.assertAlmostEqual(litNoise / darkNoise, 1.0, delta=0.05)
        self.assertGreater((lit - np.median(lit, axis=0)).std(), 50 * darkNoise)

    def testFewRows(self):
        """One, two and three rows give numpy's medians and noise."""
        for nRows in (1, 2, 3):
            image = frame((nRows, 40), seed=8)
            work = image.copy()
            levels, noise = subtractColumnLevels(work)

            np.testing.assert_array_equal(levels, np.median(image, axis=0))
            self.assertAlmostEqual(noise, expectedNoise(image), places=9)
            np.testing.assert_array_equal(work, image - np.floor(levels + 0.5).astype('<i4'))

    def testConstantImage(self):
        """An image of one value has that level and no noise."""
        image = np.full((300, 50), 1795, dtype='<i4')
        levels, noise = subtractColumnLevels(image)

        np.testing.assert_array_equal(levels, 1795)
        self.assertEqual(noise, 0.0)
        self.assertFalse(image.any())

    def testSizesRefused(self):
        """An image with no pixel, or with more rows than a histogram bin can count, is refused, untouched."""
        tall = np.zeros((65536, 3), dtype='<i4')
        tall[::7] = 9

        for image in (tall, np.zeros((0, 5), dtype='<i4'), np.zeros((5, 0), dtype='<i4')):
            with self.assertRaises(ValueError):
                centroid.subtractBackground(image)
        self.assertEqual(int(tall.sum()), 9 * 3 * len(tall[::7]))


class ReadOnlyTestCase(unittest.TestCase):

    def testReadOnlyImageRefused(self):
        """An image that cannot be written to is refused and left as it is."""
        image = frame((300, 300), seed=14)
        image.setflags(write=False)
        before = image.copy()
        with self.assertRaises(ValueError):
            centroid.subtractBackground(image)
        np.testing.assert_array_equal(image, before)


class SmoothBackgroundTestCase(unittest.TestCase):

    SHAPE = (1100, 1500)

    def lit(self, seed):
        """A frame with a ramp and a broad blob of light over it."""
        image = frame(self.SHAPE, seed=seed)
        rows, cols = np.mgrid[:self.SHAPE[0], :self.SHAPE[1]]
        light = 300.0 * rows / self.SHAPE[0] + 150.0 * cols / self.SHAPE[1]
        light += 400.0 * np.exp(-((rows - 300) ** 2 + (cols - 1100) ** 2) / (2 * 1500.0 ** 2))
        return image + np.rint(light).astype('<i4')

    def testSubtraction(self):
        """The smooth background deviation, then the column levels, are subtracted as numpy computes them."""
        image = self.lit(seed=11)
        work = image.copy()
        background = centroid.subtractBackground(work)
        expected, levels = reference.subtracted(image)

        np.testing.assert_array_equal(background['mesh'], reference.mesh(image))
        self.assertEqual(background['meshLevel'], np.median(reference.mesh(image)))
        np.testing.assert_array_equal(background['levels'], levels)
        np.testing.assert_array_equal(work, expected)

    def testLightIsRemoved(self):
        """After a ramp and a broad blob (850 ADU at most), the noise is that of the dark frame, and what is left
        is flat to less than the noise of a pixel: the bilinear mesh leaves the curvature of the blob, most at the
        edges, where it is extrapolated."""
        dark = frame(self.SHAPE, seed=12)
        image = self.lit(seed=12)
        work = image.copy()
        background = centroid.subtractBackground(work)
        darkNoise = centroid.subtractBackground(dark.copy())['noise']

        self.assertAlmostEqual(background['noise'] / darkNoise, 1.0, delta=0.05)
        blocks = work[:1088, :1472].reshape(17, 64, 23, 64).mean(axis=(1, 3))
        self.assertLess(np.abs(blocks).max(), darkNoise)

    def testFlatImageIsLeftToTheColumns(self):
        """Nothing is subtracted as smooth background when every block is within half an ADU of their median,
        as on a frame whose columns follow a pattern shorter than a block."""
        rng = np.random.default_rng(seed=13)
        columns = 1800 - 8 * (np.arange(self.SHAPE[1]) % 8 == 0)
        image = np.rint(columns + rng.normal(loc=0, scale=6.0, size=self.SHAPE)).astype('<i4')
        work = image.copy()
        background = centroid.subtractBackground(work)

        self.assertTrue(np.all(np.abs(background['mesh'] - background['meshLevel']) < 0.5))
        np.testing.assert_array_equal(background['levels'], np.median(image, axis=0))
        np.testing.assert_array_equal(work, image - np.floor(background['levels'] + 0.5).astype('<i4'))

    def testOneBlock(self):
        """An image smaller than a block has one block, and nothing subtracted as smooth background."""
        image = frame((100, 80), seed=14)
        background = centroid.subtractBackground(image.copy())

        self.assertEqual(background['mesh'].shape, (1, 1))
        np.testing.assert_array_equal(background['levels'], np.median(image, axis=0))

    def testDeviationAtPositions(self):
        """smoothDeviation is what was subtracted at the nearest pixel, and NaN off the image."""
        image = self.lit(seed=15)
        work = image.copy()
        background = centroid.subtractBackground(work)
        rng = np.random.default_rng(seed=15)
        x = np.concatenate([rng.uniform(low=-0.4, high=self.SHAPE[1] - 0.6, size=200),
                            [-1.0, 3.0, self.SHAPE[1] + 2.0]])
        y = np.concatenate([rng.uniform(low=-0.4, high=self.SHAPE[0] - 0.6, size=200), [5.0, -2.0, 5.0]])
        deviation = centroid.smoothDeviation(background['mesh'], background['meshLevel'], image.shape, x, y)
        cols, rows = np.floor(x[:200] + 0.5).astype(int), np.floor(y[:200] + 0.5).astype(int)

        np.testing.assert_array_equal(deviation[:200], reference.deviationImage(image)[rows, cols])
        self.assertTrue(np.all(np.isnan(deviation[200:])))
        with self.assertRaises(ValueError):
            centroid.smoothDeviation(background['mesh'], background['meshLevel'], (100, 80), x, y)


if __name__ == '__main__':
    unittest.main()
