"""The clip level measured on a ramp of the light: the library on simulated coadds, and the actor's
measureClipLevel command on simulated frames."""
import logging
import types
import unittest

import numpy as np

import mcsActor.Commands.McsCmd as McsCmd
import mcsActor.mcsRoutines.clipLevel as clipLevel
import mcsActor.mcsRoutines.saturation as saturation
from test_runCentroid import FakeCmd, Keywords
from test_spotMeasurement import CENT_PARMS

TRUE_CLIP = 2700.0
"""Median clip of the simulated pixels (ADU above the bias, one read)."""
CLIP_SPREAD = 0.05
"""Pixel-to-pixel standard deviation of the simulated clips, over their median."""
CONFIGURED_CLIP = 2815.0
GAIN = 2.5
"""Gain of the simulated photon noise (e-/ADU)."""
EXPTIME = 0.8


def coadd(rate, clip, phase, exptime, rng, gain=GAIN, readNoise=1.6):
    """Coadd of pixels receiving ``rate`` ADU/s, whose reads clip at ``clip`` above the bias.

    phase is broadcast against rate: the delay (s) between the shutter opening and the end of the first read
    of each pixel's row (see `saturation.readExposures`).
    """
    rate, clip, phase = np.broadcast_arrays(np.asarray(rate, dtype=float), np.asarray(clip, dtype=float),
                                            np.asarray(phase, dtype=float))
    signal = rate[..., None] * saturation.readExposures(phase, exptime)
    if gain is not None:
        signal = rng.poisson(signal * gain) / gain
    reads = signal + rng.normal(0.0, readNoise, signal.shape)
    reads = np.minimum(np.minimum(reads, clip[..., None]) + saturation.BIAS_PER_READ, saturation.ADC_MAX)
    return np.rint(reads).sum(axis=-1)


class Ramp:
    """Frames of spots whose light is multiplied by each level, nExposures per level, on one detector."""

    def __init__(self, levels, nExposures=2, shape=(500, 700), spacing=45, seed=3, exptime=EXPTIME, jitter=0.09):
        self.rng = np.random.default_rng(seed=seed)
        self.levels, self.nExposures, self.exptime = levels, nExposures, exptime
        self.clip = TRUE_CLIP * (1 + CLIP_SPREAD * self.rng.standard_normal(shape))
        ys, xs = np.mgrid[spacing:shape[0] - spacing:spacing, spacing:shape[1] - spacing:spacing]
        self.x = xs.ravel() + self.rng.uniform(-0.5, 0.5, xs.size)
        self.y = ys.ravel() + self.rng.uniform(-0.5, 0.5, ys.size)
        # peak rate of each spot at level 1, log-uniform: from a tenth of the clip to the clip in a full read.
        self.peak = np.exp(self.rng.uniform(np.log(0.1), 0.0, xs.size)) * TRUE_CLIP / saturation.READ_PERIOD
        self.shape, self.jitter = shape, jitter
        self.rate = self.rateAt(0.0, 0.0)
        self.frameIds = [1000 + k for k in range(len(levels) * nExposures)]

    def rateAt(self, dx, dy):
        """Light (ADU/s) of the spots, the image shifted by dx, dy (pix)."""
        rate = np.zeros(self.shape)
        half = 8
        for xi, yi, pi in zip(self.x + dx, self.y + dy, self.peak):
            r0, c0 = int(round(yi)), int(round(xi))
            rows, cols = np.mgrid[r0 - half:r0 + half + 1, c0 - half:c0 + half + 1]
            rate[r0 - half:r0 + half + 1, c0 - half:c0 + half + 1] += \
                pi * np.exp(-((cols - xi) ** 2 + (rows - yi) ** 2) / (2 * 1.6 ** 2))
        return rate

    def frame(self, k):
        """Frame k: level k // nExposures, a phase of its own, the image shifted by jitter (pix rms) along
        each axis. Its rows span the phases of a whole Canon frame's rows."""
        level = self.levels[k // self.nExposures]
        phase = self.rng.uniform(saturation.PHASE_MIN, saturation.PHASE_MAX)
        dx, dy = self.rng.normal(0.0, self.jitter, 2) if self.jitter else (0.0, 0.0)
        nRows = self.shape[0]
        rows = np.arange(nRows)[:, None] * saturation.CANON_SHAPE[0] / nRows
        return coadd(self.rateAt(dx, dy) * level, self.clip, phase + saturation.ROW_TIME * rows, self.exptime,
                     self.rng).astype(np.uint16)

    def frames(self):
        return {frameId: self.frame(k) for k, frameId in enumerate(self.frameIds)}


def coresOf(ramp, images):
    """Cores of the ramp's spots in every frame, as measureClip takes them."""
    boxes = [clipLevel.coreBoxes(images[frameId], ramp.x, ramp.y) for frameId in ramp.frameIds]
    return np.array(boxes).reshape((len(ramp.levels), ramp.nExposures) + boxes[0].shape)


class LevelGroupsTestCase(unittest.TestCase):

    def testGroups(self):
        self.assertEqual(clipLevel.levelGroups([1, 2, 3, 4, 5, 6], 2), [[1, 2], [3, 4], [5, 6]])

    def testRefused(self):
        """Fewer than two frames per level, frames that do not fill whole levels, or fill only one."""
        for frameIds, nExposures in (([1, 2, 3], 2), ([1, 2], 2), ([1, 2], 0), ([1, 2], 1), ([1, 2, 3, 4, 5], 5)):
            with self.assertRaises(ValueError, msg=f'{frameIds} {nExposures}'):
                clipLevel.levelGroups(frameIds, nExposures)


class CoreBoxesTestCase(unittest.TestCase):

    def testBoxes(self):
        """The box is centred on the pixel nearest the centroid; off the frame or unknown, it is NaN."""
        image = np.arange(20 * 30).reshape(20, 30)
        x = np.array([10.4, 1.0, np.nan, 26.4, 26.6])
        y = np.array([8.6, 8.0, 8.0, 16.4, 16.4])
        boxes = clipLevel.coreBoxes(image, x, y)
        self.assertEqual(boxes.shape, (5, 7, 7))
        np.testing.assert_array_equal(boxes[0], image[6:13, 7:14])
        np.testing.assert_array_equal(boxes[3], image[13:20, 23:30])
        for k in (1, 2, 4):
            self.assertTrue(np.isnan(boxes[k]).all(), msg=k)


class MeasureClipTestCase(unittest.TestCase):

    def testBrightRamp(self):
        """A ramp up to many times the clip gives the median clip of the pixels, within 1%."""
        ramp = Ramp([0.03, 0.3, 10, 30])
        measured = clipLevel.measureClip(coresOf(ramp, ramp.frames()), EXPTIME, CONFIGURED_CLIP)
        self.assertEqual(measured.nReads, 2)
        self.assertGreater(measured.nPixels, 200)
        self.assertGreater(measured.nSpots, 20)
        self.assertAlmostEqual(measured.clipLevel / TRUE_CLIP, 1, delta=0.01)
        self.assertAlmostEqual(measured.sigma / (CLIP_SPREAD * TRUE_CLIP), 1, delta=0.2)

    def testDimRamp(self):
        """A ramp that barely reaches the clip finds few pixels, those whose clip is lowest."""
        ramp = Ramp([0.03, 0.3, 4, 5])
        measured = clipLevel.measureClip(coresOf(ramp, ramp.frames()), EXPTIME, CONFIGURED_CLIP)
        self.assertGreater(measured.nPixels, 0)
        self.assertLess(measured.nPixels, clipLevel.MIN_PIXELS)
        self.assertLess(measured.clipLevel, TRUE_CLIP)

    def testNoClippedPixel(self):
        """Linear spots give no clip."""
        ramp = Ramp([0.01, 0.02, 0.04, 0.08])
        measured = clipLevel.measureClip(coresOf(ramp, ramp.frames()), EXPTIME, CONFIGURED_CLIP)
        self.assertEqual((measured.nPixels, measured.nSpots), (0, 0))
        self.assertTrue(np.isnan(measured.clipLevel) and np.isnan(measured.sigma))

    def testOneReadHoldsTheLight(self):
        """A row whose exposure falls in one read stays at one clip above the biases; the other, at two."""
        rng = np.random.default_rng(seed=1)
        # phase 0.81: the 0.8 s exposure ends before the first read does; phase 0.4: shared by both reads.
        phase = np.array([0.81, 0.4])
        levels = [coadd(level * 40000.0, TRUE_CLIP, phase, EXPTIME, rng, gain=None, readNoise=0.0)
                  for level in (0.01, 1, 2)]
        cores = np.array(levels).reshape(3, 1, 1, 1, 2)
        measured = clipLevel.measureClip(cores, EXPTIME, CONFIGURED_CLIP)
        self.assertEqual(measured.nPixels, 2)
        self.assertAlmostEqual(measured.clipLevel, TRUE_CLIP, delta=2.0)

    def testPixelsThatDidNotRise(self):
        """A hot pixel, constant over the ramp, and a pixel clipped at every level give no clip."""
        n = saturation.nReads(EXPTIME)
        value = n * saturation.BIAS_PER_READ + 2 * TRUE_CLIP
        cores = np.full((3, 2, 1, 1, 2), value)
        cores[0, :, 0, 0, 1] = value - 2 * TRUE_CLIP * 0.1
        measured = clipLevel.measureClip(cores, EXPTIME, CONFIGURED_CLIP)
        self.assertEqual(measured.nPixels, 0)

    def testUnsteadySecondLevel(self):
        """A pixel whose frames of the second-brightest level differ is not taken."""
        n = saturation.nReads(EXPTIME)
        cores = np.full((3, 2, 1, 1, 1), n * saturation.BIAS_PER_READ + 2 * TRUE_CLIP)
        cores[0] -= TRUE_CLIP
        cores[1, 0] += 0.01 * 2 * TRUE_CLIP
        cores[1, 1] -= 0.01 * 2 * TRUE_CLIP
        self.assertEqual(clipLevel.measureClip(cores, EXPTIME, CONFIGURED_CLIP).nPixels, 0)
        cores[1] = cores[2]
        self.assertEqual(clipLevel.measureClip(cores, EXPTIME, CONFIGURED_CLIP).nPixels, 1)

    def testUnsteadyPixel(self):
        """A pixel that changes between the frames of the brightest level is not taken."""
        n = saturation.nReads(EXPTIME)
        cores = np.full((2, 2, 1, 1, 1), n * saturation.BIAS_PER_READ + 2 * TRUE_CLIP)
        cores[0] -= TRUE_CLIP
        cores[1, 1] += 0.01 * 2 * TRUE_CLIP
        self.assertEqual(clipLevel.measureClip(cores, EXPTIME, CONFIGURED_CLIP).nPixels, 0)

    def testShape(self):
        with self.assertRaises(ValueError):
            clipLevel.measureClip(np.zeros((1, 2, 3, 7, 7)), EXPTIME, CONFIGURED_CLIP)

    def testLongExposure(self):
        """At 4.8 s a coadd sums 7 reads."""
        cores = np.full((2, 1, 1, 1, 1), np.nan)
        self.assertEqual(clipLevel.measureClip(cores, 4.8, CONFIGURED_CLIP).nReads, 7)


class KeywordsTestCase(unittest.TestCase):

    def testKeywords(self):
        self.assertEqual(clipLevel.clipKeyword([1000, 1007], clipLevel.ClipMeasurement(2701.23, 135.04, 5000, 300, 2)),
                         'clipLevel=1000,1007,2701.2,135.0,5000,300,2')
        self.assertEqual(clipLevel.clipKeyword([1, 2], clipLevel.ClipMeasurement(np.nan, np.nan, 0, 0, 2)),
                         'clipLevel=1,2,nan,nan,0,0,2')


def owner(images, exptimes=None, clipGuess=CONFIGURED_CLIP):
    """An McsCmd without its constructor, reading the frames given instead of the disk."""
    cmdSet = McsCmd.McsCmd.__new__(McsCmd.McsCmd)
    saturationConfig = {} if clipGuess is None else dict(clipLevel=clipGuess)
    cmdSet.actor = types.SimpleNamespace(actorConfig=dict(saturation=saturationConfig))
    cmdSet.logger = logging.getLogger('test')
    cmdSet.centParms = dict(CENT_PARMS)
    exptimes = exptimes or {}

    def load(cmd, frameId):
        if frameId not in images:
            raise RuntimeError(f'no MCS files found for {frameId}')
        return dict(frameId=frameId), {}, images[frameId], exptimes.get(frameId, EXPTIME)

    cmdSet._loadExistingFrame = load
    return cmdSet


def command(frameIds, nExposures=None):
    """A measureClipLevel command."""
    cmd = FakeCmd()
    keywords = [types.SimpleNamespace(name='frameIds', values=list(frameIds))]
    if nExposures is not None:
        keywords.append(types.SimpleNamespace(name='nExposures', values=[nExposures]))
    cmd.cmd = types.SimpleNamespace(keywords=Keywords(keywords))
    return cmd


class MeasureClipLevelCommandTestCase(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.ramp = Ramp([0.03, 0.3, 10, 30])
        cls.images = cls.ramp.frames()

    def testMeasured(self):
        """The keyword gives the clip of the simulated pixels, and the command finishes."""
        cmd = command(self.ramp.frameIds)
        McsCmd.McsCmd.measureClipLevel(owner(self.images), cmd)
        self.assertEqual(cmd.failed(), [])
        clip = next(text for level, text in cmd.replies if text.startswith('clipLevel='))
        first, last, median, sigma, nPixels, nSpots, nReads = clip.split('=')[1].split(',')
        self.assertEqual((int(first), int(last), int(nReads)), (1000, 1007, 2))
        self.assertAlmostEqual(float(median) / TRUE_CLIP, 1, delta=0.01)
        self.assertGreater(int(nPixels), clipLevel.MIN_PIXELS)
        self.assertEqual([level for level, _ in cmd.replies if level == 'warn'], [])
        self.assertEqual(cmd.replies[-1][0], 'finish')

    def testFrameNotYetWritten(self):
        """A frame not yet readable is read again until it is, within frameWaitTime."""
        cmdSet = owner(self.images)
        load, attempts = cmdSet._loadExistingFrame, []

        def lateLoad(cmd, frameId):
            attempts.append(frameId)
            if attempts.count(frameId) < 2:
                raise RuntimeError(f'no MCS files found for {frameId}')
            return load(cmd, frameId)

        cmdSet._loadExistingFrame = lateLoad
        cmdSet.frameWaitTime = 5.0
        cmd = command(self.ramp.frameIds)
        McsCmd.McsCmd.measureClipLevel(cmdSet, cmd)
        self.assertEqual(cmd.failed(), [])
        self.assertEqual(attempts.count(self.ramp.frameIds[0]), 2)
        self.assertEqual([level for level, _ in cmd.replies if level == 'warn'], [])

    def testFrameErrorIsNotWaitedFor(self):
        """An error other than a missing or unreadable frame fails at once."""
        cmdSet = owner(self.images)
        attempts = []

        def brokenLoad(cmd, frameId):
            attempts.append(frameId)
            raise TypeError('a bug')

        cmdSet._loadExistingFrame = brokenLoad
        cmdSet.frameWaitTime = 5.0
        cmd = command(self.ramp.frameIds)
        McsCmd.McsCmd.measureClipLevel(cmdSet, cmd)
        self.assertEqual(len(cmd.failed()), 1)
        self.assertEqual(len(attempts), 1)

    def testDimRampWarns(self):
        """A ramp that clips few pixels is measured, and warned about."""
        ramp = Ramp([0.03, 0.3, 4, 5])
        cmd = command(ramp.frameIds)
        McsCmd.McsCmd.measureClipLevel(owner(ramp.frames()), cmd)
        self.assertEqual(cmd.replies[-1][0], 'finish')
        self.assertTrue(any(level == 'warn' and 'pixels clipped' in text for level, text in cmd.replies))

    def testFailures(self):
        """Frames that do not make levels, a missing frame, a mixed exposure time, no configured clip."""
        frameIds = self.ramp.frameIds
        cases = [(owner(self.images), command(frameIds[:-1])),
                 (owner(self.images), command(frameIds, nExposures=3)),
                 (owner({k: v for k, v in self.images.items() if k != frameIds[0]}), command(frameIds)),
                 (owner(self.images, exptimes={frameIds[0]: 4.8}), command(frameIds)),
                 (owner(self.images, clipGuess=None), command(frameIds)),
                 (owner(self.images, clipGuess=0.0), command(frameIds)),
                 (owner(self.images, clipGuess=float('nan')), command(frameIds))]
        for cmdSet, cmd in cases:
            cmdSet.frameWaitTime = 0.0
            McsCmd.McsCmd.measureClipLevel(cmdSet, cmd)
            self.assertEqual(len(cmd.failed()), 1, msg=cmd.replies)
            self.assertIn('failed to measure the clip level', cmd.failed()[0])
            self.assertFalse(any(text.startswith('clipLevel=') for _, text in cmd.replies))


if __name__ == '__main__':
    unittest.main()
