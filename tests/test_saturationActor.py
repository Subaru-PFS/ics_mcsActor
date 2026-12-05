"""What the actor does with the saturation of a frame: spot flags and flux errors, the SPOTS table and its
header, the rows of mcs_data and the reports of matched fiducials and cobras."""
import functools
import logging
import os
import tempfile
import time
import types
import unittest
import unittest.mock

import astropy.io.fits as pyfits
import numpy as np

import mcsActor.Commands.McsCmd as McsCmd
import mcsActor.mcsRoutines.saturation as saturation
from pfs.utils.datamodel.mcs import MCSSpotFlags
from test_runCentroid import FakeCmd, FakeDb, Keywords
from test_saturation import CONFIG, THRESHOLDS
from test_spotMeasurement import CENT_PARMS

UNKNOWN = int(MCSSpotFlags.NO_SAT_CHECK)
PHOT, CENT, SAT = int(MCSSpotFlags.BAD_PHOTOMETRY), int(MCSSpotFlags.BAD_CENTROID), int(MCSSpotFlags.SATURATED)


def centroids(x, y, flux=100000.0, fluxerr=300.0):
    """The actor's array of centroids (spotMeasurement.SPOT_COLUMNS) for spots at x, y."""
    n = len(x)
    points = np.zeros((n, 10))
    points[:, 0] = np.arange(n) + 1
    points[:, 1], points[:, 2] = x, y
    points[:, 8], points[:, 9] = flux, fluxerr
    return points


def maskWith(counts, shape=(60, 120)):
    """A mask and spot positions, each spot with counts[k] masked pixels next to its centroid."""
    mask = np.zeros(shape, dtype=bool)
    x = 12.0 + 24.0 * np.arange(len(counts))
    y = np.full(len(counts), 30.0)
    for k, n in enumerate(counts):
        rows, cols = np.unravel_index(np.arange(n), (4, 4))
        mask[29 + rows, int(x[k]) - 1 + cols] = True
    return mask, x, y


def owner(points, **config):
    """An McsCmd without its constructor, holding points, with the saturation configuration given."""
    cmdSet = McsCmd.McsCmd.__new__(McsCmd.McsCmd)
    cmdSet.actor = types.SimpleNamespace(actorConfig=dict(saturation=dict(CONFIG, **config)))
    cmdSet.logger = logging.getLogger('test')
    cmdSet.centroids = points
    cmdSet.spotFlags = cmdSet.spotSaturated = None
    cmdSet.saturated = saturation.Saturation(None, 'not measured yet')
    return cmdSet


class FlagSpotsTestCase(unittest.TestCase):

    def testFlagsAndFluxErrors(self):
        """Counts, nested flags, flux errors widened by the saturated pixels, and the keyword."""
        mask, x, y = maskWith([0, 1, 2, 5, 10])
        cmdSet, cmd = owner(centroids(x, y)), FakeCmd()
        saturated = saturation.Saturation(mask, '', clipLevel=2815.0, thresholdFactor=1.0, spots=THRESHOLDS)
        McsCmd.McsCmd.flagSaturatedSpots(cmdSet, cmd, 15272800, saturated)

        self.assertEqual(cmdSet.spotSaturated.tolist(), [0, 1, 2, 5, 10])
        self.assertEqual(cmdSet.spotFlags.tolist(), [0, 0, PHOT, PHOT | CENT, PHOT | CENT | SAT])
        np.testing.assert_allclose(cmdSet.centroids[:, 9],
                                   np.hypot(300.0, 0.008 * np.array([0, 1, 2, 5, 10]) * 100000.0))
        self.assertIn(('inform', 'saturatedSpots=15272800,3,2,1,5'), cmd.replies)

    def testWithoutAMask(self):
        """An unmeasured frame marks every spot unknown and leaves the flux errors."""
        cmdSet, cmd = owner(centroids(np.array([10.0, 20.0]), np.array([10.0, 10.0]))), FakeCmd()
        flooded = saturation.Saturation(None, 'flooded', clipLevel=2815.0, thresholdFactor=1.0, spots=THRESHOLDS)
        McsCmd.McsCmd.flagSaturatedSpots(cmdSet, cmd, 15272800, flooded)
        self.assertEqual(cmdSet.spotSaturated.tolist(), [-1, -1])
        self.assertEqual(cmdSet.spotFlags.tolist(), [UNKNOWN, UNKNOWN])
        self.assertEqual(cmdSet.centroids[:, 9].tolist(), [300.0, 300.0])
        self.assertIn(('inform', 'saturatedSpots=15272800,-1,-1,-1,2'), cmd.replies)

    def testFailureIsContained(self):
        """A failure marks the spots unknown and warns; the exposure goes on."""
        cmdSet, cmd = owner(centroids(np.array([10.0]), np.array([10.0]))), FakeCmd()
        broken = saturation.Saturation(np.zeros((3, 3, 3), dtype=bool), '', clipLevel=2815.0, thresholdFactor=1.0,
                                       spots=THRESHOLDS)
        McsCmd.McsCmd.flagSaturatedSpots(cmdSet, cmd, 15272800, broken)

        self.assertEqual(cmdSet.spotFlags.tolist(), [UNKNOWN])
        self.assertEqual([level for level, _ in cmd.replies], ['warn', 'inform'])


class SpotHduTestCase(unittest.TestCase):

    def written(self, cmdSet):
        """The SPOTS HDU of the command set, written to a file and read back."""
        with tempfile.TemporaryDirectory() as directory:
            path = os.path.join(directory, 'spots.fits')
            pyfits.HDUList([pyfits.PrimaryHDU(), McsCmd.McsCmd._makeSpotHDU(cmdSet, FakeCmd())]).writeto(
                path, output_verify='exception')
            with pyfits.open(path) as hdus:
                return hdus['SPOTS'].data.copy(), hdus['SPOTS'].header.copy()

    def testColumnsAndHeader(self):
        mask, x, y = maskWith([0, 2, 10])
        cmdSet = owner(centroids(x, y))
        cmdSet.saturated = saturation.Saturation(mask, '', clipLevel=2815.0, thresholdFactor=1.0, spots=THRESHOLDS)
        McsCmd.McsCmd.flagSaturatedSpots(cmdSet, FakeCmd(), 15272800, cmdSet.saturated)
        data, header = self.written(cmdSet)

        self.assertEqual(data['flags'].tolist(), [0, PHOT, PHOT | CENT | SAT])
        self.assertEqual(data['nSatPix'].tolist(), [0, 2, 10])
        self.assertEqual((header['FLAG1'], header['SATPHOT'], header['SATSPOT']), ('BAD_PHOTOMETRY', 2, 10))

    def testSpotsNotJudged(self):
        """Centroids whose saturation was not judged are written unknown, with the definitions."""
        cmdSet = owner(centroids(np.array([10.0, 20.0]), np.array([10.0, 10.0])))
        data, header = self.written(cmdSet)

        self.assertEqual(data['flags'].tolist(), [UNKNOWN, UNKNOWN])
        self.assertEqual(data['nSatPix'].tolist(), [-1, -1])
        self.assertEqual(header['FLAG0'], 'NO_SAT_CHECK')
        self.assertNotIn('SATRAD', header)

    def testThresholdsOnlyWhenMeasured(self):
        """A frame that was not measured has the definitions in its header, not the thresholds."""
        cmdSet = owner(centroids(np.array([10.0]), np.array([10.0])))
        cmdSet.saturated = saturation.Saturation(None, 'not a Canon coadd', clipLevel=2815.0, thresholdFactor=1.0,
                                                 spots=THRESHOLDS)
        _, header = self.written(cmdSet)
        self.assertEqual(header['FLAG3'], 'SATURATED')
        self.assertNotIn('SATRAD', header)

    def testThresholdsOnlyWhenJudged(self):
        """Spots a failure left unjudged on a measured frame have the definitions in the header, not the
        thresholds."""
        mask, x, y = maskWith([0, 2])
        cmdSet = owner(centroids(x, y))
        cmdSet.saturated = saturation.Saturation(mask, '', clipLevel=2815.0, thresholdFactor=1.0, spots=THRESHOLDS)
        cmdSet.spotFlags, cmdSet.spotSaturated = np.array([UNKNOWN, UNKNOWN]), np.array([-1, -1])
        _, header = self.written(cmdSet)
        self.assertNotIn('SATRAD', header)

    def testStaleFlagsNotWritten(self):
        """Flags of another number of spots, left by an earlier frame, are not written."""
        cmdSet = owner(centroids(np.array([10.0, 20.0]), np.array([10.0, 10.0])))
        cmdSet.spotFlags, cmdSet.spotSaturated = np.array([PHOT]), np.array([3])
        data, _ = self.written(cmdSet)
        self.assertEqual(data['flags'].tolist(), [UNKNOWN, UNKNOWN])


class DatabaseTestCase(unittest.TestCase):

    def testFlagsWrittenToMcsData(self):
        """mcs_data gets one flag per centroid, and NO_SAT_CHECK on the spot_id -1 row."""
        inserted = []
        cmdSet = owner(centroids(np.array([10.0, 20.0, 30.0]), np.array([10.0, 10.0, 10.0])))
        cmdSet.connectToDB = lambda cmd: types.SimpleNamespace(
            insert_dataframe=lambda table, df: inserted.append((table, df)))
        McsCmd.McsCmd._writeCentroids(cmdSet, cmdSet.centroids, np.array([0, PHOT | CENT, UNKNOWN]), 15272800, 1)

        table, df = inserted[0]
        self.assertEqual(table, 'mcs_data')
        self.assertEqual(dict(zip(df['spot_id'], df['flags'])), {1: 0, 2: PHOT | CENT, 3: UNKNOWN, -1: UNKNOWN})


class ReportTestCase(unittest.TestCase):

    def setUp(self):
        self.cmdSet = owner(centroids(np.arange(1, 5) * 10.0, np.full(4, 10.0)), maxFiducialFraction=0.3)
        self.cmdSet.spotFlags = np.array([0, PHOT, PHOT | CENT | SAT, PHOT | CENT | SAT])

    def testFiducials(self):
        """The matched spots' counts; a warning past the fraction of SATURATED ones."""
        cmd = FakeCmd()
        McsCmd.McsCmd.reportSaturated(self.cmdSet, cmd, 'fiducials', 15272800, np.array([1, 3, 4]),
                                      limitName='maxFiducialFraction')
        self.assertEqual(cmd.replies[0], ('inform', 'saturatedFiducials=15272800,2,2,2,3'))
        self.assertEqual(cmd.replies[1][0], 'warn')
        self.assertIn('2 of the 3 matched fiducials are SATURATED', cmd.replies[1][1])

    def testCobrasWithoutLimit(self):
        """Unmatched cobras (spot id -1) are left out, and no limit means no warning."""
        cmd = FakeCmd()
        McsCmd.McsCmd.reportSaturated(self.cmdSet, cmd, 'cobras', 15272800, np.array([-1, 2, 1, -1]))
        self.assertEqual(cmd.replies, [('inform', 'saturatedCobras=15272800,1,0,0,2')])

    def testFailureIsContained(self):
        cmd = FakeCmd()
        self.cmdSet.spotFlags = None
        self.cmdSet.centroids = None
        McsCmd.McsCmd.reportSaturated(self.cmdSet, cmd, 'cobras', 15272800, np.array([1]))
        self.assertEqual([level for level, _ in cmd.replies], ['warn'])


class MeasureTestCase(unittest.TestCase):

    def testReasonReported(self):
        """A Canon coadd that cannot be measured warns; another image only informs."""
        cmdSet = owner(None)
        cmd = FakeCmd()
        McsCmd.McsCmd.measureSaturation(cmdSet, cmd, 15272800, np.zeros(saturation.CANON_SHAPE, dtype='u2'), 4.8)
        self.assertEqual(cmd.replies[0][0], 'warn')
        cmd = FakeCmd()
        McsCmd.McsCmd.measureSaturation(cmdSet, cmd, 15272800, np.zeros((100, 100), dtype='u2'), 4.8)
        self.assertEqual(cmd.replies[0][0], 'inform')



class FibreIdReportTestCase(unittest.TestCase):

    def testCobrasReportedBySpotId(self):
        """The cobra counts take the flags of the spots the cobras hold: cobra 1 holds spot 3 (SATURATED), cobra
        2 spot 1 (clean), cobra 3 none."""
        cmdSet = owner(centroids(np.arange(1, 5) * 10.0, np.full(4, 10.0)))
        cmdSet.spotFlags = np.array([0, PHOT, PHOT | CENT | SAT, 0])
        cmdSet.connectToDB = lambda cmd: None
        cmdSet.pfiTrans = types.SimpleNamespace(mcsToPfi=lambda x, y: (x, y))
        cmdSet.fMethod, cmdSet.prevPos = 'target', None
        cmdSet.centrePos = cmdSet.armLength = cmdSet.fids = cmdSet.dotPos = None
        cmdSet.goodIdx = cmdSet.adjacentCobras = None
        cobraMatch = np.array([[1, 3, 0, 0, 0], [2, 1, 0, 0, 0], [3, -1, 0, 0, 2]], dtype='f4')
        cmd = FakeCmd()
        with unittest.mock.patch.multiple(McsCmd.dbTools,
                                          loadTargetsFromDB=unittest.mock.Mock(return_value=np.zeros((3, 3))),
                                          writeMatchesToDB=unittest.mock.Mock(),
                                          writeFakeMoveToDB=unittest.mock.Mock()), \
                unittest.mock.patch.object(McsCmd.mcsTools, 'fibreId', return_value=(cobraMatch, None, 0)):
            McsCmd.McsCmd.fibreID(cmdSet, cmd, 15272800, 30.0, 0.0)

        self.assertIn(('inform', 'saturatedCobras=15272800,1,1,1,2'), cmd.replies)


class ExposeTestCase(unittest.TestCase):

    def testCanonFrame(self):
        """A Canon frame is measured: the flags of its spots reach mcs_data and the count keyword, and the frame is
        written with the saturation it was measured with."""
        exptime = 4.8
        rng = np.random.default_rng(seed=7)
        image = np.rint(saturation.nReads(exptime) * saturation.BIAS_PER_READ
                        + rng.normal(loc=0, scale=5.0, size=saturation.CANON_SHAPE)).astype('<i4')
        ys, xs = np.mgrid[200:5600:400, 200:8800:400]
        amplitudes = np.resize([3000.0, 9000.0, 30000.0], xs.size)
        yy, xx = np.mgrid[-8:9, -8:9]
        for x, y, amplitude in zip(xs.ravel(), ys.ravel(), amplitudes):
            image[y - 8:y + 9, x - 8:x + 9] += np.rint(amplitude * np.exp(-(xx ** 2 + yy ** 2) / 8.0)).astype('<i4')
        image = np.clip(image, 0, 65535).astype('<u2')

        db, written = FakeDb(), []
        cmdSet = types.SimpleNamespace(
            expTime=4800.0, prevExpTime=4800.0, findThresh=None, centThresh=None, avBack=None, centroids=None,
            nCentroid=None, newTable=False, centParms=CENT_PARMS, logger=logging.getLogger('test'),
            actor=types.SimpleNamespace(cameraName='canon_50m', actorConfig=dict(saturation=CONFIG),
                                        camera=types.SimpleNamespace(setExposureTime=lambda cmd, expTime: None)),
            _doExpose=lambda cmd, expTime, expType, frameId: (dict(filename='PFSC15272500.fits'), None, image),
            handleTelescopeGeometry=lambda cmd, filename, frameId, expTime: None,
            connectToDB=lambda cmd: db, getGeometry=lambda cmd: None, setCentroidParams=lambda cmd: None,
            writeFITS=lambda fileIds, hdr, image, cmd, saturated: written.append(saturated))
        for name in ('measureSaturation', 'runCentroid', 'flagSaturatedSpots', 'dumpCentroidtoDB', '_writeCentroids'):
            setattr(cmdSet, name, functools.partial(getattr(McsCmd.McsCmd, name), cmdSet))
        cmd = FakeCmd()
        cmd.cmd.keywords = Keywords([types.SimpleNamespace(name='object', values=[]),
                                     types.SimpleNamespace(name='expTime', values=[exptime])])
        with unittest.mock.patch.object(McsCmd.dbTools, 'loadTelescopeParametersFromDB', return_value=(30.0, 0.0)):
            McsCmd.McsCmd.expose(cmdSet, cmd)
        flags = db.rows['mcs_data']['flags'].to_numpy().astype(int)
        nBright = int((amplitudes == 30000.0).sum())

        self.assertEqual(cmd.failed(), [])
        self.assertEqual(len(flags), xs.size + 1)
        np.testing.assert_array_equal(flags[:-1], cmdSet.spotFlags)
        self.assertEqual(flags[-1], UNKNOWN)
        self.assertEqual(int(((flags[:-1] & SAT) != 0).sum()), nBright)
        self.assertEqual(int((flags[:-1] == 0).sum()), xs.size - nBright)
        self.assertIn(('inform', saturation.countKeyword('saturatedSpots', 15272500, cmdSet.spotFlags)), cmd.replies)
        self.assertEqual(len(written), 1)
        self.assertIs(written[0], cmdSet.saturated)
        self.assertIsNotNone(written[0].mask)


class WriteFitsTestCase(unittest.TestCase):

    def testSpotsAndMaskWritten(self):
        """The file holds the spots with their flags, and the saturated pixels in a MASK HDU after them."""
        mask, x, y = maskWith([0, 2, 10])
        cmdSet = owner(centroids(x, y))
        cmdSet.saturated = saturation.Saturation(mask, '', clipLevel=2815.0, thresholdFactor=1.0, spots=THRESHOLDS)
        McsCmd.McsCmd.flagSaturatedSpots(cmdSet, FakeCmd(), 15272800, cmdSet.saturated)
        bcast = FakeCmd()
        cmdSet.actor.bcast = bcast
        cmdSet._makeImageHeader = lambda cmd: pyfits.Header()
        image = np.full(mask.shape, 1795, dtype='u2')

        with tempfile.TemporaryDirectory() as directory:
            fileIds = dict(filename=os.path.join(directory, 'PFSC15272800.fits'), pfsDay='2026-10-31', visit=152728,
                           frame=0, frameId=15272800)
            McsCmd.McsCmd.writeFITS(cmdSet, fileIds, pyfits.Header(), image, FakeCmd(), cmdSet.saturated)
            deadline = time.time() + 15
            while not any('took' in text for _, text in bcast.replies) and time.time() < deadline:
                time.sleep(0.05)
            with pyfits.open(fileIds['filename']) as hdus:
                names = [hdu.name for hdu in hdus]
                maskData, maskHeader = hdus['MASK'].data.copy(), hdus['MASK'].header.copy()
                spots = hdus['SPOTS'].data.copy()

        self.assertEqual(names, ['PRIMARY', 'IMAGE', 'SPOTS', 'MASK'])
        np.testing.assert_array_equal((maskData >> maskHeader['MP_SAT']) & 1, mask)
        self.assertTrue(maskHeader['SATKNOWN'])
        self.assertEqual(spots['flags'].tolist(), [0, PHOT, PHOT | CENT | SAT])
        self.assertEqual([level for level, _ in bcast.replies], ['inform', 'inform'])


if __name__ == '__main__':
    unittest.main()
