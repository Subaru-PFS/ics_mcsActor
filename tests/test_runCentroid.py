"""The exposure and centroid steps of the actor: which measurement each camera gets, what is kept of it, and
what is written."""
import types
import unittest
import unittest.mock

import numpy as np

import mcsActor.Commands.McsCmd as McsCmd
import mcsActor.mcsRoutines.mcsRoutines as mcsRoutines
import mcsActor.mcsRoutines.spotMeasurement as spotMeasurement
from pfs.utils.datamodel.mcs import MCSSpotFlags
from test_saturation import CONFIG as SATURATION
from test_spotMeasurement import CENT_PARMS, SHAPE, addSpots, gridPositions


class FakeCmd:
    """Keeps the replies of a command."""

    def __init__(self):
        self.cmd = types.SimpleNamespace(keywords=[])
        self.replies = []

    def _reply(self, level, text):
        self.replies.append((level, text))

    def debug(self, text):
        self._reply('debug', text)

    def inform(self, text):
        self._reply('inform', text)

    def warn(self, text):
        self._reply('warn', text)

    def fail(self, text):
        self._reply('fail', text)

    def finish(self, text):
        self._reply('finish', text)

    def failed(self):
        return [text for level, text in self.replies if level == 'fail']

    def isAlive(self):
        return not self.failed()

    def diag(self, text):
        self._reply('diag', text)


def runCentroid(image, cameraName, *, findThresh=None, centThresh=None, avBack=None):
    """Run McsCmd.runCentroid on a stand-in for the command set; returns it and the command."""
    owner = types.SimpleNamespace(actor=types.SimpleNamespace(image=image, cameraName=cameraName),
                                  findThresh=findThresh, centThresh=centThresh, avBack=avBack, centroids=None,
                                  nCentroid=None)
    cmd = FakeCmd()
    McsCmd.McsCmd.runCentroid(owner, cmd, CENT_PARMS)
    return owner, cmd


class RunCentroidTestCase(unittest.TestCase):

    def frame(self, seed):
        """uint16 frame at 1,795 ADU with noise and spots, and the positions of the spots."""
        rng = np.random.default_rng(seed=seed)
        positions = gridPositions(seed)
        image = np.rint(1795 + rng.normal(loc=0, scale=5.0, size=SHAPE)).astype('<i4')
        addSpots(image, positions)
        return image.astype('<u2'), positions

    def testCanonCamera(self):
        """The Canon camera gets the column-subtracted measurement, and its levels of this frame."""
        image, positions = self.frame(seed=1)
        owner, cmd = runCentroid(image, 'canon_50m')
        points, levels = spotMeasurement.measureSpots(image, CENT_PARMS)

        self.assertEqual(cmd.failed(), [])
        np.testing.assert_array_equal(owner.centroids, points)
        self.assertEqual(owner.nCentroid, len(positions))
        self.assertEqual((owner.findThresh, owner.centThresh, owner.avBack),
                         (levels['findThresh'], levels['centThresh'], levels['background']))
        self.assertTrue(np.all(np.isfinite(owner.centroids[:, 8])))

    def testBenchCamera(self):
        """The bench camera is measured as it is, with the thresholds it was given, and has no flux."""
        image, positions = self.frame(seed=2)
        owner, cmd = runCentroid(image, 'rmod_71m', findThresh=2000.0, centThresh=2000.0, avBack=1795.0)

        self.assertEqual(cmd.failed(), [])
        np.testing.assert_array_equal(owner.centroids,
                                      spotMeasurement.measureSpotsAsIs(image, CENT_PARMS, 2000.0, 2000.0, 1795.0))
        self.assertEqual((owner.findThresh, owner.centThresh, owner.avBack), (2000.0, 2000.0, 1795.0))
        self.assertEqual(owner.nCentroid, len(positions))
        self.assertTrue(np.all(np.isnan(owner.centroids[:, 8])))

    def testBenchThresholds(self):
        """The bench camera's thresholds come from findSigma and centSigma; findSigmaBckSub is the Canon's."""
        rng = np.random.default_rng(seed=4)
        image = np.rint(1795 + rng.normal(loc=0, scale=5.0, size=(600, 600))).astype('<u2')
        owner = types.SimpleNamespace(actor=types.SimpleNamespace(image=image), rotCent=(300.0, 300.0),
                                      centParms={**CENT_PARMS, 'threshSigma': 4})
        McsCmd.McsCmd.calcThresh(owner, FakeCmd(), 1, 0.0, 0.0, owner.centParms)

        self.assertEqual((owner.findThresh, owner.centThresh, owner.avBack),
                         mcsRoutines.getThreshBench(image, (300.0, 300.0), 4, CENT_PARMS['findSigma'],
                                                    CENT_PARMS['centSigma']))

    def testNoSpot(self):
        """A frame without a spot fails the command and keeps no centroid."""
        rng = np.random.default_rng(seed=3)
        image = np.rint(1795 + rng.normal(loc=0, scale=5.0, size=SHAPE)).astype('<u2')
        owner, cmd = runCentroid(image, 'canon_50m')

        self.assertEqual(len(cmd.failed()), 1)
        self.assertIsNone(owner.centroids)


class FakeDb:
    """Keeps what is inserted, by table."""

    def __init__(self):
        self.rows = {}

    def insert_kw(self, table, **values):
        self.rows[table] = values

    def insert_dataframe(self, table, frame):
        self.rows[table] = frame


TELESCOPE_INFO = dict(frameid=1527250000, visitid=15272500 // 100, exptime=4800.0, altitude=60.0, azimuth=180.0,
                      instrot=0.0, adc_pa=0.0, dome_temperature=1.0, dome_pressure=620.0, dome_humidity=10.0,
                      outside_temperature=1.0, outside_pressure=620.0, outside_humidity=10.0,
                      mcs_cover_temperature=1.0, mcs_m1_temperature=1.0, starttime='2026-12-04 00:00:00')


class WritersTestCase(unittest.TestCase):

    def testLabel(self):
        """Frames of the Canon camera are labelled 'windowedBckSub', those of the bench camera 'windowed'."""
        for cameraName, label in (('canon_50m', "'windowedBckSub'"), ('rmod_71m', "'windowed'")):
            db = FakeDb()
            owner = types.SimpleNamespace(actor=types.SimpleNamespace(cameraName=cameraName), cMethod='sep',
                                          connectToDB=lambda cmd: db, softwareVersions={})
            McsCmd.McsCmd._writeTelescopeInfo(owner, FakeCmd(), TELESCOPE_INFO)

            self.assertEqual(db.rows['mcs_exposure']['measurement_algorithm'], label)

    def testColumns(self):
        """mcs_data gets each column of the spots where it belongs, their flags, and the row of spot_id -1."""
        rng = np.random.default_rng(seed=5)
        image = np.rint(1795 + rng.normal(loc=0, scale=5.0, size=SHAPE)).astype('<i4')
        addSpots(image, gridPositions(seed=5))
        image = image.astype('<u2')
        points, levels = spotMeasurement.measureSpots(image, CENT_PARMS)
        db = FakeDb()
        owner = types.SimpleNamespace(connectToDB=lambda cmd: db)
        flags = np.arange(len(points), dtype='i4') % 16
        McsCmd.McsCmd._writeCentroids(owner, points, flags, 1527250000, 1)
        frame = db.rows['mcs_data']

        self.assertEqual(len(frame), len(points) + 1)
        self.assertEqual(frame.spot_id.iloc[-1], -1)
        written = frame.iloc[:-1]
        for column, k in (('spot_id', 0), ('mcs_center_x_pix', 1), ('mcs_center_y_pix', 2),
                          ('mcs_second_moment_x_pix', 3), ('mcs_second_moment_y_pix', 4),
                          ('mcs_second_moment_xy_pix', 5), ('bgvalue', 6), ('peakvalue', 7), ('flux', 8),
                          ('fluxerr', 9)):
            np.testing.assert_array_equal(written[column].to_numpy(dtype=float), points[:, k], err_msg=column)
        np.testing.assert_array_equal(written['flags'].to_numpy(), flags)
        self.assertEqual(frame['flags'].iloc[-1], int(MCSSpotFlags.NO_SAT_CHECK))


class Keywords(list):
    """The keywords of a command, by place or by name."""

    def __contains__(self, name):
        return any(key.name == name for key in self)

    def __getitem__(self, key):
        if isinstance(key, str):
            return next(k for k in self if k.name == key)
        return list.__getitem__(self, key)


class ExposeTestCase(unittest.TestCase):

    def testBenchCamera(self):
        """The bench camera's thresholds are computed from findSigma on the first frame, and its spots are
        measured with them; its saturation is not measured, and that is no warning."""
        rng = np.random.default_rng(seed=5)
        image = np.rint(1795 + rng.normal(loc=0, scale=5.0, size=(1400, 1400))).astype('<i4')
        xs, ys = np.meshgrid(np.arange(100, 1300, step=120), np.arange(100, 1300, step=120))
        positions = np.column_stack([xs.ravel(), ys.ravel()]) + rng.uniform(low=-0.5, high=0.5, size=(xs.size, 2))
        addSpots(image, positions)
        image = image.astype('<u2')
        owner = types.SimpleNamespace(
            expTime=4800.0, prevExpTime=4800.0, findThresh=None, centThresh=None, avBack=None, centroids=None,
            nCentroid=None, centParms={**CENT_PARMS, 'threshSigma': 4}, rotCent=(700.0, 700.0),
            actor=types.SimpleNamespace(cameraName='rmod_71m', actorConfig=dict(saturation=SATURATION),
                                        camera=types.SimpleNamespace(setExposureTime=lambda cmd, expTime: None)),
            _doExpose=lambda cmd, expTime, expType, frameId: (dict(filename='PFSC15272500.fits'), None, image),
            handleTelescopeGeometry=lambda cmd, filename, frameId, expTime: None,
            connectToDB=lambda cmd: None, getGeometry=lambda cmd: None, setCentroidParams=lambda cmd: None,
            dumpCentroidtoDB=lambda cmd, frameId, spotFlags: None,
            writeFITS=lambda fileIds, hdr, image, cmd, saturated: None)
        owner.calcThresh = lambda *args: McsCmd.McsCmd.calcThresh(owner, *args)
        owner.runCentroid = lambda *args: McsCmd.McsCmd.runCentroid(owner, *args)
        owner.measureSaturation = lambda *args: McsCmd.McsCmd.measureSaturation(owner, *args)
        owner.flagSaturatedSpots = lambda *args: McsCmd.McsCmd.flagSaturatedSpots(owner, *args)
        cmd = FakeCmd()
        cmd.cmd.keywords = Keywords([types.SimpleNamespace(name='object', values=[]),
                                     types.SimpleNamespace(name='expTime', values=[4.8])])
        with unittest.mock.patch.object(McsCmd.dbTools, 'loadTelescopeParametersFromDB', return_value=(30.0, 0.0)):
            McsCmd.McsCmd.expose(owner, cmd)
        thresholds = mcsRoutines.getThreshBench(image, (700.0, 700.0), 4, CENT_PARMS['findSigma'],
                                                CENT_PARMS['centSigma'])

        self.assertEqual(cmd.failed(), [])
        self.assertEqual((owner.findThresh, owner.centThresh, owner.avBack), thresholds)
        np.testing.assert_array_equal(owner.centroids,
                                      spotMeasurement.measureSpotsAsIs(image, CENT_PARMS, *thresholds))
        self.assertEqual(owner.nCentroid, len(positions))
        self.assertEqual(owner.spotFlags.tolist(), [int(MCSSpotFlags.NO_SAT_CHECK)] * len(positions))
        self.assertEqual([text for level, text in cmd.replies if level == 'warn'], [])

    def testNoCentroidAfterSpots(self):
        """A frame taken with noCentroid writes no spots of the frame before it into its SPOTS table."""
        image = np.zeros(SHAPE, dtype='<u2')
        spots = []
        owner = types.SimpleNamespace(
            expTime=1000.0, centroids=np.ones((5, len(spotMeasurement.SPOT_COLUMNS))),
            actor=types.SimpleNamespace(camera=types.SimpleNamespace(setExposureTime=lambda cmd, expTime: None),
                                        actorConfig=dict(saturation=SATURATION)),
            _doExpose=lambda cmd, expTime, expType, frameId: (dict(filename='PFSC15272501.fits'), None, image),
            handleTelescopeGeometry=lambda cmd, filename, frameId, expTime: None,
            connectToDB=lambda cmd: None, getGeometry=lambda cmd: None)
        owner.writeFITS = lambda fileIds, hdr, image, cmd, saturated: spots.append(
            len(McsCmd.McsCmd._makeSpotHDU(owner, cmd).data))
        owner.measureSaturation = lambda *args: McsCmd.McsCmd.measureSaturation(owner, *args)
        cmd = FakeCmd()
        cmd.cmd.keywords = Keywords([types.SimpleNamespace(name='object', values=[]),
                                     types.SimpleNamespace(name='expTime', values=[1.0]),
                                     types.SimpleNamespace(name='noCentroid', values=[])])
        with unittest.mock.patch.object(McsCmd.dbTools, 'loadTelescopeParametersFromDB', return_value=(30.0, 0.0)):
            McsCmd.McsCmd.expose(owner, cmd)

        self.assertEqual(cmd.failed(), [])
        self.assertEqual(spots, [0])


if __name__ == '__main__':
    unittest.main()
