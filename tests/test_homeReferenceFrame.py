"""McsCmd making its last frame identified the home reference, and returning to the XML frame.

Run on the instdata calibration model, with the database, the butler and the command faked.
"""
import logging
import os
import pathlib
import sys
import types
import unittest
from unittest import mock

import numpy as np
import pandas as pd

import mcsActor                                                                                  # noqa: E402

# the compiled centroid module, which these tests do not use
_windowedCentroid = types.ModuleType('mcsActor.windowedCentroid')
_windowedCentroid.centroid = types.ModuleType('mcsActor.windowedCentroid.centroid')
sys.modules.setdefault('mcsActor.windowedCentroid', _windowedCentroid)
sys.modules.setdefault('mcsActor.windowedCentroid.centroid', _windowedCentroid.centroid)
mcsActor.windowedCentroid = sys.modules['mcsActor.windowedCentroid']

from mcsActor.Commands.McsCmd import McsCmd                                                   # noqa: E402
from ics.cobraCharmer import homeReference as homeRef                                         # noqa: E402
from ics.cobraCharmer import pfiDesign                                                        # noqa: E402

FRAME = 12345600
FIDUCIAL = 300 + 0j


def homeTransform():
    """XML frame -> frame of the home frame: 30 um in x, 20 um in y, 2e-4 rad, scale 1.0001."""
    c, s = 200 * 1.0001 * np.cos(2e-4), 200 * 1.0001 * np.sin(2e-4)
    return homeRef.PolyTransform(np.array([0.03, -s, c, 0, 0, 0]), np.array([0.02, c, s, 0, 0, 0]), 2)


class FakeDb:
    def __init__(self):
        self.rows = []

    def insert_kw(self, table, **row):
        self.rows.append((table, row))


class FakeCmd:
    def __init__(self, **keywords):
        self.cmd = types.SimpleNamespace(keywords={k: types.SimpleNamespace(values=[v])
                                                   for k, v in keywords.items()})
        self.replies = []

    def inform(self, text):
        self.replies.append(text)

    warn = finish = debug = inform

    def fail(self, text):
        self.replies.append(('fail', text))

    @property
    def failed(self):
        return any(isinstance(r, tuple) for r in self.replies)


class HomeReferenceFrameTestCase(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        xml = pathlib.Path(os.environ['PFS_INSTDATA_DIR']) / 'data/pfi/modules/ALL/ALL.xml'
        cls.model = pfiDesign.PFIDesign(xml)
        cls.xmlCenters = cls.model.centers.copy()
        n = cls.model.nCobras
        cls.dots = pd.DataFrame(dict(spotId=np.arange(n), x=cls.xmlCenters.real + 1.0,
                                     y=cls.xmlCenters.imag, r=np.full(n, 0.75)))
        invisible = (cls.model.status & cls.model.COBRA_INVISIBLE_MASK) != 0
        cls.lit = cls.model.hasFiberReference & ~invisible
        cls.parked = cls.lit & ((cls.model.status & cls.model.COBRA_OK_MASK) == 0)

    def setUp(self):
        mcs = McsCmd.__new__(McsCmd)
        mcs.actor = types.SimpleNamespace(actorConfig={})
        mcs.logger = logging.getLogger('test')
        mcs.calibModel = self.model
        mcs.geometrySet = True
        mcs.butler = types.SimpleNamespace(get=lambda *args, **kwargs: self.dots)
        mcs.fids = pd.DataFrame(dict(x_mm=[FIDUCIAL.real], y_mm=[FIDUCIAL.imag]))
        self.db = FakeDb()
        mcs.connectToDB = lambda cmd=None: self.db
        mcs.resetHomeReference(FakeCmd())
        self.mcs = mcs

    def tearDown(self):
        self.model.resetHomeReference()

    def identified(self, frameId, spots):
        """mcs as after identifying frame `frameId` made of `spots` (mm) and a fiducial fibre."""
        spots = np.append(spots, FIDUCIAL)
        self.mcs.mmCentroids = np.column_stack([np.arange(len(spots)), spots.real, spots.imag])
        self.mcs.lastFrameId = frameId

    def homeSpots(self):
        return homeTransform()(self.model.fiberReference[self.lit])

    def assertXmlFrame(self):
        self.assertIsNone(self.model.homeReferenceTransform)
        np.testing.assert_array_equal(self.model.centers, self.xmlCenters)
        np.testing.assert_array_equal(self.mcs.centrePos[:, 1] + 1j * self.mcs.centrePos[:, 2], self.xmlCenters)
        np.testing.assert_array_equal(self.mcs.dotPos[:, 1] + 1j * self.mcs.dotPos[:, 2], self.xmlCenters + 1.0)

    def testRefreshAndReset(self):
        T = homeTransform()
        spots = self.homeSpots()
        self.identified(FRAME, spots)
        cmd = FakeCmd(refresh=None, frameId=FRAME)
        self.mcs.homeReferenceStatus(cmd)
        self.assertFalse(cmd.failed, cmd.replies)
        self.assertIn(f'frame of home reference {FRAME}', cmd.replies[-1])

        (table, row), = self.db.rows
        self.assertEqual(table, 'mcs_home_reference')
        self.assertTrue(row['validated'])
        self.assertEqual(row['mcs_frame_id'], FRAME)
        self.assertEqual(row['n_matched'], row['n_working'])

        np.testing.assert_allclose(self.model.centers, T(self.xmlCenters), atol=1e-6)
        np.testing.assert_allclose(self.mcs.centrePos[:, 1] + 1j * self.mcs.centrePos[:, 2], T(self.xmlCenters),
                                   atol=1e-6)
        np.testing.assert_allclose(self.mcs.dotPos[:, 1] + 1j * self.mcs.dotPos[:, 2], T(self.xmlCenters + 1.0),
                                   atol=1e-6)
        self.assertIsNone(self.mcs.adjacentCobras)
        np.testing.assert_array_equal(self.mcs.parkedIds, np.flatnonzero(self.parked) + 1)
        np.testing.assert_allclose(self.mcs.parkedPos, T(self.model.fiberReference[self.parked]), atol=1e-9)

        cmd = FakeCmd(reset=None)
        self.mcs.homeReferenceStatus(cmd)
        self.assertIn('XML frame', cmd.replies[-1])
        self.assertXmlFrame()
        np.testing.assert_allclose(self.mcs.parkedPos, self.model.geoCenters[self.mcs.parkedIds - 1])

    def testOnlyTheLastFrameIdentified(self):
        self.identified(FRAME, self.homeSpots())
        cmd = FakeCmd(refresh=None, frameId=FRAME - 1)
        self.mcs.homeReferenceStatus(cmd)
        self.assertTrue(cmd.failed)
        self.assertIn(f'the last frame identified is {FRAME}', cmd.replies[-1][1])
        self.assertEqual(self.db.rows, [])
        self.assertXmlFrame()

    def testRefusedFrameIsRecorded(self):
        """A frame where half the cobras are away from home is recorded, not validated, and fails."""
        spots = self.homeSpots()
        spots[::2] += 1.0
        self.identified(FRAME, spots)
        cmd = FakeCmd(refresh=None, frameId=FRAME)
        self.mcs.homeReferenceStatus(cmd)
        self.assertTrue(cmd.failed)
        self.assertIn('working cobras matched', cmd.replies[-1][1])
        (table, row), = self.db.rows
        self.assertFalse(row['validated'])
        self.assertXmlFrame()

    def testParkedKeepTheirSpotOnlyInAReference(self):
        """Without a home reference the fibre identification is fibreId; with one, fibreIdKeepingParked."""
        n = self.model.nCobras
        calls = []

        def fibreId(*args, **kwargs):
            calls.append('fibreId')
            return np.zeros((n, 4)), [], 0

        def fibreIdKeepingParked(*args, **kwargs):
            calls.append('fibreIdKeepingParked')
            return np.zeros((n, 4)), 0, 0

        self.mcs.centroids = np.zeros((3, 3))
        self.mcs.spotFlags = np.zeros(len(self.mcs.centroids), dtype=int)
        self.mcs.pfiTrans = types.SimpleNamespace(mcsToPfi=lambda x, y: (x, y))
        self.mcs.fMethod = 'target'
        self.mcs.prevPos = None
        self.mcs.invisible = np.zeros(n, bool)
        with mock.patch.multiple('mcsActor.Commands.McsCmd.mcsTools', fibreId=fibreId,
                                 fibreIdKeepingParked=fibreIdKeepingParked), \
                mock.patch.multiple('mcsActor.Commands.McsCmd.dbTools',
                                    loadTargetsFromDB=lambda db, f: np.array([[1, 0.0, 0.0]]),
                                    writeMatchesToDB=lambda *a: None):
            self.mcs.fibreID(FakeCmd(), FRAME - 100, 0, 0)
            self.identified(FRAME, self.homeSpots())
            self.mcs.homeReferenceStatus(FakeCmd(refresh=None, frameId=FRAME))
            self.mcs.fibreID(FakeCmd(), FRAME + 1, 0, 0)
            self.mcs.homeReferenceStatus(FakeCmd(reset=None))
            self.mcs.fibreID(FakeCmd(), FRAME + 2, 0, 0)
        self.assertEqual(calls, ['fibreId', 'fibreIdKeepingParked', 'fibreId'])


if __name__ == '__main__':
    unittest.main()
