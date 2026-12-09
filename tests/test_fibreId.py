"""Spot-to-cobra matching on small synthetic cobra layouts."""
import unittest

import numpy as np

import mcsActor.mcsRoutines.mcsRoutines as mcsRoutines

ARM = 4.7  # mm, L1+L2 of every synthetic cobra


def layout(centres):
    """Geometry arguments of fibreId for cobras at `centres` (mm), all with arm length ARM."""
    nCobra = len(centres)
    centrePos = np.column_stack([np.arange(nCobra), centres])
    armLength = np.full(nCobra, ARM)
    adjacent = mcsRoutines.makeAdjacentList(centrePos, armLength)
    fids = dict(fiducialId=np.array([1]), x_mm=np.array([500.]), y_mm=np.array([500.]))
    return centrePos, armLength, fids, np.zeros((nCobra, 4)), np.arange(nCobra), adjacent


def match(centres, targets, spots, invisible=None):
    """cobra index -> (spot_id, flags) from fibreId; spot k has spot_id 100+k."""
    centrePos, armLength, fids, dotPos, goodIdx, adjacent = layout(np.asarray(centres, dtype=float))
    points = np.column_stack([100 + np.arange(len(spots)), np.asarray(spots, dtype=float)])
    tarPos = np.column_stack([np.arange(len(targets)), np.asarray(targets, dtype=float)])
    cobraMatch, _, nAmbiguous = mcsRoutines.fibreId(points, centrePos, armLength, tarPos, fids, dotPos,
                                                    goodIdx, adjacent, 'target', invisible=invisible)
    assert nAmbiguous == 0
    return {i: (int(row[1]), int(row[4])) for i, row in enumerate(cobraMatch)}


def unassigned(nPoints, nCobras, potCobraMatch, potPointMatch):
    """lastPassDist's list arguments with every point and cobra unassigned."""
    return [], list(range(nCobras)), [], list(range(nPoints)), potCobraMatch, potPointMatch


class FibreIdTestCase(unittest.TestCase):

    def testSpotsAtTargets(self):
        """Every cobra finds the spot on its target."""
        rng = np.random.default_rng(0)
        centres = [(8. * i + 4. * (j % 2), 6.93 * j) for j in range(3) for i in range(4)]
        radius, angle = rng.uniform(0.5, ARM, len(centres)), rng.uniform(0, 2 * np.pi, len(centres))
        targets = np.array(centres) + np.column_stack([radius * np.cos(angle), radius * np.sin(angle)])
        spots = targets + rng.normal(0, 0.005, targets.shape)

        self.assertEqual({i: s for i, (s, _) in match(centres, targets, spots).items()},
                         {i: 100 + i for i in range(len(centres))})

    def testOvershootKeptByItsCobra(self):
        """A spot 0.15 mm beyond its cobra's arm length still goes to that cobra, not the neighbour."""
        centres = [(0., 0.), (8., 0.)]
        targets = [(ARM, 0.), (11., 0.)]
        spots = [(ARM + 0.15, 0.), (11., 0.)]

        self.assertEqual({i: s for i, (s, _) in match(centres, targets, spots).items()}, {0: 100, 1: 101})

    def testDotCleanupKeepsOtherCandidates(self):
        """A cobra with no candidate is removed from the points' candidate lists, and nothing else is."""
        adjacent = [(np.array([1, 2]),), (np.array([0, 2]),), (np.array([0, 1]),)]
        potPointMatch = [[1, 2], [], [2]]
        potCobraMatch = [[], [0], [0, 2]]
        result = mcsRoutines.secondPass([], [0, 1, 2], [], [], [1, 2], potCobraMatch, potPointMatch,
                                        adjacent, np.zeros(3, dtype=int), 0)
        dotCobras, potPointMatch = result[2], result[6]

        self.assertEqual(dotCobras, [1])
        self.assertEqual(potPointMatch[0], [1, 2])

    def testLastPassAfterSingles(self):
        """Pairs taken by distance resolve to the right points once a single-candidate point is assigned."""
        points = np.array([[0, 0., 0.], [1, 2., 0.], [2, 1., 0.]])
        targets = np.array([[1, 0., 0.], [2, 1., 0.], [3, 2., 0.]])
        lists = unassigned(3, 3, [[0], [1, 2], [1, 2]], [[0], [1, 2], [1, 2]])
        result = mcsRoutines.lastPassDist(*lists, points, targets, None, None, 't', np.zeros(3, dtype=int), 0,
                                          np.arange(3))

        self.assertEqual(result[5], [[0], [2], [1]])

    def testLastPassWithNothingLeft(self):
        """lastPassDist accepts empty point or cobra lists."""
        points = np.array([[0, 0., 0.], [1, 1., 0.]])
        for nPoints, nCobras in ((0, 2), (2, 0), (0, 0)):
            lists = unassigned(nPoints, nCobras, [[0], [1]], [[0], [1]])
            mcsRoutines.lastPassDist(*lists, points, points, None, None, 't', np.zeros(2, dtype=int), 0,
                                     np.arange(2))


    def testParkedSpotKeptByBrokenCobra(self):
        """A broken cobra's parked spot inside a hidden neighbour's patrol: with the broken cobra targeted at its
        centre the neighbour takes it; targeted at where it is parked, the broken cobra keeps it."""
        centres = [(0., 0.), (8., 0.)]           # 0: working, hidden behind its dot; 1: broken
        parked = (3.4, 0.)                       # 4.6 mm from cobra 1's centre, inside cobra 0's patrol
        spots = [parked]
        working = (2.5, 0.)

        self.assertEqual(match(centres, [working, centres[1]], spots)[0][0], 100)
        result = match(centres, [working, parked], spots)
        self.assertEqual((result[0][0], result[1][0]), (-1, 100))

    def testInvisibleCobraNotMatched(self):
        """A cobra flagged invisible takes no spot, even the only one in its patrol."""
        centres = [(0., 0.), (20., 0.)]
        spots = [(1., 0.), (21., 0.)]
        targets = [(1., 0.), (21., 0.)]

        result = match(centres, targets, spots, invisible=np.array([True, False]))
        self.assertEqual((result[0][0], result[1][0]), (-1, 101))

    def testInvisibleCobraLeavesSpotToNeighbour(self):
        """A spot in the patrols of an invisible cobra and of a working one goes to the working one."""
        centres = [(0., 0.), (8., 0.)]
        spots = [(4., 0.)]
        targets = [(4., 0.), (12., 0.)]          # the invisible cobra is targeted right at the spot

        result = match(centres, targets, spots, invisible=np.array([True, False]))
        self.assertEqual((result[0][0], result[1][0]), (-1, 100))


class ParkedTargetsTestCase(unittest.TestCase):

    def testReplacedByCobraId(self):
        """Targets are replaced by cobra id, whatever the row order; ids absent from the table are skipped."""
        tarPos = np.array([[3, 30., 0.], [1, 10., 0.], [2, 20., 0.]])
        targets, n = mcsRoutines.withParkedTargets(tarPos, np.array([1, 5]), np.array([1. + 1j, 5. + 5j]))

        self.assertEqual(n, 1)
        np.testing.assert_array_equal(targets, [[3, 30., 0.], [1, 1., 1.], [2, 20., 0.]])
        np.testing.assert_array_equal(tarPos[1], [1, 10., 0.])

    def testFromModelToMatch(self):
        """The McsCmd chain: parked and invisible cobras read from the model, targets overridden by cobra id,
        fibreId run with the invisible mask."""
        class Design:
            COBRA_OK_MASK, COBRA_INVISIBLE_MASK = 0x1, 0x2
            status = np.array([0x1, 0xc, 0x2])      # working; broken, parked at x=3.4; invisible
            hasGeomCenter = np.array([False, True, False])
            geoCenters = np.array([np.nan, 3.4 + 0j, np.nan])

        centrePos, armLength, fids, dotPos, goodIdx, adjacent = layout(np.array([[0., 0.], [8., 0.], [-8., 0.]]))
        # cobra_target rows (cobra id, x, y), out of order; fps writes the broken cobra's centre
        tarPos = np.array([[3, -8., 0.], [1, 2.5, 0.], [2, 8., 0.]])
        targets, n = mcsRoutines.withParkedTargets(tarPos, *mcsRoutines.parkedTargets(Design))
        targets = targets[np.argsort(targets[:, 0])]
        targets[:, 0] -= 1
        # the parked spot, inside the hidden working cobra's patrol; a stray spot only the invisible cobra reaches
        points = np.array([[100, 3.4, 0.], [101, -11., 0.]])
        cobraMatch, _, nAmbiguous = mcsRoutines.fibreId(points, centrePos, armLength, targets, fids, dotPos,
                                                        goodIdx, adjacent, 'target',
                                                        invisible=mcsRoutines.invisibleCobras(Design))
        self.assertEqual((n, nAmbiguous), (1, 0))
        self.assertEqual([int(s) for s in cobraMatch[:, 1]], [-1, 100, -1])

    def testNoGeometryCenterInModel(self):
        """A model without Geometry_center gives no parked cobra."""
        class Design:
            COBRA_OK_MASK, COBRA_INVISIBLE_MASK = 0x1, 0x2
            status = np.array([0x1, 0xc])

        ids, positions = mcsRoutines.parkedTargets(Design)
        self.assertEqual((len(ids), len(positions)), (0, 0))

    def testParkedAndInvisibleFromStatus(self):
        """Parked: not OK, not invisible, with a Geometry_center.  Invisible: the invisible bit, whatever else."""
        class Design:
            COBRA_OK_MASK, COBRA_INVISIBLE_MASK = 0x1, 0x2
            status = np.array([0x1, 0x8, 0x12, 0x10, 0x42, 0xc])
            hasGeomCenter = np.array([False, True, True, True, True, False])
            geoCenters = np.arange(6) * (1 + 1j)

        ids, positions = mcsRoutines.parkedTargets(Design)
        np.testing.assert_array_equal(ids, [2, 4])
        np.testing.assert_array_equal(positions, [1 + 1j, 3 + 3j])
        np.testing.assert_array_equal(mcsRoutines.invisibleCobras(Design), [False, False, True, False, True, False])



class ParkedReservationTestCase(unittest.TestCase):
    """Cobra 0 working, hidden behind its dot and targeted next to the parked spot of cobra 1."""
    centres = np.array([[0., 0.], [8., 0.]])
    spot = (3.4, 0.)                             # 4.6 mm from cobra 1's centre, inside cobra 0's patrol

    def setUp(self):
        self.geometry = layout(self.centres)

    def matchKeeping(self, parkedPos, radius):
        centrePos, armLength, fids, dotPos, goodIdx, adjacent = self.geometry
        points = np.array([[100, *self.spot]])
        targets = np.array([[0, 3.45, 0.], [1, parkedPos.real, parkedPos.imag]])
        return mcsRoutines.fibreIdKeepingParked(points, centrePos, armLength, targets, fids, dotPos, goodIdx,
                                                adjacent, 'target', np.array([2]), np.array([parkedPos]), radius)

    def testWorkingTargetCloserTakesTheSpot(self):
        """Without the reservation the working cobra, targeted closer to the spot, takes it."""
        result = match(self.centres, [(3.45, 0.), (3.5, 0.)], [self.spot])
        self.assertEqual((result[0][0], result[1][0]), (100, -1))

    def testParkedCobraKeepsItsSpot(self):
        cobraMatch, nAmbiguous, nKept = self.matchKeeping(3.5 + 0j, 0.3)
        self.assertEqual((nAmbiguous, nKept), (0, 1))
        self.assertEqual([int(s) for s in cobraMatch[:, 1]], [-1, 100])
        np.testing.assert_allclose(cobraMatch[1, 2:], [3.4, 0., 1.])

    def testSpotBeyondTheRadiusNotReserved(self):
        cobraMatch, nAmbiguous, nKept = self.matchKeeping(3.8 + 0j, 0.3)
        self.assertEqual((nAmbiguous, nKept), (0, 0))
        self.assertEqual(int(cobraMatch[0, 1]), 100)

    def testParkedPositionsGiven(self):
        """Given positions replace the Geometry_center; NaN ones and invisible cobras are left out."""
        class Design:
            COBRA_OK_MASK, COBRA_INVISIBLE_MASK = 0x1, 0x2
            status = np.array([0x1, 0xc, 0xc, 0x42])
            hasGeomCenter = np.array([False, True, True, True])
            geoCenters = np.array([np.nan, 1 + 1j, 2 + 2j, 3 + 3j])

        ids, positions = mcsRoutines.parkedTargets(Design, positions=np.array([9, 5 + 5j, np.nan, 7 + 7j]))
        np.testing.assert_array_equal(ids, [2])
        np.testing.assert_array_equal(positions, [5 + 5j])


class HomeMatchesTestCase(unittest.TestCase):

    def testRows(self):
        ident = type('Ident', (), dict(spotIndex=np.array([1, -1, 0])))
        centroids = np.array([[200, 1., 2.], [201, 3., 4.]])
        dotPos = np.array([[0, 10., 10., 1.], [1, 20., 20., 1.], [2, 30., 30., 1.]])
        rows = mcsRoutines.homeMatches(ident, centroids, dotPos)
        np.testing.assert_array_equal(rows, [[1, 201, 3., 4., 1], [2, -1, 20., 20., 2], [3, 200, 1., 2., 1]])


if __name__ == '__main__':
    unittest.main()
