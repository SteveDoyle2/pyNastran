"""
Tests vectorized ``pyNastran.bdfv.mesh_utils.bdf_diff`` (``diff_bdfs`` & ``get_diff_bdfs``).
"""
import os
import tempfile
import unittest

import numpy as np
from cpylog import SimpleLogger

from pyNastran.bdf.bdf import BDF as LegacyBDF, CaseControlDeck
from pyNastran.bdfv.mesh_utils.bdf_diff import diff_bdfs, get_diff_bdfs


def _write_plate_model(path: str, log: SimpleLogger, version: int) -> None:
    model = LegacyBDF(log=log)
    model.sol = 101
    lines = ['SUBCASE 1', '  SPC = 1', 'BEGIN BULK']
    if version == 2:
        lines = ['SUBCASE 1', '  SPC = 1', 'SUBCASE 2', '  SPC = 1', 'BEGIN BULK']
    model.case_control_deck = CaseControlDeck(lines, log=log)
    for nid, xyz in enumerate([[0., 0., 0.], [1., 0., 0.], [2., 0., 0.],
                               [0., 1., 0.], [1., 1., 0.], [2., 1., 0.]], start=1):
        if version == 2 and nid == 6:
            xyz = [2., 1.5, 0.]
        model.add_grid(nid, xyz)
    model.add_cquad4(1, 1, [1, 2, 5, 4])
    model.add_cquad4(2, 1, [2, 3, 6, 5])
    model.add_pshell(1, mid1=1, t=0.1 if version == 1 else 0.2)
    model.add_mat1(1, 3.0e7, None, 0.3)
    model.add_spc1(1, '123456', [1, 4] if version == 1 else [1])
    if version == 1:
        model.add_conm2(10, 3, 1.0)
        model.add_rbe2(20, 3, '123456', [6])
    else:
        model.add_conm2(11, 3, 1.0)
        model.add_cord2r(5, [0., 0., 0.], [0., 0., 1.], [1., 0., 0.])
        model.add_param('WTMASS', 0.00259)
    model.write_bdf(path)


class TestBdfvDiff(unittest.TestCase):
    """Vectorized bdfv diff_bdfs / get_diff_bdfs"""

    def test_bdfv_diff_basic(self) -> None:
        log = SimpleLogger(level='warning')
        with tempfile.TemporaryDirectory() as tmp:
            bdf1 = os.path.join(tmp, 'v1.bdf')
            bdf2 = os.path.join(tmp, 'v2.bdf')
            _write_plate_model(bdf1, log, 1)
            _write_plate_model(bdf2, log, 2)

            is_added, is_removed, added, removed = get_diff_bdfs(bdf1, bdf2, log=log)
            self.assertTrue(is_added)
            self.assertTrue(is_removed)
            np.testing.assert_array_equal(added.grid.node_id, [6])
            np.testing.assert_array_equal(removed.grid.node_id, [6])
            np.testing.assert_array_equal(added.pshell.property_id, [1])
            np.testing.assert_array_equal(removed.pshell.property_id, [1])
            np.testing.assert_array_equal(added.conm2.element_id, [11])
            np.testing.assert_array_equal(removed.conm2.element_id, [10])
            np.testing.assert_array_equal(removed.rbe2.element_id, [20])
            self.assertIn(5, added.coord.coord_id)
            self.assertIn('WTMASS', added.params)
            self.assertEqual(added.cquad4.n, 0)
            self.assertEqual(removed.cquad4.n, 0)
            self.assertEqual(added.spc1.n, 1)
            self.assertEqual(removed.spc1.n, 1)
            self.assertIn(2, added.case_control_deck.subcases)

            # Identical decks -> no diff
            res_same = diff_bdfs(bdf1, bdf1, write_files=False, log=log)
            self.assertFalse(res_same.has_diff)

    def test_bdfv_diff_tolerance_and_global_xyz(self) -> None:
        log = SimpleLogger(level='warning')
        with tempfile.TemporaryDirectory() as tmp:
            bdf1 = os.path.join(tmp, 't1.bdf')
            bdf2 = os.path.join(tmp, 't2.bdf')

            m1 = LegacyBDF(log=log)
            m1.add_cord2r(10, [1.0, 0.0, 0.0], [1.0, 0.0, 1.0], [2.0, 0.0, 0.0])
            m1.add_grid(1, [5.0, 2.0, 3.0], cp=0)
            m1.add_pshell(1, mid1=1, t=0.1)
            m1.add_mat1(1, 3.0e7, None, 0.3)
            m1.write_bdf(bdf1, size=16)

            m2 = LegacyBDF(log=log)
            m2.add_cord2r(10, [1.0, 0.0, 0.0], [1.0, 0.0, 1.0], [2.0, 0.0, 0.0])
            m2.add_grid(1, [4.0 + 1e-7, 2.0, 3.0], cp=10)
            m2.add_pshell(1, mid1=1, t=0.1 + 1e-8)
            m2.add_mat1(1, 3.0e7, None, 0.3)
            m2.write_bdf(bdf2, size=16)

            res_strict = diff_bdfs(bdf1, bdf2, punch=True, write_files=False, log=log)
            self.assertTrue(res_strict.has_diff)
            self.assertIn('grid', res_strict.categories)
            self.assertIn('pshell', res_strict.categories)

            res_global = diff_bdfs(bdf1, bdf2, punch=True, compare_global_xyz=True,
                                   atol=1e-5, write_files=False, log=log)
            self.assertFalse(res_global.has_diff)

    def test_bdfv_diff_ragged_and_duplicate_ids(self) -> None:
        """PCOMP (ragged layers) and duplicate-SID FORCE cards"""
        log = SimpleLogger(level='warning')
        with tempfile.TemporaryDirectory() as tmp:
            bdf1 = os.path.join(tmp, 'r1.bdf')
            bdf2 = os.path.join(tmp, 'r2.bdf')

            m1 = LegacyBDF(log=log)
            m1.add_grid(1, [0., 0., 0.])
            m1.add_mat1(1, 1e7, None, 0.3)
            m1.add_pcomp(1, [1, 1], [0.1, 0.1], [0.0, 90.0])
            m1.add_force(1, 1, 10.0, [1., 0., 0.])
            m1.add_force(1, 1, 20.0, [0., 1., 0.])
            m1.write_bdf(bdf1)

            m2 = LegacyBDF(log=log)
            m2.add_grid(1, [0., 0., 0.])
            m2.add_mat1(1, 1e7, None, 0.3)
            m2.add_pcomp(1, [1, 1], [0.1, 0.15], [0.0, 90.0])
            # Reorder first two forces and change the second magnitude
            m2.add_force(1, 1, 25.0, [0., 1., 0.])
            m2.add_force(1, 1, 10.0, [1., 0., 0.])
            m2.write_bdf(bdf2)

            res = diff_bdfs(bdf1, bdf2, punch=True, write_files=False, log=log)
            self.assertTrue(res.has_diff)
            self.assertEqual(res.categories['pcomp'].modified_ids, [1])
            self.assertEqual(res.categories['force'].modified_ids, [1])
            # Only the changed force (20 -> 25) should be in added/removed
            self.assertEqual(res.added_model.force.n, 1)
            self.assertEqual(res.removed_model.force.n, 1)
            np.testing.assert_allclose(res.added_model.force.mag, [25.0])
            np.testing.assert_allclose(res.removed_model.force.mag, [20.0])

    def test_bdfv_diff_include_geometry(self) -> None:
        """include_geometry=True returns self-contained added/removed/modified bdfv.BDFs"""
        log = SimpleLogger(level='warning')
        with tempfile.TemporaryDirectory() as tmp:
            bdf1 = os.path.join(tmp, 'v1.bdf')
            bdf2 = os.path.join(tmp, 'v2.bdf')
            _write_plate_model(bdf1, log, 1)
            _write_plate_model(bdf2, log, 2)

            res = diff_bdfs(bdf1, bdf2, include_geometry=True, write_files=False, log=log)
            self.assertIsNotNone(res.added_geometry)
            self.assertIsNotNone(res.removed_geometry)
            self.assertIsNotNone(res.modified_geometry)

            # Added geometry has CONM2 11 AND its referenced GRID 3
            np.testing.assert_array_equal(res.added_geometry.conm2.element_id, [11])
            self.assertIn(3, res.added_geometry.grid.node_id)

            # Removed geometry has CONM2 10, RBE2 20 AND their referenced GRIDs (3, 6)
            np.testing.assert_array_equal(res.removed_geometry.conm2.element_id, [10])
            np.testing.assert_array_equal(res.removed_geometry.rbe2.element_id, [20])
            self.assertIn(3, res.removed_geometry.grid.node_id)
            self.assertIn(6, res.removed_geometry.grid.node_id)

            # Modified geometry has CQUAD4s referencing modified PSHELL 1 + moved GRID 6 + all their nodes
            np.testing.assert_array_equal(res.modified_geometry.cquad4.element_id, [1, 2])
            self.assertEqual(res.modified_geometry.grid.n, 6)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
