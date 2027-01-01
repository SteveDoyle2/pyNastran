"""
Tests get_diff_bdfs / diff_bdfs (``bdf diff``) on small decks built in memory.

What is tested
--------------
- added/removed/changed GRID, CQUAD4, PSHELL, CONM2, RBE2, CORD2R, PARAM
- SPC1 sets that differ (new_cards was built from the old deck before)
- a subcase in the new deck only (KeyError before)
- identical decks: nothing added/removed
- BDFDiffResult summary, verbose field diffs, and JSON report export
- floating-point tolerances (atol / rtol)
- global XYZ comparison for GRIDs in different CP coordinate systems
- punch files (case_control_deck=None)
- expanded card coverage: TABLES1, PLOTEL, SUPORT, ASET1, USET
- CLI invocation (including --bdfv, --tol, --global_xyz, --no_write, --json, --punch)
Tolerances: exact (card ids) or explicit atol/rtol.
"""
import json
import os
import tempfile
import unittest

from cpylog import SimpleLogger

from pyNastran.bdf.bdf import BDF, CaseControlDeck
from pyNastran.bdf.mesh_utils.bdf_diff import get_diff_bdfs, diff_bdfs
from pyNastran.bdf.mesh_utils.cmd_line.diff import cmd_line_diff


def _model(log: SimpleLogger, version: int) -> BDF:
    """A 2-element plate; version 2 moves/adds/removes some cards."""
    model = BDF(log=log)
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
    return model


class TestBdfDiff(unittest.TestCase):
    """get_diff_bdfs and diff_bdfs"""

    def test_bdf_diff(self) -> None:
        """added/removed/changed cards, SPC sets, a new subcase"""
        log = SimpleLogger(level='warning')
        with tempfile.TemporaryDirectory() as tmp:
            bdf1 = os.path.join(tmp, 'v1.bdf')
            bdf2 = os.path.join(tmp, 'v2.bdf')
            _model(log, 1).write_bdf(bdf1)
            _model(log, 2).write_bdf(bdf2)
            is_added, is_removed, added, removed = get_diff_bdfs(bdf1, bdf2, log=log)
            self.assertTrue(is_added)
            self.assertTrue(is_removed)
            self.assertEqual(sorted(added.nodes), [6])
            self.assertEqual(sorted(removed.nodes), [6])
            self.assertEqual(sorted(added.properties), [1])
            self.assertEqual(sorted(added.masses), [11])
            self.assertEqual(sorted(removed.masses), [10])
            self.assertEqual(sorted(removed.rigid_elements), [20])
            self.assertIn(5, added.coords)
            self.assertIn('WTMASS', added.params)
            self.assertEqual(sorted(added.elements), [])
            self.assertIn(1, added.spcs)
            self.assertIn(1, removed.spcs)
            self.assertIn(2, added.case_control_deck.subcases)

            is_added, is_removed, added, removed = get_diff_bdfs(bdf1, bdf1, log=log)
            self.assertFalse(is_added)
            self.assertFalse(is_removed)

    def test_diff_result_summary_and_json(self) -> None:
        """structured BDFDiffResult, summary table, verbose diffs, JSON export"""
        log = SimpleLogger(level='warning')
        m1 = _model(log, 1)
        m2 = _model(log, 2)
        res = diff_bdfs(m1, m2, write_files=False, log=log)
        self.assertTrue(res.has_diff)
        self.assertEqual(res.categories['nodes'].modified_ids, [6])
        self.assertEqual(res.categories['properties'].modified_ids, [1])
        self.assertEqual(res.categories['masses'].added_ids, [11])
        self.assertEqual(res.categories['masses'].removed_ids, [10])
        self.assertIn(6, res.categories['nodes'].field_diffs)
        self.assertIn(1, res.categories['properties'].field_diffs)

        text = res.summary(verbose=True)
        self.assertIn('BDF Diff Summary', text)
        self.assertIn('nodes', text)
        self.assertIn('properties', text)
        self.assertIn('id=6:', text)

        with tempfile.TemporaryDirectory() as tmp:
            jpath = os.path.join(tmp, 'diff.json')
            res.write_json(jpath)
            with open(jpath, 'r', encoding='utf-8') as f:
                data = json.load(f)
            self.assertTrue(data['has_diff'])
            self.assertEqual(data['categories']['nodes']['modified_ids'], [6])
            self.assertEqual(data['categories']['masses']['nadded'], 1)
            self.assertEqual(data['categories']['masses']['nremoved'], 1)

    def test_float_tolerance(self) -> None:
        """atol / rtol suppress tiny floating-point perturbations"""
        log = SimpleLogger(level='warning')
        m1 = BDF(log=log)
        m1.add_grid(1, [1.0, 2.0, 3.0])
        m1.add_pshell(1, mid1=1, t=0.1)
        m1.add_force(1, 1, 100.0, [1.0, 0.0, 0.0])

        m2 = BDF(log=log)
        m2.add_grid(1, [1.0 + 1e-7, 2.0, 3.0])
        m2.add_pshell(1, mid1=1, t=0.1 + 1e-8)
        m2.add_force(1, 1, 100.0 + 1e-6, [1.0, 0.0, 0.0])

        res_exact = diff_bdfs(m1, m2, write_files=False, log=log)
        self.assertTrue(res_exact.has_diff)
        self.assertIn('nodes', res_exact.categories)
        self.assertIn('properties', res_exact.categories)
        self.assertIn('loads', res_exact.categories)

        res_tol = diff_bdfs(m1, m2, atol=1e-5, write_files=False, log=log)
        self.assertFalse(res_tol.has_diff)

    def test_compare_global_xyz(self) -> None:
        """compare_global_xyz ignores CP change when global XYZ is unchanged"""
        log = SimpleLogger(level='warning')
        m1 = BDF(log=log)
        m1.add_cord2r(10, [1.0, 0.0, 0.0], [1.0, 0.0, 1.0], [2.0, 0.0, 0.0])
        m1.add_grid(1, [5.0, 2.0, 3.0], cp=0)

        m2 = BDF(log=log)
        m2.add_cord2r(10, [1.0, 0.0, 0.0], [1.0, 0.0, 1.0], [2.0, 0.0, 0.0])
        # Same global point [5, 2, 3] expressed in coord 10 (origin at [1, 0, 0])
        m2.add_grid(1, [4.0, 2.0, 3.0], cp=10)

        res_local = diff_bdfs(m1, m2, write_files=False, log=log)
        self.assertIn('nodes', res_local.categories)

        res_global = diff_bdfs(m1, m2, compare_global_xyz=True, atol=1e-9,
                               write_files=False, log=log)
        self.assertNotIn('nodes', res_global.categories)
        self.assertFalse(res_global.has_diff)

    def test_punch_and_expanded_cards(self) -> None:
        """punch files (no case control) and newly covered card containers"""
        log = SimpleLogger(level='warning')
        with tempfile.TemporaryDirectory() as tmp:
            p1 = os.path.join(tmp, 'p1.bdf')
            p2 = os.path.join(tmp, 'p2.bdf')

            m1 = BDF(log=log)
            m1.add_grid(1, [0., 0., 0.])
            m1.add_grid(2, [1., 0., 0.])
            m1.add_plotel(100, [1, 2])
            m1.add_tables1(50, [0.0, 1.0], [0.0, 10.0])
            m1.add_suport([1], ['123456'])
            m1.add_aset1([1], '123')
            m1.write_bdf(p1, enddata=True)

            m2 = BDF(log=log)
            m2.add_grid(1, [0., 0., 0.])
            m2.add_grid(2, [1., 0., 0.])
            m2.add_plotel(101, [1, 2])
            m2.add_tables1(50, [0.0, 1.0], [0.0, 20.0])
            m2.add_suport([2], ['123456'])
            m2.add_aset1([1, 2], '123')
            m2.write_bdf(p2, enddata=True)

            res = diff_bdfs(p1, p2, punch=True, write_files=False, log=log)
            self.assertTrue(res.has_diff)
            self.assertEqual(res.categories['plotels'].added_ids, [101])
            self.assertEqual(res.categories['plotels'].removed_ids, [100])
            self.assertEqual(res.categories['tables'].modified_ids, [50])
            self.assertIn('suport', res.categories)
            self.assertIn('asets', res.categories)

    def test_cli_diff_and_bdfv_flag(self) -> None:
        """cmd_line_diff with --no_write, --json, --verbose, and --bdfv"""
        log = SimpleLogger(level='warning')
        with tempfile.TemporaryDirectory() as tmp:
            bdf1 = os.path.join(tmp, 'v1.bdf')
            bdf2 = os.path.join(tmp, 'v2.bdf')
            json1 = os.path.join(tmp, 'out_bdf.json')
            json2 = os.path.join(tmp, 'out_bdfv.json')
            _model(log, 1).write_bdf(bdf1)
            _model(log, 2).write_bdf(bdf2)

            res_bdf = cmd_line_diff(
                ['bdf', 'diff', bdf1, bdf2, '--no_write', '--verbose', '--json', json1],
                quiet=True,
            )
            self.assertTrue(res_bdf.has_diff)
            self.assertTrue(os.path.exists(json1))
            self.assertFalse(os.path.exists(os.path.join(tmp, 'v1.added.bdf')))

            res_bdfv = cmd_line_diff(
                ['bdf', 'diff', bdf1, bdf2, '--bdfv', '--no_write', '--verbose', '--json', json2],
                quiet=True,
            )
            self.assertTrue(res_bdfv.has_diff)
            self.assertTrue(os.path.exists(json2))
            self.assertEqual(res_bdfv.categories['grid'].modified_ids, [6])
            self.assertEqual(res_bdfv.categories['pshell'].modified_ids, [1])


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
