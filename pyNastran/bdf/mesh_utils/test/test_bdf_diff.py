"""
Tests get_diff_bdfs (``bdf diff``) on two small decks built in memory.

What is tested
--------------
- added/removed/changed GRID, CQUAD4, PSHELL, CONM2, RBE2, CORD2R, PARAM
- SPC1 sets that differ (new_cards was built from the old deck before)
- a subcase in the new deck only (KeyError before)
- identical decks: nothing added/removed
Tolerances: exact (card ids).
"""
import os
import tempfile
import unittest

from cpylog import SimpleLogger

from pyNastran.bdf.bdf import BDF, CaseControlDeck
from pyNastran.bdf.mesh_utils.bdf_diff import get_diff_bdfs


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
    """get_diff_bdfs"""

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


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
