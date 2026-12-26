"""
Unit tests for ``pyNastran.bdfv.gui_plugins.mass_plugin``.

Covers:
 - ``_NumericTableItem`` sorting and flags
 - ``get_nsm_sets`` for both ``BDF`` and ``BDFv`` (with and without NSM/NSMADD)
 - ``expand_with_nodal_masses`` for both ``BDF`` and ``BDFv`` (CONM2, CMASS2, empty, no matches)
 - ``get_mass_summary`` for both ``BDF`` and ``BDFv`` (all, subset, empty, zero-mass, NO_MASS, NSM, nodal masses)
 - ``get_mass_breakdown`` for both ``BDF`` and ``BDFv`` across Property (PID), Material (MID),
   and Element Type modes, including direct-MID elements (CONROD), single- and multi-MID PCOMP,
   no-PID/no-MID masses, zero-mass elements, and empty/invalid element subsets
 - ``MassWindow`` and ``MassPlugin`` dialog/script behavior and error paths
"""
import os
import tempfile
import types
import unittest

import numpy as np
from qtpy.QtWidgets import QApplication, QTableWidgetItem, QWidget

from pyNastran.bdf.bdf import read_bdf
from pyNastran.bdf.mesh_utils.mass_properties import (
    mass_properties as mass_properties_bdf,
    mass_properties_nsm as mass_properties_nsm_bdf,
)
from pyNastran.bdfv.bdf import read_bdf as read_bdfv
from pyNastran.bdfv.mesh_utils.mass_properties import (
    mass_properties as mass_properties_bdfv,
)
from pyNastran.bdfv.gui_plugins.mass_plugin import (
    ALL_ELEMENTS,
    BREAKDOWN_MODES,
    MASS_HIGHLIGHT_NAME,
    SHOWN_ELEMENTS,
    MassPlugin,
    MassWindow,
    _NumericTableItem,
    expand_with_nodal_masses,
    get_mass_breakdown,
    get_mass_summary,
    get_nsm_sets,
)

# Model exercising:
# - CQUAD4 on PSHELL (MAT1 1, MID2=MAT1 2 -> multi-MID)
# - CQUAD4 on multi-MID PCOMP (MAT1 1 + MAT1 2)
# - CQUAD4 on single-MID PCOMP (MAT1 2)
# - CONROD with direct MID (MAT1 1, no PID)
# - CONM2 on node 6 (no PID, no MID)
# - CMASS2 between nodes 5 and 6 (2-node mass, no PID, no MID)
# - CQUAD4 on zero-density MAT1 3 (mass == 0 -> NaN CG)
# - PLOTEL (in NO_MASS)
# - NSM1 set 7 on PSHELL 1, NSM1 set 8 on PSHELL 1, NSMADD set 10 combining 7 & 8
RICH_DECK = """SOL 101
CEND
BEGIN BULK
GRID,1,,0.,0.,0.
GRID,2,,1.,0.,0.
GRID,3,,1.,1.,0.
GRID,4,,0.,1.,0.
GRID,5,,2.,0.,0.
GRID,6,,2.,1.,0.
GRID,7,,3.,0.,0.
GRID,8,,3.,1.,0.
GRID,9,,4.,0.,0.
GRID,10,,4.,1.,0.
CQUAD4,1,1,1,2,3,4
CQUAD4,2,2,2,5,6,3
CQUAD4,3,3,5,7,8,6
CQUAD4,4,4,7,9,10,8
CONROD,5,1,2,1,0.5
CONM2,100,6,,5.0
CMASS2,101,1.5,5,1,6,1
PLOTEL,200,1,2
PSHELL,1,1,0.1,2
PCOMP,2
,1,0.05,0.,YES,2,0.05,90.,YES
PCOMP,3
,2,0.1,0.,YES
PSHELL,4,3,0.1
MAT1,1,1.0e7,,0.3,0.1
MAT1,2,2.0e7,,0.3,0.2
MAT1,3,1.0e7,,0.3,0.0
NSM1,7,PSHELL,0.05,1
NSM1,8,PSHELL,0.02,1
NSMADD,10,7,8
ENDDATA
"""

EMPTY_NSM_DECK = """SOL 101
CEND
BEGIN BULK
GRID,1,,0.,0.,0.
GRID,2,,1.,0.,0.
GRID,3,,1.,1.,0.
GRID,4,,0.,1.,0.
CQUAD4,1,1,1,2,3,4
PSHELL,1,1,0.1
MAT1,1,1.0e7,,0.3,0.1
ENDDATA
"""


class _MockGui(QWidget):
    """Lightweight QWidget-based mock MainWindow for testing MassWindow and MassPlugin."""
    def __init__(self, model=None, fmt: str='nastran'):
        super().__init__()
        self.format = fmt
        self.model = model if fmt == 'nastran' else None
        if fmt == 'nastranv' and model is not None:
            self.load_actions = types.SimpleNamespace(
                model_objs={'main': types.SimpleNamespace(model=model)})
        else:
            self.load_actions = types.SimpleNamespace(model_objs={})

        self.groups = {
            'main': types.SimpleNamespace(element_ids=np.array([1, 2, 3, 4, 5, 100, 101])),
            'plate2': types.SimpleNamespace(element_ids=np.array([2])),
        }
        self.element_ids = np.array([1, 2, 3, 4, 5, 100, 101])
        self._shown_cells = np.array([0, 1])  # elements 1 and 2
        self.highlighted: list[tuple[np.ndarray, str]] = []
        self.cleared_highlights: list[str] = []
        self.info_logs: list[str] = []
        self.error_logs: list[str] = []

        self.visibility_actions = types.SimpleNamespace(
            get_shown_cells=lambda: self._shown_cells)
        self.mark_actions = types.SimpleNamespace(
            highlight_elements=self._highlight_elements,
            clear_highlight=self._clear_highlight)

    def _highlight_elements(self, eids, name=''):
        self.highlighted.append((np.asarray(eids), name))

    def _clear_highlight(self, name=''):
        self.cleared_highlights.append(name)

    def log_info(self, msg: str) -> None:
        self.info_logs.append(msg)

    def log_error(self, msg: str) -> None:
        self.error_logs.append(msg)


def _get_qapp() -> QApplication:
    app = QApplication.instance()
    if app is None:
        app = QApplication([])
    return app


class TestMassPlugin(unittest.TestCase):
    """Unit tests for mass_plugin.py helper functions, MassWindow, and MassPlugin."""

    @classmethod
    def setUpClass(cls):
        cls._app = _get_qapp()
        cls._tmpdir = tempfile.TemporaryDirectory()
        cls.rich_bdf_path = os.path.join(cls._tmpdir.name, 'rich.bdf')
        cls.no_nsm_bdf_path = os.path.join(cls._tmpdir.name, 'no_nsm.bdf')
        with open(cls.rich_bdf_path, 'w') as f:
            f.write(RICH_DECK)
        with open(cls.no_nsm_bdf_path, 'w') as f:
            f.write(EMPTY_NSM_DECK)

        cls.model_bdf = read_bdf(cls.rich_bdf_path, debug=None)
        cls.model_bdfv = read_bdfv(cls.rich_bdf_path, debug=None)
        cls.model_no_nsm_bdf = read_bdf(cls.no_nsm_bdf_path, debug=None)
        cls.model_no_nsm_bdfv = read_bdfv(cls.no_nsm_bdf_path, debug=None)

    @classmethod
    def tearDownClass(cls):
        cls._tmpdir.cleanup()

    def test_numeric_table_item(self):
        """Tests _NumericTableItem numeric comparison and string fallback."""
        item_small = _NumericTableItem('2.0', 2.0)
        item_large = _NumericTableItem('10.0', 10.0)
        # Lexicographically '10.0' < '2.0', but numerically 2.0 < 10.0
        self.assertTrue(item_small < item_large)
        self.assertFalse(item_large < item_small)

        # Fallback to string comparison when sort_value is None or other is plain QTableWidgetItem
        item_text_a = _NumericTableItem('Alpha')
        item_text_b = _NumericTableItem('Beta')
        self.assertTrue(item_text_a < item_text_b)
        self.assertFalse(item_text_b < item_text_a)

        plain_item = QTableWidgetItem('9.0')
        self.assertTrue(item_large < plain_item)  # '10.0' < '9.0' as strings

    def test_get_nsm_sets(self):
        """Tests get_nsm_sets for both BDF and BDFv with and without NSM/NSMADD cards."""
        self.assertEqual(get_nsm_sets(self.model_bdf), [7, 8, 10])
        self.assertEqual(get_nsm_sets(self.model_bdfv), [7, 8, 10])
        self.assertEqual(get_nsm_sets(self.model_no_nsm_bdf), [])
        self.assertEqual(get_nsm_sets(self.model_no_nsm_bdfv), [])

    def test_expand_with_nodal_masses(self):
        """Tests expand_with_nodal_masses for BDF and BDFv (CONM2, CMASS2, empty, no matches)."""
        for name, model in [('bdf', self.model_bdf), ('bdfv', self.model_bdfv)]:
            with self.subTest(model=name):
                # Empty input
                empty = expand_with_nodal_masses(model, np.array([], dtype='int64'))
                self.assertEqual(len(empty), 0)

                # Unknown element id -> unchanged
                unknown = expand_with_nodal_masses(model, np.array([9999], dtype='int64'))
                np.testing.assert_array_equal(unknown, [9999])

                # Element 1 (nodes 1,2,3,4) has no attached masses -> unchanged
                no_mass = expand_with_nodal_masses(model, np.array([1], dtype='int64'))
                np.testing.assert_array_equal(no_mass, [1])

                # Element 2 (nodes 2,5,6,3) has CONM2 100 (node 6) and CMASS2 101 (nodes 5,6)
                expanded = expand_with_nodal_masses(model, np.array([2], dtype='int64'))
                np.testing.assert_array_equal(expanded, [2, 100, 101])

                # Deduplication when mass is already included
                expanded_dup = expand_with_nodal_masses(model, np.array([2, 100], dtype='int64'))
                np.testing.assert_array_equal(expanded_dup, [2, 100, 101])

    def test_get_mass_summary(self):
        """Tests get_mass_summary across BDF and BDFv for all edge cases."""
        mass_all_ref, cg_all_ref, inertia_all_ref = mass_properties_bdf(self.model_bdf)
        mass_nsm_ref, cg_nsm_ref, inertia_nsm_ref = mass_properties_nsm_bdf(self.model_bdf, nsm_id=7)

        # TODO: BDFv 2-node CMASS2 CG currently differs from BDF ([1.0, 0.5, 0.0] vs
        # [2.0, 0.5, 0.0] for nodes at (2,0,0) and (2,1,0)); once fixed in bdfv,
        # cross-check full-model CG and inertia directly against BDF.
        # Cross-check BDF vs BDFv on plates + CONROD + CONM2 (excluding 2-node CMASS2)
        sub_eids = np.array([1, 2, 3, 4, 5, 100])
        m_b, cg_b, i_b, n_b = get_mass_summary(self.model_bdf, element_ids=sub_eids)
        m_v, cg_v, i_v, n_v = get_mass_summary(self.model_bdfv, element_ids=sub_eids)
        self.assertEqual(n_b, n_v)
        np.testing.assert_allclose(m_v, m_b, rtol=1e-10)
        np.testing.assert_allclose(cg_v, cg_b, rtol=1e-10)
        np.testing.assert_allclose(i_v, i_b, rtol=1e-10, atol=1e-12)

        for name, model in [('bdf', self.model_bdf), ('bdfv', self.model_bdfv)]:
            with self.subTest(model=name):
                # All elements
                mass, cg, inertia, nelems = get_mass_summary(model)
                np.testing.assert_allclose(mass, mass_all_ref, rtol=1e-10)
                if name == 'bdf':
                    np.testing.assert_allclose(cg, cg_all_ref, rtol=1e-10)
                    np.testing.assert_allclose(inertia, inertia_all_ref, rtol=1e-10, atol=1e-12)
                else:
                    eids_v, m_arr, cg_arr, i_arr = mass_properties_bdfv(model, inertia_reference='cg')
                    np.testing.assert_allclose(cg, (m_arr[:, None] * cg_arr).sum(axis=0) / m_arr.sum(), rtol=1e-10)
                    np.testing.assert_allclose(inertia, i_arr.sum(axis=0), rtol=1e-10, atol=1e-12)
                self.assertGreater(nelems, 0)

                # With NSM set 7
                mass_n, cg_n, inertia_n, _ = get_mass_summary(model, nsm_id=7)
                np.testing.assert_allclose(mass_n, mass_nsm_ref, rtol=1e-10)
                if name == 'bdf':
                    np.testing.assert_allclose(cg_n, cg_nsm_ref, rtol=1e-10)
                    np.testing.assert_allclose(inertia_n, inertia_nsm_ref, rtol=1e-10, atol=1e-12)

                # Empty element_ids -> 0 mass, NaN CG, 0 elements
                m0, cg0, i0, n0 = get_mass_summary(model, element_ids=np.array([], dtype='int64'))
                self.assertEqual(m0, 0.0)
                self.assertTrue(np.all(np.isnan(cg0)))
                np.testing.assert_array_equal(i0, np.zeros(6))
                self.assertEqual(n0, 0)

                # Only NO_MASS / unknown element ids -> 0 mass, NaN CG, 0 elements
                m_nm, cg_nm, i_nm, n_nm = get_mass_summary(model, element_ids=np.array([200, 9999]))
                self.assertEqual(m_nm, 0.0)
                self.assertTrue(np.all(np.isnan(cg_nm)))
                np.testing.assert_array_equal(i_nm, np.zeros(6))
                self.assertEqual(n_nm, 0)

                # Zero-density element 4 -> 0 mass, NaN CG
                m_z, cg_z, _, _ = get_mass_summary(model, element_ids=np.array([4]))
                self.assertEqual(m_z, 0.0)
                self.assertTrue(np.all(np.isnan(cg_z)))

                # Element 2 with include_nodal_masses=True picks up CONM2 100 and CMASS2 101
                m_plain, _, _, n_plain = get_mass_summary(
                    model, element_ids=np.array([2]), include_nodal_masses=False)
                m_with, _, _, n_with = get_mass_summary(
                    model, element_ids=np.array([2]), include_nodal_masses=True)
                self.assertEqual(n_plain, 1)
                self.assertEqual(n_with, 3)
                np.testing.assert_allclose(m_with - m_plain, 6.5, rtol=1e-10)

    def test_get_mass_breakdown(self):
        """Tests get_mass_breakdown across PID, MID, and Element Type for BDF and BDFv."""
        mass_all_ref, _, _ = mass_properties_bdf(self.model_bdf)

        for name, model in [('bdf', self.model_bdf), ('bdfv', self.model_bdfv)]:
            with self.subTest(model=name):
                # Empty and unknown element subsets
                self.assertEqual(get_mass_breakdown(model, element_ids=np.array([], dtype='int64')), [])
                self.assertEqual(get_mass_breakdown(model, element_ids=np.array([9999], dtype='int64')), [])

                # Zero-mass element only -> percent is 0.0 and CG is NaN
                zero_rows = get_mass_breakdown(model, mode='Property (PID)', element_ids=np.array([4]))
                self.assertEqual(len(zero_rows), 1)
                self.assertEqual(zero_rows[0]['mass'], 0.0)
                self.assertEqual(zero_rows[0]['percent'], 0.0)
                self.assertTrue(np.all(np.isnan(zero_rows[0]['cg'])))

                # All 3 modes on full model
                for mode in BREAKDOWN_MODES:
                    rows = get_mass_breakdown(model, mode=mode)
                    self.assertGreater(len(rows), 0)
                    masses = [r['mass'] for r in rows]
                    # Sorted descending by mass
                    self.assertEqual(masses, sorted(masses, reverse=True))
                    np.testing.assert_allclose(sum(masses), mass_all_ref, rtol=1e-10)
                    np.testing.assert_allclose(sum(r['percent'] for r in rows), 100.0, rtol=1e-10)

                # Material (MID) mode specifically checks direct-MID CONROD, single-MID, multi-MID PCOMP, and no-MID
                mid_labels = {r['label'] for r in get_mass_breakdown(model, mode='Material (MID)')}
                self.assertIn('MID 1', mid_labels)
                self.assertIn('MID 2', mid_labels)
                self.assertIn('MID 1/2', mid_labels)
                self.assertIn('CONM2 (no MID)', mid_labels)

                # Property (PID) mode checks no-PID elements (CONM2, CONROD)
                pid_labels = {r['label'] for r in get_mass_breakdown(model, mode='Property (PID)')}
                self.assertIn('CONM2 (no PID)', pid_labels)
                self.assertIn('CONROD (no PID)', pid_labels)

                # Subset with include_nodal_masses=True
                sub_rows = get_mass_breakdown(
                    model, mode='Element Type',
                    element_ids=np.array([2]), include_nodal_masses=True)
                sub_types = {r['label'] for r in sub_rows}
                self.assertEqual(sub_types, {'CQUAD4', 'CONM2', 'CMASS2'})

    def test_mass_window_and_plugin(self):
        """Tests MassWindow and MassPlugin UI logic, highlighting, target mass, and error paths."""
        # No model loaded -> error paths
        empty_gui = _MockGui(model=None, fmt='nastran')
        empty_plugin = MassPlugin(empty_gui)
        tools, checkables = empty_plugin.get_tools_checkables()
        self.assertEqual(len(tools), 1)
        self.assertEqual(tools[0][0], 'mass_properties')
        self.assertEqual(checkables, {})

        self.assertIsNone(empty_plugin.set_menu())
        self.assertTrue(any('no model' in msg for msg in empty_gui.error_logs))
        with self.assertRaises(RuntimeError):
            empty_plugin.mass_properties()

        empty_win = MassWindow(empty_gui)
        with self.assertRaises(RuntimeError):
            _ = empty_win.model
        self.assertEqual(empty_win.on_update_breakdown(), [])
        empty_win.close()

        # Loaded model (both nastran and nastranv)
        for fmt, model in [('nastran', self.model_bdf), ('nastranv', self.model_bdfv)]:
            with self.subTest(fmt=fmt):
                gui = _MockGui(model=model, fmt=fmt)
                plugin = MassPlugin(gui)

                # set_menu creates window on first call, reuses on second
                win = plugin.set_menu()
                self.assertIsNotNone(win)
                win2 = plugin.set_menu()
                self.assertIs(win, win2)

                # Scope & NSM preservation across update_scopes
                win.scope_combo.setCurrentText('Group: plate2')
                idx7 = win.nsm_combo.findData(7)
                self.assertGreaterEqual(idx7, 0)
                win.nsm_combo.setCurrentIndex(idx7)
                win.update_scopes()
                self.assertEqual(win.scope_combo.currentText(), 'Group: plate2')
                self.assertEqual(win.get_nsm_id(), 7)

                # get_element_ids for Group, Shown, and All
                np.testing.assert_array_equal(win.get_element_ids(), [2])
                win.scope_combo.setCurrentText(SHOWN_ELEMENTS)
                np.testing.assert_array_equal(win.get_element_ids(), [1, 2])
                win.scope_combo.setCurrentText(ALL_ELEMENTS)
                self.assertIsNone(win.get_element_ids())
                win.nsm_combo.setCurrentIndex(0)

                # Target mass label: valid, zero, invalid, blank
                win.target_mass_edit.setText('5.0')
                win.on_calculate()
                self.assertIn('vs Target (5): delta =', win.target_label.text())

                win.target_mass_edit.setText('0.0')
                win.on_calculate()
                self.assertIn('nan%', win.target_label.text())

                win.target_mass_edit.setText('not-a-number')
                win.on_calculate()
                self.assertEqual(win.target_label.text(), 'vs Target: invalid number')

                win.target_mass_edit.setText('')
                win.on_calculate()
                self.assertEqual(win.target_label.text(), '')

                # Breakdown row selection -> highlight & clear highlight
                win.breakdown_table.clearSelection()
                win.on_breakdown_row_selected()
                self.assertEqual(len(gui.highlighted), 0)

                win.breakdown_table.selectRow(0)
                win.on_breakdown_row_selected()
                self.assertGreaterEqual(len(gui.highlighted), 1)
                self.assertEqual(gui.highlighted[-1][1], MASS_HIGHLIGHT_NAME)

                win.on_clear_highlight()
                self.assertEqual(gui.cleared_highlights[-1], MASS_HIGHLIGHT_NAME)

                # Script method validation errors
                with self.assertRaises(ValueError):
                    plugin.mass_properties(scope='Group: nonexistent')
                with self.assertRaises(ValueError):
                    plugin.mass_properties(nsm_id=999)
                with self.assertRaises(ValueError):
                    plugin.mass_properties(breakdown_by='Invalid Mode')

                # Script method called on a fresh plugin before set_menu() creates window automatically
                fresh_plugin = MassPlugin(gui)
                res_fresh = fresh_plugin.mass_properties(scope=ALL_ELEMENTS)
                self.assertIsNotNone(fresh_plugin.window)
                self.assertNotIn('breakdown', res_fresh)
                self.assertGreater(res_fresh['mass'], 0.0)
                fresh_plugin.window.close()

                res_bd = plugin.mass_properties(
                    scope='Group: plate2',
                    nsm_id=7,
                    include_nodal_masses=True,
                    breakdown_by='Element Type',
                )
                self.assertIn('breakdown', res_bd)
                self.assertEqual(res_bd['nsm_id'], 7)
                self.assertEqual(len(res_bd['breakdown']), 3)

                win.close()


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
