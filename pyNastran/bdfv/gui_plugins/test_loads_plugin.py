"""
Unit tests for ``pyNastran.bdfv.gui_plugins.loads_plugin``.

Covers:
 - ``get_nastran_model``, ``_iter_load_cards``, ``_parse_reference_point``
 - ``get_load_sets`` for ``BDF`` and ``BDFv`` (including subcases & thermal exclusion)
 - ``get_load_arrows`` for ``FORCE`` (cid=0 and rotated), ``FORCE1``, ``MOMENT`` (cid=0 and rotated),
   ``MOMENT1``, ``PLOAD1`` (on CBAR), and ``GRAV`` (cid=0 and rotated)
 - ``_add_element_pressures`` and ``get_pressure_fringe`` (empty, PLOAD4, multi-element PLOAD2)
 - ``get_load_resultant`` (default origin, shifted p0, include_grav)
 - ``LoadsWindow`` and ``LoadsPlugin`` UI/script methods and error paths
"""
import os
import tempfile
import types
import unittest
from unittest.mock import patch

import numpy as np
from qtpy.QtWidgets import QApplication, QWidget

from pyNastran.bdf.bdf import read_bdf
from pyNastran.bdfv.bdf import read_bdf as read_bdfv
from pyNastran.bdfv.gui_plugins.loads_plugin import (
    LOADS_HIGHLIGHT_NAME,
    LoadsPlugin,
    LoadsWindow,
    _add_element_pressures,
    _iter_load_cards,
    _parse_reference_point,
    get_load_arrows,
    get_load_resultant,
    get_load_sets,
    get_nastran_model,
    get_pressure_fringe,
)

LOADS_DECK = """SOL 101
CEND
SUBCASE 1
  LOAD = 10
SUBCASE 2
  LOAD = 3
BEGIN BULK
GRID,1,,0.,0.,0.
GRID,2,,1.,0.,0.
GRID,3,,1.,1.,0.
GRID,4,,0.,1.,0.
GRID,5,,2.,0.,0.
GRID,6,,2.,1.,0.
CORD2R,1,0,0.,0.,0.,0.,1.,0.
,0.,0.,1.
CQUAD4,1,1,1,2,3,4
CQUAD4,2,1,2,5,6,3
CBAR,3,2,1,2,0.,1.,0.
PSHELL,1,1,0.1
PBAR,2,1,0.5,0.1,0.1,0.1
MAT1,1,1.0e7,,0.3,0.1
FORCE,1,3,0,10.,1.,0.,0.
FORCE,1,3,1,5.,1.,0.,0.
FORCE1,1,2,8.,1,2
MOMENT,1,6,0,4.,0.,0.,1.
MOMENT,1,6,1,3.,0.,0.,1.
MOMENT1,1,5,2.,1,2
PLOAD4,3,1,2.0
PLOAD2,4,5.0,1,2
PLOAD1,5,3,FY,FR,0.0,10.0,1.0,10.0
PLOAD1,5,3,MY,FR,0.0,5.0,1.0,5.0
GRAV,6,0,9.81,0.,0.,-1.
GRAV,7,1,2.0,1.,0.,0.
GRAV,8,0,9.81,0.,0.,-1.
GRAV,8,0,2.0,1.,0.,0.
TEMP,99,1,100.0
LOAD,10,1.0,2.0,1,3.0,3,1.0,6
ENDDATA
"""

NO_LOADS_DECK = """SOL 101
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
    """Lightweight QWidget-based mock MainWindow for testing LoadsWindow and LoadsPlugin."""
    def __init__(self, model=None, fmt: str='nastran'):
        super().__init__()
        self.format = fmt
        self.model = model if fmt == 'nastran' else None
        if fmt == 'nastranv' and model is not None:
            self.load_actions = types.SimpleNamespace(
                model_objs={'main': types.SimpleNamespace(model=model)})
        else:
            self.load_actions = types.SimpleNamespace(model_objs={})
        self.element_ids = np.array([1, 2, 3])
        self.cleared_highlights: list[str] = []
        self.cycled_cases: list[int] = []
        self.info_logs: list[str] = []
        self.error_logs: list[str] = []
        self.mark_actions = types.SimpleNamespace(
            clear_highlight=lambda name='': self.cleared_highlights.append(name))

    def cycle_results(self, icase: int) -> None:
        self.cycled_cases.append(icase)

    def log_info(self, msg: str) -> None:
        self.info_logs.append(msg)

    def log_error(self, msg: str) -> None:
        self.error_logs.append(msg)


def _get_qapp() -> QApplication:
    app = QApplication.instance()
    if app is None:
        app = QApplication([])
    return app


class TestLoadsPlugin(unittest.TestCase):
    """Unit tests for loads_plugin.py helper functions, LoadsWindow, and LoadsPlugin."""

    @classmethod
    def setUpClass(cls):
        cls._app = _get_qapp()
        cls._tmpdir = tempfile.TemporaryDirectory()
        cls.loads_bdf_path = os.path.join(cls._tmpdir.name, 'loads.bdf')
        cls.no_loads_bdf_path = os.path.join(cls._tmpdir.name, 'no_loads.bdf')
        with open(cls.loads_bdf_path, 'w') as f:
            f.write(LOADS_DECK)
        with open(cls.no_loads_bdf_path, 'w') as f:
            f.write(NO_LOADS_DECK)

        cls.model_bdf = read_bdf(cls.loads_bdf_path, debug=None)
        cls.model_bdfv = read_bdfv(cls.loads_bdf_path, debug=None)
        cls.model_empty_bdf = read_bdf(cls.no_loads_bdf_path, debug=None)

    @classmethod
    def tearDownClass(cls):
        cls._tmpdir.cleanup()

    def test_helpers(self):
        """Tests get_nastran_model, _iter_load_cards, _parse_reference_point, _add_element_pressures."""
        # get_nastran_model
        self.assertIs(get_nastran_model(_MockGui(self.model_bdf, 'nastran')), self.model_bdf)
        self.assertIsNone(get_nastran_model(_MockGui(None, 'nastran')))
        self.assertIs(get_nastran_model(_MockGui(self.model_bdfv, 'nastranv')), self.model_bdfv)
        self.assertIsNone(get_nastran_model(_MockGui(None, 'nastranv')))

        # _iter_load_cards with single card and list of cards
        c1 = types.SimpleNamespace(n=2)
        c0 = types.SimpleNamespace(n=0)
        items = list(_iter_load_cards([(1.0, c1), (2.0, [c0, c1])]))
        self.assertEqual(len(items), 2)
        self.assertEqual(items[0][0], 1.0)
        self.assertEqual(items[1][0], 2.0)

        # _parse_reference_point
        np.testing.assert_array_equal(_parse_reference_point(''), [0., 0., 0.])
        np.testing.assert_array_equal(_parse_reference_point('  '), [0., 0., 0.])
        np.testing.assert_array_equal(_parse_reference_point('1, 2.5, -3'), [1., 2.5, -3.])
        np.testing.assert_array_equal(_parse_reference_point('1 2 3'), [1., 2., 3.])
        with self.assertRaises(ValueError):
            _parse_reference_point('1, 2')
        with self.assertRaises(ValueError):
            _parse_reference_point('a, b, c')

        # _add_element_pressures empty early return
        p = np.array([np.nan])
        _add_element_pressures(p, np.array([], dtype='int64'), np.array([], dtype='int64'),
                               np.array([1]), np.array([5.0]))
        self.assertTrue(np.isnan(p[0]))

    def test_load_sets_arrows_pressure_and_resultant(self):
        """Tests get_load_sets, get_load_arrows, get_pressure_fringe, and get_load_resultant."""
        for name, model in [('bdf', self.model_bdf), ('bdfv', self.model_bdfv)]:
            with self.subTest(model=name):
                load_sets = get_load_sets(model)
                self.assertIn(10, load_sets)
                self.assertEqual(load_sets[10], [1])
                self.assertEqual(load_sets[3], [2])
                if name == 'bdf':
                    # Thermal-only load 99 excluded
                    self.assertNotIn(99, load_sets)

                # FORCE, FORCE1, MOMENT, MOMENT1 arrows (load 1)
                arrows1 = get_load_arrows(model, 1)
                kinds = [a['kind'] for a in arrows1]
                self.assertEqual(kinds.count('force'), 3)
                self.assertEqual(kinds.count('moment'), 3)

                # GRAV arrows (load 6 cid=0, load 7 cid=1)
                arrows_g0 = get_load_arrows(model, 6)
                arrows_g1 = get_load_arrows(model, 7)
                self.assertEqual(len(arrows_g0), 1)
                self.assertEqual(len(arrows_g1), 1)
                self.assertTrue(arrows_g0[0]['label'].startswith('GRAV'))

                # PLOAD1 arrows on BDF (load 5)
                if name == 'bdf':
                    arrows_p1 = get_load_arrows(model, 5)
                    self.assertGreater(len(arrows_p1), 0)
                    self.assertTrue(any(a['kind'] == 'force' for a in arrows_p1))
                    self.assertTrue(any(a['kind'] == 'moment' for a in arrows_p1))

                # Pressure fringe: empty, PLOAD4 (load 3), multi-element PLOAD2 (load 4)
                empty_p = get_pressure_fringe(model, 3, np.array([], dtype='int64'))
                self.assertEqual(len(empty_p), 0)

                p3 = get_pressure_fringe(model, 3, np.array([1, 2, 3]))
                np.testing.assert_allclose(p3[0], 2.0)
                self.assertTrue(np.isnan(p3[1]))

                p4 = get_pressure_fringe(model, 4, np.array([1, 2, 3]))
                np.testing.assert_allclose(p4[0], 5.0)
                np.testing.assert_allclose(p4[1], 5.0)
                self.assertTrue(np.isnan(p4[2]))

                # Resultant: default p0, shifted p0, include_grav=True (single and multi-GRAV)
                res0 = get_load_resultant(model, 1)
                res_p0 = get_load_resultant(model, 1, p0=np.array([1., 0., 0.]))
                self.assertEqual(res0.shape, (6,))
                self.assertEqual(res_p0.shape, (6,))
                res_g = get_load_resultant(model, 6, include_grav=True)
                self.assertGreater(np.linalg.norm(res_g[:3]), 0.0)
                res_g_multi = get_load_resultant(model, 8, include_grav=True)
                self.assertGreater(res_g_multi[0], 0.0)
                self.assertLess(res_g_multi[2], 0.0)
                np.testing.assert_allclose(res_g_multi[2], res_g[2], rtol=1e-6)

    def test_loads_window_and_plugin(self):
        """Tests LoadsWindow and LoadsPlugin UI logic, script methods, and error paths."""
        # No model loaded
        empty_gui = _MockGui(model=None, fmt='nastran')
        empty_plugin = LoadsPlugin(empty_gui)
        tools, checkables = empty_plugin.get_tools_checkables()
        self.assertEqual(len(tools), 1)
        self.assertEqual(tools[0][0], 'show_loads')
        self.assertEqual(checkables, {})
        self.assertIsNone(empty_plugin.set_menu())
        self.assertTrue(any('no model' in m for m in empty_gui.error_logs))
        with self.assertRaises(RuntimeError):
            empty_plugin.show_loads(1)

        empty_win = LoadsWindow(empty_gui)
        with self.assertRaises(RuntimeError):
            _ = empty_win.model
        empty_win.close()

        # Model with no static load sets
        no_loads_gui = _MockGui(model=self.model_empty_bdf, fmt='nastran')
        no_loads_plugin = LoadsPlugin(no_loads_gui)
        nl_win = no_loads_plugin.set_menu()
        self.assertFalse(nl_win.on_show())
        self.assertTrue(any('no static load sets' in m for m in no_loads_gui.error_logs))
        nl_win.close()

        # Loaded models (both nastran and nastranv)
        for fmt, model in [('nastran', self.model_bdf), ('nastranv', self.model_bdfv)]:
            with self.subTest(fmt=fmt):
                gui = _MockGui(model=model, fmt=fmt)
                plugin = LoadsPlugin(gui)

                with patch('pyNastran.bdfv.gui_plugins.loads_plugin.draw_load_arrows') as mock_draw, \
                     patch('pyNastran.bdfv.gui_plugins.loads_plugin.add_fringe_case', return_value=7) as mock_fringe:
                    win = plugin.set_menu()
                    self.assertIsNotNone(win)
                    self.assertIs(plugin.set_menu(), win)

                    # Unknown load id -> ValueError
                    with self.assertRaises(ValueError):
                        win.set_load_id(9999)

                    # Invalid reference point -> returns False and logs error
                    win.set_load_id(10)
                    win.ref_point_edit.setText('bad, point')
                    self.assertFalse(win.on_show())
                    self.assertTrue(any('invalid reference point' in m for m in gui.error_logs))

                    # Valid show_loads with default p0 and explicit p0
                    res = plugin.show_loads(10, arrows=True, pressure=True, include_grav=False)
                    self.assertEqual(res['load_id'], 10)
                    self.assertEqual(res['icase'], 7)
                    self.assertIsNotNone(res['resultant'])
                    self.assertGreaterEqual(mock_draw.call_count, 1)
                    self.assertGreaterEqual(mock_fringe.call_count, 1)

                    # Fresh plugin calling show_loads before set_menu + explicit p0
                    fresh_plugin = LoadsPlugin(gui)
                    res2 = fresh_plugin.show_loads(10, arrows=False, pressure=False,
                                                   include_grav=True, p0=[1., 0., 0.])
                    self.assertIsNotNone(fresh_plugin.window)
                    self.assertEqual(len(res2['resultant']), 6)
                    fresh_plugin.window.close()

                    # Error during get_load_resultant is caught and displayed in total_label
                    with patch('pyNastran.bdfv.gui_plugins.loads_plugin.get_load_resultant',
                               side_effect=NotImplementedError('unsupported')):
                        self.assertTrue(win.on_show())
                        self.assertIsNone(win.resultant)
                        self.assertIn('cannot sum the loads', win.total_label.text())

                    plugin.clear_loads()
                    self.assertEqual(gui.cleared_highlights[-1], LOADS_HIGHLIGHT_NAME)
                    win.close()


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
