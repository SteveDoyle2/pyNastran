"""tests NaN-based fringe threshold plotting (interactive legend + headless API)"""
from __future__ import annotations
import os
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy

from pyNastran.bdf.bdf import BDF
from pyNastran.gui.headless import create_headless_gui, load_model, save_views
from pyNastran.gui.headless_cases import add_fringe_case, find_case
from pyNastran.gui.menus.legend.qt_legend import LegendPropertiesWindow
from pyNastran.gui.test.pixel_utils import PIXEL_VIEW_KWARGS, read_pixel_png


def _four_plates() -> BDF:
    """four CQUAD4s side by side in the xy plane with distinct PropertyIDs 1..4"""
    model = BDF(debug=None)
    # 5 columns x 2 rows of nodes: x=0..4, y=0..1
    nid = 1
    for j in range(2):
        for i in range(5):
            model.add_grid(nid, [float(i), float(j), 0.0])
            nid += 1
    model.add_mat1(1, 1e7, None, 0.3)
    for eid in range(1, 5):
        model.add_pshell(eid, mid1=1, t=0.1 * eid)
        n1 = eid
        n2 = eid + 1
        n3 = eid + 6
        n4 = eid + 5
        model.add_cquad4(eid, eid, [n1, n2, n3, n4])
    return model


def _active_vtk_scalars(gui, location: str) -> np.ndarray:
    """returns the active VTK cell or point scalars as a numpy array"""
    if location == 'centroid':
        arr = gui.grid.GetCellData().GetScalars()
    elif location == 'node':
        arr = gui.grid.GetPointData().GetScalars()
    else:
        raise ValueError(location)
    assert arr is not None, f'no active {location} scalars'
    return vtk_to_numpy(arr)


def _lit_halves(png_filename: str) -> tuple[int, int]:
    """counts non-black pixels in the (left, right) image halves"""
    rgb = read_pixel_png(png_filename)
    width = rgb.shape[1]
    lit = rgb.sum(axis=2) > 30
    return int(lit[:, :width // 2].sum()), int(lit[:, width // 2:].sum())


class TestHeadlessThreshold(unittest.TestCase):
    """tests fringe thresholding in GUI core, Legend menu, and headless save_views"""

    @classmethod
    def setUpClass(cls) -> None:
        cls.gui = create_headless_gui(width=400, height=300, default_settings=True)
        load_model(cls.gui, _four_plates())
        cls.gui.settings.is_min_visible = False
        cls.gui.settings.is_max_visible = False
        cls.gui.settings.set_background_color((0., 0., 0.), render=False, quiet=True)

        # Add known float centroidal and nodal fringe cases
        cls.icase_cell_float = add_fringe_case(
            cls.gui, 'CellStress', np.array([10.0, 20.0, 30.0, 40.0], dtype='float32'),
            location='centroid', data_format='%.1f')
        cls.icase_node_float = add_fringe_case(
            cls.gui, 'NodeDisp', np.arange(1, 11, dtype='float32'),
            location='node', data_format='%.1f')
        cls.icase_pid = find_case(cls.gui, 'PropertyID')
        cls.icase_eid = find_case(cls.gui, 'ElementID')

    def setUp(self) -> None:
        self.gui.settings.set_fringe_threshold(None, None, render=False, quiet=True)
        self.gui.settings.set_nan_color((1., 1., 1.), 1.0, render=False, quiet=True)

    def test_cell_threshold_min_max_and_both(self) -> None:
        """threshold_min, threshold_max, and both mask out-of-range cell scalars to NaN"""
        gui = self.gui
        gui.cycle_results_explicit(self.icase_cell_float, explicit=True, show_msg=False)
        scalars0 = _active_vtk_scalars(gui, 'centroid')
        np.testing.assert_allclose(scalars0, [10., 20., 30., 40.])
        self.assertFalse(gui.scalar_bar.has_nan)

        # threshold_min only
        gui.settings.set_fringe_threshold(threshold_min=20.0, render=False, quiet=True)
        scalars = _active_vtk_scalars(gui, 'centroid')
        self.assertTrue(np.isnan(scalars[0]))
        np.testing.assert_allclose(scalars[1:], [20., 30., 40.])
        self.assertTrue(gui.scalar_bar.has_nan)

        # threshold_max only
        gui.settings.set_fringe_threshold(threshold_max=30.0, render=False, quiet=True)
        scalars = _active_vtk_scalars(gui, 'centroid')
        np.testing.assert_allclose(scalars[:3], [10., 20., 30.])
        self.assertTrue(np.isnan(scalars[3]))
        self.assertTrue(gui.scalar_bar.has_nan)

        # both threshold_min and threshold_max
        gui.settings.set_fringe_threshold(
            threshold_min=15.0, threshold_max=35.0, render=False, quiet=True)
        scalars = _active_vtk_scalars(gui, 'centroid')
        self.assertTrue(np.isnan(scalars[0]))
        np.testing.assert_allclose(scalars[1:3], [20., 30.])
        self.assertTrue(np.isnan(scalars[3]))

        # clear threshold restores unmasked values and has_nan=False
        gui.settings.set_fringe_threshold(None, None, render=False, quiet=True)
        scalars = _active_vtk_scalars(gui, 'centroid')
        np.testing.assert_allclose(scalars, [10., 20., 30., 40.])
        self.assertFalse(gui.scalar_bar.has_nan)

    def test_nodal_threshold_via_set_case(self) -> None:
        """thresholding works on nodal fringes in both _set_case and on_fringe paths"""
        gui = self.gui
        gui.settings.set_fringe_threshold(
            threshold_min=3.0, threshold_max=8.0, render=False, quiet=True)
        # Exercises _set_case path directly
        gui.cycle_results_explicit(self.icase_node_float, explicit=True, show_msg=False)
        scalars = _active_vtk_scalars(gui, 'node')
        self.assertTrue(np.all(np.isnan(scalars[:2])))
        np.testing.assert_allclose(scalars[2:8], [3., 4., 5., 6., 7., 8.])
        self.assertTrue(np.all(np.isnan(scalars[8:])))
        self.assertTrue(gui.scalar_bar.has_nan)

    def test_integer_fringe_threshold(self) -> None:
        """integer fringe cases (PropertyID, ElementID) convert to float and mask to NaN"""
        gui = self.gui
        for icase in (self.icase_pid, self.icase_eid):
            gui.cycle_results_explicit(icase, explicit=True, show_msg=False)
            gui.settings.set_fringe_threshold(
                threshold_min=2.0, threshold_max=3.0, render=False, quiet=True)
            scalars = _active_vtk_scalars(gui, 'centroid')
            self.assertTrue(np.issubdtype(scalars.dtype, np.floating))
            self.assertTrue(np.isnan(scalars[0]))
            np.testing.assert_allclose(scalars[1:3], [2., 3.])
            self.assertTrue(np.isnan(scalars[3]))
            self.assertTrue(gui.scalar_bar.has_nan)
            gui.settings.set_fringe_threshold(None, None, render=False, quiet=True)

    def test_all_nan_threshold_no_crash(self) -> None:
        """thresholding out every value (all-NaN) does not crash in on_fringe, _set_case, or save_views"""
        gui = self.gui
        gui.cycle_results_explicit(self.icase_cell_float, explicit=True, show_msg=False)
        # on_fringe path
        gui.settings.set_fringe_threshold(threshold_min=100.0, render=False, quiet=True)
        scalars = _active_vtk_scalars(gui, 'centroid')
        self.assertTrue(np.all(np.isnan(scalars)))

        # _set_case path
        gui.cycle_results_explicit(self.icase_node_float, explicit=True, show_msg=False)
        scalars_node = _active_vtk_scalars(gui, 'node')
        self.assertTrue(np.all(np.isnan(scalars_node)))

        # save_views path
        gui.settings.set_fringe_threshold(None, None, render=False, quiet=True)
        with tempfile.TemporaryDirectory() as dirname:
            png = os.path.join(dirname, 'all_nan.png')
            out = save_views(gui, png, views=['+z'], icase=self.icase_cell_float,
                             threshold_min=100.0, nan_opacity=0.0)
            self.assertEqual(len(out), 1)
            self.assertTrue(os.path.exists(out[0]))
        self.assertIsNone(gui.settings.threshold_min)
        self.assertIsNone(gui.settings.threshold_max)

    def test_save_views_threshold_nan_opacity_and_restore(self) -> None:
        """save_views switches mapper to lookup_table for nan_opacity<1, hides masked cells, and restores"""
        gui = self.gui
        captured = {}

        orig_save = __import__(
            'pyNastran.gui.headless', fromlist=['_save_group_views'])._save_group_views

        def _spy_save_group_views(*args, **kwargs):
            captured['scalars'] = _active_vtk_scalars(gui, 'centroid').copy()
            captured['has_nan'] = gui.scalar_bar.has_nan
            captured['lut_is_lookup_table'] = (
                gui.grid_mapper.GetLookupTable() is gui.scalar_bar.lookup_table)
            captured['nan_color'] = gui.settings.nan_color
            captured['nan_opacity'] = gui.settings.nan_opacity
            return orig_save(*args, **kwargs)

        with tempfile.TemporaryDirectory() as dirname:
            png_hide = os.path.join(dirname, 'hide_left.png')
            with patch('pyNastran.gui.headless._save_group_views', side_effect=_spy_save_group_views):
                save_views(
                    gui, png_hide, views=['+z'], icase=self.icase_cell_float,
                    threshold_min=25.0, nan_opacity=0.0, nan_color=(0.2, 0.4, 0.6),
                    **PIXEL_VIEW_KWARGS)

            # During save_views: left two cells (10, 20) are NaN, right two (30, 40) are valid
            self.assertTrue(np.all(np.isnan(captured['scalars'][:2])))
            np.testing.assert_allclose(captured['scalars'][2:], [30., 40.])
            self.assertTrue(captured['has_nan'])
            self.assertTrue(captured['lut_is_lookup_table'])
            self.assertEqual(captured['nan_color'], (0.2, 0.4, 0.6))
            self.assertAlmostEqual(captured['nan_opacity'], 0.0)

            # Rendered image: left half (masked with nan_opacity=0) should have far fewer lit pixels than right
            left_lit, right_lit = _lit_halves(png_hide)
            self.assertGreater(right_lit, 100)
            self.assertLess(left_lit, right_lit // 4)

            # After save_views: threshold, nan_color, nan_opacity, and mapper LUT are restored
            self.assertIsNone(gui.settings.threshold_min)
            self.assertIsNone(gui.settings.threshold_max)
            self.assertEqual(gui.settings.nan_color, (1., 1., 1.))
            self.assertAlmostEqual(gui.settings.nan_opacity, 1.0)
            self.assertFalse(gui.scalar_bar.has_nan)
            self.assertIs(gui.grid_mapper.GetLookupTable(), gui.scalar_bar.color_function)
            scalars_after = _active_vtk_scalars(gui, 'centroid')
            np.testing.assert_allclose(scalars_after, [10., 20., 30., 40.])

            # Also test translucent ghosted context (nan_opacity=0.2) + threshold_max
            captured.clear()
            png_ghost = os.path.join(dirname, 'ghost_right.png')
            with patch('pyNastran.gui.headless._save_group_views', side_effect=_spy_save_group_views):
                save_views(
                    gui, png_ghost, views=['+z'], icase=self.icase_cell_float,
                    threshold_min=15.0, threshold_max=35.0,
                    nan_opacity=0.2, nan_color=(0.5, 0.5, 0.5))
            self.assertTrue(np.isnan(captured['scalars'][0]))
            np.testing.assert_allclose(captured['scalars'][1:3], [20., 30.])
            self.assertTrue(np.isnan(captured['scalars'][3]))
            self.assertTrue(captured['has_nan'])
            self.assertTrue(captured['lut_is_lookup_table'])
            self.assertAlmostEqual(captured['nan_opacity'], 0.2)
            self.assertEqual(captured['nan_color'], (0.5, 0.5, 0.5))
            self.assertTrue(os.path.exists(png_ghost))

        # Restored cleanly again
        self.assertIsNone(gui.settings.threshold_min)
        self.assertIsNone(gui.settings.threshold_max)
        self.assertAlmostEqual(gui.settings.nan_opacity, 1.0)
        self.assertIs(gui.grid_mapper.GetLookupTable(), gui.scalar_bar.color_function)

    def test_interactive_legend_window_and_apply_roundtrip(self) -> None:
        """LegendPropertiesWindow validates and roundtrips threshold + NaN opacity/color via LegendObject"""
        gui = self.gui
        gui.cycle_results_explicit(self.icase_cell_float, explicit=True, show_msg=False)

        data = {
            'font_size': gui.settings.font_size,
            'legend_text_size': gui.settings.legend_text_size,
            'icase_fringe': gui.icase_fringe,
            'icase_disp': None,
            'icase_vector': None,
            'title': 'CellStress',
            'min_value': 10.0,
            'max_value': 40.0,
            'filter_value': None,
            'scale': None,
            'arrow_scale': None,
            'phase': None,
            'format': '%.1f',
            'default_min': 10.0,
            'default_max': 40.0,
            'default_filter_value': None,
            'default_title': 'CellStress',
            'default_scale': None,
            'default_arrow_scale': None,
            'default_phase': None,
            'default_format': '%.1f',
            'default_nlabels': 11,
            'default_labelsize': None,
            'default_ncolors': 11,
            'default_colormap': '',
            'nlabels': 11,
            'labelsize': None,
            'ncolors': 11,
            'colormap': '',
            'use_above_range_color': False,
            'above_range_color': (1., 0., 1.),
            'use_below_range_color': False,
            'below_range_color': (0.3, 0.3, 0.3),
            'use_threshold_min': False,
            'threshold_min': None,
            'use_threshold_max': False,
            'threshold_max': None,
            'nan_color': gui.settings.nan_color,
            'nan_opacity': gui.settings.nan_opacity,
            'is_low_to_high': True,
            'is_discrete': False,
            'is_horizontal': False,
            'is_shown': True,
            'is_fringe': True,
            'clicked_ok': False,
            'close': False,
        }
        win = LegendPropertiesWindow(data, win_parent=gui)
        try:
            # Invalid threshold_min > threshold_max fails validation
            win.threshold_min_checkbox.setChecked(True)
            win.on_threshold_min_checkbox()
            win.threshold_min_edit.setText('35.0')
            win.threshold_max_checkbox.setChecked(True)
            win.on_threshold_max_checkbox()
            win.threshold_max_edit.setText('15.0')
            self.assertFalse(win.on_validate())

            # Valid threshold + NaN opacity/color passes and applies to GUI
            win.threshold_min_edit.setText('15.0')
            win.threshold_max_edit.setText('35.0')
            win.nan_opacity_edit.setValue(0.15)
            win._nan_color = (0.1, 0.2, 0.3)
            self.assertTrue(win.on_apply())

            self.assertAlmostEqual(gui.settings.threshold_min, 15.0)
            self.assertAlmostEqual(gui.settings.threshold_max, 35.0)
            self.assertAlmostEqual(gui.settings.nan_opacity, 0.15)
            self.assertEqual(gui.settings.nan_color, (0.1, 0.2, 0.3))
            self.assertTrue(gui.scalar_bar.has_nan)
            self.assertIs(gui.grid_mapper.GetLookupTable(), gui.scalar_bar.lookup_table)

            scalars = _active_vtk_scalars(gui, 'centroid')
            self.assertTrue(np.isnan(scalars[0]))
            np.testing.assert_allclose(scalars[1:3], [20., 30.])
            self.assertTrue(np.isnan(scalars[3]))

            # Unchecking both thresholds clears masking and restores color_function
            win.threshold_min_checkbox.setChecked(False)
            win.on_threshold_min_checkbox()
            win.threshold_max_checkbox.setChecked(False)
            win.on_threshold_max_checkbox()
            self.assertTrue(win.on_apply())

            self.assertIsNone(gui.settings.threshold_min)
            self.assertIsNone(gui.settings.threshold_max)
            self.assertFalse(gui.scalar_bar.has_nan)
            self.assertIs(gui.grid_mapper.GetLookupTable(), gui.scalar_bar.color_function)
            scalars = _active_vtk_scalars(gui, 'centroid')
            np.testing.assert_allclose(scalars, [10., 20., 30., 40.])
        finally:
            win.close()

    def test_validation_errors(self) -> None:
        """invalid threshold / nan_opacity / nan_color inputs raise ValueError"""
        gui = self.gui
        with tempfile.TemporaryDirectory() as dirname:
            png = os.path.join(dirname, 'err.png')
            # threshold_min > threshold_max
            with self.assertRaises(ValueError):
                save_views(gui, png, icase=self.icase_cell_float,
                           threshold_min=30.0, threshold_max=10.0)
            # threshold with icase=None
            with self.assertRaises(ValueError):
                save_views(gui, png, icase=None, threshold_min=10.0)
            with self.assertRaises(ValueError):
                save_views(gui, png, icase=None, threshold_max=10.0)
            # non-finite threshold
            with self.assertRaises(ValueError):
                save_views(gui, png, icase=self.icase_cell_float, threshold_min=np.nan)
            with self.assertRaises(ValueError):
                save_views(gui, png, icase=self.icase_cell_float, threshold_max=np.inf)
            # bad nan_opacity
            for bad_opacity in (-0.1, 1.5, np.nan):
                with self.assertRaises(ValueError):
                    save_views(gui, png, icase=self.icase_cell_float, nan_opacity=bad_opacity)
            # bad nan_color
            for bad_color in ((1.0, 0.0), (1.2, 0.0, 0.0), (-0.1, 0.5, 0.5)):
                with self.assertRaises(ValueError):
                    save_views(gui, png, icase=self.icase_cell_float, nan_color=bad_color)

        # Settings.set_fringe_threshold validation
        with self.assertRaises(ValueError):
            gui.settings.set_fringe_threshold(30.0, 10.0, render=False, quiet=True)
        with self.assertRaises(ValueError):
            gui.settings.set_fringe_threshold(np.nan, None, render=False, quiet=True)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
