"""Tests for LegendPropertiesWindow defaults persistence across case switches."""
from __future__ import annotations

from types import SimpleNamespace
import unittest
from pathlib import Path

import numpy as np
import pyNastran
from pyNastran.gui.gui_objects.displacement_results import DisplacementResults2
from pyNastran.gui.headless import create_headless_gui
from pyNastran.gui.menus.legend.qt_legend import LegendPropertiesWindow

PKG_PATH = Path(pyNastran.__path__[0])
MODEL_BDF = PKG_PATH.parent / 'models' / 'sol_101_elements' / 'mode_solid_shell_bar.bdf'
MODEL_OP2 = PKG_PATH.parent / 'models' / 'sol_101_elements' / 'mode_solid_shell_bar.op2'


def _open_legend_dialog(gui) -> LegendPropertiesWindow:
    """Build a non-modal LegendPropertiesWindow from gui.legend_obj's current state."""
    lo = gui.legend_obj
    (
        _is_method_array,
        legend_title, scalar_bar, defaults_scalar_bar,
        data_format, default_format,
        default_title, min_value, max_value, filter_value,
        default_min, default_max, default_filter_value,
    ) = lo.get_legend_fringe(gui.icase_fringe)
    nlabels, labelsize, ncolors, colormap = scalar_bar
    default_nlabels, default_labelsize, default_ncolors, default_colormap = defaults_scalar_bar
    scale, phase, default_scale, default_phase = lo.get_legend_disp(gui.icase_disp)
    arrow_scale, default_arrow_scale = lo.get_legend_vector(gui.icase_vector)
    data = {
        'font_size': gui.settings.font_size,
        'legend_text_size': gui.settings.legend_text_size,
        'icase_fringe': gui.icase_fringe,
        'icase_disp': gui.icase_disp,
        'icase_vector': gui.icase_vector,
        'title': legend_title,
        'min_value': min_value,
        'max_value': max_value,
        'filter_value': filter_value,
        'scale': scale,
        'arrow_scale': arrow_scale,
        'phase': phase,
        'format': data_format,
        'default_min': default_min,
        'default_max': default_max,
        'default_filter_value': default_filter_value,
        'default_title': default_title,
        'default_scale': default_scale,
        'default_arrow_scale': default_arrow_scale,
        'default_phase': default_phase,
        'default_format': default_format,
        'default_nlabels': default_nlabels,
        'default_labelsize': default_labelsize,
        'default_ncolors': default_ncolors,
        'default_colormap': default_colormap,
        'nlabels': nlabels,
        'labelsize': labelsize,
        'ncolors': ncolors,
        'colormap': colormap,
        'use_above_range_color': gui.settings.use_above_range_color,
        'above_range_color': gui.settings.above_range_color,
        'use_below_range_color': gui.settings.use_below_range_color,
        'below_range_color': gui.settings.below_range_color,
        'is_low_to_high': True,
        'is_discrete': gui.settings.is_discrete_colors,
        'is_horizontal': gui.scalar_bar.is_horizontal,
        'is_shown': gui.scalar_bar.is_shown,
        'is_fringe': gui._is_fringe,
        'clicked_ok': False,
        'close': False,
    }
    return LegendPropertiesWindow(data, win_parent=gui)


class TestLegendDefaults(unittest.TestCase):
    def test_changed_values_persist_and_defaults_stay_original(self) -> None:
        gui = create_headless_gui(320, 240, default_settings=True)
        gui.on_load_geometry(str(MODEL_BDF), geometry_format='nastran')
        self.assertGreaterEqual(len(gui.case_keys), 2)

        case_a = gui.case_keys[0]
        case_b = gui.case_keys[1]
        gui.cycle_results(case_a)

        win1 = _open_legend_dialog(gui)
        orig_title = win1._default_title
        orig_min = win1._default_min
        orig_max = win1._default_max
        orig_nlabels = win1._default_nlabels
        orig_ncolors = win1._default_ncolors
        orig_colormap = win1._default_colormap

        # Change title, min, max, nlabels, ncolors, colormap and apply
        win1.title_edit.setText('Custom Legend Title')
        win1.min_edit.setText(str(orig_min + 1.0))
        win1.max_edit.setText(str(orig_max + 10.0))
        win1.nlabels_edit.setText('7')
        win1.ncolors_edit.setText('15')
        win1.colormap_edit.setCurrentText('viridis')
        self.assertTrue(win1.on_apply())
        win1.close()

        # Flip to another case and come back to case_a
        gui.cycle_results(case_b)
        gui.cycle_results(case_a)

        # Reopen Legend dialog: changed values must stay changed, defaults must stay original
        win2 = _open_legend_dialog(gui)
        self.assertEqual(win2.title_edit.text(), 'Custom Legend Title')
        self.assertAlmostEqual(float(win2.min_edit.text()), orig_min + 1.0)
        self.assertAlmostEqual(float(win2.max_edit.text()), orig_max + 10.0)
        self.assertEqual(win2.nlabels_edit.text(), '7')
        self.assertEqual(win2.ncolors_edit.text(), '15')
        self.assertEqual(win2.colormap_edit.currentText(), 'viridis')

        # Clicking Default must restore the ORIGINAL defaults, not the changed values
        win2.on_default_title()
        win2.on_default_min()
        win2.on_default_max()
        win2.on_default_nlabels()
        win2.on_default_ncolors()
        win2.on_default_colormap()
        self.assertEqual(win2.title_edit.text(), str(orig_title))
        self.assertAlmostEqual(float(win2.min_edit.text()), orig_min)
        self.assertAlmostEqual(float(win2.max_edit.text()), orig_max)
        self.assertEqual(win2.nlabels_edit.text(), '' if orig_nlabels in (None, '') else str(orig_nlabels))
        self.assertEqual(win2.ncolors_edit.text(), '' if orig_ncolors in (None, '') else str(orig_ncolors))
        self.assertEqual(win2._default_colormap, orig_colormap)

        # Also test flipping cases while the Legend dialog stays open
        win2.title_edit.setText('Open Dialog Custom Title')
        self.assertTrue(win2.on_apply())
        gui.legend_obj._legend_window = win2
        gui.legend_obj._legend_window_shown = True
        gui.cycle_results(case_b)
        gui.cycle_results(case_a)
        self.assertEqual(win2.title_edit.text(), 'Open Dialog Custom Title')
        win2.on_default_title()
        self.assertEqual(win2.title_edit.text(), str(orig_title))
        gui.legend_obj._legend_window_shown = False
        gui.legend_obj._legend_window = None
        win2.close()

    def test_op2_method_array_title_and_defaults(self) -> None:
        if not MODEL_OP2.is_file():
            self.skipTest(f'{MODEL_OP2} not found')
        gui = create_headless_gui(320, 240, default_settings=True)
        gui.on_load_geometry(str(MODEL_BDF), geometry_format='nastran')
        gui.on_load_results(str(MODEL_OP2))

        # Find an eigenvector/displacement case (is_method_array=True) and another case
        method_cases = [
            k for k in gui.case_keys
            if getattr(gui.result_cases[k][0], 'is_method_array', False)
        ]
        self.assertGreaterEqual(len(method_cases), 2)
        case_a, case_b = method_cases[0], method_cases[1]
        gui.cycle_results(case_a)

        win1 = _open_legend_dialog(gui)
        orig_title = win1._default_title
        orig_min = win1._default_min
        orig_max = win1._default_max
        orig_fmt = win1._default_format
        self.assertTrue(len(orig_title) > 0)

        win1.title_edit.setText('Mode 1 Custom')
        win1.min_edit.setText('0.0')
        win1.max_edit.setText('0.5')
        win1.format_edit.setText('%.4f')
        self.assertTrue(win1.on_apply())
        win1.close()

        # Flip to case_b and back to case_a
        gui.cycle_results(case_b)
        gui.cycle_results(case_a)

        win2 = _open_legend_dialog(gui)
        self.assertEqual(win2.title_edit.text(), 'Mode 1 Custom')
        self.assertAlmostEqual(float(win2.max_edit.text()), 0.5)
        self.assertEqual(win2.format_edit.text(), '%.4f')

        win2.on_default_title()
        win2.on_default_min()
        win2.on_default_max()
        win2.on_default_format()
        self.assertEqual(win2.title_edit.text(), orig_title)
        self.assertAlmostEqual(float(win2.min_edit.text()), orig_min, places=4)
        self.assertAlmostEqual(float(win2.max_edit.text()), orig_max, places=4)
        self.assertEqual(win2.format_edit.text(), orig_fmt)

        # Verify case_b has its own distinct defaults AND independent title (not case_a's)
        gui.legend_obj._legend_window = win2
        gui.legend_obj._legend_window_shown = True
        gui.cycle_results(case_b)
        self.assertNotEqual(win2._default_max, orig_max)
        self.assertEqual(win2.title_edit.text(), win2._default_title)
        gui.cycle_results(case_a)
        self.assertEqual(win2.title_edit.text(), 'Mode 1 Custom')
        self.assertEqual(win2._default_title, orig_title)
        self.assertAlmostEqual(win2._default_max, orig_max, places=6)
        gui.legend_obj._legend_window_shown = False
        gui.legend_obj._legend_window = None
        win2.close()

    def test_linked_scale_factor_by_solution_type(self) -> None:
        node_ids = np.array([1, 2], dtype='int32')
        xyz = np.array([[0.0, 0.0, 0.0], [10.0, 0.0, 0.0]], dtype='float64')
        node_gridtype = np.array([[1, 1], [2, 1]], dtype='int32')
        # Step 0 has zero disp, step 1 has max disp = 2.0
        data = np.zeros((2, 2, 6), dtype='float64')
        data[1, 1, 2] = 2.0

        # Mode solution (analysis_code=2): independent per mode
        mode_case = SimpleNamespace(data=data.copy(), node_gridtype=node_gridtype, analysis_code=2)
        mode_case.data[0, 1, 2] = 1.0
        res_mode = DisplacementResults2(1, node_ids, xyz, mode_case, title='Eigenvector',
                                        t123_offset=0, dim_max=10.0)
        self.assertFalse(res_mode.linked_scale_factor)
        res_mode.set_legend_title(0, 'Eigenvector', 'Mode 1 Title')
        self.assertEqual(res_mode.get_legend_title(0, 'Eigenvector'), 'Mode 1 Title')
        self.assertEqual(res_mode.get_legend_title(1, 'Eigenvector'),
                         res_mode.get_default_legend_title(1, 'Eigenvector'))
        self.assertAlmostEqual(res_mode.get_default_scale(0, 'Eigenvector'), 1.0)
        self.assertAlmostEqual(res_mode.get_default_scale(1, 'Eigenvector'), 0.5)
        res_mode.set_scale(0, 'Eigenvector', 5.0)
        self.assertAlmostEqual(res_mode.get_scale(0, 'Eigenvector'), 5.0)
        self.assertAlmostEqual(res_mode.get_scale(1, 'Eigenvector'), 0.5)

        # Transient (analysis_code=6) & frequency (5): linked across steps
        for acode in (5, 6):
            tr_case = SimpleNamespace(data=data.copy(), node_gridtype=node_gridtype,
                                      analysis_code=acode)
            res_tr = DisplacementResults2(1, node_ids, xyz, tr_case, title='Displacement',
                                          t123_offset=0, dim_max=10.0)
            self.assertTrue(res_tr.linked_scale_factor)
            # Default scale uses global max across all steps (2.0), even though step 0 is 0.0
            self.assertAlmostEqual(res_tr.get_default_scale(0, 'Displacement'), 0.5)
            self.assertAlmostEqual(res_tr.get_default_scale(1, 'Displacement'), 0.5)
            res_tr.set_scale(0, 'Displacement', 3.0)
            self.assertAlmostEqual(res_tr.get_scale(1, 'Displacement'), 3.0)
            self.assertAlmostEqual(res_tr.get_default_scale(1, 'Displacement'), 0.5)
            res_tr.set_legend_title(0, 'Displacement', 'Transient Disp')
            self.assertEqual(res_tr.get_legend_title(1, 'Displacement'), 'Transient Disp')


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
