"""Tests for the auto-scaling physical Ruler."""
from __future__ import annotations
import math
import os
import tempfile
import unittest

import numpy as np
try:
    import scipy
    IS_SCIPY = True
except ModuleNotFoundError:  # pragma: no cover
    IS_SCIPY = False

from pyNastran.bdf.bdf import BDF
from pyNastran.gui.headless import create_headless_gui, load_model
from pyNastran.gui.menus.preferences.preferences import PreferencesWindow
from pyNastran.gui.utils.vtk.ruler import (
    Ruler, nice_scale_length, format_scale_label, auto_scale_divisions,
)


def _is_1_2_5(value: float) -> bool:
    """Returns True if value is a positive 1, 2, or 5 x 10^n nice number."""
    if not np.isfinite(value) or value <= 0.0:
        return False
    exp = math.floor(math.log10(value))
    mantissa = value / (10.0 ** exp)
    return any(math.isclose(mantissa, m, rel_tol=1e-9) for m in (1.0, 2.0, 5.0, 10.0))


def _make_plate_bdf(dirname: str) -> str:
    """Writes a 100 x 50 CQUAD4 plate model in model units."""
    model = BDF(debug=None)
    model.add_grid(1, [0.0, 0.0, 0.0])
    model.add_grid(2, [100.0, 0.0, 0.0])
    model.add_grid(3, [100.0, 50.0, 0.0])
    model.add_grid(4, [0.0, 50.0, 0.0])
    model.add_cquad4(1, 1, [1, 2, 3, 4])
    model.add_pshell(1, mid1=1, t=1.0)
    model.add_mat1(1, 1e7, None, 0.3)
    bdf_filename = os.path.join(dirname, 'plate.bdf')
    model.write_bdf(bdf_filename)
    return bdf_filename


class TestRulerHelpers(unittest.TestCase):
    """Unit tests for nice_scale_length and format_scale_label."""

    def test_nice_scale_length(self):
        cases = [
            (0.0034, 0.005),
            (1.4, 1.0),
            (37.0, 50.0),
            (820.0, 1000.0),
            (15000.0, 20000.0),
            (0.1, 0.1),
            (0.2, 0.2),
            (0.5, 0.5),
            (2.0, 2.0),
            (5.0, 5.0),
            (10.0, 10.0),
        ]
        for raw, expected in cases:
            got = nice_scale_length(raw)
            self.assertAlmostEqual(got, expected, places=12, msg=f'raw={raw}')
            self.assertTrue(_is_1_2_5(got), msg=f'raw={raw} -> got={got}')

        for bad in (0.0, -1.0, -100.0, float('nan'), float('inf'), float('-inf')):
            self.assertEqual(nice_scale_length(bad), 0.0, msg=f'bad={bad}')

    def test_format_scale_label(self):
        self.assertEqual(format_scale_label(50.0), '50')
        self.assertEqual(format_scale_label(50.0, 'in'), '50 in')
        self.assertEqual(format_scale_label(0.25, 'mm'), '0.25 mm')
        self.assertEqual(format_scale_label(0.005, 'm'), '0.005 m')
        self.assertEqual(format_scale_label(10000.0), '1e4')
        self.assertEqual(format_scale_label(20000.0, 'mm'), '2e4 mm')
        self.assertEqual(format_scale_label(0.0005), '5e-4')
        self.assertEqual(format_scale_label(0.0), '0')
        self.assertEqual(format_scale_label(float('nan'), 'in'), '0 in')


@unittest.skipUnless(IS_SCIPY, 'requires scipy')
class TestRulerGUI(unittest.TestCase):
    """Integration tests for Ruler inside a real headless pyNastranGUI."""

    def setUp(self):
        self.tmpdir = tempfile.TemporaryDirectory()
        self.bdf_filename = _make_plate_bdf(self.tmpdir.name)
        self.gui = create_headless_gui(800, 600, default_settings=True)
        load_model(self.gui, self.bdf_filename)

    def tearDown(self):
        self.gui.close()
        self.tmpdir.cleanup()

    def test_initial_hidden_and_toggle(self):
        gui = self.gui
        sb: Ruler = gui.ruler
        self.assertIsNotNone(sb)
        self.assertFalse(sb.is_shown)
        self.assertFalse(gui.settings.show_ruler)
        self.assertEqual(sb.bar_actor.GetVisibility(), 0)
        self.assertEqual(sb.text_actor.GetVisibility(), 0)

        # Enable with units
        gui.settings.set_ruler(show=True, units='in')
        gui.render_window.Render()
        self.assertTrue(sb.is_shown)
        self.assertTrue(gui.settings.show_ruler)
        self.assertEqual(gui.settings.ruler_units, 'in')
        self.assertEqual(sb.bar_actor.GetVisibility(), 1)
        self.assertEqual(sb.text_actor.GetVisibility(), 1)
        self.assertGreater(sb.current_length, 0.0)
        self.assertTrue(_is_1_2_5(sb.current_length))
        self.assertTrue(sb.current_label.endswith(' in'))
        self.assertEqual(sb.text_actor.GetInput(), sb.current_label)
        if 'show_ruler' in gui.actions:
            self.assertTrue(gui.actions['show_ruler'].isChecked())

        # Turn off via View menu callback
        gui.on_show_ruler(False)
        self.assertFalse(sb.is_shown)
        self.assertFalse(gui.settings.show_ruler)
        self.assertEqual(sb.bar_actor.GetVisibility(), 0)
        self.assertEqual(sb.text_actor.GetVisibility(), 0)
        self.assertEqual(sb.current_length, 0.0)
        self.assertEqual(sb.current_label, '')
        if 'show_ruler' in gui.actions:
            self.assertFalse(gui.actions['show_ruler'].isChecked())

    def test_zoom_parallel_and_perspective(self):
        gui = self.gui
        sb: Ruler = gui.ruler
        camera = gui.rend.GetActiveCamera()
        gui.settings.set_ruler(show=True, units='mm')

        # 1) Parallel projection
        gui.settings.set_parallel_projection(True, render=False)
        camera.SetParallelScale(100.0)
        gui.render_window.Render()
        len_mid_par = sb.current_length
        self.assertTrue(_is_1_2_5(len_mid_par))

        # Zoom in (2x closer -> smaller parallel scale)
        camera.SetParallelScale(50.0)
        gui.render_window.Render()
        len_in_par = sb.current_length
        self.assertLess(len_in_par, len_mid_par)
        self.assertTrue(_is_1_2_5(len_in_par))

        # Zoom out (2x farther -> larger parallel scale)
        camera.SetParallelScale(200.0)
        gui.render_window.Render()
        len_out_par = sb.current_length
        self.assertGreater(len_out_par, len_mid_par)
        self.assertTrue(_is_1_2_5(len_out_par))

        # 2) Perspective projection
        gui.settings.set_parallel_projection(False, render=False)
        fp = np.array(camera.GetFocalPoint(), dtype='float64')
        camera.SetPosition(*(fp + np.array([0.0, 0.0, 200.0])))
        camera.SetViewUp(0.0, 1.0, 0.0)
        gui.render_window.Render()
        len_mid_persp = sb.current_length
        self.assertTrue(_is_1_2_5(len_mid_persp))

        # Zoom in 2x closer
        camera.SetPosition(*(fp + np.array([0.0, 0.0, 100.0])))
        gui.render_window.Render()
        len_in_persp = sb.current_length
        self.assertLess(len_in_persp, len_mid_persp)
        self.assertTrue(_is_1_2_5(len_in_persp))

        # Zoom out 2x farther
        camera.SetPosition(*(fp + np.array([0.0, 0.0, 400.0])))
        gui.render_window.Render()
        len_out_persp = sb.current_length
        self.assertGreater(len_out_persp, len_mid_persp)
        self.assertTrue(_is_1_2_5(len_out_persp))

    def test_background_contrast(self):
        gui = self.gui
        sb: Ruler = gui.ruler
        gui.settings.set_ruler(show=True, units='in')

        # White background -> black bar and text
        gui.settings.set_gradient_background(False, render=False)
        gui.settings.set_background_color((1.0, 1.0, 1.0), render=True)
        self.assertEqual(sb.bar_actor.GetProperty().GetColor(), (0.0, 0.0, 0.0))
        self.assertEqual(sb.text_actor.GetTextProperty().GetColor(), (0.0, 0.0, 0.0))

        # Black background -> white bar and text
        gui.settings.set_background_color((0.0, 0.0, 0.0), render=True)
        self.assertEqual(sb.bar_actor.GetProperty().GetColor(), (1.0, 1.0, 1.0))
        self.assertEqual(sb.text_actor.GetTextProperty().GetColor(), (1.0, 1.0, 1.0))

    def test_magnify_consistency(self):
        gui = self.gui
        sb: Ruler = gui.ruler
        camera = gui.rend.GetActiveCamera()
        gui.settings.set_parallel_projection(True, render=False)
        camera.SetParallelScale(100.0)
        gui.settings.set_ruler(show=True, units='in')
        gui.render_window.Render()
        len_1x = sb.current_length
        font_1x = sb.text_actor.GetTextProperty().GetFontSize()
        lw_1x = sb.bar_actor.GetProperty().GetLineWidth()

        # Simulate vtkRenderLargeImage 2x tile render (camera frustum halved)
        gui.screen_scale_magnify = 2.0
        camera.SetParallelScale(50.0)
        try:
            gui.render_window.Render()
            self.assertEqual(sb.current_length, len_1x)
            self.assertEqual(sb.text_actor.GetTextProperty().GetFontSize(), 2 * font_1x)
            self.assertAlmostEqual(sb.bar_actor.GetProperty().GetLineWidth(), 2.0 * lw_1x)
        finally:
            gui.screen_scale_magnify = 1.0
            camera.SetParallelScale(100.0)

    def test_preferences_window(self):
        gui = self.gui
        data = gui.preferences_obj.get_preferences_data()
        self.assertIn('show_ruler', data)
        self.assertIn('ruler_units', data)
        win = PreferencesWindow(data, win_parent=gui)
        try:
            self.assertFalse(win.show_ruler_checkbox.isChecked())
            self.assertEqual(win.ruler_units_edit.text(), '')

            win.show_ruler_checkbox.setChecked(True)
            win.on_ruler()
            self.assertTrue(win.ruler_width_edit.isEnabled())
            win.ruler_units_edit.setText('cm')
            win.ruler_width_edit.setValue(45.0)
            win.ruler_divisions_edit.setValue(8)
            win.ruler_font_size_edit.setValue(18)
            self.assertTrue(gui.settings.show_ruler)
            self.assertEqual(gui.settings.ruler_units, 'cm')
            self.assertAlmostEqual(gui.settings.ruler_width, 0.45)
            self.assertEqual(gui.settings.ruler_divisions, 8)
            self.assertEqual(gui.settings.ruler_font_size, 18)
            self.assertTrue(gui.ruler.is_shown)
            self.assertTrue(gui.ruler.current_label.endswith(' cm'))
            self.assertEqual(gui.ruler.current_divisions, 8)
            self.assertEqual(gui.ruler.text_actor.GetTextProperty().GetFontSize(), 18)

            # auto divisions: 1 -> 5, 2 -> 4, 5 -> 5
            self.assertEqual(auto_scale_divisions(10.0), 5)
            self.assertEqual(auto_scale_divisions(20.0), 4)
            self.assertEqual(auto_scale_divisions(50.0), 5)

            win.on_reset_defaults()
            self.assertFalse(win.show_ruler_checkbox.isChecked())
            self.assertFalse(win.ruler_width_edit.isEnabled())
            self.assertEqual(win.ruler_units_edit.text(), '')
            self.assertAlmostEqual(win.ruler_width_edit.value(), 30.0)
            self.assertEqual(win.ruler_divisions_edit.value(), 0)
            self.assertEqual(win.ruler_font_size_edit.value(), 14)
            self.assertFalse(gui.settings.show_ruler)
            self.assertEqual(gui.settings.ruler_units, '')
            self.assertFalse(gui.ruler.is_shown)
        finally:
            win.close()


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
