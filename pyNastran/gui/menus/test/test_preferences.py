"""tests the Preferences menu (requires qtpy)"""
import os
import tempfile
import unittest
from unittest import mock

from qtpy import QtGui
from qtpy.QtCore import QSettings

import pyNastran
from pyNastran.gui.menus.test.test_gui_menu import UsesQApplication
from pyNastran.gui.main_window import MainWindow
from pyNastran.gui.menus.preferences import preferences as preferences_module
from pyNastran.gui.menus.preferences.preferences import (
    PreferencesWindow, NASTRAN_CHECKBOXES, NASTRAN_ELEMENT_TYPE_KEYS,
    modes_to_str, check_tuple_ints)
from pyNastran.gui.gui_objects.settings import (
    FONT_SIZE, MAGNIFY, HIGHLIGHT_OPACITY, CAERO_COLOR, NASTRAN_VERSIONS, NAN_COLOR, NAN_OPACITY,
    COORD_LINEWIDTH, ANIMATION_TIME, ANIMATION_FRAME_RATE,
    LEGEND_TEXT_COLOR, LEGEND_TEXT_COLOR_AUTO, LEGEND_TEXT_SHADOW, LEGEND_LENGTH, LEGEND_BAR_RATIO,
    LEGEND_SWATCH_SIZE, LEGEND_SWATCH_GAP,
    USE_LEGEND_BACKGROUND, LEGEND_BACKGROUND_COLOR)

MODEL_PATH = os.path.join(pyNastran.__path__[0], '..', 'models')


def _make_gui(tmp_dir: str) -> MainWindow:
    """a gui with default settings that doesn't write ~/pyNastranGUI.json"""
    inputs = {
        'debug': True, 'is_groups': True, 'is_gui': False, 'log': None,
        'geomscript': None, 'postscript': None, 'format': None,
        'user_points': None, 'user_geom': None,
        'user_formats_filename': os.path.join(tmp_dir, 'missing.json'),
    }
    gui = MainWindow(inputs)
    gui.is_gui = False
    gui._save_settings = mock.Mock()
    # ignore the user's ~/pyNastranGUI.json
    gui.settings.reset_settings(resize=False, reset_dim_max=False)
    return gui


def _make_window(gui: MainWindow) -> PreferencesWindow:
    """builds the window with the same data as the Preferences menu"""
    data = gui.preferences_obj.get_preferences_data()
    return PreferencesWindow(data, win_parent=gui)


class TestPreferences(UsesQApplication):
    def setUp(self) -> None:
        super().setUp()
        self.tmp_dir = tempfile.TemporaryDirectory()
        self.gui = _make_gui(self.tmp_dir.name)

    def tearDown(self) -> None:
        self.tmp_dir.cleanup()
        super().tearDown()

    def test_nastran_tab(self) -> None:
        """
        Tests the Nastran tab (exact checks):
         - the saved version is selected (not renamed)
         - the saved real/complex modes are shown and round trip through Apply
         - every checkbox toggles its own nastran_settings flag
         - bad mode syntax fails validation
        """
        gui = self.gui
        nastran_settings = gui.settings.nastran_settings
        nastran_settings.version = 'nx'
        nastran_settings.real_modes_to_include = [1, 2, 3, 5]
        window = _make_window(gui)

        self.assertEqual(window.nastran_version_pulldown.currentText(), 'NX')
        items = [window.nastran_version_pulldown.itemText(i)
                 for i in range(window.nastran_version_pulldown.count())]
        self.assertEqual(items, NASTRAN_VERSIONS)
        self.assertEqual(check_tuple_ints(window.nastran_real_modes_to_include_edit),
                         ((1, 2, 3, 5), True))
        self.assertEqual(window.nastran_complex_modes_to_include_edit.text(), '1:#')

        for key in NASTRAN_CHECKBOXES:
            attr = key.split('_', 1)[1]
            checkbox = getattr(window, f'{key}_checkbox')
            self.assertTrue(checkbox.isChecked(), key)
            checkbox.click()
            self.assertIs(getattr(nastran_settings, attr), False, key)
            checkbox.click()
            self.assertIs(getattr(nastran_settings, attr), True, key)

        window.nastran_version_pulldown.setCurrentIndex(NASTRAN_VERSIONS.index('MSC'))
        self.assertEqual(nastran_settings.version, 'msc')

        window.nastran_complex_modes_to_include_edit.setText('2:4')
        self.assertTrue(window.on_apply())
        self.assertEqual(tuple(nastran_settings.complex_modes_to_include), (2, 3, 4))
        self.assertEqual(tuple(nastran_settings.real_modes_to_include), (1, 2, 3, 5))

        window.nastran_complex_modes_to_include_edit.setText('cat')
        self.assertFalse(window.on_apply())

    def test_general_tab(self) -> None:
        """
        Tests the General tab widgets update the settings (exact checks):
         - the current corner text size is shown (not the default)
         - spin boxes: font, annotation, corner text, coord scales, magnify,
           highlight opacity/point size, picker size
         - checkboxes: parallel projection, trackball, gradient background
         - the NaN opacity spin box and its Default button
         - colors (QColorDialog is mocked to return red)
         - coordinate tooltips are on the coordinate widgets (not the picker)
        """
        gui = self.gui
        settings = gui.settings
        settings.corner_text_size = 20
        window = _make_window(gui)
        self.assertEqual(window.corner_text_size_edit.value(), 20)

        window.font_size_edit.setValue(FONT_SIZE + 2)
        window.annotation_size_edit.setValue(17)
        window.corner_text_size_edit.setValue(15)
        window.coord_scale_edit.setValue(20.)
        window.coord_text_scale_edit.setValue(30.)
        window.magnify_edit.setValue(3)
        window.highlight_opacity_edit.setValue(0.25)
        window.highlight_point_size_edit.setValue(7.)
        window.picker_size_edit.setValue(2.)
        self.assertTrue(window.on_apply())
        self.assertEqual(settings.font_size, FONT_SIZE + 2)
        self.assertEqual(settings.annotation_size, 17)
        self.assertEqual(settings.corner_text_size, 15)
        self.assertAlmostEqual(settings.coord_scale, 0.20)
        self.assertAlmostEqual(settings.coord_text_scale, 0.30)
        self.assertEqual(settings.magnify, 3)
        self.assertEqual(settings.highlight_opacity, 0.25)
        self.assertEqual(settings.highlight_point_size, 7.)
        self.assertAlmostEqual(gui.element_picker_size, 0.02)

        window.nan_opacity_edit.setValue(0.4)
        self.assertEqual(settings.nan_opacity, 0.4)
        # no NaN in the fringe -> the color function (stays opaque)
        self.assertIs(gui.grid_mapper.GetLookupTable(), gui.color_function)
        window.nan_opacity_button.click()
        self.assertEqual(settings.nan_opacity, NAN_OPACITY)
        self.assertIs(gui.grid_mapper.GetLookupTable(), gui.color_function)

        for checkbox, attr in [(window.parallel_projection_checkbox, 'use_parallel_projection'),
                               (window.trackball_camera_checkbox, 'is_trackball_camera'),
                               (window.gradient_scale_checkbox, 'use_gradient_background')]:
            is_checked = checkbox.isChecked()
            checkbox.click()
            self.assertEqual(getattr(settings, attr), not is_checked, attr)
        self.assertEqual(window.background_color2_edit.isEnabled(),
                         window.gradient_scale_checkbox.isChecked())

        self.assertEqual(window.lighting_pulldown.currentText(), settings.lighting)
        window.lighting_pulldown.setCurrentText('auto')
        self.assertEqual(settings.lighting, 'auto')
        self.assertEqual(gui.preferences_obj.get_preferences_data()['lighting'], 'auto')

        self.assertFalse(window.discrete_colors_checkbox.isChecked())
        window.discrete_colors_checkbox.click()
        self.assertTrue(settings.is_discrete_colors)
        self.assertEqual(window.legend_text_size_edit.value(), settings.legend_text_size)
        window.legend_text_size_edit.setValue(22)
        self.assertEqual(settings.legend_text_size, 22)
        self.assertEqual(gui.scalar_bar.text_size, 22)
        window.legend_text_size_edit.setValue(0)
        self.assertEqual(window.legend_text_size_edit.text(), 'Auto')
        self.assertIsNone(gui.scalar_bar.text_size)
        data = gui.preferences_obj.get_preferences_data()
        self.assertEqual((data['is_discrete_colors'], data['legend_text_size']), (True, 0))

        red = QtGui.QColor(255, 0, 0)
        with mock.patch.object(preferences_module.QColorDialog, 'getColor', return_value=red):
            window.on_background_color()
            window.on_highlight_color()
            window.on_corner_text_color()
            window.on_caero_color()
        self.assertEqual(tuple(settings.background_color), (1., 0., 0.))
        self.assertEqual(tuple(settings.highlight_color), (1., 0., 0.))
        self.assertEqual(tuple(settings.corner_text_color), (1., 0., 0.))
        self.assertEqual(tuple(settings.nastran_settings.caero_color), (1., 0., 0.))

        self.assertIn('coordinate system size', window.coord_scale_edit.toolTip())
        self.assertIn('text size', window.coord_text_scale_edit.toolTip())
        self.assertEqual(window.picker_size_edit.toolTip(), 'Sets the picker tolerance')

    def _test_other_tab_validation(self) -> None:
        """
        Tests the Other tab (exact checks):
         - sref/cref/bref/xyz_ref/acoustic_reference_pressure apply
         - sref <= 0, a blank xref or an acoustic reference pressure <= 0
           fails validation without raising
         - the length units pulldown updates the labels and settings
        """
        gui = self.gui
        other_settings = gui.settings.other_settings
        window = _make_window(gui)

        window.sref_edit.setText('2.5')
        window.xref_edit.setText('1.5')
        self.assertTrue(window.on_apply())
        self.assertEqual(other_settings.sref, 2.5)
        self.assertEqual(list(other_settings.xyz_ref), [1.5, 0., 0.])

        window.sref_edit.setText('0.0')
        self.assertFalse(window.on_apply())
        window.sref_edit.setText('2.5')
        window.xref_edit.setText('')
        self.assertFalse(window.on_apply())
        window.xref_edit.setText('0.')
        self.assertTrue(window.on_apply())

        self.assertEqual(other_settings.acoustic_reference_pressure, 2e-5)
        window.acoustic_reference_pressure_edit.setText('1e-6')
        self.assertTrue(window.on_apply())
        self.assertEqual(other_settings.acoustic_reference_pressure, 1e-6)
        window.acoustic_reference_pressure_edit.setText('0.0')
        self.assertFalse(window.on_apply())
        window.acoustic_reference_pressure_edit.setText('2e-5')
        self.assertTrue(window.on_apply())

        window.length_pulldown.setCurrentIndex(window.length_pulldown.findText('mm'))
        self.assertEqual(other_settings.units_length, 'mm')
        self.assertIn('(mm)', window.cref_label.text())

    def test_reset_defaults(self) -> None:
        """
        Tests Reset Defaults (exact checks):
         - font, magnify, highlight opacity, NaN color/opacity, nastran flags/version/modes/colors reset
         - edge visibility/color and min/max visibility reset to shown/black
         - the windows return to their default shown state: Results sidebar,
           Application Log, toolbar, Nastran toolbar shown; Python Console hidden
        """
        gui = self.gui
        settings = gui.settings
        window = _make_window(gui)

        window.font_size_edit.setValue(FONT_SIZE + 3)
        window.magnify_edit.setValue(MAGNIFY + 1)
        window.highlight_opacity_edit.setValue(0.1)
        window.nastran_displacement_checkbox.click()
        window.nastran_version_pulldown.setCurrentIndex(2)
        window.nastran_real_modes_to_include_edit.setText('1:4')
        settings.nastran_settings.caero_color = (1., 0., 0.)
        settings.set_nan_color((1., 0., 1.), 0.2, render=False)
        self.assertTrue(window.on_apply())

        gui.on_set_edge_visibility(False, render=False)
        gui.on_set_edge_color(False, render=False)
        settings.is_min_visible = False
        settings.is_max_visible = False

        bdf_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.bdf')
        gui.on_load_geometry(infile_name=bdf_filename, geometry_format='nastran',
                             stop_on_failure=True)
        windows = [gui.res_dock, gui.log_dock_widget, gui.toolbar, gui.nastran_toolbar]
        for widget in windows:
            widget.setVisible(False)
        gui.python_dock_widget.setVisible(True)

        window.on_reset_defaults()
        # the main window is never shown, so check the widget's own state
        for widget in windows:
            self.assertTrue(widget.isVisibleTo(gui), widget.windowTitle())
        self.assertFalse(gui.python_dock_widget.isVisibleTo(gui))
        settings = gui.settings
        nastran_settings = settings.nastran_settings
        self.assertEqual(settings.font_size, FONT_SIZE)
        self.assertEqual(window.font_size_edit.value(), FONT_SIZE)
        self.assertEqual(settings.magnify, MAGNIFY)
        self.assertEqual(window.highlight_opacity_edit.value(), HIGHLIGHT_OPACITY)
        self.assertTrue(nastran_settings.displacement)
        self.assertEqual(nastran_settings.version, 'Guess')
        self.assertEqual(window.nastran_version_pulldown.currentText(), 'Guess')
        self.assertIsNone(nastran_settings.real_modes_to_include)
        self.assertEqual(tuple(nastran_settings.caero_color), tuple(CAERO_COLOR))
        self.assertEqual(tuple(settings.nan_color), tuple(NAN_COLOR))
        self.assertEqual(settings.nan_opacity, NAN_OPACITY)
        self.assertEqual(window.nan_opacity_edit.value(), NAN_OPACITY)

        self.assertTrue(settings.is_edges_visible)
        self.assertTrue(settings.is_edges_black)
        self.assertTrue(settings.is_min_visible)
        self.assertTrue(settings.is_max_visible)
        self.assertTrue(window.edges_visible_checkbox.isChecked())
        self.assertTrue(window.min_visible_checkbox.isChecked())

    def test_general_tab_display_settings(self) -> None:
        """
        Tests the min/max label, legend, animation and coordinate system
        line width controls (exact checks):
         - element edge checkboxes are not shown in Preferences (handled on View menu)
         - each control sets its settings value live
         - the coordinate system axis shafts get the new line width
         - Reset Defaults puts them all back
        """
        gui = self.gui
        settings = gui.settings
        window = _make_window(gui)

        # edges checkboxes exist as hidden parameters, not shown in the layout
        self.assertIsNone(window.edges_visible_checkbox.parent())
        self.assertIsNone(window.edges_black_checkbox.parent())
        window.edges_visible_checkbox.click()
        window.edges_black_checkbox.click()
        window.min_visible_checkbox.click()
        window.max_visible_checkbox.click()
        window.horizontal_legend_checkbox.click()
        window.above_range_checkbox.click()
        window.below_range_checkbox.click()
        window.animation_time_edit.setValue(4.5)
        window.animation_frame_rate_edit.setValue(12)

        bdf_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.bdf')
        gui.on_load_geometry(infile_name=bdf_filename, geometry_format='nastran',
                             stop_on_failure=True)
        window.coord_linewidth_edit.setValue(5.)

        self.assertFalse(settings.is_edges_visible)
        self.assertFalse(settings.is_edges_black)
        self.assertFalse(settings.is_min_visible)
        self.assertFalse(settings.is_max_visible)
        self.assertTrue(settings.is_horizontal_scalar_bar)
        self.assertTrue(settings.use_above_range_color)
        self.assertTrue(settings.use_below_range_color)
        self.assertEqual(settings.animation_time, 4.5)
        self.assertEqual(settings.animation_frame_rate, 12)
        self.assertEqual(settings.coord_linewidth, 5.)
        self.assertGreater(len(gui.axes), 0)
        for axes in gui.axes.values():
            self.assertEqual(axes.GetXAxisShaftProperty().GetLineWidth(), 5.)
        self.assertTrue(window.on_apply())

        window.on_reset_defaults()
        self.assertTrue(settings.is_edges_visible)
        self.assertTrue(settings.is_edges_black)
        self.assertTrue(settings.is_min_visible)
        self.assertTrue(settings.is_max_visible)
        self.assertFalse(settings.is_horizontal_scalar_bar)
        self.assertFalse(settings.use_above_range_color)
        self.assertFalse(settings.use_below_range_color)
        self.assertEqual(settings.animation_time, ANIMATION_TIME)
        self.assertEqual(settings.animation_frame_rate, ANIMATION_FRAME_RATE)
        self.assertEqual(settings.coord_linewidth, COORD_LINEWIDTH)
        self.assertEqual(window.coord_linewidth_edit.value(), COORD_LINEWIDTH)

    def test_legend_style(self) -> None:
        """
        Tests the Preferences > Legend style controls (exact checks unless noted):
         - text color/shadow, length, bar width, and background reach the
           settings and the vtkScalarBarActor
         - Auto text color: black/no shadow on a white background, white on
           black, follows background changes; the color button stays usable
         - the length sizes the vertical (height) and horizontal (width) legend
         - set_legend_style rejects out-of-range values
         - the style round trips through QSettings
         - Reset Defaults puts them all back
        Tolerance: 1e-12 on the round-tripped floats.
        """
        gui = self.gui
        settings = gui.settings
        actor = gui.scalar_bar.scalar_bar
        window = _make_window(gui)

        # auto (default): the text follows the background
        self.assertTrue(window.legend_text_color_auto_checkbox.isChecked())
        self.assertTrue(window.legend_text_color_edit.isEnabled())
        settings.set_background_color((1., 1., 1.), render=False, quiet=True)
        self.assertEqual(actor.GetLabelTextProperty().GetColor(), (0., 0., 0.))
        self.assertFalse(actor.GetLabelTextProperty().GetShadow())
        settings.set_background_color((0., 0., 0.), render=False, quiet=True)
        self.assertEqual(actor.GetTitleTextProperty().GetColor(), (1., 1., 1.))
        self.assertTrue(actor.GetTitleTextProperty().GetShadow())
        window.legend_text_color_auto_checkbox.click()
        self.assertFalse(settings.legend_text_color_auto)

        window.legend_text_color_float = (1., 1., 0.)
        window.legend_background_color_float = (0., 0., 1.)
        window.legend_text_shadow_checkbox.click()
        window.legend_background_checkbox.click()
        window.legend_length_edit.setValue(60.)
        window.legend_bar_ratio_edit.setValue(50.)
        window.legend_swatch_size_edit.setValue(8.0)
        window.legend_swatch_gap_edit.setValue(2.0)
        self.assertEqual(settings.legend_text_color, (1., 1., 0.))
        self.assertFalse(settings.legend_text_shadow)
        self.assertEqual(settings.legend_length, 0.6)
        self.assertEqual(settings.legend_bar_ratio, 0.5)
        self.assertAlmostEqual(settings.legend_swatch_size, 0.08)
        self.assertAlmostEqual(settings.legend_swatch_gap, 0.02)
        self.assertTrue(settings.use_legend_background)
        self.assertEqual(settings.legend_background_color, (0., 0., 1.))

        for prop in (actor.GetTitleTextProperty(), actor.GetLabelTextProperty()):
            self.assertEqual(prop.GetColor(), (1., 1., 0.))
            self.assertFalse(prop.GetShadow())
        self.assertEqual(actor.GetBarRatio(), 0.5)
        self.assertTrue(actor.GetDrawBackground())
        self.assertEqual(actor.GetBackgroundProperty().GetColor(), (0., 0., 1.))
        self.assertAlmostEqual(actor.GetHeight(), 0.6)

        window.horizontal_legend_checkbox.click()
        self.assertAlmostEqual(actor.GetWidth(), 0.6)
        window.horizontal_legend_checkbox.click()

        with self.assertRaises(ValueError):
            settings.set_legend_style(length=1.5)
        with self.assertRaises(ValueError):
            settings.set_legend_style(bar_ratio=0.)
        with self.assertRaises(ValueError):
            settings.set_legend_style(swatch_size=0.0)
        with self.assertRaises(ValueError):
            settings.set_legend_style(swatch_gap=-0.01)
        with self.assertRaises(ValueError):
            settings.set_legend_style(text_color=(2., 0., 0.))

        with tempfile.TemporaryDirectory() as dirname:
            qsettings = QSettings(os.path.join(dirname, 'settings.ini'), QSettings.IniFormat)
            settings.save(qsettings, is_testing=True)
            settings.reset_settings(resize=False, reset_dim_max=False)
            self.assertEqual(settings.legend_length, LEGEND_LENGTH)
            settings.load(qsettings)
            del qsettings
        self.assertTrue(all(abs(a - b) < 1e-12 for a, b in zip(settings.legend_text_color, (1., 1., 0.))))
        self.assertFalse(settings.legend_text_shadow)
        self.assertAlmostEqual(settings.legend_length, 0.6, delta=1e-12)
        self.assertAlmostEqual(settings.legend_bar_ratio, 0.5, delta=1e-12)
        self.assertAlmostEqual(settings.legend_swatch_size, 0.08, delta=1e-12)
        self.assertAlmostEqual(settings.legend_swatch_gap, 0.02, delta=1e-12)
        self.assertTrue(settings.use_legend_background)

        window.on_reset_defaults()
        self.assertEqual(settings.legend_text_color, LEGEND_TEXT_COLOR)
        self.assertEqual(settings.legend_text_color_auto, LEGEND_TEXT_COLOR_AUTO)
        self.assertTrue(window.legend_text_color_auto_checkbox.isChecked())
        self.assertEqual(settings.legend_text_shadow, LEGEND_TEXT_SHADOW)
        self.assertEqual(settings.legend_length, LEGEND_LENGTH)
        self.assertEqual(settings.legend_bar_ratio, LEGEND_BAR_RATIO)
        self.assertEqual(settings.legend_swatch_size, LEGEND_SWATCH_SIZE)
        self.assertEqual(settings.legend_swatch_gap, LEGEND_SWATCH_GAP)
        self.assertEqual(settings.use_legend_background, USE_LEGEND_BACKGROUND)
        self.assertEqual(settings.legend_background_color, LEGEND_BACKGROUND_COLOR)
        self.assertEqual(window.legend_length_edit.value(), LEGEND_LENGTH * 100.)
        self.assertAlmostEqual(window.legend_swatch_size_edit.value(), LEGEND_SWATCH_SIZE * 100.)
        self.assertAlmostEqual(window.legend_swatch_gap_edit.value(), LEGEND_SWATCH_GAP * 100.)
        self.assertEqual(actor.GetBarRatio(), LEGEND_BAR_RATIO)
        self.assertFalse(actor.GetDrawBackground())

    def test_nastran_element_types(self) -> None:
        """
        Tests the Nastran Stress/Strain/Force element type checkboxes (exact checks):
         - each one toggles its own nastran_settings flag
         - unchecking Stress/Strain/Force greys out its element types
        """
        gui = self.gui
        nastran_settings = gui.settings.nastran_settings
        window = _make_window(gui)
        for key, type_keys in NASTRAN_ELEMENT_TYPE_KEYS.items():
            parent = getattr(window, f'{key}_checkbox')
            for type_key in type_keys:
                checkbox = getattr(window, f'{type_key}_checkbox')
                self.assertTrue(checkbox.isEnabled(), type_key)
                checkbox.click()
                self.assertFalse(getattr(nastran_settings, type_key.split('_', 1)[1]), type_key)
            parent.click()
            for type_key in type_keys:
                self.assertFalse(getattr(window, f'{type_key}_checkbox').isEnabled(), type_key)
            parent.click()
            for type_key in type_keys:
                self.assertTrue(getattr(window, f'{type_key}_checkbox').isEnabled(), type_key)

    def test_preferences_object(self) -> None:
        """
        Tests PreferencesObject.set_preferences_menu (exec_ is mocked):
         - the window is created once and reused
         - Cancel closes it
        """
        gui = self.gui
        prefs = gui.preferences_obj
        with mock.patch.object(PreferencesWindow, 'exec_'):
            prefs.set_preferences_menu()
            window = prefs._preferences_window
            self.assertTrue(prefs._preferences_window_shown)
            prefs.set_preferences_menu()
            self.assertIs(prefs._preferences_window, window)
        window.on_cancel()
        self.assertTrue(window.out_data['close'])

    def test_tabs_layout(self) -> None:
        """
        Tests the Preferences tab organization (exact checks):
         - General and Legend are separate tabs before Nastran/Other
         - General holds the viewport/scene groups; Legend holds Legend,
           Animation, Fringe, and Min / Max Labels
        """
        window = _make_window(self.gui)
        tab_names = [window.tabs.tabText(i) for i in range(window.tabs.count())]
        self.assertEqual(tab_names[:4], ['General', 'Legend', 'Nastran', 'Other'])

        general_titles = [[group.title() for group in col]
                          for col in window._general_group_columns]
        self.assertEqual(general_titles, [
            ['Window', 'Background', 'Camera'],
            ['Coordinate Systems', 'Ruler', 'Highlight', 'Text'],
        ])
        legend_titles = [[group.title() for group in col]
                         for col in window._legend_group_columns]
        self.assertEqual(legend_titles, [
            ['Legend', 'Animation'],
            ['Fringe', 'Min / Max Labels'],
        ])
        nastran_titles = [[group.title() for group in col]
                          for col in window._nastran_group_columns]
        self.assertEqual(nastran_titles, [
            ['Geometry', 'Modes', 'Actor Colors'],
            ['Results'],
        ])

    def test_range_swatch_geometry_and_lighting_modes(self) -> None:
        """
        Tests custom above/below range swatch geometry and smooth/studio lighting:
         - above and below swatches have equal size and equal gap to the color bar
           in both vertical and horizontal orientations, and respond to swatch_size/gap
         - smooth lighting computes smooth point normals and enables Phong interpolation
         - studio lighting adds vtkLightKit lights and subtle specular highlights
         - switching back to shaded cleans up normals and vtkLightKit
        """
        gui = self.gui
        gui.render_window.SetOffScreenRendering(1)
        gui.render_window.SetSize(800, 600)
        bdf_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.bdf')
        gui.on_load_geometry(infile_name=bdf_filename, geometry_format='nastran',
                             stop_on_failure=True)

        settings = gui.settings
        sb = gui.scalar_bar
        sb.VisibilityOn()
        settings.set_out_of_range_colors(True, (1., 0., 1.), True, (0.3, 0.3, 0.3), render=False)
        settings.set_legend_style(swatch_size=0.06, swatch_gap=0.015, render=False)

        for is_horizontal in (False, True):
            sb.update_position(is_horizontal=is_horizontal)
            gui.render_window.Render()
            self.assertTrue(sb.above_swatch_actor.GetVisibility())
            self.assertTrue(sb.below_swatch_actor.GetVisibility())
            rect = [0, 0, 0, 0]
            sb.scalar_bar.GetScalarBarRect(rect, gui.rend)
            bar_x, bar_y, bar_w, bar_h = rect
            ab = sb._above_polydata.GetBounds()
            bb = sb._below_polydata.GetBounds()
            if not is_horizontal:
                self.assertAlmostEqual(ab[3] - ab[2], bb[3] - bb[2], places=4)
                self.assertAlmostEqual(ab[3] - ab[2], 0.06 * bar_h, places=4)
                self.assertAlmostEqual(ab[2] - (bar_y + bar_h), 0.015 * bar_h, places=4)
                self.assertAlmostEqual(bar_y - bb[3], 0.015 * bar_h, places=4)
            else:
                self.assertAlmostEqual(ab[1] - ab[0], bb[1] - bb[0], places=4)
                self.assertAlmostEqual(ab[1] - ab[0], 0.06 * bar_w, places=4)
                self.assertAlmostEqual(ab[0] - (bar_x + bar_w), 0.015 * bar_w, places=4)
                self.assertAlmostEqual(bar_x - bb[1], 0.015 * bar_w, places=4)

        # lighting modes: smooth and studio
        prop = gui.geom_actor.GetProperty()
        settings.set_lighting('smooth', render=False)
        gui.render_window.Render()
        self.assertEqual(prop.GetInterpolationAsString(), 'Phong')
        self.assertIsNotNone(gui.grid.GetPointData().GetNormals())
        self.assertIsNone(getattr(gui, '_studio_light_kit', None))

        settings.set_lighting('studio', render=False)
        gui.render_window.Render()
        self.assertEqual(prop.GetInterpolationAsString(), 'Phong')
        self.assertIsNotNone(gui.grid.GetPointData().GetNormals())
        self.assertIsNotNone(getattr(gui, '_studio_light_kit', None))
        self.assertGreater(prop.GetSpecular(), 0.0)

        settings.set_lighting('shaded', render=False)
        gui.render_window.Render()
        self.assertEqual(prop.GetInterpolationAsString(), 'Gouraud')
        self.assertIsNone(gui.grid.GetPointData().GetNormals())
        self.assertIsNone(getattr(gui, '_studio_light_kit', None))
        self.assertEqual(prop.GetSpecular(), 0.0)

    def test_modes_to_str(self) -> None:
        """Tests modes_to_str round trips through check_tuple_ints (exact)"""
        self.assertEqual(modes_to_str(None), '1:#')
        self.assertEqual(modes_to_str(()), '1:#')
        window = _make_window(self.gui)
        edit = window.nastran_real_modes_to_include_edit
        for modes in [(1,), (1, 2, 3, 5), (2, 4, 6, 7, 8, 9, 10, 20)]:
            edit.setText(modes_to_str(modes))
            self.assertEqual(check_tuple_ints(edit), (modes, True), edit.text())


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
