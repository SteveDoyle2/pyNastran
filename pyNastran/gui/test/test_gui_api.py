"""
Tests the programmatic GUI API (offscreen, no Nastran):
model loading, add_results, highlight_elements, element_picked,
quit_on_close/settings_filename, entry-point plugins, alt-grid cell
scalars, the NaN color/opacity and save_views of the current case.
"""
import contextlib
import io
import json
import os
import sys
import tempfile
import unittest

import numpy as np
from vtkmodules.vtkCommonCore import vtkLookupTable
from vtkmodules.vtkRenderingCore import vtkColorTransferFunction
from qtpy.QtWidgets import QWidget

from pyNastran.bdf.bdf import BDF
from pyNastran.gui.arg_handling import get_inputs
from pyNastran.gui.gui_objects.gui_result import GuiResult
from pyNastran.gui.headless import create_headless_gui, save_views, CURRENT_CASE
from pyNastran.gui.headless_cases import get_current_fringe_case
from pyNastran.gui.qt_files.scalar_bar import (
    fill_color_function, color_function_to_lookup_table)
from pyNastran.gui.utils.vtk.vtk_utils import (
    create_vtk_cells_of_constant_element_type, numpy_to_vtk_points)
from pyNastran.gui.test.pixel_utils import PIXEL_VIEW_KWARGS, pixel_absent, pixel_allclose, read_pixel_png

PLUGIN_GROUP = 'pynastran.gui.test_plugins'
BUNDLE_GROUP = 'pynastran.gui.test_plugin_bundles'


def _plate_model() -> BDF:
    """a 3x2 CQUAD4 plate (element ids 1-6) in z=0"""
    model = BDF(debug=None)
    model.add_mat1(1, 1e7, None, 0.3)
    model.add_pshell(1, mid1=1, t=0.1)
    nid = 1
    for j in range(3):
        for i in range(4):
            model.add_grid(nid, [float(i), float(j), 0.])
            nid += 1
    eid = 1
    for j in range(2):
        for i in range(3):
            n1 = 1 + i + 4 * j
            model.add_cquad4(eid, 1, [n1, n1 + 1, n1 + 5, n1 + 4])
            eid += 1
    return model


def _count_magenta(png_filename: str) -> int:
    """counts the (shaded) magenta pixels, r = b >> g"""
    rgb = read_pixel_png(png_filename)
    red, green, blue = rgb[..., 0], rgb[..., 1], rgb[..., 2]
    return int(np.sum((red > 80) & (np.abs(red - blue) < 10) & (green < red // 3)))


def _write_plugin_package(tmp_dir: str) -> None:
    """
    Writes a tiny installed-looking package (module + dist-info with an
    entry point in PLUGIN_GROUP) that importlib.metadata finds on sys.path
    """
    with open(os.path.join(tmp_dir, 'tmp_gui_plugin.py'), 'w') as file_obj:
        file_obj.write(
            'from pyNastran.gui.plugins.module import Module\n'
            'class Plugin(Module):\n'
            '    def get_tools_checkables(self):\n'
            "        tools = [('tmp_plugin_tool', 'Tmp Tool', '', None, 'tip', self.on_tool)]\n"
            "        return tools, {'tmp_plugin_tool': False}\n"
            '    def on_tool(self):\n'
            '        self.ran = True\n'
            'class Broken(Module):\n'
            '    def __init__(self, gui):\n'
            "        raise RuntimeError('broken plugin')\n"
            'class BundledPlugin(Module):\n'
            '    def get_tools_checkables(self):\n'
            "        return [('tmp_bundle_tool', 'Tmp Bundle Tool', '', None, 'tip', None)], {}\n"
            'def get_plugins():\n'
            "    return {'bundled': 'tmp_gui_plugin:BundledPlugin', 'bundled_missing': 'tmp_gui_plugin:Missing'}\n"
            'def get_bad_bundle():\n'
            "    return ['not a dict']\n")
    dist_info = os.path.join(tmp_dir, 'tmp_gui_plugin-1.0.dist-info')
    os.makedirs(dist_info)
    with open(os.path.join(dist_info, 'METADATA'), 'w') as file_obj:
        file_obj.write('Metadata-Version: 2.1\nName: tmp_gui_plugin\nVersion: 1.0\n')
    with open(os.path.join(dist_info, 'entry_points.txt'), 'w') as file_obj:
        file_obj.write(f'[{PLUGIN_GROUP}]\n'
                       'good = tmp_gui_plugin:Plugin\n'
                       'broken = tmp_gui_plugin:Broken\n'
                       'missing = tmp_gui_plugin_missing:Plugin\n'
                       f'[{BUNDLE_GROUP}]\n'
                       'tmp_bundle = tmp_gui_plugin:get_plugins\n'
                       'bad_bundle = tmp_gui_plugin:get_bad_bundle\n')


class TestGuiApi(unittest.TestCase):
    """the programmatic GUI API on a BDF object loaded into a headless GUI"""

    @classmethod
    def setUpClass(cls) -> None:
        cls.gui = create_headless_gui(400, 300, default_settings=True)
        cls.gui.settings.set_nan_color((1., 1., 1.), 1.0, render=False, quiet=True)
        cls.tmp = tempfile.TemporaryDirectory()

    @classmethod
    def tearDownClass(cls) -> None:
        cls.tmp.cleanup()

    def setUp(self) -> None:
        gui = self.gui
        is_failed = gui.on_load_geometry(_plate_model(), geometry_format='nastran',
                                         stop_on_failure=True)
        self.assertFalse(is_failed)

    def test_load_model_and_add_results(self) -> None:
        """
        Tests (exact):
         - a BDF object loads without a file (element ids 1-6) and is
           cross-referenced if it wasn't
         - a model object without a geometry_format fails
         - infile_name=False (the Load Geometry button's checked flag) opens
           the file popup instead of failing as a model object
         - add_results returns new contiguous icases depth first for a nested
           form, the values round trip, and the sidebar shows the folder
         - get_current_fringe_case follows cycle_results_explicit and is None
           with no fringe
        """
        gui = self.gui
        np.testing.assert_array_equal(gui.element_ids, np.arange(1, 7))
        model = _plate_model()
        self.assertFalse(gui.on_load_geometry(model, geometry_format='nastran'))
        self.assertIsNotNone(model.elements[1].nodes_ref)
        self.assertIsNotNone(model.properties[1].mid1_ref)
        self.assertTrue(gui.on_load_geometry(_plate_model(), geometry_format=None))
        self.assertFalse(gui.on_load_geometry(_plate_model(), geometry_format='nastran'))

        # the Load Geometry action passes QAction.triggered's checked=False;
        # it must go to the file popup, not be treated as a model object
        calls = []
        load_actions = gui.load_actions
        load_actions._load_geometry_filename = lambda *args: calls.append(args) or (True, None)
        try:
            self.assertTrue(gui.on_load_geometry(False))
        finally:
            del load_actions._load_geometry_filename
        self.assertEqual(calls, [(None, None)])

        values =np.array([1., 2., np.nan, 4., 5., 6.])
        res = GuiResult(0, 'v', 'v', 'centroid', values)
        bands = [(f'{k}', GuiResult(0, 'b', f'b{k}', 'centroid', values * k), f'band {k}')
                 for k in range(3)]
        ncase0 = len(gui.result_cases)
        icases = gui.add_results([('Tool', [('v', res), ('bands', bands)])])
        self.assertEqual(len(icases), 4)
        self.assertEqual(icases, list(range(icases[0], icases[0] + 4)))
        self.assertGreaterEqual(icases[0], ncase0)
        for icase, obj in zip(icases, [res] + [band[1] for band in bands]):
            self.assertIs(gui.result_cases[icase][0], obj)
        labels = [item[0] for item in gui.get_form()]
        self.assertIn('Tool', labels)

        gui.on_clear_results()
        self.assertIsNone(get_current_fringe_case(gui))
        gui.cycle_results_explicit(icases[2])
        self.assertEqual(get_current_fringe_case(gui), icases[2])
        unused_name, data = gui.get_name_result_data(icases[2])
        np.testing.assert_array_equal(data, values)

        # update=False doesn't touch the sidebar; the ids keep counting
        icases2 = gui.add_results([('x', GuiResult(0, 'x', 'x', 'centroid', values))],
                                  update=False)
        self.assertEqual(icases2, [icases[-1] + 1])

    def test_highlight_and_pick(self) -> None:
        """
        Tests (exact):
         - highlight_elements makes an actor of the found elements only
           (missing ids are skipped) and returns None when none are found
         - emit_element_picked maps the cell id to the element id and emits
           element_picked(eid, cell_id, xyz); a bad cell id emits nothing
         - the pick_element mouse mode turns on/off
        """
        gui = self.gui
        actor = gui.mark_actions.highlight_elements([2, 3, 99], color=(1., 0., 1.))
        self.assertIsNotNone(actor)
        self.assertEqual(actor.GetMapper().GetInput().GetNumberOfCells(), 2)
        self.assertIsNone(gui.mark_actions.highlight_elements([99]))
        gui.rend.RemoveActor(actor)

        picked = []
        gui.element_picked.connect(lambda eid, cell_id, xyz: picked.append((eid, cell_id, xyz)))
        self.assertEqual(gui.mouse_actions.emit_element_picked(3, (0., 1., 2.)), 4)
        self.assertEqual(picked, [(4, 3, (0., 1., 2.))])
        self.assertIsNone(gui.mouse_actions.emit_element_picked(100, (0., 0., 0.)))
        self.assertEqual(len(picked), 1)
        gui.element_picked.disconnect()
        gui.mouse_actions.on_pick_element(True)
        gui.mouse_actions.on_pick_element(False)

    def test_named_highlights(self) -> None:
        """
        Tests (exact):
         - highlight_elements/highlight_nodes/highlight_ids(name=...) add their
           actors to the named set; name=None doesn't track the actor
         - clear_highlight(regex) removes the actors of the sets whose names
           match at the start ('sea*' -> 'sea', 'sea_walls'; not 'probe')
           and returns the cleared names; no match clears nothing
        """
        from pyNastran.gui.headless_draw import highlight_ids
        gui = self.gui
        marks = gui.mark_actions
        actors = gui.rend.GetActors()
        nactors0 = actors.GetNumberOfItems()
        untracked = marks.highlight_elements([2])
        sea = marks.highlight_elements([2, 3], name='sea')
        marks.highlight_elements([4], name='sea')
        marks.highlight_nodes([1, 2], name='sea_walls')
        probe = highlight_ids(gui, element_ids=np.array([5]), label=True, name='probe')
        self.assertEqual(len(marks.highlights['sea']), 2)
        self.assertEqual(len(marks.highlights['sea_walls']), 1)
        self.assertEqual(marks.highlights['probe'], probe)
        self.assertIn(sea, marks.highlights['sea'])
        self.assertEqual(gui.rend.GetActors().GetNumberOfItems(), nactors0 + 4 + len(probe))

        self.assertEqual(marks.clear_highlight('nope'), [])
        self.assertEqual(sorted(marks.clear_highlight('sea*')), ['sea', 'sea_walls'])
        self.assertEqual(list(marks.highlights), ['probe'])
        self.assertEqual(gui.rend.GetActors().GetNumberOfItems(), nactors0 + 1 + len(probe))
        self.assertEqual(marks.clear_highlight(), ['probe'])
        self.assertEqual(marks.highlights, {})
        self.assertEqual(gui.rend.GetActors().GetNumberOfItems(), nactors0 + 1)
        gui.rend.RemoveActor(untracked)

    def test_nan_color_and_save_views(self) -> None:
        """
        Tests (pixel counts: pixel_utils defaults, rel rtol=0.2; else exact):
         - save_views defaults to the current fringe case (the NaN cell is
           drawn), icase=None draws the plain geometry (no NaN cell)
         - NaN opacity 1 draws the magenta NaN element, 0.3 blends it
           (fewer pure magenta pixels), 0 hides it (< 10% of the opacity 1
           count; software GL leaves a few anti-aliased edge pixels)
         - opacity < 1 uses the sampled vtkLookupTable (same colors as the
           color function at the ends, NaN alpha = the opacity);
           opacity 1 goes back to the color function
         - with opacity < 1, a NaN-free fringe keeps the color function, so
           the model isn't drawn translucent (the NaN fringe is)
        """
        gui = self.gui
        values = np.array([1., 2., np.nan, 4., 5., 6.])
        icase = gui.add_results([('v', GuiResult(0, 'v', 'v', 'centroid', values))])[0]
        gui.cycle_results_explicit(icase)
        settings = gui.settings
        png = os.path.join(self.tmp.name, 'nan.png')
        counts = {}
        for opacity in (1.0, 0.3, 0.0):
            settings.set_nan_color((1., 0., 1.), opacity, quiet=True)
            lut = gui.grid_mapper.GetLookupTable()
            if opacity < 1.0:
                self.assertIsInstance(lut, vtkLookupTable)
                self.assertEqual(lut.GetNanColor(), (1., 0., 1., opacity))
                self.assertEqual(lut.GetTableRange(), (1., 6.))
                rgba = lut.GetTableValue(lut.GetNumberOfTableValues() - 1)
                self.assertEqual(rgba[:3], gui.color_function.GetColor(6.))
            else:
                self.assertIsInstance(lut, vtkColorTransferFunction)
            save_views(gui, png, views=['iso'], **PIXEL_VIEW_KWARGS)
            counts[opacity] = _count_magenta(png)
        pixel_allclose(counts[1.0], 3400, label='opaque NaN cell')
        self.assertLess(counts[0.3], counts[1.0])
        # opacity 0 hides the NaN cell; software GL (Mesa llvmpipe under
        # xvfb on CI) still leaves a few blended edge pixels, so not == 0
        self.assertLess(counts[0.0], 0.1 * counts[1.0], counts)

        settings.set_nan_color((1., 0., 1.), 1.0, quiet=True)
        save_views(gui, png, views=['iso'], icase=CURRENT_CASE, **PIXEL_VIEW_KWARGS)
        pixel_allclose(_count_magenta(png), counts[1.0], label='current case NaN cell')
        save_views(gui, png, views=['iso'], icase=None, **PIXEL_VIEW_KWARGS)
        pixel_absent(_count_magenta(png), label='geometry has no NaN cell')

        # a NaN-free fringe stays opaque with NaN opacity < 1 (a translucent
        # NaN color would otherwise make VTK draw the whole model translucent)
        settings.set_nan_color((1., 0., 1.), 0.3, quiet=True)
        main_actor = gui.geometry_actors['main']
        gui.cycle_results_explicit(icase)
        self.assertIsInstance(gui.grid_mapper.GetLookupTable(), vtkLookupTable)
        self.assertTrue(main_actor.HasTranslucentPolygonalGeometry())
        # depth peeling keeps the opaque (finite) cells of a translucent
        # model from being see-through
        self.assertTrue(gui.rend.GetUseDepthPeeling())
        icase_finite = gui.add_results([('v2', GuiResult(0, 'v2', 'v2', 'centroid',
                                                         np.arange(1., 7.)))])[0]
        gui.cycle_results_explicit(icase_finite)
        self.assertIsInstance(gui.grid_mapper.GetLookupTable(), vtkColorTransferFunction)
        self.assertFalse(main_actor.HasTranslucentPolygonalGeometry())
        settings.set_nan_color((1., 1., 1.), 1.0, quiet=True)

    def test_alt_grid_cell_scalars(self) -> None:
        """
        Tests (exact):
         - an alt grid colored by cell values uses a vtkLookupTable over the
           value range (min=blue, max=red), with the NaN color/opacity
         - changing the NaN color updates the alt grid's table
         - clear_alt_grid_cell_scalars turns the scalars off
        """
        gui = self.gui
        name = 'tmp_cells'
        gui.create_alternate_vtk_grid(name, color=(255, 0, 0), representation='surface')
        grid = gui.alt_grids[name]
        xyz = np.array([[0, 0, 1.], [1, 0, 1], [1, 1, 1], [0, 1, 1], [2, 0, 1], [2, 1, 1]])
        create_vtk_cells_of_constant_element_type(grid, np.array([[0, 1, 2, 3], [1, 4, 5, 2]]), 9)
        grid.SetPoints(numpy_to_vtk_points(xyz))
        gui.tool_actions.add_alt_geometry(grid, name)

        lut = gui.set_alt_grid_cell_scalars(name, np.array([0., 10.]))
        self.assertIsInstance(lut, vtkLookupTable)
        self.assertIs(gui.alt_grid_lookup_tables[name], lut)
        blue, red = [0.] * 3, [0.] * 3
        lut.GetColor(0., blue)
        lut.GetColor(10., red)
        self.assertEqual(blue, [0., 0., 1.])
        self.assertEqual(red, [1., 0., 0.])
        mapper = gui.geometry_actors[name].GetMapper()
        self.assertTrue(mapper.GetScalarVisibility())

        gui.settings.set_nan_color((0., 1., 0.), 0.5, quiet=True)
        self.assertEqual(lut.GetNanColor(), (0., 1., 0., 0.5))
        gui.settings.set_nan_color((1., 1., 1.), 1.0, quiet=True)

        gui.clear_alt_grid_cell_scalars(name)
        self.assertFalse(mapper.GetScalarVisibility())
        self.assertNotIn(name, gui.alt_grid_lookup_tables)

    def test_color_function_to_lookup_table(self) -> None:
        """
        Tests (1e-12):
         - fill_color_function + color_function_to_lookup_table: the table
           ends match the color function, the above/below range colors and
           the NaN RGBA carry over, and min == max doesn't divide by zero
        """
        color_function = fill_color_function(vtkColorTransferFunction(), -2., 3., 11)
        color_function.SetUseAboveRangeColor(True)
        color_function.SetAboveRangeColor(0., 1., 0.)
        lut = color_function_to_lookup_table(color_function, -2., 3., nan_color=(0., 0., 0.),
                                             nan_opacity=0.25, nvalues=64)
        self.assertEqual(lut.GetNumberOfTableValues(), 64)
        np.testing.assert_allclose(lut.GetTableValue(0)[:3], color_function.GetColor(-2.),
                                   atol=1e-12)
        np.testing.assert_allclose(lut.GetTableValue(63)[:3], color_function.GetColor(3.),
                                   atol=1e-12)
        self.assertTrue(lut.GetUseAboveRangeColor())
        self.assertEqual(lut.GetAboveRangeColor(), (0., 1., 0., 1.))
        self.assertFalse(lut.GetUseBelowRangeColor())
        self.assertEqual(lut.GetNanColor(), (0., 0., 0., 0.25))
        lut = color_function_to_lookup_table(color_function, 1., 1.)
        self.assertEqual(lut.GetTableRange(), (1., 2.))


class TestGuiInputs(unittest.TestCase):
    """GUI construction inputs and entry-point plugins"""

    def test_settings_file_quit_on_close_plugins(self) -> None:
        """
        Tests (exact):
         - settings_filename: the settings are read from / written to that
           json (nan_color/nan_opacity round trip), not ~/pyNastranGUI.json
         - quit_on_close=False: closing the window doesn't quit the app
         - entry-point plugins: the good plugin loads and its tool is in the
           Tools menu; broken / missing plugins are logged and skipped; a
           second load skips the already loaded plugin
         - plugin bundles: a bundle's plugins load like entry points (in
           PLUGIN_GROUP); a missing bundled class and a bundle that doesn't
           return a dict are load errors
         - closing the window closes a parentless add_window plugin window
           (Module.on_close), so it can't outlive the GUI
        """
        gui0 = create_headless_gui(200, 200, default_settings=True)  # makes the QApplication
        with tempfile.TemporaryDirectory() as tmp_dir:
            settings_filename = os.path.join(tmp_dir, 'tmp_settings.json')
            with open(settings_filename, 'w') as file_obj:
                json.dump({'nan_color': [0.25, 0.5, 0.75], 'nan_opacity': 0.5}, file_obj)
            _write_plugin_package(tmp_dir)
            sys.path.insert(0, tmp_dir)
            try:
                inputs = get_inputs(argv=[])
                inputs['is_gui'] = False
                inputs['settings_filename'] = settings_filename
                inputs['quit_on_close'] = False
                gui = type(gui0)(inputs)
                self.assertEqual(gui.settings_filename, settings_filename)
                self.assertFalse(gui.quit_on_close)
                self.assertEqual(tuple(gui.settings.nan_color), (0.25, 0.5, 0.75))
                self.assertEqual(gui.settings.nan_opacity, 0.5)

                names = gui._load_entry_point_plugins(PLUGIN_GROUP, BUNDLE_GROUP)
                self.assertEqual(sorted(names), ['bundled', 'good'])
                self.assertIn('good', gui.modules)
                self.assertNotIn('broken', gui.modules)
                self.assertNotIn('bundled_missing', gui.modules)
                # a bundle's plugins are entry points in PLUGIN_GROUP (so they
                # can be turned off/on); a bad bundle is a load error
                self.assertEqual(gui.plugin_entry_points['bundled'].group, PLUGIN_GROUP)
                error_names = [error[0] for error in gui.plugin_load_errors]
                self.assertIn('bad_bundle', error_names)
                self.assertIn('bundled_missing', error_names)
                self.assertEqual(gui._load_entry_point_plugins(PLUGIN_GROUP, BUNDLE_GROUP), [])
                gui._add_plugin_menus()
                self.assertIn('tmp_plugin_tool', gui.actions)
                self.assertIn('tmp_bundle_tool', gui.actions)
                self.assertTrue(gui.menu_tools.isEnabled())
                gui.actions['tmp_plugin_tool'].trigger()
                self.assertTrue(gui.modules['good'].ran)

                gui.settings.set_nan_color((0.1, 0.2, 0.3), 0.75, render=False, quiet=True)
                plugin_window = gui.modules['good'].add_window(QWidget())  # no parent
                plugin_window.show()
                self.assertTrue(plugin_window.isVisible())
                gui.close()
                self.assertFalse(plugin_window.isVisible())
                with open(settings_filename, 'r') as file_obj:
                    saved = json.load(file_obj)
                self.assertEqual(saved['nan_color'], [0.1, 0.2, 0.3])
                self.assertEqual(saved['nan_opacity'], 0.75)
            finally:
                sys.path.remove(tmp_dir)
                sys.modules.pop('tmp_gui_plugin', None)

    def test_startup_crash_dumps_log(self) -> None:
        """
        Crashing during MainWindow startup dumps buffered HTML log messages
        to stdout (compatible with cpylog 1.6.0 SimpleLogger.stdout_logging):
         - early crash (before log_widget exists)
         - late crash in setup_post (after log_widget exists)
         - normal startup clears the startup buffer without dumping
        """
        gui0 = create_headless_gui(200, 200, default_settings=True)  # makes the QApplication
        self.assertIsNone(gui0._startup_log_messages)
        MainWindow = type(gui0)

        class EarlyCrashWindow(MainWindow):
            def _load_user_tool_modules(self) -> None:
                self.log.info('early startup info message')
                self.log.error('early startup error message')
                raise RuntimeError('early startup boom')

        class LateCrashWindow(MainWindow):
            def setup_post(self, inputs) -> None:
                self.settings.show_debug = False
                self.log.debug('late startup debug message')
                self.log.warning('late startup warning message')
                self.log_error('late startup gui error')
                raise RuntimeError('late startup boom')

        with tempfile.TemporaryDirectory() as tmp_dir:
            settings_filename = os.path.join(tmp_dir, 'tmp_settings.json')
            for cls, expected_msgs, err_msg in [
                (EarlyCrashWindow,
                 ['early startup info message', 'early startup error message'],
                 'early startup boom'),
                (LateCrashWindow,
                 ['late startup debug message', 'late startup warning message', 'late startup gui error'],
                 'late startup boom'),
            ]:
                inputs = get_inputs(argv=[])
                inputs['is_gui'] = False
                inputs['settings_filename'] = settings_filename
                inputs['quit_on_close'] = False
                buf = io.StringIO()
                with contextlib.redirect_stdout(buf):
                    with self.assertRaisesRegex(RuntimeError, err_msg):
                        cls(inputs)
                output = buf.getvalue()
                for expected in expected_msgs:
                    self.assertIn(expected, output)

    def test_startup_with_nastran_disabled(self) -> None:
        """
        Starting MainWindow with 'nastran' disabled in format_enabled must
        succeed: 'min' and 'max' toolbar actions are format-independent,
        Nastran toolbar actions ('caero', etc.) are registered iff 'nastran'
        or 'nastranv' is enabled, and 'nastran_aero' is disabled (in both
        MainWindow and Preferences) when neither 'nastran' nor 'nastranv'
        is enabled.
        """
        gui0 = create_headless_gui(200, 200, default_settings=True)  # makes the QApplication
        MainWindow = type(gui0)
        with tempfile.TemporaryDirectory() as tmp_dir:
            for format_enabled, expect_nastran_tools in [
                ({'nastran': False}, True),
                ({'nastran': False, 'nastranv': False}, False),
            ]:
                settings_filename = os.path.join(tmp_dir, 'tmp_settings.json')
                with open(settings_filename, 'w', encoding='utf-8') as file_obj:
                    json.dump({'format_enabled': format_enabled}, file_obj)
                inputs = get_inputs(argv=[])
                inputs['is_gui'] = False
                inputs['settings_filename'] = settings_filename
                inputs['quit_on_close'] = False
                win = MainWindow(inputs)
                try:
                    self.assertNotIn('nastran', win.fmt_order)
                    self.assertIn('min', win.actions)
                    self.assertIn('max', win.actions)
                    if expect_nastran_tools:
                        self.assertIn('caero', win.actions)
                        self.assertIn('nastran_aero', win.fmt_order)
                    else:
                        self.assertNotIn('caero', win.actions)
                        self.assertNotIn('nastran_aero', win.fmt_order)
                        self.assertFalse(win.is_format_enabled('nastran_aero'))

                    # Preferences Formats tab disables/unchecks nastran_aero without a source
                    from pyNastran.gui.menus.preferences.preferences import PreferencesWindow
                    pref_data = win.preferences_obj.get_preferences_data()
                    pref_win = PreferencesWindow(pref_data, win_parent=win)
                    try:
                        aero_cb = pref_win.format_checkboxes['nastran_aero']
                        nastran_cb = pref_win.format_checkboxes['nastran']
                        nastranv_cb = pref_win.format_checkboxes['nastranv']
                        self.assertEqual(aero_cb.isEnabled(), expect_nastran_tools)
                        if not expect_nastran_tools:
                            self.assertFalse(aero_cb.isChecked())
                            nastranv_cb.setChecked(True)
                            self.assertTrue(aero_cb.isEnabled())
                            nastranv_cb.setChecked(False)
                            self.assertFalse(aero_cb.isEnabled())
                            self.assertFalse(aero_cb.isChecked())
                        else:
                            self.assertTrue(aero_cb.isChecked())
                            nastran_cb.setChecked(False)
                            nastranv_cb.setChecked(False)
                            self.assertFalse(aero_cb.isEnabled())
                            self.assertFalse(aero_cb.isChecked())
                    finally:
                        pref_win.close()
                finally:
                    win.close()

            # CLI / auto-detected 'nastran' falls back to 'nastranv' when nastran is disabled
            bdf_filename = os.path.join(tmp_dir, 'plate.bdf')
            _plate_model().write_bdf(bdf_filename)
            settings_filename = os.path.join(tmp_dir, 'tmp_fallback_settings.json')
            with open(settings_filename, 'w', encoding='utf-8') as file_obj:
                json.dump({'format_enabled': {'nastran': False}}, file_obj)
            inputs = get_inputs(argv=['pyNastranGUI', bdf_filename])
            inputs['is_gui'] = False
            inputs['settings_filename'] = settings_filename
            inputs['quit_on_close'] = False
            win = MainWindow(inputs)
            try:
                self.assertEqual(win.format, 'nastranv')
                self.assertEqual(win.nelements, 6)
            finally:
                win.close()


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
