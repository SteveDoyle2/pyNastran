"""Tests for NastranToolbarPlugin (shared Nastran Toolbar for nastran & nastranv)."""
import os
import tempfile
import unittest

from qtpy.QtWidgets import QApplication

from pyNastran.gui.arg_handling import get_inputs
from pyNastran.gui.main_window import MainWindow
from pyNastran.gui.plugins.nastran_toolbar import TOOLBAR_ACTIONS
from pyNastran.gui.utils.vtk.point_scaling import is_point_scaled

_APP = QApplication.instance() or QApplication([])

_TEST_BDF = """\
SOL 101
CEND
BEGIN BULK
GRID,1,,0.,0.,0.
GRID,2,,1.,0.,0.
GRID,3,,1.,1.,0.
GRID,4,,0.,1.,0.
CQUAD4,1,1,1,2,3,4
PSHELL,1,1,0.1
MAT1,1,1.0e7,,0.3
CONM2,10,1,,2.5
CONM2,11,3,,5.0
AERO,0,,1.0,1.225
CAERO1,1000,1001,,2,2,,,1
,0.,0.,0.,1.,0.,1.,0.,1.
PAERO1,1001
ENDDATA
"""


class TestNastranToolbarPlugin(unittest.TestCase):
    def setUp(self) -> None:
        self.tmpdir = tempfile.TemporaryDirectory()
        self.bdf_filename = os.path.join(self.tmpdir.name, 'model.bdf')
        with open(self.bdf_filename, 'w', encoding='utf-8') as f:
            f.write(_TEST_BDF)
        settings_filename = os.path.join(self.tmpdir.name, 'settings.json')
        inputs = get_inputs(argv=['pyNastranGUI'])
        inputs['is_gui'] = False
        inputs['settings_filename'] = settings_filename
        inputs['user_tools_filename'] = os.path.join(self.tmpdir.name, 'tools.json')
        inputs['user_formats_filename'] = os.path.join(self.tmpdir.name, 'formats.json')
        inputs['disabled_plugins_filename'] = os.path.join(self.tmpdir.name, 'disabled.json')
        self.gui = MainWindow(inputs=inputs)

    def tearDown(self) -> None:
        self.gui.close()
        self.tmpdir.cleanup()

    def test_nastranv_toolbar_with_nastran_disabled(self) -> None:
        gui = self.gui
        # Disable legacy NastranIO ('nastran'), keeping only 'nastranv'
        gui.settings.format_enabled['nastran'] = False
        gui.update_formats()
        self.assertNotIn('nastran', gui.fmt_order)
        self.assertIn('nastranv', gui.fmt_order)

        # Toolbar plugin is loaded, toolbar not shown before a model is loaded
        self.assertIn('nastran_toolbar', gui.modules)
        if hasattr(gui, 'nastran_toolbar'):
            self.assertFalse(gui.nastran_toolbar.isVisibleTo(gui))

        gui.on_load_geometry(infile_name=self.bdf_filename, geometry_format='nastranv',
                             stop_on_failure=True)

        # Shared Nastran Toolbar is created and visible with all 4 actions
        self.assertTrue(hasattr(gui, 'nastran_toolbar'))
        self.assertTrue(gui.nastran_toolbar.isVisibleTo(gui))
        self.assertTrue(gui.actions['nastran'].isVisible())
        expected_actions = [gui.actions[name] for name in TOOLBAR_ACTIONS]
        self.assertEqual(list(gui.nastran_toolbar.actions()), expected_actions)
        for name in TOOLBAR_ACTIONS:
            self.assertNotIn('(pyNastran)', gui.actions[name].text())

        # CONM2 visibility toggle
        self.assertIn('conm2', gui.alt_grids)
        self.assertTrue(gui.geometry_properties['conm2'].is_visible)
        gui.toggle_conms()
        self.assertFalse(gui.geometry_properties['conm2'].is_visible)
        gui.toggle_conms()
        self.assertTrue(gui.geometry_properties['conm2'].is_visible)

        # Mass scaling toggle
        self.assertFalse(is_point_scaled(gui, 'conm2'))
        gui.toggle_mass_scaling()
        self.assertTrue(is_point_scaled(gui, 'conm2'))
        gui.toggle_mass_scaling()
        self.assertFalse(is_point_scaled(gui, 'conm2'))

        # CAERO panels and boxes toggles
        self.assertIn('caero', gui.alt_grids)
        self.assertIn('caero_boxes', gui.alt_grids)
        self.assertTrue(gui.geometry_properties['caero'].is_visible)
        self.assertFalse(gui.geometry_properties['caero_boxes'].is_visible)
        gui.toggle_caero_boxes()
        self.assertFalse(gui.geometry_properties['caero'].is_visible)
        self.assertTrue(gui.geometry_properties['caero_boxes'].is_visible)
        gui.toggle_caero_panels()
        self.assertFalse(gui.geometry_properties['caero'].is_visible)
        self.assertFalse(gui.geometry_properties['caero_boxes'].is_visible)
        gui.toggle_caero_panels()
        self.assertTrue(gui.geometry_properties['caero_boxes'].is_visible)

        # Switching to a non-Nastran format hides the toolbar
        gui.format = 'cart3d'
        gui.update_tools_menu()
        self.assertFalse(gui.nastran_toolbar.isVisibleTo(gui))
        self.assertFalse(gui.actions['nastran'].isVisible())

        # Switching back to nastranv shows the same toolbar without duplicating buttons
        gui.format = 'nastranv'
        gui.update_tools_menu()
        self.assertTrue(gui.nastran_toolbar.isVisibleTo(gui))
        self.assertEqual(list(gui.nastran_toolbar.actions()), expected_actions)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
