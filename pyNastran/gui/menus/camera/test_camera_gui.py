"""tests the Camera Views menu in a headless GUI"""
import json
import os
import tempfile
import unittest

import numpy as np

from pyNastran.bdf.bdf import BDF
from pyNastran.gui.headless import create_headless_gui, load_model
from pyNastran.gui.menus.camera.camera import CameraWindow
from pyNastran.gui.utils.qt.qsettings import QSettingsLike2


def _plate() -> BDF:
    """one CQUAD4 in the xy plane"""
    model = BDF(debug=None)
    for nid, xyz in enumerate([[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.]], start=1):
        model.add_grid(nid, xyz)
    model.add_cquad4(1, 1, [1, 2, 3, 4])
    model.add_pshell(1, mid1=1, t=0.1)
    model.add_mat1(1, 1e7, None, 0.3)
    return model


class TestCameraGui(unittest.TestCase):
    def test_camera_object(self):
        """
        Tests CameraObject (positions exact to 1e-12):
         - save_camera stores the current camera; on_set_camera restores it
         - next_name skips used 'Camera N' names
         - rename keeps the order; blank/duplicate/missing names raise
         - move_camera reorders (clipped at the ends)
         - export -> import round trips; a bad file raises and changes nothing
        """
        gui = create_headless_gui(200, 150, default_settings=True)
        load_model(gui, _plate())
        cam = gui.camera_obj
        self.assertEqual(cam.next_name(), 'Camera 1')

        gui.view_actions.update_camera('+z')
        cam.save_camera('top')
        top_position = np.array(cam.cameras['top']['position'])
        gui.view_actions.update_camera('+x')
        cam.save_camera('back')
        cam.save_camera('Camera 3')
        self.assertEqual(cam.next_name(), 'Camera 4')

        cam.on_set_camera('top')
        np.testing.assert_allclose(gui.get_camera_data()['position'], top_position, atol=1e-12)

        cam.rename_camera('back', 'aft')
        self.assertEqual(list(cam.cameras), ['top', 'aft', 'Camera 3'])
        with self.assertRaises(ValueError):
            cam.rename_camera('aft', 'top')
        with self.assertRaises(ValueError):
            cam.rename_camera('aft', '  ')
        with self.assertRaises(KeyError):
            cam.rename_camera('missing', 'new')

        cam.move_camera('Camera 3', -1)
        self.assertEqual(list(cam.cameras), ['top', 'Camera 3', 'aft'])
        cam.move_camera('top', -1)
        self.assertEqual(list(cam.cameras), ['top', 'Camera 3', 'aft'])

        with tempfile.TemporaryDirectory() as tmp_dir:
            json_filename = os.path.join(tmp_dir, 'cameras.json')
            cam.export_cameras(json_filename)
            saved = dict(cam.cameras)
            cam.cameras = {}
            self.assertEqual(cam.import_cameras(json_filename), ['top', 'Camera 3', 'aft'])
            np.testing.assert_allclose(cam.cameras['top']['position'],
                                       saved['top']['position'], atol=1e-12)
            cam.on_set_camera('aft')

            bad_filename = os.path.join(tmp_dir, 'bad.json')
            with open(bad_filename, 'w') as json_file:
                json.dump({'cameras': {'ok': saved['top'], 'bad': {'position': [0, 0, 1]}}},
                          json_file)
            with self.assertRaises(KeyError):
                cam.import_cameras(bad_filename)
            self.assertNotIn('ok', cam.cameras)

    def test_camera_settings(self):
        """
        Tests the views are kept across sessions (the pyNastranGUI.json file):
         - Settings.save -> save_json -> load_json -> Settings.load round trips
           the names, order, and positions (exact to 1e-12)
         - a bad camera_views entry is skipped (the old views are kept)
        """
        gui = create_headless_gui(200, 150, default_settings=True)
        load_model(gui, _plate())
        cam = gui.camera_obj
        gui.view_actions.update_camera('+z')
        cam.save_camera('top')
        gui.view_actions.update_camera('+x')
        cam.save_camera('back')
        saved = dict(cam.cameras)

        with tempfile.TemporaryDirectory() as tmp_dir:
            json_filename = os.path.join(tmp_dir, 'pyNastranGUI.json')
            qsettings = QSettingsLike2(json_filename)
            gui.settings.save(qsettings, is_testing=True)
            qsettings.save_json()

            cam.cameras = {}
            qsettings = QSettingsLike2(json_filename)
            qsettings.load_json()
            gui.settings.load(qsettings)
            self.assertEqual(list(cam.cameras), ['top', 'back'])
            for name, camera_data in saved.items():
                np.testing.assert_allclose(cam.cameras[name]['position'],
                                           camera_data['position'], atol=1e-12)
            cam.on_set_camera('back')

            qsettings.setValue('camera_views', {'bad': {'position': [0., 0., 1.]}})
            self.assertFalse(cam.set_cameras_from_settings(qsettings.value('camera_views')))
            gui.settings.load(qsettings)
            self.assertEqual(list(cam.cameras), ['top', 'back'])

    def test_camera_window(self):
        """
        Tests the (offscreen, non-modal) CameraWindow drives the CameraObject:
         - Save uses the default name; a duplicate name is an error (red)
         - Update overwrites the selected view; Go To sets it (exact)
         - editing a name in the table renames; a duplicate is reverted
         - Up/Down and Delete; the buttons follow the selection
         - Import/Export with a filename (no dialog)
         - showing the menu again reuses the window; closing tells the object
        """
        gui = create_headless_gui(200, 150, default_settings=True)
        load_model(gui, _plate())
        cam = gui.camera_obj
        cam.set_camera_menu()
        win = cam._camera_window
        self.assertIsInstance(win, CameraWindow)
        self.assertFalse(win.goto_button.isEnabled())
        self.assertFalse(win.export_button.isEnabled())

        gui.view_actions.update_camera('+z')
        self.assertEqual(win.name_edit.text(), 'Camera 1')
        self.assertTrue(win.on_save())
        self.assertEqual(win.selected_name(), 'Camera 1')
        self.assertEqual(win.name_edit.text(), 'Camera 2')
        win.name_edit.setText('Camera 1')
        self.assertFalse(win.on_save())
        self.assertIn('red', win.status.styleSheet())

        gui.view_actions.update_camera('+x')
        win.name_edit.setText('back')
        self.assertTrue(win.on_save())
        back_position = np.array(gui.get_camera_data()['position'])
        self.assertEqual(win.table.rowCount(), 2)
        projection = 'parallel' if gui.get_camera_data()['parallel_proj'] else 'perspective'
        self.assertEqual(win.table.item(1, 1).text(), projection)

        # rename in the table
        win.table.item(0, 0).setText('top')
        self.assertEqual(list(cam.cameras), ['top', 'back'])
        win.table.item(0, 0).setText('back')  # duplicate -> reverted
        self.assertEqual(list(cam.cameras), ['top', 'back'])
        self.assertEqual(win.table.item(0, 0).text(), 'top')

        # go to / update
        win.table.selectRow(0)
        self.assertTrue(win.on_goto())
        self.assertFalse(win.up_button.isEnabled())
        win.table.selectRow(1)
        gui.view_actions.update_camera('-y')
        self.assertTrue(win.on_update())
        self.assertFalse(np.allclose(cam.cameras['back']['position'], back_position))
        win.table.selectRow(0)
        win.on_goto()
        win.table.selectRow(1)
        win.on_goto()
        np.testing.assert_allclose(gui.get_camera_data()['position'],
                                   cam.cameras['back']['position'], atol=1e-12)

        # move / delete
        self.assertTrue(win.on_move(-1))
        self.assertEqual(list(cam.cameras), ['back', 'top'])
        self.assertEqual(win.selected_name(), 'back')

        with tempfile.TemporaryDirectory() as tmp_dir:
            json_filename = os.path.join(tmp_dir, 'cameras.json')
            self.assertTrue(win.on_export(json_filename))
            self.assertTrue(win.on_delete())
            self.assertEqual(list(cam.cameras), ['top'])
            self.assertEqual(win.selected_name(), 'top')
            self.assertEqual(win.on_import(json_filename), ['back', 'top'])
            self.assertEqual(win.table.rowCount(), 2)
            self.assertEqual(win.on_import(os.path.join(tmp_dir, 'missing.json')), [])
            self.assertIn('red', win.status.styleSheet())

        cam.set_camera_menu()
        self.assertIs(cam._camera_window, win)
        win.on_close()
        self.assertFalse(cam._camera_window_shown)
        self.assertIsNone(cam._camera_window)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
