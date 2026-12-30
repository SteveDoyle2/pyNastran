"""
tests that every menu/toolbar action can be used with no model loaded
"""
import json
import os
import sys
import tempfile
import traceback
import unittest
from types import TracebackType
from unittest import mock

from qtpy.QtCore import QTimer
from qtpy.QtWidgets import QApplication, QDialog

import pyNastran
from pyNastran.gui import gui_common
from pyNastran.gui.headless import create_headless_gui

#: actions that leave the test (quit, open a web browser)
SKIP_ACTIONS = {'exit', 'website', 'docs', 'report_issue', 'discussion_forum'}


class TestMenusNoModel(unittest.TestCase):
    def test_menus_no_model_gui(self):
        """
        Tests every action (menus, toolbar, hidden shortcuts) with no model loaded (exact)

         - no action raises (exceptions in Qt slots are caught by sys.excepthook);
           checkable actions are toggled on and back off
         - dialogs (modal or not, including file dialogs) are closed by a
           timer, so exec() calls return

        Notes
        -----
        The offscreen platform has no active modal widget
        (QApplication.activeModalWidget() is None), so every visible
        top-level QDialog is rejected instead.
        """
        gui = create_headless_gui(400, 300, default_settings=True)
        app = QApplication.instance()
        errors: list[str] = []

        def excepthook(etype: type[BaseException], value: BaseException,
                       tb: TracebackType) -> None:
            errors.append(''.join(traceback.format_exception(etype, value, tb)))

        def close_dialogs() -> None:
            for widget in app.topLevelWidgets():
                if isinstance(widget, QDialog) and widget.isVisible():
                    widget.reject()

        timer = QTimer()
        timer.timeout.connect(close_dialogs)
        timer.start(50)
        excepthook_old = sys.excepthook
        sys.excepthook = excepthook
        failed: dict[str, list[str]] = {}
        try:
            for name in sorted(gui.actions):
                if name in SKIP_ACTIONS:
                    continue
                nerrors = len(errors)
                action = gui.actions[name]
                try:
                    action.trigger()
                    if action.isCheckable():
                        action.trigger()
                    app.processEvents()
                except Exception:  # noqa: BLE001 - collect every action's failure
                    errors.append(traceback.format_exc())
                if len(errors) > nerrors:
                    failed[name] = errors[nerrors:]
                close_dialogs()
        finally:
            sys.excepthook = excepthook_old
            timer.stop()
        msg = '\n'.join(f'{name}:\n' + '\n'.join(tbs) for name, tbs in failed.items())
        self.assertEqual(list(failed), [], msg=msg)

    def test_menu_organization_and_pynas_visibility(self):
        """
        Tests menu organization (exact checks):
         - File -> Export submenu contains save_vtk, export_3d, export_recipe
           (and none of them are direct children of File)
         - Model menu exists and holds model_browser, goto_id, show_all_elements,
           and all group actions; none of them are in the View menu
         - pynas actions (load_pynas, save_pynas, save_pynas_as) are hidden when
           PyTables is not installed and visible when PyTables is installed
        """
        with mock.patch.object(gui_common, 'IS_TABLES', False):
            gui = create_headless_gui(400, 300, default_settings=True)
            for name in ('load_pynas', 'save_pynas', 'save_pynas_as'):
                self.assertFalse(gui.actions[name].isVisible(), name)

            # File -> Export submenu
            export_submenus = [
                action.menu() for action in gui.menu_file.actions()
                if action.menu() is not None and action.text() == 'Export'
            ]
            self.assertEqual(len(export_submenus), 1)
            export_actions = export_submenus[0].actions()
            for name in ('save_vtk', 'export_3d', 'export_recipe'):
                self.assertIn(gui.actions[name], export_actions, name)
                self.assertNotIn(gui.actions[name], gui.menu_file.actions(), name)

            # Model menu vs View menu
            model_actions = gui.menu_model.actions()
            view_actions = gui.menu_view.actions()
            expected_model = (
                'model_browser', 'goto_id', 'show_all_elements',
                'modify_groups', 'create_groups_by_property_id',
                'create_groups_by_visible_result', 'create_groups_by_model_group',
            )
            for name in expected_model:
                self.assertIn(gui.actions[name], model_actions, name)
                self.assertNotIn(gui.actions[name], view_actions, name)

        with mock.patch.object(gui_common, 'IS_TABLES', True):
            gui_tables = create_headless_gui(400, 300, default_settings=True)
            for name in ('load_pynas', 'save_pynas', 'save_pynas_as'):
                self.assertTrue(gui_tables.actions[name].isVisible(), name)

    def test_run_script_py_and_json_recipe(self):
        """
        Tests File -> Run Script... (exact checks):
         - action label is 'Run Script...' and keeps its icon
         - file dialog offers Script (*.py *.json)
         - running a .py script executes Python code
         - running a .json headless recipe executes run_recipe and writes output
        """
        gui = create_headless_gui(400, 300, default_settings=True)
        script_action = gui.actions['script']
        self.assertEqual(script_action.text(), 'Run Script...')
        self.assertFalse(script_action.icon().isNull())

        with mock.patch.object(
                gui.load_actions, 'create_load_file_dialog',
                return_value=('', '')) as mock_dialog:
            self.assertFalse(gui.on_run_script())
            wildcard = mock_dialog.call_args[0][0]
            self.assertIn('Script (*.py *.json)', wildcard)

        bdf_filename = os.path.join(
            pyNastran.__path__[0], '..', 'models', 'solid_bending', 'solid_bending.bdf')
        with tempfile.TemporaryDirectory() as tmpdir:
            py_filename = os.path.join(tmpdir, 'test_script.py')
            with open(py_filename, 'w', encoding='utf-8') as f:
                f.write('self._tmp_script_ran = 42\n')
            self.assertTrue(gui.on_run_script(py_filename))
            self.assertEqual(gui._tmp_script_ran, 42)

            out_png = os.path.join(tmpdir, 'shot.png')
            recipe_filename = os.path.join(tmpdir, 'recipe.json')
            recipe = {
                'input': bdf_filename,
                'size': [320, 240],
                'output_dir': tmpdir,
                'shots': [{'output': 'shot.png', 'views': ['iso']}],
            }
            with open(recipe_filename, 'w', encoding='utf-8') as f:
                json.dump(recipe, f)
            self.assertTrue(gui.on_run_script(recipe_filename))
            self.assertTrue(os.path.exists(out_png))
            self.assertEqual(gui.render_window.GetSize(), (400, 300))

            # recipe without 'input' reuses the currently loaded model
            out_png2 = os.path.join(tmpdir, 'shot2.png')
            recipe_no_input = os.path.join(tmpdir, 'recipe_no_input.json')
            with open(recipe_no_input, 'w', encoding='utf-8') as f:
                json.dump({
                    'size': [320, 240],
                    'output_dir': tmpdir,
                    'shots': [{'output': 'shot2.png', 'views': ['+z']}],
                }, f)
            self.assertTrue(gui.on_run_script(recipe_no_input))
            self.assertTrue(os.path.exists(out_png2))
            self.assertEqual(gui.render_window.GetSize(), (400, 300))


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
