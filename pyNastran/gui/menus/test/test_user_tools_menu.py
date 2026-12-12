"""tests user tools in the MainWindow Tools menu and the User Tools menu (requires qtpy)"""
import os
import sys
import tempfile

import pyNastran
from pyNastran.gui.menus.test.test_gui_menu import UsesQApplication
from pyNastran.gui.main_window import MainWindow
from pyNastran.gui.menus.user_tools.user_tools import UserToolsWindow
from pyNastran.gui.user_tools import read_user_tools, write_user_tools

PKG_PATH = pyNastran.__path__[0]
TRI_FILENAME = os.path.join(PKG_PATH, 'converters', 'cart3d', 'models', 'threePlugs.a.tri')
BDF_FILENAME = os.path.join(PKG_PATH, '..', 'models', 'solid_bending', 'solid_bending.bdf')


def _write_tool(filename: str, action_name: str, text: str) -> None:
    """writes a user tool with one action that sets gui.tmp_tool_ran"""
    with open(filename, 'w') as py_file:
        py_file.write(
            'from pyNastran.gui.plugins.module import Module\n'
            'class MyTool(Module):\n'
            '    def get_tools_checkables(self):\n'
            f"        return [('{action_name}', '{text}', '', None, 'tip', self.on_tool)], {{}}\n"
            '    def on_tool(self):\n'
            f"        self.gui.tmp_tool_ran = '{action_name}'\n"
            'class Broken(MyTool):\n'
            '    def __init__(self, gui):\n'
            "        raise RuntimeError('broken tool')\n")


def _menu_texts(gui: MainWindow) -> list[str]:
    """the Tools menu text ('' is a separator)"""
    return [action.text() for action in gui.menu_tools.actions()]


class TestUserToolsMenu(UsesQApplication):
    def test_user_tools_gui(self) -> None:
        """
        Tests (exact checks, no tolerances):
         - a *.py user tool from the json is in the Tools menu and runs
         - a tool whose __init__ raises is logged and skipped
         - the Tools menu always ends with User Tools.../Reload Tools
         - Reload Tools re-executes an edited *.py tool (new action, old one removed)
         - the menu adds a row (on_browse), saves the json, and reloads the tools
         - a partial row is an error (nothing written)
         - removing every row and applying removes the tools from the Tools menu
        """
        with tempfile.TemporaryDirectory() as tmp_dir:
            tools_json = os.path.join(tmp_dir, 'pynastrangui_tools.json')
            formats_json = os.path.join(tmp_dir, 'pynastrangui_formats.json')
            tool_py = os.path.join(tmp_dir, 'tmp_tool.py')
            _write_tool(tool_py, 'tmp_action1', 'Tool 1')
            write_user_tools({
                'tmp_tool': {'path': tool_py, 'class': 'MyTool'},
                'tmp_broken': {'path': tool_py, 'class': 'Broken'},
            }, tools_json)
            inputs = {
                'debug': True, 'is_groups': True, 'is_gui': False, 'log': None,
                'geomscript': None, 'postscript': None, 'format': None,
                'user_points': None, 'user_geom': None,
                'user_formats_filename': formats_json,
                'user_tools_filename': tools_json,
            }
            try:
                gui = MainWindow(inputs)
                gui.is_gui = False
                self.assertEqual(gui.user_tool_names, ['tmp_tool'])
                self.assertNotIn('tmp_broken', gui.modules)
                self.assertTrue(gui.menu_tools.isEnabled())
                texts = _menu_texts(gui)
                self.assertIn('Tool 1', texts)
                self.assertEqual(texts[-2:], ['User Tools...', 'Reload Tools'])
                gui.actions['tmp_action1'].trigger()
                self.assertEqual(gui.tmp_tool_ran, 'tmp_action1')

                # edit the file; Reload Tools picks it up
                _write_tool(tool_py, 'tmp_action2', 'Tool 2')
                gui.actions['reload_tools'].trigger()
                self.assertEqual(gui.user_tool_names, ['tmp_tool'])
                self.assertNotIn('tmp_action1', gui.actions)
                texts = _menu_texts(gui)
                self.assertNotIn('Tool 1', texts)
                self.assertIn('Tool 2', texts)
                self.assertEqual(texts.count('Reload Tools'), 1)
                gui.actions['tmp_action2'].trigger()
                self.assertEqual(gui.tmp_tool_ran, 'tmp_action2')

                # menu: add a second tool from another file
                tool2_py = os.path.join(tmp_dir, 'tmp_tool2.py')
                _write_tool(tool2_py, 'tmp_action3', 'Tool 3')
                data = {
                    'font_size': 8,
                    'filename': tools_json,
                    'user_tools': read_user_tools(tools_json),
                }
                window = UserToolsWindow(data, win_parent=gui)
                self.assertEqual(window.table.columnCount(), 3)
                window.on_add()
                window.on_browse(path=tool2_py)
                irow = window.table.rowCount() - 1
                self.assertEqual(window._text(irow, 0), 'tmp_tool2')
                window.table.item(irow, 2).setText('MyTool')
                self.assertTrue(window.on_apply())
                self.assertIn('tmp_tool2', read_user_tools(tools_json))
                self.assertIn('tmp_tool2', gui.user_tool_names)
                self.assertIn('Tool 3', _menu_texts(gui))

                # partial row -> error, nothing written
                window.on_add()
                window.table.item(window.table.rowCount() - 1, 0).setText('partial')
                self.assertFalse(window.on_apply())
                self.assertNotIn('partial', read_user_tools(tools_json))

                # remove everything -> only User Tools.../Reload Tools are left
                for irow in reversed(range(window.table.rowCount())):
                    window.table.setCurrentCell(irow, 0)
                    window.on_remove()
                window.on_ok()
                self.assertEqual(read_user_tools(tools_json), {})
                self.assertEqual(gui.user_tool_names, [])
                self.assertEqual(_menu_texts(gui), ['User Tools...', 'Reload Tools'])
                gui.on_set_user_tools()
            finally:
                for name in ('tmp_tool', 'tmp_broken', 'tmp_tool2'):
                    sys.modules.pop(f'pynastrangui_user_tool_{name}', None)

    def test_tool_formats(self) -> None:
        """
        Tests the format-dependent Tools menu (exact checks, no tolerances):
         - Module.formats=('cart3d',) hides the tool unless cart3d is loaded
         - get_tool_formats() {'tmp_any': ()} keeps that tool always visible
         - Shear, Moment, Torque (nastran/nastran3) is hidden until a nastran
           model is loaded, then the cart3d tool is hidden
         - a hidden action is not visible (so its shortcut doesn't fire)
        """
        with tempfile.TemporaryDirectory() as tmp_dir:
            tools_json = os.path.join(tmp_dir, 'pynastrangui_tools.json')
            tool_py = os.path.join(tmp_dir, 'tmp_fmt_tool.py')
            with open(tool_py, 'w') as py_file:
                py_file.write(
                    'from pyNastran.gui.plugins.module import Module\n'
                    'class FmtTool(Module):\n'
                    "    formats = ('Cart3d',)\n"
                    '    def get_tools_checkables(self):\n'
                    "        tools = [('tmp_cart3d', 'Cart3d Tool', '', None, 'tip', print),\n"
                    "                 ('tmp_any', 'Any Tool', '', None, 'tip', print)]\n"
                    '        return tools, {}\n'
                    '    def get_tool_formats(self):\n'
                    "        return {'tmp_any': ()}\n")
            write_user_tools({'tmp_fmt': {'path': tool_py, 'class': 'FmtTool'}}, tools_json)
            inputs = {
                'debug': True, 'is_groups': True, 'is_gui': False, 'log': None,
                'geomscript': None, 'postscript': None, 'format': None,
                'user_points': None, 'user_geom': None,
                'user_formats_filename': os.path.join(tmp_dir, 'pynastrangui_formats.json'),
                'user_tools_filename': tools_json,
            }
            try:
                gui = MainWindow(inputs)
                gui.is_gui = False
                self.assertEqual(gui.tools_menu_formats['tmp_cart3d'], ('cart3d',))
                self.assertEqual(gui.tools_menu_formats['shear_moment_torque'],
                                 ('nastran', 'nastran3'))
                # nothing loaded
                self.assertEqual(_menu_texts(gui),
                                 ['Any Tool', '', 'User Tools...', 'Reload Tools'])
                self.assertFalse(gui.actions['tmp_cart3d'].isVisible())
                self.assertFalse(gui.actions['shear_moment_torque'].isVisible())

                gui.on_load_geometry(infile_name=TRI_FILENAME, geometry_format='cart3d',
                                     stop_on_failure=True)
                self.assertEqual(_menu_texts(gui),
                                 ['Cart3d Tool', 'Any Tool', '', 'User Tools...', 'Reload Tools'])
                self.assertTrue(gui.actions['tmp_cart3d'].isVisible())

                gui.on_load_geometry(infile_name=BDF_FILENAME, geometry_format='nastran',
                                     stop_on_failure=True)
                self.assertEqual(_menu_texts(gui),
                                 ['Shear, Moment, Torque...', 'Create Coordinate System...',
                                  '', 'Any Tool', '', 'User Tools...', 'Reload Tools'])
                self.assertTrue(gui.actions['shear_moment_torque'].isVisible())
                # create_coord is nastran only (not nastran3)
                self.assertEqual(gui.tools_menu_formats['create_coord'], ('nastran',))
                self.assertFalse(gui.actions['tmp_cart3d'].isVisible())
            finally:
                sys.modules.pop('pynastrangui_user_tool_tmp_fmt', None)


if __name__ == '__main__':  # pragma: no cover
    import unittest
    unittest.main()
