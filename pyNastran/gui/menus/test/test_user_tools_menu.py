"""tests user tools in the MainWindow Tools menu and the User Tools menu (requires qtpy)"""
import importlib.metadata
import os
import sys
import tempfile

import pyNastran
from pyNastran.gui.menus.test.test_gui_menu import UsesQApplication
from pyNastran.gui.main_window import MainWindow
from pyNastran.gui.plugins import PLUGIN_ENTRY_POINT_GROUP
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
    """
    the Tools menu text ('' is a separator) without the tools of installed
    packages' entry point plugins (they depend on the environment)
    """
    entry_texts = set()
    for entry_point in importlib.metadata.entry_points(group=PLUGIN_ENTRY_POINT_GROUP):
        module = gui.modules.get(entry_point.name)
        if module is not None:
            tools, unused_checkables = module.get_tools_checkables()
            entry_texts.update(tool[1] for tool in tools)
    texts = []
    for action in gui.menu_tools.actions():
        text = action.text()
        if text in entry_texts:
            if texts and texts[-1] == '':
                texts.pop()  # the plugin's separator
            continue
        texts.append(text)
    return texts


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
         - unchecking Enabled keeps the tool in the json but unloads it
         - a directory (on_browse_dir; blank Class) loads each file's Module
           subclasses as <name>/<stem>.<class>
         - Default unchecks every tool; applying unloads all user tools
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
                self.assertEqual(window.table.columnCount(), 4)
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
                window.table.setCurrentCell(window.table.rowCount() - 1, 0)
                window.on_remove()

                # disable one tool
                self.assertTrue(window.is_enabled(irow))
                window.set_enabled(irow, False)
                self.assertTrue(window.on_apply())
                self.assertFalse(read_user_tools(tools_json)['tmp_tool2']['enabled'])
                self.assertNotIn('tmp_tool2', gui.user_tool_names)
                self.assertNotIn('Tool 3', _menu_texts(gui))
                window.set_enabled(irow, True)

                # a directory of tools; Class is blank
                tools_dir = os.path.join(tmp_dir, 'tmp_tools_dir')
                os.makedirs(tools_dir)
                _write_tool(os.path.join(tools_dir, 'tool_a.py'), 'tmp_action_a', 'Tool A')
                window.on_add()
                window.on_browse_dir(path=tools_dir)
                irow_dir = window.table.rowCount() - 1
                self.assertEqual(window._text(irow_dir, 0), 'tmp_tools_dir')
                self.assertTrue(window.on_apply())
                self.assertEqual(read_user_tools(tools_json)['tmp_tools_dir']['class'], '')
                # Broken raises in __init__ -> logged and skipped
                self.assertIn('tmp_tools_dir/tool_a.MyTool', gui.user_tool_names)
                self.assertNotIn('tmp_tools_dir/tool_a.Broken', gui.user_tool_names)
                self.assertIn('Tool A', _menu_texts(gui))

                # Default -> every user tool is disabled
                window.on_default()
                self.assertFalse(any(window.is_enabled(i) for i in range(window.table.rowCount())))
                self.assertTrue(window.on_apply())
                self.assertEqual(gui.user_tool_names, [])
                self.assertTrue(all(not value['enabled'] for value in read_user_tools(tools_json).values()))
                self.assertEqual(_menu_texts(gui), ['User Tools...', 'Reload Tools'])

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
                for name in list(sys.modules):
                    if name.startswith('pynastrangui_user_tool_'):
                        sys.modules.pop(name)

    def test_user_tool_preferences(self) -> None:
        """
        Tests (exact checks, no tolerances):
         - a plugin gets every preference (font_size, colormap,
           legend_text_size, formats) in self.preferences
         - an add_window window gets the GUI font size, and follows a
           font size change (gui.on_set_font_size)
         - get_on_update() returns the callback; a custom on_update gets the
           new preferences
         - a plugin whose get_on_update() isn't callable is logged and the
           others are still updated
        """
        with tempfile.TemporaryDirectory() as tmp_dir:
            tools_json = os.path.join(tmp_dir, 'pynastrangui_tools.json')
            formats_json = os.path.join(tmp_dir, 'pynastrangui_formats.json')
            tool_py = os.path.join(tmp_dir, 'tmp_pref_tool.py')
            with open(tool_py, 'w') as py_file:
                py_file.write(
                    'from qtpy.QtWidgets import QDialog\n'
                    'from pyNastran.gui.plugins.module import Module\n'
                    'class PrefTool(Module):\n'
                    '    def __init__(self, gui):\n'
                    '        super().__init__(gui)\n'
                    '        self.window = None\n'
                    '        self.nupdates = 0\n'
                    '    def get_tools_checkables(self):\n'
                    "        return [('tmp_pref', 'Pref', '', None, 'tip', self.on_tool)], {}\n"
                    '    def on_tool(self):\n'
                    '        if self.window is None:\n'
                    '            self.window = self.add_window(QDialog())\n'
                    '        return self.window\n'
                    '    def on_update(self, preferences):\n'
                    '        super().on_update(preferences)\n'
                    '        self.nupdates += 1\n'
                    'class BadUpdate(Module):\n'
                    '    def get_on_update(self):\n'
                    '        return None\n')
            write_user_tools({
                'tmp_pref': {'path': tool_py, 'class': 'PrefTool'},
                'tmp_bad': {'path': tool_py, 'class': 'BadUpdate'},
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
                tool = gui.modules['tmp_pref']
                self.assertIn('tmp_bad', gui.modules)
                preferences = tool.preferences
                for key in ('font_size', 'colormap', 'legend_text_size', 'formats'):
                    self.assertIn(key, preferences)
                self.assertEqual(preferences['font_size'], gui.settings.font_size)
                self.assertGreaterEqual(tool.nupdates, 1)  # startup
                self.assertEqual(tool.get_on_update(), tool.on_update)

                window = tool.on_tool()
                self.assertEqual(window.font().pointSize(), gui.settings.font_size)
                font_size = gui.settings.font_size + 2
                nupdates = tool.nupdates
                gui.on_set_font_size(font_size)
                self.assertEqual(tool.nupdates, nupdates + 1)
                self.assertEqual(tool.preferences['font_size'], font_size)
                self.assertEqual(window.font().pointSize(), font_size)
                # each plugin gets a copy
                tool.preferences['colormap'] = 'tmp'
                self.assertNotEqual(gui.get_plugin_preferences()['colormap'], 'tmp')
            finally:
                for name in list(sys.modules):
                    if name.startswith('pynastrangui_user_tool_'):
                        sys.modules.pop(name)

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
                                 ['CFD Regions...', '', 'Cart3d Tool', 'Any Tool', '',
                                  'User Tools...', 'Reload Tools'])
                self.assertTrue(gui.actions['tmp_cart3d'].isVisible())

                gui.on_load_geometry(infile_name=BDF_FILENAME, geometry_format='nastran',
                                     stop_on_failure=True)
                # the built-in nastran plugins (plugins/__init__.py) are shown too
                self.assertEqual(_menu_texts(gui),
                                 ['Shear, Moment, Torque...', 'Create Coordinate System...',
                                  '', 'Run Nastran...', '', 'Load Case Combination...',
                                  '', 'Modal Tables...', '', 'V-g / V-f Flutter...',
                                  '', 'Dynamic Results...',
                                  '', 'Bar/Beam Force Diagrams...',
                                  '', 'Contact / Glue...',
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
