"""tests user tools in the MainWindow Tools menu and the User Tools menu (requires qtpy)"""
import json
import os
import sys
import tempfile

from qtpy.QtCore import Qt
from qtpy.QtWidgets import QApplication
from cpylog import SimpleLogger
try:
    from cpylog import capture_log
except ImportError:
    # TODO: remove once cpylog>1.6.0 (with capture_log) is released and required
    def capture_log(level: str = 'info') -> tuple[SimpleLogger, list[str]]:
        msgs = []
        log = SimpleLogger(level=level,
                           log_func=lambda typ, filename, lineno, msg: msgs.append(msg))
        return log, msgs

import pyNastran
from pyNastran.gui.menus.test.test_gui_menu import UsesQApplication
from pyNastran.gui import ICON_PATH
from pyNastran.gui.main_window import MainWindow, _annotate_plugin_tool_text
from pyNastran.gui.menus.loaded_plugins import (
    ENABLED_COLUMN, NAME_COLUMN, PATH_COLUMN, get_loaded_plugins_text)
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


def _make_inputs(tmp_dir: str, tools_json: str,
                 settings_json: str | None = None) -> dict[str, object]:
    """isolated MainWindow inputs so user settings/disabled-plugins never leak into tests"""
    if settings_json is None:
        settings_json = os.path.join(tmp_dir, 'pyNastranGUI.json')
    return {
        'debug': True, 'is_groups': True, 'is_gui': False, 'log': None,
        'geomscript': None, 'postscript': None, 'format': None,
        'user_points': None, 'user_geom': None,
        'user_formats_filename': os.path.join(tmp_dir, 'pynastrangui_formats.json'),
        'user_tools_filename': tools_json,
        'settings_filename': settings_json,
    }


def _expected_tool_text(gui: MainWindow, module_name: str, text: str) -> str:
    """returns the menu label as MainWindow registers it (including any per-user package tag)"""
    module = gui.modules[module_name]
    return _annotate_plugin_tool_text([('action', text)], module)[0][1]


def _first_base_action(gui: MainWindow, menu_key: str):
    """the first non-separator QAction declared in gui.base_menu_items[menu_key]"""
    first_name = next(name for name in gui.base_menu_items[menu_key][1] if name)
    return gui.actions[first_name]


def _leaf_actions(menu) -> list:
    """every non-separator leaf QAction inside ``menu`` (recursing into submenus)"""
    leaves = []
    for action in menu.actions():
        if action.isSeparator():
            continue
        submenu = action.menu()
        if submenu is not None:
            leaves.extend(_leaf_actions(submenu))
        else:
            leaves.append(action)
    return leaves


def _non_user_plugin_menus(gui: MainWindow) -> set[str]:
    """
    the top-level plugin menus (e.g., 'Dynanduril', 'SOL 144') that only hold
    tools of installed entry-point plugins or built-in pyNastran plugins
    (not user tools)
    """
    non_user_actions = set()
    user_tools = set(gui.user_tool_names)
    for name in gui.plugin_sources:
        if name not in user_tools:
            for action_name in gui.tools_menu_groups.get(name, ()):
                if action_name in gui.actions:
                    non_user_actions.add(id(gui.actions[action_name]))
    for name in gui.plugin_entry_points:
        for action_name in gui.tools_menu_groups.get(name, ()):
            if action_name in gui.actions:
                non_user_actions.add(id(gui.actions[action_name]))
    titles = set()
    for title, menu in gui.plugin_menus.items():
        actions = _leaf_actions(menu)
        if actions and all(id(action) in non_user_actions for action in actions):
            titles.add(title)
    return titles


def _menubar_texts(gui: MainWindow) -> list[str]:
    """the visible menubar titles without entry-point / built-in plugin menus"""
    non_user_menus = _non_user_plugin_menus(gui)
    return [action.text() for action in gui.menubar.actions()
            if action.isVisible() and action.text() not in non_user_menus]


def _user_tools_menu_texts(gui: MainWindow) -> list[str]:
    """
    the visible Tools menu entries belonging to user tools plus the footer
    (Loaded Plugins.../User Tools.../Reload Tools), with '' for separators.

    Built-in tools, built-in pyNastran plugins, and installed entry-point
    plugins are excluded by action identity so adding or renaming any of them
    (or annotating labels with a package tag) never breaks user-tool tests.
    """
    keep_ids = set()
    for group in gui.user_tool_names:
        for action_name in gui.tools_menu_groups.get(group, ()):
            if action_name in gui.actions:
                keep_ids.add(id(gui.actions[action_name]))
    for action_name in getattr(gui, 'tools_menu_footer', ()):
        if action_name in gui.actions:
            keep_ids.add(id(gui.actions[action_name]))

    texts: list[str] = []
    for action in gui.menu_tools.actions():
        if not action.isVisible():
            continue
        if action.isSeparator():
            if texts and texts[-1] != '':
                texts.append('')
        elif id(action) in keep_ids:
            texts.append(action.text())
    if texts and texts[-1] == '':
        texts.pop()
    return texts


def _tools_footer_texts(gui: MainWindow) -> list[str]:
    """the last 3 visible non-separator entries of the real Tools menu"""
    visible = [action.text() for action in gui.menu_tools.actions()
               if action.isVisible() and not action.isSeparator()]
    return visible[-3:]


class TestUserToolsMenu(UsesQApplication):
    def test_user_tools_gui(self) -> None:
        """
        Tests (exact checks, no tolerances):
         - a *.py user tool from the json is in the Tools menu and runs
         - a tool whose __init__ raises is logged and skipped
         - the Tools menu always ends with Loaded Plugins.../User Tools.../Reload Tools
         - Reload Tools re-executes an edited *.py tool (new action, old one removed)
         - the menu adds a row (on_browse), saves the json, and reloads the tools
         - a partial row is an error (nothing written)
         - unchecking Enabled keeps the tool in the json but unloads it
         - a directory (on_browse_dir; blank Class) loads each file's Module
           subclasses as <name>/<stem>.<class>
         - Default unchecks every tool; applying unloads all user tools
         - removing every row and applying removes the tools from the Tools menu
           (Loaded Plugins.../User Tools.../Reload Tools are left)
        """
        with tempfile.TemporaryDirectory() as tmp_dir:
            tools_json = os.path.join(tmp_dir, 'pynastrangui_tools.json')
            tool_py = os.path.join(tmp_dir, 'tmp_tool.py')
            _write_tool(tool_py, 'tmp_action1', 'Tool 1')
            write_user_tools({
                'tmp_tool': {'path': tool_py, 'class': 'MyTool'},
                'tmp_broken': {'path': tool_py, 'class': 'Broken'},
            }, tools_json)
            inputs = _make_inputs(tmp_dir, tools_json)
            try:
                gui = MainWindow(inputs)
                gui.is_gui = False
                self.assertEqual(gui.user_tool_names, ['tmp_tool'])
                self.assertNotIn('tmp_broken', gui.modules)
                self.assertTrue(gui.menu_tools.isEnabled())
                texts = _user_tools_menu_texts(gui)
                tool1_text = _expected_tool_text(gui, 'tmp_tool', 'Tool 1')
                self.assertIn(tool1_text, texts)
                self.assertEqual(_tools_footer_texts(gui),
                                 ['Loaded Plugins...', 'User Tools...', 'Reload Tools'])
                gui.actions['tmp_action1'].trigger()
                self.assertEqual(gui.tmp_tool_ran, 'tmp_action1')

                # edit the file; Reload Tools picks it up
                _write_tool(tool_py, 'tmp_action2', 'Tool 2')
                gui.actions['reload_tools'].trigger()
                self.assertEqual(gui.user_tool_names, ['tmp_tool'])
                self.assertNotIn('tmp_action1', gui.actions)
                texts = _user_tools_menu_texts(gui)
                tool2_text = _expected_tool_text(gui, 'tmp_tool', 'Tool 2')
                self.assertNotIn(tool1_text, texts)
                self.assertIn(tool2_text, texts)
                self.assertEqual(texts.count('Reload Tools'), 1)
                self.assertEqual(_tools_footer_texts(gui),
                                 ['Loaded Plugins...', 'User Tools...', 'Reload Tools'])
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
                tool3_text = _expected_tool_text(gui, 'tmp_tool2', 'Tool 3')
                self.assertIn(tool3_text, _user_tools_menu_texts(gui))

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
                self.assertNotIn(tool3_text, _user_tools_menu_texts(gui))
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
                tool_a_text = _expected_tool_text(gui, 'tmp_tools_dir/tool_a.MyTool', 'Tool A')
                self.assertIn(tool_a_text, _user_tools_menu_texts(gui))

                # Default -> every user tool is disabled
                window.on_default()
                self.assertFalse(any(window.is_enabled(i) for i in range(window.table.rowCount())))
                self.assertTrue(window.on_apply())
                self.assertEqual(gui.user_tool_names, [])
                self.assertTrue(all(not value['enabled'] for value in read_user_tools(tools_json).values()))
                self.assertEqual(_user_tools_menu_texts(gui), ['Loaded Plugins...', 'User Tools...', 'Reload Tools'])

                # remove everything -> only Loaded Plugins.../User Tools.../Reload Tools are left
                for irow in reversed(range(window.table.rowCount())):
                    window.table.setCurrentCell(irow, 0)
                    window.on_remove()
                window.on_ok()
                self.assertEqual(read_user_tools(tools_json), {})
                self.assertEqual(gui.user_tool_names, [])
                self.assertEqual(_user_tools_menu_texts(gui), ['Loaded Plugins...', 'User Tools...', 'Reload Tools'])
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
            inputs = _make_inputs(tmp_dir, tools_json)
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

    def test_plugin_states(self) -> None:
        """
        Tests persistent plugin data (Module.persistent; exact checks, no tolerances):
         - the states file is next to the settings file (<base>_plugins.json)
         - a persistent plugin gets {} when nothing is saved
         - closing the GUI saves its get_state (the window's text); a
           non-persistent plugin and a non-json state aren't saved (logged)
         - a new GUI with the same settings restores it (set_state before the
           window exists; the window is made with the saved text)
         - Module.save_state saves now; states of plugins that aren't loaded
           are kept
         - a bad states file is logged and the plugin gets {}
        """
        with tempfile.TemporaryDirectory() as tmp_dir:
            tools_json = os.path.join(tmp_dir, 'pynastrangui_tools.json')
            settings_json = os.path.join(tmp_dir, 'pyNastranGUI.json')
            states_json = os.path.join(tmp_dir, 'pyNastranGUI_plugins.json')
            tool_py = os.path.join(tmp_dir, 'tmp_state_tool.py')
            with open(tool_py, 'w') as py_file:
                py_file.write(
                    'from qtpy.QtWidgets import QDialog, QLineEdit\n'
                    'from pyNastran.gui.plugins.module import Module\n'
                    'class StateTool(Module):\n'
                    '    persistent = True\n'
                    '    def __init__(self, gui):\n'
                    '        super().__init__(gui)\n'
                    '        self.window = None\n'
                    '        self.restored = None\n'
                    '    def set_state(self, state):\n'
                    '        super().set_state(state)\n'
                    '        self.restored = (dict(state), self.window)\n'
                    '    def get_state(self):\n'
                    '        if self.window is not None:\n'
                    "            self.state['text'] = self.window.edit.text()\n"
                    '        return self.state\n'
                    '    def get_tools_checkables(self):\n'
                    "        return [('tmp_state', 'State', '', None, 'tip', self.on_tool)], {}\n"
                    '    def on_tool(self):\n'
                    '        if self.window is None:\n'
                    '            self.window = self.add_window(QDialog())\n'
                    '            self.window.edit = QLineEdit(self.window)\n'
                    "            self.window.edit.setText(self.state.get('text', ''))\n"
                    '        return self.window\n'
                    'class PlainTool(Module):\n'
                    '    def get_state(self):\n'
                    "        return {'never': 'saved'}\n"
                    'class BadStateTool(Module):\n'
                    '    persistent = True\n'
                    '    def get_state(self):\n'
                    "        return {'not_json': {1, 2}}\n")
            write_user_tools({
                'tmp_state': {'path': tool_py, 'class': 'StateTool'},
                'tmp_plain': {'path': tool_py, 'class': 'PlainTool'},
                'tmp_bad_state': {'path': tool_py, 'class': 'BadStateTool'},
            }, tools_json)
            inputs = _make_inputs(tmp_dir, tools_json, settings_json=settings_json)
            try:
                gui = MainWindow(inputs)
                gui.is_gui = False
                self.assertEqual(gui.plugin_states_filename, states_json)
                tool = gui.modules['tmp_state']
                self.assertEqual(tool.restored, ({}, None))
                tool.on_tool().edit.setText('hello')
                gui._close_plugins()  # what closing the GUI does
                with open(states_json, 'r') as json_file:
                    states = json.load(json_file)
                # every valid persistent plugin is saved; non-persistent and non-JSON ones aren't
                expected_persistent = {
                    name for name, mod in gui.modules.items()
                    if getattr(mod, 'persistent', False) and name != 'tmp_bad_state'
                }
                self.assertEqual(set(states), expected_persistent)
                self.assertEqual(states['tmp_state'], {'text': 'hello'})
                self.assertNotIn('tmp_plain', states)
                self.assertNotIn('tmp_bad_state', states)

                # another GUI session: restored before the window exists
                with open(states_json, 'w') as json_file:
                    json.dump({'tmp_state': {'text': 'hello'}, 'tmp_unloaded': {'a': 1}},
                              json_file)
                gui2 = MainWindow(inputs)
                gui2.is_gui = False
                tool2 = gui2.modules['tmp_state']
                self.assertEqual(tool2.restored, ({'text': 'hello'}, None))
                window = tool2.on_tool()
                self.assertEqual(window.edit.text(), 'hello')
                window.edit.setText('bye')
                self.assertTrue(tool2.save_state())
                with open(states_json, 'r') as json_file:
                    states = json.load(json_file)
                expected_persistent2 = {
                    name for name, mod in gui2.modules.items()
                    if getattr(mod, 'persistent', False) and name != 'tmp_bad_state'
                }
                self.assertEqual(set(states), expected_persistent2 | {'tmp_unloaded'})
                self.assertEqual(states['tmp_state'], {'text': 'bye'})
                self.assertEqual(states['tmp_unloaded'], {'a': 1})
                self.assertNotIn('tmp_plain', states)
                self.assertNotIn('tmp_bad_state', states)
                window.close()

                with open(states_json, 'w') as json_file:
                    json_file.write('{not json')
                gui3 = MainWindow(inputs)
                gui3.is_gui = False
                self.assertEqual(gui3.modules['tmp_state'].restored, ({}, None))
            finally:
                for name in list(sys.modules):
                    if name.startswith('pynastrangui_user_tool_'):
                        sys.modules.pop(name)

    def test_tool_formats(self) -> None:
        """
        Tests the format-dependent Tools menu (exact checks, no tolerances):
         - Module.formats=('cart3d',) hides the tool unless cart3d is loaded
         - get_tool_formats() {'tmp_any': ()} keeps that tool always visible
         - Shear, Moment, Torque (nastran/nastranv) is hidden until a nastran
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
            inputs = _make_inputs(tmp_dir, tools_json)
            try:
                gui = MainWindow(inputs)
                gui.is_gui = False
                any_text = _expected_tool_text(gui, 'tmp_fmt', 'Any Tool')
                cart3d_text = _expected_tool_text(gui, 'tmp_fmt', 'Cart3d Tool')

                def assert_all_tool_visibility() -> None:
                    for action_name in gui.tools_menu_formats:
                        if (action_name in gui.actions
                                and gui.tools_menu_locations.get(action_name, 'tools') == 'tools'):
                            self.assertEqual(
                                gui.actions[action_name].isVisible(),
                                gui.is_tool_available(action_name),
                                msg=f'visibility mismatch for {action_name!r} (format={gui.format!r})',
                            )

                self.assertEqual(gui.tools_menu_formats['tmp_cart3d'], ('cart3d',))
                self.assertEqual(gui.tools_menu_formats['shear_moment_torque'],
                                 ('nastran', 'nastranv'))
                # nothing loaded
                self.assertEqual(_user_tools_menu_texts(gui),
                                 [any_text, '', 'Loaded Plugins...', 'User Tools...', 'Reload Tools'])
                self.assertEqual(_tools_footer_texts(gui),
                                 ['Loaded Plugins...', 'User Tools...', 'Reload Tools'])
                self.assertFalse(gui.actions['tmp_cart3d'].isVisible())
                self.assertTrue(gui.actions['tmp_any'].isVisible())
                self.assertFalse(gui.actions['shear_moment_torque'].isVisible())
                assert_all_tool_visibility()

                gui.on_load_geometry(infile_name=TRI_FILENAME, geometry_format='cart3d',
                                     stop_on_failure=True)
                self.assertEqual(_user_tools_menu_texts(gui),
                                 [cart3d_text, any_text, '',
                                  'Loaded Plugins...', 'User Tools...', 'Reload Tools'])
                self.assertTrue(gui.actions['tmp_cart3d'].isVisible())
                self.assertTrue(gui.actions['tmp_any'].isVisible())
                self.assertFalse(gui.actions['shear_moment_torque'].isVisible())
                if 'cfd_regions' in gui.actions:
                    self.assertTrue(gui.actions['cfd_regions'].isVisible())
                assert_all_tool_visibility()

                gui.on_load_geometry(infile_name=BDF_FILENAME, geometry_format='nastran',
                                     stop_on_failure=True)
                self.assertEqual(_user_tools_menu_texts(gui),
                                 [any_text, '',
                                  'Loaded Plugins...', 'User Tools...', 'Reload Tools'])
                self.assertTrue(gui.actions['shear_moment_torque'].isVisible())
                self.assertTrue(gui.actions['create_coord'].isVisible())
                # create_coord is nastran only (not nastranv)
                self.assertEqual(gui.tools_menu_formats['create_coord'], ('nastran',))
                self.assertFalse(gui.actions['tmp_cart3d'].isVisible())
                self.assertTrue(gui.actions['tmp_any'].isVisible())
                if 'cfd_regions' in gui.actions:
                    self.assertFalse(gui.actions['cfd_regions'].isVisible())
                assert_all_tool_visibility()
            finally:
                sys.modules.pop('pynastrangui_user_tool_tmp_fmt', None)


    def test_loaded_plugins(self) -> None:
        """
        Tests Tools > Loaded Plugins... (exact checks, no tolerances):
         - every loaded plugin has a block with its class, source (pyNastran
           file / user tool json path), formats, tools, script methods
           (signature without self, then the first docstring line), and persistent
         - a user tool whose __init__ raises is under 'Not loaded' with the error
         - Reload Tools doesn't repeat the user tool errors
         - with a nastran model, a non-nastran tool (cfd_regions) is marked hidden
         - the window is read-only, shows get_loaded_plugins_text, and Copy
           puts all of it on the clipboard
        """
        with tempfile.TemporaryDirectory() as tmp_dir:
            tools_json = os.path.join(tmp_dir, 'pynastrangui_tools.json')
            tool_py = os.path.join(tmp_dir, 'tmp_listed_tool.py')
            with open(tool_py, 'w') as py_file:
                py_file.write(
                    'from pyNastran.gui.plugins.module import Module\n'
                    'class ListedTool(Module):\n'
                    '    """sums things for the plugin list test"""\n'
                    "    formats = ('nastran',)\n"
                    "    script_methods = ('total',)\n"
                    '    persistent = True\n'
                    '    def get_tools_checkables(self):\n'
                    "        return [('tmp_listed', 'Listed Tool...', '', None, 'tip', print)], {}\n"
                    '    def total(self, values: list, scale: float = 1.0) -> float:\n'
                    '        """adds the values"""\n'
                    '        return scale * sum(values)\n'
                    'class Broken(ListedTool):\n'
                    '    def __init__(self, gui):\n'
                    "        raise RuntimeError('broken tool')\n")
            write_user_tools({
                'tmp_listed': {'path': tool_py, 'class': 'ListedTool'},
                'tmp_broken': {'path': tool_py, 'class': 'Broken'},
            }, tools_json)
            inputs = _make_inputs(tmp_dir, tools_json)
            try:
                gui = MainWindow(inputs)
                gui.is_gui = False
                self.assertEqual(gui.plugin_sources['tmp_listed'], ('user tool', tool_py))
                self.assertEqual(gui.plugin_sources['beam_diagrams'][0], 'pyNastran')
                listed_text = _expected_tool_text(gui, 'tmp_listed', 'Listed Tool...')
                text = get_loaded_plugins_text(gui)
                self.assertTrue(text.startswith(
                    f'Loaded plugins: {len(gui.modules)}  (loaded format: none)\n'))
                block = text.split('\ntmp_listed\n')[1].split('\n\n')[0]
                self.assertEqual(block.splitlines(), [
                    '  class:          ListedTool (pynastrangui_user_tool_tmp_listed)',
                    f'  source:         user tool  {tool_py}',
                    '  formats:        nastran',
                    f'  tools:          {listed_text} (tmp_listed)',
                    '  script methods: total(values: list, scale: float = 1.0) -> float',
                    '                      adds the values',
                    '  persistent:     yes',
                    '  description:    sums things for the plugin list test',
                ])
                self.assertIn('\nbeam_diagrams\n', text)
                self.assertIn('  script methods: (none)\n', text)
                not_loaded = text.split('\nNot loaded\n')[1]
                self.assertIn(f'  tmp_broken  [user tool]  {tool_py}\n'
                              '      RuntimeError: broken tool\n', not_loaded)

                gui.reload_tools()
                errors = [error for error in gui.plugin_load_errors if error[0] == 'tmp_broken']
                self.assertEqual(len(errors), 1)

                gui.on_load_geometry(infile_name=BDF_FILENAME, geometry_format='nastran',
                                     stop_on_failure=True)
                text = get_loaded_plugins_text(gui)
                self.assertIn('(loaded format: nastran)', text)
                cfd_text = _expected_tool_text(gui, 'cfd_regions', 'CFD Regions...')
                cfd_formats = ', '.join(gui.tools_menu_formats['cfd_regions'])
                self.assertIn(f'{cfd_text} (cfd_regions)'
                              f'  [hidden for nastran; shown for {cfd_formats}]', text)
                self.assertIn(f'  tools:          {listed_text} (tmp_listed)\n', text)

                window = gui.on_show_loaded_plugins()
                self.assertTrue(window.text_edit.isReadOnly())
                self.assertEqual(window.text, text)
                self.assertEqual(window.on_copy(), text)
                self.assertEqual(QApplication.clipboard().text(), text)
                window.close()
            finally:
                sys.modules.pop('pynastrangui_user_tool_tmp_listed', None)
                sys.modules.pop('pynastrangui_user_tool_tmp_broken', None)

    def test_plugin_table(self) -> None:
        """
        Tests the Tools > Loaded Plugins... table (exact checks, no tolerances):
         - one row per plugin: on/off checkbox, name, path (a pyNastran
           plugin's file, a user tool's file)
         - a user tool with "enabled": false in the json is unchecked
         - a failed user tool is checked, marked failed; unchecking it moves
           it to off (no longer a load error)
         - unchecking a pyNastran plugin unloads it (module, Tools menu
           action) and writes <settings>_disabled_plugins.json; a new GUI
           doesn't load it; checking it loads it again (action back, file empty)
         - unchecking a user tool unloads it; Reload Tools keeps it off
         - checking a json-disabled user tool sets "enabled": true and loads it
        """
        with tempfile.TemporaryDirectory() as tmp_dir:
            tools_json = os.path.join(tmp_dir, 'pynastrangui_tools.json')
            tool_py = os.path.join(tmp_dir, 'tmp_table_tool.py')
            _write_tool(tool_py, 'tmp_table_action', 'Table Tool...')
            write_user_tools({
                'tmp_table': {'path': tool_py, 'class': 'MyTool'},
                'tmp_table_off': {'path': tool_py, 'class': 'MyTool', 'enabled': False},
                'tmp_table_broken': {'path': tool_py, 'class': 'Broken'},
            }, tools_json)
            settings_json = os.path.join(tmp_dir, 'pyNastranGUI.json')
            disabled_json = os.path.join(tmp_dir, 'pyNastranGUI_disabled_plugins.json')
            inputs = _make_inputs(tmp_dir, tools_json, settings_json=settings_json)
            beam_file = os.path.abspath(os.path.join(
                PKG_PATH, 'gui', 'menus', 'beam_diagrams', 'beam_diagrams.py'))
            try:
                gui = MainWindow(inputs)
                gui.is_gui = False
                self.assertEqual(gui.disabled_plugins_filename, disabled_json)
                window = gui.on_show_loaded_plugins()

                def row_of(name: str) -> int:
                    names = [window.table.item(irow, NAME_COLUMN).text()
                             for irow in range(window.table.rowCount())]
                    return names.index(name)

                def is_checked(name: str) -> bool:
                    item = window.table.item(row_of(name), ENABLED_COLUMN)
                    return item.checkState() == Qt.Checked

                def set_checked(name: str, checked: bool) -> None:
                    item = window.table.item(row_of(name), ENABLED_COLUMN)
                    item.setCheckState(Qt.Checked if checked else Qt.Unchecked)

                self.assertEqual(window.table.rowCount(), len(window.rows))
                self.assertEqual(window.table.item(row_of('beam_diagrams'), PATH_COLUMN).text(),
                                 beam_file)
                self.assertEqual(window.table.item(row_of('tmp_table'), PATH_COLUMN).text(),
                                 os.path.abspath(tool_py))
                self.assertTrue(is_checked('beam_diagrams'))
                self.assertTrue(is_checked('tmp_table'))
                self.assertFalse(is_checked('tmp_table_off'))
                self.assertEqual(window.rows[row_of('tmp_table_off')].status, 'off')
                self.assertTrue(is_checked('tmp_table_broken'))
                self.assertEqual(window.rows[row_of('tmp_table_broken')].status, 'failed')
                self.assertIn('\nTurned off\n  tmp_table_off  [user tool]', window.text)

                # a failed plugin -> off
                set_checked('tmp_table_broken', False)
                self.assertFalse(is_checked('tmp_table_broken'))
                self.assertEqual([error for error in gui.plugin_load_errors
                                  if error[0] == 'tmp_table_broken'], [])

                # pyNastran plugin off/on
                self.assertIn('beam_diagrams', gui.actions)
                set_checked('beam_diagrams', False)
                self.assertNotIn('beam_diagrams', gui.modules)
                self.assertNotIn('beam_diagrams', gui.actions)
                self.assertFalse(is_checked('beam_diagrams'))
                self.assertEqual(window.table.item(row_of('beam_diagrams'), PATH_COLUMN).text(),
                                 beam_file)
                with open(disabled_json, 'r') as json_file:
                    self.assertEqual(json.load(json_file), ['beam_diagrams', 'tmp_table_broken'])
                window.close()

                gui2 = MainWindow(inputs)
                gui2.is_gui = False
                self.assertNotIn('beam_diagrams', gui2.modules)
                self.assertFalse(gui2.is_plugin_enabled('beam_diagrams'))
                self.assertNotIn('tmp_table_broken', [error[0] for error in gui2.plugin_load_errors])
                window = gui2.on_show_loaded_plugins()
                set_checked('beam_diagrams', True)
                self.assertIn('beam_diagrams', gui2.modules)
                self.assertIn('beam_diagrams', gui2.actions)
                self.assertTrue(is_checked('beam_diagrams'))
                with open(disabled_json, 'r') as json_file:
                    self.assertEqual(json.load(json_file), ['tmp_table_broken'])

                # user tool off; Reload Tools keeps it off
                set_checked('tmp_table', False)
                self.assertNotIn('tmp_table', gui2.modules)
                self.assertNotIn('tmp_table_action', gui2.actions)
                gui2.reload_tools()
                self.assertNotIn('tmp_table', gui2.modules)
                self.assertFalse(gui2.is_plugin_enabled('tmp_table'))
                set_checked('tmp_table', True)
                self.assertIn('tmp_table', gui2.modules)

                # json-disabled user tool on
                set_checked('tmp_table_off', True)
                self.assertIn('tmp_table_off', gui2.modules)
                self.assertTrue(read_user_tools(tools_json)['tmp_table_off']['enabled'])
                self.assertTrue(is_checked('tmp_table_off'))
                window.close()
            finally:
                for name in ('tmp_table', 'tmp_table_off', 'tmp_table_broken'):
                    sys.modules.pop(f'pynastrangui_user_tool_{name}', None)

    def test_example_plugins(self) -> None:
        """
        Tests pyNastran/gui/plugins/examples loaded as a user tool folder
        (exact checks, no tolerances):
         - every example class loads (<folder>/<stem>.<class>)
         - @tool: menu text, default tip (text without ...), pyNastran icon
           by name, checkable entries (example 2/8), per-entry formats
         - each entry runs on a nastran model: the load hook ran once, the
           fringe case is added, the window label matches the model, the
           script method counts every element, the persistent count goes up
         - Loaded Plugins... lists the script method of example 6
         - example 9: @tool(menu=) entries in View, the toolbar, and a new
           'Example 9' menu; edit_menus moved its View entry first, removed
           Help > Report Issue, and put 'Example 9' after File; the
           menus aren't duplicated by a model load or Reload Tools; with
           the examples unloaded, the built-in menus are back
        """
        examples_dir = os.path.join(PKG_PATH, 'gui', 'plugins', 'examples')
        with tempfile.TemporaryDirectory() as tmp_dir:
            tools_json = os.path.join(tmp_dir, 'pynastrangui_tools.json')
            write_user_tools({'examples': {'path': examples_dir, 'class': ''}}, tools_json)
            inputs = _make_inputs(tmp_dir, tools_json)
            names = {
                1: 'examples/example1_wireframe.WireframeExample',
                2: 'examples/example2_icon_toggle.IconToggleExample',
                3: 'examples/example3_formats_hooks.FormatsHooksExample',
                4: 'examples/example4_fringe.FringeExample',
                5: 'examples/example5_window.WindowExample',
                6: 'examples/example6_script.ScriptExample',
                7: 'examples/example7_persistent.PersistentExample',
                8: 'examples/example8_full_control.FullControlExample',
                9: 'examples/example9_menus.MenusExample',
            }
            try:
                gui = MainWindow(inputs)
                gui.is_gui = False
                self.assertTrue(set(names.values()).issubset(gui.user_tool_names))
                example_errors = [err for err in gui.plugin_load_errors
                                  if err[0].startswith('examples/')]
                self.assertEqual(example_errors, [])
                modules = {level: gui.modules[name] for level, name in names.items()}

                tools, checkables = modules[2].get_tools_checkables()
                self.assertEqual([tool[0] for tool in tools], ['IconToggleExample.on_wireframe', 'IconToggleExample.on_toggle'])
                self.assertEqual(tools[0][2], os.path.join(ICON_PATH, 'twireframe.png'))
                self.assertEqual(tools[0][3], 'Ctrl+Shift+F2')
                self.assertEqual(tools[1][4], 'Wireframe Toggle (example 2)')
                self.assertEqual(checkables, {'IconToggleExample.on_toggle': False})
                self.assertTrue(gui.actions['IconToggleExample.on_toggle'].isCheckable())
                self.assertEqual(modules[3].get_tool_formats(), {'FormatsHooksExample.on_any_format': ()})
                self.assertEqual(gui.tools_menu_formats['FormatsHooksExample.on_model_size'], ('nastran', 'nastranv'))
                self.assertEqual(gui.tools_menu_formats['example8_view_x'], ())
                self.assertTrue(gui.actions['example8_edges'].isChecked())

                gui.on_load_geometry(infile_name=BDF_FILENAME, geometry_format='nastran',
                                     stop_on_failure=True)
                self.assertEqual(modules[3].nloads, 1)
                for level in names:
                    for action_name in gui.tools_menu_groups[names[level]]:
                        with self.subTest(level=level, action=action_name):
                            self.assertTrue(gui.actions[action_name].isVisible())
                            gui.actions[action_name].trigger()
                self.assertTrue(gui.actions['IconToggleExample.on_toggle'].isChecked())

                ncases = len(gui.result_cases)
                icase = modules[4].on_distance()
                self.assertEqual(len(gui.result_cases), ncases + 1)
                self.assertEqual(icase, ncases)
                window = modules[5].on_open()
                self.assertEqual(window.size_label.text(),
                                 f'{gui.nnodes} nodes, {gui.nelements} elements')
                window.close()
                info = modules[6].count_cells()
                self.assertEqual(info['nelements'], gui.nelements)
                self.assertEqual(sum(info['counts'].values()), gui.nelements)
                nruns = modules[7].state['nruns']  # the menu entry ran once
                self.assertEqual(modules[7].on_run(), nruns + 1)
                text = get_loaded_plugins_text(gui)
                self.assertIn('count_cells(min_count: int = 1) -> dict[str, Any]', text)
                wf9_text = _expected_tool_text(gui, names[9], 'Wireframe (example 9)')
                ms9_text = _expected_tool_text(gui, names[9], 'Model Size (example 9)')
                self.assertIn(f'{wf9_text} (MenusExample.on_wireframe)  [view menu]', text)
                self.assertIn(f'{ms9_text} (MenusExample.on_model_size)  [Example 9 menu]', text)
                self.assertIn('edits menus:    yes (edit_menus)', text)

                # example 9: menus (checked again after a reload)
                menubars_with_ex9 = []
                for unused_i in range(2):
                    view_actions = gui.menu_view.actions()
                    self.assertIs(view_actions[0], gui.actions['MenusExample.on_wireframe'])
                    self.assertTrue(view_actions[1].isSeparator())
                    self.assertEqual(view_actions.count(gui.actions['MenusExample.on_wireframe']), 1)
                    self.assertIn(gui.actions['MenusExample.on_surface'], gui.toolbar.actions())
                    self.assertNotIn(gui.actions['report_issue'], gui.menu_help.actions())
                    menubar = _menubar_texts(gui)
                    self.assertIn('Example 9', menubar)
                    self.assertEqual(menubar.index('Example 9'), menubar.index('&File') + 1)
                    menubars_with_ex9.append(menubar)
                    menu9 = gui.plugin_menus['Example 9']
                    self.assertEqual(menu9.actions(), [gui.actions['MenusExample.on_model_size']])
                    # the example 9 entries aren't in the Tools menu
                    self.assertNotIn(gui.actions['MenusExample.on_model_size'], gui.menu_tools.actions())
                    gui.reload_tools()

                # unload the examples: the built-in menus are back
                write_user_tools({}, tools_json)
                gui.load_user_tools()
                self.assertNotIn('Example 9', gui.plugin_menus)
                self.assertEqual(set(gui.plugin_menus) - _non_user_plugin_menus(gui), set())
                self.assertIs(gui.menu_view.actions()[0], _first_base_action(gui, 'view'))
                self.assertIn(gui.actions['report_issue'], gui.menu_help.actions())
                base_menubar = _menubar_texts(gui)
                self.assertNotIn('Example 9', base_menubar)
                for menubar in menubars_with_ex9:
                    self.assertEqual([m for m in menubar if m != 'Example 9'], base_menubar)
                self.assertNotIn('MenusExample.on_surface', gui.actions)
            finally:
                for name in list(sys.modules):
                    if name.startswith('pynastrangui_user_tool_examples'):
                        sys.modules.pop(name)

    def test_plugin_menu_edits(self) -> None:
        """
        Tests bad Module.edit_menus (exact checks, no tolerances):
         - an edit_menus that raises (after editing) or returns a non-dict
           is logged and its edits are dropped; the next plugin still runs
         - an unknown action name is logged and skipped; repeated
           separators are dropped
         - a dropped built-in menu (Window) is emptied
         - a plugin menu whose entries are all for another format is hidden
        """
        with tempfile.TemporaryDirectory() as tmp_dir:
            tools_json = os.path.join(tmp_dir, 'pynastrangui_tools.json')
            # a folder with the class blank -> every Module subclass loads
            plugin_dir = os.path.join(tmp_dir, 'plugins')
            os.makedirs(plugin_dir)
            tool_py = os.path.join(plugin_dir, 'tmp_menu_tool.py')
            with open(tool_py, 'w') as py_file:
                py_file.write(
                    'from pyNastran.gui.plugins.module import Module, tool\n'
                    'class BadEdit(Module):\n'
                    "    @tool('Bad (tmp)', menu='View')\n"
                    '    def on_bad(self) -> None:\n'
                    '        pass\n'
                    '    def edit_menus(self, menus):\n'
                    "        menus['view'].clear()\n"
                    "        raise RuntimeError('boom')\n"
                    'class BadReturn(Module):\n'
                    '    def edit_menus(self, menus):\n'
                    "        return ['not a dict']\n"
                    'class UnknownEdit(Module):\n'
                    "    @tool('Cart3d Only (tmp)', menu='Tmp Menu', formats=('cart3d',))\n"
                    '    def on_cart3d(self) -> None:\n'
                    '        pass\n'
                    '    def edit_menus(self, menus):\n'
                    "        menus['view'][0:0] = ['no_such_action', '', '']\n"
                    "        del menus['window']\n")
            write_user_tools({'tmp_menu': {'path': plugin_dir, 'class': ''}}, tools_json)
            inputs = _make_inputs(tmp_dir, tools_json)
            try:
                gui = MainWindow(inputs)
                gui.log, msgs = capture_log('debug')
                layout = gui.update_menus()
                self.assertEqual(len(gui.user_tool_names), 3)
                self.assertTrue(any("edit_menus failed; RuntimeError: boom" in msg for msg in msgs), msgs)
                self.assertTrue(any("edit_menus failed; TypeError: edit_menus must return a dict" in msg
                                    for msg in msgs), msgs)
                self.assertTrue(any("unknown action 'no_such_action'" in msg for msg in msgs), msgs)

                view_actions = gui.menu_view.actions()
                self.assertIs(view_actions[0], _first_base_action(gui, 'view'))
                self.assertIs(view_actions[-1], gui.actions['BadEdit.on_bad'])
                self.assertEqual(gui.menu_window.actions(), [])
                self.assertNotIn('window', layout)
                tmp_menu = gui.plugin_menus['Tmp Menu']
                self.assertFalse(tmp_menu.menuAction().isVisible())
                self.assertEqual(tmp_menu.actions(), [])
            finally:
                for name in list(sys.modules):
                    if name.startswith('pynastrangui_user_tool_tmp_menu'):
                        sys.modules.pop(name)

if __name__ == '__main__':  # pragma: no cover
    import unittest
    unittest.main()
