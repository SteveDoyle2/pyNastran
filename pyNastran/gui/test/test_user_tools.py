"""tests pyNastran/gui/user_tools.py (no Qt required)"""
import os
import sys
import tempfile
import unittest

from cpylog import SimpleLogger
from pyNastran.gui.plugins.module import Module
from pyNastran.gui.user_tools import (
    read_user_tools, write_user_tools, load_user_tool_classes, add_user_tool,
    remove_user_tool)

TOOL_SOURCE = (
    'from pyNastran.gui.plugins.module import Module\n'
    'class MyTool(Module):\n'
    '    def get_tools_checkables(self):\n'
    "        return [('my_tool', 'My Tool', '', None, 'tip', self.on_tool)], {}\n"
    '    def on_tool(self):\n'
    '        pass\n'
    'class NotATool:\n'
    '    pass\n'
)


class TestUserTools(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp_dir = tempfile.TemporaryDirectory()
        self.json_filename = os.path.join(self.tmp_dir.name, 'pynastrangui_tools.json')
        self.tool_filename = os.path.join(self.tmp_dir.name, 'my_tool.py')
        with open(self.tool_filename, 'w') as py_file:
            py_file.write(TOOL_SOURCE)
        self.log = SimpleLogger(level='error')

    def tearDown(self) -> None:
        for name in list(sys.modules):
            if name.startswith('pynastrangui_user_tool_'):
                sys.modules.pop(name)
        self.tmp_dir.cleanup()

    def test_read_write(self) -> None:
        """
        Tests (exact):
         - a missing file -> {}
         - write/read round trip; names/paths/classes are stripped
         - # comments (outside strings) are ignored; a '#' in a path is kept
         - invalid json, a non-dict, and entries missing path/class are skipped
        """
        self.assertEqual(read_user_tools(self.json_filename, log=self.log), {})
        user_tools = {' good ': {'path': f' {self.tool_filename} ', 'class': 'MyTool '}}
        write_user_tools(user_tools, self.json_filename)
        self.assertEqual(read_user_tools(self.json_filename, log=self.log),
                         {'good': {'path': self.tool_filename, 'class': 'MyTool', 'enabled': True}})

        with open(self.json_filename, 'w') as json_file:
            json_file.write(
                '# header\n'
                '{\n'
                '  "a": {"path": "C:/dir#1/a.py", "class": "A"},  # comment\n'
                '  "off": {"path": "b.py", "class": "B", "enabled": false},\n'
                f'  "dir": {{"path": "{self.tmp_dir.name.replace(os.sep, '/')}"}},\n'
                '  "bad_enabled": {"path": "b.py", "class": "B", "enabled": "no"},\n'
                '  "no_path": {"class": "A"},\n'
                '  "no_class": {"path": "a.py"},\n'
                '  "not_dict": 1\n'
                '}\n')
        self.assertEqual(read_user_tools(self.json_filename, log=self.log), {
            'a': {'path': 'C:/dir#1/a.py', 'class': 'A', 'enabled': True},
            'off': {'path': 'b.py', 'class': 'B', 'enabled': False},
            'dir': {'path': self.tmp_dir.name.replace(os.sep, '/'), 'class': '', 'enabled': True},
        })

        for text in ('{"a": ', '[1, 2]', '# all commented\n'):
            with open(self.json_filename, 'w') as json_file:
                json_file.write(text)
            self.assertEqual(read_user_tools(self.json_filename, log=self.log), {})

    def test_load_classes(self) -> None:
        """
        Tests (exact):
         - a *.py tool loads as module pynastrangui_user_tool_<name>
         - a dotted module tool loads (pyNastran.gui.plugins.module:Module)
         - a missing file, missing class, a class without
           get_tools_checkables, and a disabled tool are skipped
        """
        user_tools = {
            'good': {'path': self.tool_filename, 'class': 'MyTool'},
            'dotted': {'path': 'pyNastran.gui.plugins.module', 'class': 'Module'},
            'missing_file': {'path': os.path.join(self.tmp_dir.name, 'missing.py'),
                             'class': 'MyTool'},
            'bad_class': {'path': self.tool_filename, 'class': 'Missing'},
            'not_a_tool': {'path': self.tool_filename, 'class': 'NotATool'},
            'disabled': {'path': self.tool_filename, 'class': 'MyTool', 'enabled': False},
        }
        class_map = load_user_tool_classes(user_tools, self.log)
        self.assertEqual(list(class_map), ['good', 'dotted'])
        self.assertEqual(class_map['good'].__module__, 'pynastrangui_user_tool_good')
        self.assertTrue(issubclass(class_map['good'], Module))
        self.assertIs(class_map['dotted'], Module)


    def test_load_directory(self) -> None:
        """
        Tests a directory user tool (exact):
         - class='' -> every Module subclass defined in each file
           (<name>/<stem>.<class>); imported classes and non-Modules are skipped
         - _*.py, test_*.py, non-*.py files, and subdirectories are skipped
         - a file that fails to import is skipped; the others load
         - class='MyTool' -> only that class (files without it are skipped)
         - a disabled directory loads nothing
        """
        tools_dir = os.path.join(self.tmp_dir.name, 'tools')
        os.makedirs(os.path.join(tools_dir, 'sub'))
        files = {
            'a_tool.py': TOOL_SOURCE,
            # two tools; Module and MyTool are imported, not defined here
            'b_tools.py': (
                'from pyNastran.gui.plugins.module import Module\n'
                'from pyNastran.gui.user_tools import read_user_tools\n'
                'class ToolB1(Module):\n'
                '    pass\n'
                'class ToolB2(ToolB1):\n'
                '    pass\n'),
            'c_broken.py': 'raise RuntimeError("broken")\n',
            '_helper.py': TOOL_SOURCE,
            'test_a_tool.py': TOOL_SOURCE,
            'notes.txt': 'not python',
            os.path.join('sub', 'sub_tool.py'): TOOL_SOURCE,
        }
        for filename, text in files.items():
            with open(os.path.join(tools_dir, filename), 'w') as py_file:
                py_file.write(text)

        user_tools = {'dir': {'path': tools_dir, 'class': '', 'enabled': True}}
        class_map = load_user_tool_classes(user_tools, self.log)
        self.assertEqual(sorted(class_map), [
            'dir/a_tool.MyTool', 'dir/b_tools.ToolB1', 'dir/b_tools.ToolB2'])
        self.assertEqual(class_map['dir/a_tool.MyTool'].__module__,
                         'pynastrangui_user_tool_dir_a_tool')

        user_tools = {'dir': {'path': tools_dir, 'class': 'MyTool'}}
        class_map = load_user_tool_classes(user_tools, self.log)
        self.assertEqual(list(class_map), ['dir/a_tool.MyTool'])

        user_tools = {'dir': {'path': tools_dir, 'class': '', 'enabled': False}}
        self.assertEqual(load_user_tool_classes(user_tools, self.log), {})


    def test_helper_imports(self) -> None:
        """
        Tests helper imports (exact):
         - a folder tool imports _helpers.py from its folder (_*.py isn't a tool)
         - a single-file tool imports a helper next to it
         - reloading re-imports an edited helper (new value)
         - the folder is appended to sys.path once
        """
        tools_dir = os.path.join(self.tmp_dir.name, 'helper_tools')
        os.makedirs(tools_dir)
        helper_py = os.path.join(tools_dir, '_tmp_helpers_abc.py')
        with open(helper_py, 'w') as py_file:
            py_file.write("VALUE = 'one'\n")
        with open(os.path.join(tools_dir, 'tool.py'), 'w') as py_file:
            py_file.write(
                'from pyNastran.gui.plugins.module import Module\n'
                'import _tmp_helpers_abc\n'
                'class HelperTool(Module):\n'
                '    value = _tmp_helpers_abc.VALUE\n')
        try:
            user_tools = {'dir': {'path': tools_dir, 'class': ''}}
            class_map = load_user_tool_classes(user_tools, self.log)
            self.assertEqual(list(class_map), ['dir/tool.HelperTool'])
            self.assertEqual(class_map['dir/tool.HelperTool'].value, 'one')

            # edit the helper (different size, so __pycache__ is stale)
            with open(helper_py, 'w') as py_file:
                py_file.write("VALUE = 'two!'\n")
            user_tools = {'file': {'path': os.path.join(tools_dir, 'tool.py'),
                                   'class': 'HelperTool'}}
            class_map = load_user_tool_classes(user_tools, self.log)
            self.assertEqual(class_map['file'].value, 'two!')
            dirname = os.path.normcase(os.path.abspath(tools_dir))
            self.assertEqual(sys.path.count(dirname), 1)
        finally:
            sys.modules.pop('_tmp_helpers_abc', None)
            sys.path[:] = [path for path in sys.path
                           if os.path.normcase(os.path.abspath(path or '.')) !=
                           os.path.normcase(os.path.abspath(tools_dir))]

    def test_script_methods(self) -> None:
        """
        Tests Module.get_script_methods (exact):
         - the base class has none
         - listed methods are returned in order, unbound, without making the plugin
         - a private, missing, or non-callable name raises AttributeError
        """
        self.assertEqual(Module.get_script_methods(), {})

        class ScriptTool(Module):
            script_methods = ('load', 'solve')
            value = 1.0

            def load(self, filename: str = '') -> dict[str, str]:
                return {'filename': filename}

            def solve(self, nmodes: int = 10) -> int:
                return nmodes

        methods = ScriptTool.get_script_methods()
        self.assertEqual(list(methods), ['load', 'solve'])
        self.assertIs(methods['solve'], ScriptTool.solve)

        for names in [('_load',), ('missing',), ('value',)]:
            ScriptTool.script_methods = names
            with self.assertRaises(AttributeError):
                ScriptTool.get_script_methods()

    def test_add_remove_user_tool(self) -> None:
        """
        Tests add_user_tool / remove_user_tool (exact):
         - Module.persistent defaults to False
         - add makes the file; the path is stored absolute; re-adding is a no-op (False)
         - a disabled entry with the same path is enabled (True); other entries are kept
         - a name taken by another path raises and the file is unchanged
         - remove with another path keeps the tool (False); with its path removes it
        """
        self.assertFalse(Module.persistent)
        self.assertTrue(add_user_tool('mine', self.tool_filename, 'MyTool',
                                      filename=self.json_filename))
        self.assertEqual(read_user_tools(self.json_filename),
                         {'mine': {'path': os.path.abspath(self.tool_filename),
                                   'class': 'MyTool', 'enabled': True}})
        self.assertFalse(add_user_tool('mine', self.tool_filename, 'MyTool',
                                       filename=self.json_filename))

        user_tools = read_user_tools(self.json_filename)
        user_tools['mine']['enabled'] = False
        user_tools['other'] = {'path': 'my_package.other', 'class': 'Other'}
        write_user_tools(user_tools, self.json_filename)
        self.assertTrue(add_user_tool('mine', self.tool_filename, 'MyTool',
                                      filename=self.json_filename))
        user_tools = read_user_tools(self.json_filename)
        self.assertTrue(user_tools['mine']['enabled'])
        self.assertEqual(user_tools['other']['path'], 'my_package.other')

        with self.assertRaises(ValueError):
            add_user_tool('other', self.tool_filename, 'MyTool', filename=self.json_filename)
        self.assertEqual(read_user_tools(self.json_filename), user_tools)

        self.assertFalse(remove_user_tool('other', self.tool_filename,
                                          filename=self.json_filename))
        self.assertTrue(remove_user_tool('mine', self.tool_filename,
                                         filename=self.json_filename))
        self.assertEqual(list(read_user_tools(self.json_filename)), ['other'])


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
