"""tests pyNastran/gui/user_tools.py (no Qt required)"""
import os
import sys
import tempfile
import unittest

from cpylog import SimpleLogger
from pyNastran.gui.plugins.module import Module
from pyNastran.gui.user_tools import (
    read_user_tools, write_user_tools, load_user_tool_classes)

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
        for name in ('good', 'not_a_tool', 'bad_class'):
            sys.modules.pop(f'pynastrangui_user_tool_{name}', None)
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
                         {'good': {'path': self.tool_filename, 'class': 'MyTool'}})

        with open(self.json_filename, 'w') as json_file:
            json_file.write(
                '# header\n'
                '{\n'
                '  "a": {"path": "C:/dir#1/a.py", "class": "A"},  # comment\n'
                '  "no_path": {"class": "A"},\n'
                '  "no_class": {"path": "a.py"},\n'
                '  "not_dict": 1\n'
                '}\n')
        self.assertEqual(read_user_tools(self.json_filename, log=self.log),
                         {'a': {'path': 'C:/dir#1/a.py', 'class': 'A'}})

        for text in ('{"a": ', '[1, 2]', '# all commented\n'):
            with open(self.json_filename, 'w') as json_file:
                json_file.write(text)
            self.assertEqual(read_user_tools(self.json_filename, log=self.log), {})

    def test_load_classes(self) -> None:
        """
        Tests (exact):
         - a *.py tool loads as module pynastrangui_user_tool_<name>
         - a dotted module tool loads (pyNastran.gui.plugins.module:Module)
         - a missing file, missing class, and a class without
           get_tools_checkables are skipped
        """
        user_tools = {
            'good': {'path': self.tool_filename, 'class': 'MyTool'},
            'dotted': {'path': 'pyNastran.gui.plugins.module', 'class': 'Module'},
            'missing_file': {'path': os.path.join(self.tmp_dir.name, 'missing.py'),
                             'class': 'MyTool'},
            'bad_class': {'path': self.tool_filename, 'class': 'Missing'},
            'not_a_tool': {'path': self.tool_filename, 'class': 'NotATool'},
        }
        class_map = load_user_tool_classes(user_tools, self.log)
        self.assertEqual(list(class_map), ['good', 'dotted'])
        self.assertEqual(class_map['good'].__module__, 'pynastrangui_user_tool_good')
        self.assertTrue(issubclass(class_map['good'], Module))
        self.assertIs(class_map['dotted'], Module)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
