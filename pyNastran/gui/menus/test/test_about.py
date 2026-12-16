"""requires qtpy"""
import unittest

from pyNastran.gui.default_controls import BASE_TOOL_SHORTCUTS
from pyNastran.gui.menus.test.test_gui_menu import UsesQApplication
from pyNastran.gui.menus.about.about import (
    AboutWindow, get_packages, get_version, get_shortcuts, get_about_text)


class TestMenus(UsesQApplication):
    def test_about(self):
        """
        Tests the about menu data and dialog

        Tests (exact checks, no numeric tolerances):
         - version/package/shortcut dicts build and have string values
         - every hidden (no menu entry) tool shortcut is on the Shortcuts tab
         - the OS entry is not hardcoded to win32
         - the clipboard text contains every version/package key
         - the dialog builds headless with and without a font size
         - Copy to Clipboard puts the text on the clipboard
        """
        packages = get_packages()
        version = get_version()
        mouse_shortcuts, keyboard_shortcuts = get_shortcuts()
        assert len(mouse_shortcuts) > 0
        assert len(keyboard_shortcuts) > 0
        for data in (packages, version, mouse_shortcuts, keyboard_shortcuts):
            for key, value in data.items():
                assert isinstance(value, str), (key, value)
        # the hidden (no menu entry) shortcuts are all listed
        keys = {key.lower()
                for keysi in keyboard_shortcuts for key in keysi.split('/')}
        hidden_tools = ('cycle_results', 'rcycle_results', 'font_size_increase',
                        'font_size_decrease', 'quick_probe_result',
                        'quick_probe_result_all')
        for name in hidden_tools:
            assert BASE_TOOL_SHORTCUTS[name].lower() in keys, (name, keys)
        assert not version['OS'].startswith('win32 '), version['OS']
        assert 'Developement' not in version['Release Type']

        text = get_about_text()
        for key in list(version) + list(packages):
            assert f'  {key} ' in text, key

        for font_size in (8, 0):
            win = AboutWindow({'font_size': font_size})
            win.on_copy()
            assert self.app.clipboard().text() == text
            assert win.copy_button.text() == 'Copied'
            win.close()


if __name__ == "__main__":  # pragma: no cover
    unittest.main()
