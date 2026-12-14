"""
defines:
 - UserToolsWindow

+-----------------------------------------------------------+
| User Tools                                                |
+-----------------------------------------------------------+
| File: C:/Users/me/pynastrangui_tools.json                 |
|                                                           |
| Name    | Path                          | Class           |
| my_tool | C:/work/my_tool.py            | MyTool          |
|                                                           |
|  Add  Browse...  Remove                                   |
|                                                           |
|                         Apply  OK  Cancel                 |
+-----------------------------------------------------------+

"""
from __future__ import annotations
import os
from typing import Any, TYPE_CHECKING

from pyNastran.gui.menus.user_formats.user_formats import (
    UserFormatsWindow, INAME, IPATH, ICLASS)
from pyNastran.gui.user_tools import write_user_tools, UserTools
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow


class UserToolsWindow(UserFormatsWindow):
    """
    Edits the user-defined tools file (~/pynastrangui_tools.json).

    Notes
    -----
    Apply/OK saves the json and reloads the user tools, so a tool can be
    added/edited without restarting.  Comments in the json are not
    preserved by the menu.

    """
    title = 'User Tools'
    columns = ['Name', 'Path', 'Class']
    data_key = 'user_tools'
    browse_title = 'Select a tool module'
    table_tooltip = (
        'Name: unique plugin name\n'
        'Path: a *.py file or a dotted module (my_package.my_tool)\n'
        'Class: a pyNastran.gui.plugins.module.Module subclass;\n'
        '       its get_tools_checkables() tools go in the Tools menu')

    def __init__(self, data: dict[str, Any], win_parent: MainWindow=None):
        super().__init__(data, win_parent)
        self.resize(700, 300)

    def _entry_to_row(self, name: str, value: dict[str, Any]) -> list[str]:
        """the table row text for a json entry"""
        return [name, value['path'], value['class']]

    def _default_name(self, path: str) -> str:
        """the name for a browsed file (my_tool.py -> my_tool)"""
        return os.path.splitext(os.path.basename(path))[0]

    def get_entries(self) -> tuple[UserTools, list[str]]:
        """
        Gets the tools from the table

        Returns
        -------
        user_tools : dict[str, dict[str, Any]]
            name -> {'path': str, 'class': str}
        errors : list[str]
            empty rows are skipped; partial rows are errors

        """
        user_tools: UserTools = {}
        errors: list[str] = []
        for irow in range(self.table.rowCount()):
            name = self._text(irow, INAME)
            path = self._text(irow, IPATH)
            class_name = self._text(irow, ICLASS)
            if not (name or path or class_name):
                continue
            if not name or not path or not class_name:
                errors.append(f'row {irow+1}: Name, Path, and Class are required')
                continue
            if name in user_tools:
                errors.append(f'row {irow+1}: duplicate name {name!r}')
                continue
            user_tools[name] = {'path': path, 'class': class_name}
        return user_tools, errors

    def save_entries(self, entries: UserTools) -> None:
        """saves the json and reloads the user tools"""
        write_user_tools(entries, self.filename)
        if self.win_parent is not None:
            self.win_parent.load_user_tools(self.filename)
