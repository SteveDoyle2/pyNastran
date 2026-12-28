"""
defines:
 - UserToolsWindow

+-----------------------------------------------------------+
| User Tools                                                |
+-----------------------------------------------------------+
| File: C:/Users/me/pynastrangui_tools.json                 |
|                                                           |
| Name     | Path                    | Class    | Enabled    |
| my_tool  | C:/work/my_tool.py      | MyTool   | [x]        |
| my_tools | C:/work/my_tools        |          | [ ]        |
|                                                           |
|  Add  Browse...  Browse Folder...  Remove  Default        |
|                                                           |
|                         Apply  OK  Cancel                 |
+-----------------------------------------------------------+

"""
from __future__ import annotations
import os
from typing import Any, TYPE_CHECKING

from qtpy.QtCore import Qt
from qtpy.QtWidgets import QPushButton, QTableWidgetItem

from pyNastran.gui.menus.user_formats.user_formats import (
    UserFormatsWindow, INAME, IPATH, ICLASS)
from pyNastran.gui.user_tools import write_user_tools, UserTools

IENABLED = 3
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

    An unchecked Enabled box keeps the tool in the json, but it isn't
    loaded.  Default unchecks every tool (only the built-in tools load).

    """
    title = 'User Tools'
    columns = ['Name', 'Path', 'Class', 'Enabled']
    data_key = 'user_tools'
    browse_title = 'Select a tool module'
    table_tooltip = (
        'Name: unique plugin name\n'
        'Path: a *.py file, a dotted module (my_package.my_tool), or a\n'
        '      directory (every *.py file; not recursive; _*.py/test_*.py skipped)\n'
        'Class: a pyNastran.gui.plugins.module.Module subclass;\n'
        '       its get_tools_checkables() tools go in the Tools menu;\n'
        '       optional for a directory (blank -> every Module subclass)\n'
        'Enabled: unchecked -> the tool is not loaded')

    def __init__(self, data: dict[str, Any], win_parent: MainWindow=None):
        # setup_layout (called by super) needs the button
        self.default_button = QPushButton('Default')
        self.default_button.setToolTip('Disable all user tools (only the built-in tools are loaded)')
        super().__init__(data, win_parent)
        self.table.resizeColumnToContents(IENABLED)
        self.resize(750, 300)

    def setup_layout(self) -> None:
        super().setup_layout()
        self.edit_box.addWidget(self.default_button)

    def set_connections(self) -> None:
        super().set_connections()
        self.default_button.clicked.connect(self.on_default)

    def _entry_to_row(self, name: str, value: dict[str, Any]) -> list[Any]:
        """the table row values for a json entry"""
        return [name, value['path'], value['class'], value.get('enabled', True)]

    def _add_row(self, *values: Any) -> int:
        """adds a row; missing columns are blank; Enabled is a checkbox (default=checked)"""
        values = list(values)
        is_enabled = bool(values.pop(IENABLED)) if len(values) > IENABLED else True
        irow = super()._add_row(*values)
        item = QTableWidgetItem('')
        item.setFlags(Qt.ItemFlag.ItemIsUserCheckable | Qt.ItemFlag.ItemIsEnabled |
                      Qt.ItemFlag.ItemIsSelectable)
        self.table.setItem(irow, IENABLED, item)
        self.set_enabled(irow, is_enabled)
        return irow

    def is_enabled(self, irow: int) -> bool:
        """is the row's Enabled box checked"""
        item = self.table.item(irow, IENABLED)
        return item is None or item.checkState() == Qt.CheckState.Checked

    def set_enabled(self, irow: int, is_enabled: bool) -> None:
        """checks/unchecks the row's Enabled box"""
        state = Qt.CheckState.Checked if is_enabled else Qt.CheckState.Unchecked
        self.table.item(irow, IENABLED).setCheckState(state)

    def on_default(self) -> None:
        """disables every user tool (Apply/OK saves it)"""
        for irow in range(self.table.rowCount()):
            self.set_enabled(irow, False)

    def _default_name(self, path: str) -> str:
        """the name for a browsed file (my_tool.py -> my_tool)"""
        return os.path.splitext(os.path.basename(path))[0]

    def get_entries(self) -> tuple[UserTools, list[str]]:
        """
        Gets the tools from the table

        Returns
        -------
        user_tools : dict[str, dict[str, Any]]
            name -> {'path': str, 'class': str, 'enabled': bool}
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
            if not name or not path or not (class_name or os.path.isdir(path)):
                errors.append(f'row {irow+1}: Name, Path, and Class are required '
                              '(Class is optional for a directory)')
                continue
            if name in user_tools:
                errors.append(f'row {irow+1}: duplicate name {name!r}')
                continue
            user_tools[name] = {'path': path, 'class': class_name,
                                'enabled': self.is_enabled(irow)}
        return user_tools, errors

    def save_entries(self, entries: UserTools) -> None:
        """saves the json and reloads the user tools"""
        write_user_tools(entries, self.filename)
        if self.win_parent is not None:
            self.win_parent.load_user_tools(self.filename)
