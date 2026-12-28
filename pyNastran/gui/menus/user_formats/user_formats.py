"""
defines:
 - UserFormatsWindow

+-----------------------------------------------------------+
| User Formats                                              |
+-----------------------------------------------------------+
| File: C:/Users/me/pynastrangui_formats.json               |
|                                                           |
| Name   | Path                       | Class    | Ext      |
| cart3d | .../cart3d/cart3d_io.py    | Cart3dIO | .tri     |
|                                                           |
|  Add  Browse...  Browse Folder...  Remove                 |
|                                                           |
|                         Apply  OK  Cancel                 |
+-----------------------------------------------------------+

"""
from __future__ import annotations
import os
from typing import Any, TYPE_CHECKING

from qtpy.QtWidgets import (
    QLabel, QPushButton, QTableWidget, QTableWidgetItem, QHeaderView,
    QHBoxLayout, QVBoxLayout, QMessageBox, QAbstractItemView)

from pyNastran.gui.utils.qt.pydialog import PyDialog
from pyNastran.gui.utils.qt.dialogs import open_file_dialog, open_directory_dialog
from pyNastran.gui.user_formats import write_user_formats, UserFormats
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow

COLUMNS = ['Name', 'Path', 'Class', 'Extensions']
INAME, IPATH, ICLASS, IEXT = range(4)


class UserFormatsWindow(PyDialog):
    """
    Edits the user-defined formats file (~/pynastrangui_formats.json).

    Notes
    -----
    Apply/OK saves the json and reloads the formats in the gui, so the
    format can be used without restarting.  Comments in the json are
    not preserved by the menu.

    UserToolsWindow reuses this menu; a subclass sets the class
    attributes and overrides _entry_to_row, get_entries, and save_entries.

    """
    title = 'User Formats'
    columns = COLUMNS
    data_key = 'user_formats'
    browse_title = 'Select a format module'
    table_tooltip = (
        'Name: format name (e.g., "pyNastranGUI -f cart3d model.tri")\n'
        'Path: a *.py file, a dotted module (pyNastran.converters.cart3d.cart3d_io),\n'
        '      or a directory (every *.py file; the format names come from the\n'
        '      get_<name>_wildcard_geometry_results_functions methods)\n'
        'Class: the format class (e.g., Cart3dIO); optional for a directory\n'
        'Extensions: optional; comma separated (e.g., .tri, .triq); not used for a directory\n'
        'A user format overwrites a built-in format with the same name.')

    def __init__(self, data: dict[str, Any], win_parent: MainWindow=None):
        super().__init__(data, win_parent)
        self.setWindowTitle(self.title)
        self.filename: str = data['filename']
        entries: dict[str, dict[str, Any]] = data[self.data_key]

        self.file_label = QLabel(f'File: {self.filename}')
        self.table = QTableWidget(0, len(self.columns))
        self.table.setHorizontalHeaderLabels(self.columns)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        header = self.table.horizontalHeader()
        header.setSectionResizeMode(IPATH, QHeaderView.ResizeMode.Stretch)
        self.table.setToolTip(self.table_tooltip)
        for name, value in entries.items():
            self._add_row(*self._entry_to_row(name, value))

        self.add_button = QPushButton('Add')
        self.browse_button = QPushButton('Browse...')
        self.browse_dir_button = QPushButton('Browse Folder...')
        self.browse_dir_button.setToolTip('Load every *.py file in a directory')
        self.remove_button = QPushButton('Remove')
        self.apply_button = QPushButton('Apply')
        self.ok_button = QPushButton('OK')
        self.cancel_button = QPushButton('Cancel')
        self.resize(800, 300)

        self.setup_layout()
        self.set_connections()
        self.set_font_size(data['font_size'])

    def setup_layout(self) -> None:
        edit_box = QHBoxLayout()
        edit_box.addWidget(self.add_button)
        edit_box.addWidget(self.browse_button)
        edit_box.addWidget(self.browse_dir_button)
        edit_box.addWidget(self.remove_button)
        edit_box.addStretch()
        # subclasses add buttons to this
        self.edit_box = edit_box

        ok_cancel_box = QHBoxLayout()
        ok_cancel_box.addStretch()
        ok_cancel_box.addWidget(self.apply_button)
        ok_cancel_box.addWidget(self.ok_button)
        ok_cancel_box.addWidget(self.cancel_button)

        vbox = QVBoxLayout()
        vbox.addWidget(self.file_label)
        vbox.addWidget(self.table)
        vbox.addLayout(edit_box)
        vbox.addLayout(ok_cancel_box)
        self.setLayout(vbox)

    def set_connections(self) -> None:
        self.add_button.clicked.connect(self.on_add)
        self.browse_button.clicked.connect(lambda: self.on_browse())
        self.browse_dir_button.clicked.connect(lambda: self.on_browse_dir())
        self.remove_button.clicked.connect(self.on_remove)
        self.apply_button.clicked.connect(self.on_apply)
        self.ok_button.clicked.connect(self.on_ok)
        self.cancel_button.clicked.connect(self.on_cancel)

    def _entry_to_row(self, name: str, value: dict[str, Any]) -> list[str]:
        """the table row text for a json entry"""
        return [name, value['path'], value['class'],
                ', '.join(value.get('extensions', []))]

    def _add_row(self, *values: str) -> int:
        """adds a row; missing columns are blank"""
        values = list(values) + [''] * (len(self.columns) - len(values))
        irow = self.table.rowCount()
        self.table.insertRow(irow)
        for icol, value in enumerate(values):
            self.table.setItem(irow, icol, QTableWidgetItem(value))
        return irow

    def _default_name(self, path: str) -> str:
        """the name for a browsed file (cart3d_io.py -> cart3d)"""
        name = os.path.splitext(os.path.basename(path))[0]
        if name.endswith('_io'):
            name = name[:-3]
        return name

    def on_add(self) -> None:
        """adds an empty row"""
        irow = self._add_row()
        self.table.setCurrentCell(irow, INAME)

    def on_browse(self, path: str='') -> None:
        """
        Picks a *.py file for the selected row (or a new row).
        The name defaults to the file name without ``_io``
        (cart3d_io.py -> cart3d).
        """
        if not path:
            irow = self.table.currentRow()
            default_dirname = ''
            if irow >= 0:
                default_dirname = os.path.dirname(self._text(irow, IPATH))
            path, unused_flt = open_file_dialog(
                self, self.browse_title, default_dirname,
                'Python (*.py);;All files (*)')
            if not path:
                return
        irow = self.table.currentRow()
        if irow < 0:
            irow = self._add_row()
        self.table.item(irow, IPATH).setText(path)
        if not self._text(irow, INAME):
            self.table.item(irow, INAME).setText(self._default_name(path))

    def on_browse_dir(self, path: str='') -> None:
        """
        Picks a directory for the selected row (or a new row); every
        ``*.py`` file in it is loaded.  The name defaults to the directory name.
        """
        if not path:
            irow = self.table.currentRow()
            default_dirname = ''
            if irow >= 0:
                default_dirname = self._text(irow, IPATH)
            path = open_directory_dialog(self, self.browse_title, default_dirname)
            if not path:
                return
        irow = self.table.currentRow()
        if irow < 0:
            irow = self._add_row()
        self.table.item(irow, IPATH).setText(path)
        if not self._text(irow, INAME):
            self.table.item(irow, INAME).setText(os.path.basename(os.path.normpath(path)))

    def on_remove(self) -> None:
        """removes the selected rows"""
        irows = sorted({index.row() for index in self.table.selectedIndexes()},
                       reverse=True)
        if not irows and self.table.currentRow() >= 0:
            irows = [self.table.currentRow()]
        for irow in irows:
            self.table.removeRow(irow)

    def _text(self, irow: int, icol: int) -> str:
        item = self.table.item(irow, icol)
        return '' if item is None else item.text().strip()

    def get_user_formats(self) -> tuple[UserFormats, list[str]]:
        """
        Gets the formats from the table

        Returns
        -------
        user_formats : dict[str, dict[str, Any]]
            name -> {'path': str, 'class': str, 'extensions': list[str]}
        errors : list[str]
            empty rows are skipped; partial rows are errors

        """
        user_formats: UserFormats = {}
        errors: list[str] = []
        for irow in range(self.table.rowCount()):
            name = self._text(irow, INAME).lower()
            path = self._text(irow, IPATH)
            class_name = self._text(irow, ICLASS)
            extensions = [ext for ext in self._text(irow, IEXT).replace(';', ',').split(',')
                          if ext.strip()]
            if not (name or path or class_name):
                continue
            if not name or not path or not (class_name or os.path.isdir(path)):
                errors.append(f'row {irow+1}: Name, Path, and Class are required '
                              '(Class is optional for a directory)')
                continue
            if name in user_formats:
                errors.append(f'row {irow+1}: duplicate name {name!r}')
                continue
            user_formats[name] = {'path': path, 'class': class_name,
                                  'extensions': extensions}
        return user_formats, errors

    def get_entries(self) -> tuple[dict[str, dict[str, Any]], list[str]]:
        """gets the json entries and the row errors from the table"""
        return self.get_user_formats()

    def save_entries(self, entries: dict[str, dict[str, Any]]) -> None:
        """saves the json and reloads the formats"""
        write_user_formats(entries, self.filename)
        if self.win_parent is not None:
            self.win_parent.load_user_formats(self.filename)

    def on_apply(self) -> bool:
        """saves the json and reloads the formats/tools"""
        entries, errors = self.get_entries()
        if errors:
            msg = '\n'.join(errors)
            if self.win_parent is not None and not getattr(self.win_parent, 'is_gui', True):
                self.win_parent.log_error(msg)
            else:  # pragma: no cover
                QMessageBox.warning(self, self.title, msg)
            return False
        self.save_entries(entries)
        return True

    def on_ok(self) -> None:
        if self.on_apply():
            self.close()

    def on_cancel(self) -> None:
        self.close()
