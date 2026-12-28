"""
defines:
 - CameraWindow
"""
from __future__ import annotations
from typing import Any, TYPE_CHECKING

from qtpy import QtCore
from qtpy.QtWidgets import (
    QAbstractItemView, QFileDialog, QHeaderView, QLabel, QLineEdit, QPushButton,
    QTableWidget, QTableWidgetItem, QHBoxLayout, QVBoxLayout)

from pyNastran.gui.utils.qt.pydialog import PyDialog
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow
    from pyNastran.gui.menus.camera.camera_object import CameraObject

HEADERS = ['Name', 'Projection', 'Position', 'Focal Point']
STATUS_GOOD = 'color: black'
STATUS_ERROR = 'color: red'


class CameraWindow(PyDialog):
    """
    The (non-modal) Camera Views menu; the model can be rotated while
    it's open, so several views can be saved in one go.

    +--------------+
    | Camera Views |
    +--------------+------------------------------+
    | Name   | Projection | Position | Focal Pt |  Go To
    | Camera1| perspective| 1, 2, 3  | 0, 0, 0  |  Update
    | ...                                       |  Delete
    |                                           |  Up / Down
    +-------------------------------------------+
    | Name: [Camera 2      ] [Save Current View] |
    | Import...  Export...                Close  |
    | status                                     |
    +-------------------------------------------+

    Notes
    -----
    All edits go straight to ``CameraObject.cameras`` (there's no Cancel).
    Names are edited in the table (double click / F2); a blank or
    duplicate name is rejected and reverted.  Double click a row's other
    columns (or Enter) to go to that view.
    """
    def __init__(self, data: dict[str, Any], camera_obj: CameraObject,
                 win_parent: MainWindow | None=None):
        PyDialog.__init__(self, data, win_parent)
        self.camera_obj = camera_obj
        self.setWindowTitle('Camera Views')
        # the table is rebuilt from camera_obj; don't treat that as a rename
        self._updating = False

        self.table = QTableWidget(0, len(HEADERS))
        self.table.setHorizontalHeaderLabels(HEADERS)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SingleSelection)
        self.table.setEditTriggers(QAbstractItemView.EditKeyPressed |
                                   QAbstractItemView.SelectedClicked)
        self.table.verticalHeader().setVisible(False)
        header = self.table.horizontalHeader()
        header.setSectionResizeMode(QHeaderView.ResizeToContents)
        header.setStretchLastSection(True)

        self.goto_button = QPushButton('Go To')
        self.goto_button.setToolTip('Set the camera to the selected view (or double click it)')
        self.update_button = QPushButton('Update')
        self.update_button.setToolTip('Overwrite the selected view with the current camera')
        self.delete_button = QPushButton('Delete')
        self.up_button = QPushButton('Up')
        self.down_button = QPushButton('Down')

        self.name_label = QLabel('Name:')
        self.name_edit = QLineEdit()
        self.save_button = QPushButton('Save Current View')
        self.save_button.setToolTip('Save the current camera with this name (Enter)')

        self.import_button = QPushButton('Import...')
        self.import_button.setToolTip('Load views from a *.json file')
        self.export_button = QPushButton('Export...')
        self.export_button.setToolTip('Write the views to a *.json file')
        self.close_button = QPushButton('Close')
        self.status = QLabel('')
        self.status.setWordWrap(True)

        self.create_layout()
        self.set_connections()
        self.update_table()

    def create_layout(self) -> None:
        """lays out the window"""
        row_buttons = QVBoxLayout()
        for button in (self.goto_button, self.update_button, self.delete_button,
                       self.up_button, self.down_button):
            row_buttons.addWidget(button)
        row_buttons.addStretch()

        table_box = QHBoxLayout()
        table_box.addWidget(self.table)
        table_box.addLayout(row_buttons)

        name_box = QHBoxLayout()
        name_box.addWidget(self.name_label)
        name_box.addWidget(self.name_edit)
        name_box.addWidget(self.save_button)

        close_box = QHBoxLayout()
        close_box.addWidget(self.import_button)
        close_box.addWidget(self.export_button)
        close_box.addStretch()
        close_box.addWidget(self.close_button)

        vbox = QVBoxLayout()
        vbox.addLayout(table_box)
        vbox.addLayout(name_box)
        vbox.addLayout(close_box)
        vbox.addWidget(self.status)
        self.setLayout(vbox)
        self.resize(600, 350)

    def set_connections(self) -> None:
        """creates the actions for the menu"""
        self.goto_button.clicked.connect(self.on_goto)
        self.update_button.clicked.connect(self.on_update)
        self.delete_button.clicked.connect(self.on_delete)
        self.up_button.clicked.connect(lambda: self.on_move(-1))
        self.down_button.clicked.connect(lambda: self.on_move(1))
        self.save_button.clicked.connect(self.on_save)
        self.name_edit.returnPressed.connect(self.on_save)
        self.import_button.clicked.connect(self.on_import)
        self.export_button.clicked.connect(self.on_export)
        self.close_button.clicked.connect(self.on_close)
        self.table.cellDoubleClicked.connect(self._on_double_click)
        self.table.itemChanged.connect(self._on_item_changed)
        self.table.itemSelectionChanged.connect(self._update_buttons)

    #---------------------------------------------------------------------------
    # table
    @property
    def names(self) -> list[str]:
        """the view names in table order"""
        return list(self.camera_obj.cameras)

    def update_table(self, select: str | None=None) -> None:
        """rebuilds the table from the CameraObject (selecting ``select``)"""
        self._updating = True
        cameras = self.camera_obj.cameras
        table = self.table
        table.setRowCount(len(cameras))
        for irow, (name, camera_data) in enumerate(cameras.items()):
            parallel = camera_data.get('parallel_proj', camera_data.get('prallel_proj'))
            projection = '' if parallel is None else ('parallel' if parallel else 'perspective')
            values = [name, projection,
                      _xyz_str(camera_data['position']),
                      _xyz_str(camera_data['focal_point'])]
            for icol, value in enumerate(values):
                item = QTableWidgetItem(value)
                if icol > 0:
                    item.setFlags(item.flags() & ~QtCore.Qt.ItemIsEditable)
                table.setItem(irow, icol, item)
        if select is not None and select in cameras:
            table.selectRow(self.names.index(select))
        self._updating = False
        self.name_edit.setText(self.camera_obj.next_name())
        self._update_buttons()

    def selected_name(self) -> str | None:
        """the name of the selected view (None if nothing is selected)"""
        rows = {index.row() for index in self.table.selectedIndexes()}
        if len(rows) != 1:
            return None
        return self.names[rows.pop()]

    def _update_buttons(self) -> None:
        """the row buttons need a selection"""
        name = self.selected_name()
        is_selected = name is not None
        for button in (self.goto_button, self.update_button, self.delete_button):
            button.setEnabled(is_selected)
        irow = self.names.index(name) if is_selected else -1
        self.up_button.setEnabled(irow > 0)
        self.down_button.setEnabled(is_selected and irow < len(self.names) - 1)
        self.export_button.setEnabled(len(self.names) > 0)

    def _on_double_click(self, irow: int, icol: int) -> None:
        """double clicking the name edits it; the rest goes to the view"""
        if icol > 0:
            self.on_goto()

    def _on_item_changed(self, item: QTableWidgetItem) -> None:
        """a name was edited in the table -> rename"""
        if self._updating or item.column() != 0:
            return
        old_name = self.names[item.row()]
        new_name = item.text().strip()
        try:
            self.camera_obj.rename_camera(old_name, new_name)
        except (KeyError, ValueError) as error:
            self.set_status(str(error), is_error=True)
            self.update_table(select=old_name)
            return
        self.set_status(f'renamed {old_name!r} to {new_name!r}')
        self.update_table(select=new_name)

    def keyPressEvent(self, event) -> None:
        """Delete removes the view; Enter on the table goes to it"""
        key = event.key()
        if self.table.hasFocus() and self.table.state() != QAbstractItemView.EditingState:
            if key == QtCore.Qt.Key_Delete:
                self.on_delete()
                return
            if key in (QtCore.Qt.Key_Return, QtCore.Qt.Key_Enter):
                self.on_goto()
                return
        if key in (QtCore.Qt.Key_Return, QtCore.Qt.Key_Enter):
            # don't let the QDialog close on Enter
            return
        super().keyPressEvent(event)

    #---------------------------------------------------------------------------
    # actions
    def set_status(self, msg: str, is_error: bool=False) -> None:
        """shows a message below the buttons"""
        self.status.setStyleSheet(STATUS_ERROR if is_error else STATUS_GOOD)
        self.status.setText(msg)

    def on_save(self) -> bool:
        """saves the current camera with the name in the name box"""
        name = self.name_edit.text().strip()
        if not name:
            self.set_status('enter a name', is_error=True)
            return False
        if name in self.camera_obj.cameras:
            self.set_status(f'{name!r} exists; select it and use Update to overwrite it',
                            is_error=True)
            return False
        self.camera_obj.save_camera(name)
        self.set_status(f'saved {name!r}')
        self.update_table(select=name)
        return True

    def on_goto(self) -> bool:
        """sets the camera to the selected view"""
        name = self.selected_name()
        if name is None:
            return False
        self.camera_obj.on_set_camera(name)
        self.set_status(f'set view {name!r}')
        return True

    def on_update(self) -> bool:
        """overwrites the selected view with the current camera"""
        name = self.selected_name()
        if name is None:
            return False
        self.camera_obj.save_camera(name)
        self.set_status(f'updated {name!r}')
        self.update_table(select=name)
        return True

    def on_delete(self) -> bool:
        """deletes the selected view (the next one gets selected)"""
        name = self.selected_name()
        if name is None:
            return False
        irow = self.names.index(name)
        self.camera_obj.delete_camera(name)
        names = self.names
        select = names[min(irow, len(names) - 1)] if names else None
        self.set_status(f'deleted {name!r}')
        self.update_table(select=select)
        return True

    def on_move(self, direction: int) -> bool:
        """moves the selected view up (-1) or down (+1)"""
        name = self.selected_name()
        if name is None:
            return False
        self.camera_obj.move_camera(name, direction)
        self.update_table(select=name)
        return True

    def on_import(self, json_filename: str='') -> list[str]:
        """loads views from a json file (a file dialog if no filename)"""
        if not json_filename:
            json_filename, unused_wildcard = QFileDialog.getOpenFileName(
                self, 'Import Camera Views', '', 'Camera Views (*.json);;All files (*)')
            if not json_filename:
                return []
        try:
            names = self.camera_obj.import_cameras(json_filename)
        except (OSError, ValueError, KeyError, TypeError) as error:
            # bad file -> show why; don't crash the gui
            self.set_status(f'import failed: {error}', is_error=True)
            return []
        self.set_status(f'imported {len(names)} view(s) from {json_filename}')
        self.update_table(select=names[-1] if names else None)
        return names

    def on_export(self, json_filename: str='') -> bool:
        """writes the views to a json file (a file dialog if no filename)"""
        if not json_filename:
            json_filename, unused_wildcard = QFileDialog.getSaveFileName(
                self, 'Export Camera Views', 'cameras.json',
                'Camera Views (*.json);;All files (*)')
            if not json_filename:
                return False
        try:
            self.camera_obj.export_cameras(json_filename)
        except OSError as error:
            self.set_status(f'export failed: {error}', is_error=True)
            return False
        self.set_status(f'exported {len(self.names)} view(s) to {json_filename}')
        return True

    def closeEvent(self, event) -> None:
        self.camera_obj.on_camera_window_closed()
        event.accept()

    def on_close(self) -> None:
        self.close()

    def on_cancel(self) -> None:
        """escape; edits were already applied, so it's just Close"""
        self.close()


def _xyz_str(xyz) -> str:
    """(1.0, 2.0, 3.0) -> '1, 2, 3'"""
    return ', '.join(f'{float(value):.4g}' for value in xyz)
