"""
defines:
 - CreateCoordDialog: defines a CORD2R/CORD2C/CORD2S in the GUI for the
   result 'Transform' pulldown
"""
from __future__ import annotations
from typing import Callable, Optional

import numpy as np
from qtpy.QtWidgets import (
    QDialog, QWidget, QLabel, QLineEdit, QComboBox, QSpinBox, QPushButton,
    QGridLayout, QHBoxLayout, QVBoxLayout)

COORD_TYPES = {
    'Rectangular': 'R',
    'Cylindrical': 'C',
    'Spherical': 'S',
}
POINTS = 'Points'
NODES = 'Nodes'

# (callback) cid, coord_type, method, rid, (origin, zaxis, xzplane) -> error message
CreateCoordFunc = Callable[[int, str, str, int, list[str]], Optional[str]]


def parse_coord_point(text: str, method: str) -> np.ndarray | int:
    """
    Parses an origin/z-axis/xz-plane entry.

    Parameters
    ----------
    text : str
        Points: 'x, y, z' (commas and/or spaces)
        Nodes: a node id
    method : str
        'Points' or 'Nodes'

    Returns
    -------
    value : (3, ) float ndarray or int
        the point or the node id

    Raises
    ------
    ValueError
        the text can't be parsed
    """
    words = text.replace(',', ' ').split()
    if method == NODES:
        if len(words) != 1:
            raise ValueError(f'expected a node id; text={text!r}')
        return int(words[0])
    assert method == POINTS, method
    if len(words) != 3:
        raise ValueError(f'expected 3 values (x, y, z); text={text!r}')
    return np.array([float(word) for word in words])


class CreateCoordDialog(QDialog):
    """
    +------------------+---------------+
    | Coord ID         | 100           |
    | Type             | Rectangular   |
    | Method           | Points/Nodes  |
    | Reference Coord  | 0             |
    | Origin           | 0., 0., 0.    |
    | Z-Axis           | 0., 0., 1.    |
    | XZ-Plane         | 1., 0., 0.    |
    +------------------+---------------+
    |     Apply   OK   Cancel          |
    +----------------------------------+
    """
    def __init__(self, coord_ids: list[int],
                 create_func: CreateCoordFunc,
                 win_parent: Optional[QWidget]=None):
        """
        Parameters
        ----------
        coord_ids : list[int]
            the existing coordinate systems (for the reference coord)
        create_func : CreateCoordFunc
            creates the coord; returns an error message (None -> success)
        win_parent : QWidget; default=None
            the parent window
        """
        super().__init__(win_parent)
        self.setWindowTitle('Create Coordinate System')
        self.create_func = create_func
        self.coord_ids = sorted(coord_ids)

        self.cid_label = QLabel('Coord ID:')
        self.cid_edit = QSpinBox()
        self.cid_edit.setRange(1, 99_999_999)
        self.cid_edit.setValue(max(self.coord_ids + [0]) + 1)

        self.type_label = QLabel('Type:')
        self.type_pulldown = QComboBox()
        self.type_pulldown.addItems(list(COORD_TYPES))

        self.method_label = QLabel('Method:')
        self.method_pulldown = QComboBox()
        self.method_pulldown.addItems([POINTS, NODES])
        self.method_pulldown.setToolTip(
            'Points: x, y, z in the reference coord\n'
            'Nodes: node ids (the node location defines the point)')

        self.rid_label = QLabel('Reference Coord:')
        self.rid_pulldown = QComboBox()
        self.rid_pulldown.addItems([str(cid) for cid in self.coord_ids])
        self.rid_pulldown.setToolTip(
            'The points are in this coordinate system\n'
            '(R, theta, z) / (R, theta, phi) for cylindrical/spherical; degrees')

        self.origin_label = QLabel('Origin:')
        self.origin_edit = QLineEdit('0., 0., 0.')
        self.zaxis_label = QLabel('Z-Axis Point:')
        self.zaxis_edit = QLineEdit('0., 0., 1.')
        self.xzplane_label = QLabel('XZ-Plane Point:')
        self.xzplane_edit = QLineEdit('1., 0., 0.')

        self.error_label = QLabel('')
        self.error_label.setStyleSheet('QLabel { color: red; }')
        self.error_label.setWordWrap(True)

        self.apply_button = QPushButton('Apply')
        self.ok_button = QPushButton('OK')
        self.cancel_button = QPushButton('Cancel')
        self._create_layout()
        self._set_connections()

    def _create_layout(self) -> None:
        grid = QGridLayout()
        rows = [
            (self.cid_label, self.cid_edit),
            (self.type_label, self.type_pulldown),
            (self.method_label, self.method_pulldown),
            (self.rid_label, self.rid_pulldown),
            (self.origin_label, self.origin_edit),
            (self.zaxis_label, self.zaxis_edit),
            (self.xzplane_label, self.xzplane_edit),
        ]
        for irow, (label, widget) in enumerate(rows):
            grid.addWidget(label, irow, 0)
            grid.addWidget(widget, irow, 1)

        ok_cancel_box = QHBoxLayout()
        ok_cancel_box.addWidget(self.apply_button)
        ok_cancel_box.addWidget(self.ok_button)
        ok_cancel_box.addWidget(self.cancel_button)

        vbox = QVBoxLayout()
        vbox.addLayout(grid)
        vbox.addWidget(self.error_label)
        vbox.addStretch()
        vbox.addLayout(ok_cancel_box)
        self.setLayout(vbox)

    def _set_connections(self) -> None:
        self.method_pulldown.currentIndexChanged.connect(self.on_method)
        self.apply_button.clicked.connect(self.on_apply)
        self.ok_button.clicked.connect(self.on_ok)
        self.cancel_button.clicked.connect(self.reject)

    def set_coord_ids(self, coord_ids: list[int]) -> None:
        """updates the reference coords (e.g., a new model was loaded)"""
        self.coord_ids = sorted(coord_ids)
        rid_text = self.rid_pulldown.currentText()
        self.rid_pulldown.clear()
        self.rid_pulldown.addItems([str(cid) for cid in self.coord_ids])
        if rid_text in {str(cid) for cid in self.coord_ids}:
            self.rid_pulldown.setCurrentText(rid_text)
        if self.cid_edit.value() in self.coord_ids:
            self.cid_edit.setValue(max(self.coord_ids) + 1)

    def on_method(self) -> None:
        """the reference coord only applies to points"""
        is_points = self.method_pulldown.currentText() == POINTS
        self.rid_pulldown.setEnabled(is_points)
        if is_points:
            values = ('0., 0., 0.', '0., 0., 1.', '1., 0., 0.')
        else:
            values = ('', '', '')
        for edit, value in zip((self.origin_edit, self.zaxis_edit, self.xzplane_edit), values):
            edit.setText(value)

    def on_apply(self) -> bool:
        """creates the coord; returns True if it worked"""
        cid = self.cid_edit.value()
        coord_type = COORD_TYPES[self.type_pulldown.currentText()]
        method = self.method_pulldown.currentText()
        rid = int(self.rid_pulldown.currentText()) if method == POINTS else 0
        texts = [self.origin_edit.text(), self.zaxis_edit.text(), self.xzplane_edit.text()]
        error = self.create_func(cid, coord_type, method, rid, texts)
        if error:
            self.error_label.setText(error)
            return False
        self.error_label.setText('')
        self.set_coord_ids(self.coord_ids + [cid])
        return True

    def on_ok(self) -> None:
        if self.on_apply():
            self.accept()
