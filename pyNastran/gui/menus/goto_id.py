"""
defines the GoToIdWindow: find nodes/elements by id

+----------------------------------+
| Type: [Element v]                |
| IDs:  [10 20 100 THRU 110      ] |
|                                  |
|   [Go]   [Clear]   [Close]       |
+----------------------------------+

Go highlights/labels the ids and centers the view on them (the zoom is
kept).  A hidden element is shown.  The ids may use Patran ('1:10:2') or
Nastran ('1 THRU 10 BY 2') syntax.
"""
from __future__ import annotations
from typing import TYPE_CHECKING

from qtpy.QtWidgets import (
    QDialog, QComboBox, QLineEdit, QPushButton, QLabel, QGridLayout,
    QHBoxLayout, QVBoxLayout)

from pyNastran.gui.qt_files.visibility_actions import parse_id_string, GOTO_HIGHLIGHT_NAME
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow


class GoToIdWindow(QDialog):
    """the Go To ID dialog (non-modal)"""
    def __init__(self, gui: MainWindow):
        super().__init__(gui)
        self.gui = gui
        self.setWindowTitle('Go To ID')

        self.kind_pulldown = QComboBox(self)
        self.kind_pulldown.addItems(['Element', 'Node'])
        self.ids_edit = QLineEdit(self)
        self.ids_edit.setPlaceholderText('10 20 100:110 or 100 THRU 110')
        self.go_button = QPushButton('Go', self)
        self.go_button.setDefault(True)
        self.clear_button = QPushButton('Clear', self)
        self.close_button = QPushButton('Close', self)

        grid = QGridLayout()
        grid.addWidget(QLabel('Type:', self), 0, 0)
        grid.addWidget(self.kind_pulldown, 0, 1)
        grid.addWidget(QLabel('IDs:', self), 1, 0)
        grid.addWidget(self.ids_edit, 1, 1)
        buttons = QHBoxLayout()
        buttons.addWidget(self.go_button)
        buttons.addWidget(self.clear_button)
        buttons.addWidget(self.close_button)
        vbox = QVBoxLayout(self)
        vbox.addLayout(grid)
        vbox.addLayout(buttons)

        self.go_button.clicked.connect(self.on_go)
        self.ids_edit.returnPressed.connect(self.on_go)
        self.clear_button.clicked.connect(self.on_clear)
        self.close_button.clicked.connect(self.close)

    def on_go(self) -> bool:
        """highlights the ids; returns True if any were found"""
        kind = self.kind_pulldown.currentText().lower()
        try:
            ids = parse_id_string(self.ids_edit.text())
        except ValueError as error:
            self.ids_edit.setStyleSheet('QLineEdit{background: red;}')
            self.gui.log_error(str(error))
            return False
        self.ids_edit.setStyleSheet('')
        found_ids = self.gui.visibility_actions.goto_ids(ids, kind=kind)
        return len(found_ids) > 0

    def on_clear(self) -> None:
        """removes the Go To highlight"""
        self.gui.mark_actions.clear_highlight(GOTO_HIGHLIGHT_NAME)


class GoToIdObject:
    """opens the Go To ID dialog (made on first use)"""
    def __init__(self, gui: MainWindow):
        self.gui = gui
        self.window = None

    def set_menu(self) -> None:
        gui = self.gui
        if getattr(gui, 'node_ids', None) is None or len(gui.node_ids) == 0:
            gui.log_error('No model has been loaded.')
            return
        if self.window is None:
            self.window = GoToIdWindow(gui)
        self.window.show()
        self.window.raise_()
        self.window.activateWindow()
        self.window.ids_edit.setFocus()
