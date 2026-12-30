"""small Qt utils"""
import sys
from typing import Any
from qtpy.QtCore import qInstallMessageHandler
from qtpy.QtWidgets import QBoxLayout, QVBoxLayout, QHBoxLayout, QGridLayout, QWidget

_PREV_QT_MSG_HANDLER: Any = None
_QT_MSG_FILTER_INSTALLED = False


_IGNORED_OFFSCREEN_QT_MESSAGES = (
    'This plugin does not support propagateSizeHints()',
    'This plugin does not support raise()',
    'This plugin does not support lower()',
)


def _qt_offscreen_message_handler(mode: Any, context: Any, message: str) -> None:
    """filters harmless Qt offscreen QPA warnings while forwarding everything else"""
    if any(ignored in message for ignored in _IGNORED_OFFSCREEN_QT_MESSAGES):
        return
    if _PREV_QT_MSG_HANDLER is not None:
        _PREV_QT_MSG_HANDLER(mode, context, message)
    else:
        sys.stderr.write(f'{message}\n')


def install_qt_offscreen_message_filter() -> None:
    """
    Installs a Qt message handler (once) that silences the harmless offscreen
    QPA warning ``This plugin does not support propagateSizeHints()``.
    """
    global _PREV_QT_MSG_HANDLER, _QT_MSG_FILTER_INSTALLED
    if _QT_MSG_FILTER_INSTALLED:
        return
    _QT_MSG_FILTER_INSTALLED = True
    _PREV_QT_MSG_HANDLER = qInstallMessageHandler(_qt_offscreen_message_handler)

def add_obj_to_vbox(vbox: QVBoxLayout, widget_layout) -> None:
    if isinstance(widget_layout, QBoxLayout):
        vbox.addLayout(widget_layout)
    else:
        vbox.addWidget(widget_layout)

def create_hbox_with_widgets(widgets: list[Any]) -> QHBoxLayout:
    hbox = QHBoxLayout()
    for widget in widgets:
        hbox.addWidget(widget)
    return hbox

def add_line_widgets_to_grid(grid: QGridLayout, irow: int, widgets: list[QWidget]) -> int:
    for j, widget in enumerate(widgets):
        grid.addWidget(widget, irow, j)
    return irow + 1
