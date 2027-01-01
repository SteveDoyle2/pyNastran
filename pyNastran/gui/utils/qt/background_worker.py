"""
Thread-safe background execution helper for pyNastranGUI.

Runs pure Python/NumPy I/O (e.g., BDF/OP2/H5/CSV file reading) on a
``QThread`` while keeping the Qt main event loop responsive via a local
``QEventLoop``.  All Qt widget and VTK OpenGL mutations stay on the main
thread after ``run_in_background`` returns.
"""
from __future__ import annotations
import threading
from typing import Any, Callable, Optional, TypeVar

from qtpy import QtCore
from qtpy.QtWidgets import QApplication, QProgressBar, QPushButton

T = TypeVar('T')


class BackgroundCancelledError(RuntimeError):
    """Raised by a cooperative background task when its ``CancelToken`` is tripped."""


class CancelToken:
    """Thread-safe cooperative cancellation token for ``run_in_background``."""

    def __init__(self) -> None:
        self._event = threading.Event()

    def cancel(self) -> None:
        self._event.set()

    @property
    def is_cancelled(self) -> bool:
        return self._event.is_set()

    def check(self) -> None:
        if self._event.is_set():
            raise BackgroundCancelledError('Background task cancelled')


class _BackgroundWorker(QtCore.QThread):
    """Runs a callable off the Qt main thread and stores its result or exception."""

    def __init__(self, func: Callable[..., Any],
                 args: tuple[Any, ...],
                 kwargs: dict[str, Any],
                 parent: Optional[QtCore.QObject]=None) -> None:
        super().__init__(parent)
        self._func = func
        self._args = args
        self._kwargs = kwargs
        self.result: Any = None
        self.exc: Optional[BaseException] = None

    def run(self) -> None:
        try:
            self.result = self._func(*self._args, **self._kwargs)
        except BaseException as exc:  # pragma: no cover - re-raised on main thread
            self.exc = exc


def _get_or_create_progress_bar(gui: Any) -> Optional[QProgressBar]:
    """Returns a reusable indeterminate QProgressBar attached to gui.statusBar()."""
    if not hasattr(gui, 'statusBar'):
        return None
    status_bar = gui.statusBar()
    if status_bar is None:
        return None
    bar = getattr(gui, '_loading_progress_bar', None)
    if bar is None:
        bar = QProgressBar(gui)
        bar.setRange(0, 0)  # indeterminate busy indicator
        bar.setMaximumWidth(160)
        bar.setMaximumHeight(14)
        bar.setTextVisible(False)
        bar.setVisible(False)
        status_bar.addPermanentWidget(bar)
        gui._loading_progress_bar = bar
    return bar


def _get_or_create_cancel_button(gui: Any) -> Optional[QPushButton]:
    """Returns a reusable Cancel QPushButton attached to gui.statusBar()."""
    if not hasattr(gui, 'statusBar'):
        return None
    status_bar = gui.statusBar()
    if status_bar is None:
        return None
    btn = getattr(gui, '_loading_cancel_button', None)
    if btn is None:
        btn = QPushButton('Cancel', gui)
        btn.setMaximumWidth(64)
        btn.setMaximumHeight(20)
        btn.setVisible(False)
        status_bar.addPermanentWidget(btn)
        gui._loading_cancel_button = btn
    return btn


def _set_loading_ui_state(gui: Any, loading: bool,
                          message: Optional[str]=None,
                          saved_states: Optional[list[tuple[Any, bool]]]=None,
                          cancel_token: Optional[CancelToken]=None,
                          ) -> list[tuple[Any, bool]]:
    """
    Updates status bar indicator and disables/restores model-mutating widgets
    so the window remains responsive (move/resize/repaint) without allowing
    re-entrant model mutations while a background load is active.
    """
    if loading:
        saved: list[tuple[Any, bool]] = []
        widgets: list[Any] = []
        if hasattr(gui, 'menuBar'):
            mb = gui.menuBar()
            if mb is not None:
                widgets.append(mb)
        for attr in ('toolbar', 'res_dock'):
            widget = getattr(gui, attr, None)
            if widget is not None and hasattr(widget, 'isEnabled') and hasattr(widget, 'setEnabled'):
                widgets.append(widget)
        for widget in widgets:
            was_enabled = bool(widget.isEnabled())
            saved.append((widget, was_enabled))
            if was_enabled:
                widget.setEnabled(False)

        bar = _get_or_create_progress_bar(gui)
        if bar is not None:
            bar.setRange(0, 0)
            bar.setVisible(True)
        btn = _get_or_create_cancel_button(gui) if cancel_token is not None else None
        if btn is not None and cancel_token is not None:
            try:
                btn.clicked.disconnect()
            except (TypeError, RuntimeError):
                pass
            btn.clicked.connect(cancel_token.cancel)
            btn.setEnabled(True)
            btn.setVisible(True)
        if hasattr(gui, 'statusBar') and gui.statusBar() is not None:
            gui.statusBar().showMessage(message or 'Loading...')
        return saved

    if saved_states:
        for widget, was_enabled in saved_states:
            try:
                widget.setEnabled(was_enabled)
            except RuntimeError:  # pragma: no cover - widget deleted during shutdown
                pass
    bar = getattr(gui, '_loading_progress_bar', None)
    if bar is not None:
        try:
            bar.setVisible(False)
        except RuntimeError:  # pragma: no cover
            pass
    btn = getattr(gui, '_loading_cancel_button', None)
    if btn is not None:
        try:
            btn.setVisible(False)
        except RuntimeError:  # pragma: no cover
            pass
    if hasattr(gui, 'statusBar') and gui.statusBar() is not None:
        try:
            gui.statusBar().showMessage('Ready')
        except RuntimeError:  # pragma: no cover
            pass
    return []


def run_in_background(gui: Any,
                      func: Callable[..., T],
                      *args: Any,
                      message: Optional[str]=None,
                      cancel_token: Optional[CancelToken]=None,
                      cancellable: bool=False,
                      allow_offscreen: bool=False,
                      **kwargs: Any) -> T:
    """
    Executes ``func(*args, **kwargs)`` on a background ``QThread`` while
    pumping Qt events on the main thread so the GUI does not freeze.

    If ``cancel_token`` is provided (or ``cancellable=True``, which creates a
    ``CancelToken`` and passes it as ``cancel_token=`` to ``func``), a
    **Cancel** button is shown next to the status-bar progress indicator.
    """
    if cancellable and cancel_token is None:
        cancel_token = CancelToken()
        kwargs = dict(kwargs, cancel_token=cancel_token)

    app = QApplication.instance()
    is_offscreen = (app is not None and hasattr(app, 'platformName')
                    and app.platformName() == 'offscreen')
    if (app is None
            or (is_offscreen and cancel_token is None and not allow_offscreen)
            or QtCore.QThread.currentThread() != app.thread()
            or not isinstance(gui, QtCore.QObject)
            or getattr(gui, '_is_loading', False)
            or not getattr(gui, '_background_loading_enabled', True)):
        return func(*args, **kwargs)

    gui._is_loading = True
    gui._active_cancel_token = cancel_token
    saved_states = _set_loading_ui_state(gui, True, message=message,
                                         cancel_token=cancel_token)
    worker = _BackgroundWorker(func, args, kwargs, parent=gui)
    loop = QtCore.QEventLoop(gui)
    done = [False]

    def _on_finished() -> None:
        done[0] = True
        loop.quit()

    worker.finished.connect(_on_finished, QtCore.Qt.QueuedConnection)
    try:
        worker.start()
        if not done[0]:
            loop.exec_()
        worker.wait()
    finally:
        _set_loading_ui_state(gui, False, saved_states=saved_states)
        gui._active_cancel_token = None
        gui._is_loading = False
        worker.deleteLater()
        if getattr(gui, '_close_after_load', False):
            gui._close_after_load = False
            QtCore.QTimer.singleShot(0, gui.close)

    if worker.exc is not None:
        raise worker.exc
    return worker.result
