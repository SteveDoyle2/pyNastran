"""
tests that every menu/toolbar action can be used with no model loaded
"""
import sys
import traceback
import unittest
from types import TracebackType

from qtpy.QtCore import QTimer
from qtpy.QtWidgets import QApplication, QDialog

from pyNastran.gui.headless import create_headless_gui

#: actions that leave the test (quit, open a web browser)
SKIP_ACTIONS = {'exit', 'website', 'docs', 'report_issue', 'discussion_forum'}


class TestMenusNoModel(unittest.TestCase):
    def test_menus_no_model_gui(self):
        """
        Tests every action (menus, toolbar, hidden shortcuts) with no model loaded (exact)

         - no action raises (exceptions in Qt slots are caught by sys.excepthook);
           checkable actions are toggled on and back off
         - dialogs (modal or not, including file dialogs) are closed by a
           timer, so exec() calls return

        Notes
        -----
        The offscreen platform has no active modal widget
        (QApplication.activeModalWidget() is None), so every visible
        top-level QDialog is rejected instead.
        """
        gui = create_headless_gui(400, 300, default_settings=True)
        app = QApplication.instance()
        errors: list[str] = []

        def excepthook(etype: type[BaseException], value: BaseException,
                       tb: TracebackType) -> None:
            errors.append(''.join(traceback.format_exception(etype, value, tb)))

        def close_dialogs() -> None:
            for widget in app.topLevelWidgets():
                if isinstance(widget, QDialog) and widget.isVisible():
                    widget.reject()

        timer = QTimer()
        timer.timeout.connect(close_dialogs)
        timer.start(50)
        excepthook_old = sys.excepthook
        sys.excepthook = excepthook
        failed: dict[str, list[str]] = {}
        try:
            for name in sorted(gui.actions):
                if name in SKIP_ACTIONS:
                    continue
                nerrors = len(errors)
                action = gui.actions[name]
                try:
                    action.trigger()
                    if action.isCheckable():
                        action.trigger()
                    app.processEvents()
                except Exception:  # noqa: BLE001 - collect every action's failure
                    errors.append(traceback.format_exc())
                if len(errors) > nerrors:
                    failed[name] = errors[nerrors:]
                close_dialogs()
        finally:
            sys.excepthook = excepthook_old
            timer.stop()
        msg = '\n'.join(f'{name}:\n' + '\n'.join(tbs) for name, tbs in failed.items())
        self.assertEqual(list(failed), [], msg=msg)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
