"""Unit tests for non-blocking background loading in pyNastranGUI."""
import os
import time
import unittest
from pathlib import Path
try:
    import scipy
    IS_SCIPY = True
except ModuleNotFoundError:  # pragma: no cover
    IS_SCIPY = False

from qtpy import QtCore
from qtpy.QtWidgets import QApplication, QMainWindow

import pyNastran
from pyNastran.gui.utils.qt.background_worker import run_in_background

PKG_PATH = Path(pyNastran.__path__[0])
MODEL_PATH = PKG_PATH / '..' / 'models'


def _get_app() -> QApplication:
    app = QApplication.instance()
    if app is None:
        app = QApplication([])
    return app


class _DummyGui:
    """Non-QObject GUI mock (exercises synchronous fallback)."""
    pass


class TestBackgroundWorker(unittest.TestCase):
    """Tests for ``run_in_background`` and thread-safe GUI loading."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.app = _get_app()

    def test_synchronous_fallback_for_non_qobject(self) -> None:
        dummy = _DummyGui()
        out = run_in_background(dummy, lambda a, b: a + b, 2, 3)
        self.assertEqual(out, 5)

    def test_runs_on_worker_thread_and_keeps_event_loop_responsive(self) -> None:
        win = QMainWindow()
        win.statusBar().showMessage('Ready')
        main_thread = self.app.thread()
        worker_threads: list[QtCore.QThread] = []
        timer_ticks = [0]

        timer = QtCore.QTimer(win)
        timer.setInterval(15)
        timer.timeout.connect(lambda: timer_ticks.__setitem__(0, timer_ticks[0] + 1))
        timer.start()

        def slow_io(val: int) -> int:
            worker_threads.append(QtCore.QThread.currentThread())
            time.sleep(0.15)
            return val * 2

        try:
            result = run_in_background(win, slow_io, 21, message='Loading test...',
                                       allow_offscreen=True)
        finally:
            timer.stop()
            win.close()

        self.assertEqual(result, 42)
        self.assertEqual(len(worker_threads), 1)
        self.assertNotEqual(worker_threads[0], main_thread)
        # Main Qt event loop must have ticked while slow_io was running
        self.assertGreaterEqual(timer_ticks[0], 2)
        self.assertFalse(getattr(win, '_is_loading', False))
        self.assertFalse(win._loading_progress_bar.isVisible())
        self.assertEqual(win.statusBar().currentMessage(), 'Ready')

    def test_exception_propagates_and_restores_ui_state(self) -> None:
        win = QMainWindow()
        win.statusBar().showMessage('Ready')
        mb = win.menuBar()
        self.assertTrue(mb.isEnabled())

        def failing_io() -> None:
            time.sleep(0.03)
            raise ValueError('bad file format')

        try:
            with self.assertRaisesRegex(ValueError, 'bad file format'):
                run_in_background(win, failing_io, message='Loading bad file...',
                                  allow_offscreen=True)
            self.assertFalse(getattr(win, '_is_loading', False))
            self.assertTrue(mb.isEnabled())
            self.assertFalse(win._loading_progress_bar.isVisible())
            self.assertEqual(win.statusBar().currentMessage(), 'Ready')
        finally:
            win.close()

    @unittest.skipUnless(IS_SCIPY, 'requires scipy')
    def test_main_window_logging_reentrancy_close_and_real_load(self) -> None:
        from pyNastran.gui.arg_handling import get_inputs
        from pyNastran.gui.main_window import MainWindow

        bdf_filename = str(MODEL_PATH / 'solid_bending' / 'solid_bending.bdf')
        op2_filename = str(MODEL_PATH / 'solid_bending' / 'solid_bending.op2')
        if not (os.path.exists(bdf_filename) and os.path.exists(op2_filename)):
            self.skipTest('solid_bending test model not found')

        inputs = get_inputs(argv=['pyNastranGUI', '--test'])
        inputs['log'] = None
        inputs['quit_on_close'] = False
        gui = MainWindow(inputs, show_gui=False)
        try:
            # 1. Thread-safe logging from a worker thread (both performance_mode True & False)
            gui.performance_mode = True
            gui.run_in_background(
                lambda: gui.log_info('buffered worker log'),
                message='Testing buffered log...',
                allow_offscreen=True,
            )
            gui.performance_mode = False

            gui.run_in_background(
                lambda: gui.log_info('direct worker log'),
                message='Testing marshaled log...',
                allow_offscreen=True,
            )
            self.app.processEvents()
            if gui.html_logging and gui.log_widget is not None:
                text = gui.log_widget.toPlainText()
                self.assertIn('buffered worker log', text)
                self.assertIn('direct worker log', text)

            # 2. Re-entrancy guard while _is_loading is True
            reentrant_results: list[bool] = []
            def _try_reentrant() -> None:
                reentrant_results.append(
                    gui.on_load_geometry(bdf_filename, geometry_format='nastran'))
                gui.on_load_results(op2_filename)
                gui.on_reload()

            QtCore.QTimer.singleShot(20, _try_reentrant)
            gui.run_in_background(time.sleep, 0.12, message='Testing reentrancy...',
                                  allow_offscreen=True)
            self.assertEqual(reentrant_results, [True])

            # 3. closeEvent defers cleanly while _is_loading is True
            close_ignored = [False]
            class _FakeCloseEvent:
                def ignore(self) -> None:
                    close_ignored[0] = True

            def _try_close() -> None:
                gui.closeEvent(_FakeCloseEvent())
                # Clear flag so we don't actually close the window before step 4
                self.assertTrue(gui._close_after_load)
                gui._close_after_load = False

            QtCore.QTimer.singleShot(20, _try_close)
            gui.run_in_background(time.sleep, 0.12, message='Testing deferred close...',
                                  allow_offscreen=True)
            self.assertTrue(close_ignored[0])

            # 4. Real end-to-end geometry + results load (nastran)
            is_failed = gui.on_load_geometry(bdf_filename, geometry_format='nastran')
            self.assertFalse(is_failed)
            self.assertGreater(gui.nnodes, 0)
            self.assertGreater(gui.nelements, 0)

            gui.on_load_results(op2_filename)
            self.assertGreater(len(gui.result_cases), 1)
            self.assertFalse(gui._is_loading)

            # 5. Real end-to-end geometry + results load (nastranv)
            is_failed = gui.on_load_geometry(bdf_filename, geometry_format='nastranv')
            self.assertFalse(is_failed)
            self.assertGreater(gui.nnodes, 0)
            gui.on_load_results(op2_filename)
            self.assertGreater(len(gui.result_cases), 1)
            self.assertFalse(gui._is_loading)
        finally:
            gui.close()


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
