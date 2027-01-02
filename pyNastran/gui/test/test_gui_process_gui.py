"""
Subprocess smoke tests for the full ``pyNastran.gui.gui`` (``pynastrangui``)
program across Qt bindings (PyQt5, PyQt6, PySide6).

Unlike ``create_headless_gui()`` (which sets ``is_gui=False`` and never enters
``QApplication.exec()``), these tests launch the real ``gui.py`` entry point in
a child process, wait for the live Qt event loop, exercise the shown
``MainWindow`` (cycling through all result cases, showing/hiding all geometry
objects), and verify clean shutdown via ``close()``.
"""
from __future__ import annotations
import json
import os
import subprocess
import sys
import tempfile
import textwrap
import unittest

import pyNastran

PKG_PATH = pyNastran.__path__[0]
MODEL_PATH = os.path.join(PKG_PATH, '..', 'models', 'sol_101_elements')
STATIC_BDF = os.path.join(MODEL_PATH, 'static_solid_shell_bar.bdf')
STATIC_OP2 = os.path.join(MODEL_PATH, 'static_solid_shell_bar.op2')

SUBPROCESS_TIMEOUT = 120


def _run_gui_subprocess(args: list[str], script: str,
                        tmpdir: str,
                        script_flag: str='--postscript') -> tuple[subprocess.CompletedProcess, str]:
    """
    Runs ``python -m pyNastran.gui.gui`` with an isolated HOME/USERPROFILE
    and a ``--postscript`` / ``--geomscript`` that drives the live Qt event loop and closes.
    """
    script_path = os.path.join(tmpdir, 'smoke_script.py')
    status_path = os.path.join(tmpdir, 'status.json')
    with open(script_path, 'w', encoding='utf-8') as f:
        f.write(script.replace('__STATUS_PATH__', repr(status_path)))

    env = os.environ.copy()
    env['HOME'] = tmpdir
    env['USERPROFILE'] = tmpdir
    env['PYTHONFAULTHANDLER'] = '1'

    cmd = [
        sys.executable, '-m', 'pyNastran.gui.gui',
        *args,
        '--noupdate',
        script_flag, script_path,
    ]
    proc = subprocess.run(
        cmd,
        env=env,
        capture_output=True,
        text=True,
        timeout=SUBPROCESS_TIMEOUT,
        check=False,
    )
    return proc, status_path


class TestGuiProcess(unittest.TestCase):
    """End-to-end subprocess smoke tests for ``pyNastran.gui.gui``."""

    def test_gui_process_load_cycle_show_hide_close(self) -> None:
        """
        Launches the real ``pyNastran.gui.gui`` process with a Nastran BDF+OP2:
         - window is shown and runs inside the real Qt event loop
         - flips through every result case
         - shows all geometry objects, then hides all geometry objects, then restores
         - closes cleanly with exit code 0 and no unhandled exceptions
        """
        postscript = textwrap.dedent("""\
            import json
            import sys
            import traceback
            from copy import deepcopy
            from qtpy.QtCore import QTimer
            from qtpy.QtWidgets import QApplication
            from pyNastran.gui.qt_version import qt_version

            _status_path = __STATUS_PATH__
            _errors = []
            _orig_excepthook = sys.excepthook

            def _excepthook(etype, value, tb):
                _errors.append(''.join(traceback.format_exception(etype, value, tb)))
                _orig_excepthook(etype, value, tb)

            sys.excepthook = _excepthook

            def _run_smoke():
                app = QApplication.instance()
                try:
                    assert self.isVisible(), 'MainWindow should be visible'
                    ncases = len(self.case_keys)
                    assert ncases > 1, f'expected multiple result cases, got {ncases}'

                    # 1. Flip through all result cases
                    for _ in range(ncases):
                        self.on_cycle_results(show_msg=False)
                        app.processEvents()
                    self.vtk_interactor.Render()
                    app.processEvents()

                    # 2. Show all objects, then hide all objects, then restore
                    geom_names = [
                        name for name in self.geometry_properties
                        if name in self.geometry_actors
                    ]
                    assert len(geom_names) > 1, f'expected >1 geometry objects, got {geom_names}'
                    orig_vis = {
                        name: bool(self.geometry_properties[name].is_visible)
                        for name in geom_names
                    }

                    # Show all
                    show_data = {
                        name: deepcopy(self.geometry_properties[name])
                        for name in geom_names
                    }
                    for prop in show_data.values():
                        prop.is_visible = True
                    self.edit_geometry_properties_obj.on_update_geometry_properties(
                        show_data, write_log=False)
                    app.processEvents()
                    for name in geom_names:
                        assert bool(self.geometry_actors[name].GetVisibility()), (
                            f'actor {name!r} should be visible after show-all'
                        )

                    # Hide all
                    hide_data = {
                        name: deepcopy(self.geometry_properties[name])
                        for name in geom_names
                    }
                    for prop in hide_data.values():
                        prop.is_visible = False
                    self.edit_geometry_properties_obj.on_update_geometry_properties(
                        hide_data, write_log=False)
                    app.processEvents()
                    for name in geom_names:
                        assert not bool(self.geometry_actors[name].GetVisibility()), (
                            f'actor {name!r} should be hidden after hide-all'
                        )

                    # Restore original visibility
                    restore_data = {
                        name: deepcopy(self.geometry_properties[name])
                        for name in geom_names
                    }
                    for name, prop in restore_data.items():
                        prop.is_visible = orig_vis[name]
                    self.edit_geometry_properties_obj.on_update_geometry_properties(
                        restore_data, write_log=False)
                    app.processEvents()

                    status = {
                        'ok': len(_errors) == 0,
                        'qt_version': qt_version,
                        'ncases': ncases,
                        'nobjects': len(geom_names),
                        'errors': _errors,
                    }
                    with open(_status_path, 'w', encoding='utf-8') as f:
                        json.dump(status, f)
                except Exception:
                    _errors.append(traceback.format_exc())
                    with open(_status_path, 'w', encoding='utf-8') as f:
                        json.dump({'ok': False, 'errors': _errors}, f)
                finally:
                    self.close()

            QTimer.singleShot(0, _run_smoke)
        """)

        with tempfile.TemporaryDirectory() as tmpdir:
            proc, status_path = _run_gui_subprocess(
                [STATIC_BDF, STATIC_OP2], postscript, tmpdir)

            diag = (
                f'returncode={proc.returncode}\n'
                f'--- stdout ---\n{proc.stdout}\n'
                f'--- stderr ---\n{proc.stderr}'
            )
            self.assertEqual(proc.returncode, 0, diag)
            self.assertTrue(os.path.exists(status_path), f'status.json not written\n{diag}')
            with open(status_path, 'r', encoding='utf-8') as f:
                status = json.load(f)
            self.assertTrue(status.get('ok'), f'status={status}\n{diag}')
            self.assertGreater(status['ncases'], 1)
            self.assertGreater(status['nobjects'], 1)

            # Settings file should have been written to the isolated temp HOME on close
            self.assertTrue(
                os.path.exists(os.path.join(tmpdir, 'pyNastranGUI.json')),
                f'expected pyNastranGUI.json in temp HOME\n{diag}',
            )

    def test_gui_process_empty_startup_and_close(self) -> None:
        """
        Launches ``pyNastran.gui.gui`` with no model loaded, verifies the
        window opens in the Qt event loop, and closes cleanly.
        """
        postscript = textwrap.dedent("""\
            import json
            import traceback
            from qtpy.QtCore import QTimer
            from pyNastran.gui.qt_version import qt_version

            _status_path = __STATUS_PATH__

            def _close():
                try:
                    assert self.isVisible(), 'MainWindow should be visible'
                    with open(_status_path, 'w', encoding='utf-8') as f:
                        json.dump({'ok': True, 'qt_version': qt_version}, f)
                except Exception:
                    with open(_status_path, 'w', encoding='utf-8') as f:
                        json.dump({'ok': False, 'error': traceback.format_exc()}, f)
                finally:
                    self.close()

            QTimer.singleShot(0, _close)
        """)

        with tempfile.TemporaryDirectory() as tmpdir:
            proc, status_path = _run_gui_subprocess(
                [], postscript, tmpdir, script_flag='--geomscript')
            diag = (
                f'returncode={proc.returncode}\n'
                f'--- stdout ---\n{proc.stdout}\n'
                f'--- stderr ---\n{proc.stderr}'
            )
            self.assertEqual(proc.returncode, 0, diag)
            self.assertTrue(os.path.exists(status_path), f'status.json not written\n{diag}')
            with open(status_path, 'r', encoding='utf-8') as f:
                status = json.load(f)
            self.assertTrue(status.get('ok'), f'status={status}\n{diag}')


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
