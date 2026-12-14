"""
Runs Nastran from the GUI and loads the results when the job finishes.

defines:
 - build_nastran_command(executable, bdf_filename, args)
 - get_nastran_output_filenames(bdf_filename)
 - find_f06_fatal_messages(f06_filename)
 - RunNastranWindow

+---------------------------------------------------+
| Input Deck:  [C:/models/wing.bdf        ] [...]   |
| Executable:  [C:/.../nastran.exe        ] [...]   |
| Arguments:   [scr=yes old=no bat=no      ]        |
| [x] Load results when finished                    |
| [x] Reload the geometry                           |
| +-----------------------------------------------+ |
| | (Nastran console output)                      | |
| +-----------------------------------------------+ |
|  Running... 1:23          [Run] [Stop] [Close]    |
+---------------------------------------------------+

Notes
-----
- The job runs in the deck's folder, so the outputs (deck.op2, deck.f06,
  ...) are written next to the deck.
- The launcher must wait for the solver (e.g., ``bat=no`` for NX Nastran on
  Windows); otherwise the job "finishes" immediately and there's no new OP2.
- An OP2 that's older than the run (e.g., from a previous run) is never
  loaded.
- The deck needs ``PARAM,POST,-1`` (or -2) to write an OP2.
"""
from __future__ import annotations
import os
import shlex
import shutil
import time
from typing import Optional, TYPE_CHECKING

from qtpy.QtCore import QProcess, QTimer
from qtpy.QtGui import QTextCursor
from qtpy.QtWidgets import (
    QDialog, QLineEdit, QPushButton, QLabel, QCheckBox, QTextEdit,
    QGridLayout, QHBoxLayout, QVBoxLayout, QFileDialog)

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow

#: the output file extensions of a Nastran job
NASTRAN_OUTPUT_EXTENSIONS = ('op2', 'f06', 'f04', 'log')
#: the deck extensions offered by the Browse button
DECK_WILDCARD = 'Nastran Deck (*.bdf *.dat *.nas *.blk);;All Files (*)'


def build_nastran_command(executable: str, bdf_filename: str,
                          args: str='') -> list[str]:
    """
    Builds the Nastran command line

    Parameters
    ----------
    executable : str
        the Nastran executable (e.g., nastran.exe)
    bdf_filename : str
        the input deck; only the base name is used, as the job runs in
        the deck's folder
    args : str; default=''
        the keywords (e.g., 'scr=yes old=no bat=no mem=8gb')

    Returns
    -------
    command : list[str]
        [executable, deck, *args]
    """
    if not executable.strip():
        raise ValueError('the Nastran executable is not set')
    posix = os.name != 'nt'  # don't eat the Windows path backslashes
    arg_list = shlex.split(args, posix=posix) if args.strip() else []
    return [executable.strip(), os.path.basename(bdf_filename)] + arg_list


def get_nastran_output_filenames(bdf_filename: str) -> dict[str, str]:
    """
    Gets the output filenames of a job run in the deck's folder

    Returns
    -------
    filenames : dict[str, str]
        {'op2': 'C:/models/wing.op2', 'f06': ..., 'f04': ..., 'log': ...}
    """
    base = os.path.splitext(os.path.abspath(bdf_filename))[0]
    return {ext: f'{base}.{ext}' for ext in NASTRAN_OUTPUT_EXTENSIONS}


def find_f06_fatal_messages(f06_filename: str, nlines_after: int=3) -> list[str]:
    """
    Finds the FATAL messages in an f06 (or log) file

    Parameters
    ----------
    f06_filename : str
        the f06/log file; a missing file has no messages
    nlines_after : int; default=3
        the lines after the FATAL line to include (the explanation)

    Returns
    -------
    messages : list[str]
        one message per FATAL line (with the following lines)
    """
    if not os.path.exists(f06_filename):
        return []
    with open(f06_filename, 'r', errors='replace') as f06_file:
        lines = f06_file.readlines()
    messages = []
    for i, line in enumerate(lines):
        if 'FATAL' in line.upper():
            block = [linei.rstrip() for linei in lines[i:i + 1 + nlines_after]]
            messages.append('\n'.join(blocki for blocki in block if blocki.strip()))
    return messages


def is_new_file(filename: str, time0: float) -> bool:
    """does the file exist and was it written after time0 (with 1 s of slop)?"""
    return os.path.exists(filename) and os.path.getmtime(filename) >= time0 - 1.0


class RunNastranWindow(QDialog):
    """the Run Nastran dialog (non-modal, so the GUI is usable during the run)"""
    def __init__(self, gui: MainWindow):
        super().__init__(gui)
        self.gui = gui
        self.setWindowTitle('Run Nastran')
        self.process: Optional[QProcess] = None
        self._time0 = 0.0
        self._bdf_filename = ''
        #: the result of the last run: 'loaded', 'no_op2', 'fatal', 'failed', 'stopped'
        self.status = ''

        nastran_settings = gui.settings.nastran_settings
        executable = nastran_settings.executable or shutil.which('nastran') or ''
        self.bdf_edit = QLineEdit(self)
        self.bdf_button = QPushButton('...', self)
        self.executable_edit = QLineEdit(executable, self)
        self.executable_button = QPushButton('...', self)
        self.args_edit = QLineEdit(nastran_settings.run_args, self)
        self.args_edit.setToolTip('the Nastran keywords; the launcher must wait '
                                  'for the job (e.g., bat=no for NX on Windows)')
        self.load_checkbox = QCheckBox('Load results when finished', self)
        self.load_checkbox.setChecked(True)
        self.reload_geometry_checkbox = QCheckBox('Reload the geometry', self)
        self.reload_geometry_checkbox.setChecked(True)
        self.reload_geometry_checkbox.setToolTip('the deck may have changed since it was loaded')

        self.output_edit = QTextEdit(self)
        self.output_edit.setReadOnly(True)
        self.status_label = QLabel('', self)
        self.run_button = QPushButton('Run', self)
        self.stop_button = QPushButton('Stop', self)
        self.stop_button.setEnabled(False)
        self.close_button = QPushButton('Close', self)
        self.timer = QTimer(self)
        self.timer.setInterval(1000)

        grid = QGridLayout()
        grid.addWidget(QLabel('Input Deck:', self), 0, 0)
        grid.addWidget(self.bdf_edit, 0, 1)
        grid.addWidget(self.bdf_button, 0, 2)
        grid.addWidget(QLabel('Executable:', self), 1, 0)
        grid.addWidget(self.executable_edit, 1, 1)
        grid.addWidget(self.executable_button, 1, 2)
        grid.addWidget(QLabel('Arguments:', self), 2, 0)
        grid.addWidget(self.args_edit, 2, 1, 1, 2)
        buttons = QHBoxLayout()
        buttons.addWidget(self.status_label, stretch=1)
        buttons.addWidget(self.run_button)
        buttons.addWidget(self.stop_button)
        buttons.addWidget(self.close_button)
        vbox = QVBoxLayout(self)
        vbox.addLayout(grid)
        vbox.addWidget(self.load_checkbox)
        vbox.addWidget(self.reload_geometry_checkbox)
        vbox.addWidget(self.output_edit, stretch=1)
        vbox.addLayout(buttons)
        self.resize(650, 450)

        self.bdf_button.clicked.connect(self.on_browse_bdf)
        self.executable_button.clicked.connect(self.on_browse_executable)
        self.run_button.clicked.connect(self.on_run)
        self.stop_button.clicked.connect(self.on_stop)
        self.close_button.clicked.connect(self.close)
        self.timer.timeout.connect(self.on_timer)

    def set_bdf_filename(self, bdf_filename: str) -> None:
        self.bdf_edit.setText(bdf_filename)

    # ------------------------------------------------------------------
    # browse
    def on_browse_bdf(self) -> None:
        bdf_filename, unused_wildcard = QFileDialog.getOpenFileName(
            self, 'Select the Nastran Deck', self.bdf_edit.text(), DECK_WILDCARD)
        if bdf_filename:
            self.bdf_edit.setText(bdf_filename)

    def on_browse_executable(self) -> None:
        executable, unused_wildcard = QFileDialog.getOpenFileName(
            self, 'Select the Nastran Executable', self.executable_edit.text())
        if executable:
            self.executable_edit.setText(executable)

    # ------------------------------------------------------------------
    # run
    def is_running(self) -> bool:
        return self.process is not None and self.process.state() != QProcess.NotRunning

    def on_run(self) -> bool:
        """runs the job with the dialog's values; returns True if it started"""
        bdf_filename = self.bdf_edit.text().strip()
        executable = self.executable_edit.text().strip()
        args = self.args_edit.text()
        if not os.path.isfile(bdf_filename):
            self.gui.log_error(f'the input deck {bdf_filename!r} does not exist')
            return False
        try:
            command = build_nastran_command(executable, bdf_filename, args)
        except ValueError as error:
            self.gui.log_error(str(error))
            return False

        nastran_settings = self.gui.settings.nastran_settings
        nastran_settings.executable = executable
        nastran_settings.run_args = args
        return self.run(bdf_filename, command)

    def run(self, bdf_filename: str, command: list[str]) -> bool:
        """
        Starts a job

        Parameters
        ----------
        bdf_filename : str
            the deck; the job runs in its folder and its outputs are loaded
        command : list[str]
            the command line (see ``build_nastran_command``)

        Returns
        -------
        is_started : bool
            False if a job is already running
        """
        if self.is_running():
            self.gui.log_error('a Nastran job is already running')
            return False
        self._bdf_filename = os.path.abspath(bdf_filename)
        self.status = ''
        self.output_edit.clear()
        self._append(' '.join(command) + '\n')

        process = QProcess(self)
        process.setWorkingDirectory(os.path.dirname(self._bdf_filename))
        process.setProcessChannelMode(QProcess.MergedChannels)
        process.readyReadStandardOutput.connect(self.on_output)
        process.finished.connect(self.on_finished)
        process.errorOccurred.connect(self.on_error)
        self.process = process

        self._time0 = time.time()
        self._set_running(True)
        self.gui.log_info(f'running Nastran: {" ".join(command)}')
        process.start(command[0], command[1:])
        return True

    def on_stop(self) -> None:
        """kills the job"""
        if self.is_running():
            self.status = 'stopped'
            self.process.kill()
            self.gui.log_warning('the Nastran job was stopped')

    def on_output(self) -> None:
        data = bytes(self.process.readAllStandardOutput())
        self._append(data.decode('utf-8', errors='replace'))

    def on_error(self, error) -> None:
        """the process couldn't start (e.g., a bad executable)"""
        if error == QProcess.FailedToStart:
            self.status = 'failed'
            self.gui.log_error(f'cannot start {self.executable_edit.text()!r}: '
                               f'{self.process.errorString()}')
            self._set_running(False)

    def on_timer(self) -> None:
        self.status_label.setText(f'Running... {_time_str(time.time() - self._time0)}')

    def on_finished(self, exit_code: int, unused_exit_status=None) -> None:
        """checks the outputs and loads the results"""
        self._set_running(False)
        gui = self.gui
        dt = time.time() - self._time0
        self.status_label.setText(f'Finished in {_time_str(dt)} (exit code {exit_code})')
        if self.status == 'stopped':
            return

        filenames = get_nastran_output_filenames(self._bdf_filename)
        fatal_messages = []
        for ext in ('f06', 'log'):
            if is_new_file(filenames[ext], self._time0):
                fatal_messages += find_f06_fatal_messages(filenames[ext])
        if fatal_messages:
            self.status = 'fatal'
            msg = '\n\n'.join(fatal_messages)
            self._append(f'\n*** FATAL messages ***\n{msg}\n')
            gui.log_error(f'the Nastran job failed:\n{msg}')
            return

        op2_filename = filenames['op2']
        if not is_new_file(op2_filename, self._time0):
            self.status = 'no_op2'
            gui.log_error(f'no new OP2 was written ({op2_filename!r}); does the deck have '
                          'PARAM,POST,-1, and does the launcher wait for the job (bat=no)?')
            return

        self.status = 'finished'
        gui.log_info(f'the Nastran job finished in {_time_str(dt)}')
        if self.load_checkbox.isChecked():
            self.load_results(op2_filename)

    def load_results(self, op2_filename: str) -> None:
        """loads the geometry (optionally) and the OP2"""
        gui = self.gui
        is_loaded = (gui.infile_name is not None and isinstance(gui.infile_name, str) and
                     os.path.abspath(gui.infile_name) == self._bdf_filename)
        if self.reload_geometry_checkbox.isChecked() or not is_loaded:
            is_failed = gui.on_load_geometry(self._bdf_filename, geometry_format='nastran')
            if is_failed:
                self.status = 'failed'
                return
        gui.on_load_results(op2_filename)
        self.status = 'loaded'

    # ------------------------------------------------------------------
    def _set_running(self, is_running: bool) -> None:
        self.run_button.setEnabled(not is_running)
        self.stop_button.setEnabled(is_running)
        if is_running:
            self.status_label.setText('Running... 0:00')
            self.timer.start()
        else:
            self.timer.stop()

    def _append(self, text: str) -> None:
        cursor = self.output_edit.textCursor()
        cursor.movePosition(QTextCursor.End)
        cursor.insertText(text)
        self.output_edit.setTextCursor(cursor)
        self.output_edit.ensureCursorVisible()


def _time_str(dt: float) -> str:
    """83.2 -> '1:23'"""
    minutes, seconds = divmod(int(dt), 60)
    return f'{minutes:d}:{seconds:02d}'
