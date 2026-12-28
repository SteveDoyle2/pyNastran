"""
Runs ``test_bdf`` (read/write/cross-reference/check a deck) from the GUI.

defines:
 - TestBdfOptions
 - build_test_bdf_command(bdf_filename, options)
 - get_test_bdf_environment()
 - summarize_test_bdf_output(output, exit_code)
 - RunTestBdfWindow
 - RunTestBdfPlugin: Tools -> Test BDF...

+-------------------------------------------------------------+
| Input Deck:  [C:/models/wing.bdf                    ] [...] |
| +- Read ----------------+ +- Cross-Reference & Checks ----+ |
| | Version [nx v]        | | Cross-reference [on v]        | |
| | Encoding [     ]      | | Max errors [100]              | |
| | [ ] Punch [ ] Lax     | | [x] Card checks               | |
| | [ ] Duplicates  ...   | | [ ] Unique element ids        | |
| | Skip/Remove cards     | +-------------------------------+ |
| +-----------------------+ +- Write -----------------------+ |
| +- Extras --------------+ | Field format [small v]        | |
| | [ ] Skip all extras   | | [x] Sort cards [ ] HDF5 ...   | |
| | [x] Sum loads ...     | +-------------------------------+ |
| +-----------------------+                                   |
| +- Developer -----------------------------------------------+ |
| | [ ] Stop after first read/write  [ ] Quiet  [ ] Profile  | |
| | Crash on cards [          ]                              | |
| +----------------------------------------------------------+ |
| Extra Args:  [                                          ]   |
| +---------------------------------------------------------+ |
| | (test_bdf output)                                       | |
| +---------------------------------------------------------+ |
|  Passed: 0 errors, 3 warnings        [Run] [Stop] [Close]   |
+-------------------------------------------------------------+

Notes
-----
- test_bdf runs in a separate python process (``python -m
  pyNastran.bdf.test.test_bdf``), so a crash or a long deck doesn't freeze
  the GUI, and the deck on disk is checked, not the loaded model.
- The job runs in the deck's folder; test_bdf writes
  ``<deck>.test_bdf.<ext>`` (plus the dump/dict/HDF5/OBJ/profile files that
  are turned on) next to the deck.
- test_bdf exits with 0 when some problems are only logged (e.g., up to
  ``--nerrors`` cross-reference errors), so the ``ERROR:`` log lines are
  counted too; any ``ERROR:`` line is a failure.
- ``--csv`` isn't exposed; test_bdf asserts it's off.
"""
from __future__ import annotations
import os
import re
import shlex
import subprocess
import sys
import time
from dataclasses import asdict, dataclass, fields
from typing import Any, Optional, TYPE_CHECKING

from qtpy.QtCore import QProcess, QProcessEnvironment, QTimer
from qtpy.QtGui import QTextCursor
from qtpy.QtWidgets import (
    QDialog, QLineEdit, QPushButton, QLabel, QCheckBox, QTextEdit, QComboBox, QSpinBox,
    QGroupBox, QGridLayout, QHBoxLayout, QVBoxLayout, QFileDialog)

import pyNastran
from pyNastran.gui.plugins.module import Module
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow

#: the --<version> flags of test_bdf
VERSIONS = ('msc', 'nx', 'optistruct', 'mystran', 'zaero')
#: the field formats of the written deck: small=8, large=16 single, double=16 double
FIELD_FORMATS = ('small', 'large', 'double')
#: the cross-reference modes (combo box) -> (xref, safe_xref)
XREF_MODES = {'on': (True, False), 'safe': (True, True), 'off': (False, False)}
#: decks the dialog fills in from the loaded model
DECK_EXTENSIONS = ('.bdf', '.dat', '.nas', '.blk', '.pch', '.inc')
#: the deck extensions offered by the Browse button
DECK_WILDCARD = 'Nastran Deck (*.bdf *.dat *.nas *.blk *.pch *.inc);;All Files (*)'
#: the module test_bdf is run from
TEST_BDF_MODULE = 'pyNastran.bdf.test.test_bdf'

# cpylog lines: 'ERROR:   bdf.py:123   message'
_ERROR_REGEX = re.compile(r'^\s*ERROR:')
_WARNING_REGEX = re.compile(r'^\s*WARNING:')
# the last line of a traceback: 'pyNastran.bdf.errors.CrossReferenceError: ...'
_EXCEPTION_REGEX = re.compile(r'^[A-Za-z_][\w.]*(Error|Exception|Interrupt|Exit)\b.*')


@dataclass
class TestBdfOptions:
    """
    the test_bdf options shown in the dialog (saved between GUI sessions)

    Each attribute is one test_bdf flag; most are in the positive sense
    (e.g., ``sort_cards=False`` -> ``--nosort``).

    Attributes
    ----------
    Read
        version : str; default='msc'
            the Nastran flavor (see ``VERSIONS``) -> ``--<version>``
        encoding : str; default='' -> test_bdf's default (the system encoding)
            ``--encoding``
        punch : bool; default=False
            the deck is bulk data only (``--punch``)
        lax : bool; default=False
            use the lax card parser (``--lax``)
        duplicate : bool; default=False
            a later duplicate card overwrites the earlier one (``--duplicate``)
        allow_tabs : bool; default=True
            False -> ``--notabs``
        comments : bool; default=True
            False -> ``--nocomments`` (removes the comments)
        ifile : bool; default=False
            track the INCLUDE file of each card; better messages (``--ifile``)
        skip_cards / remove_cards : str; default=''
            cards to not read / to remove (e.g., 'DMIG,DMI')
    Cross-reference & checks
        xref : bool; default=True
            False -> ``--xref`` (disables cross-referencing)
        safe_xref : bool; default=False
            safe cross-referencing (``--safe``); requires xref
        nerrors : int; default=100
            cross-reference errors allowed (``--nerrors``)
        check : bool; default=True
            run the card checks; False -> ``--check`` (disables them)
        unique_eids : bool; default=False
            no shared ids among elements, rigids, and masses (``--no_similar_eid``)
    Extras
        skip_all : bool; default=False
            skip all of the extras below (``--skip_all``)
        run_loads / run_mass / run_aero / run_skin / run_mcid / run_eid_checks : bool; default=True
            False -> ``--skip_loads`` / ``--skip_mass`` / ``--skip_aero`` /
            ``--skip_skin`` / ``--skip_mcid`` / ``--skip_eid_checks``
        mass_breakdown : bool; default=False
            run a mass breakdown (``--breakdown``)
    Write
        field_format : str; default='small'
            'small' (8), 'large' (``--large``), 'double' (``--double``)
        sort_cards : bool; default=True
            False -> ``--nosort``
        dumplines / dictsort : bool; default=False
            write pyNastran_dump.bdf / pyNastran_dict.bdf
        hdf5 / obj / pickle : bool; default=False
            test the HDF5 / OBJ / pickle writers
    Developer
        stop : bool; default=False
            stop after the first read/write (``--stop``); requires check
        quiet : bool; default=False
            fewer log messages (``--quiet``)
        profile : bool; default=False
            profile the run; writes bdf.profile (``--profile``)
        crash_cards : str; default=''
            crash on these cards (e.g., 'CGEN,EGRID')
        extra_args : str; default=''
            more test_bdf arguments, added last
    """
    __test__ = False  # not a unittest/pytest class

    # read
    version: str = 'msc'
    encoding: str = ''
    punch: bool = False
    lax: bool = False
    duplicate: bool = False
    allow_tabs: bool = True
    comments: bool = True
    ifile: bool = False
    skip_cards: str = ''
    remove_cards: str = ''
    # cross-reference & checks
    xref: bool = True
    safe_xref: bool = False
    nerrors: int = 100
    check: bool = True
    unique_eids: bool = False
    # extras
    skip_all: bool = False
    run_loads: bool = True
    run_mass: bool = True
    run_aero: bool = True
    run_skin: bool = True
    run_mcid: bool = True
    run_eid_checks: bool = True
    mass_breakdown: bool = False
    # write
    field_format: str = 'small'
    sort_cards: bool = True
    dumplines: bool = False
    dictsort: bool = False
    hdf5: bool = False
    obj: bool = False
    pickle: bool = False
    # developer
    stop: bool = False
    quiet: bool = False
    profile: bool = False
    crash_cards: str = ''
    extra_args: str = ''

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> TestBdfOptions:
        """
        the saved options (lenient)

        Unknown keys are ignored; a value of the wrong type or an unknown
        version/field format uses the default.
        """
        options = cls()
        defaults = asdict(options)
        for field in fields(cls):
            value = data.get(field.name, defaults[field.name])
            if type(value) is type(defaults[field.name]):
                setattr(options, field.name, value)
        if options.version not in VERSIONS:
            options.version = defaults['version']
        if options.field_format not in FIELD_FORMATS:
            options.field_format = defaults['field_format']
        return options

    def to_dict(self) -> dict[str, Any]:
        """JSON-friendly options"""
        return asdict(self)

    def update(self, values: dict[str, Any]) -> None:
        """
        Sets options (strict; for scripts)

        Parameters
        ----------
        values : dict[str, Any]
            option name -> value

        Raises
        ------
        ValueError
            an unknown option or a value of the wrong type
        """
        defaults = asdict(self)
        for name, value in values.items():
            if name not in defaults:
                raise ValueError(f'{name!r} is not a test_bdf option; '
                                 f'allowed={sorted(defaults)}')
            if type(value) is not type(defaults[name]):
                raise ValueError(f'{name}={value!r} must be a {type(defaults[name]).__name__}')
            setattr(self, name, value)


def _cards_arg(cards: str) -> str:
    """' dmig, DMI  rbe2' -> 'DMIG,DMI,RBE2' ('' if no cards)"""
    return ','.join(card.upper() for card in re.split(r'[,\s]+', cards) if card)


def build_test_bdf_command(bdf_filename: str,
                           options: Optional[TestBdfOptions]=None,
                           python: str='') -> list[str]:
    """
    Builds the test_bdf command line

    Parameters
    ----------
    bdf_filename : str
        the deck (made absolute)
    options : TestBdfOptions; default=None -> TestBdfOptions()
        the test_bdf flags
    python : str; default='' -> sys.executable
        the python that runs test_bdf

    Returns
    -------
    command : list[str]
        [python, '-m', 'pyNastran.bdf.test.test_bdf', deck, *flags]

    Raises
    ------
    ValueError
        an unknown version/field format, a negative nerrors, safe_xref
        without xref, or stop without check (test_bdf rejects both pairs)

    Notes
    -----
    test_bdf's ``--xref`` and ``--check`` flags *disable* cross-referencing
    and the card checks, so they're added when the option is False.  With
    ``skip_all``, the individual skip flags and ``--breakdown`` are left
    out (test_bdf ignores them).
    """
    if options is None:
        options = TestBdfOptions()
    if options.version not in VERSIONS:
        raise ValueError(f'version={options.version!r} is not in {VERSIONS}')
    if options.field_format not in FIELD_FORMATS:
        raise ValueError(f'field_format={options.field_format!r} is not in {FIELD_FORMATS}')
    if options.nerrors < 0:
        raise ValueError(f'nerrors={options.nerrors} must be >= 0')
    if options.safe_xref and not options.xref:
        raise ValueError('safe_xref requires xref')
    if options.stop and not options.check:
        raise ValueError('stop requires check (test_bdf rejects --stop with --check)')

    command = [python or sys.executable, '-m', TEST_BDF_MODULE,
               os.path.abspath(bdf_filename), f'--{options.version}']
    # read
    if options.encoding.strip():
        command.extend(['--encoding', options.encoding.strip()])
    flags = [
        (options.punch, '--punch'),
        (options.lax, '--lax'),
        (options.duplicate, '--duplicate'),
        (not options.allow_tabs, '--notabs'),
        (not options.comments, '--nocomments'),
        (options.ifile, '--ifile'),
    ]
    command.extend(flag for is_on, flag in flags if is_on)
    for cards, flag in [(options.skip_cards, '--skip_cards'),
                        (options.remove_cards, '--remove_cards')]:
        cards = _cards_arg(cards)
        if cards:
            command.extend([flag, cards])

    # cross-reference & checks
    flags = [
        (not options.xref, '--xref'),
        (options.safe_xref, '--safe'),
        (not options.check, '--check'),
        (options.unique_eids, '--no_similar_eid'),
    ]
    command.extend(flag for is_on, flag in flags if is_on)
    command.extend(['--nerrors', str(options.nerrors)])

    # extras
    if options.skip_all:
        command.append('--skip_all')
    else:
        flags = [
            (not options.run_loads, '--skip_loads'),
            (not options.run_mass, '--skip_mass'),
            (not options.run_aero, '--skip_aero'),
            (not options.run_skin, '--skip_skin'),
            (not options.run_mcid, '--skip_mcid'),
            (not options.run_eid_checks, '--skip_eid_checks'),
            (options.mass_breakdown, '--breakdown'),
        ]
        command.extend(flag for is_on, flag in flags if is_on)

    # write
    flags = [
        (options.field_format == 'large', '--large'),
        (options.field_format == 'double', '--double'),
        (not options.sort_cards, '--nosort'),
        (options.dumplines, '--dumplines'),
        (options.dictsort, '--dictsort'),
        (options.hdf5, '--hdf5'),
        (options.obj, '--obj'),
        (options.pickle, '--pickle'),
        # developer
        (options.stop, '--stop'),
        (options.quiet, '--quiet'),
        (options.profile, '--profile'),
    ]
    command.extend(flag for is_on, flag in flags if is_on)
    crash_cards = _cards_arg(options.crash_cards)
    if crash_cards:
        command.extend(['--crash', crash_cards])

    if options.extra_args.strip():
        posix = os.name != 'nt'  # don't eat the Windows path backslashes
        command.extend(shlex.split(options.extra_args, posix=posix))
    return command


def get_test_bdf_environment() -> dict[str, str]:
    """
    Gets the environment of the test_bdf process

    Returns
    -------
    env : dict[str, str]
        os.environ plus:
         - PYTHONPATH starts with the folder above this pyNastran, so the
           same pyNastran is run even if it isn't installed
         - PYTHONUNBUFFERED=1, so the output streams while it runs
         - PYTHONIOENCODING=utf-8
    """
    env = dict(os.environ)
    pkg_parent = os.path.dirname(os.path.abspath(pyNastran.__path__[0]))
    python_path = env.get('PYTHONPATH', '')
    env['PYTHONPATH'] = pkg_parent + (os.pathsep + python_path if python_path else '')
    env['PYTHONUNBUFFERED'] = '1'
    env['PYTHONIOENCODING'] = 'utf-8'
    return env


def summarize_test_bdf_output(output: str, exit_code: int) -> dict[str, Any]:
    """
    Gets the result of a test_bdf run from its output

    Parameters
    ----------
    output : str
        stdout + stderr of test_bdf
    exit_code : int
        the process exit code (0 -> no exception)

    Returns
    -------
    summary : dict[str, Any]
        passed : bool
            exit code 0 and no ``ERROR:`` lines
        exit_code : int
        nerrors / nwarnings : int
            the number of ``ERROR:`` / ``WARNING:`` log lines
        errors : list[str]
            the ``ERROR:`` lines
        exception : str
            the exception line of a traceback ('' if none), e.g.,
            'pyNastran.bdf.errors.CrossReferenceError: There are ...'
        message : str
            one line for the status bar, e.g., 'Passed: 0 errors, 3 warnings'
    """
    lines = output.splitlines()
    errors = [line.strip() for line in lines if _ERROR_REGEX.match(line)]
    nwarnings = sum(1 for line in lines if _WARNING_REGEX.match(line))

    exception = ''
    if 'Traceback (most recent call last)' in output:
        itraceback = max(i for i, line in enumerate(lines)
                         if line.startswith('Traceback (most recent call last)'))
        for line in lines[itraceback+1:]:
            if _EXCEPTION_REGEX.match(line):
                exception = line.strip()
                break

    passed = exit_code == 0 and not errors
    counts = f'{len(errors)} error{"" if len(errors) == 1 else "s"}, ' \
             f'{nwarnings} warning{"" if nwarnings == 1 else "s"}'
    if passed:
        message = f'Passed: {counts}'
    elif exception:
        message = f'Failed: {exception}'
    else:
        message = f'Failed (exit code {exit_code}): {counts}'
    if len(message) > 200:
        message = message[:197] + '...'
    return {
        'passed': passed,
        'exit_code': exit_code,
        'nerrors': len(errors),
        'nwarnings': nwarnings,
        'errors': errors,
        'exception': exception,
        'message': message,
    }


class RunTestBdfWindow(QDialog):
    """the Test BDF dialog (non-modal, so the GUI is usable during the run)"""
    def __init__(self, gui: MainWindow, options: Optional[TestBdfOptions]=None):
        super().__init__(gui)
        self.gui = gui
        self.setWindowTitle('Test BDF')
        if options is None:
            options = TestBdfOptions()
        self.process: Optional[QProcess] = None
        self._time0 = 0.0
        self._output: list[str] = []
        #: the last run: 'passed', 'failed', 'stopped', 'not_started' ('' before a run)
        self.status = ''
        #: summarize_test_bdf_output of the last finished run ({} if none)
        self.summary: dict[str, Any] = {}

        self.bdf_edit = QLineEdit(self)
        self.bdf_button = QPushButton('...', self)

        # read
        self.version_combo = QComboBox(self)
        self.version_combo.addItems(VERSIONS)
        self.encoding_edit = QLineEdit(self)
        self.encoding_edit.setPlaceholderText(sys.getdefaultencoding())
        self.encoding_edit.setToolTip('the deck encoding (blank -> the system default)')
        self.punch_checkbox = QCheckBox('Punch (bulk data only)', self)
        self.punch_checkbox.setToolTip('no executive/case control decks (--punch)')
        self.lax_checkbox = QCheckBox('Lax parser', self)
        self.lax_checkbox.setToolTip('use the lax card parser (--lax)')
        self.duplicate_checkbox = QCheckBox('Allow duplicates', self)
        self.duplicate_checkbox.setToolTip('a later duplicate card overwrites the earlier one (--duplicate)')
        self.allow_tabs_checkbox = QCheckBox('Allow tabs', self)
        self.allow_tabs_checkbox.setToolTip('unchecked -> --notabs')
        self.comments_checkbox = QCheckBox('Keep comments', self)
        self.comments_checkbox.setToolTip('unchecked -> --nocomments')
        self.ifile_checkbox = QCheckBox('Track INCLUDE files', self)
        self.ifile_checkbox.setToolTip('better log messages for decks with INCLUDEs (--ifile)')
        self.skip_cards_edit = QLineEdit(self)
        self.skip_cards_edit.setPlaceholderText('e.g., DMIG,DMI')
        self.skip_cards_edit.setToolTip('cards to not read (--skip_cards)')
        self.remove_cards_edit = QLineEdit(self)
        self.remove_cards_edit.setPlaceholderText('e.g., RBE2')
        self.remove_cards_edit.setToolTip('cards to remove after reading (--remove_cards)')

        # cross-reference & checks
        self.xref_combo = QComboBox(self)
        self.xref_combo.addItems(list(XREF_MODES))
        self.xref_combo.setToolTip('on; safe (--safe); off (--xref)')
        self.nerrors_spin = QSpinBox(self)
        self.nerrors_spin.setRange(0, 1_000_000)
        self.nerrors_spin.setToolTip('cross-reference errors allowed (--nerrors)')
        self.check_checkbox = QCheckBox('Card checks', self)
        self.check_checkbox.setToolTip('run the methods on every element/property; '
                                       'unchecked -> --check')
        self.unique_eids_checkbox = QCheckBox('Unique element ids', self)
        self.unique_eids_checkbox.setToolTip('no shared ids among elements, rigids, and masses '
                                             '(--no_similar_eid)')

        # extras
        self.skip_all_checkbox = QCheckBox('Skip all extras (fast)', self)
        self.skip_all_checkbox.setToolTip('skip the extras below (--skip_all)')
        self.run_loads_checkbox = QCheckBox('Sum loads', self)
        self.run_mass_checkbox = QCheckBox('Mass', self)
        self.mass_breakdown_checkbox = QCheckBox('Mass breakdown', self)
        self.mass_breakdown_checkbox.setToolTip('--breakdown')
        self.run_aero_checkbox = QCheckBox('CAERO mesh', self)
        self.run_skin_checkbox = QCheckBox('Solid skin', self)
        self.run_mcid_checkbox = QCheckBox('Material coord systems', self)
        self.run_eid_checks_checkbox = QCheckBox('Element checks', self)
        self.run_eid_checks_checkbox.setToolTip('area/mass/... of every element '
                                                '(unchecked -> --skip_eid_checks)')

        # write
        self.field_format_combo = QComboBox(self)
        self.field_format_combo.addItems(FIELD_FORMATS)
        self.field_format_combo.setToolTip('small (8); large: 16 single (--large); '
                                           'double: 16 double (--double)')
        self.sort_cards_checkbox = QCheckBox('Sort cards', self)
        self.sort_cards_checkbox.setToolTip('unchecked -> --nosort')
        self.dumplines_checkbox = QCheckBox('Dump lines', self)
        self.dumplines_checkbox.setToolTip('write the deck as read with INCLUDEs processed '
                                           '(pyNastran_dump.bdf)')
        self.dictsort_checkbox = QCheckBox('Dict sort', self)
        self.dictsort_checkbox.setToolTip('pyNastran_dict.bdf (--dictsort)')
        self.hdf5_checkbox = QCheckBox('HDF5', self)
        self.hdf5_checkbox.setToolTip('save/load the model as HDF5 (--hdf5)')
        self.obj_checkbox = QCheckBox('OBJ', self)
        self.obj_checkbox.setToolTip('write/read an obj file (--obj)')
        self.pickle_checkbox = QCheckBox('Pickle', self)
        self.pickle_checkbox.setToolTip('pickle/unpickle the model (--pickle)')

        # developer
        self.stop_checkbox = QCheckBox('Stop after first read/write', self)
        self.stop_checkbox.setToolTip('--stop; needs Card checks')
        self.quiet_checkbox = QCheckBox('Quiet', self)
        self.quiet_checkbox.setToolTip('fewer log messages (--quiet)')
        self.profile_checkbox = QCheckBox('Profile', self)
        self.profile_checkbox.setToolTip('profile the run; writes bdf.profile (--profile)')
        self.crash_cards_edit = QLineEdit(self)
        self.crash_cards_edit.setPlaceholderText('e.g., CGEN,EGRID')
        self.crash_cards_edit.setToolTip('crash on these cards (--crash)')
        self.extra_args_edit = QLineEdit(self)
        self.extra_args_edit.setToolTip('more test_bdf arguments, added last')

        #: option name -> checkbox (the bool options)
        self._checkboxes: dict[str, QCheckBox] = {
            'punch': self.punch_checkbox,
            'lax': self.lax_checkbox,
            'duplicate': self.duplicate_checkbox,
            'allow_tabs': self.allow_tabs_checkbox,
            'comments': self.comments_checkbox,
            'ifile': self.ifile_checkbox,
            'check': self.check_checkbox,
            'unique_eids': self.unique_eids_checkbox,
            'skip_all': self.skip_all_checkbox,
            'run_loads': self.run_loads_checkbox,
            'run_mass': self.run_mass_checkbox,
            'run_aero': self.run_aero_checkbox,
            'run_skin': self.run_skin_checkbox,
            'run_mcid': self.run_mcid_checkbox,
            'run_eid_checks': self.run_eid_checks_checkbox,
            'mass_breakdown': self.mass_breakdown_checkbox,
            'sort_cards': self.sort_cards_checkbox,
            'dumplines': self.dumplines_checkbox,
            'dictsort': self.dictsort_checkbox,
            'hdf5': self.hdf5_checkbox,
            'obj': self.obj_checkbox,
            'pickle': self.pickle_checkbox,
            'stop': self.stop_checkbox,
            'quiet': self.quiet_checkbox,
            'profile': self.profile_checkbox,
        }
        #: option name -> line edit (the str options)
        self._line_edits: dict[str, QLineEdit] = {
            'encoding': self.encoding_edit,
            'skip_cards': self.skip_cards_edit,
            'remove_cards': self.remove_cards_edit,
            'crash_cards': self.crash_cards_edit,
            'extra_args': self.extra_args_edit,
        }
        #: the extras that skip_all turns off
        self._extra_checkboxes: list[QCheckBox] = [
            self.run_loads_checkbox, self.run_mass_checkbox, self.mass_breakdown_checkbox,
            self.run_aero_checkbox, self.run_skin_checkbox, self.run_mcid_checkbox,
            self.run_eid_checks_checkbox,
        ]

        self.output_edit = QTextEdit(self)
        self.output_edit.setReadOnly(True)
        self.output_edit.setLineWrapMode(QTextEdit.NoWrap)
        self.status_label = QLabel('', self)
        self.status_label.setWordWrap(True)
        self.run_button = QPushButton('Run', self)
        self.stop_button = QPushButton('Stop', self)
        self.stop_button.setEnabled(False)
        self.close_button = QPushButton('Close', self)
        self.timer = QTimer(self)
        self.timer.setInterval(1000)

        self._setup_layout()
        self.skip_all_checkbox.toggled.connect(self.on_skip_all)
        self.check_checkbox.toggled.connect(self.on_check)
        self.set_options(options)

        self.bdf_button.clicked.connect(self.on_browse_bdf)
        self.run_button.clicked.connect(self.on_run)
        self.stop_button.clicked.connect(self.on_stop)
        self.close_button.clicked.connect(self.close)
        self.timer.timeout.connect(self.on_timer)

    def _setup_layout(self) -> None:
        """the group boxes (2 columns), extra args, output, and buttons"""
        deck = QHBoxLayout()
        deck.addWidget(QLabel('Input Deck:', self))
        deck.addWidget(self.bdf_edit, stretch=1)
        deck.addWidget(self.bdf_button)

        read_box = QGroupBox('Read', self)
        grid = QGridLayout(read_box)
        grid.addWidget(QLabel('Version:', self), 0, 0)
        grid.addWidget(self.version_combo, 0, 1)
        grid.addWidget(QLabel('Encoding:', self), 1, 0)
        grid.addWidget(self.encoding_edit, 1, 1)
        grid.addWidget(self.punch_checkbox, 2, 0)
        grid.addWidget(self.lax_checkbox, 2, 1)
        grid.addWidget(self.duplicate_checkbox, 3, 0)
        grid.addWidget(self.allow_tabs_checkbox, 3, 1)
        grid.addWidget(self.comments_checkbox, 4, 0)
        grid.addWidget(self.ifile_checkbox, 4, 1)
        grid.addWidget(QLabel('Skip cards:', self), 5, 0)
        grid.addWidget(self.skip_cards_edit, 5, 1)
        grid.addWidget(QLabel('Remove cards:', self), 6, 0)
        grid.addWidget(self.remove_cards_edit, 6, 1)

        check_box = QGroupBox('Cross-Reference && Checks', self)
        grid = QGridLayout(check_box)
        grid.addWidget(QLabel('Cross-reference:', self), 0, 0)
        grid.addWidget(self.xref_combo, 0, 1)
        grid.addWidget(QLabel('Max errors:', self), 1, 0)
        grid.addWidget(self.nerrors_spin, 1, 1)
        grid.addWidget(self.check_checkbox, 2, 0)
        grid.addWidget(self.unique_eids_checkbox, 2, 1)

        extras_box = QGroupBox('Extras', self)
        grid = QGridLayout(extras_box)
        grid.addWidget(self.skip_all_checkbox, 0, 0, 1, 2)
        for i, checkbox in enumerate(self._extra_checkboxes):
            grid.addWidget(checkbox, 1 + i // 2, i % 2)

        write_box = QGroupBox('Write', self)
        grid = QGridLayout(write_box)
        grid.addWidget(QLabel('Field format:', self), 0, 0)
        grid.addWidget(self.field_format_combo, 0, 1)
        grid.addWidget(self.sort_cards_checkbox, 1, 0)
        grid.addWidget(self.dumplines_checkbox, 1, 1)
        grid.addWidget(self.dictsort_checkbox, 2, 0)
        grid.addWidget(self.hdf5_checkbox, 2, 1)
        grid.addWidget(self.obj_checkbox, 3, 0)
        grid.addWidget(self.pickle_checkbox, 3, 1)

        dev_box = QGroupBox('Developer', self)
        grid = QGridLayout(dev_box)
        grid.addWidget(self.stop_checkbox, 0, 0)
        grid.addWidget(self.quiet_checkbox, 0, 1)
        grid.addWidget(self.profile_checkbox, 0, 2)
        grid.addWidget(QLabel('Crash on cards:', self), 1, 0)
        grid.addWidget(self.crash_cards_edit, 1, 1, 1, 2)

        boxes = QGridLayout()
        boxes.addWidget(read_box, 0, 0)
        boxes.addWidget(check_box, 0, 1)
        boxes.addWidget(extras_box, 1, 0)
        boxes.addWidget(write_box, 1, 1)
        boxes.addWidget(dev_box, 2, 0, 1, 2)

        extra = QHBoxLayout()
        extra.addWidget(QLabel('Extra Args:', self))
        extra.addWidget(self.extra_args_edit, stretch=1)

        buttons = QHBoxLayout()
        buttons.addWidget(self.status_label, stretch=1)
        buttons.addWidget(self.run_button)
        buttons.addWidget(self.stop_button)
        buttons.addWidget(self.close_button)
        vbox = QVBoxLayout(self)
        vbox.addLayout(deck)
        vbox.addLayout(boxes)
        vbox.addLayout(extra)
        vbox.addWidget(self.output_edit, stretch=1)
        vbox.addLayout(buttons)
        self.resize(850, 850)

    # ------------------------------------------------------------------
    # options
    def set_bdf_filename(self, bdf_filename: str) -> None:
        self.bdf_edit.setText(bdf_filename)

    def set_options(self, options: TestBdfOptions) -> None:
        """fills in the widgets"""
        self.version_combo.setCurrentText(options.version)
        self.field_format_combo.setCurrentText(options.field_format)
        xref_mode = 'off' if not options.xref else ('safe' if options.safe_xref else 'on')
        self.xref_combo.setCurrentText(xref_mode)
        self.nerrors_spin.setValue(options.nerrors)
        for name, checkbox in self._checkboxes.items():
            checkbox.setChecked(getattr(options, name))
        for name, line_edit in self._line_edits.items():
            line_edit.setText(getattr(options, name))
        self.on_skip_all(options.skip_all)
        self.on_check(options.check)

    def get_options(self) -> TestBdfOptions:
        """the options in the widgets"""
        xref, safe_xref = XREF_MODES[self.xref_combo.currentText()]
        options = TestBdfOptions(
            version=self.version_combo.currentText(),
            field_format=self.field_format_combo.currentText(),
            xref=xref,
            safe_xref=safe_xref,
            nerrors=self.nerrors_spin.value(),
        )
        for name, checkbox in self._checkboxes.items():
            setattr(options, name, checkbox.isChecked())
        for name, line_edit in self._line_edits.items():
            setattr(options, name, line_edit.text())
        # stop is only allowed with the card checks (its checkbox is disabled)
        options.stop = options.stop and options.check
        return options

    def on_skip_all(self, is_checked: bool) -> None:
        """skip_all turns off the individual extras"""
        for checkbox in self._extra_checkboxes:
            checkbox.setEnabled(not is_checked)

    def on_check(self, is_checked: bool) -> None:
        """--stop can't be used with --check (card checks off)"""
        self.stop_checkbox.setEnabled(is_checked)

    def on_browse_bdf(self) -> None:
        bdf_filename, unused_wildcard = QFileDialog.getOpenFileName(
            self, 'Select the Nastran Deck', self.bdf_edit.text(), DECK_WILDCARD)
        if bdf_filename:
            self.bdf_edit.setText(bdf_filename)

    # ------------------------------------------------------------------
    # run
    def is_running(self) -> bool:
        return self.process is not None and self.process.state() != QProcess.NotRunning

    def on_run(self) -> bool:
        """runs test_bdf with the dialog's values; returns True if it started"""
        bdf_filename = self.bdf_edit.text().strip()
        if not os.path.isfile(bdf_filename):
            self.gui.log_error(f'the input deck {bdf_filename!r} does not exist')
            return False
        try:
            command = build_test_bdf_command(bdf_filename, self.get_options())
        except ValueError as error:
            self.gui.log_error(str(error))
            return False
        return self.run(bdf_filename, command)

    def run(self, bdf_filename: str, command: list[str]) -> bool:
        """
        Starts test_bdf

        Parameters
        ----------
        bdf_filename : str
            the deck; test_bdf runs in its folder
        command : list[str]
            the command line (see ``build_test_bdf_command``)

        Returns
        -------
        is_started : bool
            False if test_bdf is already running
        """
        if self.is_running():
            self.gui.log_error('test_bdf is already running')
            return False
        self.status = ''
        self.summary = {}
        self._output = []
        self.output_edit.clear()
        self._append(' '.join(command) + '\n')

        process = QProcess(self)
        process.setWorkingDirectory(os.path.dirname(os.path.abspath(bdf_filename)))
        process.setProcessChannelMode(QProcess.MergedChannels)
        env = QProcessEnvironment()
        for key, value in get_test_bdf_environment().items():
            env.insert(key, value)
        process.setProcessEnvironment(env)
        process.readyReadStandardOutput.connect(self.on_output)
        process.finished.connect(self.on_finished)
        process.errorOccurred.connect(self.on_error)
        self.process = process

        self._time0 = time.time()
        self._set_running(True)
        self.gui.log_info(f'running test_bdf on {bdf_filename}')
        process.start(command[0], command[1:])
        return True

    def on_stop(self) -> None:
        """kills test_bdf"""
        if self.is_running():
            self.status = 'stopped'
            self.process.kill()
            self.gui.log_warning('test_bdf was stopped')

    def on_output(self) -> None:
        data = bytes(self.process.readAllStandardOutput())
        text = data.decode('utf-8', errors='replace').replace('\r\n', '\n')
        self._output.append(text)
        self._append(text)

    def on_error(self, error) -> None:
        """the process couldn't start (e.g., a bad python)"""
        if error == QProcess.FailedToStart:
            self.status = 'not_started'
            self.gui.log_error(f'cannot start test_bdf: {self.process.errorString()}')
            self._set_running(False)

    def on_timer(self) -> None:
        self.status_label.setText(f'Running... {_time_str(time.time() - self._time0)}')

    def on_finished(self, exit_code: int, unused_exit_status=None) -> None:
        """summarizes the run (status bar + GUI log)"""
        self._set_running(False)
        dt = time.time() - self._time0
        if self.status == 'stopped':
            self.status_label.setText(f'Stopped after {_time_str(dt)}')
            return
        self.summary = summarize_test_bdf_output(''.join(self._output), exit_code)
        message = self.summary['message']
        self.status_label.setText(f'{message}  ({_time_str(dt)})')
        if self.summary['passed']:
            self.status = 'passed'
            self.gui.log_info(f'test_bdf: {message}')
        else:
            self.status = 'failed'
            msg = '\n'.join(self.summary['errors'][:20])
            self.gui.log_error(f'test_bdf: {message}' + (f'\n{msg}' if msg else ''))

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


class RunTestBdfPlugin(Module):
    """
    Tools -> Test BDF...: runs test_bdf on the loaded deck (or any deck)

    The options are kept between GUI sessions.
    """
    formats = ('nastran', 'nastranv')
    script_methods = ('run_test_bdf',)
    persistent = True

    def __init__(self, gui: MainWindow):
        super().__init__(gui)
        self.window: Optional[RunTestBdfWindow] = None

    def get_tools_checkables(self):
        """the Tools menu entry"""
        tools = [
            ('test_bdf', 'Test BDF...', '', None,
             'Read/write/cross-reference/check a deck with test_bdf', self.set_menu),
        ]
        return tools, {}

    def get_state(self) -> dict[str, Any]:
        """the dialog's options (if it was opened), else the saved ones"""
        if self.window is not None:
            self.state = {'options': self.window.get_options().to_dict()}
        return self.state

    def get_options(self) -> TestBdfOptions:
        """the saved options (defaults if none)"""
        return TestBdfOptions.from_dict(self.state.get('options', {}))

    def get_loaded_deck(self) -> str:
        """the loaded deck ('' if it isn't a Nastran deck file)"""
        infile_name = getattr(self.gui, 'infile_name', None)
        if isinstance(infile_name, str) and infile_name.lower().endswith(DECK_EXTENSIONS):
            return os.path.abspath(infile_name)
        return ''

    def set_menu(self) -> RunTestBdfWindow:
        """shows the dialog; the deck defaults to the loaded deck"""
        if self.window is None:
            self.window = self.add_window(RunTestBdfWindow(self.gui, self.get_options()))
        deck = self.get_loaded_deck()
        if deck and not self.window.is_running():
            self.window.set_bdf_filename(deck)
        self.window.show()
        self.window.raise_()
        self.window.activateWindow()
        return self.window

    def run_test_bdf(self, bdf_filename: str='', version: str='',
                     xref: Optional[bool]=None, check: Optional[bool]=None,
                     punch: Optional[bool]=None, skip_all: Optional[bool]=None,
                     nerrors: Optional[int]=None, extra_args: Optional[str]=None,
                     options: Optional[dict[str, Any]]=None,
                     timeout: float=3600.) -> dict[str, Any]:
        """
        Runs test_bdf on a deck and waits for it

        Parameters
        ----------
        bdf_filename : str; default='' -> the loaded deck
            the deck to check
        version : str; default='' -> the saved option
            'msc', 'nx', 'optistruct', 'mystran', 'zaero'
        xref / check / punch / skip_all : bool; default=None -> the saved option
            cross-reference / card checks / bulk data only / skip extras
        nerrors : int; default=None -> the saved option
            cross-reference errors allowed
        extra_args : str; default=None -> the saved option
            more test_bdf arguments (e.g., '--skip_cards DMIG')
        options : dict[str, Any]; default=None
            any other ``TestBdfOptions`` (e.g., {'field_format': 'large',
            'hdf5': True}); applied after the arguments above
        timeout : float; default=3600.
            seconds before test_bdf is killed

        Returns
        -------
        summary : dict[str, Any]
            see ``summarize_test_bdf_output`` (passed, exit_code, nerrors,
            nwarnings, errors, exception, message), plus bdf_filename,
            command, output, and time (sec)

        Raises
        ------
        FileNotFoundError
            no deck was given and none is loaded, or the deck doesn't exist
        ValueError
            an unknown option, a value of the wrong type, or a bad combination
            (see ``build_test_bdf_command``)
        """
        if not bdf_filename:
            bdf_filename = self.get_loaded_deck()
        if not bdf_filename or not os.path.isfile(bdf_filename):
            raise FileNotFoundError(f'the input deck {bdf_filename!r} does not exist')
        test_options = self.get_options()
        values = {
            'version': version or None,
            'xref': xref, 'check': check, 'punch': punch, 'skip_all': skip_all,
            'nerrors': nerrors, 'extra_args': extra_args,
        }
        test_options.update({key: value for key, value in values.items() if value is not None})
        if options:
            test_options.update(options)

        bdf_filename = os.path.abspath(bdf_filename)
        command = build_test_bdf_command(bdf_filename, test_options)
        time0 = time.time()
        try:
            process = subprocess.run(
                command, cwd=os.path.dirname(bdf_filename), env=get_test_bdf_environment(),
                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=timeout)
            exit_code = process.returncode
            stdout = process.stdout
        except subprocess.TimeoutExpired as error:
            # report the partial output instead of failing the script
            exit_code = -1
            stdout = (error.stdout or b'') + f'\ntest_bdf timed out after {timeout} sec\n'.encode()
        output = stdout.decode('utf-8', errors='replace').replace('\r\n', '\n')
        summary = summarize_test_bdf_output(output, exit_code)
        summary.update({
            'bdf_filename': bdf_filename,
            'command': command,
            'output': output,
            'time': time.time() - time0,
        })
        log = self.gui.log_info if summary['passed'] else self.gui.log_error
        log(f'test_bdf: {summary["message"]}')
        return summary


def _time_str(dt: float) -> str:
    """83.2 -> '1:23'"""
    minutes, seconds = divmod(int(dt), 60)
    return f'{minutes:d}:{seconds:02d}'


if __name__ == '__main__':  # pragma: no cover
    # debug this menu on its own (see pyNastran.gui.menus.menu_debug)
    import os
    from pyNastran.gui.menus.menu_debug import MODEL_PATH, run_menu
    run_menu('test_bdf', 'Test BDF...',
             default_input=os.path.join(MODEL_PATH, 'solid_bending', 'solid_bending.bdf'),
             default_results='',
             default_format='nastran')
