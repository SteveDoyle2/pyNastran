"""
Command line launcher for debugging a single GUI menu (Tools menu plugin)

Each built-in menu calls ``run_menu`` from its ``if __name__ == '__main__'``
block, so it can be opened on its own, e.g.::

    python -m pyNastran.gui.menus.model_check.model_check model.bdf --exit 2

The full GUI is opened (so the menu has its normal ``self.gui``), the model
is loaded, and the menu's action is triggered.
"""
from __future__ import annotations
import argparse
import os
import sys
import tempfile
from typing import Optional

import pyNastran

PKG_PATH = pyNastran.__path__[0]
MODEL_PATH = os.path.abspath(os.path.join(PKG_PATH, '..', 'models'))


def run_menu(action_name: str, description: str,
             default_input: str='', default_results: str='',
             default_format: Optional[str]=None,
             argv: Optional[list[str]]=None) -> int:
    """
    Opens the GUI, loads a model, and opens one menu (for debugging).

    Parameters
    ----------
    action_name : str
        the menu's action (``gui.actions[action_name]``; e.g., 'modal_tables')
    description : str
        the argparse description (e.g., 'Modal Tables...')
    default_input / default_results : str; default=''
        the model used when no input is given (e.g., a pyNastran test model);
        '' -> no file
    default_format : str; default=None -> guess from the extension
        the GUI format of the default model (e.g., 'nastran3')
    argv : list[str]; default=None -> sys.argv[1:]
        the command line arguments

    Returns
    -------
    exit_code : int
        the QApplication exit code

    Notes
    -----
    - ``--exit SECONDS`` quits after the menu is open (a smoke test); the
      main window isn't closed, so the GUI settings aren't saved.
    - ``--default_settings`` ignores ~/pyNastranGUI.json (like the tests),
      so a broken saved setting can be ruled out.
    - The menu's tool only exists for its formats (e.g., Show Loads is
      'nastran3' only), so ``-f`` must match.
    """
    parser = argparse.ArgumentParser(
        description=f'Opens the pyNastran GUI with {description} open (debugging)')
    parser.add_argument('input', nargs='?', default=default_input,
                        help=f'the model (default: {default_input or "none"})')
    parser.add_argument('results', nargs='?', default=None,
                        help=f'the results file (default: {default_results or "none"} '
                        'for the default model)')
    parser.add_argument('-f', '--format', default=None,
                        help=f'the GUI format (default: {default_format or "guessed"})')
    parser.add_argument('--default_settings', action='store_true',
                        help='ignore the saved GUI settings (~/pyNastranGUI.json)')
    parser.add_argument('--exit', type=float, default=None, metavar='SECONDS',
                        help='quit SECONDS after the menu opens (smoke test)')
    args = parser.parse_args(argv)

    input_filename = args.input
    results_filename = args.results
    input_format = args.format
    if input_filename == default_input:
        if results_filename is None and default_results:
            results_filename = default_results
        if input_format is None:
            input_format = default_format

    # imported here, so --help is fast
    from qtpy.QtCore import QTimer
    from qtpy.QtWidgets import QApplication
    from pyNastran.gui.arg_handling import get_inputs
    from pyNastran.gui.headless import load_model
    from pyNastran.gui.main_window import MainWindow, get_stylesheet

    app = QApplication.instance()
    if app is None:
        app = QApplication(sys.argv[:1])
    stylesheet = get_stylesheet()
    if stylesheet:
        app.setStyleSheet(stylesheet)

    inputs = get_inputs(argv=[])
    settings_dir = None
    if args.default_settings:
        settings_dir = tempfile.TemporaryDirectory()
        inputs['settings_filename'] = os.path.join(settings_dir.name, 'pyNastranGUI.json')
    gui = MainWindow(inputs)
    gui.show()

    if input_filename:
        load_model(gui, input_filename, results_filename, input_format=input_format)
    elif input_format:
        # no model: the format still picks the Tools menu entries
        gui.format = input_format
        gui.update_tools_menu()

    action = gui.actions.get(action_name)
    if action is None:
        names = sorted(name for name in gui.actions if not name.startswith('_'))
        raise KeyError(f'no {action_name!r} action for format={gui.format!r} '
                       f'(the tool may be limited to other formats; see -f); '
                       f'actions={names}')
    action.trigger()

    if args.exit is not None:
        QTimer.singleShot(int(args.exit * 1000), app.quit)
    exit_code = app.exec_()
    del gui
    if settings_dir is not None:
        settings_dir.cleanup()
    return exit_code
