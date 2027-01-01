"""
python all_tests_no_gui.py --quiet                           # full quiet
python all_tests_no_gui.py --quiet --warnings                # add warning messages
python all_tests_no_gui.py --quiet --warnings --verbosity 2  # add test names
python all_tests_no_gui.py --quiet --ban scipy               # ban scipy (and submodules)
python all_tests_no_gui.py --quiet --ban scipy,matplotlib    # ban multiple modules
"""
from __future__ import annotations
import sys
import argparse
from contextlib import contextmanager
from typing import Any, Iterable, Iterator
import numpy as np


def _normalize_module_names(modules: str | Iterable[str]) -> list[str]:
    """Splits comma-separated module names and strips whitespace."""
    if isinstance(modules, str):
        raw = [modules]
    else:
        raw = list(modules)
    out: list[str] = []
    for item in raw:
        for part in item.split(','):
            name = part.strip()
            if name and name not in out:
                out.append(name)
    return out


def _remove_parent_attrs(names: list[str]) -> list[tuple[Any, str, Any]]:
    """Removes cached submodule attributes from already-loaded parent packages."""
    removed_attrs: list[tuple[Any, str, Any]] = []
    for mod in names:
        if '.' not in mod:
            continue
        parent_name, child_name = mod.rsplit('.', 1)
        parent = sys.modules.get(parent_name)
        if parent is not None and child_name in getattr(parent, '__dict__', ()):
            removed_attrs.append((parent, child_name, parent.__dict__[child_name]))
            delattr(parent, child_name)
    return removed_attrs


def ban_modules(modules: str | Iterable[str]) -> dict[str, Any]:
    """
    Deletes ``modules`` (and their submodules) from ``sys.modules`` and sets
    ``sys.modules[mod] = None`` so future imports (including ``import x as y``
    and ``from x import sub as y``) raise ``ModuleNotFoundError`` and
    ``importlib.util.find_spec(mod)`` returns ``None``.

    Parameters
    ----------
    modules : str | Iterable[str]
        Module name(s) to ban (e.g., ``'scipy'``, ``'scipy.sparse'``, or
        ``['scipy', 'matplotlib']``; comma-separated strings are also accepted).

    Returns
    -------
    removed : dict[str, Any]
        Mapping of entries removed from ``sys.modules`` (excluding ``None``
        sentinels that were already set).

    """
    names = _normalize_module_names(modules)
    if not names:
        return {}

    _remove_parent_attrs(names)

    removed: dict[str, Any] = {}
    for key in list(sys.modules):
        if any(key == mod or key.startswith(mod + '.') for mod in names):
            val = sys.modules.pop(key)
            if val is not None:
                removed[key] = val

    for mod in names:
        sys.modules[mod] = None

    return removed


def unban_modules(modules: str | Iterable[str]) -> None:
    """Removes ``None`` sentinels for ``modules`` from ``sys.modules``."""
    names = _normalize_module_names(modules)
    for mod in names:
        if mod in sys.modules and sys.modules[mod] is None:
            del sys.modules[mod]


@contextmanager
def banned_modules(modules: str | Iterable[str]) -> Iterator[None]:
    """
    Context manager that temporarily deletes and blocks ``modules`` from being
    imported, restoring ``sys.modules`` and parent package attributes on exit.
    """
    names = _normalize_module_names(modules)
    if not names:
        yield
        return

    already_banned = {m for m in names if m in sys.modules and sys.modules[m] is None}
    newly_banned = [m for m in names if m not in already_banned]
    removed_attrs = _remove_parent_attrs(names)
    removed = ban_modules(names)
    try:
        yield
    finally:
        if newly_banned:
            unban_modules(newly_banned)
        sys.modules.update(removed)
        for parent, child_name, val in removed_attrs:
            setattr(parent, child_name, val)


def _build_pynastran_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(add_help=False)
    group = parser.add_argument_group('pyNastran options')
    group.add_argument(
        '-q', '--quiet', action='store_true', default=False,
        help='Quiet output (sets pyNastran.IS_CI=True, buffers output, verbosity=0)',
    )
    group.add_argument(
        '--show-warnings', '--warnings', dest='show_warnings',
        action='store_true', default=False,
        help='Show warnings immediately even when --quiet is active',
    )
    group.add_argument(
        '-v', '--verbose', action='store_true', default=False,
        help='Verbose output (prints test names, verbosity=2)',
    )
    group.add_argument(
        '--verbosity', type=int, default=None, metavar='N',
        help='Explicit unittest verbosity level (0, 1, or 2)',
    )
    group.add_argument(
        '--ban', '--ban-modules', dest='ban',
        action='append', default=[], metavar='MODULES',
        help='Comma-separated module(s) to block from importing (e.g. scipy,matplotlib)',
    )
    return parser


def _format_pynastran_help() -> str:
    """Returns the formatted ``pyNastran options:`` help section."""
    parser = _build_pynastran_arg_parser()
    text = parser.format_help()
    marker = 'pyNastran options:'
    idx = text.find(marker)
    return text[idx:].rstrip() if idx != -1 else text.rstrip()


def _print_help_and_exit(unittest_argv: list[str]) -> None:
    """Prints unittest's ``--help`` followed by pyNastran's custom options."""
    import unittest
    try:
        unittest.main(argv=unittest_argv, exit=True)
    except SystemExit as exc:
        if exc.code == 0:
            print()
            print(_format_pynastran_help())
        raise


def parse_unittest_args(argv: list[str]) -> tuple[bool, bool, int, list[str], list[str]]:
    """
    Parses ``--quiet``/``-q``, ``--show-warnings``/``--warnings``,
    ``--verbosity``/``-v``, and ``--ban``/``--ban-modules`` flags.
    """
    parser = _build_pynastran_arg_parser()
    args, remaining = parser.parse_known_args(argv[1:])

    quiet = args.quiet
    if args.verbosity is not None:
        verbosity = args.verbosity
    elif args.verbose:
        verbosity = 2
    elif quiet:
        verbosity = 0
    else:
        verbosity = 1
    banned = _normalize_module_names(args.ban)
    return quiet, args.show_warnings, verbosity, banned, [argv[0]] + remaining


def init_test_env(argv: list[str] | None=None) -> tuple[bool, list[str]]:
    """
    Applies ``--quiet`` (``pyNastran.IS_CI = True``) and ``--ban`` module
    blocking before test modules are imported.
    """
    if argv is None:
        argv = sys.argv
    quiet, _show_warnings, _verbosity, banned, remaining = parse_unittest_args(argv)
    if '-h' in remaining[1:] or '--help' in remaining[1:]:
        _print_help_and_exit(remaining)
    if quiet:
        import pyNastran
        pyNastran.IS_CI = True
    if banned:
        ban_modules(banned)
    return quiet, banned


def run_tests(argv: list[str] | None=None) -> None:  # pragma: no cover
    import unittest
    import warnings

    class _TestNameOnlyRunner(unittest.TextTestRunner):
        """TextTestRunner that prints only the test name (no docstrings) at verbosity=2."""
        def __init__(self, *args: Any, **kwargs: Any) -> None:
            kwargs['descriptions'] = False
            super().__init__(*args, **kwargs)

    if argv is None:
        argv = sys.argv
    quiet, show_warnings, verbosity, banned, unittest_argv = parse_unittest_args(argv)
    if '-h' in unittest_argv[1:] or '--help' in unittest_argv[1:]:
        _print_help_and_exit(unittest_argv)
    if quiet:
        import pyNastran
        pyNastran.IS_CI = True
    if banned:
        ban_modules(banned)

    if quiet and show_warnings:
        _orig_stderr = sys.stderr
        _orig_showwarning = warnings.showwarning

        def _unbuffered_showwarning(message, category, filename, lineno,
                                    file=None, line=None):
            _orig_showwarning(
                message, category, filename, lineno,
                file=_orig_stderr if file is None else file, line=line)

        warnings.showwarning = _unbuffered_showwarning

    with np.errstate(divide='raise', over='raise', under='raise', invalid='raise'):
        unittest.main(
            argv=unittest_argv,
            testRunner=_TestNameOnlyRunner,
            verbosity=verbosity,
            buffer=quiet,
        )
