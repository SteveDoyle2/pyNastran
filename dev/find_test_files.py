"""
Finds ``test_*.py`` files that are not reachable from ``pyNastran/all_tests.py``
and ``.py`` files that are not tracked by git.

Usage::

    python dev/find_test_files.py
    python dev/find_test_files.py --root C:/work/code/pyNastran

Notes
-----
The import chain is traced statically with ``ast`` starting from
``all_tests.py`` and ``all_tests_no_scipy.py``.  Only ``pyNastran.*``
imports whose last component starts with ``test`` or ``all_tests`` are
followed.  Imports inside ``try``/``if`` blocks count as reached even if the
condition is False at runtime (e.g., IS_H5PY).  Commented-out imports do not
count.

A traced import whose file doesn't exist (e.g., a renamed test file) is an
error.  All errors are collected, then raised as one ``RuntimeError`` at the
end (so CI stops).  An untracked ``.py`` file is only a warning.  Only the module part must exist; the names after ``import``
may be functions, so they are skipped if unresolved.

Files with no ``def test_`` (e.g., ``test_op4.py``, ``test_gui.py``) are
command line runners, not unittest files; they are reported with a count of 0.

Untracked files come from ``git ls-files --others --exclude-standard``, so
files matched by ``.gitignore`` are not reported.  An untracked file that an
all_tests file imports passes locally but fails on CI.
"""
import argparse
import ast
import os
import subprocess
import warnings

# the folder containing the pyNastran package (e.g., C:/work/code/pyNastran);
# taken from this file's location (dev/..), not ``import pyNastran``, so CI can
# run the check without installing pyNastran
PKG_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TOP_LEVEL_TESTS = ('all_tests.py', 'all_tests_no_scipy.py')

# command line runners (no unittest tests) that are intentionally not imported
SKIP_FILES = {
    'pyNastran/converters/abaqus/test_abaqus.py',
    'pyNastran/converters/dev/ansys/test_ansys.py',
    'pyNastran/converters/dev/lsdyna/test_lsdyna.py',
    'pyNastran/converters/tecplot/models/test_tecplot.py',

    'pyNastran/op2/test/test_op2.py',
    'pyNastran/bdf/test/test_bdf.py',
    'pyNastran/gui/menus/test/test_menus_gui.py',
    'pyNastran/gui/test/test_gui.py',

    'pyNastran/op4/test/test_op4.py',
}


def _module_to_path(root: str, module: str) -> str | None:
    """Converts ``pyNastran.a.b`` to a file path under ``root`` (or None)."""
    base = os.path.join(root, *module.split('.'))
    for path in (base + '.py', os.path.join(base, '__init__.py')):
        if os.path.exists(path):
            return path
    return None


def _is_traced(module: str) -> bool:
    """True if the last component of ``module`` starts with ``test`` or ``all_tests``."""
    last = module.split('.')[-1]
    return last.startswith('test') or last.startswith('all_tests')


def _follow_imports(root: str, path: str, seen: set[str], errors: list[str]) -> None:
    """
    Recursively adds test/all_tests modules imported by ``path`` to ``seen``.

    Parameters
    ----------
    root : str
        the repository root (the folder containing the ``pyNastran`` package)
    path : str
        the file to parse
    seen : set[str]
        normalized paths already traced (updated in place)
    errors : list[str]
        traced imports that don't resolve to a file (appended in place)

    Notes
    -----
    Only the module part of an import must exist: ``X`` in ``from X import ...``
    and ``import X``.  The names after ``import`` (``from pkg import test_x``) may
    be functions/classes, so an unresolved name is skipped, not an error.
    """
    if path in seen:
        return
    seen.add(path)
    with open(path, encoding='utf-8', errors='replace') as file_obj:
        # some files have invalid escape sequences in strings
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', SyntaxWarning)
            tree = ast.parse(file_obj.read())

    rel_path = os.path.relpath(path, root).replace('\\', '/')
    for node in ast.walk(tree):
        # (module, must_exist)
        modules: list[tuple[str, bool]] = []
        if isinstance(node, ast.ImportFrom) and node.module and node.module.startswith('pyNastran'):
            modules.append((node.module, True))
            modules.extend((f'{node.module}.{alias.name}', False) for alias in node.names)
        elif isinstance(node, ast.Import):
            modules.extend((alias.name, True) for alias in node.names
                           if alias.name.startswith('pyNastran'))

        for module, must_exist in modules:
            if not _is_traced(module):
                continue
            module_path = _module_to_path(root, module)
            if module_path is None:
                if must_exist:
                    errors.append(f'{rel_path}:{node.lineno}: {module} not found')
                continue
            if module_path.endswith('.py'):
                _follow_imports(root, os.path.normpath(module_path), seen, errors)


def find_orphan_tests(root: str = PKG_ROOT) -> tuple[list[tuple[str, int]], list[str]]:
    """
    Finds test files that aren't imported by the all_tests chain.

    Parameters
    ----------
    root : str
        the repository root (the folder containing the ``pyNastran`` package)

    Returns
    -------
    orphans : list[tuple[str, int]]
        (relative path, number of ``def test_`` occurrences), sorted by path
    errors : list[str]
        traced imports whose file doesn't exist ("file:line: module not found")
    """
    pkg = os.path.join(root, 'pyNastran')
    seen: set[str] = set()
    errors: list[str] = []
    for top in TOP_LEVEL_TESTS:
        _follow_imports(root, os.path.normpath(os.path.join(pkg, top)), seen, errors)

    orphans = []
    for dirpath, _dirnames, filenames in os.walk(pkg):
        for filename in filenames:
            if not (filename.startswith('test_') and filename.endswith('.py')):
                continue
            path = os.path.normpath(os.path.join(dirpath, filename))
            if path in seen:
                continue
            with open(path, encoding='utf-8', errors='replace') as file_obj:
                ntests = file_obj.read().count('def test_')
            rel_path = os.path.relpath(path, root).replace('\\', '/')
            if rel_path in SKIP_FILES:
                continue
            orphans.append((rel_path, ntests))
    orphans.sort()
    return orphans, errors


def find_untracked_py_files(root: str = PKG_ROOT) -> list[str]:
    """
    Finds ``.py`` files under ``root/pyNastran`` that git does not track.

    Parameters
    ----------
    root : str
        the repository root (the folder containing the ``pyNastran`` package)

    Returns
    -------
    untracked : list[str]
        relative paths (forward slashes), sorted; ignored files are excluded
    """
    out = subprocess.run(
        ['git', 'ls-files', '--others', '--exclude-standard', '--', 'pyNastran/*.py'],
        cwd=root, capture_output=True, text=True, check=True).stdout
    return sorted(line.strip() for line in out.splitlines() if line.strip())


def main() -> None:
    """Command line interface."""
    parser = argparse.ArgumentParser(
        description='Lists test_*.py files not reachable from pyNastran/all_tests.py '
                    'and .py files not tracked by git')
    parser.add_argument('--root', default=PKG_ROOT,
                        help='repository root containing the pyNastran package')
    args = parser.parse_args()

    tops = ' / '.join(f'pyNastran/{top}' for top in TOP_LEVEL_TESTS)
    orphans, errors = find_orphan_tests(args.root)
    print(f'test_*.py files NOT imported by {tops} (directly or via a child all_tests):')
    if orphans:
        print('ntests  path')
        for rel_path, ntests in orphans:
            print(f'{ntests:6d}  {rel_path}')
    print(f'{len(orphans)} test files not run by all_tests.py')

    untracked = find_untracked_py_files(args.root)
    print('')
    print('.py files NOT tracked by git (not git added):')
    for rel_path in untracked:
        print(f'        {rel_path}')
    print(f'{len(untracked)} untracked .py files')

    if untracked:
        print(f'\nWARNING: {len(untracked)} untracked .py file(s) '
              '(git add, delete, or add to .gitignore)')
    if errors:
        raise RuntimeError(
            f'{len(errors)} traced import(s) not found '
            '(all_tests.py will raise ImportError):\n  ' + '\n  '.join(errors))


if __name__ == '__main__':  # pragma: no cover
    main()
