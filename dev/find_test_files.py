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

import pyNastran

# the folder containing the pyNastran package (e.g., C:/work/code/pyNastran)
PKG_ROOT = os.path.dirname(pyNastran.__path__[0])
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


def _follow_imports(root: str, path: str, seen: set[str]) -> None:
    """Recursively adds test/all_tests modules imported by ``path`` to ``seen``."""
    if path in seen:
        return
    seen.add(path)
    with open(path, encoding='utf-8', errors='replace') as file_obj:
        # some files have invalid escape sequences in strings
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', SyntaxWarning)
            tree = ast.parse(file_obj.read())

    for node in ast.walk(tree):
        modules = []
        if isinstance(node, ast.ImportFrom) and node.module and node.module.startswith('pyNastran'):
            modules.append(node.module)
            modules.extend(f'{node.module}.{alias.name}' for alias in node.names)
        elif isinstance(node, ast.Import):
            modules.extend(alias.name for alias in node.names
                           if alias.name.startswith('pyNastran'))

        for module in modules:
            last = module.split('.')[-1]
            if not (last.startswith('test') or last.startswith('all_tests')):
                continue
            module_path = _module_to_path(root, module)
            if module_path and module_path.endswith('.py'):
                _follow_imports(root, os.path.normpath(module_path), seen)


def find_orphan_tests(root: str = PKG_ROOT) -> list[tuple[str, int]]:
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
    """
    pkg = os.path.join(root, 'pyNastran')
    seen: set[str] = set()
    for top in TOP_LEVEL_TESTS:
        _follow_imports(root, os.path.normpath(os.path.join(pkg, top)), seen)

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
    return orphans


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

    orphans = find_orphan_tests(args.root)
    for rel_path, ntests in orphans:
        print(f'{ntests:4d}  {rel_path}')
    print(f'{len(orphans)} orphan test files')

    untracked = find_untracked_py_files(args.root)
    if untracked:
        print('')
        for rel_path in untracked:
            print(f'      {rel_path}')
    print(f'{len(untracked)} untracked .py files')


if __name__ == '__main__':  # pragma: no cover
    main()
