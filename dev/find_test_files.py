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

Every ``pyNastran`` module the traced test files import (absolute or
relative, e.g., ``pixel_utils.py``) is also followed, recursively, to build
the full set of files the test run needs.  Only imports that run are
followed: ``if TYPE_CHECKING:`` imports never are, and function-level imports
are only followed in test files and ``test`` folders (library code uses them
for optional paths, e.g., the ``pyNastran.dev`` import in
``op2/writer/op2_writer.py``, which the tests never take).

In that set:

- an import whose module doesn't exist is an error.  Only the module part
  must exist; the names after ``import`` may be functions, so they are
  skipped if unresolved.  Modules written at install time
  (``GENERATED_MODULES``) are skipped.
- an untracked ``.py`` file is an error; any other untracked ``.py`` file is
  only a warning.
- a file with a ``SyntaxError`` is a failed file, even if it is only imported
  under ``try``/``except`` (its imports are not followed).

The check doesn't need pyNastran installed, so the result is the same locally
and on CI.  On CI (a clean checkout) an untracked file doesn't exist, so it
is reported as "not found" from the files that import it; locally it is
reported as untracked.

If ``REQUIRE_INIT_PY`` is set, a folder with a ``.py`` file but no
``__init__.py`` is also an error.

Missing imports, untracked needed files, failed files, and missing
``__init__.py`` files are each collected
(not raised as they are found), listed together in section 2 of the output,
then raised together as one ``RuntimeError`` at the end, one group per kind
(so CI stops and shows every problem in a single run).  The untracked files
in section 3 exclude the fatal ones in section 2.

Files with no ``def test_`` (e.g., ``test_op4.py``, ``test_gui.py``) are
command line runners, not unittest files; they are reported with a count of 0.

Untracked files come from ``git ls-files --others --exclude-standard``, so
files matched by ``.gitignore`` are not reported.  An untracked file that the
all_tests chain needs passes locally but fails on CI.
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

# modules written when pyNastran is installed (pip/pyInstaller), so they don't
# exist on CI, which runs this check on a checkout without installing
GENERATED_MODULES = {
    'pyNastran.version',
    'pyNastran._version',
}

# every folder under pyNastran/ with a .py file must have an __init__.py; a
# folder without one is an implicit namespace package, which setuptools,
# relative imports, and test discovery treat differently
REQUIRE_INIT_PY = False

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
    if os.path.isdir(base):
        # a folder without an __init__.py is an implicit namespace package,
        # which imports fine; it has no code to follow
        return base
    return None


def _is_traced(module: str) -> bool:
    """True if the last component of ``module`` starts with ``test`` or ``all_tests``."""
    last = module.split('.')[-1]
    return last.startswith('test') or last.startswith('all_tests')


def _parse(path: str) -> ast.Module:
    """Parses a Python file, ignoring invalid escape sequence warnings."""
    with open(path, encoding='utf-8', errors='replace') as file_obj:
        # some files have invalid escape sequences in strings
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', SyntaxWarning)
            return ast.parse(file_obj.read())


def _absolute_module(root: str, path: str, node: ast.ImportFrom) -> str | None:
    """
    Returns the absolute module name of ``from X import ...`` (or None).

    ``from .pixel_utils import a`` in ``pyNastran/gui/test/test_x.py``
    is ``pyNastran.gui.test.pixel_utils``.
    """
    if node.level == 0:
        return node.module
    rel_path = os.path.relpath(path, root).replace('\\', '/')
    package = rel_path.split('/')[:-1]  # drop the filename
    if node.level > 1:
        package = package[:-(node.level - 1)]
    if not package:
        return None
    parts = package + ([node.module] if node.module else [])
    return '.'.join(parts)


def _runs_functions(root: str, path: str) -> bool:
    """
    True if the function bodies of ``path`` run during the test run.

    Test files (``test*.py``, ``all_tests*.py``) and files in a ``test``
    folder (helpers such as ``utils.py``) are called by the tests, so their
    function-level imports run.  Library code may only use a function-level
    import on a path the tests never take (e.g., the
    ``pyNastran.dev.op2_vectorized3`` import in ``op2/writer/op2_writer.py``),
    so only its module-level imports are followed.
    """
    rel_path = os.path.relpath(path, root).replace('\\', '/')
    parts = rel_path.split('/')
    return (parts[-1].startswith(('test', 'all_tests')) or
            any(part == 'test' or part == 'tests' for part in parts[:-1]))


def _imported_modules(root: str, path: str, tree: ast.Module,
                      include_functions: bool) -> list[tuple[str, bool, int]]:
    """
    Lists the ``pyNastran`` modules imported by a file.

    Parameters
    ----------
    include_functions : bool
        also list imports inside ``def``/``lambda`` bodies (imports in
        ``try``/``if``/``with``/``class`` bodies are always listed, except
        ``if TYPE_CHECKING:`` bodies, which never run)

    Returns
    -------
    modules : list[tuple[str, bool, int]]
        (module, must_exist, lineno); ``must_exist`` is False for the names
        after ``from X import``, which may be functions/classes
    """
    modules: list[tuple[str, bool, int]] = []
    skip = () if include_functions else (ast.FunctionDef, ast.AsyncFunctionDef, ast.Lambda)
    stack: list[ast.AST] = [tree]
    while stack:
        node = stack.pop()
        if _is_type_checking(node):
            # ``if TYPE_CHECKING:`` imports never run; only the else branch can
            stack.extend(node.orelse)
            continue
        if isinstance(node, ast.ImportFrom):
            module = _absolute_module(root, path, node)
            if module is not None and module.startswith('pyNastran'):
                modules.append((module, True, node.lineno))
                modules.extend((f'{module}.{alias.name}', False, node.lineno)
                               for alias in node.names)
        elif isinstance(node, ast.Import):
            modules.extend((alias.name, True, node.lineno) for alias in node.names
                           if alias.name.startswith('pyNastran'))
        stack.extend(child for child in ast.iter_child_nodes(node)
                     if not isinstance(child, skip))
    modules.sort(key=lambda row: row[2])
    return modules


def _is_type_checking(node: ast.AST) -> bool:
    """True for ``if TYPE_CHECKING:`` and ``if typing.TYPE_CHECKING:``."""
    if not isinstance(node, ast.If):
        return False
    test = node.test
    return ((isinstance(test, ast.Name) and test.id == 'TYPE_CHECKING') or
            (isinstance(test, ast.Attribute) and test.attr == 'TYPE_CHECKING'))


def _follow_imports(root: str, path: str, seen: set[str], errors: list[str],
                    failed: list[str], needed: set[str]) -> None:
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
        imports that don't resolve to a file (appended in place; see
        ``_follow_needed``)
    failed : list[str]
        files that don't parse ("file:line: SyntaxError: msg"; appended in place)
    needed : set[str]
        normalized paths of every pyNastran file the traced files import,
        directly or indirectly (updated in place; see ``_follow_needed``)
    """
    if path in seen:
        return
    seen.add(path)
    _follow_needed(root, path, needed, errors, failed)
    if path in _failed_paths(root, failed):
        return
    tree = _parse(path)
    for module, _must_exist, _lineno in _imported_modules(root, path, tree,
                                                         include_functions=True):
        # unresolved imports are reported by _follow_needed
        if not _is_traced(module):
            continue
        module_path = _module_to_path(root, module)
        if module_path is not None and module_path.endswith('.py'):
            _follow_imports(root, os.path.normpath(module_path), seen, errors, failed,
                            needed)


def _failed_paths(root: str, failed: list[str]) -> set[str]:
    """Returns the normalized paths of the ``failed`` messages."""
    return {os.path.normpath(os.path.join(root, msg.split(':')[0])) for msg in failed}


def _syntax_error_message(root: str, path: str, error: SyntaxError) -> str:
    """Formats a ``SyntaxError`` as ``file:line: SyntaxError: msg``."""
    rel_path = os.path.relpath(path, root).replace('\\', '/')
    return f'{rel_path}:{error.lineno}: SyntaxError: {error.msg}'


def _follow_needed(root: str, path: str, needed: set[str], errors: list[str],
                   failed: list[str]) -> None:
    """
    Recursively adds every pyNastran file imported by ``path`` to ``needed``.

    Unlike ``_follow_imports``, all modules are followed (e.g., helpers such
    as ``pixel_utils.py``), including relative imports, but only the imports
    that run (see ``_runs_functions``).

    Notes
    -----
    An import whose module doesn't exist is an error (appended to
    ``errors``).  This is how an untracked file shows up on CI, where the
    checkout doesn't have it.  A file that doesn't parse is a failed file
    (appended to ``failed``); its imports are not followed.
    """
    if path in needed:
        return
    needed.add(path)
    try:
        tree = _parse(path)
    except SyntaxError as error:
        # fatal even if the import is under try/except: the file is broken
        failed.append(_syntax_error_message(root, path, error))
        return

    rel_path = os.path.relpath(path, root).replace('\\', '/')
    include_functions = _runs_functions(root, path)
    for module, must_exist, lineno in _imported_modules(root, path, tree, include_functions):
        module_path = _module_to_path(root, module)
        if module_path is None:
            if must_exist and module not in GENERATED_MODULES:
                errors.append(f'{rel_path}:{lineno}: {module} not found')
            continue
        if module_path.endswith('.py'):  # not a namespace package folder
            _follow_needed(root, os.path.normpath(module_path), needed, errors, failed)


def find_orphan_tests(root: str = PKG_ROOT) -> tuple[
        list[tuple[str, int]], list[str], list[str], set[str]]:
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
        imports whose file doesn't exist ("file:line: module not found")
    failed : list[str]
        needed files that don't parse ("file:line: SyntaxError: msg"), sorted
    needed : set[str]
        relative paths (forward slashes) of every pyNastran file the
        all_tests chain imports, directly or indirectly
    """
    pkg = os.path.join(root, 'pyNastran')
    seen: set[str] = set()
    errors: list[str] = []
    failed: list[str] = []
    needed_paths: set[str] = set()
    for top in TOP_LEVEL_TESTS:
        _follow_imports(root, os.path.normpath(os.path.join(pkg, top)), seen, errors,
                        failed, needed_paths)
    failed.sort()
    needed = {os.path.relpath(path, root).replace('\\', '/') for path in needed_paths}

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
    return orphans, errors, failed, needed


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


def find_missing_init_py(root: str = PKG_ROOT) -> list[str]:
    """
    Finds folders under ``root/pyNastran`` with a ``.py`` file but no ``__init__.py``.

    Parameters
    ----------
    root : str
        the repository root (the folder containing the ``pyNastran`` package)

    Returns
    -------
    folders : list[str]
        relative paths (forward slashes), sorted; ``__pycache__`` is skipped
    """
    folders = []
    for dirpath, dirnames, filenames in os.walk(os.path.join(root, 'pyNastran')):
        dirnames[:] = [name for name in dirnames
                       if name != '__pycache__' and not name.startswith('.')]
        if '__init__.py' in filenames:
            continue
        if any(filename.endswith('.py') for filename in filenames):
            folders.append(os.path.relpath(dirpath, root).replace('\\', '/'))
    folders.sort()
    return folders


def main() -> None:
    """Command line interface."""
    parser = argparse.ArgumentParser(
        description='Lists test_*.py files not reachable from pyNastran/all_tests.py, '
                    'files that make all_tests.py fail, and .py files not tracked by git')
    parser.add_argument('--root', default=PKG_ROOT,
                        help='repository root containing the pyNastran package')
    args = parser.parse_args()

    tops = ' / '.join(f'pyNastran/{top}' for top in TOP_LEVEL_TESTS)
    orphans, errors, failed, needed = find_orphan_tests(args.root)
    untracked = find_untracked_py_files(args.root)
    untracked_needed = [rel_path for rel_path in untracked if rel_path in needed]
    missing_init = find_missing_init_py(args.root) if REQUIRE_INIT_PY else []

    # 1) test files that all_tests doesn't run
    print(f'1) test_*.py files NOT imported by {tops} (directly or via a child all_tests):')
    if orphans:
        print('ntests  path')
        for rel_path, ntests in orphans:
            print(f'{ntests:6d}  {rel_path}')
    print(f'{len(orphans)} test files not run by all_tests.py')

    # 2) files that make the all_tests chain fail (fatal)
    fatal = (
        [f'{error}  (import not found)' for error in errors] +
        [f'{rel_path}  (untracked, but imported by the all_tests chain)'
         for rel_path in untracked_needed] +
        [f'{error}  (failed file)' for error in failed] +
        [f'{folder}/__init__.py  (missing)' for folder in missing_init])
    print('')
    print('2) files that cause a fatal (all_tests.py will fail on CI):')
    for line in fatal:
        print(f'        {line}')
    print(f'{len(fatal)} fatal files')

    # 3) untracked files that aren't fatal (the fatal ones are only listed in 2)
    untracked_other = [rel_path for rel_path in untracked if rel_path not in needed]
    print('')
    print('3) other .py files NOT tracked by git (not git added):')
    for rel_path in untracked_other:
        print(f'        {rel_path}')
    print(f'{len(untracked_other)} untracked .py files')

    if untracked_other:
        print(f'\nWARNING: {len(untracked_other)} untracked .py file(s) '
              '(git add, delete, or add to .gitignore)')

    # every kind of error is reported together, so one CI run shows all of them
    sections = []
    if errors:
        sections.append(f'{len(errors)} import(s) not found '
                        '(all_tests.py will raise ImportError):\n  ' + '\n  '.join(errors))
    if untracked_needed:
        sections.append(f'{len(untracked_needed)} untracked file(s) imported by the '
                        'all_tests chain (CI will raise ImportError):\n  '
                        + '\n  '.join(untracked_needed))
    if failed:
        sections.append(f'{len(failed)} failed file(s) that do not parse '
                        '(CI will raise SyntaxError):\n  ' + '\n  '.join(failed))
    if missing_init:
        sections.append(f'{len(missing_init)} folder(s) with .py files but no '
                        '__init__.py (add an empty one):\n  ' + '\n  '.join(missing_init))
    if sections:
        raise RuntimeError('\n'.join(sections))


if __name__ == '__main__':  # pragma: no cover
    main()
