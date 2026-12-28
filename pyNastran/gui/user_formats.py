"""
User-defined pyNastranGUI formats.

A user can add (or override) a format in ``CLASS_MAP`` without editing
pyNastran by listing it in ``~/pynastrangui_formats.json``::

    # pyNastranGUI user-defined formats
    # '#' starts a comment (outside of a quoted string)
    {
        # name used by "pyNastranGUI -f cart3d model.tri"
        "cart3d": {
            # a *.py file or a dotted module name (pyNastran.converters.cart3d.cart3d_io)
            "path": "C:/work/code/pyNastran/pyNastran/converters/cart3d/cart3d_io.py",
            "class": "Cart3dIO",
            # optional; used to guess the format from the file extension
            "extensions": [".tri", ".triq"]
        },
        # a directory: every *.py file in it is loaded (not recursive; files
        # starting with '_' or 'test_' are skipped).  The format names come from
        # the get_<name>_wildcard_geometry_results_functions methods, so the
        # entry name is only a label; "class" is optional and "extensions" is ignored
        "my_formats": {
            "path": "C:/work/my_formats",
            "class": ""
        }
    }

The class must follow the standard pyNastranGUI format interface
(``__init__(self, gui)`` and
``get_<name>_wildcard_geometry_results_functions()``).

defines:
 - USER_FORMATS_FILENAME
 - strip_json_comments(text)
 - read_user_formats(filename=None, log=None)
 - write_user_formats(user_formats, filename=None)
 - load_user_format_classes(user_formats, log)
 - load_directory_format_classes(name, dirname, class_name, log)
 - find_directory_py_files(dirname)
 - get_user_format_names(user_formats)
 - add_plugin_dir_to_sys_path(dirname)
 - is_file_path(path)
 - load_module_class(module_name, class_name, log)
 - load_plugin_module(module_name, plugin_file, log)
 - load_plugin_class(module_name, plugin_file, class_name, log)

"""
import os
import re
import sys
import json
import importlib
import importlib.util
from types import ModuleType
from typing import Optional, Any

from cpylog import SimpleLogger

USER_FORMATS_FILENAME = os.path.join(os.path.expanduser('~'), 'pynastrangui_formats.json')
UserFormats = dict[str, dict[str, Any]]


def strip_json_comments(text: str) -> str:
    """
    Removes ``#`` comments from a JSON string.

    Parameters
    ----------
    text : str
        the JSON text with comments

    Returns
    -------
    text2 : str
        the JSON text without comments

    Notes
    -----
    A ``#`` inside a double-quoted string (e.g., a path with a ``#``)
    is not a comment.  Line breaks are kept, so json error line numbers
    still match the original file.

    """
    out: list[str] = []
    in_string = False
    is_escaped = False
    in_comment = False
    for char in text:
        if in_comment:
            if char == '\n':
                in_comment = False
                out.append(char)
            continue
        if in_string:
            if is_escaped:
                is_escaped = False
            elif char == '\\':
                is_escaped = True
            elif char == '"':
                in_string = False
        elif char == '"':
            in_string = True
        elif char == '#':
            in_comment = True
            continue
        out.append(char)
    return ''.join(out)


def _format_error(filename: str, name: str, msg: str) -> str:
    return f'{filename}: user format {name!r} {msg}'


def read_user_formats(filename: Optional[str]=None,
                      log: Optional[SimpleLogger]=None) -> UserFormats:
    """
    Reads the user-defined formats file.

    Parameters
    ----------
    filename : str; default=None -> USER_FORMATS_FILENAME
        the json file (``#`` comments are allowed)
    log : SimpleLogger; default=None
        logs invalid entries; None -> invalid entries are silently skipped

    Returns
    -------
    user_formats : dict[str, dict[str, Any]]
        name -> {'path': str, 'class': str, 'extensions': list[str]}
        The name is lowercased.  A missing file returns {}.
        'class' may be '' for a directory.

    Notes
    -----
    A bad file/entry is logged and skipped rather than raised, so a typo
    in the json doesn't keep the GUI from opening.

    """
    if filename is None:
        filename = USER_FORMATS_FILENAME
    if not os.path.exists(filename):
        return {}

    with open(filename, 'r', encoding='utf-8') as json_file:
        text = json_file.read()
    text = strip_json_comments(text)
    if not text.strip():
        # everything is commented out
        return {}
    try:
        data = json.loads(text)
    except json.JSONDecodeError as error:
        # don't crash the gui on a typo; tell the user and move on
        if log is not None:
            log.error(f'{filename}: invalid json; {error}\n'
                      'Note: backslashes in paths must be doubled (or use /)')
        return {}

    if not isinstance(data, dict):
        if log is not None:
            log.error(f'{filename}: expected a dictionary of formats; got {type(data).__name__}')
        return {}

    user_formats: UserFormats = {}
    for name, value in data.items():
        name_lower = name.strip().lower()
        if not isinstance(value, dict):
            if log is not None:
                log.error(_format_error(filename, name, 'must be a dictionary with "path" and "class"'))
            continue
        path = value.get('path', '')
        class_name = value.get('class', '')
        extensions = value.get('extensions', [])
        if isinstance(extensions, str):
            extensions = [extensions]
        if not isinstance(path, str) or not path.strip():
            if log is not None:
                log.error(_format_error(filename, name, 'is missing "path"'))
            continue
        if not isinstance(class_name, str):
            class_name = ''
        if not class_name.strip() and not os.path.isdir(path.strip()):
            # a directory finds its own classes
            if log is not None:
                log.error(_format_error(filename, name, 'is missing "class"'))
            continue
        user_formats[name_lower] = {
            'path': path.strip(),
            'class': class_name.strip(),
            'extensions': _clean_extensions(extensions),
        }
    return user_formats


def _clean_extensions(extensions: list[str]) -> list[str]:
    """'tri' -> '.tri'; lowercased"""
    out = []
    for ext in extensions:
        ext = str(ext).strip().lower()
        if not ext:
            continue
        if not ext.startswith('.'):
            ext = '.' + ext
        out.append(ext)
    return out


def write_user_formats(user_formats: UserFormats,
                       filename: Optional[str]=None) -> None:
    """
    Writes the user-defined formats file.

    Parameters
    ----------
    user_formats : dict[str, dict[str, Any]]
        name -> {'path': str, 'class': str, 'extensions': list[str]}
    filename : str; default=None -> USER_FORMATS_FILENAME
        the json file

    Notes
    -----
    Comments in an existing file are not preserved (a header is written).

    """
    if filename is None:
        filename = USER_FORMATS_FILENAME
    data = {}
    for name, value in user_formats.items():
        data[name.strip().lower()] = {
            'path': value['path'],
            'class': value['class'],
            'extensions': _clean_extensions(value.get('extensions', [])),
        }
    header = (
        '# pyNastranGUI user-defined formats\n'
        '# "#" starts a comment; a user format overwrites a built-in format with the same name\n'
        '# name: {"path": <*.py file or dotted.module>, "class": <class name>, "extensions": [".ext"]}\n'
        '# a directory path loads every *.py file in it ("class": "" -> all format classes)\n'
    )
    with open(filename, 'w', encoding='utf-8') as json_file:
        json_file.write(header)
        json.dump(data, json_file, indent=4)
        json_file.write('\n')


def is_file_path(path: str) -> bool:
    """a *.py file (vs. a dotted module name)"""
    return path.lower().endswith('.py') or '/' in path or '\\' in path


def load_user_format_classes(user_formats: UserFormats,
                             log: SimpleLogger) -> dict[str, type]:
    """
    Imports the user-defined format classes.

    Parameters
    ----------
    user_formats : dict[str, dict[str, Any]]
        the output from ``read_user_formats``
    log : SimpleLogger
        logs failed imports

    Returns
    -------
    class_map : dict[str, type]
        name -> class; failed imports are skipped.  A directory adds one
        format per class (see ``load_directory_format_classes``).

    Notes
    -----
    A ``*.py`` file is loaded as module ``pynastrangui_user_format_<name>``,
    so it must use absolute imports (no ``from .foo import bar``).  Its
    directory is put on ``sys.path`` (see ``add_plugin_dir_to_sys_path``).

    """
    class_map: dict[str, type] = {}
    for name, value in user_formats.items():
        path = value['path']
        class_name = value['class']
        if os.path.isdir(path):
            dir_class_map = load_directory_format_classes(name, path, class_name, log)
            for fmt, cls in dir_class_map.items():
                if fmt in class_map:
                    log.warning(f'user format {fmt!r} from {path} is already defined; skipping')
                    continue
                class_map[fmt] = cls
            continue
        if is_file_path(path):
            if not os.path.exists(path):
                log.error(f'user format {name!r}: {path} does not exist')
                continue
            module_name = f'pynastrangui_user_format_{name}'
            add_plugin_dir_to_sys_path(os.path.dirname(path))
            cls = load_plugin_class(module_name, path, class_name, log)
        else:
            cls = load_module_class(path, class_name, log)
        if cls is None:
            continue
        geom_results_funcs = f'get_{name}_wildcard_geometry_results_functions'
        if not hasattr(cls, geom_results_funcs):
            log.error(f'user format {name!r}: class {class_name} is missing '
                      f'{geom_results_funcs}()')
            continue
        class_map[name] = cls
    return class_map


def _is_imported_from_dir(module_name: str, filename: str, dirname: str) -> bool:
    """
    Was the module imported through ``dirname`` on ``sys.path``
    (``helpers`` -> dirname/helpers.py, ``pkg.mod`` -> dirname/pkg/mod.py)?

    A module that is only located in ``dirname`` but was imported through
    another path (e.g., ``pyNastran.converters.cart3d.cart3d_io`` when a
    tool lives in ``.../cart3d``) is not; dropping it would duplicate its
    classes.  ``dirname`` is normcased/absolute.
    """
    filename = os.path.normcase(os.path.abspath(filename))
    base = os.path.join(dirname, *os.path.normcase(module_name).split('.'))
    return filename in (base + '.py', os.path.join(base, '__init__.py'))


def add_plugin_dir_to_sys_path(dirname: str) -> None:
    """
    Lets a user tool/format import the modules next to it
    (``import my_helpers`` for ``my_helpers.py`` in the same directory).

    Parameters
    ----------
    dirname : str
        the directory of the *.py file (or the user tool/format directory)

    Notes
    -----
    The directory is appended (not prepended) to ``sys.path``, so a helper
    can't shadow the standard library or an installed package (a helper
    with the same name as an installed module, e.g., ``utils.py``, loses).
    It stays on ``sys.path``, so imports inside a tool's functions work too.
    The helper modules already imported from the directory are dropped
    from ``sys.modules`` (the ``pynastrangui_user_*`` tool/format modules
    are kept), so Reload Tools re-imports edited helpers.  Helpers are
    imported normally (``__pycache__`` is used), so a same-size edit within
    the same second as the last import can be missed (see
    ``load_plugin_module``).
    User tools/formats are not part of pyNastran and can import any
    installed package.
    """
    dirname = os.path.normcase(os.path.abspath(dirname))
    if dirname not in (os.path.normcase(os.path.abspath(path)) for path in sys.path if path):
        sys.path.append(dirname)
    for module_name, module in list(sys.modules.items()):
        if module_name.startswith('pynastrangui_user_'):
            continue
        filename = getattr(module, '__file__', None)
        if filename and _is_imported_from_dir(module_name, filename, dirname):
            sys.modules.pop(module_name, None)
    # a helper file added since the last import is found
    importlib.invalidate_caches()


GEOM_RESULTS_FUNCS_REGEX = re.compile(r'^get_(\w+)_wildcard_geometry_results_functions$')


def find_directory_py_files(dirname: str) -> list[str]:
    """
    Gets the plugin files in a directory (user tools/formats).

    Returns
    -------
    filenames : list[str]
        the sorted ``*.py`` file names (not paths); subdirectories and files
        starting with ``_`` or ``test_`` are skipped
    """
    return sorted(
        filename for filename in os.listdir(dirname)
        if filename.lower().endswith('.py') and not filename.startswith(('_', 'test_')) and
        os.path.isfile(os.path.join(dirname, filename)))


GEOM_RESULTS_DEF_REGEX = re.compile(
    r'^\s*def\s+get_(\w+)_wildcard_geometry_results_functions\s*\(', re.MULTILINE)


def get_user_format_names(user_formats: UserFormats) -> list[str]:
    """
    Gets the format names without importing anything (for the command line).

    A *.py/dotted-module entry is its name; a directory entry is the
    ``get_<fmt>_wildcard_geometry_results_functions`` names found in the
    source of its files.

    Notes
    -----
    The directory scan is a text search, so it can list a format that
    fails to import (it's logged when the GUI loads it).
    """
    names: list[str] = []
    for name, value in user_formats.items():
        path = value['path']
        if not os.path.isdir(path):
            names.append(name)
            continue
        for filename in find_directory_py_files(path):
            with open(os.path.join(path, filename), 'r', encoding='utf-8',
                      errors='replace') as py_file:
                source = py_file.read()
            names.extend(fmt.lower() for fmt in GEOM_RESULTS_DEF_REGEX.findall(source))
    return list(dict.fromkeys(names))


def load_directory_format_classes(name: str, dirname: str, class_name: str,
                                  log: SimpleLogger) -> dict[str, type]:
    """
    Imports the format classes from every ``*.py`` file in a directory.

    Parameters
    ----------
    name : str
        the user format entry name (a label; used in the module names)
    dirname : str
        the directory
    class_name : str
        '' -> every class defined in each file with a
        ``get_<fmt>_wildcard_geometry_results_functions`` method;
        otherwise that class in each file (a file without it is skipped)
    log : SimpleLogger
        logs failed imports

    Returns
    -------
    class_map : dict[str, type]
        format name (lowercase ``<fmt>`` from the method name) -> class

    Notes
    -----
    Each file is loaded as module ``pynastrangui_user_format_<name>_<stem>``
    and must use absolute imports.  A class imported into a file is not
    picked up (its ``__module__`` is the other file), so a format class can
    subclass another without being found twice.  A class with several
    ``get_*_wildcard_geometry_results_functions`` methods adds each format.
    The entry's extensions are not used (they can't be assigned to a format).

    The directory is put on ``sys.path`` (see ``add_plugin_dir_to_sys_path``),
    so a format can import a helper file in it (e.g., ``_helpers.py``).
    """
    class_map: dict[str, type] = {}
    add_plugin_dir_to_sys_path(dirname)
    filenames = find_directory_py_files(dirname)
    if not filenames:
        log.warning(f'user format {name!r}: no *.py files in {dirname}')
    for filename in filenames:
        stem = os.path.splitext(filename)[0]
        plugin_file = os.path.join(dirname, filename)
        module_name = f'pynastrangui_user_format_{name}_{stem}'
        module = load_plugin_module(module_name, plugin_file, log)
        if module is None:
            continue
        if class_name:
            cls = getattr(module, class_name, None)
            if cls is None:
                log.warning(f'user format {name!r}: class {class_name} not found in {plugin_file}')
                continue
            classes = [cls]
        else:
            classes = [obj for obj in vars(module).values()
                       if isinstance(obj, type) and obj.__module__ == module_name]
        nformats = 0
        for cls in classes:
            for attr_name in dir(cls):
                match = GEOM_RESULTS_FUNCS_REGEX.match(attr_name)
                if match is None:
                    continue
                fmt = match.group(1).lower()
                if fmt in class_map:
                    log.warning(f'user format {fmt!r} in {plugin_file} is already defined; skipping')
                    continue
                class_map[fmt] = cls
                nformats += 1
        if nformats == 0:
            log.warning(f'user format {name!r}: no class with a '
                        f'get_<name>_wildcard_geometry_results_functions method in {plugin_file}')
    return class_map


def load_module_class(module_name: str, class_name: str,
                       log: SimpleLogger) -> Optional[type]:
    """imports class_name from a dotted module (e.g., pyNastran.converters.cart3d.cart3d_io)"""
    try:
        module = importlib.import_module(module_name)
    except Exception as error:
        # any error in the user's module (ImportError, SyntaxError, ...)
        # shouldn't take down the gui
        log.warning(f'Could not import {module_name}')
        log.warning(str(error))
        return None
    try:
        return getattr(module, class_name)
    except AttributeError:
        log.warning(f"Class '{class_name}' not found in {module_name}")
        return None


def load_plugin_module(module_name: str, plugin_file: str,
                       log: SimpleLogger) -> Optional[ModuleType]:
    """
    Executes a Python file as a module.

    Parameters
    ----------
    module_name : str
        the name in ``sys.modules``
    plugin_file : str
        the *.py file
    log : SimpleLogger
        logs a failed load

    Returns
    -------
    module : ModuleType | None
        None if the file failed to load

    Notes
    -----
    The source is compiled directly instead of ``spec.loader.exec_module``.
    The loader validates ``__pycache__`` by mtime (whole seconds) and file
    size, so a same-size edit within the same second (e.g., Reload Tools
    after a quick edit) would silently re-run the stale bytecode.
    Compatible with Python 3.5-3.15+ (avoids deprecated load_module).
    """
    # 1. Generate the module metadata (spec)
    spec = importlib.util.spec_from_file_location(module_name, plugin_file)
    if spec is None or spec.loader is None:
        log.warning(f"Could not load spec for {plugin_file}")
        return None

    # 2. Create the empty module object
    module = importlib.util.module_from_spec(spec)

    # 3. Register it in sys.modules so internal imports work correctly
    sys.modules[module_name] = module

    try:
        # 4. Execute the file contents to populate the module
        #    (bypasses __pycache__; see Notes)
        with open(plugin_file, 'rb') as py_file:
            source = py_file.read()
        code = compile(source, plugin_file, 'exec')
        exec(code, module.__dict__)
    except Exception as error:
        # Clean up sys.modules if the plugin has a syntax/runtime error on load
        sys.modules.pop(module_name, None)
        log.warning(f"Could not load module for {plugin_file}")
        log.warning(str(error))
        return None
    return module


def load_plugin_class(module_name: str, plugin_file: str, class_name: str,
                      log: SimpleLogger) -> Optional[type]:
    """Dynamically loads a Python file and returns a specific class from it
    (see ``load_plugin_module``)."""
    module = load_plugin_module(module_name, plugin_file, log)
    if module is None:
        return None
    try:
        my_class = getattr(module, class_name)
    except AttributeError as error:
        log.warning(f"Class '{class_name}' not found in {plugin_file}")
        log.warning(str(error))
        return None
    return my_class
