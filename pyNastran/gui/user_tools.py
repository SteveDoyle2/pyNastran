"""
User-defined pyNastranGUI tools (plugins).

A user can add tools to the Tools menu without editing pyNastran or
writing an installable package by listing them in
``~/pynastrangui_tools.json``::

    # pyNastranGUI user-defined tools
    # '#' starts a comment (outside of a quoted string)
    {
        "my_tool": {
            # a *.py file or a dotted module name (my_package.my_tool)
            "path": "C:/work/my_tool.py",
            # a pyNastran.gui.plugins.module.Module subclass
            "class": "MyTool",
            # optional; false -> not loaded (default=true)
            "enabled": true
        },
        "my_tools": {
            # a directory: every *.py file in it is loaded
            # (not recursive; files starting with '_' or 'test_' are skipped,
            # so helpers can go in _helpers.py; "import _helpers" works since
            # the directory is put on sys.path)
            "path": "C:/work/my_tools",
            # optional for a directory; blank -> every Module subclass
            # defined in each file
            "class": ""
        }
    }

The class is created with ``MyTool(gui)``; the tools from
``get_tools_checkables()`` go in the Tools menu and
``post_load_geometry()`` is called after every geometry load::

    from pyNastran.gui.plugins.module import Module

    class MyTool(Module):
        def get_tools_checkables(self):
            tools = [
                # (name, menu text, icon, shortcut, tip, func)
                ('my_tool', 'My Tool...', '', None, 'does a thing', self.on_my_tool),
            ]
            return tools, {}

        def on_my_tool(self) -> None:
            self.gui.log_info(f'nelements = {self.gui.nelements}')

``self.preferences`` holds every GUI preference (e.g., 'font_size').
``get_on_update()`` must return the callback the GUI calls with the
preferences when they change (default: ``Module.on_update``).  Make
windows with ``self.window = self.add_window(MyWindow(self.gui))`` so they
use (and follow) the GUI font size::

        def on_my_window(self) -> None:
            if self.window is None:
                self.window = self.add_window(MyWindow(self.gui))
            self.window.show()

        def on_update(self, preferences: dict) -> None:
            super().on_update(preferences)  # stores them; sets the window fonts
            self.colormap = preferences['colormap']

Installed packages can register the same class with an entry point
instead (see ``MainWindow._load_entry_point_plugins``).

defines:
 - USER_TOOLS_FILENAME
 - read_user_tools(filename=None, log=None)
 - write_user_tools(user_tools, filename=None)
 - add_user_tool(name, path, class_name, filename=None, log=None)
 - remove_user_tool(name, path, filename=None, log=None)
 - load_user_tool_classes(user_tools, log)
 - load_directory_tool_classes(name, dirname, class_name, log)

"""
import os
import json
from typing import Optional, Any

from cpylog import SimpleLogger
from pyNastran.gui.plugins.module import Module
from pyNastran.gui.user_formats import (
    strip_json_comments, is_file_path, load_module_class, load_plugin_class,
    load_plugin_module, find_directory_py_files, add_plugin_dir_to_sys_path)

USER_TOOLS_FILENAME = os.path.join(os.path.expanduser('~'), 'pynastrangui_tools.json')
UserTools = dict[str, dict[str, Any]]


def _tool_error(filename: str, name: str, msg: str) -> str:
    return f'{filename}: user tool {name!r} {msg}'


def read_user_tools(filename: Optional[str]=None,
                    log: Optional[SimpleLogger]=None) -> UserTools:
    """
    Reads the user-defined tools file.

    Parameters
    ----------
    filename : str; default=None -> USER_TOOLS_FILENAME
        the json file (``#`` comments are allowed)
    log : SimpleLogger; default=None
        logs invalid entries; None -> invalid entries are silently skipped

    Returns
    -------
    user_tools : dict[str, dict[str, Any]]
        name -> {'path': str, 'class': str, 'enabled': bool}
        A missing file returns {}.  'class' may be '' for a directory.

    Notes
    -----
    A bad file/entry is logged and skipped rather than raised, so a typo
    in the json doesn't keep the GUI from opening.

    """
    if filename is None:
        filename = USER_TOOLS_FILENAME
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
            log.error(f'{filename}: expected a dictionary of tools; got {type(data).__name__}')
        return {}

    user_tools: UserTools = {}
    for name, value in data.items():
        name = name.strip()
        if not isinstance(value, dict):
            if log is not None:
                log.error(_tool_error(filename, name, 'must be a dictionary with "path" and "class"'))
            continue
        path = value.get('path', '')
        class_name = value.get('class', '')
        enabled = value.get('enabled', True)
        if not isinstance(path, str) or not path.strip():
            if log is not None:
                log.error(_tool_error(filename, name, 'is missing "path"'))
            continue
        path = path.strip()
        if not isinstance(class_name, str):
            class_name = ''
        class_name = class_name.strip()
        if not class_name and not os.path.isdir(path):
            # a directory finds its own classes
            if log is not None:
                log.error(_tool_error(filename, name, 'is missing "class"'))
            continue
        if not isinstance(enabled, bool):
            if log is not None:
                log.error(_tool_error(filename, name, f'"enabled" must be true/false; got {enabled!r}'))
            continue
        user_tools[name] = {'path': path, 'class': class_name, 'enabled': enabled}
    return user_tools


def write_user_tools(user_tools: UserTools,
                     filename: Optional[str]=None) -> None:
    """
    Writes the user-defined tools file.

    Parameters
    ----------
    user_tools : dict[str, dict[str, Any]]
        name -> {'path': str, 'class': str[, 'enabled': bool]}
    filename : str; default=None -> USER_TOOLS_FILENAME
        the json file

    Notes
    -----
    Comments in an existing file are not preserved (a header is written).

    """
    if filename is None:
        filename = USER_TOOLS_FILENAME
    data = {name.strip(): {'path': value['path'], 'class': value['class'],
                           'enabled': value.get('enabled', True)}
            for name, value in user_tools.items()}
    header = (
        '# pyNastranGUI user-defined tools (Tools menu)\n'
        '# "#" starts a comment\n'
        '# name: {"path": <*.py file or dotted.module>, '
        '"class": <pyNastran.gui.plugins.module.Module subclass>, '
        '"enabled": <true/false>}\n'
        '# a directory path loads every *.py file in it ("class": "" -> all Module subclasses)\n'
    )
    with open(filename, 'w', encoding='utf-8') as json_file:
        json_file.write(header)
        json.dump(data, json_file, indent=4)
        json_file.write('\n')


def _same_path(path1: str, path2: str) -> bool:
    """file paths compare normalized; dotted module names exactly"""
    if is_file_path(path1) and is_file_path(path2):
        return (os.path.normcase(os.path.abspath(path1)) ==
                os.path.normcase(os.path.abspath(path2)))
    return path1 == path2


def add_user_tool(name: str, path: str, class_name: str,
                  filename: Optional[str]=None,
                  log: Optional[SimpleLogger]=None) -> bool:
    """
    Adds (or enables/updates) one tool in the user-defined tools file

    Parameters
    ----------
    name : str
        the tool name
    path : str
        a *.py file or directory (stored as an absolute path), or a dotted
        module name
    class_name : str
        the :class:`pyNastran.gui.plugins.module.Module` subclass
    filename : str; default=None -> USER_TOOLS_FILENAME
        the json file (made if it doesn't exist)
    log : SimpleLogger; default=None
        logs invalid entries of the existing file

    Returns
    -------
    is_written : bool
        False if the same enabled entry is already there

    Raises
    ------
    ValueError
        ``name`` is already a tool with a different path (it's not
        overwritten)

    Notes
    -----
    The file is rewritten, so its comments are lost (see
    ``write_user_tools``).
    """
    if is_file_path(path):
        path = os.path.abspath(path)
    user_tools = read_user_tools(filename, log=log)
    old = user_tools.get(name)
    if old is not None:
        if not _same_path(old['path'], path):
            raise ValueError(f'user tool {name!r} is already {old["path"]!r}; '
                             f'not replacing it with {path!r}')
        if old['class'] == class_name and old.get('enabled', True):
            return False
    user_tools[name] = {'path': path, 'class': class_name, 'enabled': True}
    write_user_tools(user_tools, filename)
    return True


def remove_user_tool(name: str, path: str,
                     filename: Optional[str]=None,
                     log: Optional[SimpleLogger]=None) -> bool:
    """
    Removes one tool from the user-defined tools file if it points at ``path``

    Parameters
    ----------
    name : str
        the tool name
    path : str
        the tool's *.py file/directory/module; a tool with the same name
        and another path is kept
    filename : str; default=None -> USER_TOOLS_FILENAME
        the json file
    log : SimpleLogger; default=None
        logs invalid entries of the existing file

    Returns
    -------
    is_removed : bool
    """
    user_tools = read_user_tools(filename, log=log)
    old = user_tools.get(name)
    if old is None or not _same_path(old['path'], path):
        return False
    del user_tools[name]
    write_user_tools(user_tools, filename)
    return True


def load_user_tool_classes(user_tools: UserTools,
                           log: SimpleLogger) -> dict[str, type]:
    """
    Imports the user-defined tool classes.

    Parameters
    ----------
    user_tools : dict[str, dict[str, Any]]
        the output from ``read_user_tools``
    log : SimpleLogger
        logs failed imports

    Returns
    -------
    class_map : dict[str, type]
        name -> class; failed imports and disabled tools are skipped.
        A directory adds ``<name>/<file stem>.<class>`` for each class
        (see ``load_directory_tool_classes``).

    Notes
    -----
    A ``*.py`` file is loaded as module ``pynastrangui_user_tool_<name>``
    and is re-executed on every call, so "Reload Tools" picks up edits.
    It must use absolute imports (no ``from .foo import bar``).  Its
    directory is put on ``sys.path``, so it can import the files next to it
    (see ``add_plugin_dir_to_sys_path``); a tool can import any installed package.
    A dotted module is only imported once (Python caches it), so edits
    to it require a restart.

    """
    class_map: dict[str, type] = {}
    for name, value in user_tools.items():
        if not value.get('enabled', True):
            continue
        path = value['path']
        class_name = value['class']
        if os.path.isdir(path):
            class_map.update(load_directory_tool_classes(name, path, class_name, log))
            continue
        if is_file_path(path):
            if not os.path.exists(path):
                log.error(f'user tool {name!r}: {path} does not exist')
                continue
            module_name = f'pynastrangui_user_tool_{name}'
            add_plugin_dir_to_sys_path(os.path.dirname(path))
            cls = load_plugin_class(module_name, path, class_name, log)
        else:
            cls = load_module_class(path, class_name, log)
        if cls is None:
            continue
        if not hasattr(cls, 'get_tools_checkables'):
            log.error(f'user tool {name!r}: class {class_name} is missing '
                      'get_tools_checkables(); subclass pyNastran.gui.plugins.module.Module')
            continue
        class_map[name] = cls
    return class_map


def load_directory_tool_classes(name: str, dirname: str, class_name: str,
                                log: SimpleLogger) -> dict[str, type]:
    """
    Imports the tool classes from every ``*.py`` file in a directory.

    Parameters
    ----------
    name : str
        the user tool name (prefix of the plugin names)
    dirname : str
        the directory
    class_name : str
        '' -> every :class:`pyNastran.gui.plugins.module.Module` subclass
        defined in each file; otherwise that class in each file
        (a file without it is skipped)
    log : SimpleLogger
        logs failed imports

    Returns
    -------
    class_map : dict[str, type]
        ``<name>/<file stem>.<class>`` -> class (sorted by file name)

    Notes
    -----
    Files starting with ``_`` or ``test_`` are skipped and subdirectories
    are not searched, so helpers can live in a ``_helpers.py`` file.
    Each file is loaded as module ``pynastrangui_user_tool_<name>_<stem>``
    (re-executed on Reload Tools) and must use absolute imports.
    A class imported into a file (e.g., ``Module`` or another file's tool)
    is not picked up, since its ``__module__`` is the other file.

    The directory is put on ``sys.path`` (see ``add_plugin_dir_to_sys_path``),
    so a tool can import a helper file in it (e.g., ``_helpers.py``), and
    Reload Tools re-imports edited helpers.
    """
    class_map: dict[str, type] = {}
    add_plugin_dir_to_sys_path(dirname)
    filenames = find_directory_py_files(dirname)
    if not filenames:
        log.warning(f'user tool {name!r}: no *.py files in {dirname}')
    for filename in filenames:
        stem = os.path.splitext(filename)[0]
        plugin_file = os.path.join(dirname, filename)
        module_name = f'pynastrangui_user_tool_{name}_{stem}'
        module = load_plugin_module(module_name, plugin_file, log)
        if module is None:
            continue
        if class_name:
            cls = getattr(module, class_name, None)
            if cls is None:
                log.warning(f'user tool {name!r}: class {class_name} not found in {plugin_file}')
                continue
            if not hasattr(cls, 'get_tools_checkables'):
                log.error(f'user tool {name!r}: class {class_name} in {plugin_file} is missing '
                          'get_tools_checkables(); subclass pyNastran.gui.plugins.module.Module')
                continue
            classes = [cls]
        else:
            classes = [
                obj for obj in vars(module).values()
                if isinstance(obj, type) and issubclass(obj, Module) and
                obj.__module__ == module_name]
            if not classes:
                log.warning(f'user tool {name!r}: no Module subclass in {plugin_file}')
        for cls in classes:
            class_map[f'{name}/{stem}.{cls.__name__}'] = cls
    return class_map
