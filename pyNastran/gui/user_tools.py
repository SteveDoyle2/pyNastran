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
            "class": "MyTool"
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

Installed packages can register the same class with an entry point
instead (see ``MainWindow._load_entry_point_plugins``).

defines:
 - USER_TOOLS_FILENAME
 - read_user_tools(filename=None, log=None)
 - write_user_tools(user_tools, filename=None)
 - load_user_tool_classes(user_tools, log)

"""
import os
import json
from typing import Optional, Any

from cpylog import SimpleLogger
from pyNastran.gui.user_formats import (
    strip_json_comments, is_file_path, load_module_class, load_plugin_class)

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
        name -> {'path': str, 'class': str}
        A missing file returns {}.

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
        if not isinstance(path, str) or not path.strip():
            if log is not None:
                log.error(_tool_error(filename, name, 'is missing "path"'))
            continue
        if not isinstance(class_name, str) or not class_name.strip():
            if log is not None:
                log.error(_tool_error(filename, name, 'is missing "class"'))
            continue
        user_tools[name] = {'path': path.strip(), 'class': class_name.strip()}
    return user_tools


def write_user_tools(user_tools: UserTools,
                     filename: Optional[str]=None) -> None:
    """
    Writes the user-defined tools file.

    Parameters
    ----------
    user_tools : dict[str, dict[str, Any]]
        name -> {'path': str, 'class': str}
    filename : str; default=None -> USER_TOOLS_FILENAME
        the json file

    Notes
    -----
    Comments in an existing file are not preserved (a header is written).

    """
    if filename is None:
        filename = USER_TOOLS_FILENAME
    data = {name.strip(): {'path': value['path'], 'class': value['class']}
            for name, value in user_tools.items()}
    header = (
        '# pyNastranGUI user-defined tools (Tools menu)\n'
        '# "#" starts a comment\n'
        '# name: {"path": <*.py file or dotted.module>, '
        '"class": <pyNastran.gui.plugins.module.Module subclass>}\n'
    )
    with open(filename, 'w', encoding='utf-8') as json_file:
        json_file.write(header)
        json.dump(data, json_file, indent=4)
        json_file.write('\n')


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
        name -> class; failed imports are skipped

    Notes
    -----
    A ``*.py`` file is loaded as module ``pynastrangui_user_tool_<name>``
    and is re-executed on every call, so "Reload Tools" picks up edits.
    It must use absolute imports (no ``from .foo import bar``).
    A dotted module is only imported once (Python caches it), so edits
    to it require a restart.

    """
    class_map: dict[str, type] = {}
    for name, value in user_tools.items():
        path = value['path']
        class_name = value['class']
        if is_file_path(path):
            if not os.path.exists(path):
                log.error(f'user tool {name!r}: {path} does not exist')
                continue
            module_name = f'pynastrangui_user_tool_{name}'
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
