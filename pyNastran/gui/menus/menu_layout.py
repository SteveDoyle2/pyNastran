"""
The menu layout that plugins can add to and edit

A layout is ``{menu key: items}``:

- the keys are the built-in menus (``BASE_MENU_KEYS``: 'file', 'view',
  'model', 'tools', 'window', 'help', 'toolbar', 'hidden') plus one key per
  plugin-made top-level menu (the key is its text, e.g., 'My Tools')
- the items are action names (``gui.actions``), '' for a separator, or a
  submenu ``[submenu text, action name, ...]``
- the order of the keys is the menu bar order ('toolbar' and 'hidden'
  aren't in the menu bar)

See ``Module.edit_menus`` and ``GuiCommon.update_menus``.
"""
from __future__ import annotations
from typing import Any

#: the built-in menus; a plugin can add entries to these with ``@tool(menu=...)``
BASE_MENU_KEYS = ('file', 'view', 'model', 'tools', 'window', 'help', 'toolbar', 'hidden')
#: _create_menu_items names -> layout keys
MENU_KEY_ALIASES = {'main': 'window'}
#: not in the menu bar
NON_MENUBAR_KEYS = ('toolbar', 'hidden')

MenuItem = Any  # str or [submenu text, str, ...]
MenuLayout = dict[str, list[MenuItem]]


def get_menu_key(menu: str) -> str:
    """
    The layout key of a menu name

    'View', '&View', 'view' -> 'view' (a built-in menu); any other text
    (e.g., 'My Tools') is a plugin-made top-level menu and is kept as is.
    """
    key = menu.replace('&', '').strip().lower()
    key = MENU_KEY_ALIASES.get(key, key)
    if key in BASE_MENU_KEYS:
        return key
    return menu


def clean_separators(items: list[MenuItem]) -> list[MenuItem]:
    """drops leading, trailing, and repeated separators ('')"""
    cleaned: list[MenuItem] = []
    for item in items:
        if item == '' and (not cleaned or cleaned[-1] == ''):
            continue
        cleaned.append(item)
    while cleaned and cleaned[-1] == '':
        cleaned.pop()
    return cleaned


def check_layout(layout: Any) -> MenuLayout:
    """
    Checks a layout from a plugin's ``edit_menus``

    Raises
    ------
    TypeError
        not a dict of lists of str/submenu lists
    """
    if not isinstance(layout, dict):
        raise TypeError(f'edit_menus must return a dict or None; got {type(layout).__name__}')
    for key, items in layout.items():
        if not isinstance(key, str) or not key:
            raise TypeError(f'menu key must be a non-empty str; got {key!r}')
        if not isinstance(items, list):
            raise TypeError(f'menus[{key!r}] must be a list; got {type(items).__name__}')
        for item in items:
            if isinstance(item, str):
                continue
            is_submenu = (isinstance(item, list) and item and
                          all(isinstance(value, str) for value in item))
            if not is_submenu:
                raise TypeError(f'menus[{key!r}]: {item!r} is not an action name, '
                                f"'' or [submenu text, action name, ...]")
    return layout
