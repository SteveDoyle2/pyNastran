"""
Level 9 (advanced): other menus, and reordering the menus

- ``@tool(menu=...)`` puts an entry in another menu ('view', 'toolbar', ...)
  or in a new top-level menu (any other text)
- ``edit_menus`` reorders, moves, or removes any entry or menu
"""
from typing import Optional

from pyNastran.gui.plugins.module import Module, tool
from pyNastran.gui.menus.menu_layout import MenuLayout

MENU = 'Example 9'


class MenusExample(Module):
    """puts entries in View, the toolbar, and its own menu; reorders the menus"""
    @tool('Wireframe (example 9)', menu='view')
    def on_wireframe(self) -> None:
        """View > Wireframe (example 9); edit_menus moves it to the top"""
        self.gui.on_wireframe()

    @tool('Surface (example 9)', icon='tsolid.png', menu='toolbar')
    def on_surface(self) -> None:
        """a toolbar button"""
        self.gui.on_surface()

    @tool('Model Size (example 9)', menu=MENU)
    def on_model_size(self) -> None:
        """Example 9 > Model Size (example 9)"""
        self.gui.log_info(f'nnodes={self.gui.nnodes}; nelements={self.gui.nelements}')

    def edit_menus(self, menus: MenuLayout) -> Optional[MenuLayout]:
        """
        - View: this plugin's entry first, then a separator
        - Help: no "Report Issue..."
        - the menu bar: File, Example 9, View, ...  (the key order)
        """
        view = menus['view']
        name = 'MenusExample.on_wireframe'
        if name in view:
            view.remove(name)
            view[:0] = [name, '']

        if 'report_issue' in menus['help']:
            menus['help'].remove('report_issue')

        # the key order is the menu bar order, so build a new dict
        if MENU not in menus:
            return None
        keys = [key for key in menus if key != MENU]
        keys.insert(keys.index('file') + 1, MENU)
        return {key: menus[key] for key in keys}
