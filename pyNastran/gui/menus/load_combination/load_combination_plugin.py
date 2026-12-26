"""
defines the LoadCombinationPlugin: Tools -> Load Case Combination...

A GUI plugin (``pyNastran.gui.plugins.module.Module``) registered in
``pyNastran/gui/plugins/__init__.py``; it's only in the Tools menu while a
nastran or nastranv model is loaded.
"""
from __future__ import annotations
from typing import Optional, TYPE_CHECKING

from pyNastran.gui.plugins.module import Module
from pyNastran.gui.menus.load_combination.load_combination import LoadCombinationWindow
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow


class LoadCombinationPlugin(Module):
    """opens the Load Case Combination dialog (made on first use)"""
    formats = ('nastran', 'nastranv')

    def __init__(self, gui: MainWindow):
        super().__init__(gui)
        self.window: Optional[LoadCombinationWindow] = None

    def get_tools_checkables(self):
        """the Tools menu entry"""
        tools = [
            ('load_combination', 'Load Case Combination...', '', None,
             'Combine static subcases (factor * subcase) and load the result', self.set_menu),
        ]
        return tools, {}

    def set_menu(self) -> Optional[LoadCombinationWindow]:
        """shows the dialog for the loaded OP2"""
        if self.window is None:
            self.window = self.add_window(LoadCombinationWindow(self.gui))
        if not self.window.update_results():
            return None
        self.window.show()
        self.window.raise_()
        self.window.activateWindow()
        return self.window


if __name__ == '__main__':  # pragma: no cover
    # debug this menu on its own (see pyNastran.gui.menus.menu_debug)
    import os
    from pyNastran.gui.menus.menu_debug import MODEL_PATH, run_menu
    run_menu('load_combination', 'Load Case Combination...',
             default_input=os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.bdf'),
             default_results=os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.op2'),
             default_format='nastran')
