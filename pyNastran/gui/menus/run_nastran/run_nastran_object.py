"""
defines the RunNastranPlugin: Tools -> Run Nastran... (F5)

It's a GUI plugin (``pyNastran.gui.plugins.module.Module``) registered in
``pyNastran/gui/plugins/__init__.py``, so it's only in the Tools menu while a
Nastran model is loaded.
"""
from __future__ import annotations
import os
from typing import Optional, TYPE_CHECKING

from pyNastran.gui.plugins.module import Module
from pyNastran.gui.menus.run_nastran.run_nastran import RunNastranWindow
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow

#: decks the dialog fills in from the loaded model
DECK_EXTENSIONS = ('.bdf', '.dat', '.nas', '.blk', '.pch')


class RunNastranPlugin(Module):
    """opens the Run Nastran dialog (made on first use)"""
    formats = ('nastran',)

    def __init__(self, gui: MainWindow):
        super().__init__(gui)
        self.window: Optional[RunNastranWindow] = None

    def get_tools_checkables(self):
        """the Tools menu entry"""
        tools = [
            ('run_nastran', 'Run Nastran...', '', 'F5',
             'Run Nastran and load the results when it finishes', self.set_menu),
        ]
        return tools, {}

    def set_menu(self) -> RunNastranWindow:
        """shows the dialog; the deck defaults to the loaded deck"""
        gui = self.gui
        if self.window is None:
            self.window = self.add_window(RunNastranWindow(gui))
        infile_name = gui.infile_name
        if (not self.window.bdf_edit.text() and isinstance(infile_name, str) and
                infile_name.lower().endswith(DECK_EXTENSIONS)):
            self.window.set_bdf_filename(os.path.abspath(infile_name))
        self.window.show()
        self.window.raise_()
        self.window.activateWindow()
        return self.window


if __name__ == '__main__':  # pragma: no cover
    # debug this menu on its own (see pyNastran.gui.menus.menu_debug)
    import os
    from pyNastran.gui.menus.menu_debug import MODEL_PATH, run_menu
    run_menu('run_nastran', 'Run Nastran...',
             default_input=os.path.join(MODEL_PATH, 'solid_bending', 'solid_bending.bdf'),
             default_results='',
             default_format='nastran')
