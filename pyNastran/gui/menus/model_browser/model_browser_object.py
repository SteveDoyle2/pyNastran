"""
defines the ModelBrowserObject: show/hide elements by a category
(e.g., property, material, element type, include file)

The categories are set by the format loader (e.g., Nastran) when the model
is loaded::

    categories = {
        'Property': {'PID 1 PSHELL: skin': ielements, ...},
        'Element Type': {'CQUAD4': ielements, ...},
    }

where ielements are the 0-based element (vtk cell) indices.  An element may
be in several items of a category (e.g., a PSHELL with MID1 != MID2 is in
two material items).
"""
from __future__ import annotations
from typing import Optional, TYPE_CHECKING

import numpy as np
from qtpy.QtCore import Qt

from pyNastran.gui.qt_files.base_gui import BaseGui
from pyNastran.gui.menus.model_browser.model_browser import ModelBrowserDock
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow

#: item check states (same values as Qt.CheckState)
HIDDEN = 0
PARTIAL = 1
SHOWN = 2


class ModelBrowserObject(BaseGui):
    """the Model Browser logic; the widget is ModelBrowserDock"""
    def __init__(self, gui: MainWindow):
        super().__init__(gui)
        #: category -> item name -> 0-based element indices
        self.categories: dict[str, dict[str, np.ndarray]] = {}
        #: the dock widget; created the first time the menu is shown
        self.dock: Optional[ModelBrowserDock] = None

    def set_categories(self, categories: dict[str, dict[str, np.ndarray]]) -> None:
        """
        Replaces the categories (called when a model is loaded)

        Empty categories are skipped.
        """
        self.categories = {}
        for name, items in categories.items():
            self.add_category(name, items, update=False)
        self._update_dock(reset=True)

    def add_category(self, name: str, items: dict[str, np.ndarray],
                     update: bool=True) -> None:
        """
        Adds/replaces a category

        Parameters
        ----------
        name : str
            the category name (e.g., 'Element Type')
        items : dict[str, (n, ) int ndarray]
            item name -> 0-based element indices; empty items are skipped
        update : bool; default=True
            update the dock
        """
        items2 = {item_name: np.asarray(ielements, dtype='int64')
                  for item_name, ielements in items.items() if len(ielements)}
        if items2:
            self.categories[name] = items2
        else:
            self.categories.pop(name, None)
        if update:
            self._update_dock(reset=True)

    def clear(self) -> None:
        """removes the categories (e.g., a new non-Nastran model)"""
        self.set_categories({})

    # ------------------------------------------------------------------
    # visibility
    def get_item_states(self, category: str) -> dict[str, int]:
        """
        Gets the state of each item of a category from the shown elements

        Returns
        -------
        states : dict[str, int]
            item name -> HIDDEN (0), PARTIAL (1), SHOWN (2)
        """
        gui = self.gui
        is_shown = np.zeros(len(gui.element_ids), dtype='bool')
        is_shown[gui.visibility_actions.get_shown_cells()] = True
        states = {}
        for item_name, ielements in self.categories[category].items():
            shown = is_shown[ielements]
            if shown.all():
                states[item_name] = SHOWN
            elif shown.any():
                states[item_name] = PARTIAL
            else:
                states[item_name] = HIDDEN
        return states

    def set_items_visible(self, category: str, item_names: list[str],
                          is_visible: bool) -> None:
        """
        Shows/hides the elements of items; the other elements don't change

        Notes
        -----
        Hiding an item hides all its elements, even ones that are also in
        a shown item (e.g., a shell with two materials).
        """
        visibility_actions = self.gui.visibility_actions
        ielements = self._get_item_cells(category, item_names)
        shown = visibility_actions.get_shown_cells()
        if is_visible:
            shown = np.union1d(shown, ielements)
        else:
            shown = np.setdiff1d(shown, ielements)
        visibility_actions.show_cells(shown)
        self.gui.log_command(f'self.model_browser_obj.set_items_visible('
                             f'{category!r}, {item_names!r}, is_visible={is_visible})')

    def isolate_items(self, category: str, item_names: list[str]) -> None:
        """shows only the elements of the items"""
        ielements = self._get_item_cells(category, item_names)
        self.gui.visibility_actions.show_cells(ielements)
        self.gui.log_command(f'self.model_browser_obj.isolate_items({category!r}, {item_names!r})')

    def show_all(self) -> None:
        """shows every element"""
        self.gui.visibility_actions.show_all_elements()

    def hide_all(self) -> None:
        """hides every element"""
        self.gui.visibility_actions.show_cells(np.zeros(0, dtype='int64'))
        self.gui.log_command('self.model_browser_obj.hide_all()')

    def _get_item_cells(self, category: str, item_names: list[str]) -> np.ndarray:
        """the union of the item's 0-based element indices"""
        items = self.categories[category]
        cells = [items[name] for name in item_names]
        if not cells:
            return np.zeros(0, dtype='int64')
        return np.unique(np.hstack(cells))

    # ------------------------------------------------------------------
    # dock
    def show_menu(self) -> None:
        """shows the Model Browser dock (made on first use)"""
        gui = self.gui
        if self.dock is None:
            self.dock = ModelBrowserDock(self, parent=gui)
            gui.addDockWidget(Qt.RightDockWidgetArea, self.dock)
        self.dock.reset()
        self.dock.setVisible(True)
        self.dock.raise_()

    def refresh(self) -> None:
        """updates the check boxes after the shown elements change"""
        # isHidden, not isVisible: the dock of a hidden (headless) window is never visible
        if self.dock is not None and not self.dock.isHidden():
            self.dock.refresh_states()

    def _update_dock(self, reset: bool) -> None:
        if self.dock is not None:
            if reset:
                self.dock.reset()
            else:
                self.dock.refresh_states()

