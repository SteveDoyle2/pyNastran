"""
defines the ModelBrowserDock

+------------------------------+
| Group By: [Property       v] |
| Filter:   [skin            ] |
| +--------------------------+ |
| | [x] PID 1 PSHELL: skin 120 | |
| | [ ] PID 2 PBAR         10 | |
| | [~] PID 3 PCOMP        40 | |  ([~] = partially shown)
| +--------------------------+ |
| [Show All] [Hide All]        |
| [Isolate Selected]           |
| [Highlight] [Clear Highlight]|
+------------------------------+

 - check/uncheck: show/hide the item's elements; checking a box of a
   highlighted row shows/hides every highlighted row
 - double click: show only the item's elements
 - Highlight: the selected rows' elements get the highlight color and
   the fringe of the other elements is NaN
"""
from __future__ import annotations
from typing import TYPE_CHECKING

from qtpy.QtCore import Qt, QPoint
from qtpy.QtGui import QMouseEvent
from qtpy.QtWidgets import (
    QDockWidget, QWidget, QVBoxLayout, QHBoxLayout, QComboBox, QLabel,
    QLineEdit, QPushButton, QTreeWidget, QTreeWidgetItem, QAbstractItemView,
    QStyle)

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.menus.model_browser.model_browser_object import ModelBrowserObject

#: ModelBrowserObject state (0/1/2) -> Qt check state
CHECK_STATES = {
    0: Qt.Unchecked,
    1: Qt.PartiallyChecked,
    2: Qt.Checked,
}


class CheckTreeWidget(QTreeWidget):
    """
    A QTreeWidget that keeps a multi-row selection when a check box of a
    selected row is clicked, so the check can be applied to every row

    Notes
    -----
    A plain click selects only the clicked row on the mouse press, before
    the check box toggles on the release, and the release of a click on a
    selected row deselects the others, so without this the other
    highlighted rows are lost.
    """
    def __init__(self, parent=None):
        super().__init__(parent)
        #: the selection kept from a check box press to its release
        self._kept_selection: list[QTreeWidgetItem] = []

    def mousePressEvent(self, event: QMouseEvent) -> None:
        selected = self.selectedItems()
        item = self.itemAt(event.pos())
        keep = (len(selected) > 1 and item is not None and item.isSelected() and
                event.modifiers() == Qt.NoModifier and
                self.is_on_check_box(item, event.pos()))
        self._kept_selection = selected if keep else []
        super().mousePressEvent(event)
        self._restore_selection()

    def mouseReleaseEvent(self, event: QMouseEvent) -> None:
        super().mouseReleaseEvent(event)
        self._restore_selection()
        self._kept_selection = []

    def _restore_selection(self) -> None:
        for selected_item in self._kept_selection:
            selected_item.setSelected(True)

    def is_on_check_box(self, item: QTreeWidgetItem, pos: QPoint) -> bool:
        """
        Is the position on the item's check box (column 0)

        Notes
        -----
        The check box is at the left of the column 0 cell; its width is
        the style's indicator width plus a small margin (the exact style
        rect needs a QStyleOptionViewItem, which differs between Qt5/Qt6).
        """
        if self.columnAt(pos.x()) != 0:
            return False
        rect = self.visualItemRect(item)
        style = self.style()
        width = (style.pixelMetric(QStyle.PM_IndicatorWidth) +
                 2 * style.pixelMetric(QStyle.PM_FocusFrameHMargin) + 4)
        x0 = rect.left() - self.header().sectionPosition(0) + self.header().sectionViewportPosition(0)
        return x0 <= pos.x() <= x0 + width


class ModelBrowserDock(QDockWidget):
    """the Model Browser dock widget"""
    def __init__(self, browser: ModelBrowserObject, parent=None):
        super().__init__('Model Browser', parent)
        self.setObjectName('model_browser')
        self.browser = browser
        #: True while the tree is being filled (skips the itemChanged signal)
        self._is_updating = False

        widget = QWidget(self)
        self.category_pulldown = QComboBox(widget)
        self.filter_edit = QLineEdit(widget)
        self.filter_edit.setPlaceholderText('filter (e.g., skin)')
        self.filter_edit.setClearButtonEnabled(True)

        self.tree = CheckTreeWidget(widget)
        self.tree.setColumnCount(2)
        self.tree.setHeaderLabels(['Name', 'Elements'])
        self.tree.setRootIsDecorated(False)
        self.tree.setSelectionMode(QAbstractItemView.ExtendedSelection)
        self.tree.setToolTip('check: show/hide (every highlighted row if this row is highlighted)\n'
                             'double click: show only this item')

        self.show_all_button = QPushButton('Show All', widget)
        self.hide_all_button = QPushButton('Hide All', widget)
        self.isolate_button = QPushButton('Isolate Selected', widget)
        self.isolate_button.setToolTip('show only the selected (highlighted) rows')
        self.highlight_button = QPushButton('Highlight', widget)
        self.highlight_button.setToolTip(
            'draw the selected rows in the highlight color; the other elements are NaN')
        self.clear_highlight_button = QPushButton('Clear Highlight', widget)

        grid = QHBoxLayout()
        grid.addWidget(QLabel('Group By:', widget))
        grid.addWidget(self.category_pulldown, stretch=1)
        filter_box = QHBoxLayout()
        filter_box.addWidget(QLabel('Filter:', widget))
        filter_box.addWidget(self.filter_edit, stretch=1)
        buttons = QHBoxLayout()
        buttons.addWidget(self.show_all_button)
        buttons.addWidget(self.hide_all_button)
        buttons.addWidget(self.isolate_button)
        highlight_buttons = QHBoxLayout()
        highlight_buttons.addWidget(self.highlight_button)
        highlight_buttons.addWidget(self.clear_highlight_button)

        vbox = QVBoxLayout(widget)
        vbox.addLayout(grid)
        vbox.addLayout(filter_box)
        vbox.addWidget(self.tree, stretch=1)
        vbox.addLayout(buttons)
        vbox.addLayout(highlight_buttons)
        self.setWidget(widget)

        self.category_pulldown.currentIndexChanged.connect(self.on_category)
        self.filter_edit.textChanged.connect(self.on_filter)
        self.tree.itemChanged.connect(self.on_item_changed)
        self.tree.itemDoubleClicked.connect(self.on_item_double_clicked)
        self.show_all_button.clicked.connect(self.on_show_all)
        self.hide_all_button.clicked.connect(self.on_hide_all)
        self.isolate_button.clicked.connect(self.on_isolate_selected)
        self.highlight_button.clicked.connect(self.on_highlight_selected)
        self.clear_highlight_button.clicked.connect(self.on_clear_highlight)

    @property
    def category(self) -> str:
        return self.category_pulldown.currentText()

    def reset(self) -> None:
        """refills the category pulldown and the tree (a new model)"""
        current = self.category
        categories = list(self.browser.categories)
        self.category_pulldown.blockSignals(True)
        self.category_pulldown.clear()
        self.category_pulldown.addItems(categories)
        if current in categories:
            self.category_pulldown.setCurrentIndex(categories.index(current))
        self.category_pulldown.blockSignals(False)
        self.fill_tree()

    def fill_tree(self) -> None:
        """fills the tree with the items of the current category"""
        self._is_updating = True
        self.tree.clear()
        category = self.category
        if category in self.browser.categories:
            items = self.browser.categories[category]
            states = self.browser.get_item_states(category)
            for name, ielements in items.items():
                item = QTreeWidgetItem([name, str(len(ielements))])
                item.setData(0, Qt.UserRole, name)
                item.setFlags(item.flags() | Qt.ItemIsUserCheckable)
                item.setCheckState(0, CHECK_STATES[states[name]])
                item.setTextAlignment(1, Qt.AlignRight)
                self.tree.addTopLevelItem(item)
            self.tree.resizeColumnToContents(0)
        self._is_updating = False
        self.on_filter(self.filter_edit.text())

    def refresh_states(self) -> None:
        """updates the check boxes from the shown elements"""
        category = self.category
        if category not in self.browser.categories:
            return
        states = self.browser.get_item_states(category)
        self._is_updating = True
        for irow in range(self.tree.topLevelItemCount()):
            item = self.tree.topLevelItem(irow)
            name = item.data(0, Qt.UserRole)
            item.setCheckState(0, CHECK_STATES[states[name]])
        self._is_updating = False

    # ------------------------------------------------------------------
    # slots
    def on_category(self, unused_index: int) -> None:
        self.fill_tree()

    def on_filter(self, text: str) -> None:
        """hides the rows that don't contain the text (case insensitive)"""
        text = text.strip().lower()
        for irow in range(self.tree.topLevelItemCount()):
            item = self.tree.topLevelItem(irow)
            item.setHidden(bool(text) and text not in item.text(0).lower())

    def on_item_changed(self, item: QTreeWidgetItem, column: int) -> None:
        """
        show/hide an item; a partial item becomes shown

        If the item is highlighted (selected), every highlighted row that
        isn't filtered out gets the same state.
        """
        if self._is_updating or column != 0:
            return
        items = [item]
        if item.isSelected():
            items += [selected for selected in self.tree.selectedItems()
                      if selected is not item and not selected.isHidden()]
        names = [itemi.data(0, Qt.UserRole) for itemi in items]
        is_visible = item.checkState(0) != Qt.Unchecked
        self.browser.set_items_visible(self.category, names, is_visible)
        self.refresh_states()

    def on_item_double_clicked(self, item: QTreeWidgetItem, unused_column: int) -> None:
        self.browser.isolate_items(self.category, [item.data(0, Qt.UserRole)])
        self.refresh_states()

    def on_isolate_selected(self) -> None:
        names = [item.data(0, Qt.UserRole) for item in self.tree.selectedItems()]
        if not names:
            self.browser.gui.log_error('select (highlight) one or more rows to isolate')
            return
        self.browser.isolate_items(self.category, names)
        self.refresh_states()

    def on_highlight_selected(self) -> None:
        names = [item.data(0, Qt.UserRole) for item in self.tree.selectedItems()
                 if not item.isHidden()]
        if not names:
            self.browser.gui.log_error('select (highlight) one or more rows to highlight')
            return
        self.browser.highlight_items(self.category, names)

    def on_clear_highlight(self) -> None:
        self.browser.clear_highlight()

    def on_show_all(self) -> None:
        self.browser.show_all()
        self.refresh_states()

    def on_hide_all(self) -> None:
        self.browser.hide_all()
        self.refresh_states()
