"""
defines:
 - GroupsModify

"""
# -*- coding: utf-8 -*-
from __future__ import annotations
import os
import re
from typing import Optional, TYPE_CHECKING
import numpy as np

from qtpy import QtGui
QIcon = QtGui.QIcon
from qtpy.QtWidgets import (
    QLabel, QLineEdit, QPushButton, QApplication,
    QListWidget, QGridLayout, QHBoxLayout, QVBoxLayout, QListWidgetItem,
    QAbstractItemView, QCheckBox, QColorDialog, QComboBox, QDoubleSpinBox, QSpinBox,
)

from pyNastran.bdf.utils import parse_patran_syntax  # parse_patran_syntax_dict
#from pyNastran.gui.menus.manage_actors import Model
from pyNastran.gui import ICON_PATH
from pyNastran.gui.utils.qt.pydialog import PyDialog, check_patran_syntax
from pyNastran.gui.utils.qt.qelement_edit import QElementLineEdit, QElementTextEdit
from pyNastran.gui.utils.qt.checks.qlineedit import QLINEEDIT_GOOD, QLINEEDIT_ERROR, QLINEEDIT_DISABLED
from pyNastran.gui.utils.qt.qpush_button_color import QPushButtonColor

from pyNastran.gui.menus.groups_modify.groups import (
    Group, _get_collapsed_text, get_random_group_colors, GROUP_REPRESENTATIONS)
#from .groups_modify.color_display import ColorDisplay
from pyNastran.gui.utils.vtk.gui_utils import add_actors_to_gui, remove_actors_from_gui
from pyNastran.gui.utils.vtk.vtk_utils import get_cell_point_ids
from pyNastran.gui.utils.group_utils import resolve_group_spec
from pyNastran.gui.menus.highlight.highlight import create_highlighted_actors
from pyNastran.gui.menus.groups_modify.utils import get_groups_sorted_by_name
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow
    from pyNastran.bdf.bdf import BDF

#import pyNastran
#from pyNastran.gui import ICON_PATH
USE_LINEEDIT = True

MAX_EDIT_SIZE = 100_000
# groups that can't be edited (or given display properties)
LOCKED_GROUP_NAMES = ('main', 'anti-main')

SELECT_BY_CRITERIA = (
    'Element IDs',
    'Property IDs',
    'Material IDs',
    'Element Types',
    'BDF Set',
    'Spatial Clip',
    'Spatial BBox',
)

_SELECT_BY_PLACEHOLDERS = {
    'Element IDs': 'e.g. 1:10 20',
    'Property IDs': 'e.g. 1 2 10:20',
    'Material IDs': 'e.g. 1 2',
    'Element Types': 'e.g. CQUAD4 CTRIA3',
    'BDF Set': 'e.g. 100 200 (SET1/SET3 IDs)',
    'Spatial Clip': 'e.g. y>0; z<10',
    'Spatial BBox': 'e.g. 0,10, None,None, -5,5',
}


class GroupsModify(PyDialog):
    """
    +-------------------------------+
    |     Groups : Modify           |
    +-------------------------------+
    |                               |
    |  Name        xxx Default      |
    |  Nodes       xxx Default Show |
    |  Color       xxx Default      |
    |  Add         xxx Add     Show |
    |  Remove      xxx Remove  Show |
    |  Display  [x] Show color Random [ ] Fringe |
    |              opacity  style   |
    |                               |
    |      Set  OK Cancel           |
    +-------------------------------+

    Multiple groups may be selected (Ctrl/Shift+click); the display
    properties and Delete Group apply to all of them.  The other fields
    use the current group.
    """
    def __init__(self, data, win_parent=None,
                 model_name: str='main',
                 group_active: str='main'):
        super(GroupsModify, self).__init__(data, win_parent)
        self.set_font_size(data['font_size'])
        assert isinstance(model_name, str), model_name
        self._updated_groups = False
        self.model_name = model_name
        self.actors = []

        #self.out_data = data

        #print(data)
        self.keys = get_groups_sorted_by_name(data)

        self.active_key = self.keys.index(group_active)

        group_obj = data[self.active_key]
        unused_name = group_obj.name

        self.imain = 0
        self.nrows = len(self.keys)

        self._default_name = group_obj.name
        self._default_elements = group_obj.element_str
        self.elements_pound = group_obj.elements_pound

        self._default_nodes = group_obj.node_str
        self.nodes_pound = group_obj.nodes_pound

        self.table = QListWidget(parent=None)
        self.table.setSelectionMode(QAbstractItemView.ExtendedSelection)
        self.table.clear()
        self.table.addItems(self.keys)
        # True while the display widgets are being loaded from a group
        self._is_loading_display = False

        self.setWindowTitle('Groups: Modify')
        self.create_widgets()
        self.create_layout()
        self.set_connections()

        self.on_set_as_main()
        self.table.setCurrentRow(self.active_key)
        self._load_display_widgets()

    def create_widgets(self) -> None:
        """creates the menu objects"""
        #icon = QtGui.QPixmap(os.path.join(ICON_PATH, 'node.png'))
        #icon = QtGui.QPixmap(os.path.join(ICON_PATH, 'element.png'))
        # Name
        self.pick_style_label = QLabel('Pick Style:')
        #self.pick_node_button = QPushButton('Node')
        self.pick_element_button = QPushButton('Element')
        self.pick_area_button = QPushButton('Area')
        self.pick_polygon_button = QPushButton('Polygon')
        self.pick_visible_checkbox = QCheckBox('Front Face Only')
        self.pick_visible_checkbox.setToolTip(
            'Only pick visible (front-face) elements during Area/Polygon Pick')

        for btn in (self.pick_element_button, self.pick_area_button, self.pick_polygon_button):
            btn.setCheckable(True)
        self.pick_area_button.setChecked(True)

        init_vis = False
        if self.win_parent is not None and hasattr(self.win_parent, 'mouse_actions'):
            init_vis = self.win_parent.mouse_actions.is_pick_visible()
        self.pick_visible_checkbox.setChecked(init_vis)

        png_filename = os.path.join(ICON_PATH, 'tarea_pick.png')
        area_icon = QIcon(png_filename)
        self.pick_area_button.setIcon(area_icon)
        self.pick_polygon_button.setIcon(area_icon)
        #self.pick_node_button.setIcon(icon)
        #self.pick_area_button.setIcon(icon)

        # Name
        self.name_label = QLabel('Name:')
        self.name_set = QPushButton('Set')
        self.name_edit = QLineEdit(str(self._default_name).strip())
        self.name_button = QPushButton('Default')

        self.name_set.setToolTip('Update the name of the current group in the above table')
        self.name_button.setToolTip('Revert the name of the current group to the stored value.\n'
                                    "Stored name is lost when 'Set' is pressed.")

        # elements
        self.elements_label = QLabel('Element IDs:')
        self.elements_edit = QLineEdit(str(self._default_elements).strip())
        self.elements_button = QPushButton('Default')
        self.elements_highlight_button = QPushButton('Show')

        self.elements_button.setToolTip('Reverts element ids to the last validated state')

        # elements
        self.nodes_label = QLabel('Node IDs:')
        self.nodes_edit = QLineEdit(str(self._default_nodes).strip())
        #self.nodes_button = QPushButton('Default')
        #self.nodes_highlight_button = QPushButton('Show')

        self.elements_edit.setToolTip("The active elements in the group")
        self.elements_highlight_button.setToolTip("Highlights the preceeding elements")
        self.nodes_edit.setToolTip("The active nodes in the group.\n"
                                   'These are automatically set and are for informational purposes.')

        # add / remove criterion selector
        self.select_by_label = QLabel('Select By:')
        self.select_by_combo = QComboBox()
        self.select_by_combo.addItems(SELECT_BY_CRITERIA)
        self.select_by_combo.setToolTip(
            'Criterion used by Add Elements, Remove Elements, and their Show buttons')

        # boolean operations on selected groups
        self.boolean_label = QLabel('Boolean:')
        self.union_button = QPushButton('Union')
        self.intersect_button = QPushButton('Intersect')
        self.subtract_button = QPushButton('Subtract')
        self.invert_button = QPushButton('Invert')
        self.union_button.setToolTip('Creates a new group with the union of the selected groups')
        self.intersect_button.setToolTip('Creates a new group with the intersection of the selected groups')
        self.subtract_button.setToolTip('Subtracts later selected groups from the first selected group')
        self.invert_button.setToolTip('Creates a new group with the complement of the selected group (main - group)')

        # add
        self.add_label = QLabel('Add Elements:')
        if USE_LINEEDIT:
            self.add_edit = QElementLineEdit(self, self.model_name, pick_style='area', max_length=MAX_EDIT_SIZE)
            self.remove_edit = QElementLineEdit(self, self.model_name, pick_style='area', max_length=MAX_EDIT_SIZE)
        else:
            self.add_edit = QElementTextEdit(self, self.model_name, pick_style='area')
            self.remove_edit = QElementTextEdit(self, self.model_name, pick_style='area')
        self.add_button = QPushButton('Add')
        self.add_highlight_button = QPushButton('Show')

        self.add_edit.setToolTip("The elements to be added to the group")
        self.add_button.setToolTip("Adds the preceeding elements to the 'Element IDs'")
        self.add_highlight_button.setToolTip("Highlights the preceeding elements")

        # remove
        self.remove_label = QLabel('Remove Elements:')
        self.remove_button = QPushButton('Remove')
        self.remove_highlight_button = QPushButton('Show')

        self.remove_edit.setToolTip("The elements to be removed from the group")
        self.remove_button.setToolTip("Removes the preceeding elements from the 'Element IDs'")
        self.remove_highlight_button.setToolTip("Highlights the preceeding elements")

        # display
        self.display_label = QLabel('Display:')
        self.display_checkbox = QCheckBox('Show')
        self.display_checkbox.setToolTip(
            'Draws the selected groups with these properties.\n'
            'Their elements are removed from the main model display.')
        self.color_label = QLabel('Color:')
        self.color_button = QPushButtonColor((255, 127, 0))
        self.color_button.setToolTip('Sets the color of the selected groups')
        self.random_color_button = QPushButton('Random')
        self.random_color_button.setToolTip(
            'Gives each selected group a different random color.\n'
            'Select all the groups (Ctrl+A) to recolor every group.')
        self.fringe_checkbox = QCheckBox('Fringe')
        self.fringe_checkbox.setToolTip(
            "Colors the selected groups by the model's fringe.\n"
            'Color is used when there is no fringe.')
        self.representation_label = QLabel('Style:')
        self.representation_combo = QComboBox()
        self.representation_combo.addItems(GROUP_REPRESENTATIONS)
        self.representation_combo.setToolTip('Sets the representation of the selected groups')

        self.opacity_label = QLabel('Opacity:')
        self.opacity_spinner = QDoubleSpinBox()
        self.opacity_spinner.setRange(0.0, 1.0)
        self.opacity_spinner.setSingleStep(0.1)
        self.opacity_spinner.setDecimals(2)
        self.opacity_spinner.setToolTip('0.0 (transparent) to 1.0 (opaque)')
        self.line_width_label = QLabel('Line Width:')
        self.line_width_spinner = QSpinBox()
        self.line_width_spinner.setRange(1, 20)
        self.point_size_label = QLabel('Point Size:')
        self.point_size_spinner = QSpinBox()
        self.point_size_spinner.setRange(1, 30)

        # applies a unique implicitly
        self.eids = parse_patran_syntax(str(self._default_elements), pound=self.elements_pound)
        self.nids = parse_patran_syntax(str(self._default_nodes), pound=self.nodes_pound)

        # closing
        #self.apply_button = QPushButton('Apply')
        self.ok_button = QPushButton('Close')
        #self.cancel_button = QPushButton('Cancel')

        self.set_as_main_button = QPushButton('Set As Main')
        self.create_group_button = QPushButton('Create New Group')
        self.delete_group_button = QPushButton('Delete Group')

        self.set_as_main_button.setToolTip('Sets the highlighted group to be active and visible')
        self.create_group_button.setToolTip('Creates a group')
        self.delete_group_button.setToolTip('Deletes the active')

        #self.name_label.setEnabled(False)
        self.name_set.setEnabled(False)
        self.name_edit.setReadOnly(True)
        self.name_edit.setStyleSheet(QLINEEDIT_DISABLED)
        self.name_button.setEnabled(False)

        #self.elements_label.setEnabled(False)
        self.elements_button.setEnabled(False)
        self.elements_edit.setReadOnly(True)
        self.elements_edit.setStyleSheet(QLINEEDIT_DISABLED)
        self.elements_highlight_button.setEnabled(False)

        #self.nodes_label.setEnabled(False)
        #self.nodes_button.setEnabled(False)
        self.nodes_edit.setReadOnly(True)
        self.nodes_edit.setStyleSheet(QLINEEDIT_DISABLED)
        #self.nodes_highlight_button.setEnabled(False)

        self.select_by_label.setEnabled(False)
        self.select_by_combo.setEnabled(False)

        self.add_label.setEnabled(False)
        self.add_button.setEnabled(False)
        self.add_edit.setEnabled(False)
        self.add_highlight_button.setEnabled(False)

        self.remove_label.setEnabled(False)
        self.remove_button.setEnabled(False)
        self.remove_edit.setEnabled(False)
        self.remove_highlight_button.setEnabled(False)

        #self.apply_button.setEnabled(False)
        #self.ok_button.setEnabled(False)

    def create_layout(self) -> None:
        """displays the menu objects"""
        hbox = QHBoxLayout()
        hbox.addWidget(self.pick_style_label)
        hbox.addWidget(self.pick_element_button)
        hbox.addWidget(self.pick_area_button)
        hbox.addWidget(self.pick_polygon_button)
        hbox.addWidget(self.pick_visible_checkbox)
        hbox.addStretch()

        grid = QGridLayout()
        irow = 0
        grid.addWidget(self.name_label, irow, 0)
        grid.addWidget(self.name_edit, irow, 1)
        grid.addWidget(self.name_set, irow, 2)
        grid.addWidget(self.name_button, irow, 3)
        irow += 1

        grid.addWidget(self.elements_label, irow, 0)
        grid.addWidget(self.elements_edit, irow, 1)
        grid.addWidget(self.elements_button, irow, 2)
        grid.addWidget(self.elements_highlight_button, irow, 3)
        irow += 1

        grid.addWidget(self.nodes_label, irow, 0)
        grid.addWidget(self.nodes_edit, irow, 1)
        #grid.addWidget(self.nodes_button, irow, 2)
        #grid.addWidget(self.nodes_highlight_button, irow, 3)
        irow += 1

        grid.addWidget(self.select_by_label, irow, 0)
        grid.addWidget(self.select_by_combo, irow, 1)
        irow += 1

        grid.addWidget(self.add_label, irow, 0)
        grid.addWidget(self.add_edit, irow, 1)
        grid.addWidget(self.add_button, irow, 2)
        grid.addWidget(self.add_highlight_button, irow, 3)
        irow += 1

        grid.addWidget(self.remove_label, irow, 0)
        grid.addWidget(self.remove_edit, irow, 1)
        grid.addWidget(self.remove_button, irow, 2)
        grid.addWidget(self.remove_highlight_button, irow, 3)
        irow += 1

        display_box1 = QHBoxLayout()
        display_box1.addWidget(self.display_checkbox)
        display_box1.addWidget(self.color_label)
        display_box1.addWidget(self.color_button)
        display_box1.addWidget(self.random_color_button)
        display_box1.addWidget(self.fringe_checkbox)
        display_box1.addWidget(self.representation_label)
        display_box1.addWidget(self.representation_combo)
        display_box1.addStretch()
        grid.addWidget(self.display_label, irow, 0)
        grid.addLayout(display_box1, irow, 1, 1, 3)
        irow += 1

        display_box2 = QHBoxLayout()
        display_box2.addWidget(self.opacity_label)
        display_box2.addWidget(self.opacity_spinner)
        display_box2.addWidget(self.line_width_label)
        display_box2.addWidget(self.line_width_spinner)
        display_box2.addWidget(self.point_size_label)
        display_box2.addWidget(self.point_size_spinner)
        display_box2.addStretch()
        grid.addLayout(display_box2, irow, 1, 1, 3)
        irow += 1
        # the edit boxes take the extra width
        grid.setColumnStretch(1, 1)

        ok_cancel_box = QHBoxLayout()
        #ok_cancel_box.addWidget(self.apply_button)
        ok_cancel_box.addWidget(self.ok_button)
        #ok_cancel_box.addWidget(self.cancel_button)

        main_create_delete = QHBoxLayout()
        main_create_delete.addWidget(self.set_as_main_button)
        main_create_delete.addWidget(self.create_group_button)
        main_create_delete.addWidget(self.delete_group_button)

        boolean_box = QHBoxLayout()
        boolean_box.addWidget(self.boolean_label)
        boolean_box.addWidget(self.union_button)
        boolean_box.addWidget(self.intersect_button)
        boolean_box.addWidget(self.subtract_button)
        boolean_box.addWidget(self.invert_button)
        boolean_box.addStretch()

        vbox = QVBoxLayout()
        # the group list takes the extra height
        vbox.addWidget(self.table, stretch=1)
        vbox.addLayout(boolean_box)
        vbox.addLayout(hbox)
        vbox.addLayout(grid)
        vbox.addLayout(main_create_delete)
        vbox.addLayout(ok_cancel_box)
        self.setLayout(vbox)

    def on_set_name(self) -> None:
        self.remove_highlight_actor()
        name = str(self.name_edit.text()).strip()
        if name not in self.keys:
            self.name_edit.setStyleSheet(QLINEEDIT_GOOD)
            group = self.out_data[self.active_key]
            group.name = name
            self.keys[self.active_key] = name
            self.recreate_table()
        elif name != self.keys[self.active_key]:
            self.name_edit.setStyleSheet(QLINEEDIT_ERROR)
        elif name == self.keys[self.active_key]:
            self.name_edit.setStyleSheet(QLINEEDIT_GOOD)

    def on_pick_element(self) -> None:
        self.pick_element_button.setChecked(True)
        self.pick_area_button.setChecked(False)
        self.pick_polygon_button.setChecked(False)
        self.add_edit.pick_style = 'single'
        self.remove_edit.pick_style = 'single'

    def on_pick_area(self) -> None:
        self.pick_element_button.setChecked(False)
        self.pick_area_button.setChecked(True)
        self.pick_polygon_button.setChecked(False)
        self.add_edit.pick_style = 'area'
        self.remove_edit.pick_style = 'area'

    def on_pick_polygon(self) -> None:
        self.pick_element_button.setChecked(False)
        self.pick_area_button.setChecked(False)
        self.pick_polygon_button.setChecked(True)
        self.add_edit.pick_style = 'polygon'
        self.remove_edit.pick_style = 'polygon'

    def on_pick_visible(self) -> None:
        is_vis = self.pick_visible_checkbox.isChecked()
        self.add_edit.pick_visible = is_vis
        self.remove_edit.pick_visible = is_vis

    def set_connections(self) -> None:
        """creates the actions for the menu"""
        self.pick_element_button.clicked.connect(self.on_pick_element)
        self.pick_area_button.clicked.connect(self.on_pick_area)
        self.pick_polygon_button.clicked.connect(self.on_pick_polygon)
        self.pick_visible_checkbox.clicked.connect(self.on_pick_visible)

        self.name_set.clicked.connect(self.on_set_name)
        self.name_button.clicked.connect(self.on_default_name)
        self.elements_button.clicked.connect(self.on_default_elements)
        self.elements_highlight_button.clicked.connect(self.on_highlight_elements)

        self.select_by_combo.currentTextChanged.connect(self.on_select_by_changed)
        self.union_button.clicked.connect(self.on_union_groups)
        self.intersect_button.clicked.connect(self.on_intersect_groups)
        self.subtract_button.clicked.connect(self.on_subtract_groups)
        self.invert_button.clicked.connect(self.on_invert_group)

        self.add_button.clicked.connect(self.on_add)
        self.add_highlight_button.clicked.connect(self.on_highlight_add)

        self.remove_button.clicked.connect(self.on_remove)
        self.remove_highlight_button.clicked.connect(self.on_highlight_remove)

        self.table.currentItemChanged.connect(self.on_current_item_changed)
        self.table.itemSelectionChanged.connect(self._update_display_enabled)
        self.ok_button.clicked.connect(self.on_ok)

        self.display_checkbox.toggled.connect(self.on_display_visible)
        self.color_button.clicked.connect(self.on_display_color)
        self.random_color_button.clicked.connect(self.on_display_random_colors)
        self.fringe_checkbox.toggled.connect(self.on_display_fringe)
        self.representation_combo.currentTextChanged.connect(self.on_display_representation)
        self.opacity_spinner.valueChanged.connect(self.on_display_opacity)
        self.line_width_spinner.valueChanged.connect(self.on_display_line_width)
        self.point_size_spinner.valueChanged.connect(self.on_display_point_size)

        self.set_as_main_button.clicked.connect(self.on_set_as_main)
        self.create_group_button.clicked.connect(self.on_create_group)
        self.delete_group_button.clicked.connect(self.on_delete_group)

    def on_create_group(self) -> None:
        self.remove_highlight_actor()

        irow = self.nrows
        new_key = f'Group {irow:d}'
        while new_key in self.keys:
            irow += 1
            new_key = f'Group {irow:d}'
        irow = self.nrows

        self.keys.append(new_key)
        group = Group(
            new_key,
            element_str='',
            node_str='',
            elements_pound=self.elements_pound,
            nodes_pound=self.nodes_pound,
            editable=True)
        self.out_data[irow] = group

        self.table.reset()
        self.table.addItems(self.keys)
        self.nrows += 1

        #----------------------------------
        # update internal parameters
        #self.out_data = items
        if self.imain > self.active_key:
            self.imain += 1

        #make the new group the default
        self.active_key = self.nrows - 1

        self.keys = get_groups_sorted_by_name(self.out_data)
        self.recreate_table()

    def recreate_table(self) -> None:
        # update gui; clear() would fire currentItemChanged with no item
        self.table.blockSignals(True)
        self.table.clear()
        self.table.addItems(self.keys)
        self.table.setCurrentRow(self.active_key)
        self.table.blockSignals(False)
        item = self.table.item(self.imain)

        #font = make_font(value, is_bold=True, is_italic=True)
        bold = QtGui.QFont()
        bold.setBold(True)
        bold.setItalic(True)
        item.setFont(bold)
        self.table.update()

        # update key
        name = self.keys[self.active_key]
        self._update_active_key_by_name(name)

    def on_delete_group(self) -> None:
        """
        Deletes the selected groups (not 'main'/'anti-main') from out_data.

        Notes
        -----
        out_data uses integer keys for groups and string keys for metadata
        (e.g., 'font_size', 'close').  It's edited in place, as the caller
        (on_set_modify_groups) holds the same dict.
        """
        self.remove_highlight_actor()
        rows_to_delete = [irow for irow in self._selected_rows()
                          if self.keys[irow] not in LOCKED_GROUP_NAMES]
        if len(rows_to_delete) == 0:
            return

        main_name = self.keys[self.imain]
        active_name = self.keys[self.active_key]
        int_keys = sorted(key for key in self.out_data if isinstance(key, int))
        groups = [self.out_data[key] for key in int_keys]
        for key in int_keys:
            del self.out_data[key]
        kept_groups = [group for irow, group in enumerate(groups)
                       if irow not in rows_to_delete]
        for irow, group in enumerate(kept_groups):
            self.out_data[irow] = group

        # update internal parameters
        self.keys = [group.name for group in kept_groups]
        self.nrows = len(self.keys)
        self.imain = self.keys.index(main_name) if main_name in self.keys else 0
        if active_name in self.keys:
            self.active_key = self.keys.index(active_name)
        else:
            self.active_key = min(min(rows_to_delete), self.nrows) - 1
            self.active_key = max(0, self.active_key)

        self.recreate_table()
        if main_name not in self.keys:
            self.on_set_as_main()
        self._update_gui_display()

    def on_set_as_main(self) -> None:
        self.remove_highlight_actor()
        bold = QtGui.QFont()
        bold.setBold(True)
        bold.setItalic(True)

        normal = QtGui.QFont()
        normal.setBold(False)
        normal.setItalic(False)

        obj: QListWidgetItem = self.table.item(self.imain)
        obj.setFont(normal)

        self.imain = self.active_key
        obj = self.table.item(self.imain)
        obj.setFont(bold)
        group = self.out_data[self.imain]
        self._default_elements = group.element_str
        self._default_nodes = group.node_str
        self._default_name = group.name
        self.on_update_main()

    def on_update_main(self) -> None:
        """adds/removes the elements to the main actor when add/remove is pressed"""
        group = self.out_data[self.imain]
        if self._default_name == group.name and self.win_parent is not None:
            gui: MainWindow = self.win_parent
            # we're not testing the menu
            gui.post_group(group, update_groups=True)

    def closeEvent(self, event) -> None:
        """closes the window"""
        self.remove_highlight_actor()
        self.out_data['close'] = True
        event.accept()

    def remove_highlight_actor(self) -> None:
        """removes the highlighted actor"""
        gui = self.win_parent
        remove_actors_from_gui(gui, self.actors, render=True)
        self.actors = []

    def on_highlight(self, nids=None, eids=None) -> None:
        """highlights the nodes"""
        gui = self.win_parent
        unused_name = self.keys[self.active_key]

        if gui is not None:
            self.remove_highlight_actor()
            ## TODO: super strange; doesn't work...
            mouse_actions = gui.mouse_actions
            grid = mouse_actions.get_grid(self.model_name)
            #all_nodes = mouse_actions.node_ids
            all_elements = mouse_actions.element_ids

            actors = create_highlighted_actors(gui, grid,
                                               all_nodes=None, nodes=nids,
                                               all_elements=all_elements, elements=eids,
                                               add_actors=False)
            if actors:
                add_actors_to_gui(gui, actors, render=True)
                self.actors = actors

    def on_highlight_elements(self) -> None:
        """highlights the active elements"""
        self.on_highlight(eids=self.eids)

    def on_select_by_changed(self, criterion: str) -> None:
        """Updates placeholder text for Add/Remove boxes when Select By changes."""
        placeholder = _SELECT_BY_PLACEHOLDERS.get(criterion, '')
        if hasattr(self.add_edit, 'setPlaceholderText'):
            self.add_edit.setPlaceholderText(placeholder)
            self.remove_edit.setPlaceholderText(placeholder)

    def _parse_bbox_text(self, text: str) -> list[Optional[float]]:
        """Parses 6 comma/space-separated bbox tokens (None/* for open bounds)."""
        tokens = [t for t in re.split(r'[,\s;]+', text.strip()) if t]
        if len(tokens) != 6:
            raise ValueError('Spatial BBox needs 6 values: xmin, xmax, ymin, ymax, zmin, zmax')
        bbox: list[Optional[float]] = []
        for tok in tokens:
            if tok.lower() in ('none', '*', 'null'):
                bbox.append(None)
            else:
                bbox.append(float(tok))
        return bbox

    def _resolve_criterion_eids(self, edit) -> tuple[np.ndarray, bool]:
        """Resolves element IDs from ``edit`` according to ``self.select_by_combo``."""
        criterion = self.select_by_combo.currentText()
        if criterion == 'Element IDs':
            return check_patran_syntax(edit, pound=self.elements_pound)

        text = str(edit.text()).strip()
        if not text or self.win_parent is None:
            edit.setStyleSheet(QLINEEDIT_ERROR)
            return np.zeros(0, dtype='int64'), False

        gui = self.win_parent
        try:
            if criterion == 'Property IDs':
                spec = {'property_ids': text}
            elif criterion == 'Material IDs':
                spec = {'material_ids': text}
            elif criterion == 'Element Types':
                spec = {'element_types': text}
            elif criterion == 'BDF Set':
                spec = {'set_ids': text}
            elif criterion == 'Spatial Clip':
                clips = [c.strip() for c in text.split(';') if c.strip()]
                spec = {'clip': clips}
            elif criterion == 'Spatial BBox':
                spec = {'bbox': self._parse_bbox_text(text)}
            else:
                raise ValueError(f'Unknown criterion={criterion!r}')
            eids = resolve_group_spec(gui, spec)
        except Exception:
            edit.setStyleSheet(QLINEEDIT_ERROR)
            return np.zeros(0, dtype='int64'), False

        edit.setStyleSheet(QLINEEDIT_GOOD)
        return eids, True

    def on_highlight_add(self) -> None:
        """highlights the elements to add"""
        eids, is_valid = self._resolve_criterion_eids(self.add_edit)
        if not is_valid:
            return
        self.on_highlight(eids=eids)

    def on_highlight_remove(self) -> None:
        """highlights the elements to remove"""
        eids, is_valid = self._resolve_criterion_eids(self.remove_edit)
        if not is_valid:
            return
        self.on_highlight(eids=eids)

    def on_add(self) -> None:
        self.remove_highlight_actor()
        eids, is_valid = self._resolve_criterion_eids(self.add_edit)
        #adict, is_valid = check_patran_syntax_dict(self.add_edit)
        if not is_valid:
            #self.add_edit.setStyleSheet(QLINEEDIT_ERROR)
            return

        self.eids = np.unique(np.hstack([self.eids, eids])).astype('int64')
        self._update_nids_from_eids()

        #self.nids = np.unique(np.hstack([self.nids, nids]))
        #self.nids = unique(hstack([self.nids, nids]))
        #self.eids = _add(adict, ['e', 'elem', 'element'], self.eids)
        #self.cids = _add(adict, ['c', 'cid', 'coord'], self.cids)
        self._apply_cids_eids_nids()

        self.add_edit.clear()
        self.add_edit.setStyleSheet(QLINEEDIT_GOOD)
        self.on_update_main()
        if self.out_data[self.active_key].is_visible:
            self._update_gui_display()

    def _get_nids_for_eids(self, eids: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Filters ``eids`` to valid model elements and returns ``(valid_eids, nids)``."""
        eids = np.unique(np.asarray(eids, dtype='int64'))
        gui = self.win_parent
        if gui is None:
            return eids, np.zeros(0, dtype='int64')

        models = getattr(gui, 'models', None)
        if isinstance(models, dict) and 'main' in models and hasattr(models['main'], 'elements'):
            model: BDF = models['main']
            # typed (or stale) ids may not be in the model; drop them
            # instead of crashing in get_node_ids_with_elements
            is_valid = np.array([eid in model.elements for eid in eids], dtype='bool')
            if not is_valid.all():
                bad_eids = eids[~is_valid]
                gui.log_warning(f'skipping element ids not in the model: {bad_eids.tolist()}')
                eids = eids[is_valid]
            nids = model.get_node_ids_with_elements(eids, return_array=True)
            return eids, np.asarray(nids, dtype='int64')

        # Fall back to VTK cell connectivity (e.g., nastranv, non-BDF, headless)
        all_eids = np.asarray(gui.element_ids, dtype='int64')
        is_valid = np.isin(eids, all_eids)
        if not is_valid.all():
            bad_eids = eids[~is_valid]
            gui.log_warning(f'skipping element ids not in the model: {bad_eids.tolist()}')
            eids = eids[is_valid]
        icells = np.where(np.isin(all_eids, eids))[0]
        if len(icells) == 0:
            return eids, np.zeros(0, dtype='int64')
        ipoints = get_cell_point_ids(gui.grid, icells)
        all_nids = np.asarray(gui.node_ids, dtype='int64')
        return eids, np.unique(all_nids[ipoints]).astype('int64')

    def _update_nids_from_eids(self) -> None:
        if self.win_parent is not None:
            self.eids, self.nids = self._get_nids_for_eids(self.eids)

    def _apply_cids_eids_nids(self) -> None:
        #ctext = _get_collapsed_text(self.cids)
        element_text = _get_collapsed_text(self.eids)
        node_text = _get_collapsed_text(self.nids)

        #self.coords_edit.setText(str(ctext.lstrip()))
        self.elements_edit.setText(str(element_text.lstrip()))
        self.nodes_edit.setText(str(node_text.lstrip()))
        self.out_data[self.active_key].element_ids = self.eids
        self.out_data[self.active_key].node_ids = self.nids

    def on_remove(self) -> None:
        self.remove_highlight_actor()
        eids, is_valid = self._resolve_criterion_eids(self.remove_edit)
        #adict, is_valid = check_patran_syntax_dict(self.remove_edit)

        if not is_valid:
            #self.remove_edit.setStyleSheet(QLINEEDIT_ERROR)
            return

        #self.eids = _remove(adict, ['e', 'elem', 'element'], self.eids)
        #self.cids = _remove(adict, ['c', 'cid', 'coord'], self.cids)
        self.eids = np.setdiff1d(self.eids, eids).astype('int64')
        self._update_nids_from_eids()
        self._apply_cids_eids_nids()

        self.remove_edit.clear()
        self.remove_edit.setStyleSheet(QLINEEDIT_GOOD)
        self.on_update_main()
        if self.out_data[self.active_key].is_visible:
            self._update_gui_display()

    def _unique_group_name(self, base_name: str) -> str:
        """Returns a sanitized group name not already in ``self.keys``."""
        clean = ' '.join(base_name.split()).strip()
        if not clean:
            clean = 'Group'
        name = clean
        suffix = 2
        while name in self.keys:
            name = f'{clean} ({suffix})'
            suffix += 1
        return name

    def _add_computed_group(self, base_name: str, eids: np.ndarray) -> str:
        """Creates a new group from ``eids`` in ``self.out_data`` and selects it."""
        self.remove_highlight_actor()
        name = self._unique_group_name(base_name)
        valid_eids, nids = self._get_nids_for_eids(eids)
        irow = self.nrows
        group = Group(
            name,
            element_str='',
            node_str='',
            elements_pound=self.elements_pound,
            nodes_pound=self.nodes_pound,
            editable=True)
        group.element_ids = valid_eids
        group.node_ids = nids
        self.out_data[irow] = group
        self.nrows += 1
        self.active_key = irow
        self.keys = get_groups_sorted_by_name(self.out_data)
        self.recreate_table()
        self._load_display_widgets()
        return name

    def on_union_groups(self) -> Optional[str]:
        """Creates a new group as the union of the selected groups."""
        rows = self._selected_rows()
        if len(rows) < 2:
            return None
        groups = [self.out_data[irow] for irow in rows]
        eids = np.unique(np.concatenate([g.element_ids for g in groups])).astype('int64')
        label = ' | '.join(g.name for g in groups)
        base_name = f'Union: {label}' if len(label) <= 40 else 'Union'
        return self._add_computed_group(base_name, eids)

    def on_intersect_groups(self) -> Optional[str]:
        """Creates a new group as the intersection of the selected groups."""
        rows = self._selected_rows()
        if len(rows) < 2:
            return None
        groups = [self.out_data[irow] for irow in rows]
        eids = np.asarray(groups[0].element_ids, dtype='int64')
        for g in groups[1:]:
            eids = np.intersect1d(eids, g.element_ids).astype('int64')
        label = ' & '.join(g.name for g in groups)
        base_name = f'Intersect: {label}' if len(label) <= 40 else 'Intersect'
        return self._add_computed_group(base_name, eids)

    def on_subtract_groups(self) -> Optional[str]:
        """Creates a new group by subtracting later selected groups from the first."""
        rows = self._selected_rows()
        if len(rows) < 2:
            return None
        groups = [self.out_data[irow] for irow in rows]
        base = np.asarray(groups[0].element_ids, dtype='int64')
        remove = np.unique(np.concatenate([g.element_ids for g in groups[1:]])).astype('int64')
        eids = np.setdiff1d(base, remove).astype('int64')
        label = ' - '.join(g.name for g in groups)
        base_name = f'Subtract: {label}' if len(label) <= 40 else f'Subtract: {groups[0].name}'
        return self._add_computed_group(base_name, eids)

    def on_invert_group(self) -> Optional[str]:
        """Creates a new group as the complement of the selected group (main - group)."""
        rows = self._selected_rows()
        if len(rows) != 1 or self.keys[rows[0]] == 'main':
            return None
        group = self.out_data[rows[0]]
        if 'main' in self.keys:
            main_eids = np.asarray(self.out_data[self.keys.index('main')].element_ids, dtype='int64')
        elif self.win_parent is not None:
            main_eids = np.asarray(self.win_parent.element_ids, dtype='int64')
        else:
            main_eids = np.zeros(0, dtype='int64')
        eids = np.setdiff1d(main_eids, group.element_ids).astype('int64')
        return self._add_computed_group(f'Invert: {group.name}', eids)

    def on_default_name(self) -> None:
        self.remove_highlight_actor()
        name = str(self._default_name)
        self.name_edit.setText(name)
        self.name_edit.setStyleSheet(QLINEEDIT_GOOD)

    def on_default_elements(self) -> None:
        self.remove_highlight_actor()
        element_str = str(self._default_elements)
        node_str = str(self._default_nodes)

        self.elements_edit.setText(element_str)
        #self.elements_edit.setStyleSheet(QLINEEDIT_GOOD)

        group = self.out_data[self.active_key]
        group.element_str = element_str
        group.node_str = node_str

    def check_name(self, cell: QLineEdit) -> tuple[Optional[str], bool]:
        cell_value = cell.text()
        try:
            text = str(cell_value).strip()
        except UnicodeEncodeError:
            cell.setStyleSheet(QLINEEDIT_ERROR)
            return None, False

        if len(text):
            cell.setStyleSheet(QLINEEDIT_GOOD)
            return text, True
        else:
            cell.setStyleSheet(QLINEEDIT_ERROR)
            return None, False

        if self._default_name != text:
            if self._default_name in self.out_data:
                cell.setStyleSheet(QLINEEDIT_GOOD)
                return text, True
            else:
                cell.setStyleSheet(QLINEEDIT_ERROR)
                return None, False

    def on_validate(self) -> bool:
        name, flag0 = self.check_name(self.name_edit)
        unused_elements, flag1 = check_patran_syntax(
            self.elements_edit, pound=self.elements_pound)
        #coords_value, flag2 = check_patran_syntax(
            #self.coords_edit, pound=self.coords_pound)

        if all([flag0, flag1]):
            self._default_name = name
            self._default_elements = self.eids
            self.out_data['clicked_ok'] = True
            self.out_data['close'] = True
            return True
        return False

    def on_apply(self, force=False) -> bool:
        passed = self.on_validate()
        if (passed or force) and self.win_parent is not None:
            self.win_parent._apply_modify_groups(self.out_data)
        return passed

    def on_ok(self) -> None:
        passed = self.on_apply()
        if passed:
            self.close()
            #self.destroy()

    def on_cancel(self) -> None:
        self.remove_highlight_actor()
        self.out_data['close'] = True
        self.close()

    def on_update_active_key(self, index: QListWidgetItem) -> None:
        self.update_active_key(index)
        #str(index.text())

    def on_current_item_changed(self, current: Optional[QListWidgetItem],
                                unused_previous: Optional[QListWidgetItem]) -> None:
        """the current group changed (click or arrow keys)"""
        if current is None:
            return
        self.update_active_key(current)
        self._load_display_widgets()

    #---------------------------------------------------------------------------
    # display properties
    def _selected_rows(self) -> list[int]:
        """the selected rows (or the current row if nothing is selected)"""
        rows = sorted({self.table.row(item) for item in self.table.selectedItems()})
        if len(rows) == 0:
            rows = [self.active_key]
        return rows

    def _selected_display_groups(self) -> list[Group]:
        """the selected groups that can be given display properties"""
        return [self.out_data[irow] for irow in self._selected_rows()
                if self.keys[irow] not in LOCKED_GROUP_NAMES]

    def _load_display_widgets(self) -> None:
        """sets the display widgets to the current group's values"""
        group: Group = self.out_data[self.active_key]
        self._is_loading_display = True
        self.display_checkbox.setChecked(group.is_visible)
        self.color_button.set_color(group.color)
        self.fringe_checkbox.setChecked(group.use_fringe)
        self.representation_combo.setCurrentText(group.representation)
        self.opacity_spinner.setValue(group.opacity)
        self.line_width_spinner.setValue(group.line_width)
        self.point_size_spinner.setValue(group.point_size)
        self._is_loading_display = False
        self._update_display_enabled()

    def _update_display_enabled(self) -> None:
        """the display widgets are disabled if only 'main' is selected"""
        enabled = len(self._selected_display_groups()) > 0
        for widget in (self.display_checkbox, self.color_label, self.color_button,
                       self.random_color_button, self.fringe_checkbox,
                       self.representation_label, self.representation_combo,
                       self.opacity_label, self.opacity_spinner,
                       self.line_width_label, self.line_width_spinner,
                       self.point_size_label, self.point_size_spinner):
            widget.setEnabled(enabled)
        self.delete_group_button.setEnabled(enabled)

        selected_rows = self._selected_rows()
        multi = len(selected_rows) >= 2
        self.union_button.setEnabled(multi)
        self.intersect_button.setEnabled(multi)
        self.subtract_button.setEnabled(multi)
        self.invert_button.setEnabled(
            len(selected_rows) == 1 and self.keys[selected_rows[0]] != 'main')

    def set_display(self, **kwargs) -> list[str]:
        """
        Sets display properties (see Group.set_display) on the selected
        groups and updates the gui

        Only the passed properties change, so changing the opacity of
        several groups keeps their colors.

        Returns
        -------
        names : list[str]
            the names of the changed groups
        """
        groups = self._selected_display_groups()
        for group in groups:
            group.set_display(**kwargs)
        if groups:
            self._update_gui_display()
        return [group.name for group in groups]

    def _update_gui_display(self) -> None:
        """pushes the groups to the gui and redraws the group actors"""
        gui = self.win_parent
        if gui is None:
            return
        gui.on_update_modify_groups(self.out_data)
        gui.update_group_actors()

    def on_display_visible(self, is_visible: bool) -> None:
        if not self._is_loading_display:
            self.set_display(is_visible=is_visible)

    def on_display_color(self) -> None:
        group: Group = self.out_data[self.active_key]
        qcolor = QtGui.QColor()
        qcolor.setRgbF(*group.color)
        qcolor = QColorDialog.getColor(qcolor, self, 'Choose Group Color')
        if not qcolor.isValid():
            return
        color = (qcolor.redF(), qcolor.greenF(), qcolor.blueF())
        self.color_button.set_color(color)
        self.set_display(color=color)

    def on_display_random_colors(self, checked: bool=False,
                                 rng: np.random.Generator | None=None) -> list[str]:
        """
        Gives each selected group a different random color

        Parameters
        ----------
        checked : bool
            unused (QPushButton.clicked passes it)
        rng : np.random.Generator; default=None
            the random generator (for repeatable tests)

        Returns
        -------
        names : list[str]
            the names of the recolored groups
        """
        groups = self._selected_display_groups()
        if len(groups) == 0:
            return []
        colors = get_random_group_colors(len(groups), rng=rng,
                                         avoid_colors=self._background_colors())
        for group, color in zip(groups, colors):
            group.set_display(color=color)
        self.color_button.set_color(self.out_data[self.active_key].color)
        self._update_gui_display()
        return [group.name for group in groups]

    def _background_colors(self) -> list[tuple[float, float, float]]:
        """the gui's background colors (both, for a gradient background)"""
        gui = self.win_parent
        if gui is None:
            return []
        settings = gui.settings
        colors = [tuple(settings.background_color)]
        if settings.use_gradient_background:
            colors.append(tuple(settings.background_color2))
        return colors

    def on_display_fringe(self, use_fringe: bool) -> None:
        if not self._is_loading_display:
            self.set_display(use_fringe=use_fringe)

    def on_display_representation(self, representation: str) -> None:
        if not self._is_loading_display:
            self.set_display(representation=representation)

    def on_display_opacity(self, opacity: float) -> None:
        if not self._is_loading_display:
            self.set_display(opacity=opacity)

    def on_display_line_width(self, line_width: int) -> None:
        if not self._is_loading_display:
            self.set_display(line_width=line_width)

    def on_display_point_size(self, point_size: int) -> None:
        if not self._is_loading_display:
            self.set_display(point_size=point_size)

    def update_active_key(self, index) -> None:
        #old_obj = self.out_data[self.imain]
        name = str(index.text())
        self._update_active_key_by_name(name)

    def _update_active_key_by_name(self, name: str) -> None:
        if name in self.keys:
            self.active_key = self.keys.index(name)
        else:
            # we (hopefully) just removed a row
            #self.active_key = self.keys[self.active_key]
            pass

        self.name_edit.setText(name)
        obj: Group = self.out_data[self.active_key]

        self.eids = parse_patran_syntax(obj.element_str, pound=obj.elements_pound)
        self.nids = parse_patran_syntax(obj.node_str, pound=obj.nodes_pound)
        self._default_elements = obj.element_str
        self._default_nodes = obj.node_str
        self._default_name = name
        self._apply_cids_eids_nids()

        self.set_as_main_button.setEnabled(True)

        if name in ('main', 'anti-main'):
            enabled = False
        #def qlineedit_set_read_only(qlineedit: QLineEdit, color) -> None:
            #self.elements_edit.setEnabled(False)
            self.elements_edit.setReadOnly(True)
            self.elements_edit.setStyleSheet(QLINEEDIT_DISABLED)
            if name == 'anti-main':
                self.set_as_main_button.setEnabled(False)
            #self.apply_button.setEnabled(False)
            #self.ok_button.setEnabled(False)
        else:
            enabled = True
            self.elements_highlight_button.setEnabled(True)
            self.add_label.setEnabled(True)
            self.add_highlight_button.setEnabled(True)
            self.remove_highlight_button.setEnabled(True)
            #self.apply_button.setEnabled(True)
            #self.ok_button.setEnabled(True)

        #self.name_label.setEnabled(enabled)
        self.name_edit.setReadOnly(not enabled)
        stylesheet = QLINEEDIT_GOOD if enabled else QLINEEDIT_DISABLED
        self.name_edit.setStyleSheet(stylesheet)

        self.name_set.setEnabled(enabled)
        self.name_button.setEnabled(enabled)
        #self.elements_label.setEnabled(enabled)
        self.elements_button.setEnabled(enabled)

        self.select_by_label.setEnabled(enabled)
        self.select_by_combo.setEnabled(enabled)

        self.add_label.setEnabled(enabled)
        self.add_button.setEnabled(enabled)
        self.add_highlight_button.setEnabled(enabled)
        self.add_edit.setEnabled(enabled)

        self.remove_label.setEnabled(enabled)
        self.remove_button.setEnabled(enabled)
        self.remove_highlight_button.setEnabled(enabled)
        self.remove_edit.setEnabled(enabled)

        self._update_display_enabled()

        # TODO: call default
        #self.elements_edit # obj.eids


def _add(adict, keys, values_to_add):
    value_stack = []
    for key in keys:
        if key not in adict:
            continue
        values = adict[key]
        value_stack.append(values)
    if value_stack:
        value_stack.append(values_to_add)
        values_add = np.unique(np.hstack(value_stack))
        return values_add
    return values_to_add

#def _simple_add(values_to_add):
    #value_stack.append(values_to_add)
    #values_add = np.unique(hstack(value_stack))
    #return values_add


def _remove(adict, keys, values_to_remove):
    value_stack = []
    for key in keys:
        if key not in adict:
            continue
        value_stack.append(adict[key])
    if value_stack:
        values_remove = np.unique(np.hstack(value_stack))
        return np.setdiff1d(values_to_remove, values_remove)
    return values_to_remove


def main() -> None:  # pragma: no cover
    # kills the program when you hit Cntl+C from the command line
    # doesn't save the current state as presumably there's been an error
    import signal
    signal.signal(signal.SIGINT, signal.SIG_DFL)

    import os
    os.environ['QT_API'] = 'pyside'
    #os.environ['QT_API'] = 'pyqt5'

    import sys
    # Someone is launching this directly
    # Create the QApplication
    app = QApplication(sys.argv)
    #The Main window

    nodes = {'node_str': '50:60',
             'nodes_pound': '103', }
    data = {
        'font_size': 8,
        0: Group(name='main', element_str='1:#', elements_pound='103', **nodes, editable=False),
        1: Group(name='wing', element_str='1:10', elements_pound='103', **nodes, editable=True),
        2: Group(name='fuselage1', element_str='50:60', elements_pound='103', **nodes, editable=True),
        3: Group(name='fuselage2', element_str='50:60', elements_pound='103', **nodes, editable=True),
        4: Group(name='fuselage3', element_str='50:60', elements_pound='103', **nodes, editable=True),
        5: Group(name='fuselage4', element_str='50:60', elements_pound='103', **nodes, editable=True),
        6: Group(name='fuselage5', element_str='50:60', elements_pound='103', **nodes, editable=True),
        7: Group(name='fuselage6', element_str='50:60', elements_pound='103', **nodes, editable=True),
        8: Group(name='fuselage7', element_str='50:60', elements_pound='103', **nodes, editable=True),
        9: Group(name='fuselage8', element_str='50:60', elements_pound='103', **nodes, editable=True),
        10: Group(name='fuselage9', element_str='50:60', elements_pound='103', **nodes, editable=True),
        11: Group(name='fuselage10', element_str='50:60', elements_pound='103', **nodes, editable=True),
        12: Group(name='fuselage11', element_str='50:60', elements_pound='103', **nodes, editable=True),
        13: Group(name='fuselage12', element_str='50:60', elements_pound='103', **nodes, editable=True),
        14: Group(name='fuselage13', element_str='50:60', elements_pound='103', **nodes, editable=True),
        15: Group(name='fuselage14', element_str='50:60', elements_pound='103', **nodes, editable=True),
    }
    main_window = GroupsModify(data, win_parent=None, group_active='main')
    main_window.show()
    # Enter the main loop
    app.exec_()


if __name__ == '__main__':  # pragma: no cover
    main()
