"""
References:
-----------
https://wiki.python.org/moin/PyQt/Distinguishing%20between%20click%20and%20double%20click
http://www.saltycrane.com/blog/2007/12/pyqt-43-qtableview-qabstracttablemodel/
http://stackoverflow.com/questions/12152060/how-does-the-keypressevent-method-work-in-this-program
"""
from __future__ import annotations
import os
from typing import Any, TYPE_CHECKING
from pyNastran.gui.limits import MAX_POINT_SIZE, MAX_LINE_WIDTH
#from pyNastran.gui.qt_version import qt_version #qt_int

from qtpy.QtCore import Qt, QModelIndex
from qtpy import QtCore, QtGui

from qtpy.QtWidgets import (
    QLabel, QLineEdit, QPushButton, QTableView, QApplication,
    QDoubleSpinBox, QSlider, QSpinBox, QCheckBox, QHBoxLayout, QGridLayout, QVBoxLayout,
    QButtonGroup, QColorDialog, QAbstractItemView, QComboBox, QWidget,
)

#from pyNastran.gui.menus.menu_utils import eval_float_from_string
from pyNastran.gui.utils.qt.pydialog import PyDialog
from pyNastran.gui.gui_objects.alt_geometry_storage import AltGeometry
from pyNastran.gui.gui_objects.coord_properties import CoordProperties
from pyNastran.gui.utils.qt.version import Background
from pyNastran.gui.menus.edit_geometry_properties.group_tree import GroupTreeView
from pyNastran.gui.menus.edit_geometry_properties.group_names import NON_ACTOR_KEYS
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.menus.edit_geometry_properties.edit_geometry_properties_object import EditGeometryPropertiesObject

#: the Scale choices for a point actor with a ``point_value`` (e.g., 'conm2');
#: 'points' -> fixed-size points.  The box is editable, so 'power:0.25' or
#: 'expr:sqrt(abs(v))' can be typed (see point_scaling.SCALE_NAMES; that module
#: isn't imported here to keep this dialog free of vtk)
POINT_SCALE_OFF = 'points'
POINT_SCALE_CHOICES = (POINT_SCALE_OFF, 'linear', 'sqrt', 'cbrt', 'square',
                       'log', 'rank', 'constant', 'range')


class SingleChoiceQTableView(QTableView):
    def __init__(self, *args, **kwargs):
        self.parent2 = args[0]

        # name is not required
        self.name = None
        if 'name' in kwargs:
            self.name = kwargs['name']
            del kwargs['name']

        #super(SingleChoiceQTableView, self).__init__()
        QTableView.__init__(self, *args, **kwargs) #Use QTableView constructor
        self.setSelectionMode(QAbstractItemView.SingleSelection)
        self.setSelectionBehavior(QAbstractItemView.SelectRows)

    def get_data(self):
        return self.model().items

    def update_data(self, data):  # not needed?
        #items = self.getModel() # just the data...
        #self.model().change_data(data) # doesn't work...
        items = self.model().items
        header_labels = self.model().header_labels

        parent = self.parent2
        table_model = Model(data, header_labels, parent=parent)
        self.setModel(table_model)

    def getModel(self):  # not needed?
        model = self.model() #tableView.model()
        return model.items
        #data = []
        #for row in range(model.rowCount()):
            #data.append([])
            #for column in range(model.columnCount()):
                #index = model.index(row, column)
                ## We suppose data are strings

                #role = QtCore.Qt.DisplayRole
                #data[row].append(str(model.data(index, role).toString()))
        #return data

    #def mouseDoubleClickEvent(self, event):
        #self.last = "Double Click"
        #index = self.currentIndex()
        #self.parent2.update_active_key(index)

    #def mousePressEvent(self, event):
    def mouseReleaseEvent(self, event):
        index = self.currentIndex()
        #print('index.row() =', index.row())
        irow = index.row()
        self.selectRow(irow)
        if irow == -1:  # null case
            return
        if self.name is None:
            self.parent2.update_active_key(index)
        else:
            self.parent2.update_active_key(self.name, index)

        #index = self.currentIndex()
        #self.parent2.update_active_key(index)

    #def clicked(self, event):
        #index = self.currentIndex()
        #self.parent2.update_active_key(index)

    #def performSingleClickAction(self):
        #index = self.currentIndex()
        #self.parent2.update_active_key(index)

    #def performSingleClickAction(self):
        #if self.last == "Click":
            #self.message = "Click"
            #self.update()

    def keyPressEvent(self, event): #Reimplement the event here, in your case, do nothing
        #if event.key() == QtCore.Qt.Key_Escape:
            #self.close()
        #return
        key = event.key()
        if key == Qt.Key_Delete:
            index = self.currentIndex()
            parent = self.parent()
            irow = index.row()
            if self.name is None:
                parent.on_delete(irow)
            else:
                #print('parent =', parent, type(parent))
                #print('parent2 =', self.parent2, type(self.parent2))
                self.parent2.on_delete(self.name, irow)

            #self.parent().on_delete(index.row()) # old
            #print('pressed delete')
        elif key in [Qt.Key_Up, Qt.Key_Left]:
            index = self.currentIndex()
            nrows = len(self.getModel())
            irow = max(0, index.row() - 1)
            irow = self.selectRow(irow)
            #print('pressed up; nrows=%s' % nrows)
        elif key in [Qt.Key_Down, Qt.Key_Right]:
            index = self.currentIndex()
            nrows = len(self.getModel())
            irow = min(nrows - 1, index.row() + 1)
            irow = self.selectRow(irow)
            #print('pressed down; nrows=%s' % nrows)
        else:
            print('pressed %r' % key)

class Model(QtCore.QAbstractTableModel):

    def __init__(self, items, header_labels, parent=None, *args):
        QtCore.QAbstractTableModel.__init__(self, parent, *args)
        self.items = items
        self.header_labels = header_labels

    #def adding_row(index):
        ## http://stackoverflow.com/questions/13109128/pyqt-qabstracttablemodel-never-updates-when-rows-are-added
        #self.beginInsertRows(self.createIndex(0, 0), index, index)
        #print('adding ', index)

    def rowCount(self, parent=QtCore.QModelIndex()):
        return len(self.items)

    def columnCount(self, parent=QtCore.QModelIndex()):
        return 1

    def data(self, index, role):
        if not index.isValid():
            #return QVariant()  # TODO: is this right?
            return
        elif role != QtCore.Qt.DisplayRole:
            #return QVariant()  # TODO: is this right?
            return

        row = index.row()
        if row < len(self.items):
            return str(self.items[row])  # TODO: is this right?
        else:
            #return QVariant()  # TODO: is this right?
            return

    def flags(self, index):
        return QtCore.Qt.ItemIsEnabled | QtCore.Qt.ItemIsSelectable #| QtCore.Qt.ItemIsEditable

    def headerData(self, section, orientation, role=QtCore.Qt.DisplayRole):
        if role == QtCore.Qt.DisplayRole and orientation == QtCore.Qt.Horizontal:
            return self.header_labels[section]
        return QtCore.QAbstractTableModel.headerData(self, section, orientation, role)

    def keyPressEvent(self, event):
        if event.key() == QtCore.Qt.Key_Escape:
            self.close()


class EditGeometryProperties(PyDialog):
    show_representation_toggles = False
    force = True
    def __init__(self, data, gui_obj: EditGeometryPropertiesObject,
                 is_gui: bool=True, win_parent=None,
                 group_func=None, group_rules=None):
        """
        +------------------+
        | Edit Actor Props |
        +------------------+------+
        |  v Coords (5)           |
        |      Global XYZ         |
        |      Coord 1            |
        |  v Bar Axes (4)         |
        |      BAR_y              |
        |  main                   |
        |                         |
        |  Active_Name    main    |
        |  Color          box     |
        |  Line_Width     2       |
        |  Point_Size     2       |
        |  Bar_Scale      2       |
        |  Scale          linear  |  (point actors with a point_value)
        |  Value          mass    |
        |  Opacity        0.5     |
        |  Show/Hide              |
        |                         |
        |    Apply   OK   Cancel  |
        +-------------------------+

        Parameters
        ----------
        group_func : callable(name, obj) -> str | None; default=None
            overrides how names are bucketed into groups;
            see ``group_names.group_geometry_names``
        group_rules : list[(str, str)]; default=None
            ``(group_name, regex)`` pairs supplied by the active format's IO
            class; None/empty leaves the list flat

        """
        PyDialog.__init__(self, data, win_parent)
        self.set_font_size(data['font_size'])
        del self.out_data['font_size']
        self.setWindowTitle('Edit Geometry Properties')
        self.is_gui = is_gui
        self.gui_obj = gui_obj
        assert isinstance(is_gui, bool), is_gui
        if is_gui and not hasattr(self.gui_obj, 'on_update_geometry_properties'):
            print(f'no on_update_geometry_properties in {str(self.gui_obj)}')
            # self.gui_obj.log_error(f'no on_update_geometry_properties in {str(self.gui_obj)}')
            return
        self.allow_update = True

        #default
        #self.win_parent = win_parent
        #self.out_data = data

        self.keys = data.keys()
        keys = self.keys
        items = [key for key in keys if key not in NON_ACTOR_KEYS]

        #nrows = len(keys)
        active_key = 'main'
        if 'main' not in items:
            active_key = items[0]
        self.active_key = active_key

        # the set of actors the widgets currently edit; for a single-row
        # selection this is just [active_key]
        self.active_names = [active_key]
        # True when a group header row is selected, which switches the widgets
        # into "only write the fields you touch" mode
        self.is_group_mode = False

        self.group_func = group_func
        self.group_rules = group_rules
        view = GroupTreeView(self, data, group_func=group_func,
                             group_rules=group_rules)
        self.table = view
        #self.opacity_edit.valueChanged.connect(self.on_opacity)
        #mListWidget, SIGNAL(itemClicked(QListWidgetItem*)), this, SLOT(itemClicked(QListWidgetItem*)));
        #self.table.itemClicked.connect(self.table.mouseDoubleClickEvent)

        actor_obj = data[self.active_key]
        if isinstance(actor_obj, CoordProperties):
            opacity = 1.0
            representation = 'coord'
            show = actor_obj.is_visible
            color = None
            line_width = 0
            point_size = 0
            bar_scale = 0
            name = 'Coord'
        else:
            name = actor_obj.name
            line_width = actor_obj.line_width
            point_size = actor_obj.point_size
            bar_scale = actor_obj.bar_scale
            opacity = actor_obj.opacity
            color = actor_obj.color
            show = actor_obj.is_visible
            representation = actor_obj.representation
        self.representation = representation

        self._default_is_apply = False
        self.name = QLabel("Name:")
        self.name_edit = QLineEdit(str(name))
        self.name_edit.setReadOnly(True)

        self.color = QLabel("Color:")
        self.color_edit = QPushButton()
        #self.color_edit.setFlat(True)

        if color is not None:
            qcolor = QtGui.QColor()
            qcolor.setRgb(*color)
            #print('color =%s' % str(color))
            palette = QtGui.QPalette(self.color_edit.palette()) # make a copy of the palette
            #palette.setColor(QtGui.QPalette.Active, QtGui.QPalette.Base, \
                             #qcolor)
            palette.setColor(Background, QtGui.QColor('blue'))  # ButtonText
            self.color_edit.setPalette(palette)

            self.color_edit.setStyleSheet("QPushButton {"
                                          "background-color: rgb(%s, %s, %s);" % tuple(color) +
                                          #"border:1px solid rgb(255, 170, 255); "
                                          "}")

        # a merged row (e.g., 'CBAR_y' + 'CBAR_z') keeps a color per actor,
        # so it gets one color button per actor instead of color_edit
        self.merged_colors = QWidget(self)
        self.merged_colors_layout = QHBoxLayout(self.merged_colors)
        self.merged_colors_layout.setContentsMargins(0, 0, 0, 0)
        self.merged_color_edits = {}
        self.merged_colors.setVisible(False)

        self.representation_label = QLabel('Representation:')
        self.checkbox_toggle = QCheckBox('Toggle')
        self.checkbox_wire = QCheckBox('Wireframe')
        self.checkbox_surf = QCheckBox('Surface/Solid')
        self.checkbox_point = QCheckBox('Point')
        #print('representation = %s' % self.representation)
        #self.check_point = QCheckBox()

        self.use_slider = True
        # True while the widgets are being repopulated from a newly selected
        # actor; suppresses the valueChanged handlers so that merely selecting
        # a group doesn't write the sampled values onto every member
        self._is_seeding = False
        self.is_opacity_edit_active = False
        self.is_opacity_edit_slider_active = False
        self.is_line_width_edit_active = False
        self.is_line_width_edit_slider_active = False

        self.is_point_size_edit_active = False
        self.is_point_size_edit_slider_active = False

        self.is_bar_scale_edit_active = False
        self.is_bar_scale_edit_slider_active = False

        self.opacity = QLabel('Opacity:')
        self.opacity_edit = QDoubleSpinBox(self)
        self.opacity_edit.setRange(0.1, 1.0)
        self.opacity_edit.setDecimals(2)
        self.opacity_edit.setSingleStep(0.05)
        self.opacity_edit.setValue(rounded_int(opacity))
        if self.use_slider:
            self.opacity_slider_edit = QSlider(QtCore.Qt.Horizontal)
            self.opacity_slider_edit.setRange(1, 10)
            self.opacity_slider_edit.setValue(rounded_int(opacity * 10))
            self.opacity_slider_edit.setTickInterval(1)
            self.opacity_slider_edit.setTickPosition(QSlider.TicksBelow)

        self.line_width = QLabel("Line Width:")
        self.line_width_edit = QSpinBox(self)
        self.line_width_edit.setRange(1, MAX_LINE_WIDTH)
        self.line_width_edit.setSingleStep(1)
        self.line_width_edit.setValue(line_width)
        if self.use_slider:
            self.line_width_slider_edit = QSlider(QtCore.Qt.Horizontal)
            self.line_width_slider_edit.setRange(1, MAX_LINE_WIDTH)
            self.line_width_slider_edit.setValue(line_width)
            self.line_width_slider_edit.setTickInterval(1)
            self.line_width_slider_edit.setTickPosition(QSlider.TicksBelow)

        if self.representation in ['point', 'surface']:
            self.line_width.setEnabled(False)
            self.line_width_edit.setEnabled(False)
            self.line_width_slider_edit.setEnabled(False)

        self.point_size = QLabel("Point Size:")
        self.point_size_edit = QSpinBox(self)
        self.point_size_edit.setRange(1, MAX_POINT_SIZE)
        self.point_size_edit.setSingleStep(1)
        self.point_size_edit.setValue(point_size)
        self.point_size.setVisible(False)
        self.point_size_edit.setVisible(False)
        if self.use_slider:
            self.point_size_slider_edit = QSlider(QtCore.Qt.Horizontal)
            self.point_size_slider_edit.setRange(1, MAX_POINT_SIZE)
            self.point_size_slider_edit.setValue(point_size)
            self.point_size_slider_edit.setTickInterval(1)
            self.point_size_slider_edit.setTickPosition(QSlider.TicksBelow)
            self.point_size_slider_edit.setVisible(False)

        if self.representation in ['wire', 'surface']:
            self.point_size.setEnabled(False)
            self.point_size_edit.setEnabled(False)
            if self.use_slider:
                self.point_size_slider_edit.setEnabled(False)

        self.bar_scale = QLabel("Bar Scale:")
        self.bar_scale_edit = QDoubleSpinBox(self)
        #self.bar_scale_edit.setRange(0.01, 1.0)  # was 0.1
        #self.bar_scale_edit.setRange(0.05, 5.0)
        # 2 decimals: 1 rounded the Nastran default (0.15) to 0.2 on selection
        self.bar_scale_edit.setDecimals(2)
        self.bar_scale_edit.setRange(0.01, 100.)
        self.bar_scale_edit.setSingleStep(0.05)
        self.bar_scale_edit.setValue(bar_scale)

        #if self.use_slider:
            #self.bar_scale_slider_edit = QSlider(QtCore.Qt.Horizontal)
            #self.bar_scale_slider_edit.setRange(1, 100)  # 1/0.05 = 100/5.0
            #self.bar_scale_slider_edit.setValue(opacity * 0.05)
            #self.bar_scale_slider_edit.setTickInterval(10)
            #self.bar_scale_slider_edit.setTickPosition(QSlider.TicksBelow)

        if self.representation != 'bar':
            self.bar_scale.setEnabled(False)
            self.bar_scale_edit.setEnabled(False)
            self.bar_scale.setVisible(False)
            self.bar_scale_edit.setVisible(False)
            #self.bar_scale_slider_edit.setVisible(False)
            #self.bar_scale_slider_edit.setEnabled(False)

        # point actors (e.g., 'conm2') drawn as spheres sized by a value
        self.point_scale = QLabel('Scale:')
        self.point_scale_edit = QComboBox(self)
        self.point_scale_edit.setEditable(True)
        self.point_scale_edit.setInsertPolicy(QComboBox.NoInsert)
        self.point_scale_edit.addItems(POINT_SCALE_CHOICES)
        self.point_scale_edit.setToolTip(
            "how the points are sized by the value; 'points' -> fixed-size points\n"
            "also: 'power:P' (e.g., power:0.25), 'expr:EXPR' (e.g., expr:sqrt(abs(v)))")
        self.point_value = QLabel('Value:')
        self.point_value_edit = QLineEdit('')
        self.point_value_edit.setReadOnly(True)
        self._seed_point_scale(actor_obj)

        # 2D shell actors with registered thickness/offset -> 3D solid elements
        self.checkbox_shell_3d = QCheckBox('3D Shells', self)
        self.checkbox_shell_3d.setToolTip(
            'Extrude 2D shell elements into 3D solid elements using their '
            'registered thickness and offset')
        self.shell_scale = QLabel('Shell Scale:')
        self.shell_scale_edit = QDoubleSpinBox(self)
        self.shell_scale_edit.setDecimals(2)
        self.shell_scale_edit.setRange(0.01, 1000.0)
        self.shell_scale_edit.setSingleStep(0.5)
        self.shell_scale_edit.setValue(1.0)
        self._seed_shell_thickness(actor_obj)

        # show/hide
        self.checkbox_show = QCheckBox("Show")
        self.checkbox_show.setChecked(show)

        if name == 'main':
            self.color.setEnabled(False)
            self.color_edit.setEnabled(False)
            self.point_size.setEnabled(False)
            self.point_size_edit.setEnabled(False)
            if self.use_slider:
                self.point_size_slider_edit.setEnabled(False)

        self.cancel_button = QPushButton("Close")

        self.create_layout()
        self.set_connections()

        # highlight the starting row now that every property widget exists
        # (the tree's selectionChanged handler touches them)
        self.table.select_name(self.active_key)

        if isinstance(actor_obj, CoordProperties):
            self.color_edit.hide()
            self.color.hide()
            self.opacity.hide()
            self.opacity_edit.hide()
            self.opacity_slider_edit.hide()
            self.line_width.hide()
            self.line_width_edit.hide()
            self.line_width_slider_edit.hide()

    def on_delete_names(self, names: list[str]) -> None:
        """deletes one or more actors by name"""
        names = [name for name in names
                 if name != 'main' and name in self.out_data]
        if not names:
            return

        for name in names:
            del self.out_data[name]
            if self.is_gui:
                self.win_parent.delete_actor(name)

        self.table.set_data(self.out_data)

        remaining = [name for name in self.out_data if name not in NON_ACTOR_KEYS]
        if not remaining:
            self.update()
            self.set_as_null()
            return

        new_name = 'main' if 'main' in remaining else remaining[0]
        self.table.select_name(new_name)
        self.update_active_names([new_name], is_group=False)

    def set_as_null(self):
        """sets the null case"""
        self.name.setVisible(False)
        self.name_edit.setVisible(False)
        self.color.setVisible(False)
        self.color_edit.setVisible(False)
        self.line_width.setVisible(False)
        self.line_width_edit.setVisible(False)
        self.point_size.setVisible(False)
        self.point_size_edit.setVisible(False)
        self.bar_scale.setVisible(False)
        self.bar_scale_edit.setVisible(False)
        self._set_point_scale_visible(False)
        self._set_shell_thickness_visible(False)
        self.opacity.setVisible(False)
        self.opacity_edit.setVisible(False)
        self.opacity_slider_edit.setVisible(False)
        self.point_size_slider_edit.setVisible(False)
        self.line_width_slider_edit.setVisible(False)
        self.checkbox_show.setVisible(False)

    def on_update_geometry_properties_window(self, data):
        """Not Implemented"""
        return
        #new_keys = sorted(data.keys())
        #if self.active_key in new_keys:
            #i = new_keys.index(self.active_key)
        #else:
            #i = 0
        #self.table.update_data(new_keys)
        #self.out_data = data
        #self.update_active_key(i)

    def update_active_key(self, index: QModelIndex) -> None:
        """
        Parameters
        ----------
        index : PyQt4.QtCore.QModelIndex
            the index of the list

        Internal Parameters
        -------------------
        name : str
            the name of obj
        obj : CoordProperties, AltGeometry
            the storage object for things like line_width, point_size, etc.
        """
        name = str(index.data())
        if name not in self.out_data:
            # a group header row; its label is decorated with a count
            return
        self.update_active_names([name], is_group=False)

    def update_active_names(self, names: list[str],
                            is_group: bool=False) -> None:
        """
        Points the property widgets at one or more actors.

        Parameters
        ----------
        names : list[str]
            the actors the widgets now edit
        is_group : bool; default=False
            True when a group header row was clicked; combined with a
            multi-name selection this puts the dialog in "only apply the
            fields you touch" mode so that selecting a group doesn't
            flatten per-actor differences (e.g. distinct colors)

        """
        names = [name for name in names if name in self.out_data]
        if not names:
            return

        self.active_names = names
        # a multi-actor selection never writes back wholesale
        self.is_group_mode = is_group or len(names) > 1

        # The group is only a suggestion; the children take precedence.
        # Seed the widgets (color, size, ...) from the first *shown* child,
        # so a hidden first child doesn't masquerade as the group's state.
        name = _first_visible_name(names, self.out_data)
        if self.is_group_mode:
            self.name_edit.setText(f'{len(names)} actors: ' + ', '.join(names[:3]) +
                                   ('...' if len(names) > 3 else ''))
        self.update_active_name(name, set_text=not self.is_group_mode)
        self._update_point_size_widgets(names)
        self._show_mixed_state(names)
        self._seed_show_checkbox(names)
        self._update_merged_colors(names)

    def _update_merged_colors(self, names: list[str]) -> None:
        """
        A merged row (one ``merge_name``) shows a color button per actor, so
        selecting the row doesn't flatten distinct colors (e.g., bar y=green,
        z=blue).  Line width, opacity, bar scale, ... apply to every actor.
        """
        layout = self.merged_colors_layout
        while layout.count():
            widget = layout.takeAt(0).widget()
            if widget is not None:
                widget.deleteLater()
        self.merged_color_edits = {}

        if not _is_merged_row(names, self.out_data):
            if not self.merged_colors.isHidden():
                # undo only what a previous merged row hid
                self.color_edit.setVisible(True)
            self.merged_colors.setVisible(False)
            return

        prefix = os.path.commonprefix(names)
        for name in names:
            label = name[len(prefix):].lstrip('_') or name
            button = QPushButton(label)
            button.setToolTip(name)
            _set_button_color(button, self.out_data[name].color)
            button.clicked.connect(
                lambda checked=False, namei=name: self.on_merged_color(namei))
            layout.addWidget(button)
            self.merged_color_edits[name] = button
        self.color_edit.setVisible(False)
        self.merged_colors.setVisible(True)
        _set_mixed(self.color, False)

    def on_merged_color(self, name: str) -> None:
        """called when one actor's color button in a merged row is clicked"""
        obj = self.out_data[name]
        col = QColorDialog.getColor(QtGui.QColor(*obj.color), self,
                                    f'Choose a {name} color')
        if col.isValid():
            obj.color = col.getRgbF()[:3]
            _set_button_color(self.merged_color_edits[name], obj.color)
        self.on_apply(force=self.force)

    def _seed_show_checkbox(self, names: list[str]) -> None:
        """
        Sets the Show checkbox from the visibility of every selected actor.

        all shown -> checked; none shown -> unchecked; mixed -> partially
        checked.  Clicking a partially checked box shows every actor.
        """
        visible = [bool(getattr(self.out_data[name], 'is_visible', True))
                   for name in names]
        self._is_seeding = True
        if all(visible):
            self.checkbox_show.setTristate(False)
            self.checkbox_show.setChecked(True)
        elif not any(visible):
            self.checkbox_show.setTristate(False)
            self.checkbox_show.setChecked(False)
        else:
            # setCheckState(PartiallyChecked) turns tristate on; on_show turns
            # it back off, so the user can't cycle into the mixed state
            self.checkbox_show.setCheckState(QtCore.Qt.PartiallyChecked)
        self._is_seeding = False

    def _show_mixed_state(self, names: list[str]) -> None:
        """
        Greys out the label of any property whose value differs across the
        selection, so it's obvious the displayed number is only a sample.
        """
        if len(names) < 2:
            for label in (self.color, self.opacity, self.line_width,
                          self.point_size, self.bar_scale, self.point_scale):
                _set_mixed(label, False)
            return

        objs = [self.out_data[name] for name in names]
        # a merged row keeps its per-actor colors (see _update_merged_colors)
        color_objs = objs[:1] if _is_merged_row(names, self.out_data) else objs
        # a merged row's boxes have an unused point_size; only the points count
        point_objs = [obj for obj in objs if _is_point_actor(obj)] or objs
        for label, attr, objsi in ((self.color, 'color', color_objs),
                                   (self.opacity, 'opacity', objs),
                                   (self.line_width, 'line_width', objs),
                                   (self.point_size, 'point_size', point_objs),
                                   (self.bar_scale, 'bar_scale', objs),
                                   (self.point_scale, 'point_scale', objs)):
            values = {getattr(obj, attr, None) for obj in objsi}
            _set_mixed(label, len(values) > 1)

    def update_active_name(self, name: str, set_text: bool=True) -> None:
        self.active_key = name
        if set_text:
            self.name_edit.setText(name)
        obj = self.out_data[name]
        if isinstance(obj, CoordProperties):
            opacity = 1.0
            representation = 'coord'
            is_visible = obj.is_visible
        elif isinstance(obj, AltGeometry):
            line_width = obj.line_width
            point_size = obj.point_size
            bar_scale = obj.bar_scale
            opacity = obj.opacity
            representation = obj.representation
            is_visible = obj.is_visible

            self.color_edit.setStyleSheet("QPushButton {"
                                          "background-color: rgb(%s, %s, %s);" % tuple(obj.color) +
                                          #"border:1px solid rgb(255, 170, 255); "
                                          "}")
            self.allow_update = False
            self.force = False
            self._is_seeding = True
            self.line_width_edit.setValue(line_width)
            self.point_size_edit.setValue(point_size)
            self.bar_scale_edit.setValue(bar_scale)
            self._is_seeding = False
            self.force = True
            self.allow_update = True
        else:  # pragma: no cover
            raise NotImplementedError(obj)
        self._seed_point_scale(obj)
        self._seed_shell_thickness(obj)

        #allowed_representations = [
            #'main', 'surface', 'coord', 'toggle', 'wire', 'point', 'bar']

        if self.representation != representation:
            self.representation = representation
            self.on_set_representation()
            #if representation not in allowed_representations:
                #msg = 'name=%r; representation=%r is invalid\nrepresentations=%r' % (
                    #name, representation, allowed_representations)

            if self.representation == 'coord':
                self.color.setVisible(False)
                self.color_edit.setVisible(False)
                self.line_width.setVisible(False)
                self.line_width_edit.setVisible(False)
                self.point_size.setVisible(False)
                self.point_size_edit.setVisible(False)
                self.bar_scale.setVisible(False)
                self.bar_scale_edit.setVisible(False)
                self.opacity.setVisible(False)
                self.opacity_edit.setVisible(False)
                if self.use_slider:
                    self.opacity_slider_edit.setVisible(False)
                    self.point_size_slider_edit.setVisible(False)
                    self.line_width_slider_edit.setVisible(False)
                    #self.bar_scale_slider_edit.setVisible(False)
            else:
                self.color.setVisible(True)
                self.color_edit.setVisible(True)
                self.line_width.setVisible(True)
                self.line_width_edit.setVisible(True)
                self.point_size.setVisible(True)
                self.point_size_edit.setVisible(True)
                self.bar_scale.setVisible(True)
                #self.bar_scale_edit.setVisible(True)
                self.opacity.setVisible(True)
                self.opacity_edit.setVisible(True)
                if self.use_slider:
                    self.opacity_slider_edit.setVisible(True)
                    self.line_width_slider_edit.setVisible(True)
                    self.point_size_slider_edit.setVisible(True)
                    #self.bar_scale_slider_edit.setVisible(True)

                if name == 'main':
                    self.color.setEnabled(False)
                    self.color_edit.setEnabled(False)
                    self.point_size.setEnabled(False)
                    self.point_size_edit.setEnabled(False)
                    self.line_width.setEnabled(True)
                    self.line_width_edit.setEnabled(True)
                    self.bar_scale.setEnabled(False)
                    self.bar_scale_edit.setEnabled(False)
                    show_points = False
                    show_line_width = True
                    show_bar_scale = False
                    if self.use_slider:
                        self.line_width_slider_edit.setEnabled(True)
                        #self.bar_scale_slider_edit.setVisible(False)
                else:
                    self.color.setEnabled(True)
                    self.color_edit.setEnabled(True)

                    show_points = False
                    if self.representation in ['point', 'wire+point']:
                        show_points = True

                    show_line_width = False
                    if self.representation in ['wire', 'wire+point', 'wire+surf', 'bar', 'toggle']:
                        show_line_width = True

                    if representation == 'bar':
                        show_bar_scale = True
                    else:
                        show_bar_scale = False
                    #self.bar_scale_button.setVisible(show_bar_scale)
                    #self.bar_scale_edit.setSingleStep(bar_scale / 10.)
                    #if self.use_slider:
                        #self.bar_scale_slider_edit.setEnabled(False)

                self.point_size.setEnabled(show_points)
                self.point_size_edit.setEnabled(show_points)
                self.point_size.setVisible(show_points)
                self.point_size_edit.setVisible(show_points)

                self.line_width.setEnabled(show_line_width)
                self.line_width_edit.setEnabled(show_line_width)

                self.bar_scale.setEnabled(show_bar_scale)
                self.bar_scale_edit.setEnabled(show_bar_scale)
                self.bar_scale.setVisible(show_bar_scale)
                self.bar_scale_edit.setVisible(show_bar_scale)
                if self.use_slider:
                    self.point_size_slider_edit.setEnabled(show_points)
                    self.point_size_slider_edit.setVisible(show_points)
                    self.line_width_slider_edit.setEnabled(show_line_width)


            #if self.representation in ['wire', 'surface']:

        self._update_point_size_widgets([name])
        self._is_seeding = True
        self.opacity_edit.setValue(opacity)
        #if self.use_slider:
            #self.opacity_slider_edit.setValue(opacity*10)
        self.checkbox_show.setChecked(is_visible)
        self._is_seeding = False

        passed = self.on_validate()
        #self.on_apply(force=True)  # TODO: was turned on...do I want this???
        #self.allow_update = True

    def create_layout(self) -> None:
        ok_cancel_box = QHBoxLayout()
        ok_cancel_box.addWidget(self.cancel_button)

        grid = QGridLayout()

        irow = 0
        grid.addWidget(self.name, irow, 0)
        grid.addWidget(self.name_edit, irow, 1)
        irow += 1

        grid.addWidget(self.color, irow, 0)
        grid.addWidget(self.color_edit, irow, 1)
        # same cell; only one of color_edit / merged_colors is shown
        grid.addWidget(self.merged_colors, irow, 1)
        irow += 1

        grid.addWidget(self.opacity, irow, 0)
        if self.use_slider:
            grid.addWidget(self.opacity_edit, irow, 2)
            grid.addWidget(self.opacity_slider_edit, irow, 1)
        else:
            grid.addWidget(self.opacity_edit, irow, 1)
        irow += 1

        grid.addWidget(self.line_width, irow, 0)
        if self.use_slider:
            grid.addWidget(self.line_width_edit, irow, 2)
            grid.addWidget(self.line_width_slider_edit, irow, 1)
        else:
            grid.addWidget(self.line_width_edit, irow, 1)
        irow += 1

        grid.addWidget(self.point_size, irow, 0)
        if self.use_slider:
            grid.addWidget(self.point_size_edit, irow, 2)
            grid.addWidget(self.point_size_slider_edit, irow, 1)
        else:
            grid.addWidget(self.point_size_edit, irow, 1)
        irow += 1

        grid.addWidget(self.bar_scale, irow, 0)
        if self.use_slider and 0:
            grid.addWidget(self.bar_scale_edit, irow, 2)
            grid.addWidget(self.bar_scale_slider_edit, irow, 1)
        else:
            grid.addWidget(self.bar_scale_edit, irow, 1)
        irow += 1

        grid.addWidget(self.point_scale, irow, 0)
        grid.addWidget(self.point_scale_edit, irow, 1)
        irow += 1
        grid.addWidget(self.point_value, irow, 0)
        grid.addWidget(self.point_value_edit, irow, 1)
        irow += 1

        grid.addWidget(self.checkbox_shell_3d, irow, 0, 1, 2)
        irow += 1
        grid.addWidget(self.shell_scale, irow, 0)
        grid.addWidget(self.shell_scale_edit, irow, 1)
        irow += 1

        wire_surf_checkboxes = QButtonGroup(self)
        wire_surf_checkboxes.addButton(self.checkbox_surf)
        wire_surf_checkboxes.addButton(self.checkbox_wire)
        wire_surf_checkboxes.addButton(self.checkbox_point)
        for key, datai in self.out_data.items():
            #print(key, datai)
            if key in NON_ACTOR_KEYS:
                continue
            self.representation = datai.representation
            self.on_set_representation()

        vbox = QVBoxLayout()
        vbox.addWidget(self.table, stretch=1)
        vbox.addLayout(grid)

        vbox1 = QVBoxLayout()
        vbox1.addWidget(self.checkbox_toggle)
        vbox1.addWidget(self.checkbox_wire)
        vbox1.addWidget(self.checkbox_surf)
        vbox1.addWidget(self.checkbox_point)

        vbox2 = QVBoxLayout()
        vbox2.addWidget(self.checkbox_show)

        vbox.addLayout(vbox1)
        vbox.addLayout(vbox2)

        vbox.addStretch()
        #vbox.addWidget(self.check_apply)
        vbox.addLayout(ok_cancel_box)
        self.setLayout(vbox)

    def on_set_representation(self) -> None:
        is_point, is_surf, is_wire, is_follow = get_representation_flags(
            self.representation)
        if not self.show_representation_toggles:
            is_point = False
            is_surf = False
            is_wire = False
            is_follow = False

        self.checkbox_toggle.setVisible(is_follow)
        self.checkbox_wire.setVisible(is_wire)
        self.checkbox_surf.setVisible(is_surf)
        self.checkbox_point.setVisible(is_point)

    def set_connections(self) -> None:
        """creates the actions for the menu"""
        self.opacity_edit.valueChanged.connect(self.on_opacity)
        self.line_width_edit.valueChanged.connect(self.on_line_width)
        self.point_size_edit.valueChanged.connect(self.on_point_size)
        self.bar_scale_edit.valueChanged.connect(self.on_bar_scale)
        # picked from the list or typed + Enter (not on every keystroke)
        self.point_scale_edit.activated.connect(self.on_point_scale)
        self.checkbox_shell_3d.clicked.connect(self.on_shell_3d)
        self.shell_scale_edit.valueChanged.connect(self.on_shell_scale)

        if self.use_slider:
            self.opacity_slider_edit.valueChanged.connect(self.on_opacity_slider)
            self.line_width_slider_edit.valueChanged.connect(self.on_line_width_slider)
            self.point_size_slider_edit.valueChanged.connect(self.on_point_size_slider)
            #self.bar_scale_slider_edit.valueChanged.connect(self.on_bar_scale_slider)

        # self.connect(self.opacity_edit, QtCore.SIGNAL('clicked()'), self.on_opacity)
        # self.connect(self.line_width, QtCore.SIGNAL('clicked()'), self.on_line_width)
        # self.connect(self.point_size, QtCore.SIGNAL('clicked()'), self.on_point_size)

        self.color_edit.clicked.connect(self.on_color)
        self.checkbox_show.clicked.connect(self.on_show)
        self.cancel_button.clicked.connect(self.on_cancel)
        # closeEvent

    def keyPressEvent(self, event) -> None:
        key = event.key()
        #print(f'key = {key!r}')
        #if key in [QtCore.Qt.Key_Up, QtCore.Qt.Key_Left]:
        #    up
        #if key in [QtCore.Qt.Key_Down, QtCore.Qt.Key_Right]:
        #    down
        if key == QtCore.Qt.Key_Escape:
            self.close()

    def closeEvent(self, event) -> None:
        self.on_cancel()

    def _active_names(self) -> list[str]:
        """the selected actor names"""
        names = getattr(self, 'active_names', None) or [self.active_key]
        return [name for name in names if name in self.out_data]

    def _targets(self):
        """the actor objects the current edit applies to"""
        return [self.out_data[name] for name in self._active_names()]

    def _set_on_targets(self, attr: str, value) -> None:
        """
        Writes a property to every selected actor.

        Skipped entirely while the widgets are being seeded from a new
        selection, which is what makes "only apply the fields you touch"
        work: an untouched widget never reaches this function.
        """
        if self._is_seeding:
            return
        for obj in self._targets():
            if hasattr(obj, attr):
                setattr(obj, attr, value)

    def on_color(self):
        """called when the user clicks on the color box"""
        name = self.active_key
        obj = self.out_data[name]
        rgb_color_ints = obj.color

        names = getattr(self, 'active_names', None) or [name]
        msg = name if len(names) == 1 else f'{len(names)} actors'
        col = QColorDialog.getColor(QtGui.QColor(*rgb_color_ints), self, "Choose a %s color" % msg)
        if col.isValid():
            color_float = col.getRgbF()[:3]
            self._set_on_targets('color', color_float)
            color_int = [int(colori * 255) for colori in color_float]
            self.color_edit.setStyleSheet("QPushButton {"
                                          "background-color: rgb(%s, %s, %s);" % tuple(color_int) +
                                          #"border:1px solid rgb(255, 170, 255); "
                                          "}")
            _set_mixed(self.color, False)
        self.on_apply(force=self.force)
        #print(self.allow_update)

    def on_show(self):
        """shows the actor(s)"""
        # a click on a partially checked (mixed) box lands on Checked
        is_checked = self.checkbox_show.checkState() != QtCore.Qt.Unchecked
        self.checkbox_show.setTristate(False)
        self.checkbox_show.setChecked(is_checked)
        self._set_on_targets('is_visible', is_checked)
        self.on_apply(force=self.force)

    def on_line_width(self):
        """increases/decreases the wireframe (for solid bodies) or the bar thickness"""
        if self._is_seeding:
            return
        self.is_line_width_edit_active = True
        line_width = self.line_width_edit.value()
        self._set_on_targets('line_width', line_width)
        _set_mixed(self.line_width, False)
        if not self.is_line_width_edit_slider_active:
            if self.use_slider:
                self.line_width_slider_edit.setValue(line_width)
            self.is_line_width_edit_active = False
        self.on_apply(force=self.force)
        self.is_line_width_edit_active = False

    def on_line_width_slider(self):
        """increases/decreases the wireframe (for solid bodies) or the bar thickness"""
        self.is_line_width_edit_slider_active = True
        #name = self.active_key
        line_width = self.line_width_slider_edit.value()
        if not self.is_line_width_edit_active:
            self.line_width_edit.setValue(line_width)
        self.is_line_width_edit_slider_active = False

    def on_point_size(self):
        """increases/decreases the point size"""
        if self._is_seeding:
            return
        self.is_point_size_edit_active = True
        point_size = self.point_size_edit.value()
        # a merged row (spline boxes + points): only the points have a size
        point_objs = [obj for obj in self._targets() if _is_point_actor(obj)]
        if point_objs:
            for obj in point_objs:
                obj.point_size = point_size
        else:
            self._set_on_targets('point_size', point_size)
        _set_mixed(self.point_size, False)
        if not self.is_point_size_edit_slider_active:
            if self.use_slider:
                self.point_size_slider_edit.setValue(point_size)
            self.is_point_size_edit_active = False
        self.on_apply(force=self.force)
        self.is_point_size_edit_active = False

    def on_point_size_slider(self):
        """increases/decreases the point size"""
        self.is_point_size_edit_slider_active = True
        #name = self.active_key
        point_size = self.point_size_slider_edit.value()
        if not self.is_point_size_edit_active:
            self.point_size_edit.setValue(point_size)
        self.is_point_size_edit_slider_active = False

    def on_bar_scale(self):
        """
        Vectors start at some xyz coordinate and can increase in length.
        Increases/decreases the length scale factor.
        """
        if self._is_seeding:
            return
        self.is_bar_scale_edit_active = True
        float_bar_scale = self.bar_scale_edit.value()
        self._set_on_targets('bar_scale', float_bar_scale)
        _set_mixed(self.bar_scale, False)
        if not self.is_bar_scale_edit_slider_active:
            #int_bar_scale = int(round(float_bar_scale * 20, 0))
            #if self.use_slider:
                #self.bar_scale_slider_edit.setValue(int_bar_scale)
            self.is_bar_scale_edit_active = False
        self.on_apply(force=self.force)
        self.is_bar_scale_edit_active = False

    def _seed_point_scale(self, obj: AltGeometry | CoordProperties) -> None:
        """shows Scale/Value only for point actors with a ``point_value``"""
        point_value = getattr(obj, 'point_value', '')
        self._set_point_scale_visible(bool(point_value))
        if not point_value:
            return
        scale = obj.point_scale or POINT_SCALE_OFF
        self._is_seeding = True
        self.point_scale_edit.setCurrentText(scale)
        self.point_value_edit.setText(point_value)
        self._is_seeding = False

    def _update_point_size_widgets(self, names: list[str]) -> None:
        """
        Point Size is shown if any selected actor is a point actor, including
        a point actor drawn as scaled spheres (its representation is then
        'surface', but the point size sets the sphere size; see
        set_point_scaling).

        Notes
        -----
        A merged row (a spline's boxes + structure points) is seeded from its
        first actor, the boxes ('toggle'), which would hide Point Size, so the
        value is seeded from the first point actor instead.
        """
        objs = [self.out_data[name] for name in names
                if name != 'main' and isinstance(self.out_data[name], AltGeometry)]
        if not objs:
            return
        point_objs = [obj for obj in objs if _is_point_actor(obj)]
        show_points = bool(point_objs)
        if show_points and len(objs) > 1:
            # like the other widgets: the first shown point actor wins
            visible = [obj for obj in point_objs if obj.is_visible]
            point_size = (visible or point_objs)[0].point_size
            self._is_seeding = True
            self.point_size_edit.setValue(point_size)
            if self.use_slider:
                self.point_size_slider_edit.setValue(point_size)
            self._is_seeding = False
        widgets = [self.point_size, self.point_size_edit]
        if self.use_slider:
            widgets.append(self.point_size_slider_edit)
        for widget in widgets:
            widget.setEnabled(show_points)
            widget.setVisible(show_points)

    def _set_point_scale_visible(self, is_visible: bool) -> None:
        for widget in (self.point_scale, self.point_scale_edit,
                       self.point_value, self.point_value_edit):
            widget.setVisible(is_visible)

    def _seed_shell_thickness(self, obj: AltGeometry | CoordProperties) -> None:
        """shows 3D Shells / Shell Scale only for actors with registered thickness"""
        has_shell = bool(getattr(obj, 'has_shell_thickness', False))
        self._set_shell_thickness_visible(has_shell)
        if not has_shell:
            return
        show_3d = bool(getattr(obj, 'show_shell_thickness', False))
        scale = float(getattr(obj, 'shell_scale', 1.0))
        if scale <= 0.0:
            scale = 1.0
        self._is_seeding = True
        self.checkbox_shell_3d.setChecked(show_3d)
        self.shell_scale_edit.setValue(scale)
        self.shell_scale.setEnabled(show_3d)
        self.shell_scale_edit.setEnabled(show_3d)
        self._is_seeding = False

    def _set_shell_thickness_visible(self, is_visible: bool) -> None:
        for widget in (self.checkbox_shell_3d, self.shell_scale, self.shell_scale_edit):
            widget.setVisible(is_visible)

    def on_shell_3d(self) -> None:
        """toggles 3D extruded shell rendering on/off for the active actor(s)"""
        if self._is_seeding:
            return
        is_checked = self.checkbox_shell_3d.isChecked()
        self.shell_scale.setEnabled(is_checked)
        self.shell_scale_edit.setEnabled(is_checked)
        for obj in self._targets():
            if getattr(obj, 'has_shell_thickness', False):
                obj.show_shell_thickness = is_checked
        self.on_apply(force=self.force)

    def on_shell_scale(self) -> None:
        """updates the 3D shell thickness scale factor for the active actor(s)"""
        if self._is_seeding:
            return
        scale = float(self.shell_scale_edit.value())
        for obj in self._targets():
            if getattr(obj, 'has_shell_thickness', False):
                obj.shell_scale = scale
        if self.checkbox_shell_3d.isChecked():
            self.on_apply(force=self.force)

    def on_point_scale(self) -> None:
        """
        Draws the point actor(s) as spheres sized by the value, or as points.

        The scale is checked when it's applied (on_update_geometry_properties);
        a bad one is logged and the actor keeps its previous scale.
        """
        if self._is_seeding:
            return
        scale = self.point_scale_edit.currentText().strip()
        if scale in ('', POINT_SCALE_OFF, 'none', 'None'):
            scale = ''
        for obj in self._targets():
            if getattr(obj, 'point_value', ''):
                obj.point_scale = scale
        _set_mixed(self.point_scale, False)
        self.on_apply(force=self.force)
        # after the apply, which flips the representation (point <-> surface)
        self._update_point_size_widgets(self._active_names())

    def on_bar_scale_slider(self):
        """
        Vectors start at some xyz coordinate and can increase in length.
        Increases/decreases the length scale factor.
        """
        self.is_bar_scale_edit_slider_active = True
        #name = self.active_key
        int_bar_scale = self.bar_scale_slider_edit.value()
        if not self.is_bar_scale_edit_active:
            float_bar_scale = int_bar_scale / 20.
            self.bar_scale_edit.setValue(float_bar_scale)
        self.is_bar_scale_edit_slider_active = False

    def on_opacity(self):
        """
        opacity = 1.0 (solid/opaque)
        opacity = 0.0 (invisible)
        """
        if self._is_seeding:
            return
        self.is_opacity_edit_active = True
        float_opacity = self.opacity_edit.value()
        self._set_on_targets('opacity', float_opacity)
        _set_mixed(self.opacity, False)
        if not self.is_opacity_edit_slider_active:
            int_opacity = int(round(float_opacity * 10, 0))
            if self.use_slider:
                self.opacity_slider_edit.setValue(int_opacity)
            self.is_opacity_edit_active = False
        self.on_apply(force=self.force)
        self.is_opacity_edit_active = False

    def on_opacity_slider(self):
        """
        opacity = 1.0 (solid/opaque)
        opacity = 0.0 (invisible)
        """
        self.is_opacity_edit_slider_active = True
        #name = self.active_key
        int_opacity = self.opacity_slider_edit.value()
        if not self.is_opacity_edit_active:
            float_opacity = int_opacity / 10.
            self.opacity_edit.setValue(float_opacity)
        self.is_opacity_edit_slider_active = False

    def on_validate(self):
        self.out_data['clicked_ok'] = True
        self.out_data['clicked_cancel'] = False

        if getattr(self, 'is_group_mode', False):
            # multi-actor selection: the individual on_* handlers have already
            # written the fields the user actually touched.  Flushing every
            # widget here would overwrite the per-actor values we're
            # deliberately preserving.
            return True

        old_obj = self.out_data[self.active_key]
        old_obj.line_width = self.line_width_edit.value()
        old_obj.point_size = self.point_size_edit.value()
        old_obj.bar_scale = self.bar_scale_edit.value()
        old_obj.opacity = self.opacity_edit.value()
        #old_obj.color = self.color_edit
        old_obj.is_visible = self.checkbox_show.isChecked()
        return True
        #name_value, flag0 = self.check_name(self.name_edit)
        #ox_value, flag1 = check_float(self.transparency_edit)
        #if flag0 and flag1:
            #self.out_data['clicked_ok'] = True
            #return True
        #return False

    def on_apply(self, force: bool=False):
        passed = self.on_validate()
        #print("passed=%s force=%s allow=%s" % (passed, force, self.allow_update))
        if (passed or force) and self.allow_update and self.is_gui:
            #print('obj = %s' % self.out_data[self.active_key])
            names = getattr(self, 'active_names', None) or [self.active_key]
            names = [name for name in names if name in self.out_data]
            if names:
                name_arg = names[0] if len(names) == 1 else names
                self.gui_obj.on_update_geometry_properties(self.out_data, name=name_arg)
        return passed

    def on_cancel(self):
        passed = self.on_apply(force=True)
        if passed:
            self.close()
            #self.destroy()

def rounded_int(value: int | float) -> int:
    """rounds a value that *should* be an integer"""
    return int(round(value, 0))


def _first_visible_name(names: list[str], out_data: dict[str, Any]) -> str:
    """the first shown actor in ``names``; ``names[0]`` if none are shown"""
    for name in names:
        if getattr(out_data[name], 'is_visible', False):
            return name
    return names[0]


def _is_merged_row(names: list[str], out_data: dict[str, Any]) -> bool:
    """True if ``names`` is exactly one merged row (2+ actors, one merge_name)"""
    merge_names = {getattr(out_data[name], 'merge_name', '') for name in names}
    return len(names) > 1 and len(merge_names) == 1 and '' not in merge_names


def _set_button_color(button: QPushButton, color: tuple[int, int, int]) -> None:
    """paints a color button; ``color`` is the 0-255 AltGeometry.color"""
    button.setStyleSheet(
        'QPushButton {background-color: rgb(%s, %s, %s);}' % tuple(color))


def _is_point_actor(obj: Any) -> bool:
    """True for an actor drawn as points (or as spheres scaled by a value)"""
    if not isinstance(obj, AltGeometry):
        return False
    return (obj.representation in ('point', 'wire+point') or
            bool(obj.point_value and obj.point_scale))


def _set_mixed(label: QLabel, is_mixed: bool) -> None:
    """
    Marks a property label as 'mixed' when the selected actors disagree
    on its value, so it's clear the displayed number is only a sample and
    that the actors won't be changed unless the widget is touched.
    """
    base = label.text().replace(' (mixed)', '')
    if is_mixed:
        label.setText(base + ' (mixed)')
        label.setStyleSheet('QLabel { color: gray; font-style: italic; }')
    else:
        label.setText(base)
        label.setStyleSheet('')


def get_representation_flags(representation: str) -> tuple[bool, bool, bool, bool]:
    is_point = False
    is_surf = False
    is_wire = False
    is_follow = False
    if representation == 'coord':
        pass
    elif representation == 'bar':
        pass
    elif representation == 'main':
        is_point = True
        is_surf = True
        is_wire = True
        is_follow = False
    elif representation == 'toggle':
        is_point = True
        is_surf = True
        is_wire = True
        is_follow = True
    elif representation == 'point':
        is_point = True
    elif representation == 'wire':
        is_wire = True
    elif representation == 'surface':
        is_surf = True
    elif representation == 'wire+point':
        is_point = True
        is_wire = True
    elif representation == 'wire+surf':
        is_surf = True
        is_wire = True
    else:  # pragma: no cover
        print(f'representation={representation!r}*****')
        return
        raise RuntimeError(self.representation)
    return is_point, is_surf, is_wire, is_follow

def main():  # pragma: no cover
    """gui independent way to test the program"""
    # kills the program when you hit Cntl+C from the command line
    # doesn't save the current state as presumably there's been an error
    import signal
    signal.signal(signal.SIGINT, signal.SIG_DFL)


    import sys
    # Someone is launching this directly
    # Create the QApplication
    app = QApplication(sys.argv)
    parent = app
    red = (255, 0, 0)
    blue = (0, 0, 255)
    green = (0, 255, 0)
    purple = (255, 0, 255)

    # representation
    # * main - main mesh
    # * toggle - change with main mesh
    # * wire - always wireframe
    # * point - always points
    # * wire+point - point (vertex) and wireframe allowed
    # * surface - always surface
    # * bar - this can use bar scale
    data = {
        'font_size' : 10,
        'toggle' : AltGeometry(parent, 'toggle', color=green, line_width=3, opacity=0.2, representation='toggle'),
        'Global XYZ': CoordProperties('Global XYZ', 'xyz', True, 1.0),
        'Coord 1': CoordProperties('Coord 1', 'xyz', True, 1.0),
        'Coord 2': CoordProperties('Coord 2', 'xyz', True, 1.0),
        'Coord 10': CoordProperties('Coord 10', 'xyz', True, 1.0),
        'BAR_y' : AltGeometry(parent, 'BAR_y', color=green, line_width=2, opacity=0.4, bar_scale=1.0, representation='bar'),
        'BAR_z' : AltGeometry(parent, 'BAR_z', color=purple, line_width=2, opacity=0.4, bar_scale=1.0, representation='bar'),
        'TUBE_y' : AltGeometry(parent, 'TUBE_y', color=blue, line_width=2, opacity=0.4, bar_scale=1.0, representation='bar'),
        'wire' : AltGeometry(parent, 'wire', color=purple, line_width=4, opacity=0.3, representation='wire'),
        'wire+point' : AltGeometry(parent, 'wire+point', color=blue, line_width=2, opacity=0.1, bar_scale=1.0, representation='wire+point'),
        'wire+surf' : AltGeometry(parent, 'wire+surf', display='Surface', color=blue, line_width=2, opacity=0.1, bar_scale=1.0, representation='wire+surf'),
        'main' : AltGeometry(parent, 'main', color=red, line_width=1, opacity=0.0, representation='main'),
        'point' : AltGeometry(parent, 'point', color=blue, opacity=0.1, representation='point'),
        'surface' : AltGeometry(parent, 'surface', color=blue, opacity=0.1, representation='surface'),
    }
    main_window = EditGeometryProperties(data, None, is_gui=False, win_parent=None)
    main_window.show()
    # Enter the main loop
    app.exec_()


if __name__ == "__main__":  # pragma: no cover
    main()
