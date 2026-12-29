"""
defines:
 - LegendPropertiesWindow

"""
from __future__ import annotations
import os
from typing import Optional, Any, TYPE_CHECKING

from qtpy import QtCore
from qtpy.QtGui import QFont
from qtpy import QtGui
from qtpy.QtWidgets import (
    QApplication, QLabel, QPushButton, QLineEdit, QComboBox, QWidget, QRadioButton,
    QButtonGroup, QGridLayout, QHBoxLayout, QVBoxLayout, QCheckBox, QColorDialog,
    QDoubleSpinBox)

from pyNastran.utils.numpy_utils import float_types
from pyNastran.utils.locale import func_str, func_str_or_none
from pyNastran.gui.utils.colormaps import colormap_keys
from pyNastran.gui.utils.qt.pydialog import PyDialog, QIntEdit, QFloatEdit, make_font
from pyNastran.gui.utils.qt.checks.qlineedit import (
    check_float, check_format, check_name_str,
    check_positive_int_or_blank, QLINEEDIT_GOOD, QLINEEDIT_ERROR)
from pyNastran.gui.utils.qt.qpush_button_color import QPushButtonColor
from pyNastran.gui.qt_version import qt_int as qt_version

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.menus.legend.legend_object import LegendObject


ANIMATE_TOOLTIP_OFF = 'This must be a displacement-like result to animate'
ANIMATE_TOOLTIP_ON = 'Creates an scale/phase/time animation'
# the Color Map entry for '': the result uses the Preferences colormap
DEFAULT_COLORMAP_LABEL = 'Default'


class LegendPropertiesWindow(PyDialog):
    """
    +-------------------+
    | Legend Properties |
    +-----------------------+
    | Title  ______ Default |
    | Min    ______ Default |
    | Max    ______ Default |
    | Format ______ Default |
    | Scale  ______ Default |
    | Phase  ______ Default |
    | Number of Colors ____ |
    | Number of Labels ____ |
    | Label Size       ____ | (TODO)
    | ColorMap         ____ | (TODO)
    | x Above Max      color|
    | x Below Min      color|
    |                       |
    | x Min/Max (Blue->Red) |
    | o Max/Min (Red->Blue) |
    |                       |
    | x Vertical/Horizontal |
    | x Show/Hide           |
    |                       |
    |        Animate        |
    |    Apply OK Cancel    |
    +-----------------------+
    """

    def __init__(self, data: dict[str, Any],
                 win_parent=None,
                 show_animation_button: bool=True):
        PyDialog.__init__(self, data, win_parent)
        self.is_gui = win_parent is not None

        self._updated_legend = False
        self.external_call = True

        #if win_parent is None:
        self._icase_fringe = data['icase_fringe']
        self._icase_disp = data['icase_disp']
        self._icase_vector = data['icase_vector']
        #else:
            #self._icase_fringe = data['icase']
            #self._icase_disp = data['icase']
            #self._icase_vector = data['icase']

        self._default_icase_fringe = self._icase_fringe
        self._default_icase_disp = self._icase_disp
        self._default_icase_vector = self._icase_vector
        #print('*icase_fringe=%s icase_disp=%s icase_vector=%s' % (
            #self._default_icase_fringe, self._default_icase_disp, self._default_icase_vector))

        self._default_title = data.get('default_title', data['title'])
        self._title = data['title']
        self._default_min = data.get('default_min', data['min_value'])
        self._min = data['min_value']
        self._default_max = data.get('default_max', data['max_value'])
        self._max = data['max_value']
        self._default_filter_value = data.get('default_filter_value', data['filter_value'])
        self._filter_value = data['filter_value']

        self._default_scale = data['default_scale']
        self._scale = data['scale']

        #if win_parent is None:
        self._default_arrow_scale = data['default_arrow_scale']
        self._arrow_scale = data['arrow_scale']
        #else:
            #self._default_arrow_scale = data['default_scale']
            #self._arrow_scale = data['scale']

        self._default_phase = data['default_phase']
        self._phase = data['phase']

        self._default_format = data['default_format']
        self._format = data['format']

        self._default_labelsize = data['default_labelsize']
        self._labelsize = data['labelsize']

        self._default_nlabels = data['default_nlabels']
        self._nlabels = data['nlabels']

        self._default_ncolors = data['default_ncolors']
        self._ncolors = data['ncolors']

        self._default_colormap = data['default_colormap']
        self._colormap = data['colormap']
        #self._default_colormap_settings = data['settings_colormap']

        # global (stored in Settings), not per result
        self._use_above_range_color = data['use_above_range_color']
        self._above_range_color = tuple(data['above_range_color'])
        self._use_below_range_color = data['use_below_range_color']
        self._below_range_color = tuple(data['below_range_color'])

        self._threshold_min = data.get('threshold_min', None)
        self._use_threshold_min = data.get('use_threshold_min', self._threshold_min is not None)
        self._threshold_max = data.get('threshold_max', None)
        self._use_threshold_max = data.get('use_threshold_max', self._threshold_max is not None)
        self._nan_color = tuple(data.get('nan_color', (1., 1., 1.)))
        self._nan_opacity = float(data.get('nan_opacity', 1.0))

        self._default_is_low_to_high = data['is_low_to_high']

        self._default_is_discrete = data['is_discrete']
        self._default_is_horizontal = data['is_horizontal']
        self._default_is_shown = data['is_shown']
        self._is_fringe = data['is_fringe']

        self._update_defaults_to_blank()

        self.setWindowTitle('Legend Properties')
        self.create_widgets(show_animation_button=show_animation_button)
        self.create_layout()
        self.set_connections()
        self.set_font_size(data['font_size'])
        self.set_legend_text_size(data.get('legend_text_size', 0))

    @property
    def settings(self) -> dict[str, Any]:
        if not self.is_gui:
            data = {
                'animation_frame_rate': 30,
                'animation_time': 2.0,
            }
            return data
        return self.win_parent.settings

    def _update_defaults_to_blank(self):
        """Changes the default (None) to a blank string"""
        if self._default_colormap is None:
            self._default_colormap = ''
        if self._default_labelsize in {None, -1}:
            self._default_labelsize = ''
        if self._default_ncolors in {None, -1}:
            self._default_ncolors = ''
        if self._default_nlabels in {None, -1}:
            self._default_nlabels = ''

        if self._colormap is None:
            self._colormap = ''
        if self._labelsize in {None, -1}:
            self._labelsize = ''
        if self._ncolors in {None, -1}:
            self._ncolors = ''
        if self._nlabels in {None, -1}:
            self._nlabels = ''

    def update_legend(self,
                      icase_fringe: int,
                      icase_disp: int,
                      icase_vector: int,
                      title: str,
                      min_value: float, max_value: float,
                      filter_value: Optional[float],
                      data_format: str,
                      nlabels: int, labelsize: int,
                      ncolors: int, colormap: str,
                      is_fringe: bool,
                      scale, phase,
                      arrow_scale,

                      default_title: str,
                      default_min_value, default_max_value,
                      default_filter_value: Optional[float],
                      default_data_format: str,
                      default_nlabels: int, default_labelsize: int,
                      default_ncolors: int, default_colormap: str,
                      default_scale: float, default_phase: float,
                      default_arrow_scale: float,
                      font_size: int=8,
                      is_method_array: bool=False,
                      external_call=False):
        """
        We need to update the legend if there's been a result change request
        """
        self.external_call = external_call
        self.set_font_size(font_size)

        update_fringe = False
        update_disp = False
        update_vector = False
        #print('update_legend; fringe=%s disp=%s vector=%s' % (
            #icase_fringe, icase_disp, icase_vector))
        #print('update_legend; default: fringe=%s disp=%s vector=%s' % (
        #    self._default_icase_fringe, self._default_icase_disp, self._default_icase_vector))
        if (icase_fringe != self._default_icase_fringe or
                default_title != self._default_title or
                default_min_value != self._default_min or
                default_max_value != self._default_max):
            self._icase_fringe = icase_fringe
            self._default_icase_fringe = icase_fringe
            update_fringe = True

        #is_fringe = icase_fringe is not None
        is_disp = icase_disp is not None
        is_vector = icase_vector is not None

        if icase_disp != self._default_icase_disp:
            assert isinstance(scale, float_types), 'scale=%r type=%s' % (scale, type(scale))
            #assert isinstance(default_scale, float), 'default_scale=%r' % default_scale
            self._icase_disp = icase_disp
            self._default_icase_disp = icase_disp
            self._default_scale = default_scale
            self._default_phase = default_phase
            update_disp = True

        if icase_vector != self._default_icase_vector:
            assert isinstance(arrow_scale, float_types), 'arrow_scale=%r type=%s' % (arrow_scale, type(scale))
            #assert isinstance(default_arrow_scale, float), 'default_arrow_scale=%r' % default_arrow_scale
            self._icase_vector = icase_vector
            self._default_icase_vector = icase_vector
            self._default_arrow_scale = default_arrow_scale
            update_vector = True

        #print('*update_legend; default: fringe=%s disp=%s vector=%s' % (
        #    self._default_icase_fringe, self._default_icase_disp, self._default_icase_vector))
        #print('update_fringe=%s update_disp=%s update_vector=%s' % (
        #    update_fringe, update_disp, update_vector))
        #print('is_fringe=%s is_disp=%s is_vector=%s' % (
        #    is_fringe, is_disp, is_vector))

        if update_fringe:
            self._icase_fringe = icase_fringe
            self._default_icase_fringe = icase_fringe

            self._default_title = default_title
            self._title = title
            self._default_min = default_min_value
            self._min = min_value
            self._default_max = default_max_value
            self._max = max_value
            self._default_filter_value = default_filter_value
            self._filter_value = filter_value
            self._default_format = default_data_format
            #self._default_is_low_to_high = is_low_to_high
            #self._default_is_horizontal = is_horizontal_scalar_bar
            self._default_nlabels = default_nlabels
            self._default_labelsize = default_labelsize
            self._default_ncolors = default_ncolors
            self._default_colormap = default_colormap
            self._is_fringe = is_fringe

            if colormap is None:
                colormap = ''
            if labelsize in {None, -1}:
                labelsize = ''
            if ncolors in {None, -1}:
                ncolors = ''
            if nlabels in {None, -1}:
                nlabels = ''

        self._update_defaults_to_blank()

        #-----------------------------------------------------------------------
        update = update_fringe or update_disp or update_vector
        if update:
            #self.scale_label.setEnabled(is_disp)
            #self.scale_edit.setEnabled(is_disp)
            #self.scale_button.setEnabled(is_disp)
            self.scale_label.setVisible(is_disp)
            self.scale_edit.setVisible(is_disp)
            self.scale_button.setVisible(is_disp)

            is_complex_disp = self._default_phase is not None
            self.phase_label.setVisible(is_complex_disp)
            self.phase_edit.setVisible(is_complex_disp)
            self.phase_button.setVisible(is_complex_disp)

            self._scale = set_cell_to_blank_if_value_is_none(self.scale_edit, scale)
            self._phase = set_cell_to_blank_if_value_is_none(self.phase_edit, phase)

        if self._default_icase_disp is None:  # or self._default_icase_vector is None:
            self.animate_button.setEnabled(False)
            self.animate_button.setToolTip(ANIMATE_TOOLTIP_OFF)
        else:
            self.animate_button.setEnabled(True)
            self.animate_button.setToolTip(ANIMATE_TOOLTIP_ON)

        #-----------------------------------------------------------------------
        if update:
            #self.arrow_scale_label.setEnabled(is_vector)
            #self.arrow_scale_edit.setEnabled(is_vector)
            #self.arrow_scale_button.setEnabled(is_vector)
            self.arrow_scale_label.setVisible(is_vector)
            self.arrow_scale_edit.setVisible(is_vector)
            self.arrow_scale_button.setVisible(is_vector)
            self._arrow_scale = set_cell_to_blank_if_value_is_none(
                self.arrow_scale_edit, arrow_scale)

        #-----------------------------------------------------------------------
        if update_fringe:
            #self.on_default_title()
            #self.on_default_min()
            #self.on_default_max()
            #self.on_default_format()
            #self.on_default_scale()
            # reset defaults
            self.title_edit.setText(title)
            self.title_edit.setStyleSheet(QLINEEDIT_GOOD)

            self.min_edit.setText(func_str_or_none(min_value))
            self.min_edit.setStyleSheet(QLINEEDIT_GOOD)

            self.max_edit.setText(func_str_or_none(max_value))
            self.max_edit.setStyleSheet(QLINEEDIT_GOOD)

            self.filter_value_edit.setText(func_str_or_none(filter_value))
            self.filter_value_edit.setStyleSheet(QLINEEDIT_GOOD)

            self.format_edit.setText(str(data_format))
            self.format_edit.setStyleSheet(QLINEEDIT_GOOD)

            self.nlabels_edit.setText(str(nlabels))
            self.nlabels_edit.setStyleSheet(QLINEEDIT_GOOD)

            self.labelsize_edit.setText(str(labelsize))
            self.labelsize_edit.setStyleSheet(QLINEEDIT_GOOD)

            self.ncolors_edit.setText(str(ncolors))
            self.ncolors_edit.setStyleSheet(QLINEEDIT_GOOD)

            self.colormap_edit.setCurrentIndex(_colormap_index(colormap))
            self._set_legend_fringe(self._is_fringe)

        if update:
            self.on_apply()
            self.external_call = True
        #print('---------------------------------')

    def clear_disp(self):
        """hides dispacement blocks"""
        self._icase_disp = None
        self._default_icase_disp = None
        self.scale_label.setVisible(False)
        self.scale_edit.setVisible(False)
        self.scale_button.setVisible(False)
        self.phase_label.setVisible(False)
        self.phase_edit.setVisible(False)
        self.phase_button.setVisible(False)

    def clear_vector(self):
        """hides vector blocks"""
        self._icase_vector = None
        self._default_icase_vector = None
        self.arrow_scale_label.setVisible(False)
        self.arrow_scale_edit.setVisible(False)
        self.arrow_scale_button.setVisible(False)

    def clear(self):
        """hides fringe, displacemnt, and vector blocks"""
        self._icase_fringe = None
        self._default_icase_fringe = None
        self._set_legend_fringe(False)
        self.clear_disp()
        self.clear_vector()

    def _set_legend_fringe(self, is_fringe: bool) -> None:
        """
        Show/hide buttons if we don't have a result.  This is used for normals.
        A result can still exist (i.e., icase_fringe is not None).
        """
        # lots of hacking for the Normal vectors
        self._is_fringe = is_fringe
        #self._default_icase_fringe = None
        enable = True
        if not is_fringe:
            enable = False

        show_title = self._icase_fringe is not None
        self.title_label.setVisible(show_title)
        self.title_edit.setVisible(show_title)
        self.title_button.setVisible(show_title)

        objs = [
            self.max_label, self.max_edit, self.max_button,
            self.min_label, self.min_edit, self.min_button,
            self.show_radio, self.hide_radio,
            self.low_to_high_radio, self.high_to_low_radio,
            self.format_label, self.format_edit, self.format_button,
            self.nlabels_label, self.nlabels_edit, self.nlabels_button,
            self.labelsize_label, self.labelsize_edit, self.labelsize_button,
            self.ncolors_label, self.ncolors_edit, self.ncolors_button,
            self.discrete_checkbox,
            self.grid2_title, self.vertical_radio, self.horizontal_radio,
            self.colormap_label, self.colormap_edit, self.colormap_button,
            self.above_range_checkbox, self.above_range_color_edit,
            self.below_range_checkbox, self.below_range_color_edit,
            self.threshold_min_checkbox, self.threshold_min_edit,
            self.threshold_max_checkbox, self.threshold_max_edit,
            self.nan_color_label, self.nan_color_edit,
            self.nan_opacity_label, self.nan_opacity_edit,
        ]
        for obj in objs:
            obj.setVisible(enable)

    def create_widgets(self, show_animation_button: bool=True) -> None:
        """creates the menu objects"""
        # title
        self.title_label = QLabel("Title:")
        self.title_edit = QLineEdit(str(self._title))
        self.title_button = QPushButton("Default")

        # Min
        self.min_label = QLabel("Min:")
        self.min_edit = QFloatEdit(func_str_or_none(self._min))
        self.min_button = QPushButton("Default")

        # Max
        self.max_label = QLabel("Max:")
        self.max_edit = QFloatEdit(func_str_or_none(self._max))
        self.max_button = QPushButton("Default")

        # Filter
        self.filter_value_label = QLabel("Filter:")
        self.filter_value_edit = QFloatEdit(func_str_or_none(self._filter_value))
        self.filter_value_button = QPushButton("Default")
        for obj in [self.filter_value_label, self.filter_value_edit, self.filter_value_button]:
            obj.setVisible(False)

        #---------------------------------------
        # Format
        self.format_label = QLabel("Format (e.g. %.3f, %g, %.6e):")
        self.format_edit = QLineEdit(str(self._format))
        self.format_button = QPushButton("Default")

        #---------------------------------------
        # Scale
        self.scale_label = QLabel('True Scale:')
        self.scale_edit = QFloatEdit(func_str_or_none(self._scale))
        self.scale_button = QPushButton('Default')
        if self._icase_disp is None:
            self.scale_label.setVisible(False)
            self.scale_edit.setVisible(False)
            self.scale_button.setVisible(False)
        # Phase
        self.phase_label = QLabel('Phase (deg):')
        self.phase_edit = QFloatEdit(func_str_or_none(self._phase))
        self.phase_button = QPushButton('Default')
        if self._icase_disp is None or self._default_phase is None:
            self.phase_label.setVisible(False)
            self.phase_edit.setVisible(False)
            self.phase_button.setVisible(False)
            self.phase_edit.setText('0.0')

        #---------------------------------------
        self.arrow_scale_label = QLabel('Arrow Scale:')
        self.arrow_scale_edit = QFloatEdit(func_str_or_none(self._arrow_scale))
        self.arrow_scale_button = QPushButton('Default')
        if self._icase_vector is None:
            self.arrow_scale_label.setVisible(False)
            self.arrow_scale_edit.setVisible(False)
            self.arrow_scale_button.setVisible(False)

        #tip = QtGui.QToolTip()
        #tip.setTe
        #self.format_edit.toolTip(tip)

        #---------------------------------------
        # nlabels
        self.nlabels_label = QLabel('Number of Labels:')
        self.nlabels_edit = QIntEdit(func_str_or_none(self._nlabels))
        self.nlabels_button = QPushButton('Default')

        self.labelsize_label = QLabel('Label Size:')
        self.labelsize_edit = QIntEdit(func_str_or_none(self._labelsize))
        self.labelsize_edit.setToolTip(
            'The legend label font size in pixels (the title is 25% bigger).\n'
            'Blank: the Preferences Legend Text Size')
        self.labelsize_button = QPushButton('Default')

        self.ncolors_label = QLabel('Number of Colors:')
        self.ncolors_edit = QIntEdit(func_str_or_none(self._ncolors))
        self.ncolors_edit.setToolTip(
            'The number of color bands (Discrete Colors).\n'
            'Blank: Number of Labels - 1, so the labels are on the band edges')
        self.ncolors_button = QPushButton("Default")
        self.discrete_checkbox = QCheckBox('Discrete Colors')
        self.discrete_checkbox.setChecked(bool(self._default_is_discrete))
        self.discrete_checkbox.setToolTip(
            'Checked: the model and legend are Number of Colors constant bands\n'
            'Unchecked: a smooth blend (applies to all results)')

        self.colormap_label = QLabel('Color Map:')
        self.colormap_edit = QComboBox(self)
        self.colormap_button = QPushButton("Default")
        self.colormap_edit.addItem(DEFAULT_COLORMAP_LABEL)
        for key in colormap_keys:
            self.colormap_edit.addItem(key)
        self.colormap_edit.setToolTip(
            f'{DEFAULT_COLORMAP_LABEL}: the Preferences color map (follows it when changed)')
        self.colormap_edit.setCurrentIndex(_colormap_index(self._colormap))

        # colors for values outside min/max (otherwise clamped to the end colors)
        self.above_range_checkbox = QCheckBox('Above Max Color:')
        self.above_range_checkbox.setChecked(self._use_above_range_color)
        self.above_range_checkbox.setToolTip('Color values above Max with a separate color')
        self.above_range_color_edit = QPushButtonColor(_color_int(self._above_range_color))
        self.above_range_color_edit.setEnabled(self._use_above_range_color)

        self.below_range_checkbox = QCheckBox('Below Min Color:')
        self.below_range_checkbox.setChecked(self._use_below_range_color)
        self.below_range_checkbox.setToolTip('Color values below Min with a separate color')
        self.below_range_color_edit = QPushButtonColor(_color_int(self._below_range_color))
        self.below_range_color_edit.setEnabled(self._use_below_range_color)

        # threshold (values outside [threshold_min, threshold_max] are masked to NaN)
        self.threshold_min_checkbox = QCheckBox('Threshold Min:')
        self.threshold_min_checkbox.setChecked(bool(self._use_threshold_min))
        self.threshold_min_checkbox.setToolTip('Mask fringe values below this threshold to NaN')
        tmin_initial = self._threshold_min if self._threshold_min is not None else self._min
        self.threshold_min_edit = QFloatEdit(func_str_or_none(tmin_initial))
        self.threshold_min_edit.setEnabled(bool(self._use_threshold_min))

        self.threshold_max_checkbox = QCheckBox('Threshold Max:')
        self.threshold_max_checkbox.setChecked(bool(self._use_threshold_max))
        self.threshold_max_checkbox.setToolTip('Mask fringe values above this threshold to NaN')
        tmax_initial = self._threshold_max if self._threshold_max is not None else self._max
        self.threshold_max_edit = QFloatEdit(func_str_or_none(tmax_initial))
        self.threshold_max_edit.setEnabled(bool(self._use_threshold_max))

        self.nan_color_label = QLabel('NaN Color:')
        self.nan_color_edit = QPushButtonColor(_color_int(self._nan_color))
        self.nan_color_edit.setToolTip('Color of NaN (including thresholded) cells/nodes')

        self.nan_opacity_label = QLabel('NaN Opacity:')
        self.nan_opacity_edit = QDoubleSpinBox()
        self.nan_opacity_edit.setRange(0.0, 1.0)
        self.nan_opacity_edit.setSingleStep(0.05)
        self.nan_opacity_edit.setDecimals(2)
        self.nan_opacity_edit.setValue(self._nan_opacity)
        self.nan_opacity_edit.setToolTip(
            'Opacity of NaN (including thresholded) cells/nodes\n'
            '0.0: hidden; 0.15: ghosted context; 1.0: solid')

        # --------------------------------------------------------------
        # the header
        self.grid2_title = QLabel('Color Scale:')

        # red/blue or blue/red
        self.low_to_high_radio = QRadioButton('Low -> High')
        self.high_to_low_radio = QRadioButton('High -> Low')
        widget = QWidget(self)
        low_to_high_group = QButtonGroup(widget)
        low_to_high_group.addButton(self.low_to_high_radio)
        low_to_high_group.addButton(self.high_to_low_radio)
        self.low_to_high_radio.setChecked(self._default_is_low_to_high)
        self.high_to_low_radio.setChecked(not self._default_is_low_to_high)

        # horizontal / vertical
        self.horizontal_radio = QRadioButton('Horizontal')
        self.vertical_radio = QRadioButton('Vertical')
        widget = QWidget(self)
        horizontal_vertical_group = QButtonGroup(widget)
        horizontal_vertical_group.addButton(self.horizontal_radio)
        horizontal_vertical_group.addButton(self.vertical_radio)
        self.horizontal_radio.setChecked(self._default_is_horizontal)
        self.vertical_radio.setChecked(not self._default_is_horizontal)

        # on / off
        self.show_radio = QRadioButton('Show')
        self.hide_radio = QRadioButton('Hide')
        widget = QWidget(self)
        show_hide_group = QButtonGroup(widget)
        show_hide_group.addButton(self.show_radio)
        show_hide_group.addButton(self.hide_radio)
        self.show_radio.setChecked(self._default_is_shown)
        self.hide_radio.setChecked(not self._default_is_shown)

        # --------------------------------------------------------------

        if self._icase_fringe is None:
            self.title_label.setVisible(False)
            self.title_edit.setVisible(False)
            self.title_button.setVisible(False)

        if not self._is_fringe:
            objs = [
                self.max_label, self.max_edit, self.max_button,
                self.min_label, self.min_edit, self.min_button,
                self.show_radio, self.hide_radio,
                self.low_to_high_radio, self.high_to_low_radio,
                self.format_label, self.format_edit, self.format_button,
                self.nlabels_label, self.nlabels_edit, self.nlabels_button,
                self.labelsize_label, self.labelsize_edit, self.labelsize_button,
            self.ncolors_label, self.ncolors_edit, self.ncolors_button,
            self.discrete_checkbox,
                self.grid2_title, self.vertical_radio, self.horizontal_radio,
                self.colormap_label, self.colormap_edit, self.colormap_button,
                self.above_range_checkbox, self.above_range_color_edit,
                self.below_range_checkbox, self.below_range_color_edit,
                self.threshold_min_checkbox, self.threshold_min_edit,
                self.threshold_max_checkbox, self.threshold_max_edit,
                self.nan_color_label, self.nan_color_edit,
                self.nan_opacity_label, self.nan_opacity_edit,
            ]
            for obj in objs:
                obj.hide()

        self.animate_button = QPushButton('Create Animation')
        self.animate_button.setVisible(show_animation_button)
        #self.advanced_button = QPushButton('Advanced')

        if self._default_icase_disp is None:  # or self._default_icase_vector is None:
            self.animate_button.setEnabled(False)
            self.animate_button.setToolTip(ANIMATE_TOOLTIP_OFF)
        else:
            self.animate_button.setEnabled(True)
            self.animate_button.setToolTip(ANIMATE_TOOLTIP_ON)

        # closing
        self.apply_button = QPushButton('Apply')
        self.ok_button = QPushButton('OK')
        self.cancel_button = QPushButton('Cancel')

    def create_layout(self) -> None:
        """displays the menu objects"""
        grid = QGridLayout()
        irow = 0
        grid.addWidget(self.title_label, irow, 0)
        grid.addWidget(self.title_edit, irow, 1)
        grid.addWidget(self.title_button, irow, 2)
        irow += 1

        grid.addWidget(self.min_label, irow, 0)
        grid.addWidget(self.min_edit, irow, 1)
        grid.addWidget(self.min_button, irow, 2)
        irow += 1

        grid.addWidget(self.max_label, irow, 0)
        grid.addWidget(self.max_edit, irow, 1)
        grid.addWidget(self.max_button, irow, 2)
        irow += 1

        grid.addWidget(self.filter_value_label, irow, 0)
        grid.addWidget(self.filter_value_edit, irow, 1)
        grid.addWidget(self.filter_value_button, irow, 2)
        irow += 1

        grid.addWidget(self.format_label, irow, 0)
        grid.addWidget(self.format_edit, irow, 1)
        grid.addWidget(self.format_button, irow, 2)
        irow += 1

        grid.addWidget(self.scale_label, irow, 0)
        grid.addWidget(self.scale_edit, irow, 1)
        grid.addWidget(self.scale_button, irow, 2)
        irow += 1

        grid.addWidget(self.phase_label, irow, 0)
        grid.addWidget(self.phase_edit, irow, 1)
        grid.addWidget(self.phase_button, irow, 2)
        irow += 1

        grid.addWidget(self.arrow_scale_label, irow, 0)
        grid.addWidget(self.arrow_scale_edit, irow, 1)
        grid.addWidget(self.arrow_scale_button, irow, 2)
        irow += 1

        grid.addWidget(self.nlabels_label, irow, 0)
        grid.addWidget(self.nlabels_edit, irow, 1)
        grid.addWidget(self.nlabels_button, irow, 2)
        irow += 1

        grid.addWidget(self.labelsize_label, irow, 0)
        grid.addWidget(self.labelsize_edit, irow, 1)
        grid.addWidget(self.labelsize_button, irow, 2)
        irow += 1

        grid.addWidget(self.ncolors_label, irow, 0)
        grid.addWidget(self.ncolors_edit, irow, 1)
        grid.addWidget(self.ncolors_button, irow, 2)
        irow += 1

        grid.addWidget(self.discrete_checkbox, irow, 1)
        irow += 1

        grid.addWidget(self.colormap_label, irow, 0)
        grid.addWidget(self.colormap_edit, irow, 1)
        grid.addWidget(self.colormap_button, irow, 2)
        irow += 1

        grid.addWidget(self.above_range_checkbox, irow, 0)
        grid.addWidget(self.above_range_color_edit, irow, 1)
        irow += 1

        grid.addWidget(self.below_range_checkbox, irow, 0)
        grid.addWidget(self.below_range_color_edit, irow, 1)
        irow += 1

        grid.addWidget(self.threshold_min_checkbox, irow, 0)
        grid.addWidget(self.threshold_min_edit, irow, 1)
        irow += 1

        grid.addWidget(self.threshold_max_checkbox, irow, 0)
        grid.addWidget(self.threshold_max_edit, irow, 1)
        irow += 1

        grid.addWidget(self.nan_color_label, irow, 0)
        grid.addWidget(self.nan_color_edit, irow, 1)
        irow += 1

        grid.addWidget(self.nan_opacity_label, irow, 0)
        grid.addWidget(self.nan_opacity_edit, irow, 1)
        irow += 1

        ok_cancel_box = QHBoxLayout()
        ok_cancel_box.addWidget(self.apply_button)
        ok_cancel_box.addWidget(self.ok_button)
        ok_cancel_box.addWidget(self.cancel_button)

        grid2 = QGridLayout()
        grid2.addWidget(self.grid2_title, 0, 0)
        grid2.addWidget(self.low_to_high_radio, 1, 0)
        grid2.addWidget(self.high_to_low_radio, 2, 0)

        grid2.addWidget(self.vertical_radio, 1, 1)
        grid2.addWidget(self.horizontal_radio, 2, 1)

        grid2.addWidget(self.show_radio, 1, 2)
        grid2.addWidget(self.hide_radio, 2, 2)

        grid2.addWidget(self.animate_button, 3, 1)

        #grid2.setSpacing(0)

        vbox = QVBoxLayout()
        vbox.addLayout(grid)
        #vbox.addLayout(checkboxes)
        vbox.addLayout(grid2)
        vbox.addStretch()
        vbox.addLayout(ok_cancel_box)

        self.setLayout(vbox)

    def set_connections(self) -> None:
        """creates the actions for the menu"""
        self.title_button.clicked.connect(self.on_default_title)
        self.min_button.clicked.connect(self.on_default_min)
        self.max_button.clicked.connect(self.on_default_max)
        self.filter_value_button.clicked.connect(self.on_default_filter_value)
        self.format_button.clicked.connect(self.on_default_format)
        self.scale_button.clicked.connect(self.on_default_scale)
        self.arrow_scale_button.clicked.connect(self.on_default_arrow_scale)
        self.phase_button.clicked.connect(self.on_default_phase)

        self.nlabels_button.clicked.connect(self.on_default_nlabels)
        self.labelsize_button.clicked.connect(self.on_default_labelsize)
        self.ncolors_button.clicked.connect(self.on_default_ncolors)
        self.colormap_button.clicked.connect(self.on_default_colormap)
        self.above_range_checkbox.clicked.connect(self.on_above_range_checkbox)
        self.below_range_checkbox.clicked.connect(self.on_below_range_checkbox)
        self.above_range_color_edit.clicked.connect(self.on_above_range_color)
        self.below_range_color_edit.clicked.connect(self.on_below_range_color)
        self.threshold_min_checkbox.clicked.connect(self.on_threshold_min_checkbox)
        self.threshold_max_checkbox.clicked.connect(self.on_threshold_max_checkbox)
        self.nan_color_edit.clicked.connect(self.on_nan_color)

        self.animate_button.clicked.connect(self.on_animate)

        self.show_radio.clicked.connect(self.on_show_hide)
        self.hide_radio.clicked.connect(self.on_show_hide)

        self.apply_button.clicked.connect(self.on_apply)
        self.ok_button.clicked.connect(self.on_ok)
        self.cancel_button.clicked.connect(self.on_cancel)

    def set_legend_text_size(self, legend_text_size: int) -> None:
        """
        Shows the global (Preferences) legend text size in a blank Label Size

        Parameters
        ----------
        legend_text_size : int
            the Preferences legend text size; 0 = auto (fit to the bar)

        Notes
        -----
        A blank Label Size uses the global value, so it's the placeholder
        text, not the field's value (typing a value overrides it).
        """
        text = 'Auto' if not legend_text_size else str(int(legend_text_size))
        self.labelsize_edit.setPlaceholderText(f'{text} (Preferences)')

    def set_font_size(self, font_size: int) -> None:
        """
        Updates the font size of the objects

        Parameters
        ----------
        font_size : int
            the font size
        """
        if self.font_size == font_size:
            return
        self.font_size = font_size
        font = make_font(font_size, is_bold=False)
        self.setFont(font)
        self.title_edit.setFont(font)
        self.min_edit.setFont(font)
        self.max_edit.setFont(font)
        self.format_edit.setFont(font)
        self.scale_edit.setFont(font)
        self.phase_edit.setFont(font)
        self.nlabels_edit.setFont(font)
        self.labelsize_edit.setFont(font)
        self.ncolors_edit.setFont(font)
        self.threshold_min_edit.setFont(font)
        self.threshold_max_edit.setFont(font)
        self.nan_opacity_edit.setFont(font)

    def on_animate(self) -> None:
        """opens the animation window"""
        title, flag0 = check_name_str(self.title_edit)
        if not flag0:
            return

        scale, flag1 = check_float(self.scale_edit)
        if not flag1:
            scale = self._scale

        settings = self.settings
        data = {
            'font_size': self.out_data['font_size'],
            'icase_fringe': self._icase_fringe,
            'icase_disp': self._icase_disp,
            'icase_vector': self._icase_vector,
            'title': title,
            'time': settings.animation_time,
            'frames/sec': settings.animation_frame_rate,
            'resolution': 1,
            'iframe': 0,
            'scale': scale,
            'default_scale': self._default_scale,

            'arrow_scale': scale,
            'default_arrow_scale': self._default_arrow_scale,

            'is_scale': self._default_phase is None,
            'phase': self._phase,
            'default_phase': self._default_phase,
            'dirname': os.path.abspath(os.getcwd()),
            'clicked_ok': False,
            'close': False,
        }
        self.win_parent.legend_obj.set_animation_window(data)

    def on_default_title(self):
        """action when user clicks 'Default' for title"""
        title = str(self._default_title)
        self.title_edit.setText(title)
        self.title_edit.setStyleSheet(QLINEEDIT_GOOD)

    def on_default_min(self):
        """action when user clicks 'Default' for min value"""
        self.min_edit.setText(func_str_or_none(self._default_min))
        self.min_edit.setStyleSheet(QLINEEDIT_GOOD)

    def on_default_max(self):
        """action when user clicks 'Default' for max value"""
        self.max_edit.setText(func_str_or_none(self._default_max))
        self.max_edit.setStyleSheet(QLINEEDIT_GOOD)

    def on_default_filter_value(self):
        """action when user clicks 'Default' for filter value"""
        self.filter_value_edit.setText(func_str_or_none(self._default_filter_value))
        self.filter_value_edit.setStyleSheet(QLINEEDIT_GOOD)

    def on_default_format(self):
        """action when user clicks 'Default' for the number format"""
        self.format_edit.setText(func_str_or_none(self._default_format))
        self.format_edit.setStyleSheet(QLINEEDIT_GOOD)

    def on_default_scale(self):
        """action when user clicks 'Default' for scale factor"""
        self.scale_edit.setText(func_str_or_none(self._default_scale))
        self.scale_edit.setStyleSheet(QLINEEDIT_GOOD)

    def on_default_arrow_scale(self):
        """action when user clicks 'Default' for arrow_scale factor"""
        self.arrow_scale_edit.setText(func_str_or_none(self._default_arrow_scale))
        self.arrow_scale_edit.setStyleSheet(QLINEEDIT_GOOD)

    def on_default_phase(self):
        """action when user clicks 'Default' for phase angle"""
        self.phase_edit.setText(func_str_or_none(self._default_phase))
        self.phase_edit.setStyleSheet(QLINEEDIT_GOOD)

    def on_default_ncolors(self):
        """action when user clicks 'Default' for number of colors"""
        self.ncolors_edit.setText(func_str_or_none(self._default_ncolors))
        self.ncolors_edit.setStyleSheet(QLINEEDIT_GOOD)

    def on_default_colormap(self):
        """action when user clicks 'Default' for the color map"""
        self.colormap_edit.setCurrentIndex(_colormap_index(self._default_colormap))

    def on_above_range_checkbox(self) -> None:
        """enables the above-max color button"""
        self.above_range_color_edit.setEnabled(self.above_range_checkbox.isChecked())

    def on_below_range_checkbox(self) -> None:
        """enables the below-min color button"""
        self.below_range_color_edit.setEnabled(self.below_range_checkbox.isChecked())

    def on_above_range_color(self) -> None:
        """picks the color for values above max"""
        color = self._pick_color(self._above_range_color, 'Choose an above max color')
        if color is not None:
            self._above_range_color = color
            self.above_range_color_edit.set_color(color)

    def on_below_range_color(self) -> None:
        """picks the color for values below min"""
        color = self._pick_color(self._below_range_color, 'Choose a below min color')
        if color is not None:
            self._below_range_color = color
            self.below_range_color_edit.set_color(color)

    def on_threshold_min_checkbox(self) -> None:
        """enables the threshold min line edit"""
        self.threshold_min_edit.setEnabled(self.threshold_min_checkbox.isChecked())

    def on_threshold_max_checkbox(self) -> None:
        """enables the threshold max line edit"""
        self.threshold_max_edit.setEnabled(self.threshold_max_checkbox.isChecked())

    def on_nan_color(self) -> None:
        """picks the color for NaN (and thresholded) values"""
        color = self._pick_color(self._nan_color, 'Choose a NaN color')
        if color is not None:
            self._nan_color = color
            self.nan_color_edit.set_color(color)

    def _pick_color(self, color: tuple[float, float, float],
                    title: str) -> Optional[tuple[float, float, float]]:
        """pops a color dialog; None if canceled"""
        qcolor = QColorDialog.getColor(QtGui.QColor(*_color_int(color)), self, title)
        if not qcolor.isValid():
            return None
        return tuple(float(value) for value in qcolor.getRgbF()[:3])

    def on_default_nlabels(self):
        """action when user clicks 'Default' for number of labels"""
        self.nlabels_edit.setStyleSheet(QLINEEDIT_GOOD)
        self.nlabels_edit.setText(func_str_or_none(self._default_nlabels))

    def on_default_labelsize(self):
        """action when user clicks 'Default' for number of labelsize"""
        self.labelsize_edit.setText(func_str_or_none(self._default_labelsize))
        self.labelsize_edit.setStyleSheet(QLINEEDIT_GOOD)

    def on_show_hide(self):
        """action when user clicks the 'Show/Hide' radio button"""
        #self.colormap_edit.setCurrentIndex(colormap_keys.index(self._default_colormap))
        is_shown = self.show_radio.isChecked()
        self.nlabels_edit.setEnabled(is_shown)
        self.nlabels_button.setEnabled(is_shown)
        self.ncolors_edit.setEnabled(is_shown)
        self.ncolors_button.setEnabled(is_shown)
        self.high_to_low_radio.setEnabled(is_shown)
        self.low_to_high_radio.setEnabled(is_shown)
        self.colormap_edit.setEnabled(is_shown)
        self.colormap_button.setEnabled(is_shown)
        self.vertical_radio.setEnabled(is_shown)
        self.horizontal_radio.setEnabled(is_shown)

    def show_legend(self) -> None:
        """shows the legend"""
        self._set_legend(True)

    def hide_legend(self) -> None:
        """hides the legend"""
        self._set_legend(False)

    def _set_legend(self, is_shown: bool) -> None:
        """shows/hides the legend"""
        self.show_radio.setChecked(is_shown)
        self.hide_radio.setChecked(not is_shown)
        #if self.is_gui:
            #self.win_parent.scalar_bar_actor.SetVisibility(is_shown)

    def on_validate(self) -> bool:
        """checks to see if the ``on_apply`` method can be called"""
        show_title = self._icase_fringe is not None
        flag_title = True
        title_value = ''
        if show_title:
            title_value = str(self.title_edit.text()).strip()
            #title_value, flag_title = check_name_str(self.title_edit)

        flag_fringe = True
        min_value = max_value = format_value = nlabels = ncolors = labelsize = colormap = None
        use_threshold_min = use_threshold_max = False
        threshold_min = threshold_max = None
        if self._icase_fringe is not None:
            min_value, flag1 = check_float(self.min_edit)
            max_value, flag2 = check_float(self.max_edit)
            if self.filter_value_edit.isVisible():
                filter_value, flag3 = check_float(self.filter_value_edit)
            else:
                filter_value, flag3 = self._filter_value, True
            format_value, flag_fmt = check_format(self.format_edit)
            nlabels, flag4 = check_positive_int_or_blank(self.nlabels_edit)
            ncolors, flag5 = check_positive_int_or_blank(self.ncolors_edit)
            labelsize, flag6 = check_positive_int_or_blank(self.labelsize_edit)
            colormap = _colormap_from_index(self.colormap_edit.currentIndex())
            if flag_fmt and 'i' in format_value:
                format_value = '%i'
            use_threshold_min = self.threshold_min_checkbox.isChecked()
            use_threshold_max = self.threshold_max_checkbox.isChecked()
            flag_tmin = True
            flag_tmax = True
            if use_threshold_min:
                threshold_min, flag_tmin = check_float(self.threshold_min_edit)
            else:
                self.threshold_min_edit.setStyleSheet(QLINEEDIT_GOOD)
            if use_threshold_max:
                threshold_max, flag_tmax = check_float(self.threshold_max_edit)
            else:
                self.threshold_max_edit.setStyleSheet(QLINEEDIT_GOOD)
            if (flag_tmin and flag_tmax and
                    threshold_min is not None and threshold_max is not None and
                    threshold_min > threshold_max):
                self.threshold_min_edit.setStyleSheet(QLINEEDIT_ERROR)
                self.threshold_max_edit.setStyleSheet(QLINEEDIT_ERROR)
                flag_tmin = False
                flag_tmax = False
            flag_fringe = all([flag1, flag2, flag3, flag4, flag5, flag6,
                               flag_fmt, flag_tmin, flag_tmax])

        flag_disp = True
        scale = phase = None
        if self._icase_disp is not None:
            scale, flag1 = check_float(self.scale_edit)
            phase, flag2 = check_float(self.phase_edit)
            assert isinstance(scale, float), scale
            flag_disp = all([flag1, flag2])

        flag_vector = True
        arrow_scale = None
        if self._icase_vector is not None:
            arrow_scale, flag_vector = check_float(self.arrow_scale_edit)

        if all([flag_title, flag_fringe, flag_disp, flag_vector]):
            self.out_data['title'] = title_value
            self.out_data['min_value'] = min_value
            self.out_data['max_value'] = max_value
            self.out_data['filter_value'] = filter_value
            self.out_data['format'] = format_value
            self.out_data['scale'] = scale
            self.out_data['phase'] = phase

            self.out_data['arrow_scale'] = arrow_scale

            self.out_data['nlabels'] = nlabels
            self.out_data['ncolors'] = ncolors
            self.out_data['labelsize'] = labelsize
            self.out_data['colormap'] = colormap
            self.out_data['use_above_range_color'] = self.above_range_checkbox.isChecked()
            self.out_data['above_range_color'] = self._above_range_color
            self.out_data['use_below_range_color'] = self.below_range_checkbox.isChecked()
            self.out_data['below_range_color'] = self._below_range_color

            self.out_data['use_threshold_min'] = use_threshold_min
            self.out_data['threshold_min'] = threshold_min
            self.out_data['use_threshold_max'] = use_threshold_max
            self.out_data['threshold_max'] = threshold_max
            self.out_data['nan_color'] = self._nan_color
            self.out_data['nan_opacity'] = float(self.nan_opacity_edit.value())

            self.out_data['is_low_to_high'] = self.low_to_high_radio.isChecked()
            self.out_data['is_discrete'] = self.discrete_checkbox.isChecked()
            self.out_data['is_horizontal'] = self.horizontal_radio.isChecked()
            self.out_data['is_shown'] = self.show_radio.isChecked()

            self.out_data['clicked_ok'] = True
            self.out_data['close'] = True
            #print('self.out_data = ', self.out_data)
            #print("title = %r" % self.title_edit.text())
            #print("min = %r" % self.min_edit.text())
            #print("max = %r" % self.max_edit.text())
            #print("format = %r" % self.format_edit.text())
            return True
        return False

    def on_apply(self):
        """applies the current values"""
        passed = self.on_validate()
        if passed and self.external_call:
            legend_obj: LegendObject = self.win_parent.legend_obj
            legend_obj.apply_legend(self.out_data)
        self.external_call = True
        return passed

    def on_ok(self):
        """applies the current values and closes the window"""
        passed = self.on_apply()
        if passed:
            self.close()
            #self.destroy()

    def on_cancel(self):
        """closes the windows and reverts the legend"""
        self.out_data['close'] = True
        self.close()


def _colormap_index(colormap: str | None) -> int:
    """
    The Color Map combo index of a result colormap

    Notes
    -----
    '' (or None) is index 0, "Default": the result follows the Preferences
    colormap (Settings.colormap) instead of being pinned to one.
    """
    if colormap in {None, ''}:
        return 0
    return colormap_keys.index(str(colormap)) + 1


def _colormap_from_index(index: int) -> str:
    """Color Map combo index -> result colormap ('' for Default)"""
    return '' if index <= 0 else colormap_keys[index - 1]


def _color_int(color: tuple[float, float, float]) -> tuple[int, int, int]:
    """(r, g, b) floats in [0, 1] -> ints in [0, 255]"""
    return tuple(int(round(255 * value)) for value in color)


def set_cell_to_blank_if_value_is_none(cell_edit, value):
    if value is None:
        cell_edit.setText('0.0')
    else:
        cell_edit.setText(func_str(value))
    cell_edit.setStyleSheet(QLINEEDIT_GOOD)
    return value

#def check_colormap(cell):
    #text = str(cell.text()).strip()
    #if text in colormap_keys:
        #cell.setStyleSheet(QLINEEDIT_GOOD)
        #return text, True
    #else:
        #cell.setStyleSheet(QLINEEDIT_ERROR)
        #return None, False


def main():  # pragma: no cover
    """tests out the legend"""
    # kills the program when you hit Cntl+C from the command line
    # doesn't save the current state as presumably there's been an error
    import signal
    signal.signal(signal.SIGINT, signal.SIG_DFL)

    import sys
    # Someone is launching this directly
    # Create the QApplication
    app = QApplication(sys.argv)
    #The Main window
    data1 = {
        'icase_fringe': 1,
        'icase_disp': 62,
        'icase_vector': 3,
        'is_fringe': True,  # False=normals or no fringe

        'font_size': 8,
        'title': 'asdf',
        'min_value': 0.,
        'max_value': 10,
        'filter_value': None,
        'scale': 1e-12,
        'default_scale': 1.0,

        'arrow_scale': 2e-2,
        'default_arrow_scale': 2.0,

        'phase': 0.0,
        #'default_phase': 180.0,
        'default_phase': None,

        'nlabels': 11,
        'default_nlabels': 11,

        'labelsize': 12,
        'default_labelsize': 12,

        'ncolors': 13,
        'default_ncolors': 13,

        'colormap': 'jet',
        'default_colormap': 'jet',

        'use_above_range_color': True,
        'above_range_color': (1., 0., 1.),
        'use_below_range_color': False,
        'below_range_color': (0.3, 0.3, 0.3),

        'default_format': '%s',
        'format': '%g',

        'is_low_to_high': True,
        'is_discrete': False,
        'is_horizontal': False,
        'is_shown': True,
    }
    main_window = LegendPropertiesWindow(data1)

    main_window.show()
    # Enter the main loop
    app.exec_()


if __name__ == "__main__":  # pragma: no cover
    main()
