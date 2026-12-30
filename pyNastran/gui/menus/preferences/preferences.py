"""
The preferences menu handles:
 - Font Size
 - Background Color
 - Text Color
 - Annotation Color
 - Annotation Size
 - Clipping Min
 - Clipping Max

"""
from __future__ import annotations
from math import log10, ceil
from functools import partial
from typing import Optional, Any, TYPE_CHECKING

import numpy as np
from qtpy.QtCore import Qt
from qtpy import QtGui
from qtpy.QtWidgets import (
    QLabel, QPushButton, QGridLayout, QApplication, QHBoxLayout, QVBoxLayout,
    QSpinBox, QDoubleSpinBox, QColorDialog, QLineEdit, QCheckBox,
    QTabWidget, QWidget, QComboBox, QGroupBox,
)

from pyNastran.bdf.patran_utils.colon_syntax import write_patran_syntax, parse_patran_syntax
from pyNastran.utils.locale import func_str, float_locale
from pyNastran.gui.utils.qt.pydialog import PyDialog, QFloatEdit, make_font, check_color
from pyNastran.gui.utils.qt.qcombobox import make_combo_box, get_combo_box_text
from pyNastran.gui.utils.qt.qpush_button_color import QPushButtonColor
from pyNastran.gui.utils.qt.checks.qlineedit import QLINEEDIT_GOOD, QLINEEDIT_ERROR

from pyNastran.gui.menus.menu_utils import eval_float_from_string
from pyNastran.gui.utils.vtk.lighting import LIGHTING_MODES
from pyNastran.gui.utils.colormaps import colormap_keys as COLORMAPS
from pyNastran.gui.gui_objects.settings import (
    FLUENT_PRESSURE_TYPES,
    FONT_SIZE, FONT_SIZE_MIN, FONT_SIZE_MAX,
    MAGNIFY,
    COORD_SCALE, COORD_TEXT_SCALE,
    BACKGROUND_COLOR, BACKGROUND_COLOR2,
    ANNOTATION_COLOR, ANNOTATION_SIZE,
    CORNER_TEXT_COLOR, CORNER_TEXT_SIZE,
    HIGHLIGHT_COLOR, HIGHLIGHT_OPACITY, HIGHLIGHT_POINT_SIZE, HIGHLIGHT_LINE_WIDTH,
    NAN_COLOR, NAN_OPACITY,
    SHEAR_MOMENT_TORQUE_COLOR, SHEAR_MOMENT_TORQUE_OPACITY,
    SHEAR_MOMENT_TORQUE_POINT_SIZE, SHEAR_MOMENT_TORQUE_LINE_WIDTH,
    OPACITY_MIN, OPACITY_MAX,
    USE_PARALLEL_PROJECTION, IS_TRACKBALL_CAMERA, LIGHTING,
    IS_DISCRETE_COLORS, DEFAULT_COLORMAP, LEGEND_TEXT_SIZE, LEGEND_TEXT_SIZE_MIN, LEGEND_TEXT_SIZE_MAX,
    NASTRAN_BOOL_KEYS,
    POINT_SIZE_MIN, POINT_SIZE_MAX,
    COORD_TEXT_SCALE_MIN, COORD_TEXT_SCALE_MAX,
    CORNER_TEXT_SIZE_MIN, CORNER_TEXT_SIZE_MAX,

    COORD_SCALE_MIN, COORD_SCALE_MAX, COORD_LINEWIDTH,
    SHOW_RULER, RULER_UNITS,
    RULER_WIDTH, RULER_WIDTH_MIN, RULER_WIDTH_MAX,
    RULER_DIVISIONS, RULER_DIVISIONS_MIN, RULER_DIVISIONS_MAX,
    RULER_FONT_SIZE, RULER_FONT_SIZE_MIN, RULER_FONT_SIZE_MAX,
    ABOVE_RANGE_COLOR, BELOW_RANGE_COLOR,
    LEGEND_TEXT_COLOR, LEGEND_TEXT_COLOR_AUTO, LEGEND_TEXT_SHADOW,
    LEGEND_LENGTH, LEGEND_LENGTH_MIN, LEGEND_LENGTH_MAX,
    LEGEND_BAR_RATIO, LEGEND_BAR_RATIO_MIN, LEGEND_BAR_RATIO_MAX,
    LEGEND_SWATCH_SIZE, LEGEND_SWATCH_SIZE_MIN, LEGEND_SWATCH_SIZE_MAX,
    LEGEND_SWATCH_GAP, LEGEND_SWATCH_GAP_MIN, LEGEND_SWATCH_GAP_MAX,
    USE_LEGEND_BACKGROUND, LEGEND_BACKGROUND_COLOR,
    ANIMATION_TIME, ANIMATION_FRAME_RATE,
    MAGNIFY_MIN, MAGNIFY_MAX,
    ANNOTATION_SIZE_MIN, ANNOTATION_SIZE_MAX,
    NASTRAN_VERSIONS,
    CAERO_COLOR, RBE_LINE_COLOR, PLOTEL_COLOR,
)

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.gui_objects.settings import Settings, NastranSettings
    from pyNastran.gui.typing import ColorInt


USE_TABS = True
IS_SMT = False
UNITS_MODEL_IN = [
    'in-lbf-s', 'm-kg-s', 'unitless',
]
LENGTH_UNITS = ['in', 'ft', 'm', 'cm', 'mm']
PRESSURE_UNITS = ['psi', 'ksi', 'Pa', 'MPa']
STRESS_UNITS = PRESSURE_UNITS
FORCE_UNITS = ['lbf', 'N', 'kN', 'MN', 'mN']
MOMENT_UNITS = ['in-lbf', 'ft-lbf', 'N-m']
AREA_UNITS = [f'{unit}^2' for unit in LENGTH_UNITS]

DISPLAMCENT_UNITS = LENGTH_UNITS
VELOCITY_UNITS = [f'{unit}/s' for unit in LENGTH_UNITS]
ACCELERATION_UNITS = [f'{unit}/s^2' for unit in LENGTH_UNITS] + ['g']
# Stress/Strain/Force -> the element type checkboxes they enable
NASTRAN_ELEMENT_TYPE_KEYS: dict[str, list[str]] = {
    'nastran_stress': ['nastran_spring_stress', 'nastran_rod_stress',
                       'nastran_bar_stress', 'nastran_beam_stress',
                       'nastran_plate_stress', 'nastran_composite_plate_stress',
                       'nastran_solid_stress'],
    'nastran_strain': ['nastran_spring_strain', 'nastran_rod_strain',
                       'nastran_bar_strain', 'nastran_beam_strain',
                       'nastran_plate_strain', 'nastran_composite_plate_strain',
                       'nastran_solid_strain'],
    'nastran_force': ['nastran_spring_force', 'nastran_cbush_force',
                      'nastran_gap_force', 'nastran_bar_force',
                      'nastran_beam_force', 'nastran_plate_force'],
}

# Nastran tab checkboxes: settings key -> (label, tooltip)
# the checkbox is self.<key>_checkbox and toggles nastran_settings.<key without 'nastran_'>
NASTRAN_CHECKBOXES: dict[str, tuple[str, str]] = {
    # geometry
    'nastran_create_coords': ('Coords', 'Create the coordinate systems'),
    'nastran_is_element_quality': ('Element Quality', 'Calculate Aspect Ratio, Skew Angle, Max/Min Interior Angle, etc.'),
    'nastran_is_properties': ('Properties', 'Breakdown each layer of a PCOMP/PSHELL'),
    'nastran_is_constraints': ('Constraints', 'Create actors for the constraints (SPC, MPC, SUPORT)'),
    'nastran_is_rbe': ('RBEs', 'Create MPC/RBE2/RBE3 dependent and independent nodes and lines'),
    'nastran_is_shell_mcids': ('Shell MCIDs', 'Calculate the Material Coordinate Systems for Shells'),
    'nastran_is_aero': ('Aero', 'Create aero panel (CAERO/SPLINE/SET) visualization'),
    'nastran_is_bar_axes': ('Bar Axes', 'Create the Bar/Beam element axes'),
    'nastran_is_3d_bars': ('3D Bars', 'Create 3D Bar/Beam geometry'),
    'nastran_is_3d_bars_update': ('Update 3D Bars', 'Update the 3D geometry (Bar/Beam cross-sections and CONM2) '
                                  'when deformations are applied'),
    'nastran_is_mass_update': ('Update Masses', 'Update the masses when nodes change'),
    'nastran_is_plotel': ('PLOTELs', 'Create PLOTELs'),
    # results
    'nastran_displacement': ('Displacement', ''),
    'nastran_velocity': ('Velocity', ''),
    'nastran_acceleration': ('Acceleration', ''),
    'nastran_eigenvector': ('Eigenvector', ''),
    'nastran_eigenvector_complex': ('Eigenvector (Complex)', ''),
    'nastran_spc_force': ('SPC Force', ''),
    'nastran_mpc_force': ('MPC Force', ''),
    'nastran_applied_load': ('Applied Load', ''),
    'nastran_temperature': ('Temperature', ''),
    'nastran_heat_flux': ('Heat Flux', ''),
    'nastran_stress': ('Stress', 'Load stresses (the element types are below)'),
    'nastran_strain': ('Strain', 'Load strains (the element types are below)'),
    'nastran_force': ('Force', 'Load element forces (the element types are below)'),
    # per element type; only used when Stress/Strain/Force is checked
    'nastran_spring_stress': ('Spring', ''),
    'nastran_rod_stress': ('Rod', ''),
    'nastran_bar_stress': ('Bar', ''),
    'nastran_beam_stress': ('Beam', ''),
    'nastran_plate_stress': ('Plate', ''),
    'nastran_composite_plate_stress': ('Composite', ''),
    'nastran_solid_stress': ('Solid', ''),
    'nastran_spring_strain': ('Spring', ''),
    'nastran_rod_strain': ('Rod', ''),
    'nastran_bar_strain': ('Bar', ''),
    'nastran_beam_strain': ('Beam', ''),
    'nastran_plate_strain': ('Plate', ''),
    'nastran_composite_plate_strain': ('Composite', ''),
    'nastran_solid_strain': ('Solid', ''),
    'nastran_spring_force': ('Spring', ''),
    'nastran_cbush_force': ('CBUSH', ''),
    'nastran_gap_force': ('Gap', ''),
    'nastran_bar_force': ('Bar', ''),
    'nastran_beam_force': ('Beam', ''),
    'nastran_plate_force': ('Plate', ''),
    'nastran_strain_energy': ('Strain Energy', ''),
    'nastran_grid_point_force': ('Grid Point Force', ''),
}


class PreferencesWindow(PyDialog):
    """
    +-------------+
    | Preferences |
    +---------------------------------+
    | Text Size        ______ Default |
    | Annotation Color ______         |
    | Annotation Size  ______         |
    | Picker Size      ______         |
    | Back Color       ______         |
    | Text Color       ______         |
    |                                 |
    |            Reset Defaults       |
    |        Apply OK Cancel          |
    +---------------------------------+
    """
    def __init__(self, data, win_parent=None):
        """
        Saves the data members from data and
        performs type checks
        """
        PyDialog.__init__(self, data, win_parent)

        self._updated_preference = False

        self.dim_max = data['dim_max']

        # font size for menu
        self._default_font_size = data['font_size']

        # corner text
        self._default_corner_text_size = CORNER_TEXT_SIZE

        self.use_startup_directory = data['use_startup_directory']

        # an annotation is the marked/probe label
        self._default_annotation_size = ANNOTATION_SIZE

        self._default_coord_scale = COORD_SCALE * 100.  # * self.dim_max
        self._default_coord_text_scale = COORD_TEXT_SCALE * 100.  # * self.dim_max
        self._default_clipping_min = data['min_clip']
        self._default_clipping_max = data['max_clip']
        #self._default_annotation_size = data['annotation_size'] # int
        #self.default_magnify = data['magnify']

        self._cart3d_fluent_include = data['cart3d_fluent_include']
        self._cart3d_fluent_remove = data['cart3d_fluent_remove']
        self._fluent_pressure_type = data['fluent_pressure_type']

        self._sref = data['sref']
        self._cref = data['cref']
        self._bref = data['bref']
        self._xyz_ref = data['xyz_ref']
        self._acoustic_reference_pressure = data['acoustic_reference_pressure']

        self._units_model_in = data['units_model_in']
        self._units_length = data['units_length']
        #self._units_area = data['units_area']
        self._units_force = data['units_force']
        self._units_moment = data['units_moment']
        self._units_pressure = data['units_pressure']
        self._units_stress = data['units_stress']
        self._units_displacement = data['units_displacement']
        self._units_velocity = data['units_velocity']
        self._units_acceleration = data['units_acceleration']

        self._is_trackball_camera = data['is_trackball_camera']
        self._parallel_projection = data['use_parallel_projection']
        self._lighting = data.get('lighting', LIGHTING)
        self._is_discrete_colors = data.get('is_discrete_colors', IS_DISCRETE_COLORS)
        self._legend_text_size = data.get('legend_text_size', LEGEND_TEXT_SIZE)
        self._colormap = data.get('colormap', DEFAULT_COLORMAP)
        self._is_horizontal_scalar_bar = data.get('is_horizontal_scalar_bar', False)
        self._use_above_range_color = data.get('use_above_range_color', False)
        self._use_below_range_color = data.get('use_below_range_color', False)
        self.above_range_color_float, self.above_range_color_int = check_color(
            data.get('above_range_color', ABOVE_RANGE_COLOR))
        self.below_range_color_float, self.below_range_color_int = check_color(
            data.get('below_range_color', BELOW_RANGE_COLOR))
        self.legend_text_color_float, self.legend_text_color_int = check_color(
            data.get('legend_text_color', LEGEND_TEXT_COLOR))
        self._legend_text_color_auto = data.get('legend_text_color_auto', LEGEND_TEXT_COLOR_AUTO)
        self._legend_text_shadow = data.get('legend_text_shadow', LEGEND_TEXT_SHADOW)
        self._legend_length = data.get('legend_length', LEGEND_LENGTH)
        self._legend_bar_ratio = data.get('legend_bar_ratio', LEGEND_BAR_RATIO)
        self._legend_swatch_size = data.get('legend_swatch_size', LEGEND_SWATCH_SIZE)
        self._legend_swatch_gap = data.get('legend_swatch_gap', LEGEND_SWATCH_GAP)
        self._use_legend_background = data.get('use_legend_background', USE_LEGEND_BACKGROUND)
        self.legend_background_color_float, self.legend_background_color_int = check_color(
            data.get('legend_background_color', LEGEND_BACKGROUND_COLOR))
        self._is_min_visible = data.get('is_min_visible', True)
        self._is_max_visible = data.get('is_max_visible', True)
        self._is_edges_visible = data.get('is_edges_visible', True)
        self._is_edges_black = data.get('is_edges_black', True)
        self._animation_time = data.get('animation_time', ANIMATION_TIME)
        self._animation_frame_rate = data.get('animation_frame_rate', ANIMATION_FRAME_RATE)
        self._coord_linewidth = data.get('coord_linewidth', COORD_LINEWIDTH)
        self._use_gradient_background = data['use_gradient_background']  # bool
        self._show_corner_coord = data['show_corner_coord']
        self._show_ruler = data.get('show_ruler', SHOW_RULER)
        self._ruler_units = data.get('ruler_units', RULER_UNITS)
        self._ruler_width = data.get('ruler_width', RULER_WIDTH)
        self._ruler_divisions = data.get('ruler_divisions', RULER_DIVISIONS)
        self._ruler_font_size = data.get('ruler_font_size', RULER_FONT_SIZE)
        self._annotation_size = data['annotation_size']  # int

        #self.out_data = data

        # doesn't include dim_max
        self._picker_size = data['picker_size'] * 100.
        self._coord_scale = data['coord_scale'] * 100.
        self._coord_text_scale = data['coord_text_scale'] * 100.

        self._magnify = data['magnify']
        self._corner_text_size = data['corner_text_size']
        self._highlight_opacity = data['highlight_opacity']
        self._nan_opacity = data.get('nan_opacity', NAN_OPACITY)
        self._highlight_point_size = data['highlight_point_size']

        self.annotation_color_float, self.annotation_color_int = check_color(
            data['annotation_color'])
        self.background_color_float, self.background_color_int = check_color(
            data['background_color'])
        self.background_color2_float, self.background_color2_int = check_color(
            data['background_color2'])
        self.corner_text_color_float, self.corner_text_color_int = check_color(
            data['corner_text_color'])
        self.highlight_color_float, self.highlight_color_int = check_color(
            data['highlight_color'])
        self.nan_color_float, self.nan_color_int = check_color(
            data.get('nan_color', NAN_COLOR))

        self.caero_color_float, self.caero_color_int = check_color(
            data['nastran_caero_color'])
        self.rbe_line_color_float, self.rbe_line_color_int = check_color(
            data['nastran_rbe_line_color'])
        self.plotel_color_float, self.plotel_color_int = check_color(
            data['nastran_plotel_color'])

        #self._shear_moment_torque_opacity = data['shear_moment_torque_opacity']
        #self._shear_moment_torque_point_size = data['shear_moment_torque_point_size']
        #self._shear_moment_torque_color_int = data['shear_moment_torque_color']
        #self._shear_moment_torque_line_thickness = data['shear_moment_torque_line_thickness']

        self._nastran_version = data['nastran_version']
        # {'nastran_displacement': True, ...}
        self._nastran_bools: dict[str, bool] = {key: data[key] for key in NASTRAN_CHECKBOXES}
        self._nastran_real_modes_to_include = data.get('nastran_real_modes_to_include')
        self._nastran_complex_modes_to_include = data.get('nastran_complex_modes_to_include')

        # [(fmt, is_enabled, is_enabled_by_default), ...]; empty -> no Formats tab
        self._formats: list[tuple[str, bool, bool]] = data.get('formats', [])
        self._format_enabled: dict[str, bool] = dict(data.get('format_enabled', {}))

        self.setWindowTitle('Preferences')
        self.create_widgets()
        self.create_layout()
        self.set_connections()
        self.on_font(self.font_size)
        self.on_gradient_scale()
        #self.show()

    def create_widgets(self):
        """creates the display window"""
        # window text size
        self.font_size_label = QLabel('Font Size:')
        self.font_size_edit = QSpinBox(self)
        self.font_size_edit.setValue(self._default_font_size)
        self.font_size_edit.setRange(FONT_SIZE_MIN, FONT_SIZE_MAX)

        #-----------------------------------------------------------------------
        # Corner Text Color
        self.corner_text_size_label = QLabel('Corner Text Size:')
        self.corner_text_size_edit = QSpinBox(self)
        self.corner_text_size_edit.setRange(CORNER_TEXT_SIZE_MIN, CORNER_TEXT_SIZE_MAX)
        self.corner_text_size_edit.setValue(self._corner_text_size)
        self.corner_text_size_edit.setToolTip('Sets the lower left corner text size')
        self.corner_text_size_button = QPushButton("Default")

        # Text Color
        self.corner_text_color_label = QLabel("Corner Text Color:")
        self.corner_text_color_edit = QPushButtonColor(self.corner_text_color_int)
        self.corner_text_color_edit.setToolTip('Sets the lower left corner text color')

        #-----------------------------------------------------------------------
        # Highlight Color
        self.highlight_opacity_label = QLabel("Opacity:")
        self.highlight_opacity_edit = create_opacity_edit(self, self._highlight_opacity)
        self.highlight_opacity_edit.setToolTip('Sets the highlight opacity (0=invisible, 1=solid)')
        self.highlight_opacity_button = QPushButton("Default")

        self.highlight_point_size_label = QLabel("Point Size:")
        self.highlight_point_size_edit = create_point_size_edit(self, self._highlight_point_size)
        self.highlight_point_size_edit.setToolTip('Sets the highlight node size')
        self.highlight_point_size_button = QPushButton("Default")

        # Text Color
        self.highlight_color_label = QLabel("Color:")
        self.highlight_color_edit = QPushButtonColor(self.highlight_color_int)
        self.highlight_color_edit.setToolTip('Sets the highlight color')

        # fringe color of cells/nodes without a value (NaN)
        self.nan_color_label = QLabel('No Value (NaN) Color:')
        self.nan_color_edit = QPushButtonColor(self.nan_color_int)
        self.nan_color_edit.setToolTip('Sets the fringe color of elements/nodes without a value')
        self.nan_opacity_label = QLabel('No Value (NaN) Opacity:')
        self.nan_opacity_edit = QDoubleSpinBox(self)
        self.nan_opacity_edit.setRange(0.0, 1.0)
        self.nan_opacity_edit.setDecimals(2)
        self.nan_opacity_edit.setSingleStep(0.05)
        self.nan_opacity_edit.setValue(self._nan_opacity)
        self.nan_opacity_edit.setToolTip('Sets the opacity of elements/nodes without a value '
                                         '(0=hidden, 1=solid)')
        self.nan_opacity_button = QPushButton('Default')

        #-----------------------------------------------------------------------
        # shear_moment_torque Color
        if IS_SMT:
            self.shear_moment_torque_label = QLabel("Shear-Moment-Torque:")

            opacity_edit, point_size_edit, line_width_edit, color_edit = create_shear_moment_torque_edits(
                self,
                self._shear_moment_torque_opacity,
                self._shear_moment_torque_point_size,
                self._shear_moment_torque_line_thickness,
                self._shear_moment_torque_color_int,
                word='shear-moment-torque',
            )
            self.shear_moment_torque_opacity_edit = opacity_edit
            self.shear_moment_torque_point_size_edit = point_size_edit
            self.shear_moment_torque_line_width_edit = line_width_edit
            self.shear_moment_torque_color_edit = color_edit

            self.shear_moment_torque_opacity_label = QLabel("Opacity:")
            self.shear_moment_torque_opacity_button = QPushButton("Default")

            self.shear_moment_torque_point_size_label = QLabel("Point Size:")
            self.shear_moment_torque_point_size_button = QPushButton("Default")

            self.shear_moment_torque_line_width_label = QLabel("Line Width:")
            self.shear_moment_torque_line_width_button = QPushButton("Default")

            # Text Color
            self.shear_moment_torque_color_label = QLabel("Color:")

        #-----------------------------------------------------------------------
        # Background Color
        self.background_color_label = QLabel("Bottom Color:")
        self.background_color_edit = QPushButtonColor(self.background_color_int)
        self.background_color_edit.setToolTip('Sets the lower background color')

        # Background Color2
        self.gradient_scale_label = QLabel("Gradient:")
        self.gradient_scale_checkbox = QCheckBox()
        self.gradient_scale_checkbox.setChecked(self._use_gradient_background)

        self.background_color2_label = QLabel("Top Color:")
        self.background_color2_edit = QPushButtonColor(self.background_color2_int)
        self.background_color2_edit.setToolTip('Sets the upper background color')

        #-----------------------------------------------------------------------
        # Annotation Size
        self.annotation_size_label = QLabel("Annotation Size:")
        self.annotation_size_edit = QSpinBox(self)
        self.annotation_size_edit.setRange(ANNOTATION_SIZE_MIN, ANNOTATION_SIZE_MAX)
        self.annotation_size_edit.setValue(self._annotation_size)
        self.annotation_size_edit.setToolTip('Sets the "Probe" and Min/Max text size')
        #self.annotation_size_edit.setToolTip('Sets the hiannotation text size')
        self.annotation_size_button = QPushButton("Default")

        # Annotation Color - unused
        self.annotation_color_label = QLabel("Annotation Color:")
        self.annotation_color_edit = QPushButtonColor(self.annotation_color_int)
        self.annotation_color_edit.setToolTip('The "Probe" is an annotation')
        #self.annotation_color_label.hide()
        #self.annotation_color_edit.hide()

        #-----------------------------------------------------------------------
        # Picker Sizef
        self.picker_size_label = QLabel("Picker Size (% of Screen):")
        self.picker_size_edit = QDoubleSpinBox(self)
        self.picker_size_edit.setRange(0., 10.)

        log_dim = log10(self.dim_max)
        decimals = int(ceil(abs(log_dim)))

        decimals = max(6, decimals)
        self.picker_size_edit.setDecimals(decimals)
        self.picker_size_edit.setSingleStep(10. / 5000.)
        self.picker_size_edit.setValue(self._picker_size)
        self.picker_size_edit.setToolTip('Sets the picker tolerance')

        self.parallel_projection_label = QLabel('Parallel Projection:')
        self.parallel_projection_checkbox = QCheckBox()
        self.parallel_projection_checkbox.setChecked(self._parallel_projection)
        self.parallel_projection_checkbox.setToolTip('Checked: Typical engineering perspectivfe (default)\n'
                                                     'Unchecked: Distort the model like a real camera')

        self.trackball_camera_label = QLabel('Trackball Camera:')
        self.trackball_camera_checkbox = QCheckBox()
        self.trackball_camera_checkbox.setChecked(self._is_trackball_camera)
        self.lighting_label = QLabel('Lighting:')
        self.lighting_pulldown = QComboBox(self)
        self.lighting_pulldown.addItems(LIGHTING_MODES)
        self.lighting_pulldown.setCurrentText(self._lighting)
        self.lighting_pulldown.setToolTip(
            'shaded: VTK headlight, faceted per-face shading (default)\n'
            'smooth: VTK headlight with Phong interpolation and smooth point normals\n'
            'studio: 3-point studio lighting (key/fill/back/head) with Phong smooth normals\n'
            'auto:   flat when a fringe is shown (colors match the legend), shaded otherwise\n'
            'flat:   no shading; the colors are exact')

        self.discrete_colors_label = QLabel('Discrete Colors:')
        self.discrete_colors_checkbox = QCheckBox()
        self.discrete_colors_checkbox.setChecked(self._is_discrete_colors)
        self.discrete_colors_checkbox.setToolTip(
            'Checked: the fringe and legend are Number of Colors constant bands\n'
            'Unchecked: a smooth blend (default)')

        self.colormap_label = QLabel('Color Map:')
        self.colormap_pulldown = QComboBox(self)
        self.colormap_pulldown.addItems(COLORMAPS)
        self.colormap_pulldown.setCurrentText(self._colormap)
        self.colormap_pulldown.setToolTip(
            'The color map of every result whose Legend > Color Map is "Default"\n'
            '(Normals keep their front/back face colors)')

        self.legend_text_size_label = QLabel('Legend Text Size:')
        self.legend_text_size_edit = QSpinBox(self)
        self.legend_text_size_edit.setRange(LEGEND_TEXT_SIZE_MIN, LEGEND_TEXT_SIZE_MAX)
        self.legend_text_size_edit.setSpecialValueText('Auto')
        self.legend_text_size_edit.setValue(self._legend_text_size)
        self.legend_text_size_edit.setToolTip(
            'The legend label font size in pixels (the title is 25% bigger).\n'
            "A result's Legend > Label Size overrides it.\n"
            'Auto (0): fit the text to the legend bar (can be very big or small)')

        self.trackball_camera_checkbox.setToolTip('Checked: Trackball Camera (default)\n'
                                                  'Unchecked: Joystick Camera (for 3d mice)')

        #-----------------------------------------------------------------------
        # Clipping Min
        self.clipping_min_label = QLabel('Clipping Min:')
        self.clipping_min_edit = QLineEdit(func_str(self._default_clipping_min))
        self.clipping_min_button = QPushButton('Default')

        # Clipping Max
        self.clipping_max_label = QLabel('Clipping Max:')
        self.clipping_max_edit = QLineEdit(func_str(self._default_clipping_max))
        self.clipping_max_button = QPushButton('Default')

        #-----------------------------------------------------------------------
        self.coord_scale_label = QLabel('Scale:')
        self.coord_scale_button = QPushButton("Default")

        self.coord_scale_edit = QDoubleSpinBox(self)
        self.coord_scale_edit.setRange(COORD_SCALE_MIN, COORD_SCALE_MAX)
        self.coord_scale_edit.setDecimals(3)
        self.coord_scale_edit.setSingleStep(1.0)
        self.coord_scale_edit.setValue(self._coord_scale)
        self.coord_scale_edit.setToolTip('Increase/decrease the coordinate system size (% of the view height; constant while zooming)')

        self.coord_text_scale_label = QLabel('Text Scale:')
        self.coord_text_scale_button = QPushButton("Default")

        self.coord_text_scale_edit = QDoubleSpinBox(self)
        self.coord_text_scale_edit.setRange(COORD_TEXT_SCALE_MIN, COORD_TEXT_SCALE_MAX)
        self.coord_text_scale_edit.setDecimals(3)
        self.coord_text_scale_edit.setSingleStep(2.)
        self.coord_text_scale_edit.setValue(self._coord_text_scale)
        self.coord_text_scale_edit.setToolTip('Increase/decrease the coordinate system text size (100% = 28 pixels)')

        # Show corner coord
        self.corner_coord_label = QLabel('Show Corner Triad:')
        self.corner_coord_checkbox = QCheckBox()
        self.corner_coord_checkbox.setChecked(self._show_corner_coord)

        # Physical ruler
        self.show_ruler_label = QLabel('Show Ruler:')
        self.show_ruler_checkbox = QCheckBox()
        self.show_ruler_checkbox.setChecked(self._show_ruler)
        self.show_ruler_checkbox.setToolTip(
            'Shows an auto-scaling physical ruler in model units at the bottom of the view')
        self.ruler_units_label = QLabel('Units:')
        self.ruler_units_edit = QLineEdit(self._ruler_units)
        self.ruler_units_edit.setPlaceholderText('e.g. in, mm, m')
        self.ruler_units_edit.setToolTip(
            'Optional unit suffix appended to the ruler label (e.g., in, mm, m)')

        self.ruler_width_label = QLabel('Width (%):')
        self.ruler_width_edit = QDoubleSpinBox(self)
        self.ruler_width_edit.setRange(RULER_WIDTH_MIN * 100., RULER_WIDTH_MAX * 100.)
        self.ruler_width_edit.setDecimals(0)
        self.ruler_width_edit.setSingleStep(5.)
        self.ruler_width_edit.setValue(self._ruler_width * 100.)
        self.ruler_width_edit.setToolTip(
            'Target ruler width as a percent of the viewport width; default=30')
        self.ruler_width_button = QPushButton('Default')

        self.ruler_divisions_label = QLabel('Divisions:')
        self.ruler_divisions_edit = QSpinBox(self)
        self.ruler_divisions_edit.setRange(RULER_DIVISIONS_MIN, RULER_DIVISIONS_MAX)
        self.ruler_divisions_edit.setSpecialValueText('Auto')
        self.ruler_divisions_edit.setValue(self._ruler_divisions)
        self.ruler_divisions_edit.setToolTip(
            'Number of ruler subdivisions (Auto picks 4 or 5 matching the 1-2-5 length)')
        self.ruler_divisions_button = QPushButton('Default')

        self.ruler_font_size_label = QLabel('Font Size:')
        self.ruler_font_size_edit = QSpinBox(self)
        self.ruler_font_size_edit.setRange(RULER_FONT_SIZE_MIN, RULER_FONT_SIZE_MAX)
        self.ruler_font_size_edit.setValue(self._ruler_font_size)
        self.ruler_font_size_edit.setToolTip('Ruler label font size in pixels; default=14')
        self.ruler_font_size_button = QPushButton('Default')

        self._set_ruler_controls_enabled(self._show_ruler)

        self.coord_linewidth_label = QLabel('Line Width:')
        self.coord_linewidth_edit = create_line_width_edit(self, self._coord_linewidth)
        self.coord_linewidth_edit.setRange(0.5, 20.)
        self.coord_linewidth_edit.setDecimals(1)
        self.coord_linewidth_edit.setSingleStep(0.5)
        self.coord_linewidth_edit.setValue(self._coord_linewidth)
        self.coord_linewidth_edit.setToolTip('Sets the axis line width of the model '
                                             'coordinate systems (not the corner one)')
        self.coord_linewidth_button = QPushButton('Default')

        #-----------------------------------------------------------------------
        # legend
        self.horizontal_legend_label = QLabel('Horizontal Legend:')
        self.horizontal_legend_checkbox = QCheckBox()
        self.horizontal_legend_checkbox.setChecked(self._is_horizontal_scalar_bar)
        self.horizontal_legend_checkbox.setToolTip(
            'Checked: the legend is along the top; Unchecked: along the right side (default)')

        self.above_range_checkbox = QCheckBox('Above Max Color:')
        self.above_range_checkbox.setChecked(self._use_above_range_color)
        self.above_range_checkbox.setToolTip(
            'Checked: values above the legend max get this color\n'
            'Unchecked: they get the top color of the color map (default)')
        self.above_range_color_edit = QPushButtonColor(self.above_range_color_int)

        self.below_range_checkbox = QCheckBox('Below Min Color:')
        self.below_range_checkbox.setChecked(self._use_below_range_color)
        self.below_range_checkbox.setToolTip(
            'Checked: values below the legend min get this color\n'
            'Unchecked: they get the bottom color of the color map (default)')
        self.below_range_color_edit = QPushButtonColor(self.below_range_color_int)

        self.legend_text_color_label = QLabel('Text Color:')
        self.legend_text_color_edit = QPushButtonColor(self.legend_text_color_int)
        self.legend_text_color_edit.setToolTip(
            'The legend title and label color (picking one turns Auto off)')
        self.legend_text_color_auto_checkbox = QCheckBox('Auto')
        self.legend_text_color_auto_checkbox.setChecked(self._legend_text_color_auto)
        self.legend_text_color_auto_checkbox.setToolTip(
            'Checked: black text on a light background, white on a dark one (default)\n'
            'Unchecked: use the Text Color')
        if self._legend_text_color_auto:
            # show the color that Auto picked
            self._set_auto_legend_text_color_button()

        self.legend_text_shadow_label = QLabel('Text Shadow:')
        self.legend_text_shadow_checkbox = QCheckBox()
        self.legend_text_shadow_checkbox.setChecked(self._legend_text_shadow)
        self.legend_text_shadow_checkbox.setToolTip(
            'Checked: draw a shadow behind the legend text (default)')

        self.legend_length_label = QLabel('Length (%):')
        self.legend_length_edit = QDoubleSpinBox(self)
        self.legend_length_edit.setRange(LEGEND_LENGTH_MIN * 100., LEGEND_LENGTH_MAX * 100.)
        self.legend_length_edit.setDecimals(0)
        self.legend_length_edit.setSingleStep(5.)
        self.legend_length_edit.setValue(self._legend_length * 100.)
        self.legend_length_edit.setToolTip(
            'The percent of the window the legend spans\n'
            '(the height when vertical, the width when horizontal); default=90')
        self.legend_length_button = QPushButton('Default')

        self.legend_bar_ratio_label = QLabel('Bar Width (%):')
        self.legend_bar_ratio_edit = QDoubleSpinBox(self)
        self.legend_bar_ratio_edit.setRange(LEGEND_BAR_RATIO_MIN * 100., LEGEND_BAR_RATIO_MAX * 100.)
        self.legend_bar_ratio_edit.setDecimals(1)
        self.legend_bar_ratio_edit.setSingleStep(2.5)
        self.legend_bar_ratio_edit.setValue(self._legend_bar_ratio * 100.)
        self.legend_bar_ratio_edit.setToolTip(
            'The percent of the legend width the color bar takes up\n'
            '(the rest is for the labels); default=37.5')
        self.legend_bar_ratio_button = QPushButton('Default')

        self.legend_swatch_size_label = QLabel('Range Swatch Size (%):')
        self.legend_swatch_size_edit = QDoubleSpinBox(self)
        self.legend_swatch_size_edit.setRange(LEGEND_SWATCH_SIZE_MIN * 100., LEGEND_SWATCH_SIZE_MAX * 100.)
        self.legend_swatch_size_edit.setDecimals(1)
        self.legend_swatch_size_edit.setSingleStep(1.0)
        self.legend_swatch_size_edit.setValue(self._legend_swatch_size * 100.)
        self.legend_swatch_size_edit.setToolTip(
            'Above/below range swatch length as a percent of the color bar length; default=5.0')
        self.legend_swatch_size_button = QPushButton('Default')

        self.legend_swatch_gap_label = QLabel('Range Swatch Gap (%):')
        self.legend_swatch_gap_edit = QDoubleSpinBox(self)
        self.legend_swatch_gap_edit.setRange(LEGEND_SWATCH_GAP_MIN * 100., LEGEND_SWATCH_GAP_MAX * 100.)
        self.legend_swatch_gap_edit.setDecimals(1)
        self.legend_swatch_gap_edit.setSingleStep(0.5)
        self.legend_swatch_gap_edit.setValue(self._legend_swatch_gap * 100.)
        self.legend_swatch_gap_edit.setToolTip(
            'Gap between the color bar and above/below range swatches as a percent\n'
            'of the color bar length (0 = flush); default=1.0')
        self.legend_swatch_gap_button = QPushButton('Default')

        self.legend_background_checkbox = QCheckBox('Background:')
        self.legend_background_checkbox.setChecked(self._use_legend_background)
        self.legend_background_checkbox.setToolTip(
            'Checked: draw a translucent box behind the legend\n'
            '(easier to read on busy backgrounds)\n'
            'Unchecked: no box (default)')
        self.legend_background_color_edit = QPushButtonColor(self.legend_background_color_int)

        self.min_visible_label = QLabel('Show Min Label:')
        self.min_visible_checkbox = QCheckBox()
        self.min_visible_checkbox.setChecked(self._is_min_visible)
        self.min_visible_checkbox.setToolTip('Shows the min value annotation on the model')
        self.max_visible_label = QLabel('Show Max Label:')
        self.max_visible_checkbox = QCheckBox()
        self.max_visible_checkbox.setChecked(self._is_max_visible)
        self.max_visible_checkbox.setToolTip('Shows the max value annotation on the model')

        #-----------------------------------------------------------------------
        # edges
        self.edges_visible_label = QLabel('Show Edges:')
        self.edges_visible_checkbox = QCheckBox()
        self.edges_visible_checkbox.setChecked(self._is_edges_visible)
        self.edges_black_label = QLabel('Black Edges:')
        self.edges_black_checkbox = QCheckBox()
        self.edges_black_checkbox.setChecked(self._is_edges_black)
        self.edges_black_checkbox.setToolTip(
            'Checked: black edges (fast; default)\n'
            'Unchecked: the edges get the fringe color (slow)')

        #-----------------------------------------------------------------------
        # animation defaults (the Legend menu's Animate)
        self.animation_time_label = QLabel('Time (sec):')
        self.animation_time_edit = QDoubleSpinBox(self)
        self.animation_time_edit.setRange(0.1, 5. * 60.)
        self.animation_time_edit.setDecimals(2)
        self.animation_time_edit.setValue(self._animation_time)
        self.animation_time_edit.setToolTip('The default animation length')
        self.animation_time_button = QPushButton('Default')
        self.animation_frame_rate_label = QLabel('Frames/Second:')
        self.animation_frame_rate_edit = QSpinBox(self)
        self.animation_frame_rate_edit.setRange(1, 240)
        self.animation_frame_rate_edit.setValue(int(self._animation_frame_rate))
        self.animation_frame_rate_edit.setToolTip(
            'The default animation frame rate; higher is smoother, but makes bigger gifs')
        self.animation_frame_rate_button = QPushButton('Default')

        #-----------------------------------------------------------------------
        self.magnify_label = QLabel('Screenshot Magnify:')
        self.magnify_edit = QSpinBox(self)
        self.magnify_edit.setMinimum(MAGNIFY_MIN)
        self.magnify_edit.setMaximum(MAGNIFY_MAX)
        self.magnify_edit.setValue(self._magnify)
        self.magnify_edit.setToolTip('1: Standard resolution; >1: high quality')
        self._set_widgets_nastran()
        self._set_widgets_other()

    def _set_widgets_nastran(self):
        self.nastran_version_label = QLabel('Version')
        self.nastran_version_pulldown = QComboBox(self)
        self.nastran_version_pulldown.addItems(NASTRAN_VERSIONS)
        nastran_versions_lower = [version.lower() for version in NASTRAN_VERSIONS]
        iversion = nastran_versions_lower.index(self._nastran_version.lower())
        self.nastran_version_pulldown.setCurrentIndex(iversion)

        self.nastran_real_modes_to_include_label = QLabel('Real Modes')
        self.nastran_real_modes_to_include_edit = QLineEdit(
            modes_to_str(self._nastran_real_modes_to_include))
        self.nastran_complex_modes_to_include_label = QLabel('Complex Modes')
        self.nastran_complex_modes_to_include_edit = QLineEdit(
            modes_to_str(self._nastran_complex_modes_to_include))
        for edit in (self.nastran_real_modes_to_include_edit,
                     self.nastran_complex_modes_to_include_edit):
            edit.setToolTip('Modes to load (e.g., "1:10 15"); "1:#" or blank is all')

        for key, (label, tooltip) in NASTRAN_CHECKBOXES.items():
            checkbox = QCheckBox(label)
            if tooltip:
                checkbox.setToolTip(tooltip)
            checkbox.setChecked(self._nastran_bools[key])
            setattr(self, f'{key}_checkbox', checkbox)

        #-----------------------------------------------------------------------
        # colors
        self.caero_color_label = QLabel("Default CAERO panel color:")
        self.caero_color_edit = QPushButtonColor(self.caero_color_int)
        self.caero_color_edit.setToolTip('Sets the color for the caero/caero sub-panels actors')

        self.rbe_line_color_label = QLabel("Default RBE2/RBE3 line color:")
        self.rbe_line_color_edit = QPushButtonColor(self.rbe_line_color_int)
        self.rbe_line_color_edit.setToolTip('Sets the color for the RBE2/RBE3 lines')

        self.plotel_color_label = QLabel("Default PLOTEL color:")
        self.plotel_color_edit = QPushButtonColor(self.plotel_color_int)
        self.plotel_color_edit.setToolTip('Sets the color for the PLOTELs')

        #-----------------------------------------------------------------------
        # closing
        self.reset_defaults_button = QPushButton('Reset Defaults')
        self._create_format_widgets()
        self.apply_button = QPushButton('Apply')
        self.ok_button = QPushButton('OK')
        self.cancel_button = QPushButton('Cancel')

    def _set_widgets_other(self):
        self.cart3d_fluent_label = QLabel('Cart3d/Fluent')
        self.region_include_label = QLabel('Regions (Include):')
        self.region_remove_label = QLabel('Regions (Remove):')
        include_str = ' '.join(str(val) for val in self._cart3d_fluent_include)
        remove_str = ' '.join(str(val) for val in self._cart3d_fluent_remove)
        self.cart3d_fluent_regions_include = QLineEdit(include_str)
        self.cart3d_fluent_regions_remove = QLineEdit(remove_str)
        self.fluent_pressure_type_label = QLabel('Fluent "Pressure" is:')
        self.fluent_pressure_type_pulldown = make_combo_box(
            list(FLUENT_PRESSURE_TYPES), self._fluent_pressure_type)
        tip = ('What the Fluent "Pressure" column holds (applied on the next load):\n'
               ' - pressure: a dimensional (gauge) pressure in the model input units\n'
               ' - cp: a pressure coefficient (no unit conversion; sum with q)')
        self.fluent_pressure_type_label.setToolTip(tip)
        self.fluent_pressure_type_pulldown.setToolTip(tip)
        length_units = self._units_length
        self.sref_label = QLabel(f'Reference Area, Sref ({length_units}\u00B2)')
        self.cref_label = QLabel(f'Reference Chord, cref ({length_units})')
        self.bref_label = QLabel(f'Reference Span, bref ({length_units})')
        self.xyz_ref_label = QLabel(f'Reference Location ({length_units})')
        self.sref_edit = QFloatEdit(str(self._sref))
        self.cref_edit = QFloatEdit(str(self._cref))
        self.bref_edit = QFloatEdit(str(self._bref))

        self.xref_edit = QFloatEdit(str(self._xyz_ref[0]))
        self.yref_edit = QFloatEdit(str(self._xyz_ref[1]))
        self.zref_edit = QFloatEdit(str(self._xyz_ref[2]))

        self.acoustic_reference_pressure_label = QLabel('Acoustic Reference Pressure (Pa)')
        self.acoustic_reference_pressure_edit = QFloatEdit(str(self._acoustic_reference_pressure))
        tip = ('SPL (dB) = 20*log10(|p| / pref) (applied on the next results load)\n'
               ' - 2e-5 Pa (20 uPa) for air; 1e-6 Pa for water\n'
               ' - converted to the model input pressure units\n'
               ' - the deck PREFDB (FLSTCNT PREFDB / PARAM,PREFDB) wins if set')
        self.acoustic_reference_pressure_label.setToolTip(tip)
        self.acoustic_reference_pressure_edit.setToolTip(tip)

        self.units_label = QLabel('Units:')
        self.model_in_label = QLabel('Input Units:')
        self.length_label = QLabel('Length:')

        self.stress_label = QLabel('Stress:')
        self.pressure_label = QLabel('Pressure:')
        self.force_label = QLabel('Force:')
        self.moment_label = QLabel('Moment:')
        self.displacement_label = QLabel('Displacement:')
        self.velocity_label = QLabel('Velocity:')
        self.acceleration_label = QLabel('Acceleration:')
        self.length_pulldown = make_combo_box(LENGTH_UNITS, self._units_length, partial(self.on_unit, 'length'))
        self.stress_pulldown = make_combo_box(STRESS_UNITS, self._units_stress, partial(self.on_unit, 'stress'))
        self.pressure_pulldown = make_combo_box(PRESSURE_UNITS, self._units_pressure, partial(self.on_unit, 'pressure'))
        #self.area_pulldown = make_combo_box(AREA_UNITS, self._units_area, partial(self.on_unit, 'area'))
        self.force_pulldown = make_combo_box(FORCE_UNITS, self._units_force, partial(self.on_unit, 'force'))
        self.moment_pulldown = make_combo_box(MOMENT_UNITS, self._units_moment, partial(self.on_unit, 'moment'))
        self.displacement_pulldown = make_combo_box(DISPLAMCENT_UNITS, self._units_displacement, partial(self.on_unit, 'displacement'))
        self.velocity_pulldown = make_combo_box(VELOCITY_UNITS, self._units_velocity, partial(self.on_unit, 'velocity'))
        self.acceleration_pulldown = make_combo_box(ACCELERATION_UNITS, self._units_acceleration, partial(self.on_unit, 'acceleration'))

        pulldowns = [
            #self.area_labe, self.area_pulldown,
            self.force_label, self.force_pulldown,
            self.moment_label, self.moment_pulldown,
            self.pressure_label, self.pressure_pulldown,
            self.stress_label, self.stress_pulldown,
            self.displacement_label, self.displacement_pulldown,
            self.velocity_label, self.velocity_pulldown,
            self.acceleration_label, self.acceleration_pulldown,
        ]
        for pulldown in pulldowns:
            pulldown.setVisible(False)

        #('in', 'lbf', 's', 'psi')
        #self.units_model_in = ('unitless','','','')
        self.units_model_label = QLabel('Model Units:')
        units_model_in_str = '-'.join(self._units_model_in[:3]).rstrip('-')
        self.units_model_pulldown = make_combo_box(UNITS_MODEL_IN, units_model_in_str,
                                                   self.on_units_model_in)

    #def create_legend_widgets(self):
        #"""
        #Creates the widgets for the legend control

        #Name    Itailic  Bold     Font
        #====    =======  =====  ========
        #Title    check   check  pulldown
        #Label    check   check  pulldown
        #"""
        #self.name_label = QLabel("Name:")
        #self.italic_label = QLabel("Italic:")
        #self.bold_label = QLabel("Bold:")
        #self.font_label = QLabel("Font:")
        #self.legend_label = QLabel("Legend:")

        #self.legend_title_name = QLabel("Title")
        #self.legend_title_italic_check = QCheckBox()
        #self.legend_title_bold_check = QCheckBox()
        #self.legend_title_font_edit = QComboBox()
        #self.legend_title_font_edit.addItems(['cat', 'dog', 'frog'])

        #self.legend_label_italic_name = QLabel("Label")
        #self.legend_label_italic_check = QCheckBox()
        #self.legend_label_bold_check = QCheckBox()
        #self.legend_label_font_edit = QComboBox()
        #self.legend_label_font_edit.addItems(['cat2', 'dog2', 'frog2'])

    #def create_legend_layout(self):
        #"""
        #Creates the layout for the legend control

        #Name    Italic  Bold     Font
        #====    ======  =====  ========
        #Title    check  check  pulldown
        #Label    check  check  pulldown
        #"""
        #grid2 = QGridLayout()
        #grid2.addWidget(self.legend_label, 0, 0)

        #grid2.addWidget(self.name_label, 1, 0)
        #grid2.addWidget(self.italic_label, 1, 1)
        #grid2.addWidget(self.bold_label, 1, 2)
        #grid2.addWidget(self.font_label, 1, 3)

        #grid2.addWidget(self.legend_title_name, 2, 0)
        #grid2.addWidget(self.legend_title_italic_check, 2, 1)
        #grid2.addWidget(self.legend_title_bold_check, 2, 2)
        #grid2.addWidget(self.legend_title_font_edit, 2, 3)

        #grid2.addWidget(self.legend_label_italic_name, 3, 0)
        #grid2.addWidget(self.legend_label_italic_check, 3, 1)
        #grid2.addWidget(self.legend_label_bold_check, 3, 2)
        #grid2.addWidget(self.legend_label_font_edit, 3, 3)
        #return grid2

    def create_layout(self):
        grid_general = self._get_general_layout()
        grid_legend = self._get_legend_layout()

        out = self._get_nastran_vboxes()
        vbox_nastran, vbox_nastran_results, vbox_nastran_actors = out

        #self.create_legend_widgets()
        #grid2 = self.create_legend_layout()
        ok_cancel_box = QHBoxLayout()
        ok_cancel_box.addWidget(self.apply_button)
        ok_cancel_box.addWidget(self.ok_button)
        ok_cancel_box.addWidget(self.cancel_button)

        if USE_TABS:
            vbox = QVBoxLayout()
            tabs = QTabWidget(self)
            self.tabs = tabs
            general_tab_widget = QWidget(self)
            general_tab_widget.setLayout(grid_general)

            legend_tab_widget = QWidget(self)
            legend_tab_widget.setLayout(grid_legend)

            vbox_nastran_tab = QVBoxLayout()
            vbox_nastran_tab.addLayout(vbox_nastran)
            vbox_nastran_tab.addLayout(vbox_nastran_results)
            vbox_nastran_tab.addLayout(vbox_nastran_actors)
            vbox_nastran_tab.addStretch()

            vbox_other = self._get_grid_other()
            vbox_fluent_cart3d = QVBoxLayout()
            vbox_fluent_cart3d.addLayout(vbox_other)

            vbox_other_tab = QVBoxLayout()
            vbox_other_tab.addLayout(vbox_fluent_cart3d)
            #vbox_other_tab.addLayout(vbox_nastran_results)
            #vbox_other_tab.addLayout(vbox_nastran_actors)
            vbox_other_tab.addStretch()

            nastran_tab_widget = QWidget(self)
            nastran_tab_widget.setLayout(vbox_nastran_tab)

            other_tab_widget = QWidget(self)
            other_tab_widget.setLayout(vbox_other_tab)

            tabs.addTab(general_tab_widget, 'General')
            tabs.addTab(legend_tab_widget, 'Legend')
            tabs.addTab(nastran_tab_widget, 'Nastran')
            tabs.addTab(other_tab_widget, 'Other')
            if self.format_checkboxes:
                formats_tab_widget = QWidget(self)
                formats_tab_widget.setLayout(self._get_vbox_formats())
                tabs.addTab(formats_tab_widget, 'Formats')
            vbox.addWidget(tabs)

        else:
            vbox = QVBoxLayout()
            vbox.addLayout(grid_general)
            vbox.addLayout(grid_legend)
            vbox.addLayout(vbox_nastran)
            vbox.addLayout(vbox_nastran_results)
            vbox.addLayout(vbox_nastran_actors)
        #vbox.addStretch()
        #vbox.addLayout(grid2)
        vbox.addStretch()

        vbox.addWidget(self.reset_defaults_button)
        vbox.addLayout(ok_cancel_box)
        self.setLayout(vbox)

    def _get_general_layout(self) -> QHBoxLayout:
        """
        General tab: titled groups in two columns

        Window           Coordinate Systems
        Background       Ruler
        Camera           Highlight
        Edges            Text
        """
        window = _make_group_box('Window', [
            (self.font_size_label, self.font_size_edit),
            (self.magnify_label, self.magnify_edit),
        ])
        background = _make_group_box('Background', [
            (self.gradient_scale_label, self.gradient_scale_checkbox),
            (self.background_color2_label, self.background_color2_edit),
            (self.background_color_label, self.background_color_edit),
        ])
        camera = _make_group_box('Camera', [
            (self.parallel_projection_label, self.parallel_projection_checkbox),
            (self.trackball_camera_label, self.trackball_camera_checkbox),
            (self.lighting_label, self.lighting_pulldown),
            (self.picker_size_label, self.picker_size_edit),
        ])
        edges = _make_group_box('Edges', [
            (self.edges_visible_label, self.edges_visible_checkbox),
            (self.edges_black_label, self.edges_black_checkbox),
        ])
        coords = _make_group_box('Coordinate Systems', [
            (self.corner_coord_label, self.corner_coord_checkbox),
            (self.coord_scale_label, self.coord_scale_edit, self.coord_scale_button),
            (self.coord_text_scale_label, self.coord_text_scale_edit,
             self.coord_text_scale_button),
            (self.coord_linewidth_label, self.coord_linewidth_edit,
             self.coord_linewidth_button),
        ])
        ruler = _make_group_box('Ruler', [
            (self.show_ruler_label, self.show_ruler_checkbox),
            (self.ruler_units_label, self.ruler_units_edit),
            (self.ruler_width_label, self.ruler_width_edit,
             self.ruler_width_button),
            (self.ruler_divisions_label, self.ruler_divisions_edit,
             self.ruler_divisions_button),
            (self.ruler_font_size_label, self.ruler_font_size_edit,
             self.ruler_font_size_button),
        ])
        highlight = _make_group_box('Highlight', [
            (self.highlight_color_label, self.highlight_color_edit),
            (self.highlight_opacity_label, self.highlight_opacity_edit,
             self.highlight_opacity_button),
            (self.highlight_point_size_label, self.highlight_point_size_edit,
             self.highlight_point_size_button),
        ])
        text = _make_group_box('Text', [
            (self.corner_text_color_label, self.corner_text_color_edit),
            (self.corner_text_size_label, self.corner_text_size_edit,
             self.corner_text_size_button),
            (self.annotation_color_label, self.annotation_color_edit),
            (self.annotation_size_label, self.annotation_size_edit,
             self.annotation_size_button),
        ])
        # clipping min/max widgets exist, but aren't shown

        self._general_group_columns = [
            [window, background, camera, edges],
            [coords, ruler, highlight, text],
        ]
        left, right = [_stack_group_boxes(groups)
                       for groups in self._general_group_columns]

        hbox = QHBoxLayout()
        hbox.addLayout(left)
        hbox.addLayout(right)
        return hbox

    def _get_legend_layout(self) -> QHBoxLayout:
        """
        Legend tab: titled groups in two columns

        Legend           Fringe
        Animation        Min / Max Labels
        """
        legend = _make_group_box('Legend', [
            (self.horizontal_legend_label, self.horizontal_legend_checkbox),
            (self.legend_text_size_label, self.legend_text_size_edit),
            (self.legend_text_color_label, self.legend_text_color_edit,
             self.legend_text_color_auto_checkbox),
            (self.legend_text_shadow_label, self.legend_text_shadow_checkbox),
            (self.legend_length_label, self.legend_length_edit, self.legend_length_button),
            (self.legend_bar_ratio_label, self.legend_bar_ratio_edit,
             self.legend_bar_ratio_button),
            (self.legend_background_checkbox, self.legend_background_color_edit),
        ])
        animation = _make_group_box('Animation', [
            (self.animation_time_label, self.animation_time_edit,
             self.animation_time_button),
            (self.animation_frame_rate_label, self.animation_frame_rate_edit,
             self.animation_frame_rate_button),
        ])
        fringe = _make_group_box('Fringe', [
            (self.colormap_label, self.colormap_pulldown),
            (self.discrete_colors_label, self.discrete_colors_checkbox),
            (self.above_range_checkbox, self.above_range_color_edit),
            (self.below_range_checkbox, self.below_range_color_edit),
            (self.legend_swatch_size_label, self.legend_swatch_size_edit,
             self.legend_swatch_size_button),
            (self.legend_swatch_gap_label, self.legend_swatch_gap_edit,
             self.legend_swatch_gap_button),
            (self.nan_color_label, self.nan_color_edit),
            (self.nan_opacity_label, self.nan_opacity_edit, self.nan_opacity_button),
        ])
        min_max = _make_group_box('Min / Max Labels', [
            (self.min_visible_label, self.min_visible_checkbox),
            (self.max_visible_label, self.max_visible_checkbox),
        ])

        self._legend_group_columns = [
            [legend, animation],
            [fringe, min_max],
        ]
        left, right = [_stack_group_boxes(groups)
                       for groups in self._legend_group_columns]

        hbox = QHBoxLayout()
        hbox.addLayout(left)
        hbox.addLayout(right)
        return hbox

    def _create_format_widgets(self) -> None:
        """one checkbox per format; nastran can't be disabled"""
        self.formats_label = QLabel('Enabled Formats (applies to new loads):')
        self.format_checkboxes: dict[str, QCheckBox] = {}
        self._format_defaults: dict[str, bool] = {}
        self.formats_grid = QGridLayout()
        self._set_format_checkboxes(self._formats)

        self.user_formats_button = QPushButton('User Formats...')
        self.user_formats_button.setToolTip(
            'Define user formats (~/pynastrangui_formats.json); '
            'press Reload Formats to see new formats')
        self.user_formats_button.setEnabled(
            hasattr(self.win_parent, 'on_set_user_formats'))

        self.reload_formats_button = QPushButton('Reload Formats')
        self.reload_formats_button.setToolTip(
            'Re-reads the user formats, retries formats with a missing dependency, '
            'and rebuilds the format list')
        self.reload_formats_button.setEnabled(
            hasattr(self.win_parent, 'reload_formats'))

    def _set_format_checkboxes(self, formats: list[tuple[str, bool, bool]]) -> None:
        """
        (Re)builds the format checkboxes in a 3 column grid

        Parameters
        ----------
        formats : list[tuple[str, bool, bool]]
            [(fmt, is_enabled, is_enabled_by_default), ...]

        Notes
        -----
        A format that already has a checkbox keeps its (unapplied) checked state.
        """
        old_checked = {fmt: checkbox.isChecked()
                       for fmt, checkbox in self.format_checkboxes.items()}
        for checkbox in self.format_checkboxes.values():
            self.formats_grid.removeWidget(checkbox)
            checkbox.deleteLater()
        self.format_checkboxes = {}
        self._format_defaults = {}

        ncols = 3
        for i, (fmt, is_enabled, is_enabled_by_default) in enumerate(formats):
            checkbox = QCheckBox(fmt)
            checkbox.setChecked(old_checked.get(fmt, is_enabled))
            self._format_defaults[fmt] = is_enabled_by_default
            tooltip = f'Enables the {fmt} format'
            if not is_enabled_by_default:
                tooltip += ' (disabled by default because it is a dev format)'
            if fmt == 'nastran':
                checkbox.setChecked(True)
                checkbox.setEnabled(False)
                tooltip = 'nastran is always enabled'
            checkbox.setToolTip(tooltip)
            self.format_checkboxes[fmt] = checkbox
            irow, icol = divmod(i, ncols)
            self.formats_grid.addWidget(checkbox, irow, icol)
        self._formats = formats

    def _get_vbox_formats(self) -> QVBoxLayout:
        """checkboxes in a 3 column grid + the User Formats/Reload Formats buttons"""
        hbox_user = QHBoxLayout()
        hbox_user.addWidget(self.user_formats_button)
        hbox_user.addWidget(self.reload_formats_button)
        hbox_user.addStretch()

        vbox = QVBoxLayout()
        vbox.addWidget(self.formats_label)
        vbox.addLayout(self.formats_grid)
        vbox.addLayout(hbox_user)
        vbox.addStretch()
        return vbox

    def on_user_formats(self) -> None:
        """opens the User Formats menu"""
        if hasattr(self.win_parent, 'on_set_user_formats'):
            self.win_parent.on_set_user_formats()

    def on_reload_formats(self) -> None:
        """rebuilds the format class map, then the format checkboxes"""
        if not hasattr(self.win_parent, 'reload_formats'):
            return
        formats = self.win_parent.reload_formats()
        self._set_format_checkboxes(formats)

    def get_format_enabled(self) -> dict[str, bool]:
        """
        Gets the {fmt: is_enabled} overrides.

        Only formats that differ from their default are kept, so the
        DEV formats keep following the DEV flag.  Formats that aren't
        shown (e.g., a removed user format) keep their saved value.
        """
        format_enabled = dict(self._format_enabled)
        for fmt, checkbox in self.format_checkboxes.items():
            is_enabled = checkbox.isChecked()
            if is_enabled == self._format_defaults[fmt]:
                format_enabled.pop(fmt, None)
            else:
                format_enabled[fmt] = is_enabled
        return format_enabled

    def _get_grid_other(self):
        vbox_other = QGridLayout()
        irow = 1
        vbox_other.addWidget(self.cart3d_fluent_label, irow, 0)
        irow += 1
        vbox_other.addWidget(self.region_include_label, irow, 0)
        vbox_other.addWidget(self.cart3d_fluent_regions_include, irow, 1)
        irow += 1
        vbox_other.addWidget(self.region_remove_label, irow, 0)
        vbox_other.addWidget(self.cart3d_fluent_regions_remove, irow, 1)
        irow += 1
        vbox_other.addWidget(self.fluent_pressure_type_label, irow, 0)
        vbox_other.addWidget(self.fluent_pressure_type_pulldown, irow, 1)
        irow += 1

        vbox_other.addWidget(self.sref_label, irow, 0)
        vbox_other.addWidget(self.sref_edit, irow, 1)
        irow += 1
        vbox_other.addWidget(self.cref_label, irow, 0)
        vbox_other.addWidget(self.cref_edit, irow, 1)
        irow += 1
        vbox_other.addWidget(self.bref_label, irow, 0)
        vbox_other.addWidget(self.bref_edit, irow, 1)
        irow += 1
        vbox_other.addWidget(self.xyz_ref_label, irow, 0)
        vbox_other.addWidget(self.xref_edit, irow, 1)
        vbox_other.addWidget(self.yref_edit, irow, 2)
        vbox_other.addWidget(self.zref_edit, irow, 3)
        irow += 1
        vbox_other.addWidget(self.acoustic_reference_pressure_label, irow, 0)
        vbox_other.addWidget(self.acoustic_reference_pressure_edit, irow, 1)
        irow += 1

        vbox_other.addWidget(self.units_label, irow, 0)
        irow += 1
        vbox_other.addWidget(self.units_model_label, irow, 0)
        vbox_other.addWidget(self.units_model_pulldown, irow, 1)
        irow += 1
        vbox_other.addWidget(self.length_label, irow, 0)
        vbox_other.addWidget(self.length_pulldown, irow, 1)
        irow += 1
        vbox_other.addWidget(self.stress_label, irow, 0)
        vbox_other.addWidget(self.stress_pulldown, irow, 1)
        irow += 1
        vbox_other.addWidget(self.pressure_label, irow, 0)
        vbox_other.addWidget(self.pressure_pulldown, irow, 1)
        irow += 1
        vbox_other.addWidget(self.force_label, irow, 0)
        vbox_other.addWidget(self.force_pulldown, irow, 1)
        irow += 1
        vbox_other.addWidget(self.moment_label, irow, 0)
        vbox_other.addWidget(self.moment_pulldown, irow, 1)

        irow += 1
        vbox_other.addWidget(self.displacement_label, irow, 0)
        vbox_other.addWidget(self.displacement_pulldown, irow, 1)
        irow += 1
        vbox_other.addWidget(self.velocity_label, irow, 0)
        vbox_other.addWidget(self.velocity_pulldown, irow, 1)
        irow += 1
        vbox_other.addWidget(self.acceleration_label, irow, 0)
        vbox_other.addWidget(self.acceleration_pulldown, irow, 1)
        return vbox_other

    def _get_nastran_vboxes(self) -> tuple[QVBoxLayout, QVBoxLayout, QVBoxLayout]:
        grid_nastran = self._get_grid_nastran_layout()
        grid_nastran_results = self._get_grid_nastran_results_layout()

        #bold_font = make_font(self.font_size, is_bold=True)
        vbox_nastran = QVBoxLayout()
        self.nastran_label = QLabel('Nastran Geometry:')
        vbox_nastran.addWidget(self.nastran_label)
        vbox_nastran.addLayout(grid_nastran)

        vbox_nastran_results = QVBoxLayout()
        self.nastran_results_label = QLabel('Nastran Results:')
        vbox_nastran_results.addWidget(self.nastran_results_label)
        vbox_nastran_results.addLayout(grid_nastran_results)

        grid_nastran_lower = QGridLayout()
        irow_lower = 0
        grid_nastran_lower.addWidget(self.nastran_real_modes_to_include_label, irow_lower, 0)
        grid_nastran_lower.addWidget(self.nastran_real_modes_to_include_edit, irow_lower, 1)
        irow_lower += 1
        grid_nastran_lower.addWidget(self.nastran_complex_modes_to_include_label, irow_lower, 0)
        grid_nastran_lower.addWidget(self.nastran_complex_modes_to_include_edit, irow_lower, 1)
        irow_lower += 1

        vbox_nastran_results.addLayout(grid_nastran_lower)


        grid_nastran_actors = QGridLayout()
        irow = 1
        grid_nastran_actors.addWidget(self.caero_color_label, irow, 0)
        grid_nastran_actors.addWidget(self.caero_color_edit, irow, 1)
        irow += 1
        grid_nastran_actors.addWidget(self.rbe_line_color_label, irow, 0)
        grid_nastran_actors.addWidget(self.rbe_line_color_edit, irow, 1)
        irow += 1
        grid_nastran_actors.addWidget(self.plotel_color_label, irow, 0)
        grid_nastran_actors.addWidget(self.plotel_color_edit, irow, 1)

        vbox_nastran_actors = QVBoxLayout()
        self.nastran_actors_label = QLabel('Nastran Actors:')
        vbox_nastran_actors.addWidget(self.nastran_actors_label)
        vbox_nastran_actors.addLayout(grid_nastran_actors)
        return vbox_nastran, vbox_nastran_results, vbox_nastran_actors

    def _get_grid_nastran_layout(self) -> QGridLayout:
        grid_nastran = QGridLayout()
        irow = 0

        grid_nastran.addWidget(self.nastran_version_label, irow, 0)
        grid_nastran.addWidget(self.nastran_version_pulldown, irow, 1)
        irow += 1

        grid_nastran.addWidget(self.nastran_create_coords_checkbox, irow, 0)
        irow += 1

        grid_nastran.addWidget(self.nastran_is_element_quality_checkbox, irow, 0)
        grid_nastran.addWidget(self.nastran_is_properties_checkbox, irow, 1)
        irow += 1

        grid_nastran.addWidget(self.nastran_is_constraints_checkbox, irow, 0)
        grid_nastran.addWidget(self.nastran_is_rbe_checkbox, irow, 1)
        irow += 1

        grid_nastran.addWidget(self.nastran_is_shell_mcids_checkbox, irow, 0)
        grid_nastran.addWidget(self.nastran_is_aero_checkbox, irow, 1)
        irow += 1

        grid_nastran.addWidget(self.nastran_is_bar_axes_checkbox, irow, 0)
        grid_nastran.addWidget(self.nastran_is_3d_bars_checkbox, irow, 1)
        grid_nastran.addWidget(self.nastran_is_3d_bars_update_checkbox, irow, 2)
        irow += 1
        grid_nastran.addWidget(self.nastran_is_mass_update_checkbox, irow, 0)
        grid_nastran.addWidget(self.nastran_is_plotel_checkbox, irow, 1)
        return grid_nastran

    def _get_grid_nastran_results_layout(self) -> QGridLayout:
        grid_nastran = QGridLayout()
        irow = 0
        # ------------------------
        grid_nastran.addWidget(self.nastran_displacement_checkbox, irow, 0)
        grid_nastran.addWidget(self.nastran_velocity_checkbox, irow, 1)
        grid_nastran.addWidget(self.nastran_acceleration_checkbox, irow, 2)
        irow += 1

        grid_nastran.addWidget(self.nastran_eigenvector_checkbox, irow, 0)
        grid_nastran.addWidget(self.nastran_eigenvector_complex_checkbox, irow, 1)
        irow += 1

        # ------------------------
        grid_nastran.addWidget(self.nastran_spc_force_checkbox, irow, 0)
        grid_nastran.addWidget(self.nastran_mpc_force_checkbox, irow, 1)
        grid_nastran.addWidget(self.nastran_applied_load_checkbox, irow, 2)
        irow += 1

        grid_nastran.addWidget(self.nastran_temperature_checkbox, irow, 0)
        grid_nastran.addWidget(self.nastran_heat_flux_checkbox, irow, 1)
        irow += 1

        grid_nastran.addWidget(self.nastran_strain_energy_checkbox, irow, 0)
        grid_nastran.addWidget(self.nastran_grid_point_force_checkbox, irow, 1)
        irow += 1

        # ------------------------
        # Stress/Strain/Force with their element types indented below
        for icol, key in enumerate(NASTRAN_ELEMENT_TYPE_KEYS):
            grid_nastran.addWidget(getattr(self, f'{key}_checkbox'), irow, icol)
            vbox_types = QVBoxLayout()
            vbox_types.setContentsMargins(20, 0, 0, 0)
            for type_key in NASTRAN_ELEMENT_TYPE_KEYS[key]:
                vbox_types.addWidget(getattr(self, f'{type_key}_checkbox'))
            vbox_types.addStretch()
            grid_nastran.addLayout(vbox_types, irow + 1, icol)
        irow += 2

        if IS_SMT:
            grid_nastran.addWidget(self.shear_moment_torque_label, irow, 0)
            irow += 1

            grid_nastran.addWidget(self.shear_moment_torque_point_size_label, irow, 0)
            grid_nastran.addWidget(self.shear_moment_torque_point_size_edit, irow, 1)
            grid_nastran.addWidget(self.shear_moment_torque_point_size_button, irow, 2)
            irow += 1

            grid_nastran.addWidget(self.shear_moment_torque_line_width_label, irow, 0)
            grid_nastran.addWidget(self.shear_moment_torque_line_width_edit, irow, 1)
            grid_nastran.addWidget(self.shear_moment_torque_line_width_button, irow, 2)
            irow += 1

            grid_nastran.addWidget(self.shear_moment_torque_opacity_label, irow, 0)
            grid_nastran.addWidget(self.shear_moment_torque_opacity_edit, irow, 1)
            grid_nastran.addWidget(self.shear_moment_torque_opacity_button, irow, 2)
            irow += 1

            grid_nastran.addWidget(self.shear_moment_torque_color_label, irow, 0)
            grid_nastran.addWidget(self.shear_moment_torque_color_edit, irow, 1)
            irow += 1



        #self.nastran_plate_stress_checkbox = QCheckBox('Plate Stress')
        #self.nastran_composite_plate_stress_checkbox = QCheckBox('Composite Plate Stress')
        #self.nastran_rod_stress_checkbox = QCheckBox('Rod Stress')
        #self.nastran_bar_stress_checkbox = QCheckBox('Bar Stress')
        #self.nastran_beam_stress_checkbox = QCheckBox('Beam Stress')
        #
        #self.nastran_plate_strain_checkbox = QCheckBox('Plate Strain')
        #self.nastran_composite_plate_strain_checkbox = QCheckBox('Composite Plate Strain')
        #self.nastran_rod_strain_checkbox = QCheckBox('Rod Strain')
        #self.nastran_bar_strain_checkbox = QCheckBox('Bar Strain')
        #self.nastran_beam_strain_checkbox = QCheckBox('Beam Strain')
        return grid_nastran

    def on_length_units(self):
        """TODO: scale units?"""
        length_units = self.length_pulldown.currentText()
        self.sref_label.setText(f'Reference Area, Sref ({length_units}\u00B2)')
        self.cref_label.setText(f'Reference Chord, cref ({length_units})')
        self.bref_label.setText(f'Reference Span, bref ({length_units})')
        self.xyz_ref_label.setText(f'Reference Location ({length_units})')

    def _set_other_connections(self):
        #self.cart3d_fluent_regions_include
        self.length_pulldown.currentIndexChanged.connect(self.on_length_units)

    def update_nastran_element_types(self) -> None:
        """greys out the element types when Stress/Strain/Force is unchecked"""
        for key, type_keys in NASTRAN_ELEMENT_TYPE_KEYS.items():
            is_enabled = getattr(self, f'{key}_checkbox').isChecked()
            for type_key in type_keys:
                getattr(self, f'{type_key}_checkbox').setEnabled(is_enabled)

    def _set_nastran_connections(self):
        # format-specific
        self.nastran_version_pulldown.currentIndexChanged.connect(self.on_nastran_version)
        for key in NASTRAN_CHECKBOXES:
            # nastran_displacement -> displacement
            checkbox: QCheckBox = getattr(self, f'{key}_checkbox')
            checkbox.clicked.connect(partial(on_nastran, self, key.split('_', 1)[1]))
        self.update_nastran_element_types()

        # --------------------------
        # colors
        self.caero_color_edit.clicked.connect(self.on_caero_color)
        self.rbe_line_color_edit.clicked.connect(self.on_rbe_line_color)
        self.plotel_color_edit.clicked.connect(self.on_plotel_color)

    def set_connections(self):
        """creates the actions for the menu"""
        self.font_size_edit.valueChanged.connect(self.on_font)

        self.annotation_size_edit.editingFinished.connect(self.on_annotation_size)
        self.annotation_size_edit.valueChanged.connect(self.on_annotation_size)
        self.annotation_color_edit.clicked.connect(self.on_annotation_color)
        self.annotation_size_button.clicked.connect(self.on_default_annotation_size)

        self.background_color_edit.clicked.connect(self.on_background_color)
        self.background_color2_edit.clicked.connect(self.on_background_color2)
        self.gradient_scale_checkbox.clicked.connect(self.on_gradient_scale)

        self.highlight_color_edit.clicked.connect(self.on_highlight_color)
        self.highlight_opacity_edit.valueChanged.connect(self.on_highlight_opacity)
        self.nan_color_edit.clicked.connect(self.on_nan_color)
        self.nan_opacity_edit.valueChanged.connect(self.on_nan_opacity)
        self.nan_opacity_button.clicked.connect(
            lambda: self.nan_opacity_edit.setValue(NAN_OPACITY))
        self.highlight_point_size_edit.valueChanged.connect(self.on_highlight_point_size)

        self.corner_text_color_edit.clicked.connect(self.on_corner_text_color)
        self.corner_text_size_edit.valueChanged.connect(self.on_corner_text_size)
        self.corner_text_size_button.clicked.connect(self.on_default_corner_text_size)

        self.picker_size_edit.valueChanged.connect(self.on_picker_size)
        self.picker_size_edit.editingFinished.connect(self.on_picker_size)

        self.parallel_projection_checkbox.clicked.connect(self.on_parallel_projection)
        self.trackball_camera_checkbox.clicked.connect(self.on_trackball_camera)
        self.lighting_pulldown.currentTextChanged.connect(self.on_lighting)
        self.discrete_colors_checkbox.clicked.connect(self.on_discrete_colors)
        self.legend_text_size_edit.valueChanged.connect(self.on_legend_text_size)
        self.colormap_pulldown.currentTextChanged.connect(self.on_colormap)

        self.coord_scale_edit.valueChanged.connect(self.on_coord_scale)
        self.coord_scale_edit.editingFinished.connect(self.on_coord_scale)
        self.coord_scale_button.clicked.connect(self.on_default_coord_scale)
        self.corner_coord_checkbox.clicked.connect(self.on_corner_coord)
        self.show_ruler_checkbox.clicked.connect(self.on_ruler)
        self.ruler_units_edit.textChanged.connect(self.on_ruler)
        self.ruler_width_edit.valueChanged.connect(self.on_ruler)
        self.ruler_divisions_edit.valueChanged.connect(self.on_ruler)
        self.ruler_font_size_edit.valueChanged.connect(self.on_ruler)
        self.ruler_width_button.clicked.connect(
            lambda: self.ruler_width_edit.setValue(RULER_WIDTH * 100.))
        self.ruler_divisions_button.clicked.connect(
            lambda: self.ruler_divisions_edit.setValue(RULER_DIVISIONS))
        self.ruler_font_size_button.clicked.connect(
            lambda: self.ruler_font_size_edit.setValue(RULER_FONT_SIZE))

        self.coord_text_scale_edit.valueChanged.connect(self.on_coord_text_scale)
        self.coord_text_scale_edit.editingFinished.connect(self.on_coord_text_scale)
        self.coord_text_scale_button.clicked.connect(self.on_default_coord_text_scale)

        self.coord_linewidth_edit.valueChanged.connect(self.on_coord_linewidth)
        self.coord_linewidth_button.clicked.connect(
            lambda: self.coord_linewidth_edit.setValue(COORD_LINEWIDTH))

        self.horizontal_legend_checkbox.clicked.connect(self.on_horizontal_legend)
        self.above_range_checkbox.clicked.connect(self.on_out_of_range_colors)
        self.below_range_checkbox.clicked.connect(self.on_out_of_range_colors)
        self.above_range_color_edit.clicked.connect(self.on_above_range_color)
        self.below_range_color_edit.clicked.connect(self.on_below_range_color)
        self.legend_text_color_edit.clicked.connect(self.on_legend_text_color)
        self.legend_background_color_edit.clicked.connect(self.on_legend_background_color)
        self.legend_text_color_auto_checkbox.clicked.connect(self.on_legend_style)
        self.legend_text_shadow_checkbox.clicked.connect(self.on_legend_style)
        self.legend_background_checkbox.clicked.connect(self.on_legend_style)
        self.legend_length_edit.valueChanged.connect(self.on_legend_style)
        self.legend_bar_ratio_edit.valueChanged.connect(self.on_legend_style)
        self.legend_swatch_size_edit.valueChanged.connect(self.on_legend_style)
        self.legend_swatch_gap_edit.valueChanged.connect(self.on_legend_style)
        self.legend_length_button.clicked.connect(
            lambda: self.legend_length_edit.setValue(LEGEND_LENGTH * 100.))
        self.legend_bar_ratio_button.clicked.connect(
            lambda: self.legend_bar_ratio_edit.setValue(LEGEND_BAR_RATIO * 100.))
        self.legend_swatch_size_button.clicked.connect(
            lambda: self.legend_swatch_size_edit.setValue(LEGEND_SWATCH_SIZE * 100.))
        self.legend_swatch_gap_button.clicked.connect(
            lambda: self.legend_swatch_gap_edit.setValue(LEGEND_SWATCH_GAP * 100.))
        self.min_visible_checkbox.clicked.connect(self.on_min_max_visible)
        self.max_visible_checkbox.clicked.connect(self.on_min_max_visible)

        self.edges_visible_checkbox.clicked.connect(self.on_edges_visible)
        self.edges_black_checkbox.clicked.connect(self.on_edges_black)

        self.animation_time_edit.valueChanged.connect(self.on_animation)
        self.animation_frame_rate_edit.valueChanged.connect(self.on_animation)
        self.animation_time_button.clicked.connect(
            lambda: self.animation_time_edit.setValue(ANIMATION_TIME))
        self.animation_frame_rate_button.clicked.connect(
            lambda: self.animation_frame_rate_edit.setValue(ANIMATION_FRAME_RATE))

        self.magnify_edit.valueChanged.connect(self.on_magnify)
        self.magnify_edit.editingFinished.connect(self.on_magnify)

        self.clipping_min_button.clicked.connect(self.on_default_clipping_min)
        self.clipping_max_button.clicked.connect(self.on_default_clipping_max)

        #------------------------------------
        self._set_nastran_connections()
        self._set_other_connections()
        #------------------------------------

        self.user_formats_button.clicked.connect(self.on_user_formats)
        self.reload_formats_button.clicked.connect(self.on_reload_formats)
        self.reset_defaults_button.clicked.connect(self.on_reset_defaults)
        self.apply_button.clicked.connect(self.on_apply)
        self.ok_button.clicked.connect(self.on_ok)
        self.cancel_button.clicked.connect(self.on_cancel)
        # closeEvent

    def on_reset_defaults(self):
        """reset all of the preferences to their defaults"""
        # triggers on_font
        self.font_size_edit.setValue(FONT_SIZE)
        self.on_default_annotation_size()
        self.on_default_clipping_max()
        self.on_default_clipping_min()
        self.on_default_coord_scale()
        self.on_default_coord_text_scale()
        self.on_default_corner_text_size()

        self.magnify_edit.setValue(MAGNIFY)
        self.picker_size_edit.setValue(self._picker_size)

        self.highlight_opacity_edit.setValue(HIGHLIGHT_OPACITY)
        self.highlight_point_size_edit.setValue(HIGHLIGHT_POINT_SIZE)
        self.nan_opacity_edit.setValue(NAN_OPACITY)
        self.parallel_projection_checkbox.setChecked(USE_PARALLEL_PROJECTION)
        self.trackball_camera_checkbox.setChecked(IS_TRACKBALL_CAMERA)
        self.lighting_pulldown.setCurrentText(LIGHTING)
        self.discrete_colors_checkbox.setChecked(IS_DISCRETE_COLORS)
        self.on_discrete_colors()
        self.legend_text_size_edit.setValue(LEGEND_TEXT_SIZE)
        self.colormap_pulldown.setCurrentText(DEFAULT_COLORMAP)
        self.coord_linewidth_edit.setValue(COORD_LINEWIDTH)
        self.animation_time_edit.setValue(ANIMATION_TIME)
        self.animation_frame_rate_edit.setValue(ANIMATION_FRAME_RATE)
        for checkbox in (self.min_visible_checkbox, self.max_visible_checkbox,
                         self.edges_visible_checkbox, self.edges_black_checkbox):
            checkbox.setChecked(True)
        for checkbox in (self.horizontal_legend_checkbox,
                         self.above_range_checkbox, self.below_range_checkbox):
            checkbox.setChecked(False)
        self.above_range_color_float, self.above_range_color_int = check_color(ABOVE_RANGE_COLOR)
        self.below_range_color_float, self.below_range_color_int = check_color(BELOW_RANGE_COLOR)
        set_pushbutton_color(self.above_range_color_edit, self.above_range_color_int)
        set_pushbutton_color(self.below_range_color_edit, self.below_range_color_int)
        # legend style; pushed to the settings by on_legend_style below
        self.legend_text_color_float, self.legend_text_color_int = check_color(LEGEND_TEXT_COLOR)
        self.legend_background_color_float, self.legend_background_color_int = check_color(
            LEGEND_BACKGROUND_COLOR)
        set_pushbutton_color(self.legend_text_color_edit, self.legend_text_color_int)
        set_pushbutton_color(self.legend_background_color_edit, self.legend_background_color_int)
        for widget, value in ((self.legend_text_color_auto_checkbox, LEGEND_TEXT_COLOR_AUTO),
                              (self.legend_text_shadow_checkbox, LEGEND_TEXT_SHADOW),
                              (self.legend_background_checkbox, USE_LEGEND_BACKGROUND)):
            widget.blockSignals(True)
            widget.setChecked(value)
            widget.blockSignals(False)
        for widget, value in ((self.legend_length_edit, LEGEND_LENGTH * 100.),
                              (self.legend_bar_ratio_edit, LEGEND_BAR_RATIO * 100.),
                              (self.legend_swatch_size_edit, LEGEND_SWATCH_SIZE * 100.),
                              (self.legend_swatch_gap_edit, LEGEND_SWATCH_GAP * 100.)):
            widget.blockSignals(True)
            widget.setValue(value)
            widget.blockSignals(False)
        #self.highlight_line_width_edit.setValue(HIGHLIGHT_LINE_WIDTH)

        self.background_color1_float = BACKGROUND_COLOR
        self.background_color2_float = BACKGROUND_COLOR2
        self.highlight_color_float = HIGHLIGHT_COLOR
        self.corner_text_color_float = CORNER_TEXT_COLOR
        self.annotation_color_float = ANNOTATION_COLOR
        self.shear_moment_torque_color_float = SHEAR_MOMENT_TORQUE_COLOR

        self.gradient_scale_checkbox.setChecked(True)
        self.on_gradient_scale()
        self.corner_coord_checkbox.setChecked(True)
        self.show_ruler_checkbox.blockSignals(True)
        self.show_ruler_checkbox.setChecked(SHOW_RULER)
        self.show_ruler_checkbox.blockSignals(False)
        self.ruler_units_edit.blockSignals(True)
        self.ruler_units_edit.setText(RULER_UNITS)
        self.ruler_units_edit.blockSignals(False)
        for widget, value in ((self.ruler_width_edit, RULER_WIDTH * 100.),
                              (self.ruler_divisions_edit, RULER_DIVISIONS),
                              (self.ruler_font_size_edit, RULER_FONT_SIZE)):
            widget.blockSignals(True)
            widget.setValue(value)
            widget.blockSignals(False)
        self._set_ruler_controls_enabled(SHOW_RULER)

        self.background_color1_int = tuple([round(val * 255) for val in BACKGROUND_COLOR])
        self.background_color2_int = tuple([round(val * 255) for val in BACKGROUND_COLOR2])
        self.highlight_color_int = tuple([round(val * 255) for val in HIGHLIGHT_COLOR])
        self.corner_text_color_int = tuple([round(val * 255) for val in CORNER_TEXT_COLOR])
        self.annotation_color_int = tuple([round(val * 255) for val in ANNOTATION_COLOR])
        self.shear_moment_torque_color_int = tuple([round(val * 255) for val in SHEAR_MOMENT_TORQUE_COLOR])

        set_pushbutton_color(self.corner_text_color_edit, self.corner_text_color_int)
        set_pushbutton_color(self.highlight_color_edit, self.highlight_color_int)
        self.nan_color_float, self.nan_color_int = check_color(NAN_COLOR)
        set_pushbutton_color(self.nan_color_edit, self.nan_color_int)
        set_pushbutton_color(self.background_color_edit, self.background_color1_int)
        set_pushbutton_color(self.background_color2_edit, self.background_color2_int)
        set_pushbutton_color(self.annotation_color_edit, self.annotation_color_int)
        #set_pushbutton_color(self.shear_moment_torque_color_edit, self.shear_moment_torque_color_int)
        for fmt, checkbox in self.format_checkboxes.items():
            checkbox.setChecked(self._format_defaults[fmt] or fmt == 'nastran')

        # all the nastran flags default to True
        for key in NASTRAN_CHECKBOXES:
            getattr(self, f'{key}_checkbox').setChecked(True)
        self.update_nastran_element_types()
        self.nastran_version_pulldown.setCurrentIndex(0)  # Guess
        self.nastran_real_modes_to_include_edit.setText(modes_to_str(None))
        self.nastran_complex_modes_to_include_edit.setText(modes_to_str(None))
        self.caero_color_float, self.caero_color_int = check_color(CAERO_COLOR)
        self.rbe_line_color_float, self.rbe_line_color_int = check_color(RBE_LINE_COLOR)
        self.plotel_color_float, self.plotel_color_int = check_color(PLOTEL_COLOR)
        set_pushbutton_color(self.caero_color_edit, self.caero_color_int)
        set_pushbutton_color(self.rbe_line_color_edit, self.rbe_line_color_int)
        set_pushbutton_color(self.plotel_color_edit, self.plotel_color_int)

        if self.win_parent is not None:
            settings: Settings = self.settings
            settings.reset_settings(resize=False, reset_dim_max=False)
            if hasattr(self.win_parent, 'reset_window_visibility'):
                # Application Log, Python Console, Results sidebar, toolbars
                self.win_parent.reset_window_visibility()

            # push the reset values to the actors
            self.win_parent.on_set_edge_visibility(settings.is_edges_visible, render=False)
            self.win_parent.on_set_edge_color(settings.is_edges_black, render=False)
            self.on_min_max_visible()
            self.on_horizontal_legend()
            self.on_out_of_range_colors()
            self.on_legend_style()
            self.on_ruler()
            settings.set_coord_linewidth(settings.coord_linewidth, render=False)

            settings.set_highlight_color(self.highlight_color_float, render=False)
            settings.set_nan_color(NAN_COLOR, NAN_OPACITY, render=False)
            settings.set_corner_text_color(self.corner_text_color_float, render=False)
            settings.set_background_color(self.background_color1_float, render=False)
            settings.set_background_color2(self.background_color2_float, render=True)
        self.on_apply()

    def on_units_model_in(self):
        text = get_combo_box_text(self.units_model_pulldown)
        units_model_in_sline0 = text.split('-')
        units_model_in_sline = [''] * 4
        units_model_in_sline[:len(units_model_in_sline0)] = units_model_in_sline0
        if self.win_parent is not None:
            settings: Settings = self.settings
            other_settings = settings.other_settings
            assert len(units_model_in_sline) == len(other_settings.units_model_in)
            #print(f'on_units_model_in: units_model_in_sline={units_model_in_sline}')
            other_settings.units_model_in = tuple(units_model_in_sline)

    def on_unit(self, name: str) -> None:
        pulldown = getattr(self, f'{name}_pulldown')
        text = get_combo_box_text(pulldown)
        if self.win_parent is not None:
            settings: Settings = self.settings
            other_settings = settings.other_settings
            setattr(other_settings, f'units_{name}', text)
            #print(f'set units_{name} = {text}')

    @property
    def settings(self) -> Settings:
        return self.win_parent.settings

    @property
    def nastran_settings(self) -> NastranSettings:
        return self.settings.nastran_settings

    def on_nastran_version(self) -> None:
        version = get_combo_box_text(self.nastran_version_pulldown).lower()
        # iversion = self.nastran_version_pulldown.currentIndex()
        # version = NASTRAN_VERSIONS[iversion].lower()
        self.nastran_settings.version = version

    # def on_nastran_is_shell_mcids2(self):
    #     """set the nastran properties preferences"""
    #     is_checked = self.nastran_is_shell_mcid_checkbox.isChecked()
    #     if self.win_parent is not None:
    #         self.nastran_settings.is_shell_mcids = is_checked

    def on_font(self, value=None):
        """update the font for the current window"""
        if value in (0, None):
            value = self.font_size_edit.value()
        font = make_font(value, is_bold=False)
        self.setFont(font)
        bold_font = make_font(value, is_bold=True)

        bold_labels = [
            self.nastran_label, self.nastran_results_label,
            self.nastran_actors_label,
            self.cart3d_fluent_label, self.units_label,
        ]
        if IS_SMT:
            bold_labels.append(self.shear_moment_torque_label)
        for label in bold_labels:
            label.setFont(bold_font)
        for groups in self._general_group_columns + self._legend_group_columns:
            _align_group_boxes(groups)

    def on_annotation_size(self, value=None) -> None:
        """update the annotation size"""
        if value is None:
            value = int(self.annotation_size_edit.text())
        self._annotation_size = value
        # self.on_apply(force=True)
        # self.min_edit.setText(func_str(self._default_min))
        # self.min_edit.setStyleSheet(QLINEEDIT_GOOD)
        self.update_annotation_size_color()

    def update_annotation_size_color(self) -> None:
        if self.win_parent is not None:
            self.settings.set_annotation_size_color(
                size=self._annotation_size,
                color=self.annotation_color_float)

    def on_gradient_scale(self):
        is_checked = self.gradient_scale_checkbox.isChecked()
        self.background_color2_label.setEnabled(is_checked)
        self.background_color2_edit.setEnabled(is_checked)
        if self.win_parent is not None:
            self.settings.set_gradient_background(use_gradient_background=is_checked)

    def on_corner_coord(self):
        is_checked = self.corner_coord_checkbox.isChecked()
        if self.win_parent is not None:
            self.win_parent.set_corner_axis_visiblity(is_checked, render=True)

    def on_annotation_color(self):
        rgb_color_ints = self.annotation_color_int
        title = "Choose an annotation color"
        passed, rgb_color_ints, rgb_color_floats = self.on_color(
            self.annotation_color_edit, rgb_color_ints, title)
        if passed:
            self.annotation_color_int = rgb_color_ints
            self.annotation_color_float = rgb_color_floats
            self.update_annotation_size_color()

    def on_background_color(self):
        """ Choose a background color"""
        title = "Choose a primary background color"
        rgb_color_ints = self.background_color_int
        color_edit = self.background_color_edit
        func_name = 'set_background_color'
        passed, rgb_color_ints, rgb_color_floats = self._load_color(
            title, color_edit, rgb_color_ints, func_name)
        if passed:
            self.background_color_int = rgb_color_ints
            self.background_color_float = rgb_color_floats

    def on_background_color2(self):
        """ Choose a background color"""
        title = "Choose a secondary background color"
        rgb_color_ints = self.background_color2_int
        color_edit = self.background_color2_edit
        func_name = 'set_background_color2'
        passed, rgb_color_ints, rgb_color_floats = self._load_color(
            title, color_edit, rgb_color_ints, func_name)
        if passed:
            self.background_color2_int = rgb_color_ints
            self.background_color2_float = rgb_color_floats

    def on_caero_color(self) -> None:
        """ Choose a CAERO color"""
        title = "Choose a default CAERO color"
        rgb_color_ints = self.caero_color_int
        color_edit = self.caero_color_edit
        func_name = 'set_caero_color'
        passed, rgb_color_ints, rgb_color_floats = self._load_nastran_color(
            title, color_edit, rgb_color_ints, func_name)
        if passed:
            self.caero_color_int = rgb_color_ints
            self.caero_color_float = rgb_color_floats

    def on_rbe_line_color(self) -> None:
        """ Choose an RBE color"""
        title = "Choose a default RBE2/RBE3 line color"
        rgb_color_ints = self.rbe_line_color_int
        color_edit = self.rbe_line_color_edit
        func_name = 'set_rbe_line_color'
        passed, rgb_color_ints, rgb_color_floats = self._load_nastran_color(
            title, color_edit, rgb_color_ints, func_name)
        if passed:
            self.rbe_line_color_int = rgb_color_ints
            self.rbe_line_color_float = rgb_color_floats

    def on_plotel_color(self) -> None:
        """ Choose an RBE color"""
        title = "Choose a default PLOTEL line color"
        rgb_color_ints = self.plotel_color_int
        color_edit = self.plotel_color_edit
        func_name = 'set_plotel_color'
        passed, rgb_color_ints, rgb_color_floats = self._load_nastran_color(
            title, color_edit, rgb_color_ints, func_name)
        if passed:
            self.plotel_color_int = rgb_color_ints
            self.plotel_color_float = rgb_color_floats

    def on_highlight_color(self) -> None:
        """ Choose a highlight color"""
        title = "Choose a highlight color"
        rgb_color_ints = self.highlight_color_int
        color_edit = self.highlight_color_edit
        func_name = 'set_highlight_color'
        passed, rgb_color_ints, rgb_color_floats = self._load_color(
            title, color_edit, rgb_color_ints, func_name)
        if passed:
            self.highlight_color_int = rgb_color_ints
            self.highlight_color_float = rgb_color_floats

    def on_nan_color(self) -> None:
        """Choose the color of elements/nodes without a value (NaN)"""
        title = 'Choose the color of elements/nodes without a value'
        passed, rgb_color_ints, rgb_color_floats = self._load_color(
            title, self.nan_color_edit, self.nan_color_int, 'set_nan_color')
        if passed:
            self.nan_color_int = rgb_color_ints
            self.nan_color_float = rgb_color_floats

    def on_nan_opacity(self, value=None) -> None:
        if value is None:
            value = self.nan_opacity_edit.value()
        self._nan_opacity = value
        if self.win_parent is not None:
            self.settings.set_nan_opacity(value)

    def on_highlight_opacity(self, value=None):
        if value is None:
            value = self.highlight_opacity_edit.value()
        self._highlight_opacity = value
        if self.win_parent is not None:
            self.settings.set_highlight_opacity(value)

    def on_highlight_point_size(self, value=None):
        if value is None:
            value = self.highlight_point_size_edit.value()
        self._highlight_point_size = value
        if self.win_parent is not None:
            self.settings.set_highlight_point_size(value)

    def on_corner_text_color(self) -> None:
        """Choose a corner text color"""
        rgb_color_ints = self.corner_text_color_int
        title = "Choose a corner text color"
        passed, rgb_color_ints, rgb_color_floats = self.on_color(
            self.corner_text_color_edit, rgb_color_ints, title)
        if passed:
            self.corner_text_color_int = rgb_color_ints
            self.corner_text_color_float = rgb_color_floats
            if self.win_parent is not None:
                self.settings.set_corner_text_color(rgb_color_floats)

    def on_default_corner_text_size(self):
        self.corner_text_size_edit.setValue(self._default_corner_text_size)
        self.on_corner_text_size(self._default_corner_text_size)

    def on_corner_text_size(self, value=None):
        if value is None:
            value = self.corner_text_size_edit.value()
        self._corner_text_size = value
        if self.win_parent is not None:
            self.settings.set_corner_text_size(value)

    def _load_nastran_color(self, title: str, color_edit: QPushButtonColor,
                            rgb_color_ints: tuple[int, int, int],
                            func_name: str):
        """helper method for nastran colors"""
        passed, rgb_color_ints, rgb_color_floats = self.on_color(
            color_edit, rgb_color_ints, title)
        if passed:
            if self.win_parent is not None:
                settings = self.settings.nastran_settings
                func_color = getattr(settings, func_name)
                func_color(rgb_color_floats)
        return passed, rgb_color_ints, rgb_color_floats

    def _load_color(self, title: str, color_edit: QPushButtonColor,
                    rgb_color_ints: tuple[int, int, int],
                    func_name: str):
        """helper method for ``on_background_color`` and ``on_background_color2``"""
        passed, rgb_color_ints, rgb_color_floats = self.on_color(
            color_edit, rgb_color_ints, title)
        if passed:
            if self.win_parent is not None:
                settings = self.settings
                func_color = getattr(settings, func_name)
                func_color(rgb_color_floats)
        return passed, rgb_color_ints, rgb_color_floats

    def on_color(self, color_edit: QPushButtonColor,
                 rgb_color_ints: tuple[int, int, int],
                 title: str) -> tuple[bool, tuple[int, int, int], Any]:
        """pops a color dialog"""
        col = QColorDialog.getColor(QtGui.QColor(*rgb_color_ints), self,
                                    title)
        if not col.isValid():
            return False, rgb_color_ints, None

        color_float: list[float] = col.getRgbF()[:3]
        color_int = tuple([int(colori * 255) for colori in color_float])

        assert isinstance(color_float[0], float), color_float
        assert isinstance(color_int[0], int), color_int

        set_pushbutton_color(color_edit, color_int)
        return True, color_int, color_float

    def on_picker_size(self) -> None:
        self._picker_size = float_locale(self.picker_size_edit.text())
        if self.win_parent is not None:
            self.win_parent.element_picker_size = self._picker_size / 100.
        #self.on_apply(force=True)

    def on_parallel_projection(self) -> None:
        """set the nastran properties preferences"""
        is_checked = self.parallel_projection_checkbox.isChecked()
        if self.win_parent is not None:
            self.settings.set_parallel_projection(is_checked)

    def on_lighting(self, lighting: str) -> None:
        """sets the lighting ('shaded', 'auto', 'flat')"""
        self._lighting = lighting
        if self.win_parent is not None:
            self.settings.set_lighting(lighting)

    def on_discrete_colors(self) -> None:
        """sets the fringe to bands (checked) or a smooth blend"""
        is_checked = self.discrete_colors_checkbox.isChecked()
        self._is_discrete_colors = is_checked
        if self.win_parent is not None:
            self.settings.set_discrete_colors(is_checked)

    def on_legend_text_size(self, text_size: int) -> None:
        """sets the legend font size (0: auto)"""
        self._legend_text_size = text_size
        if self.win_parent is not None:
            self.settings.set_legend_text_size(text_size)

    def on_colormap(self, colormap: str) -> None:
        """sets the color map of the results that use Default"""
        self._colormap = colormap
        if self.win_parent is not None:
            self.settings.set_colormap(colormap)

    def on_trackball_camera(self) -> None:
        """set the nastran properties preferences"""
        is_checked = self.trackball_camera_checkbox.isChecked()
        if self.win_parent is not None:
            self.settings.set_trackball_camera(is_checked)

    def on_magnify(self, value=None) -> None:
        if value is None:
            value = self.magnify_edit.value()
        self._magnify = value
        if self.win_parent is not None:
            self.settings.set_magnify(value)

    #---------------------------------------------------------------------------
    def on_coord_scale(self, value=None) -> None:
        if value is None:
            value = self.coord_scale_edit.value()
        self._coord_scale = value
        if self.win_parent is not None:
            self.settings.set_coord_scale(value / 100.)

    def on_coord_linewidth(self, value: Optional[float]=None) -> None:
        """sets the axis line width of the model coordinate systems"""
        if value is None:
            value = self.coord_linewidth_edit.value()
        self._coord_linewidth = value
        if self.win_parent is not None:
            self.settings.set_coord_linewidth(value)

    def _set_ruler_controls_enabled(self, is_enabled: bool) -> None:
        """Enables/disables the ruler options when Show Ruler is toggled"""
        for widget in (self.ruler_units_label, self.ruler_units_edit,
                       self.ruler_width_label, self.ruler_width_edit,
                       self.ruler_width_button,
                       self.ruler_divisions_label, self.ruler_divisions_edit,
                       self.ruler_divisions_button,
                       self.ruler_font_size_label, self.ruler_font_size_edit,
                       self.ruler_font_size_button):
            widget.setEnabled(is_enabled)

    def on_ruler(self, *unused_args) -> None:
        """shows/hides the physical ruler and updates its options"""
        self._show_ruler = self.show_ruler_checkbox.isChecked()
        self._ruler_units = self.ruler_units_edit.text().strip()
        self._ruler_width = self.ruler_width_edit.value() / 100.
        self._ruler_divisions = self.ruler_divisions_edit.value()
        self._ruler_font_size = self.ruler_font_size_edit.value()
        self._set_ruler_controls_enabled(self._show_ruler)
        if self.win_parent is not None:
            self.settings.set_ruler(
                show=self._show_ruler,
                units=self._ruler_units,
                width=self._ruler_width,
                divisions=self._ruler_divisions,
                font_size=self._ruler_font_size)

    def on_horizontal_legend(self) -> None:
        """puts the legend along the top (checked) or the right side"""
        is_horizontal = self.horizontal_legend_checkbox.isChecked()
        self._is_horizontal_scalar_bar = is_horizontal
        if self.win_parent is not None:
            self.settings.is_horizontal_scalar_bar = is_horizontal
            self.win_parent.scalar_bar.update_position(is_horizontal=is_horizontal)
            self.win_parent.vtk_interactor.Render()

    def on_above_range_color(self) -> None:
        """picks the color for values above the legend max"""
        passed, color_int, color_float = self.on_color(
            self.above_range_color_edit, self.above_range_color_int, 'Choose an above max color')
        if passed:
            self.above_range_color_int = color_int
            self.above_range_color_float = color_float
            self.on_out_of_range_colors()

    def on_below_range_color(self) -> None:
        """picks the color for values below the legend min"""
        passed, color_int, color_float = self.on_color(
            self.below_range_color_edit, self.below_range_color_int, 'Choose a below min color')
        if passed:
            self.below_range_color_int = color_int
            self.below_range_color_float = color_float
            self.on_out_of_range_colors()

    def on_out_of_range_colors(self) -> None:
        """applies the above max/below min legend colors"""
        self._use_above_range_color = self.above_range_checkbox.isChecked()
        self._use_below_range_color = self.below_range_checkbox.isChecked()
        if self.win_parent is not None:
            self.settings.set_out_of_range_colors(
                self._use_above_range_color, self.above_range_color_float,
                self._use_below_range_color, self.below_range_color_float)

    def on_legend_text_color(self) -> None:
        """picks the legend title/label color"""
        passed, color_int, color_float = self.on_color(
            self.legend_text_color_edit, self.legend_text_color_int, 'Choose a legend text color')
        if passed:
            self.legend_text_color_int = color_int
            self.legend_text_color_float = color_float
            # an explicit color wins over Auto
            self.legend_text_color_auto_checkbox.setChecked(False)
            self.on_legend_style()

    def on_legend_background_color(self) -> None:
        """picks the legend background box color"""
        passed, color_int, color_float = self.on_color(
            self.legend_background_color_edit, self.legend_background_color_int,
            'Choose a legend background color')
        if passed:
            self.legend_background_color_int = color_int
            self.legend_background_color_float = color_float
            self.on_legend_style()

    def on_legend_style(self, *unused_args) -> None:
        """applies the legend text color/shadow, length, bar width, and background"""
        self._legend_text_color_auto = self.legend_text_color_auto_checkbox.isChecked()
        self._legend_text_shadow = self.legend_text_shadow_checkbox.isChecked()
        self._use_legend_background = self.legend_background_checkbox.isChecked()
        self._legend_length = self.legend_length_edit.value() / 100.
        self._legend_bar_ratio = self.legend_bar_ratio_edit.value() / 100.
        self._legend_swatch_size = self.legend_swatch_size_edit.value() / 100.
        self._legend_swatch_gap = self.legend_swatch_gap_edit.value() / 100.
        if self.win_parent is not None:
            self.settings.set_legend_style(
                text_color=self.legend_text_color_float,
                text_color_auto=self._legend_text_color_auto,
                text_shadow=self._legend_text_shadow,
                length=self._legend_length,
                bar_ratio=self._legend_bar_ratio,
                use_background=self._use_legend_background,
                background_color=self.legend_background_color_float,
                swatch_size=self._legend_swatch_size,
                swatch_gap=self._legend_swatch_gap)
        if self._legend_text_color_auto:
            self._set_auto_legend_text_color_button()
        else:
            set_pushbutton_color(self.legend_text_color_edit, self.legend_text_color_int)

    def _set_auto_legend_text_color_button(self) -> None:
        """shows the legend text color Auto picked on the Text Color button"""
        if self.win_parent is None:
            return
        rgb = self.win_parent.scalar_bar.scalar_bar.GetLabelTextProperty().GetColor()
        set_pushbutton_color(self.legend_text_color_edit,
                             tuple(int(round(value * 255)) for value in rgb))

    def on_min_max_visible(self) -> None:
        """shows/hides the min/max value labels"""
        self._is_min_visible = self.min_visible_checkbox.isChecked()
        self._is_max_visible = self.max_visible_checkbox.isChecked()
        if self.win_parent is None:
            return
        settings = self.settings
        settings.is_min_visible = self._is_min_visible
        settings.is_max_visible = self._is_max_visible
        # the labels only exist (and are only shown) when a fringe is plotted
        if self.win_parent.min_max_actors and self.win_parent.icase_fringe is not None:
            for actor, is_visible in zip(self.win_parent.min_max_actors,
                                         (self._is_min_visible, self._is_max_visible)):
                actor.SetVisibility(is_visible)
                actor.Modified()
            self.win_parent.vtk_interactor.Render()

    def on_edges_visible(self) -> None:
        """shows/hides the model edges"""
        self._is_edges_visible = self.edges_visible_checkbox.isChecked()
        if self.win_parent is not None:
            self.win_parent.on_set_edge_visibility(self._is_edges_visible)

    def on_edges_black(self) -> None:
        """sets the edges to black (checked) or the fringe color"""
        self._is_edges_black = self.edges_black_checkbox.isChecked()
        if self.win_parent is not None:
            self.win_parent.on_set_edge_color(self._is_edges_black)

    def on_animation(self) -> None:
        """sets the default animation time and frame rate"""
        self._animation_time = self.animation_time_edit.value()
        self._animation_frame_rate = self.animation_frame_rate_edit.value()
        if self.win_parent is not None:
            self.settings.animation_time = self._animation_time
            self.settings.animation_frame_rate = self._animation_frame_rate

    def on_default_coord_scale(self) -> None:
        self.coord_scale_edit.setValue(self._default_coord_scale)
        self.on_coord_scale(self._default_coord_scale)

    def on_coord_text_scale(self, value=None) -> None:
        if value is None:
            value = self.coord_text_scale_edit.value()
        self._coord_text_scale = value
        if self.win_parent is not None:
            self.settings.set_coord_text_scale(value / 100.)

    def on_default_coord_text_scale(self):
        self.coord_text_scale_edit.setValue(self._default_coord_text_scale)
        self.on_coord_text_scale(self._default_coord_text_scale)

    #---------------------------------------------------------------------------

    def on_default_annotation_size(self) -> None:
        self.annotation_size_edit.setValue(self._default_annotation_size)
        self.on_annotation_size(self._default_annotation_size)

    def on_default_clipping_min(self) -> None:
        self.clipping_min_edit.setText(func_str(self._default_clipping_min))
        self.clipping_min_edit.setStyleSheet(QLINEEDIT_GOOD)

    def on_default_clipping_max(self) -> None:
        self.clipping_max_edit.setText(func_str(self._default_clipping_max))
        self.clipping_max_edit.setStyleSheet(QLINEEDIT_GOOD)

    def on_validate(self) -> bool:
        font_size_value, flag0 = check_float(self.font_size_edit)
        annotation_size_value, flag1 = check_float(self.annotation_size_edit)

        assert isinstance(self.annotation_color_float[0], float), self.annotation_color_float
        assert isinstance(self.annotation_color_int[0], int), self.annotation_color_int
        picker_size_value, flag2 = check_float(self.picker_size_edit)

        clipping_min_value, flag3 = check_float(self.clipping_min_edit)
        clipping_max_value, flag4 = check_float(self.clipping_max_edit)

        cart3d_fluent_include, flag5 = check_tuple_ints(self.cart3d_fluent_regions_include)
        cart3d_fluent_remove, flag6 = check_tuple_ints(self.cart3d_fluent_regions_remove)
        is_regions = len(cart3d_fluent_include) and len(cart3d_fluent_remove)
        if is_regions and ([flag5, flag6]):
            # warn: include and remove are both defined (this doesn't fail validation)
            self.cart3d_fluent_regions_include.setStyleSheet(QLINEEDIT_ERROR)
            self.cart3d_fluent_regions_remove.setStyleSheet(QLINEEDIT_ERROR)

        sref_value, flag10 = check_float_positive(self.sref_edit)
        cref_value, flag11 = check_float_positive(self.cref_edit)
        bref_value, flag12 = check_float_positive(self.bref_edit)

        xref_value, flag13 = check_float(self.xref_edit)
        yref_value, flag14 = check_float(self.yref_edit)
        zref_value, flag15 = check_float(self.zref_edit)
        pref_value, flag18 = check_float_positive(self.acoustic_reference_pressure_edit)

        nastran_real_modes_to_include, flag16 = check_tuple_ints(self.nastran_real_modes_to_include_edit)
        nastran_complex_modes_to_include, flag17 = check_tuple_ints(self.nastran_complex_modes_to_include_edit)

        if all([flag0, flag1, flag2, flag3, flag4, flag5, flag6,
                flag10, flag11, flag12, flag13, flag14, flag15, flag16, flag17,
                flag18]):
            self._annotation_size = annotation_size_value
            self._picker_size = picker_size_value

            self.out_data['font_size'] = int(font_size_value)
            self.out_data['min_clip'] = min(clipping_min_value, clipping_max_value)
            self.out_data['max_clip'] = max(clipping_min_value, clipping_max_value)
            self.out_data['cart3d_fluent_include'] = cart3d_fluent_include
            self.out_data['cart3d_fluent_remove'] = cart3d_fluent_remove
            self.out_data['fluent_pressure_type'] = self.fluent_pressure_type_pulldown.currentText()

            self.out_data['nastran_real_modes_to_include'] = nastran_real_modes_to_include
            self.out_data['nastran_complex_modes_to_include'] = nastran_complex_modes_to_include

            self.out_data['sref'] = sref_value
            self.out_data['cref'] = cref_value
            self.out_data['bref'] = bref_value
            self.out_data['xyz_ref'] = [xref_value, yref_value, zref_value]
            self.out_data['acoustic_reference_pressure'] = pref_value
            if self.format_checkboxes:
                self.out_data['format_enabled'] = self.get_format_enabled()

            self.out_data['clicked_ok'] = True
            return True
        return False

    def on_apply(self, force: bool=False):
        passed = self.on_validate()

        if (passed or force) and self.win_parent is not None:
            self.settings.update(self.out_data)
            #self.win_parent.element_picker_size = self._picker_size / 100.
        if passed and self.win_parent is not None:
            self.win_parent.clipping_obj.apply_clipping(self.out_data)
            # live; Regions (Include)/(Remove) don't need a reload
            if self.win_parent.cfd_regions_obj is not None:
                self.win_parent.cfd_regions_obj.apply_settings()
            if self.format_checkboxes and hasattr(self.win_parent, 'update_formats'):
                self.win_parent.update_formats()
            if hasattr(self.win_parent, 'update_plugin_preferences'):
                self.win_parent.update_plugin_preferences()
            self.win_parent._save_settings()
        return passed

    def on_ok(self):
        passed = self.on_apply()
        if passed:
            self.close()
            #self.destroy()

    def on_cancel(self):
        self.out_data['close'] = True
        self.close()


def _make_group_box(title: str, rows: list[tuple[QWidget, ...]]) -> QGroupBox:
    """
    Makes a titled box with one (label, edit[, default_button]) row per tuple

    Notes
    -----
    Use _stack_group_boxes to line up the columns of several boxes.
    """
    grid = QGridLayout()
    for irow, widgets in enumerate(rows):
        for icol, widget in enumerate(widgets):
            grid.addWidget(widget, irow, icol)
    # an empty last column soaks up the spare width, so the labels
    # don't grow and the edits stay lined up from box to box
    grid.setColumnStretch(3, 1)
    group = QGroupBox(title)
    group.setLayout(grid)
    return group


def _stack_group_boxes(groups: list[QGroupBox]) -> QVBoxLayout:
    """stacks group boxes vertically and lines up their columns"""
    vbox = QVBoxLayout()
    for group in groups:
        vbox.addWidget(group)
    vbox.addStretch()
    _align_group_boxes(groups)
    return vbox


def _align_group_boxes(groups: list[QGroupBox]) -> None:
    """
    Gives the group boxes shared label/edit/button column widths,
    so the edits line up from box to box

    Notes
    -----
    Call it again after a font change; the widths come from the sizeHints.
    The Default button column is reserved even in boxes without a button.
    """
    col_widths = [0, 0, 0]
    for group in groups:
        grid = group.layout()
        for irow in range(grid.rowCount()):
            for icol in range(3):
                item = grid.itemAtPosition(irow, icol)
                if item is not None:
                    col_widths[icol] = max(col_widths[icol],
                                           item.widget().sizeHint().width())
    for group in groups:
        for icol, width in enumerate(col_widths):
            group.layout().setColumnMinimumWidth(icol, width)


def create_shear_moment_torque_edits(
    parent,
    opacity: float, point_size, line_width,
    color: ColorInt, word: str='') -> tuple[QDoubleSpinBox, QDoubleSpinBox, QDoubleSpinBox, QPushButtonColor]:
    opacity_edit = create_opacity_edit(parent, opacity)
    opacity_edit.setToolTip(f'Sets the {word} opacity (0=invisible, 1=solid)')

    point_size_edit = create_point_size_edit(parent, point_size)
    point_size_edit.setToolTip(f'Sets the {word} node size')

    line_width_edit = create_line_width_edit(parent, line_width)
    line_width_edit.setToolTip(f'Sets the {word} line width')

    color_edit = QPushButtonColor(color)
    color_edit.setToolTip('Sets the shear-moment-torque color')

    return opacity_edit, point_size_edit, line_width_edit, color_edit


def create_point_size_edit(parent, value: float) -> QDoubleSpinBox:
    point_size_edit = QDoubleSpinBox(parent)
    point_size_edit.setValue(value)
    point_size_edit.setRange(POINT_SIZE_MIN, POINT_SIZE_MAX)
    point_size_edit.setDecimals(2)
    point_size_edit.setSingleStep(0.5)
    return point_size_edit


def create_line_width_edit(parent, value: float) -> QDoubleSpinBox:
    line_width_edit = QDoubleSpinBox(parent)
    line_width_edit.setValue(value)
    #line_width_edit.setRange(POINT_SIZE_MIN, POINT_SIZE_MAX)
    #line_width_edit.setDecimals(2)
    #line_width_edit.setSingleStep(0.25)
    return line_width_edit


def create_opacity_edit(parent, value: float) -> QDoubleSpinBox:
    opacity_edit = QDoubleSpinBox(parent)
    opacity_edit.setValue(value)
    opacity_edit.setRange(OPACITY_MIN, OPACITY_MAX)
    opacity_edit.setDecimals(2)
    opacity_edit.setSingleStep(0.05)
    return opacity_edit


def set_pushbutton_color(color_edit: QPushButtonColor,
                         color_tuple: tuple[int, int, int]) -> None:
    color_edit.setStyleSheet(
        "QPushButton {"
        "background-color: rgb(%s, %s, %s);" % tuple(color_tuple) +
        #"border:1px solid rgb(255, 170, 255); "
        "}")


def check_float(cell: QDoubleSpinBox | QLineEdit) -> tuple[Optional[float], bool]:
    """reads a float; an invalid value (e.g., a blank QLineEdit) flags the cell"""
    try:
        value = float_locale(cell.text())
    except ValueError:
        cell.setStyleSheet(QLINEEDIT_ERROR)
        return None, False
    cell.setStyleSheet(QLINEEDIT_GOOD)
    return value, True


def check_float_positive(cell: QDoubleSpinBox | QLineEdit) -> tuple[Optional[float], bool]:
    """reads a float > 0; an invalid value flags the cell"""
    value, is_passed = check_float(cell)
    if is_passed and value <= 0:
        cell.setStyleSheet(QLINEEDIT_ERROR)
        return None, False
    return value, is_passed


def check_label_float(cell) -> tuple[Optional[float], bool]:
    text = cell.text()
    try:
        value = eval_float_from_string(text)
        cell.setStyleSheet(QLINEEDIT_GOOD)
        return value, True
    except ValueError:
        cell.setStyleSheet(QLINEEDIT_ERROR)
        return None, False


def check_tuple_ints(cell: QLineEdit) -> tuple[tuple[int, ...], bool]:
    """
    Parameters
    ----------
    cell : QLineEdit
        the cell to pull string data from

    Returns
    -------
    tuple[int_values, bool]
        int_values : tuple[int, ...]
            the values in the cell
        success_flag : bool
            is the output valid

    Example
    -------
    '1,2,3,4' -> (1, 2, 3, 4)
    '1 2 3 4' -> (1, 2, 3, 4)
    '1:5 14:17' -> (1, 2, 3, 4, 5, 14, 15, 16, 17)
    '1:#'     -> All
    ' '       -> All
    1:10 20:# -> not supported
    """
    text = cell.text()
    text2 = text.replace(',', ' ').strip()
    if len(text2) == 0 or text2 == "1:#":
        cell.setStyleSheet(QLINEEDIT_GOOD)
        return tuple(), True

    try:
        values_array = parse_patran_syntax(text2, pound=None)
        cell.setStyleSheet(QLINEEDIT_GOOD)
        return tuple(values_array.tolist()), True
    except ValueError:
        cell.setStyleSheet(QLINEEDIT_ERROR)
        return tuple(), False


def modes_to_str(modes) -> str:
    """(1, 2, 3, 5) -> '1:3 5'; None/() -> '1:#' (all modes)"""
    if modes is None or len(modes) == 0:
        return '1:#'
    return write_patran_syntax(np.asarray(modes, dtype='int32')).strip()


def on_nastran(self: PreferencesWindow,
               result_name: str) -> None:
    """
    Auto-checks to verify result name is correct.
    Used for all Nastran settings, it's a lot less code.

    self = PreferencesWindow
    checkbox = self.nastran_displacement_checkbox
    result_name = displacement
    is_checked = True
    """
    #self.nastran_displacement_checkbox,
    checkbox: QCheckBox = getattr(self, f'nastran_{result_name}_checkbox')
    is_checked = checkbox.isChecked()
    self.update_nastran_element_types()
    if self.win_parent is not None:
        assert hasattr(self.nastran_settings, result_name), result_name
        setattr(self.nastran_settings, result_name, is_checked)


def main():  # pragma: no cover
    # kills the program when you hit Cntl+C from the command line
    # doesn't save the current state as presumably there's been an error
    import signal
    signal.signal(signal.SIGINT, signal.SIG_DFL)

    import sys
    # Someone is launching this directly
    # Create the QApplication
    app = QApplication(sys.argv)
    #The Main window
    data = {
        'font_size': 9,
        'use_startup_directory': True,
        'use_gradient_background': True,
        'background_color': (0., 0., 0.),  # black
        'background_color2': (1., 0., 1.),  # purple
        'coord_scale': 0.05,
        'coord_text_scale': 1.0,
        'show_corner_coord': False,
        'magnify': 5,

        'corner_text_size': 12,
        'corner_text_color': (0., 1., 0.),  # green

        'highlight_color': (1., 1., 0.),  # yellow
        'highlight_opacity': 0.8,
        'nan_color': (0.5, 0.5, 0.5),  # grey
        'nan_opacity': 0.3,
        'highlight_point_size': 10.0,

        'is_trackball_camera': True,
        'use_parallel_projection': True,
        'lighting': 'shaded',
        'is_discrete_colors': False,
        'legend_text_size': 14,
        'legend_text_color': (1., 1., 0.),  # yellow
        'legend_text_color_auto': False,
        'legend_text_shadow': False,
        'legend_length': 0.7,
        'legend_bar_ratio': 0.5,
        'use_legend_background': True,
        'legend_background_color': (0., 0., 0.),
        'colormap': 'jet',
        'annotation_color': (1., 0., 0.),  # red
        'annotation_size': 11,
        'picker_size': 10.,

        'nastran_caero_color': (0.2, 0.7, 0.4),
        'nastran_rbe_line_color': (0.5, 0.6, 0.7),
        'nastran_plotel_color': (0.5, 0.6, 0.7),
        'nastran_version': 'MSC',

        'min_clip': 0.,
        'max_clip': 10,

        'dim_max': 502.,
        #------------------------------------
        #other
        'cart3d_fluent_include': (),
        'cart3d_fluent_remove': (3,),
        'fluent_pressure_type': 'pressure',
        'sref': 1.0,
        'bref': 1.0,
        'cref': 1.0,
        'xyz_ref': [1.0, 0., 0.],
        'acoustic_reference_pressure': 2.0e-5,

        'units_model_in': ('in', 'lbf', 's', 'psi'),
        'units_length': 'in',
        #'units_area': 'in^2',
        'units_force': 'lbf',
        'units_moment': 'in-lbf',
        'units_pressure': 'psi',
        'units_stress': 'psi',
        'units_displacement': 'in',
        'units_velocity': 'in/s',
        'units_acceleration': 'in/s^2',
    }
    for name in NASTRAN_BOOL_KEYS:
        data[name] = True
    main_window = PreferencesWindow(data)
    main_window.show()
    # Enter the main loop
    app.exec_()


if __name__ == "__main__":  # pragma: no cover
    main()
