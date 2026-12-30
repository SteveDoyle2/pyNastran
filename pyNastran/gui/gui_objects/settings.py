"""
defines:
 - Settings(parent)
   - reset_settings(self)
   - load(self, settings)
   - save(self, settings)
   - on_increase_text_size(self)
   - on_decrease_font_size(self)
   - on_set_font_size(self, font_size, show_command=True)
   - set_annotation_size_color(self, size=None, color=None)
   - set_annotation_size(self, size, render=True)
   - set_annotation_color(self, color, render=True)
   - set_background_color_to_white(self)
   - set_background_color(self, color)
   - set_corner_text_color(self, color)
   - update_text_size(self, magnify=1.0)

 - repr_settings(settings)

"""
from __future__ import annotations
import os
import copy
import warnings
from typing import Optional, Any, TYPE_CHECKING
import numpy as np
from qtpy import QtGui

from pyNastran.gui.gui_objects.alt_geometry_storage import AltGeometry
from pyNastran.gui.gui_objects.coord_properties import CoordProperties
from pyNastran.gui.gui_objects.utils import get_setting
from pyNastran.gui.utils.colormaps import colormap_keys as COLORMAPS
from pyNastran.gui.utils.vtk.lighting import LIGHTING_MODES, update_actor_lighting
from pyNastran.gui.utils.vtk.screen_scale import update_screen_scaled_actors
from pyNastran.gui.utils.vtk.vtk_utils import update_axis_text_size
from pyNastran.utils import object_attributes  # object_stats

from pyNastran.gui.qt_files.colors import (
    BLACK_FLOAT, WHITE_FLOAT, GREY_FLOAT, ORANGE_FLOAT, HOT_PINK_FLOAT,
    RED_FLOAT,
    YELLOW_FLOAT, LIGHT_GREEN_FLOAT,
)
if TYPE_CHECKING:  # pragma: no cover
    from vtkmodules.vtkFiltersGeneral import vtkAxes
    from qtpy.QtCore import QSettings
    from pyNastran.gui.typing import ColorFloat
    from pyNastran.gui.main_window import MainWindow

from pyNastran.gui import (
    USE_NEW_TERMS_ as USE_NEW_TERMS)

USE_NEW_SIDEBAR = True


IS_WINDOWS = 'nt' in os.name

BACKGROUND_COLOR = GREY_FLOAT
BACKGROUND_COLOR2 = GREY_FLOAT

HIGHLIGHT_COLOR = ORANGE_FLOAT
# 'shaded', 'auto' (flat when a fringe is shown), 'flat'; see lighting.py
LIGHTING = 'shaded'
# legend/fringe: constant-color bands (Number of Colors) or a smooth blend
IS_DISCRETE_COLORS = False
# legend label font size in pixels (the title is 25% bigger); 0: VTK fits
# the text to the legend bar (very big or very small, depending on the bar)
LEGEND_TEXT_SIZE = 14
LEGEND_TEXT_SIZE_MIN = 0
LEGEND_TEXT_SIZE_MAX = 72
# legend colors for values outside min/max (off by default)
ABOVE_RANGE_COLOR = HOT_PINK_FLOAT
BELOW_RANGE_COLOR = (0.3, 0.3, 0.3)  # dark grey; NaN is white
# legend style (Preferences > Legend)
LEGEND_TEXT_COLOR = WHITE_FLOAT
# True: black text on a light background, white on a dark one
LEGEND_TEXT_COLOR_AUTO = True
LEGEND_TEXT_SHADOW = True
# fraction of the window the legend spans (height: vertical; width: horizontal)
LEGEND_LENGTH = 0.9
LEGEND_LENGTH_MIN = 0.2
LEGEND_LENGTH_MAX = 0.98
# fraction of the legend width taken by the color bar (VTK BarRatio)
LEGEND_BAR_RATIO = 0.375
LEGEND_BAR_RATIO_MIN = 0.05
LEGEND_BAR_RATIO_MAX = 1.0
# above/below range swatch size and gap as fractions of the legend bar length
LEGEND_SWATCH_SIZE = 0.05
LEGEND_SWATCH_SIZE_MIN = 0.01
LEGEND_SWATCH_SIZE_MAX = 0.25
LEGEND_SWATCH_GAP = 0.01
LEGEND_SWATCH_GAP_MIN = 0.0
LEGEND_SWATCH_GAP_MAX = 0.15
USE_LEGEND_BACKGROUND = False
LEGEND_BACKGROUND_COLOR = BLACK_FLOAT
HIGHLIGHT_OPACITY = 0.9
# fringe color of cells/nodes without a value (NaN); opacity 0 hides them
NAN_COLOR = (1., 1., 1.)  # white
NAN_OPACITY = 1.0
HIGHLIGHT_POINT_SIZE = 12.0
HIGHLIGHT_LINE_WIDTH = 5.0

SHEAR_MOMENT_TORQUE_COLOR = HOT_PINK_FLOAT
SHEAR_MOMENT_TORQUE_OPACITY = 0.9
SHEAR_MOMENT_TORQUE_POINT_SIZE = 12.0
SHEAR_MOMENT_TORQUE_LINE_WIDTH = 5.0

LINE_WIDTH_MIN = 0.1
LINE_WIDTH_MAX = 2000.

IS_TRACKBALL_CAMERA = True
USE_PARALLEL_PROJECTION = True
DEFAULT_COLORMAP = 'jet'
NFILES_TO_SAVE = 9
OPACITY_MIN = 0.1
OPACITY_MAX = 1.0

FONT_SIZE = 8
# the docked windows shown at startup (Window menu)
LOG_DOCK_VISIBLE = True
PYTHON_DOCK_VISIBLE = False
FONT_SIZE_MIN = 7
FONT_SIZE_MAX = 20

ANNOTATION_SIZE = 18
ANNOTATION_SIZE_MIN = 1
ANNOTATION_SIZE_MAX = 500
ANNOTATION_COLOR = BLACK_FLOAT

POINT_SIZE_MIN = 5.0
POINT_SIZE_MAX = 30.0

COORD_TEXT_SCALE = 0.5  # x COORD_TEXT_FONT_SIZE (28) -> 14 pixels
COORD_TEXT_SCALE_MIN = 0.1  # percent (Preferences)
COORD_TEXT_SCALE_MAX = 2000.  # percent (Preferences)

CORNER_TEXT_SIZE = 14
CORNER_TEXT_SIZE_MIN = 7
CORNER_TEXT_SIZE_MAX = 30
CORNER_TEXT_COLOR = BLACK_FLOAT

COORD_SCALE = 0.05  # fraction of the view height (constant on screen)
COORD_SCALE_MIN = 0.1  # percent (Preferences)
COORD_SCALE_MAX = 1000.  # percent (Preferences)
COORD_LINEWIDTH = 2.0  # pixels; the axis shafts of the model coordinate systems

SHOW_RULER = False
RULER_UNITS = ''
RULER_WIDTH = 0.30
RULER_WIDTH_MIN = 0.10
RULER_WIDTH_MAX = 0.70
RULER_DIVISIONS = 0  # 0 = Auto (4 or 5 matching 1-2-5)
RULER_DIVISIONS_MIN = 0
RULER_DIVISIONS_MAX = 20
RULER_FONT_SIZE = 14
RULER_FONT_SIZE_MIN = 8
RULER_FONT_SIZE_MAX = 36

MAGNIFY = 5
MAGNIFY_MIN = 1
MAGNIFY_MAX = 10

ANIMATION_FRAME_RATE = 30
ANIMATION_TIME = 2.0
TRAJECTORY_VEHICLE_AXES = 'x aft, y right, z up'
TRAJECTORY_CAMERA_MODE = 'Fixed'

PLOTEL_COLOR = RED_FLOAT
CAERO_COLOR = YELLOW_FLOAT
RBE_LINE_COLOR = LIGHT_GREEN_FLOAT
DISPLACEMENT_MODEL_SCALE = 0.1

NASTRAN_VERSIONS = ['Guess', 'MSC', 'NX', 'Optistruct']
NASTRAN_COLOR_KEYS = [
    'nastran_caero_color', 'nastran_rbe_line_color',
    'nastran_plotel_color',
]
NASTRAN_STR_KEYS = ['nastran_version', 'nastran_mass_scale',
                    'nastran_executable', 'nastran_run_args']
NASTRAN_BOOL_KEYS = [
    'nastran_create_coords',
    'nastran_is_properties',
    'nastran_is_element_quality',
    'nastran_is_bar_axes',
    'nastran_is_3d_bars', 'nastran_is_3d_bars_update',
    'nastran_is_mass_update',
    'nastran_is_constraints',
    'nastran_is_shell_mcids',
    'nastran_is_rbe',
    'nastran_is_aero',
    'nastran_is_plotel',

    'nastran_displacement', 'nastran_velocity',
    'nastran_acceleration', 'nastran_temperature',
    'nastran_eigenvector', 'nastran_eigenvector_complex',
    'nastran_spc_force', 'nastran_mpc_force',
    'nastran_applied_load', 'nastran_heat_flux',

    'nastran_stress', 'nastran_plate_stress', 'nastran_composite_plate_stress',
    'nastran_strain', 'nastran_plate_strain', 'nastran_composite_plate_strain',
    'nastran_rod_stress', 'nastran_bar_stress', 'nastran_beam_stress',
    'nastran_rod_strain', 'nastran_bar_strain', 'nastran_beam_strain',
    'nastran_spring_stress', 'nastran_solid_stress',
    'nastran_spring_strain', 'nastran_solid_strain',

    'nastran_force',
    'nastran_bar_force', 'nastran_beam_force', 'nastran_plate_force',
    'nastran_spring_force', 'nastran_gap_force', 'nastran_cbush_force',

    'nastran_grid_point_force', 'nastran_strain_energy',

    # --------------------------------------------------------------
    'nastran_show_caero_boxes',
    'nastran_show_caero_actor',
    #'nastran_show_control_surfaces',
    #'nastran_show_conm',
]
NASTRAN_KEYS = NASTRAN_BOOL_KEYS + NASTRAN_STR_KEYS + NASTRAN_COLOR_KEYS
NASTRAN_OPTIONAL_ARRAY_KEYS = [
    'nastran_real_modes_to_include',
    'nastran_complex_modes_to_include']

# what Fluent's 'Pressure' column holds (the header doesn't say):
#  - pressure: a dimensional (gauge) pressure in units_model_in[-1]
#  - cp: a pressure coefficient (nondimensional; no unit conversion)
FLUENT_PRESSURE_TYPES = ('pressure', 'cp')
OTHER_STRING_KEYS = [
    'fluent_pressure_type',
    'units_length', 'units_force', 'units_moment',
    'units_stress', 'units_pressure',
    'units_displacement',
    'units_velocity', 'units_acceleration',
]
OTHER_LIST_INT_KEYS = [
    'cart3d_fluent_include', 'cart3d_fluent_remove',]
OTHER_LIST_STR_KEYS = [
    'units_model_in', ]


class OtherSettings:
    def __init__(self, parent):
        """
        Creates the OtherSettings object
        """
        self.parent = parent
        self.reset_settings()

    def reset_settings(self) -> None:
        self.cart3d_fluent_include: tuple[int, ...] = ()
        self.cart3d_fluent_remove: tuple[int, ...] = ()
        self.fluent_pressure_type = 'pressure'
        self.sref = 1.0
        self.cref = 1.0
        self.bref = 1.0
        self.xyz_ref = np.array([0., 0., 0.])
        # SPL (dB) reference pressure in Pa (20 uPa = air); used when the
        # deck doesn't set PREFDB (FLSTCNT/PARAM)
        self.acoustic_reference_pressure = 2.0e-5
        #('in', 'lbf', 's', 'psi')
        self.units_model_in = ('unitless', '', '', '')
        self.units_length = 'in'
        #self.units_area = 'in^2'
        self.units_force = 'lbf'
        self.units_moment = 'in-lbf'
        self.units_stress = 'psi'
        self.units_pressure = 'psi'
        self.units_displacement = 'in'
        self.units_velocity = 'in/s'
        self.units_acceleration = 'in/s^2'

    def update(self, out_data: dict[str, Any]) -> None:
        """from preferences"""
        self.cart3d_fluent_include = out_data['cart3d_fluent_include']
        self.cart3d_fluent_remove = out_data['cart3d_fluent_remove']
        self.fluent_pressure_type = out_data['fluent_pressure_type']

        self.sref = out_data['sref']
        self.cref = out_data['cref']
        self.bref = out_data['bref']
        self.xyz_ref = out_data['xyz_ref']
        self.acoustic_reference_pressure = out_data['acoustic_reference_pressure']
        #self.units_model_in = out_data['units_model_in']
        #self.units_length = out_data['units_length']
        #self.units_area = out_data['units_area']
        #self.units_force  = out_data['units_force']
        #self.units_moment = out_data['units_moment']
        #self.units_stress = out_data['units_stress']
        #self.units_pressure = out_data['units_pressure']
        #self.units_displacement = out_data['units_displacement']
        #self.units_velocity = out_data['units_velocity']
        #self.units_acceleration = out_data['units_acceleration']

    def save(self, settings: QSettings) -> None:
        """save_json -> all keys"""
        data = self.add_settings_to_dict({})
        for key, value in data.items():
            # self.log.info(f'save other: key={key!r} value={value!r}')
            settings.setValue(key, value)

    def add_settings_to_dict(self, data: dict[str, Any]) -> dict[str, Any]:
        keys = object_attributes(self, mode='public', keys_to_skip=['parent'])
        for key in keys:
            # base, key2 = key.split('_', 1)
            value = getattr(self, key)
            data[key] = value
        return data

    def load_settings(self, settings: QSettings,
                      setting_keys: list[str]) -> None:
        # self.cart3d_fluent_include = ()
        # self.cart3d_fluent_remove = ()
        for key in OTHER_STRING_KEYS:
            default = getattr(self, key)
            value = _set_setting(
                self, settings, setting_keys, [key],
                default=default, save=False, auto_type=str)
            setattr(self, key, value)
        if self.fluent_pressure_type not in FLUENT_PRESSURE_TYPES:
            self.fluent_pressure_type = 'pressure'

        for key in OTHER_LIST_INT_KEYS:
            default = getattr(self, key)
            #print(key, default)
            value = _set_setting(
                self, settings, setting_keys, [key],
                default=default, save=False, auto_type=int)
            setattr(self, key, tuple(value))

        for key in OTHER_LIST_STR_KEYS:
            default = getattr(self, key)
            #print(key, default)
            value = _set_setting(
                self, settings, setting_keys, [key],
                default=default, save=False, auto_type=str)
            setattr(self, key, tuple(value))

        for key in ['sref', 'bref', 'cref', 'acoustic_reference_pressure']:
            default = getattr(self, key)
            value = get_setting(settings, setting_keys, [key], default,
                                auto_type=float)
            setattr(self, key, value)

        key = 'xyz_ref'
        default = getattr(self, key)
        value = get_setting(settings, setting_keys, [key], default,
                            auto_type=float)
        setattr(self, key, np.asarray(value))
        slot_key_length_defaults = [
            (self, 'xyz_ref', 3, np.array([0., 0., 0.]))
        ]
        check_length(slot_key_length_defaults)

    def __repr__(self) -> str:
        msg = '<OtherSettings>\n'
        keys = object_attributes(
            self, mode='public', keys_to_skip=['parent'])
        for key in keys:
            #if key.startswith('nastran'):
            #    raise RuntimeError(key)
            value = getattr(self, key)
            if isinstance(value, tuple):
                value = str(value)
            msg += '  %r = %r\n' % (key, value)
        return msg


class NastranSettings:
    def __init__(self, parent):
        """
        Creates the NastranSettings object
        """
        self.parent = parent
        self.reset_settings()

    def update(self, out_data: dict[str, Any]) -> None:
        """from preferences"""
        keys = list(out_data)
        keys.sort()
        if 'nastran_real_modes_to_include' not in out_data:
            warnings.warn(f'missing nastran_real_modes_to_include; allowed={keys}')
        elif len(out_data['nastran_real_modes_to_include']) == 0:
            self.real_modes_to_include = None
        else:
            self.real_modes_to_include = out_data['nastran_real_modes_to_include']

        if 'nastran_complex_modes_to_include' not in out_data:
            warnings.warn(f'missing nastran_complex_modes_to_include; allowed={keys}')
        elif len(out_data['nastran_complex_modes_to_include']) == 0:
            self.complex_modes_to_include = None
        else:
            self.complex_modes_to_include = out_data['nastran_complex_modes_to_include']

    def reset_settings(self):
        self.version = 'Guess'
        self.is_element_quality = True
        self.is_properties = True
        self.is_3d_bars = True
        self.is_3d_bars_update = True
        self.is_mass = True
        self.is_mass_update = True
        self.is_constraints = True
        self.create_coords = True
        self.is_bar_axes = True
        self.is_shell_mcids = True
        self.is_rbe = True
        self.is_aero = True
        self.is_plotel = True

        #---------------------------
        self.real_modes_to_include: Optional[np.ndarray] = None
        self.complex_modes_to_include: Optional[np.ndarray] = None

        self.stress = True
        self.spring_stress = True
        self.rod_stress = True
        self.bar_stress = True
        self.beam_stress = True
        self.plate_stress = True
        self.composite_plate_stress = True
        self.solid_stress = True

        self.strain = True
        self.spring_strain = True
        self.rod_strain = True
        self.bar_strain = True
        self.beam_strain = True
        self.plate_strain = True
        self.composite_plate_strain = True
        self.solid_strain = True

        self.force = True
        self.spring_force = True
        self.cbush_force = True
        self.gap_force = True
        self.bar_force = True
        self.beam_force = True
        self.plate_force = True

        self.eigenvector = True
        self.eigenvector_complex = True
        self.displacement = True
        self.velocity = True
        self.acceleration = True
        self.temperature = True

        self.spc_force = True
        self.mpc_force = True
        self.applied_load = True
        self.heat_flux = True

        self.strain_energy = True
        self.grid_point_force = True

        # ------------------------------------------------------
        # colors
        self.caero_color = CAERO_COLOR
        self.rbe_line_color = RBE_LINE_COLOR
        self.plotel_color = PLOTEL_COLOR

        # ------------------------------------------------------

        #: flips the nastran CAERO aeroboxes
        #:   False -> borders of CAEROs can be seen
        #:   True  -> individual aeroboxes can be seen
        self.show_caero_boxes = False

        self.show_caero_actor = True  # show the caero mesh

        #: how the masses (the 'conm2' actor) are drawn (Scale Masses)
        #:   ''  -> fixed-size points
        #:   'linear', 'sqrt', 'cbrt', 'log' -> spheres sized by mass
        #:   (see ``pyNastran.gui.utils.vtk.point_scaling.SCALES``)
        self.mass_scale = ''

        #: Run Nastran: the executable ('' -> 'nastran' on the PATH) and the
        #: keywords; the launcher must wait for the job (bat=no for NX on Windows)
        self.executable = ''
        self.run_args = 'scr=yes old=no bat=no'
        #self.show_control_surfaces = True
        #self.show_conm = True

    def add_settings_to_dict(self, data: dict[str, Any]) -> dict[str, Any]:
        for key in NASTRAN_KEYS:
            base, key2 = key.split('_', 1)
            data[key] = getattr(self, key2)
        return data

    def save(self, settings: QSettings) -> None:
        mydict = self.add_settings_to_dict({})
        for key, value in mydict.items():
            settings.setValue(key, value)

    def set_caero_color(self, color: ColorFloat, render: bool=True) -> None:
        """
        Set the CAEROx color

        Parameters
        ----------
        color : ColorFloat
            RGB values as floats
        """
        self.caero_color = color
        parent = self.parent
        if render:
            parent.vtk_interactor.Render()
        parent.log_command('self.settings.nastran_settings.set_caero_color(%s, %s, %s)' % color)

    def set_rbe_line_color(self, color: ColorFloat, render: bool=True) -> None:
        """
        Set the RBE2/RBE3 line color

        Parameters
        ----------
        color : ColorFloat
            RGB values as floats
        """
        self.rbe_line_color = color
        parent = self.parent
        if render:
            parent.vtk_interactor.Render()
        parent.log_command('self.settings.nastran_settings.set_rbe_line_color(%s, %s, %s)' % color)

    def set_plotel_color(self, color: ColorFloat, render: bool=True) -> None:
        """
        Set the PLOTEL line color

        Parameters
        ----------
        color : ColorFloat
            RGB values as floats
        """
        self.plotel_color = color
        parent = self.parent
        if render:
            parent.vtk_interactor.Render()
        parent.log_command('self.settings.nastran_settings.set_plotel_color(%s, %s, %s)' % color)

    def load_settings(self, settings: QSettings,
                      setting_keys: list[str]) -> None:
        """
        loads the settings from 'nastran_displacement' (or similar)
        and save it to 'nastran_settings.displacement'
        """
        # print('-----default------')
        # print(nastran_settings)
        for key in NASTRAN_BOOL_KEYS:
            # nastran_is_properties -> nastran, is_properties
            base, key2 = key.split('_', 1)

            # we get default from the nastran_settings
            default = getattr(self, key2)

            # pull it from the QSettings
            value = _set_setting(self, settings, setting_keys, [key],
                                 default, save=True, auto_type=bool)
            #print(f'key={key!r} key2={key2!r} default={default!r} value={value!r}')
            setattr(self, key2, value)

        for key in NASTRAN_STR_KEYS:
            base, key2 = key.split('_', 1)
            default = getattr(self, key2)
            value = _set_setting(self, settings, setting_keys, [key],
                                 default, save=True, auto_type=str)
            setattr(self, key2, value)

        for key in NASTRAN_COLOR_KEYS:
            # nastran_is_properties -> nastran, is_properties
            base, key2 = key.split('_', 1)

            # we get default from the nastran_settings
            default = getattr(self, key2)

            # pull it from the QSettings
            value = _set_setting(self, settings, setting_keys, [key],
                                 default, save=True, auto_type=float)
            #print(f'key={key!r} key2={key2!r} default={default!r} value={value!r}')
            setattr(self, key2, value)

        for key in NASTRAN_OPTIONAL_ARRAY_KEYS:
            # nastran_is_properties -> nastran, is_properties
            base, key2 = key.split('_', 1)

            # we get default from the nastran_settings
            default = getattr(self, key2)

            # pull it from the QSettings
            value = _set_setting(self, settings, setting_keys, [key],
                                 default, save=True, auto_type=int, allow_none=True)
            #print(f'key={key!r} key2={key2!r} default={default!r} value={value!r}')
            setattr(self, key2, value)


    def __repr__(self) -> str:
        msg = '<NastranSettings>\n'
        keys = object_attributes(self, mode='public', keys_to_skip=['parent'])
        for key in keys:
            if key.startswith('nastran'):
                raise RuntimeError(key)
            value = getattr(self, key)
            if isinstance(value, tuple):
                value = str(value)
            msg += f'  {key!r} = {value!r}\n'
        return msg


def _load_format_enabled(settings: QSettings,
                         setting_keys: list[str]) -> dict[str, bool]:
    """loads the {format: is_enabled} dictionary; bad values are skipped"""
    if 'format_enabled' not in setting_keys:
        return {}
    try:
        value = settings.value('format_enabled', {})
    except (TypeError, AttributeError):
        return {}
    if not isinstance(value, dict):
        return {}
    return {str(key): value_i for key, value_i in value.items()
            if isinstance(value_i, bool)}


class Settings:
    """storage class for various settings"""
    def __init__(self, parent: MainWindow):
        """
        Creates the Settings object

        Parameters
        ----------
        parent : MainWindow()
            used by the class to access the MainWindow
        """
        self.parent = parent
        self.recent_files = []
        #self.annotation_scale = 1.0

        self.reset_settings(resize=True, reset_dim_max=True)
        self.nastran_settings = NastranSettings(parent)
        self.other_settings = OtherSettings(parent)

    def update(self, out_data: dict[str, Any]) -> None:
        self.on_set_font_size(out_data['font_size'])
        self.nastran_settings.update(out_data)
        self.other_settings.update(out_data)
        if 'format_enabled' in out_data:
            self.format_enabled = dict(out_data['format_enabled'])
        # self.set_annotation_size_color(self._annotation_size)

    def reset_settings(self, resize: bool=True,
                       reset_dim_max: bool=True) -> None:
        """helper method for ``setup_gui``"""
        # rgb tuple
        self.use_gradient_background = True
        self.background_color = BACKGROUND_COLOR
        self.background_color2 = BACKGROUND_COLOR2

        # grab bag
        # int
        self.font_size = FONT_SIZE
        self.magnify = MAGNIFY

        # default directory: os.getcwd()
        # activates after the first directory selection
        self.startup_directory = ''
        # False  os.getcwd()
        # True:  startup directory
        self.use_startup_directory = True

        self.use_new_sidebar = USE_NEW_SIDEBAR
        self.use_new_terms = USE_NEW_TERMS

        # docked windows (Application Log / Python Console)
        self.log_dock_visible = LOG_DOCK_VISIBLE
        self.python_dock_visible = PYTHON_DOCK_VISIBLE

        # probe color
        # this includes:
        #   - min/max actors
        #   - probes
        self.annotation_size = ANNOTATION_SIZE    # int
        self.annotation_color = ANNOTATION_COLOR  # rgb floats

        # text in the lower left corner
        self.corner_text_size = CORNER_TEXT_SIZE    # int
        self.corner_text_color = CORNER_TEXT_COLOR  # rgb floats

        self.highlight_color = HIGHLIGHT_COLOR            # rgb floats
        self.highlight_opacity = HIGHLIGHT_OPACITY        # float
        self.nan_color = NAN_COLOR                        # rgb floats
        self.nan_opacity = NAN_OPACITY                    # float in [0, 1]
        self.highlight_point_size = HIGHLIGHT_POINT_SIZE  # int
        self.highlight_line_width = HIGHLIGHT_LINE_WIDTH  # float

        self.shear_moment_torque_color = SHEAR_MOMENT_TORQUE_COLOR            # float
        self.shear_moment_torque_opacity = SHEAR_MOMENT_TORQUE_OPACITY        # rgb floats
        self.shear_moment_torque_point_size = SHEAR_MOMENT_TORQUE_POINT_SIZE  # float
        self.shear_moment_torque_line_width = SHEAR_MOMENT_TORQUE_LINE_WIDTH  # float

        self.is_trackball_camera = IS_TRACKBALL_CAMERA
        self.use_parallel_projection = USE_PARALLEL_PROJECTION
        self.lighting = LIGHTING  # str in LIGHTING_MODES
        self.is_discrete_colors = IS_DISCRETE_COLORS  # bool
        self.legend_text_size = LEGEND_TEXT_SIZE      # int; 0=auto
        self.displacement_model_scale = DISPLACEMENT_MODEL_SCALE
        self.show_info = True
        self.show_debug = False
        self.show_command = True
        self.show_warning = True
        self.show_error = True

        self.is_edges_visible = True
        self.is_edges_black = True

        self.is_horizontal_scalar_bar = False
        self.is_min_visible = True
        self.is_max_visible = True

        # float
        self.coord_scale = COORD_SCALE            # float
        self.coord_text_scale = COORD_TEXT_SCALE  # float
        self.coord_linewidth = COORD_LINEWIDTH

        # physical ruler
        self.show_ruler = SHOW_RULER
        self.ruler_units = RULER_UNITS
        self.ruler_width = RULER_WIDTH
        self.ruler_divisions = RULER_DIVISIONS
        self.ruler_font_size = RULER_FONT_SIZE

        self.animation_frame_rate = ANIMATION_FRAME_RATE
        self.animation_time = ANIMATION_TIME
        # Animate Trajectory menu options
        self.trajectory_vehicle_axes = TRAJECTORY_VEHICLE_AXES
        self.trajectory_camera_mode = TRAJECTORY_CAMERA_MODE
        self.trajectory_show_path = True

        # string
        self.colormap = 'jet'  # 'viridis'

        # colors for values outside the legend min/max
        self.use_above_range_color = False
        self.above_range_color = ABOVE_RANGE_COLOR  # rgb floats
        self.use_below_range_color = False
        self.below_range_color = BELOW_RANGE_COLOR  # rgb floats

        # fringe value threshold (values outside [threshold_min, threshold_max]
        # are masked to NaN); runtime-only, not persisted across sessions
        self.threshold_min: Optional[float] = None
        self.threshold_max: Optional[float] = None

        # legend style
        self.legend_text_color = LEGEND_TEXT_COLOR    # rgb floats
        self.legend_text_color_auto = LEGEND_TEXT_COLOR_AUTO  # bool
        self.legend_text_shadow = LEGEND_TEXT_SHADOW  # bool
        self.legend_length = LEGEND_LENGTH            # float; window fraction
        self.legend_bar_ratio = LEGEND_BAR_RATIO      # float; legend width fraction
        self.legend_swatch_size = LEGEND_SWATCH_SIZE  # float; bar length fraction
        self.legend_swatch_gap = LEGEND_SWATCH_GAP    # float; bar length fraction
        self.use_legend_background = USE_LEGEND_BACKGROUND  # bool
        self.legend_background_color = LEGEND_BACKGROUND_COLOR  # rgb floats

        # format name -> is_enabled; only formats that differ from
        # the default (see formats.is_format_enabled_by_default) are stored,
        # so the DEV formats follow the DEV flag unless the user changes them
        self.format_enabled: dict[str, bool] = {}

        if resize:
            self.parent.resize(1100, 700)

        if reset_dim_max:  # not stored
            self.dim_max = 1.0
        #self.annotation_scale = 1.0

        self.nastran_settings = NastranSettings(self.parent)

    def finish_startup(self):
        self.set_nan_color(self.nan_color, self.nan_opacity, render=False, quiet=True)
        self.set_background_color(self.background_color, render=False, quiet=True)
        self.set_background_color2(self.background_color2, render=False, quiet=True)
        if hasattr(self.parent, 'scalar_bar'):
            self.parent.scalar_bar.set_text_size(self.legend_text_size)
            self.parent.scalar_bar.set_style()
        if hasattr(self.parent, 'ruler'):
            self.set_ruler(
                show=self.show_ruler, units=self.ruler_units,
                width=self.ruler_width, divisions=self.ruler_divisions,
                font_size=self.ruler_font_size,
                render=False, quiet=True)
        self.set_gradient_background(self.use_gradient_background, render=True, quiet=True)

    def add_settings_to_dict(self, data: dict[str, Any]) -> dict[str, Any]:
        data2 = {
            # booleans
            'is_trackball_camera': self.is_trackball_camera,
            'use_parallel_projection': self.use_parallel_projection,
            'use_new_sidebar': self.use_new_sidebar,
            'use_gradient_background': self.use_gradient_background,

            # startup directory
            'startup_directory': self.startup_directory,
            'use_startup_directory': self.use_startup_directory,
            'recent_files': self.recent_files,

            'use_new_terms': self.use_new_terms,
            'format_enabled': dict(self.format_enabled),

            # rgb tuple
            'background_color': self.background_color,
            'background_color2': self.background_color2,

            'highlight_color': self.highlight_color,
            'highlight_opacity': self.highlight_opacity,
            'nan_color': self.nan_color,
            'nan_opacity': self.nan_opacity,
            'highlight_point_size': self.highlight_point_size,
            'highlight_line_width': self.highlight_line_width,

            'shear_moment_torque_color': self.shear_moment_torque_color,
            'shear_moment_torque_opacity': self.shear_moment_torque_opacity,
            'shear_moment_torque_point_size': self.shear_moment_torque_point_size,
            'shear_moment_torque_line_width': self.shear_moment_torque_line_width,

            # float
            'displacement_model_scale': self.displacement_model_scale,
            'animation_time': self.animation_time,
            'animation_frame_rate': self.animation_frame_rate,
            'trajectory_vehicle_axes': self.trajectory_vehicle_axes,
            'trajectory_camera_mode': self.trajectory_camera_mode,
            'trajectory_show_path': self.trajectory_show_path,

            # logging
            'show_info': self.show_info,
            'show_debug': self.show_debug,
            'show_command': self.show_command,
            'show_warning': self.show_warning,
            'show_error': self.show_error,

            # edges
            'is_edges_visible': self.is_edges_visible,
            'is_edges_black': self.is_edges_black,
            'is_horizontal_scalar_bar': self.is_horizontal_scalar_bar,

            # min/max
            'is_min_visible': self.is_min_visible,
            'is_max_visible': self.is_max_visible,

            # int
            'magnify': self.magnify,

            # float
            'coord_scale': self.coord_scale,
            'coord_linewidth': self.coord_linewidth,
            'coord_text_scale': self.coord_text_scale,

            # physical ruler
            'show_ruler': self.show_ruler,
            'ruler_units': self.ruler_units,
            'ruler_width': self.ruler_width,
            'ruler_divisions': self.ruler_divisions,
            'ruler_font_size': self.ruler_font_size,
            # str
            'colormap': self.colormap,
            'lighting': self.lighting,
            'is_discrete_colors': self.is_discrete_colors,
            'legend_text_size': self.legend_text_size,
            'use_above_range_color': self.use_above_range_color,
            'above_range_color': self.above_range_color,
            'use_below_range_color': self.use_below_range_color,
            'below_range_color': self.below_range_color,
            'legend_text_color': self.legend_text_color,
            'legend_text_color_auto': self.legend_text_color_auto,
            'legend_text_shadow': self.legend_text_shadow,
            'legend_length': self.legend_length,
            'legend_bar_ratio': self.legend_bar_ratio,
            'legend_swatch_size': self.legend_swatch_size,
            'legend_swatch_gap': self.legend_swatch_gap,
            'use_legend_background': self.use_legend_background,
            'legend_background_color': self.legend_background_color,

            'font_size': self.font_size,
            'annotation_size': self.annotation_size,  # int
            'annotation_color': self.annotation_color,

            'corner_text_size': self.corner_text_size,
            'corner_text_color': self.corner_text_color,

            'dim_max': self.dim_max,
        }
        if hasattr(self.parent, 'camera_obj'):
            # View > Camera Views (stored on camera_obj, not here)
            data2['camera_views'] = self.parent.camera_obj.get_cameras_json()
        data.update(data2)
        self.nastran_settings.add_settings_to_dict(data)
        self.other_settings.add_settings_to_dict(data)
        return data

    def load(self, settings: QSettings) -> bool:
        """helper method for ``setup_gui``"""
        #red = (1.0, 0.0, 0.0)
        screen_shape_default = (1100, 700)

        setting_keys = [str(key) for key in settings.childKeys()]

        # sets the window size/position
        main_window_geometry = get_setting(
            settings, setting_keys, ['main_window_geometry'], None)
        main_window_state = get_setting(
            settings, setting_keys, ['main_window_state'], None)
        if main_window_geometry is not None:
            self.parent.restoreGeometry(main_window_geometry)
        if main_window_state is not None:
            self.parent.restoreState(main_window_state)
        #settings.setValue('main_window_geometry', self.parent.saveGeometry())
        #settings.setValue('main_window_state', self.parent.saveState())

        # this is the gui font
        _set_setting(self, settings, setting_keys, ['font_size'],
                     default=self.font_size,
                     save=True, auto_type=int)
        self.font_size = force_ranged(
            self.font_size, min_value=FONT_SIZE_MIN, max_value=None)

        # parallel/perspective
        _set_setting(self, settings, setting_keys, ['is_trackball_camera'],
                     default=self.is_trackball_camera,
                     save=True, auto_type=bool)
        _set_setting(self, settings, setting_keys, ['use_parallel_projection'],
                     default=self.use_parallel_projection,
                     save=True, auto_type=bool)

        # launch in local or specified directory
        _set_setting(self, settings, setting_keys, ['startup_directory'],
                     default=self.startup_directory,
                     save=True, auto_type=str)
        _set_setting(self, settings, setting_keys, ['use_startup_directory'],
                     default=self.use_startup_directory,
                     save=True, auto_type=bool)
        if os.path.exists(self.startup_directory):
            self.parent.last_dir = self.startup_directory
        else:
            self.startup_directory = ''

        self.use_new_sidebar = True
        # _set_setting(self, settings, setting_keys, ['use_new_sidebar'], self.use_new_sidebar,
        #              USE_NEW_SIDEBAR, auto_type=bool)
        _set_setting(self, settings, setting_keys, ['use_new_terms'],
                     default=self.use_new_terms,
                     save=True, auto_type=bool)

        # the info/debug/gui/command preferences
        _set_setting(self, settings, setting_keys, ['show_debug'],
                     default=self.show_debug,
                     save=True, auto_type=bool)
        _set_setting(self, settings, setting_keys, ['show_info'],
                     default=self.show_info,
                     save=True, auto_type=bool)
        _set_setting(self, settings, setting_keys, ['show_command'],
                     default=self.show_command,
                     save=True, auto_type=bool)
        _set_setting(self, settings, setting_keys, ['show_warning'],
                     default=self.show_warning,
                     save=True, auto_type=bool)
        _set_setting(self, settings, setting_keys, ['show_error'],
                     default=self.show_error,
                     save=True, auto_type=bool)

        # edges
        _set_setting(self, settings, setting_keys, ['is_edges_visible'],
                     default=self.is_edges_visible,
                     save=True, auto_type=bool)
        _set_setting(self, settings, setting_keys, ['is_edges_black'],
                     default=self.is_edges_black,
                     save=True, auto_type=bool)

        _set_setting(self, settings, setting_keys, ['is_horizontal_scalar_bar'],
                     default=self.is_horizontal_scalar_bar,
                     save=True, auto_type=bool)

        # min/max
        _set_setting(self, settings, setting_keys, ['is_min_visible'],
                     default=self.is_min_visible,
                     save=True, auto_type=bool)
        _set_setting(self, settings, setting_keys, ['is_max_visible'],
                     default=self.is_max_visible,
                     save=True, auto_type=bool)

        # the vtk panel background color
        _set_setting(self, settings, setting_keys, ['use_gradient_background'],
                     default=False, save=True, auto_type=bool)
        _set_setting(self, settings, setting_keys, ['background_color'],
                     default=BACKGROUND_COLOR, save=True, auto_type=float)
        _set_setting(self, settings, setting_keys, ['background_color2'],
                     default=BACKGROUND_COLOR2, save=True, auto_type=float)
        self.background_color = force_color_ranged(self.background_color, BACKGROUND_COLOR)
        self.background_color2 = force_color_ranged(self.background_color2, BACKGROUND_COLOR2)

        # scales the coordinate systems
        _set_setting(self, settings, setting_keys, ['coord_scale'],
                     default=COORD_SCALE, save=True, auto_type=float)
        _set_setting(self, settings, setting_keys, ['coord_text_scale'],
                     default=COORD_TEXT_SCALE, save=True, auto_type=float)
        _set_setting(self, settings, setting_keys, ['coord_linewidth'],
                     default=COORD_LINEWIDTH, save=True, auto_type=float)
        self.coord_linewidth = force_ranged(
            self.coord_linewidth, min_value=LINE_WIDTH_MIN, max_value=LINE_WIDTH_MAX)
        # the *_MIN/*_MAX limits are percents (the Preferences spin boxes)
        self.coord_scale = force_ranged(
            self.coord_scale,
            min_value=COORD_SCALE_MIN / 100., max_value=COORD_SCALE_MAX / 100.)
        self.coord_text_scale = force_ranged(
            self.coord_text_scale,
            min_value=COORD_TEXT_SCALE_MIN / 100., max_value=COORD_TEXT_SCALE_MAX / 100.)

        # physical ruler (with fallback to deprecated scale_bar_* keys)
        _set_setting(self, settings, setting_keys, ['show_ruler', 'show_scale_bar'],
                     default=SHOW_RULER, save=True, auto_type=bool)
        _set_setting(self, settings, setting_keys, ['ruler_units', 'scale_bar_units'],
                     default=RULER_UNITS, save=True, auto_type=str)
        _set_setting(self, settings, setting_keys, ['ruler_width', 'scale_bar_width'],
                     default=RULER_WIDTH, save=True, auto_type=float)
        _set_setting(self, settings, setting_keys, ['ruler_divisions', 'scale_bar_divisions'],
                     default=RULER_DIVISIONS, save=True, auto_type=int)
        _set_setting(self, settings, setting_keys, ['ruler_font_size', 'scale_bar_font_size'],
                     default=RULER_FONT_SIZE, save=True, auto_type=int)
        self.ruler_width = force_ranged(
            self.ruler_width, min_value=RULER_WIDTH_MIN, max_value=RULER_WIDTH_MAX)
        self.ruler_divisions = force_ranged(
            self.ruler_divisions, min_value=RULER_DIVISIONS_MIN,
            max_value=RULER_DIVISIONS_MAX)
        self.ruler_font_size = force_ranged(
            self.ruler_font_size, min_value=RULER_FONT_SIZE_MIN,
            max_value=RULER_FONT_SIZE_MAX)

        # this is for the 3d annotation
        _set_setting(self, settings, setting_keys, ['annotation_color'],
                          default=ANNOTATION_COLOR, save=True, auto_type=float)
        _set_setting(self, settings, setting_keys, ['annotation_size'],
                          default=ANNOTATION_SIZE, save=True, auto_type=int)  # int
        self.annotation_color = force_color_ranged(self.annotation_color, ANNOTATION_COLOR)
        self.annotation_size = force_ranged(
            self.annotation_size,
            min_value=ANNOTATION_SIZE_MIN, max_value=ANNOTATION_SIZE_MAX)

        #elif isinstance(self.annotation_size, int):
            #pass
        #else:
            #print('annotation_size = ', self.annotation_size)

        _set_setting(self, settings, setting_keys, ['magnify'],
                     default=self.magnify, save=True, auto_type=int)
        self.magnify = force_ranged(
            self.magnify, min_value=MAGNIFY_MIN, max_value=MAGNIFY_MAX)

        # this is the text in the lower left corner
        _set_setting(self, settings, setting_keys, ['corner_text_color'],
                     default=CORNER_TEXT_COLOR, save=True, auto_type=float)
        _set_setting(self, settings, setting_keys, ['corner_text_size'],
                     default=CORNER_TEXT_SIZE, save=True, auto_type=int)
        self.corner_text_color = force_color_ranged(self.corner_text_color, CORNER_TEXT_COLOR)
        self.corner_text_size = force_ranged(
            self.corner_text_size, min_value=CORNER_TEXT_SIZE_MIN, max_value=CORNER_TEXT_SIZE_MAX)

        # highlight
        _set_setting(self, settings, setting_keys, ['highlight_color'],
                     default=HIGHLIGHT_COLOR, save=True, auto_type=float)
        _set_setting(self, settings, setting_keys, ['highlight_opacity'],
                     default=HIGHLIGHT_OPACITY, save=True, auto_type=float)
        self.highlight_color = force_color_ranged(self.highlight_color, HIGHLIGHT_COLOR)
        self.highlight_opacity = force_ranged(
            self.highlight_opacity, min_value=OPACITY_MIN, max_value=OPACITY_MAX)

        # fringe color of NaN values
        _set_setting(self, settings, setting_keys, ['nan_color'],
                     default=NAN_COLOR, save=True, auto_type=float)
        _set_setting(self, settings, setting_keys, ['nan_opacity'],
                     default=NAN_OPACITY, save=True, auto_type=float)
        self.nan_color = force_color_ranged(self.nan_color, NAN_COLOR)
        self.nan_opacity = force_ranged(self.nan_opacity, min_value=0.0, max_value=1.0)

        _set_setting(self, settings, setting_keys, ['highlight_point_size'],
                     default=HIGHLIGHT_POINT_SIZE, save=True, auto_type=float)
        _set_setting(self, settings, setting_keys, ['highlight_line_width', 'highlight_line_thickness'],
                     default=HIGHLIGHT_LINE_WIDTH, save=True, auto_type=float)
        self.highlight_point_size = force_ranged(
            self.highlight_point_size, min_value=POINT_SIZE_MIN, max_value=POINT_SIZE_MAX)
        self.highlight_line_width = force_ranged(
            self.highlight_line_width,
            min_value=LINE_WIDTH_MIN, max_value=LINE_WIDTH_MAX)
        # _set_setting(self, settings, setting_keys, ['highlight_style'],
        #              HIGHLIGHT_OPACITY, auto_type=float)

        # shear moment torque
        _set_setting(self, settings, setting_keys, ['shear_moment_torque_color'],
                     default=SHEAR_MOMENT_TORQUE_COLOR, save=True, auto_type=float)
        _set_setting(self, settings, setting_keys, ['shear_moment_torque_opacity'],
                     default=SHEAR_MOMENT_TORQUE_OPACITY, save=True, auto_type=float)
        self.shear_moment_torque_color = force_color_ranged(
            self.shear_moment_torque_color, SHEAR_MOMENT_TORQUE_COLOR)
        self.shear_moment_torque_opacity = force_ranged(
            self.shear_moment_torque_opacity, min_value=OPACITY_MIN, max_value=OPACITY_MAX)

        _set_setting(self, settings, setting_keys, ['shear_moment_torque_point_size'],
                     default=SHEAR_MOMENT_TORQUE_POINT_SIZE, save=True, auto_type=float)
        _set_setting(self, settings, setting_keys, ['shear_moment_torque_line_width'],
                     default=SHEAR_MOMENT_TORQUE_LINE_WIDTH, save=True, auto_type=float)
        self.shear_moment_torque_point_size = force_ranged(
            self.shear_moment_torque_point_size, min_value=POINT_SIZE_MIN, max_value=POINT_SIZE_MAX)
        self.shear_moment_torque_line_width = force_ranged(
            self.shear_moment_torque_line_width,
            min_value=LINE_WIDTH_MIN, max_value=LINE_WIDTH_MAX)

        # animation
        _set_setting(self, settings, setting_keys, ['animation_time'],
                     default=ANIMATION_TIME, save=True, auto_type=float)
        _set_setting(self, settings, setting_keys, ['animation_frame_rate'],
                     default=ANIMATION_FRAME_RATE, save=True, auto_type=int)
        _set_setting(self, settings, setting_keys, ['trajectory_vehicle_axes'],
                     default=TRAJECTORY_VEHICLE_AXES, save=True, auto_type=str)
        _set_setting(self, settings, setting_keys, ['trajectory_camera_mode'],
                     default=TRAJECTORY_CAMERA_MODE, save=True, auto_type=str)
        _set_setting(self, settings, setting_keys, ['trajectory_show_path'],
                     default=True, save=True, auto_type=bool)

        # displacement_model_scale - unused
        _set_setting(self, settings, setting_keys, ['displacement_model_scale'],
                     default=DISPLACEMENT_MODEL_SCALE, save=True, auto_type=float)

        # default colormap for legend
        _set_setting(self, settings, setting_keys, ['colormap'], default=DEFAULT_COLORMAP, save=True)
        if self.colormap not in COLORMAPS:
            self.colormap = DEFAULT_COLORMAP

        _set_setting(self, settings, setting_keys, ['lighting'], default=LIGHTING,
                     save=True, auto_type=str)
        if self.lighting not in LIGHTING_MODES:
            self.lighting = LIGHTING
        _set_setting(self, settings, setting_keys, ['is_discrete_colors'],
                     default=IS_DISCRETE_COLORS, save=True, auto_type=bool)
        _set_setting(self, settings, setting_keys, ['legend_text_size'],
                     default=LEGEND_TEXT_SIZE, save=True, auto_type=int)
        self.legend_text_size = force_ranged(
            self.legend_text_size, min_value=LEGEND_TEXT_SIZE_MIN,
            max_value=LEGEND_TEXT_SIZE_MAX)
        # legend colors for values outside min/max
        _set_setting(self, settings, setting_keys, ['use_above_range_color'],
                     default=False, save=True, auto_type=bool)
        _set_setting(self, settings, setting_keys, ['above_range_color'],
                     default=ABOVE_RANGE_COLOR, save=True, auto_type=float)
        _set_setting(self, settings, setting_keys, ['use_below_range_color'],
                     default=False, save=True, auto_type=bool)
        _set_setting(self, settings, setting_keys, ['below_range_color'],
                     default=BELOW_RANGE_COLOR, save=True, auto_type=float)
        self.above_range_color = force_color_ranged(self.above_range_color, ABOVE_RANGE_COLOR)
        self.below_range_color = force_color_ranged(self.below_range_color, BELOW_RANGE_COLOR)
        # legend style
        _set_setting(self, settings, setting_keys, ['legend_text_color'],
                     default=LEGEND_TEXT_COLOR, save=True, auto_type=float)
        _set_setting(self, settings, setting_keys, ['legend_text_color_auto'],
                     default=LEGEND_TEXT_COLOR_AUTO, save=True, auto_type=bool)
        _set_setting(self, settings, setting_keys, ['legend_text_shadow'],
                     default=LEGEND_TEXT_SHADOW, save=True, auto_type=bool)
        _set_setting(self, settings, setting_keys, ['legend_length'],
                     default=LEGEND_LENGTH, save=True, auto_type=float)
        _set_setting(self, settings, setting_keys, ['legend_bar_ratio'],
                     default=LEGEND_BAR_RATIO, save=True, auto_type=float)
        _set_setting(self, settings, setting_keys, ['legend_swatch_size'],
                     default=LEGEND_SWATCH_SIZE, save=True, auto_type=float)
        _set_setting(self, settings, setting_keys, ['legend_swatch_gap'],
                     default=LEGEND_SWATCH_GAP, save=True, auto_type=float)
        _set_setting(self, settings, setting_keys, ['use_legend_background'],
                     default=USE_LEGEND_BACKGROUND, save=True, auto_type=bool)
        _set_setting(self, settings, setting_keys, ['legend_background_color'],
                     default=LEGEND_BACKGROUND_COLOR, save=True, auto_type=float)
        self.legend_text_color = force_color_ranged(self.legend_text_color, LEGEND_TEXT_COLOR)
        self.legend_background_color = force_color_ranged(
            self.legend_background_color, LEGEND_BACKGROUND_COLOR)
        self.legend_length = force_ranged(
            self.legend_length, min_value=LEGEND_LENGTH_MIN, max_value=LEGEND_LENGTH_MAX)
        self.legend_bar_ratio = force_ranged(
            self.legend_bar_ratio, min_value=LEGEND_BAR_RATIO_MIN,
            max_value=LEGEND_BAR_RATIO_MAX)
        self.legend_swatch_size = force_ranged(
            self.legend_swatch_size, min_value=LEGEND_SWATCH_SIZE_MIN,
            max_value=LEGEND_SWATCH_SIZE_MAX)
        self.legend_swatch_gap = force_ranged(
            self.legend_swatch_gap, min_value=LEGEND_SWATCH_GAP_MIN,
            max_value=LEGEND_SWATCH_GAP_MAX)
        # general gui sizing
        screen_shape = _set_setting(self, settings, setting_keys, ['screen_shape'],
                                    default=screen_shape_default, save=False, auto_type=int)

        #try:
            #screen_shape = settings.value("screen_shape", screen_shape_default)
        #except (TypeError, AttributeError):
            #screen_shape = screen_shape_default

        #if 'recent_files' in setting_keys:
        recent_files_og = copy.deepcopy(self.recent_files)
        try:
            recent_files = settings.value("recent_files", recent_files_og)
        except (TypeError, AttributeError):
            recent_files = recent_files_og

        if recent_files is None:
            recent_files = []
            self.recent_files = recent_files

        if not isinstance(recent_files, int):
            # yeah seriously...it just returns 0
            try:
                recent_files2 = [(fname, fmt) for (fname, fmt) in recent_files
                                 if os.path.exists(fname)]
            except TypeError:
                raise TypeError(f'recent_files = {recent_files}')

            #  only save 10 files
            self.recent_files = recent_files2[:NFILES_TO_SAVE]

        self.recent_files = filter_recent_files(self.recent_files)
        self.format_enabled = _load_format_enabled(settings, setting_keys)
        if 'camera_views' in setting_keys and hasattr(self.parent, 'camera_obj'):
            self.parent.camera_obj.set_cameras_from_settings(
                settings.value('camera_views', {}))
        for key in object_attributes(self, keys_to_skip='nastran_settings'):
            assert 'nastran' not in key, f'v1: key={key!r}'
        self.nastran_settings.load_settings(settings, setting_keys)
        self.other_settings.load_settings(settings, setting_keys)
        for key in object_attributes(self, keys_to_skip='nastran_settings'):
            assert 'nastran' not in key, f'v2: key={key!r}'

        #w = screen_shape.width()
        #h = screen_shape.height()
        #try:
        if screen_shape:
            self.parent.resize(screen_shape[0], screen_shape[1])
            #width, height = screen_shape

        pos = _set_setting(self, settings, setting_keys, ['screen_position'],
                           default=None, save=False)
        #if pos is not None:
            #x = 1
            #qpos = parent.pos()
            #pos = qpos.x(), qpos.y()

        self.python_dock_visible = _set_setting(
            self, settings, setting_keys, ['python_dock_visible'],
            default=PYTHON_DOCK_VISIBLE, save=False, auto_type=bool)
        self.log_dock_visible = _set_setting(
            self, settings, setting_keys, ['log_dock_visible'],
            default=LOG_DOCK_VISIBLE, save=False, auto_type=bool)

        font = QtGui.QFont()
        font.setPointSize(self.font_size)
        self.parent.setFont(font)

        # if 0:
        #     pos_default = 0, 0
        #     pos = settings.value("pos", pos_default)
        #     x_pos, y_pos = pos
        #     print(pos)
        #     self.mapToGlobal(QtCore.QPoint(pos[0], pos[1]))
        #     y_pos = pos_default[0]
        #     self.parent.setGeometry(x_pos, y_pos, width, height)
        # except TypeError:
        #     self.resize(1100, 700)
        is_loaded = True
        return is_loaded

    def save(self, settings: QSettings,
             is_testing: bool=False) -> None:
        """saves the settings"""
        #if not is_testing:
        parent = self.parent
        # keys_to_skip = [
        #     'parent', 'nastran_settings', 'other_settings',
        # ]
        # keys_all = object_attributes(
        #     self, mode='public', keys_to_skip=keys_to_skip)
        # data_all = {}
        # for key in keys:
        #     value = getattr(self, key)
        #     data_all[key] = value

        self.recent_files = self.recent_files[:NFILES_TO_SAVE]
        data = self.add_settings_to_dict({})
        # for key in keys_all:
        #     if key not in data:
        #         print(key)

        for key, value in data.items():
            settings.setValue(key, value)

        # format-specific
        # nastran_settings = self.nastran_settings
        # nastran_settings.save(settings)
        #
        # other_settings = self.other_settings
        # other_settings.save(settings)

        #screen_shape = QtGui.QDesktopWidget().screenGeometry()

        # checks because tests don't have these
        if hasattr(parent, 'saveGeometry'):
            settings.setValue('main_window_geometry', parent.saveGeometry())
        if hasattr(parent, 'saveState'):
            settings.setValue('main_window_state', parent.saveState())

        if hasattr(self.parent, 'python_dock_widget'):
            python_dock_visible = self.parent.python_dock_widget.isVisible()
            settings.setValue('python_dock_visible', python_dock_visible)
        if hasattr(self.parent, 'log_dock_widget'):
            log_dock_widget = self.parent.log_dock_widget.isVisible()
            settings.setValue('log_dock_visible', log_dock_widget)

        if not is_testing:
            main_window = self.parent.window()
            width = main_window.frameGeometry().width()
            height = main_window.frameGeometry().height()
            settings.setValue('screen_shape', (width, height))

            qpos = parent.pos()
            pos = qpos.x(), qpos.y()
            settings.setValue('screen_position', pos)

    #---------------------------------------------------------------------------
    # FONT SIZE
    def on_increase_font_size(self):
        """shrinks the overall GUI font size"""
        self.on_set_font_size(self.font_size + 1)

    def on_decrease_font_size(self) -> None:
        """shrinks the overall GUI font size"""
        self.on_set_font_size(self.font_size - 1)

    def on_set_font_size(self, font_size: int, show_command: bool=True) -> None:
        """updates the GUI font size"""
        return self.parent.on_set_font_size(font_size, show_command=show_command)

    #---------------------------------------------------------------------------
    # ANNOTATION SIZE/COLOR
    def set_annotation_size_color(self, size: Optional[float]=None,
                                  color: Optional[ColorFloat]=None) -> None:
        """
        Parameters
        ----------
        size : float
            annotation size
        color : ColorFloat
            RGB values as floats

        """
        if size is not None:
            assert isinstance(size, int), 'size=%r' % size
            self.set_annotation_size(size)
        if color is not None:
            assert len(color) == 3, color
            assert isinstance(color[0], float), 'color=%r' % color
            self.set_annotation_color(color)

    def set_annotation_size(self, size: int, render: bool=True) -> None:
        """Updates the size of all the annotations"""
        assert size >= 0, size
        assert isinstance(size, int), size
        if self.annotation_size == size:
            return
        self.annotation_size = size

        # min/max
        for actor in self.parent.min_max_actors:
            actor.GetTextProperty().SetFontSize(size)
            actor.Modified()

        # case attached annotations (typical)
        for follower_actors in self.parent.label_actors.values():
            for follower_actor in follower_actors:
                follower_actor.GetTextProperty().SetFontSize(size)
                follower_actor.Modified()

        # geometry property attached annotations (e.g., flaps)
        for obj in self.parent.geometry_properties.values():
            if isinstance(obj, CoordProperties):
                continue
            elif isinstance(obj, AltGeometry):
                pass
            else:
                raise NotImplementedError(obj)

            follower_actors = obj.label_actors
            for follower_actor in follower_actors:
                follower_actor.GetTextProperty().SetFontSize(size)
                follower_actor.Modified()

        if render:
            self.parent.vtk_interactor.Render()
            self.parent.log_command(f'self.settings.set_annotation_size({size})')

    def set_coord_scale(self, coord_scale: float, render: bool=True) -> None:
        """sets the coordinate system size"""
        self.coord_scale = coord_scale
        self.update_coord_scale(coord_scale, render=render)

    def set_coord_linewidth(self, linewidth: float, render: bool=True) -> None:
        """
        Sets the axis line width of the model coordinate systems

        Notes
        -----
        The corner coordinate system (lower left) isn't changed.
        """
        self.coord_linewidth = linewidth
        for axes in self.parent.axes.values():
            for prop in (axes.GetXAxisShaftProperty(),
                         axes.GetYAxisShaftProperty(),
                         axes.GetZAxisShaftProperty()):
                prop.SetLineWidth(linewidth)
            axes.Modified()
        if render:
            self.parent.vtk_interactor.Render()
            self.parent.log_command(f'self.settings.set_coord_linewidth({linewidth})')

    def set_coord_text_scale(self, coord_text_scale: float,
                             render: bool=True) -> None:
        """sets the coordinate system text size"""
        self.coord_text_scale = coord_text_scale
        self.update_coord_text_scale(coord_text_scale, render=render)

    def update_coord_scale(self, coord_scale=None, coord_text_scale=None,
                           linewidth=None, render: bool=True) -> None:
        """internal method for updating the coordinate system size"""
        if coord_scale is None:
            coord_scale = self.coord_scale
        #if coord_text_scale:
            #self.update_coord_text_scale(coord_text_scale=coord_text_scale, render=False)

        # the length is coord_scale x the view height; applied at render time
        update_screen_scaled_actors(self.parent)

        if render:
            self.parent.vtk_interactor.Render()

    def scale_coord(self, magnify: float, render: bool=True) -> None:
        """internal method for scaling the coordinate system size"""
        for unused_coord_id, axes in self.parent.axes.items():
            axes.SetScale(magnify)
        if render:
            self.parent.vtk_interactor.Render()

    def update_coord_text_scale(self, coord_text_scale: Optional[float]=None,
                                render: bool=True) -> None:
        """internal method for updating the coordinate system size"""
        if coord_text_scale is None:
            coord_text_scale = self.coord_text_scale

        for axis in self.parent.axes.values():
            update_axis_text_size(axis, coord_text_scale)
        if render:
            self.parent.vtk_interactor.Render()

    def set_annotation_color(self, color: ColorFloat,
                             render: bool=True) -> None:
        """
        Set the annotation color

        Parameters
        ----------
        color : ColorFloat
            RGB values as floats
        """
        if np.allclose(self.annotation_color, color):
            return
        self.annotation_color = color

        # min/max
        for min_max_actor in self.parent.min_max_actors:
            #print(dir(min_max_actor))
            prop = min_max_actor.GetTextProperty()  # was GetProperty
            prop.SetColor(*color)

        # case attached annotations (typical)
        for follower_actors in self.parent.label_actors.values():
            for follower_actor in follower_actors:
                prop = follower_actor.GetTextProperty()
                prop.SetColor(*color)

        # geometry property attached annotations (e.g., flaps)
        for obj in self.parent.geometry_properties.values():
            if isinstance(obj, CoordProperties):
                continue
            elif isinstance(obj, AltGeometry):
                pass
            else:  # pragma: no cover
                raise NotImplementedError(obj)

            follower_actors = obj.label_actors
            for follower_actor in follower_actors:
                prop = follower_actor.GetTextProperty()
                prop.SetColor(*color)

        if render:
            self.parent.vtk_interactor.Render()
        self.parent.log_command('self.settings.set_annotation_color(%s, %s, %s)' % color)

    #---------------------------------------------------------------------------
    def set_background_color_to_white(self, render: bool=True) -> None:
        """sets the background color to white; used by gif writing?"""
        self.set_gradient_background(use_gradient_background=False, render=False)
        self.set_background_color(WHITE_FLOAT, render=render)

    def set_gradient_background(self,
                                use_gradient_background: bool=False,
                                render: bool=True,
                                quiet: bool=False) -> None:
        """enables/disables the gradient background"""
        self.use_gradient_background = use_gradient_background
        self.parent.rend.SetGradientBackground(self.use_gradient_background)
        self._update_legend_style()
        if render:
            self.parent.vtk_interactor.Render()

    def set_background_color(self, color: ColorFloat,
                             render: bool=True, quiet: bool=False) -> None:
        """
        Set the background color

        Parameters
        ----------
        color : ColorFloat
            RGB values as floats
        """
        self.background_color = color
        self.parent.rend.SetBackground(*color)
        self._update_legend_style()
        if render:
            self.parent.vtk_interactor.Render()
        if not quiet:
            self.parent.log_command('self.settings.set_background_color(%s, %s, %s)' % color)

    def set_background_color2(self, color: ColorFloat,
                              render: bool=True, quiet: bool=False):
        """
        Set the background color

        Parameters
        ----------
        color : ColorFloat
            RGB values as floats
        """
        self.background_color2 = color
        self.parent.rend.SetBackground2(*color)
        self._update_legend_style()
        if render:
            self.parent.vtk_interactor.Render()
        if not quiet:
            self.parent.log_command('self.settings.set_background_color2(%s, %s, %s)' % color)

    def set_out_of_range_colors(self,
                                use_above_range_color: bool,
                                above_range_color: ColorFloat,
                                use_below_range_color: bool,
                                below_range_color: ColorFloat,
                                render: bool=True,
                                quiet: bool=False) -> None:
        """
        Sets the legend colors for values above max/below min.

        Parameters
        ----------
        use_above_range_color / use_below_range_color : bool
            False clamps that side to the end color of the colormap
        above_range_color / below_range_color : (r, g, b) floats in [0, 1]
            the color (kept even when the side is off)
        render : bool; default=True
            rerender
        quiet : bool; default=False
            don't log the command
        """
        above_range_color = tuple(float(value) for value in above_range_color)
        below_range_color = tuple(float(value) for value in below_range_color)
        for name, color in (('above_range_color', above_range_color),
                            ('below_range_color', below_range_color)):
            if len(color) != 3 or min(color) < 0. or max(color) > 1.:
                raise ValueError(f'{name}={color!r} must be 3 floats in [0, 1]')
        self.use_above_range_color = bool(use_above_range_color)
        self.above_range_color = above_range_color
        self.use_below_range_color = bool(use_below_range_color)
        self.below_range_color = below_range_color
        self.parent.scalar_bar.set_out_of_range_colors(
            above_range_color if self.use_above_range_color else None,
            below_range_color if self.use_below_range_color else None)
        if render:
            self.parent.vtk_interactor.Render()
        if not quiet:
            self.parent.log_command(
                f'self.settings.set_out_of_range_colors({self.use_above_range_color}, '
                f'{above_range_color}, {self.use_below_range_color}, {below_range_color})')

    def set_highlight_color(self, color: ColorFloat, render: bool=True) -> None:
        """
        Set the highlight color

        Parameters
        ----------
        color : ColorFloat
            RGB values as floats
        """
        self.highlight_color = color
        if render:
            self.parent.vtk_interactor.Render()
        self.parent.log_command('self.settings.set_highlight_color(%s, %s, %s)' % color)

    def set_nan_color(self, color: ColorFloat,
                      opacity: Optional[float]=None,
                      render: bool=True, quiet: bool=False) -> None:
        """
        Sets the fringe color of cells/nodes without a value (NaN)

        Parameters
        ----------
        color : ColorFloat
            RGB values as floats in [0, 1]
        opacity : float; default=None -> keep the current one
            0.0 : NaN cells are hidden
            1.0 : solid
        """
        color = tuple(float(value) for value in color)
        if len(color) != 3 or min(color) < 0. or max(color) > 1.:
            raise ValueError(f'nan_color={color!r} must be 3 floats in [0, 1]')
        if opacity is None:
            opacity = self.nan_opacity
        opacity = float(opacity)
        if not 0.0 <= opacity <= 1.0:
            raise ValueError(f'nan_opacity={opacity!r} must be in [0, 1]')
        self.nan_color = color
        self.nan_opacity = opacity
        parent = self.parent
        if hasattr(parent, 'scalar_bar'):
            parent.scalar_bar.set_nan_color(color, opacity)
            # opacity < 1 needs the sampled vtkLookupTable (see ScalarBar.model_lookup_table)
            grid_mapper = getattr(parent, 'grid_mapper', None)
            if grid_mapper is not None:
                parent.scalar_bar.apply_to_mapper(grid_mapper)
        for lookup_table in getattr(parent, 'alt_grid_lookup_tables', {}).values():
            lookup_table.SetNanColor(*color, opacity)
        if render and hasattr(parent, 'vtk_interactor'):
            parent.vtk_interactor.Render()
        if not quiet:
            parent.log_command(f'self.settings.set_nan_color({color}, {opacity})')

    def set_nan_opacity(self, opacity: float, render: bool=True) -> None:
        """Sets the opacity of NaN fringe values (0: hidden, 1: solid)"""
        self.set_nan_color(self.nan_color, opacity, render=render)

    def set_fringe_threshold(self,
                             threshold_min: Optional[float]=None,
                             threshold_max: Optional[float]=None,
                             render: bool=True,
                             quiet: bool=False) -> None:
        """
        Masks fringe values outside [threshold_min, threshold_max] to NaN.

        Parameters
        ----------
        threshold_min : float or None; default=None
            values strictly below this are set to NaN (None: no lower bound)
        threshold_max : float or None; default=None
            values strictly above this are set to NaN (None: no upper bound)
        render : bool; default=True
            rerender
        quiet : bool; default=False
            don't log the command
        """
        if threshold_min is not None:
            threshold_min = float(threshold_min)
            if not np.isfinite(threshold_min):
                raise ValueError(f'threshold_min={threshold_min!r} must be finite')
        if threshold_max is not None:
            threshold_max = float(threshold_max)
            if not np.isfinite(threshold_max):
                raise ValueError(f'threshold_max={threshold_max!r} must be finite')
        if (threshold_min is not None and threshold_max is not None and
                threshold_min > threshold_max):
            raise ValueError(
                f'threshold_min={threshold_min} > threshold_max={threshold_max}')
        self.threshold_min = threshold_min
        self.threshold_max = threshold_max
        self._refresh_fringe()
        if render and hasattr(self.parent, 'vtk_interactor'):
            self.parent.vtk_interactor.Render()
        if not quiet:
            self.parent.log_command(
                f'self.settings.set_fringe_threshold({threshold_min!r}, {threshold_max!r})')

    def set_highlight_opacity(self, opacity: float) -> None:
        """
        Set the highlight opacity

        Parameters
        ----------
        opacity : float
            0.0 : invisible
            1.0 : solid
        """
        self.highlight_opacity = opacity
        self.parent.log_command(f'self.settings.set_highlight_opacity({opacity})')

    def set_highlight_point_size(self, point_size: int) -> None:
        """
        Set the highlight point size

        Parameters
        ----------
        point_size : float
            the point size
        """
        self.highlight_point_size = point_size
        self.parent.log_command(f'self.settings.set_highlight_point_size({point_size})')

    #---------------------------------------------------------------------------
    # TEXT ACTORS - used for lower left notes

    def set_corner_text_color(self, color: list[float],
                              render: bool=True) -> None:
        """
        Set the corner_text color

        Parameters
        ----------
        color : (float, float, float)
            RGB values as floats
        """
        self.corner_text_color = color
        text_actors = self.parent.corner_text_actors
        for text_actor in text_actors.values():
            text_actor.GetTextProperty().SetColor(color)
        if render:
            self.parent.vtk_interactor.Render()
        self.parent.log_command('self.settings.set_corner_text_color(%s, %s, %s)' % color)

    def set_corner_text_size(self, corner_text_size: int, render: bool=True) -> None:
        """
        Set the corner text size

        Parameters
        ----------
        corner_text_size : int
            the lower left text size (typical 14)

        """
        # we built these actors in reverse order,
        # so that's how we update their sizes
        text_actors = self.parent.corner_text_actors
        i = len(text_actors) - 1
        dtext_size = corner_text_size + 1
        self.corner_text_size = corner_text_size
        for text_actor in text_actors.values():
            text_prop = text_actor.GetTextProperty()
            text_prop.SetFontSize(corner_text_size)

            position = [5, 5 + i * dtext_size]
            text_actor.SetDisplayPosition(*position)
            i -= 1
        if render:
            self.parent.vtk_interactor.Render()
        self.parent.log_command(f'self.settings.set_corner_text_size({corner_text_size})')

    def update_corner_text_size(self, magnify: float=1.0) -> None:
        """Internal method for updating the bottom-left text when we go to take a picture"""
        text_size = int(14 * magnify)
        text_actors = self.parent.corner_text_actors
        for text_actor in text_actors.values():
            text_prop = text_actor.GetTextProperty()
            text_prop.SetFontSize(text_size)

    def set_magnify(self, magnify: int=5) -> None:
        """sets the screenshot magnification factor"""
        self.magnify = magnify

    def set_trackball_camera(self, is_trackball_camera: bool,
                             render: bool=True) -> None:
        """sets the trackball_camera flag"""
        self.is_trackball_camera = is_trackball_camera
        self.parent.mouse_actions.set_style()
        if render:
            self.parent.vtk_interactor.Render()

    def set_parallel_projection(self, parallel_projection: bool,
                                render: bool=True) -> None:
        """sets the parallel_projection flag"""
        self.use_parallel_projection = parallel_projection
        camera = self.parent.rend.GetActiveCamera()
        if parallel_projection:
            camera.ParallelProjectionOn()
        else:
            camera.ParallelProjectionOff()
        if render:
            self.parent.vtk_interactor.Render()

    def set_discrete_colors(self, is_discrete: bool, render: bool=True) -> None:
        """
        Draws the fringe (and legend) as Number of Colors constant bands
        (True) or as a smooth blend (False)
        """
        self.is_discrete_colors = bool(is_discrete)
        self._refresh_fringe()
        self.parent.log_command(f'self.settings.set_discrete_colors({self.is_discrete_colors})')
        if render:
            self.parent.vtk_interactor.Render()

    def set_legend_text_size(self, text_size: int, render: bool=True) -> None:
        """
        Sets the legend label font size in pixels (the title is 25% bigger)

        A result's legend Label Size overrides it.  0 lets VTK fit the text
        to the legend bar.
        """
        text_size = int(text_size)
        if not LEGEND_TEXT_SIZE_MIN <= text_size <= LEGEND_TEXT_SIZE_MAX:
            raise ValueError(f'legend_text_size={text_size} not in '
                             f'[{LEGEND_TEXT_SIZE_MIN}, {LEGEND_TEXT_SIZE_MAX}]')
        self.legend_text_size = text_size
        if hasattr(self.parent, 'scalar_bar'):
            self.parent.scalar_bar.set_text_size(text_size)
        if hasattr(self.parent, 'legend_obj'):
            self.parent.legend_obj.set_legend_text_size(text_size)
        self._refresh_fringe()
        self.parent.log_command(f'self.settings.set_legend_text_size({text_size})')
        if render:
            self.parent.vtk_interactor.Render()

    def set_legend_style(self,
                         text_color: Optional[ColorFloat]=None,
                         text_color_auto: Optional[bool]=None,
                         text_shadow: Optional[bool]=None,
                         length: Optional[float]=None,
                         bar_ratio: Optional[float]=None,
                         use_background: Optional[bool]=None,
                         background_color: Optional[ColorFloat]=None,
                         swatch_size: Optional[float]=None,
                         swatch_gap: Optional[float]=None,
                         render: bool=True, quiet: bool=False) -> None:
        """
        Sets the legend style; None keeps the current value

        Parameters
        ----------
        text_color : (r, g, b) floats in [0, 1]
            the title/label color when text_color_auto is off (default=white)
        text_color_auto : bool
            black text on a light background, white on a dark one; a shadow
            is only drawn on a dark background (default=True)
        text_shadow : bool
            draw a shadow behind the text (default=True)
        length : float in [LEGEND_LENGTH_MIN, LEGEND_LENGTH_MAX]
            the fraction of the window the legend spans (the height when
            vertical, the width when horizontal); default=0.9
        bar_ratio : float in [LEGEND_BAR_RATIO_MIN, LEGEND_BAR_RATIO_MAX]
            the fraction of the legend width the color bar takes up (the
            rest is the labels); default=0.375
        use_background : bool
            draw a translucent box behind the legend (default=False)
        background_color : (r, g, b) floats in [0, 1]
            the legend box color (default=black)
        swatch_size : float in [LEGEND_SWATCH_SIZE_MIN, LEGEND_SWATCH_SIZE_MAX]
            above/below range swatch length as a fraction of the color bar length
        swatch_gap : float in [LEGEND_SWATCH_GAP_MIN, LEGEND_SWATCH_GAP_MAX]
            gap between the color bar and above/below swatches as a fraction of
            the color bar length
        render : bool; default=True
            rerender
        quiet : bool; default=False
            don't log the command
        """
        for name, color in (('text_color', text_color),
                            ('background_color', background_color)):
            if color is None:
                continue
            if len(color) != 3 or min(color) < 0. or max(color) > 1.:
                raise ValueError(f'{name}={color!r} must be 3 floats in [0, 1]')
        if length is not None and not LEGEND_LENGTH_MIN <= length <= LEGEND_LENGTH_MAX:
            raise ValueError(f'length={length} not in [{LEGEND_LENGTH_MIN}, {LEGEND_LENGTH_MAX}]')
        if bar_ratio is not None and not LEGEND_BAR_RATIO_MIN <= bar_ratio <= LEGEND_BAR_RATIO_MAX:
            raise ValueError(f'bar_ratio={bar_ratio} not in '
                             f'[{LEGEND_BAR_RATIO_MIN}, {LEGEND_BAR_RATIO_MAX}]')
        if swatch_size is not None and not LEGEND_SWATCH_SIZE_MIN <= swatch_size <= LEGEND_SWATCH_SIZE_MAX:
            raise ValueError(f'swatch_size={swatch_size} not in '
                             f'[{LEGEND_SWATCH_SIZE_MIN}, {LEGEND_SWATCH_SIZE_MAX}]')
        if swatch_gap is not None and not LEGEND_SWATCH_GAP_MIN <= swatch_gap <= LEGEND_SWATCH_GAP_MAX:
            raise ValueError(f'swatch_gap={swatch_gap} not in '
                             f'[{LEGEND_SWATCH_GAP_MIN}, {LEGEND_SWATCH_GAP_MAX}]')

        if text_color is not None:
            self.legend_text_color = tuple(float(value) for value in text_color)
        if text_color_auto is not None:
            self.legend_text_color_auto = bool(text_color_auto)
        if text_shadow is not None:
            self.legend_text_shadow = bool(text_shadow)
        if length is not None:
            self.legend_length = float(length)
        if bar_ratio is not None:
            self.legend_bar_ratio = float(bar_ratio)
        if use_background is not None:
            self.use_legend_background = bool(use_background)
        if background_color is not None:
            self.legend_background_color = tuple(float(value) for value in background_color)
        if swatch_size is not None:
            self.legend_swatch_size = float(swatch_size)
        if swatch_gap is not None:
            self.legend_swatch_gap = float(swatch_gap)

        self._update_legend_style()
        if render:
            self.parent.vtk_interactor.Render()
        if not quiet:
            self.parent.log_command(
                f'self.settings.set_legend_style(text_color={self.legend_text_color}, '
                f'text_color_auto={self.legend_text_color_auto}, '
                f'text_shadow={self.legend_text_shadow}, length={self.legend_length}, '
                f'bar_ratio={self.legend_bar_ratio}, '
                f'use_background={self.use_legend_background}, '
                f'background_color={self.legend_background_color}, '
                f'swatch_size={self.legend_swatch_size}, '
                f'swatch_gap={self.legend_swatch_gap})')

    def set_ruler(self, show: Optional[bool]=None,
                  units: Optional[str]=None,
                  width: Optional[float]=None,
                  divisions: Optional[int]=None,
                  font_size: Optional[int]=None,
                  render: bool=True, quiet: bool=False) -> None:
        """Shows/hides the physical ruler and/or sets its options"""
        if width is not None and not RULER_WIDTH_MIN <= width <= RULER_WIDTH_MAX:
            raise ValueError(f'width={width} not in [{RULER_WIDTH_MIN}, {RULER_WIDTH_MAX}]')
        if divisions is not None and not RULER_DIVISIONS_MIN <= divisions <= RULER_DIVISIONS_MAX:
            raise ValueError(f'divisions={divisions} not in '
                             f'[{RULER_DIVISIONS_MIN}, {RULER_DIVISIONS_MAX}]')
        if font_size is not None and not RULER_FONT_SIZE_MIN <= font_size <= RULER_FONT_SIZE_MAX:
            raise ValueError(f'font_size={font_size} not in '
                             f'[{RULER_FONT_SIZE_MIN}, {RULER_FONT_SIZE_MAX}]')

        if show is not None:
            self.show_ruler = bool(show)
        if units is not None:
            self.ruler_units = str(units).strip()
        if width is not None:
            self.ruler_width = float(width)
        if divisions is not None:
            self.ruler_divisions = int(divisions)
        if font_size is not None:
            self.ruler_font_size = int(font_size)
        parent = self.parent
        ruler = getattr(parent, 'ruler', None)
        if ruler is not None:
            ruler.set_options(
                units=self.ruler_units,
                width_fraction=self.ruler_width,
                divisions=self.ruler_divisions,
                font_size=self.ruler_font_size,
            )
            ruler.set_visible(self.show_ruler)
        actions = getattr(parent, 'actions', None)
        if actions and 'show_ruler' in actions:
            action = actions['show_ruler']
            if action.isChecked() != self.show_ruler:
                action.blockSignals(True)
                action.setChecked(self.show_ruler)
                action.blockSignals(False)
        if render and hasattr(parent, 'vtk_interactor'):
            parent.vtk_interactor.Render()
        if not quiet:
            parent.log_command(
                f'self.settings.set_ruler(show={self.show_ruler}, '
                f'units={self.ruler_units!r}, width={self.ruler_width}, '
                f'divisions={self.ruler_divisions}, font_size={self.ruler_font_size})')

    def _update_legend_style(self) -> None:
        """reapplies the legend style (e.g., the auto text color after a background change)"""
        if hasattr(self.parent, 'scalar_bar'):
            self.parent.scalar_bar.set_style()
        if hasattr(self.parent, 'ruler'):
            self.parent.ruler.set_style()

    def set_colormap(self, colormap: str, render: bool=True) -> None:
        """
        Sets the Preferences colormap

        Notes
        -----
        Results with colormap='' (the legend's "Default") use it, so they
        all follow the change; a result whose legend Color Map was set to
        a named colormap keeps that one.
        """
        if colormap not in COLORMAPS:
            raise ValueError(f'colormap={colormap!r} not in {list(COLORMAPS)}')
        self.colormap = colormap
        self._refresh_fringe()
        self.parent.log_command(f'self.settings.set_colormap({colormap!r})')
        if render:
            self.parent.vtk_interactor.Render()

    def _refresh_fringe(self) -> None:
        """redraws the current fringe and legend with the current settings"""
        parent = self.parent
        icase = getattr(parent, 'icase_fringe', None)
        if icase is None or icase not in getattr(parent, 'result_cases', {}):
            return
        parent.on_fringe(icase, update_legend_window=False, show_msg=False)

    def set_lighting(self, lighting: str, render: bool=True) -> None:
        """
        Sets the lighting of the model and group actors

        Parameters
        ----------
        lighting : str
            'shaded' : the VTK headlight (shows the shape; shading darkens
                       a fringe, so it doesn't match the legend exactly)
            'auto'   : flat when a fringe is shown, shaded otherwise
            'flat'   : no shading; colors are exact
        render : bool; default=True
            render the change
        """
        if lighting not in LIGHTING_MODES:
            raise ValueError(f'lighting={lighting!r} not in {list(LIGHTING_MODES)}')
        self.lighting = lighting
        # also applied by the render observer; this covers no render
        update_actor_lighting(self.parent)
        self.parent.log_command(f'self.settings.set_lighting({lighting!r})')
        if render:
            self.parent.vtk_interactor.Render()

    def __repr__(self) -> str:
        msg = '<Settings>\n'
        for key in object_attributes(self, mode='public', keys_to_skip=['parent']):
            value = getattr(self, key)
            if isinstance(value, tuple):
                value = str(value)
            msg += '  %r = %r\n' % (key, value)
        return msg


def isfloat(value) -> bool:
    """is the value floatable"""
    try:
        float(value)
        return True
    except ValueError:
        return False


def repr_settings(settings: QSettings) -> str:
    """works on a QSettings, not a Settings"""
    msg = 'QSettings:\n'
    for key in sorted(settings.allKeys()):
        value = settings.value(key)
        msg += '    %r : %r\n' % (key, value)
    return msg


def filter_recent_files(recent_files: list[tuple[str, str]]):
    if IS_WINDOWS:
        #recent_files_lower = [fname.lower() for (fname, fmt) in recent_files]]
        recent_files_out = []
        stored_files_lower = set([])
        for i, (fname, geometry_format) in enumerate(recent_files):
            if geometry_format is None or not os.path.exists(fname):
                continue

            fname_abs = os.path.abspath(fname)
            fname_lower = fname.lower()
            if fname_lower in stored_files_lower:
                continue
            stored_files_lower.add(fname_lower)
            recent_files_out.append((fname_lower, geometry_format))
    else:
        recent_files_out = [(fname, fmt) for (fname, fmt) in recent_files
                            if os.path.exists(fname) and fmt is not None]
    return recent_files_out


def force_ranged(value, min_value=None, max_value=None):
    """make sure a value is in the proper range"""
    if min_value is not None and max_value is not None:
        out = max(min(value, max_value), min_value)
    elif min_value is not None:
        out = max(value, min_value)
    elif max_value is not None:
        out = max(value, min_value)
    else:  # pragma: no cover
        raise RuntimeError(value)
    #if out != value:
        #print(out, value)
    return out


def force_color_ranged(color: ColorFloat,
                       default_color: ColorFloat) -> ColorFloat:
    """
    make sure a color is in the proper range
    default if it's out of range
    """
    assert isinstance(color, tuple), color
    if min(color) < 0.0 or max(color) > 1.0:
        return default_color
    return color


def check_length(slot_key_length_defaults: list[Any, str, int, Any])  -> None:
    """sets the value to default it it's the wrong length"""
    for slot, key, length, default in slot_key_length_defaults:
        value = getattr(slot, key)
        if len(value) != length:
            setattr(slot, key, default)


def _set_setting(self, settings: QSettings, setting_keys: list[str],
                 setting_names: list[str], default: Any,
                 save: bool=True, auto_type=None, allow_none: bool=False) -> Any:
    """
    helper method for ``reapply_settings``

    Parameters
    ----------
    settings : QSettings()
        location to pull the value from
    setting_keys : list[str]
        list of names (in order) where key can be pulled from
        useful for deprecations
    setting_names : list[str]
        list of names (in order) where key can be pulled from
        useful for deprecations
    save : bool; default=True
        why would you never save the setting?  testing?
    auto_type : Callable; default=None -> no typing
        int, float
        for list[float], it just iterates over each one and types it
        for arrays, it iterates over it as a list, types it, and arrays the list
        doesn't handle multi-dimensional arrays
    """
    assert isinstance(save, bool), save
    set_name = setting_names[0]
    value = get_setting(settings, setting_keys, setting_names, default,
                        auto_type=auto_type, allow_none=allow_none)
    if save:
        setattr(self, set_name, value)
    return value
