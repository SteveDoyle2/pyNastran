"""
defines:
 - CfdRegionsObject

Live show/hide of CFD regions (Fluent/Cart3D) and multi-region
force/moment summation about a user-defined point.
"""
from __future__ import annotations
from typing import Optional, TYPE_CHECKING
import numpy as np

from pyNastran.utils.convert import convert_pressure, convert_force, convert_length
from pyNastran.converters.aero_common import (
    get_visible_region_index, sum_region_forces_moments, rotate_forces_moments)
from pyNastran.gui.plugins.module import Module
from pyNastran.gui.menus.cfd_regions.cfd_regions import (
    CfdRegionsWindow, PRESSURE_KINDS, get_default_pressure_kind)
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow

POINT_NAME = 'cfd_summation_point'
POINT_COLOR = (1.0, 0.0, 1.0)  # magenta
# the rotated load frame drawn at the summation point; axes are x', y', z'
AXES_ID = 'cfd_summation_axes'
AXES_LABEL = "'"
AXES_NAME = f'Coord {AXES_LABEL}'  # the Edit Geometry Properties name


def get_pressure_scale(scale: float, scale_units: str,
                       units_length: str, units_force: str) -> float:
    """
    Gets the factor that turns the integrated result into a force in the
    GUI's force units

    Parameters
    ----------
    scale : float
        the scale factor (scale_units='') or a pressure (e.g., q)
    scale_units : str
        '' (unitless) or a pressure unit (psf, psi, Pa, kPa, MPa, bar)
    units_length : str
        the GUI length units (the element areas are in units_length^2)
    units_force : str
        the GUI force units

    Returns
    -------
    factor : float
        the multiplier on (result * area)

    Notes
    -----
    The area is in the GUI length units, so q=3040 psf on an inch model
    is 3040/144=21.11 lbf/in^2.  A unitless scale is used as is, which is
    only consistent if the result is already in force/length^2 of the GUI.
    """
    if scale_units == '':
        return scale
    q_psf = convert_pressure(scale, scale_units, 'psf')  # lbf/ft^2
    # lbf/ft^2 -> force/length^2
    length_per_ft = convert_length(1.0, 'ft', units_length)
    return q_psf * convert_force(1.0, 'lbf', units_force) / length_per_ft ** 2


class CfdRegionsObject(Module):
    """
    Stores the per-element CFD data for the loaded Fluent/Cart3D model
    and drives the CFD Regions menu (Tools > CFD Regions...).

    It's a GUI plugin (``pyNastran/gui/plugins/__init__.py``); the GUI
    gets it with ``gui.cfd_regions_obj`` (None if it isn't loaded).

    All arrays are in vtk cell order and in the GUI's (scaled) length units.
    """
    formats = ('cart3d', 'fluent')
    script_methods = ('list_regions', 'set_visible_regions', 'sum_region_loads')

    def __init__(self, gui: MainWindow):
        super().__init__(gui)
        self._window_shown = False
        self._window = None

        self.model_name = ''
        self.region = np.zeros(0, dtype='int32')
        self.area = np.zeros(0, dtype='float64')
        self.centroid = np.zeros((0, 3), dtype='float64')
        self.normal = np.zeros((0, 3), dtype='float64')
        # {name: (nelements,) centroidal pressure}; e.g., Pressure, Cp
        self.pressures: dict[str, np.ndarray] = {}
        # {name: kind}; kind in PRESSURE_KINDS (cp, nondimensional, pressure)
        self.pressure_kinds: dict[str, str] = {}

        self.visible_regions = np.zeros(0, dtype='int32')
        # 0-based cells shown by this menu; None -> all
        self.ielement_visible: Optional[np.ndarray] = None
        self.xyz_sum = np.zeros(3, dtype='float64')
        self.force = np.full(3, np.nan, dtype='float64')
        self.moment = np.full(3, np.nan, dtype='float64')

        # the summed loads in a frame rotated about a global axis
        self.rotation_axis = 'x'
        self.rotation_angle = 0.0
        # columns are x', y', z' in the global frame
        self.rotation_matrix = np.eye(3, dtype='float64')
        self.force_rotated = np.full(3, np.nan, dtype='float64')
        self.moment_rotated = np.full(3, np.nan, dtype='float64')

    @property
    def log(self):
        """the GUI's log"""
        return self.gui.log

    @property
    def settings(self):
        """the GUI settings"""
        return self.gui.settings

    def get_tools_checkables(self):
        """the Tools menu entry"""
        tools = [
            ('cfd_regions', 'CFD Regions...', '', None,
             'Show/Hide Fluent/Cart3D regions and sum their loads', self.set_menu),
        ]
        return tools, {}

    @property
    def is_active(self) -> bool:
        """is there a CFD model loaded"""
        return len(self.region) > 0

    @property
    def region_ids(self) -> np.ndarray:
        """the unique region ids"""
        return np.unique(self.region)

    def clear(self) -> None:
        """removes the model data (e.g., a non-CFD model was loaded)"""
        self.set_model(np.zeros(0, dtype='int32'),
                       np.zeros(0), np.zeros((0, 3)), np.zeros((0, 3)), {})

    def set_model(self, region: np.ndarray,
                  area: np.ndarray,
                  centroid: np.ndarray,
                  normal: np.ndarray,
                  pressures: dict[str, np.ndarray],
                  model_name: str='main',
                  pressure_kinds: Optional[dict[str, str]]=None) -> None:
        """
        Stores the per-element data; called by the Fluent/Cart3D loaders

        Parameters
        ----------
        region : (nelements,) int ndarray
            the region of every vtk cell
        area : (nelements,) float ndarray
            the element area in the GUI length units^2
        centroid : (nelements, 3) float ndarray
            the element centroid in the GUI length units
        normal : (nelements, 3) float ndarray
            the element unit normal
        pressures : dict[str, (nelements,) float ndarray]
            the pressure-like centroidal results that can be summed
            (e.g., {'Pressure': p, 'Cp': cp})
        model_name : str; default='main'
            the model name
        pressure_kinds : dict[str, str]; default=None -> guess from the name
            {name: kind}, where kind is:
             - cp: a pressure coefficient (the scale is q)
             - nondimensional: p/pref (e.g., Cart3D; the scale is pref)
             - pressure: dimensional, in the GUI units (unitless scale)
        """
        nelements = len(region)
        assert len(area) == nelements, (len(area), nelements)
        assert centroid.shape == (nelements, 3), (centroid.shape, nelements)
        assert normal.shape == (nelements, 3), (normal.shape, nelements)
        for name, pressure in pressures.items():
            assert len(pressure) == nelements, (name, len(pressure), nelements)

        self.model_name = model_name
        self.region = np.asarray(region)
        self.area = np.asarray(area, dtype='float64')
        self.centroid = np.asarray(centroid, dtype='float64')
        self.normal = np.asarray(normal, dtype='float64')
        self.pressures = {name: np.asarray(value, dtype='float64')
                          for name, value in pressures.items()}
        if pressure_kinds is None:
            pressure_kinds = {}
        self.pressure_kinds = {
            name: pressure_kinds.get(name, get_default_pressure_kind(name))
            for name in pressures}
        for name, kind in self.pressure_kinds.items():
            assert kind in PRESSURE_KINDS, (name, kind, PRESSURE_KINDS)
        self.visible_regions = self.region_ids
        self.ielement_visible = None
        self.force = np.full(3, np.nan, dtype='float64')
        self.moment = np.full(3, np.nan, dtype='float64')
        self.force_rotated = np.full(3, np.nan, dtype='float64')
        self.moment_rotated = np.full(3, np.nan, dtype='float64')
        self.hide_summation_point()
        if self._window_shown:
            self._window.update_model(self.get_window_data())

    #---------------------------------------------------------------------------
    # show/hide
    def apply_settings(self, render: bool=True) -> None:
        """applies the Preferences Regions (Include)/(Remove) to the view"""
        if not self.is_active:
            return
        other_settings = self.gui.settings.other_settings
        self.set_include_remove(other_settings.cart3d_fluent_include,
                                other_settings.cart3d_fluent_remove,
                                render=render)

    def set_include_remove(self, regions_to_include=(), regions_to_remove=(),
                           render: bool=True) -> None:
        """shows the include list (all if empty) minus the remove list"""
        ielement = get_visible_region_index(
            self.region, regions_to_include, regions_to_remove)
        region_ids = np.unique(self.region[ielement])
        self._show_elements(ielement, region_ids, render=render)

    def set_visible_regions(self, region_ids, render: bool=True) -> None:
        """
        Shows only the specified regions (live; no reload/restart)

        Parameters
        ----------
        region_ids : list[int]
            the regions to show
        """
        if not self.is_active:
            self.log.error('No Fluent/Cart3D model is loaded.')
            return
        region_ids = np.unique(np.asarray(list(region_ids), dtype=self.region.dtype))
        missing = np.setdiff1d(region_ids, self.region_ids)
        if len(missing):
            self.log.warning(f'regions={missing.tolist()} are not in the model; '
                             f'regions={self.region_ids.tolist()}')
        ielement = np.where(np.isin(self.region, region_ids))[0]
        self._show_elements(ielement, region_ids, render=render)
        self.gui.log_command(
            f'self.cfd_regions_obj.set_visible_regions({region_ids.tolist()})')

    def _show_elements(self, ielement: np.ndarray, region_ids: np.ndarray,
                       render: bool=True) -> None:
        self.visible_regions = np.intersect1d(region_ids, self.region_ids)
        self.ielement_visible = None if len(ielement) == len(self.region) else ielement
        if len(ielement) == 0:
            # an empty selection shows nothing, which looks like a crash
            self.log.warning('no regions are shown')
        gui = self.gui
        gui.show_ids_mask(ielement.astype('int64'))
        if render:
            gui.Render()

    def filter_ids_to_show(self, ids_to_show: np.ndarray) -> np.ndarray:
        """
        Removes the hidden CFD cells from a list of 0-based cells to show

        Posting a group (e.g., 'main') would otherwise re-show the hidden
        regions.
        """
        if self.ielement_visible is None:
            return ids_to_show
        return np.intersect1d(ids_to_show, self.ielement_visible)

    #---------------------------------------------------------------------------
    # loads
    def sum_loads(self, xyz_sum,
                  pressure_name: str='',
                  scale: float=1.0,
                  scale_units: str='',
                  show_point: bool=True,
                  region_ids=None,
                  rotation_axis: str='',
                  rotation_angle: Optional[float]=None) -> tuple[np.ndarray, np.ndarray]:
        """
        Sums the forces/moments of the shown regions about a point

        Parameters
        ----------
        xyz_sum : (3,) float ndarray
            the summation point in the global frame (GUI length units)
        pressure_name : str; default=''
            the result to integrate (e.g., 'Pressure', 'Cp');
            '' -> the first one
        scale : float; default=1.0
            pressure scale factor (e.g., q to turn Cp into a pressure)
        scale_units : str; default=''
            '' -> scale is unitless (used as is)
            psf, psi, Pa, kPa, MPa, bar -> scale is a pressure (e.g., q),
            which is converted to the GUI force/length^2 units
        show_point : bool; default=True
            draw the summation point
        region_ids : list[int]; default=None -> the shown regions
            the regions to sum
        rotation_axis : str; default='' -> the current one (x)
            x, y, z; see rotate_loads
        rotation_angle : float; default=None -> the current one (0.0)
            degrees; see rotate_loads

        Returns
        -------
        force : (3,) float ndarray
            Fx, Fy, Fz in the global frame
        moment : (3,) float ndarray
            Mx, My, Mz about xyz_sum in the global frame

        Notes
        -----
        The loads in the rotated frame are in force_rotated/moment_rotated.

        """
        if not self.is_active:
            raise RuntimeError('No Fluent/Cart3D model is loaded.')
        if len(self.pressures) == 0:
            raise RuntimeError('No pressure results are loaded.')
        if pressure_name == '':
            pressure_name = next(iter(self.pressures))
        if pressure_name not in self.pressures:
            raise KeyError(f'pressure_name={pressure_name!r} not in '
                           f'{list(self.pressures)}')
        if region_ids is None:
            region_ids = self.visible_regions
        region_ids = np.unique(np.asarray(list(region_ids), dtype=self.region.dtype))
        xyz_sum = np.asarray(xyz_sum, dtype='float64').ravel()

        other_settings = self.gui.settings.other_settings
        factor = get_pressure_scale(scale, scale_units, other_settings.units_length,
                                    other_settings.units_force)
        force, moment, nelements = sum_region_forces_moments(
            self.pressures[pressure_name], self.area, self.centroid,
            self.normal, self.region, region_ids, xyz_sum, scale=factor)
        self.xyz_sum = xyz_sum
        self.force = force
        self.moment = moment

        gui = self.gui
        length = other_settings.units_length
        force_units = other_settings.units_force
        gui.log_info(
            f'CFD loads: {pressure_name}*{scale:g}{" " + scale_units if scale_units else ""} '
            f'(factor={factor:g}); regions={region_ids.tolist()}; '
            f'nelements={nelements}; xyz_sum={xyz_sum.tolist()} ({length}); global frame\n'
            f'  F = [{force[0]:.6g}, {force[1]:.6g}, {force[2]:.6g}] ({force_units})\n'
            f'  M = [{moment[0]:.6g}, {moment[1]:.6g}, {moment[2]:.6g}] ({length}-{force_units})')
        gui.log_command(
            f'self.cfd_regions_obj.sum_loads({xyz_sum.tolist()}, '
            f'pressure_name={pressure_name!r}, scale={scale!r}, '
            f'scale_units={scale_units!r}, show_point={show_point}, '
            f'region_ids={region_ids.tolist()})')
        if show_point:
            self.show_summation_point(xyz_sum, render=False)
        self.rotate_loads(rotation_axis, rotation_angle, show_axes=show_point)
        return force, moment

    def rotate_loads(self, rotation_axis: str='',
                     rotation_angle: Optional[float]=None,
                     show_axes: bool=True,
                     render: bool=True) -> tuple[np.ndarray, np.ndarray]:
        """
        Transforms the last summed loads into a frame that is the global
        frame rotated about x, y, or z (no re-summing needed)

        Parameters
        ----------
        rotation_axis : str; default='' -> the current one
            x, y, z; the global axis to rotate about
        rotation_angle : float; default=None -> the current one
            the right-hand rotation in degrees (e.g., 45 about x)
        show_axes : bool; default=True
            draw the rotated x', y', z' axes at the summation point

        Returns
        -------
        force_rotated / moment_rotated : (3,) float ndarray
            the loads in the rotated frame (about the summation point)
        """
        if rotation_axis == '':
            rotation_axis = self.rotation_axis
        if rotation_angle is None:
            rotation_angle = self.rotation_angle
        rotation_angle = float(rotation_angle)
        if not np.all(np.isfinite(self.force)):
            raise RuntimeError('Sum the loads before rotating them.')
        force_rotated, moment_rotated, rotation_matrix = rotate_forces_moments(
            self.force, self.moment, rotation_axis, rotation_angle)
        self.rotation_axis = rotation_axis
        self.rotation_angle = rotation_angle
        self.rotation_matrix = rotation_matrix
        self.force_rotated = force_rotated
        self.moment_rotated = moment_rotated

        gui = self.gui
        if rotation_angle != 0.0:
            gui.log_info(
                f'CFD loads rotated {rotation_angle:g} deg about {rotation_axis}:\n'
                f"  F' = [{force_rotated[0]:.6g}, {force_rotated[1]:.6g}, {force_rotated[2]:.6g}]\n"
                f"  M' = [{moment_rotated[0]:.6g}, {moment_rotated[1]:.6g}, {moment_rotated[2]:.6g}]")
        gui.log_command(
            f'self.cfd_regions_obj.rotate_loads({rotation_axis!r}, {rotation_angle!r}, '
            f'show_axes={show_axes})')
        if show_axes:
            self.show_summation_axes(render=False)
        if render:
            gui.Render()
        return force_rotated, moment_rotated

    def show_summation_axes(self, render: bool=True) -> None:
        """draws the rotated x', y', z' axes at the summation point"""
        gui = self.gui
        settings = gui.settings
        # create_coordinate_system sets settings.dim_max, so pass the current one
        gui.tool_actions.create_coordinate_system(
            AXES_ID, settings.dim_max, label=AXES_LABEL, origin=self.xyz_sum,
            matrix_3x3=self.rotation_matrix, coord_type='xyz')
        gui.axes[AXES_ID].VisibilityOn()
        gui.geometry_properties[AXES_NAME].is_visible = True
        if render:
            gui.Render()

    def show_summation_point(self, xyz_sum, point_size: int=15,
                             render: bool=True) -> None:
        """draws the summation point (editable in Edit Geometry Properties)"""
        gui = self.gui
        xyz = np.asarray(xyz_sum, dtype='float64').reshape(1, 3)
        elements = np.zeros((1, 1), dtype='int32')
        if POINT_NAME in gui.geometry_properties:
            # keep the user's color/point size (Edit Geometry Properties)
            gui.geometry_properties[POINT_NAME].is_visible = True
        etype = 1  # vtkVertex
        gui.vtk_actor_actions.create_grid_from_nodes_elements_etype(
            POINT_NAME, xyz, elements, etype, POINT_COLOR,
            point_size=point_size, representation='point', add=True,
            visible_in_geometry_properties=True)
        gui.geometry_actors[POINT_NAME].VisibilityOn()
        if render:
            gui.Render()

    def hide_summation_point(self) -> None:
        """hides the summation point"""
        gui = self.gui
        if POINT_NAME in gui.geometry_actors:
            gui.geometry_actors[POINT_NAME].VisibilityOff()
            gui.geometry_properties[POINT_NAME].is_visible = False
        if AXES_ID in gui.axes:
            gui.axes[AXES_ID].VisibilityOff()
            gui.geometry_properties[AXES_NAME].is_visible = False

    #---------------------------------------------------------------------------
    # menu
    def get_window_data(self) -> dict:
        """gets the input data for the CfdRegionsWindow"""
        other_settings = self.gui.settings.other_settings
        data = {
            'font_size': self.gui.settings.font_size,
            'region_ids': self.region_ids,
            'visible_regions': self.visible_regions,
            'pressure_names': list(self.pressures),
            'pressure_kinds': dict(self.pressure_kinds),
            'xyz_sum': self.xyz_sum,
            'units_length': other_settings.units_length,
            'units_force': other_settings.units_force,
            'rotation_axis': self.rotation_axis,
            'rotation_angle': self.rotation_angle,
            'clicked_ok': False,
            'close': False,
        }
        return data

    def set_menu(self) -> None:
        """opens the CFD Regions menu (non-modal, so the view stays live)"""
        if not self.is_active:
            self.log.error('No Fluent/Cart3D model is loaded.')
            return
        if not self._window_shown:
            data = self.get_window_data()
            self._window = self.add_window(CfdRegionsWindow(data, win_parent=self.gui))
            self._window.show()
            self._window_shown = True
        else:
            self._window.activateWindow()

    def on_window_closed(self) -> None:
        """called by the window when it closes"""
        if self._window in self.windows:
            self.windows.remove(self._window)
        self._window = None
        self._window_shown = False

    def get_load_summary(self) -> Optional[str]:
        """the last summation as text"""
        if not np.all(np.isfinite(self.force)):
            return None
        f, m = self.force, self.moment
        return (f'Fx={f[0]:.6g} Fy={f[1]:.6g} Fz={f[2]:.6g}\n'
                f'Mx={m[0]:.6g} My={m[1]:.6g} Mz={m[2]:.6g}')

    def list_regions(self) -> dict:
        """Return loaded CFD region ids, visible regions, and available pressures."""
        return {
            'is_active': bool(self.is_active),
            'region_ids': [int(r) for r in self.region_ids.tolist()],
            'visible_regions': [int(r) for r in self.visible_regions.tolist()],
            'pressures': list(self.pressures),
            'pressure_kinds': dict(self.pressure_kinds),
        }

    def sum_region_loads(self, xyz_sum=(0.0, 0.0, 0.0),
                         pressure_name: str = '',
                         scale: float = 1.0,
                         scale_units: str = '',
                         show_point: bool = True,
                         region_ids=None,
                         rotation_axis: str = '',
                         rotation_angle: Optional[float] = None) -> dict:
        """Sum forces and moments over CFD regions and return a JSON-friendly dict."""
        force, moment = self.sum_loads(
            xyz_sum, pressure_name=pressure_name, scale=scale,
            scale_units=scale_units, show_point=show_point,
            region_ids=region_ids, rotation_axis=rotation_axis,
            rotation_angle=rotation_angle)
        return {
            'xyz_sum': [float(v) for v in self.xyz_sum],
            'force': [float(v) for v in force],
            'moment': [float(v) for v in moment],
            'rotation_axis': self.rotation_axis,
            'rotation_angle': float(self.rotation_angle),
            'force_rotated': [float(v) for v in self.force_rotated],
            'moment_rotated': [float(v) for v in self.moment_rotated],
        }


if __name__ == '__main__':  # pragma: no cover
    # debug this menu on its own (see pyNastran.gui.menus.menu_debug)
    import os
    from pyNastran.gui.menus.menu_debug import PKG_PATH, run_menu
    run_menu('cfd_regions', 'CFD Regions...',
             default_input=os.path.join(PKG_PATH, 'converters', 'cart3d', 'models', 'threePlugs.a.tri'),
             default_results='',
             default_format='cart3d')
