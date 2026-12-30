"""
Headless section cuts for the pyNastran GUI (see ``headless.py``):

- ``section_cut_loads``: GPFORCE / Shear-Moment-Torque (SMT) multi-station
  sweeps and single-station interface-load resultants (JSON-serializable).
- ``section_cut_result``: scalar/fringe cutting-plane slices along model edges
  or faces (JSON-serializable).
- ``draw_section_cut``: temporary 3D VTK overlay actors (cutting plane,
  station march line/markers, local axes, and optional resultant load arrows).
- ``validate_section_cut_options``: upfront option validation.
"""
from __future__ import annotations
import inspect
from typing import Any, Iterable, Optional, Sequence, TYPE_CHECKING

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkCommonCore import vtkPoints
from vtkmodules.vtkCommonDataModel import vtkCellArray, vtkPolyData
from vtkmodules.vtkRenderingCore import vtkActor, vtkPolyDataMapper, vtkProp

from pyNastran.bdf.cards.coordinate_systems import CORD2R
from pyNastran.bdf.mesh_utils.cut.cut_edge_model_by_plane import cut_edge_model_by_coord
from pyNastran.bdf.mesh_utils.cut.cut_model_by_plane import (
    cut_face_model_by_coord,
    get_element_centroids as get_bdf_element_centroids,
    get_nid_cd_xyz_cid0,
)
from pyNastran.bdf.mesh_utils.cut.utils import p1_p2_zaxis_to_cord2r
from pyNastran.op2.tables.ogf_gridPointForces.smt import (
    get_xyz_stations,
    setup_coord_from_plane,
    write_smt_to_csv,
)
from pyNastran.gui.headless_cases import (
    _case_arrays,
    _float_or_none,
    find_case,
    get_case_titles,
    get_node_xyz,
)
from pyNastran.gui.headless_draw import (
    FORCE_COLOR,
    MOMENT_COLOR,
    _arrow_actor,
    _arrow_polydata,
    _create_label,
    _create_point_actor,
    draw_load_arrows,
)
from pyNastran.gui.utils.group_utils import (
    _parse_ids,
    resolve_group_spec,
)

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.bdf import BDF
    from pyNastran.gui.main_window import MainWindow


SECTION_CUT_METHODS = ('Vector', 'CORD2R', 'Coord ID', 'Z-Axis Projection')
_SECTION_CUT_METHODS_LOWER = {m.lower(): m for m in SECTION_CUT_METHODS}

STATION_LOCATIONS = ('End-Origin', 'X', 'Y', 'Z')
_STATION_LOCATIONS_LOWER = {s.lower(): s for s in STATION_LOCATIONS}

CUT_TYPES = ('edge', 'face')


def _validate_vec3(value: Any, name: str, where: str='section_cut') -> np.ndarray:
    """Validates a 3-element finite float sequence and returns a float64 (3,) array."""
    if value is None or isinstance(value, (str, bytes, dict, bool)):
        raise ValueError(f'{where}: {name} must be a 3-element sequence of floats; got {value!r}')
    try:
        arr = np.asarray(value, dtype='float64')
    except (TypeError, ValueError) as exc:
        raise ValueError(f'{where}: {name} must be a 3-element sequence of floats; got {value!r}') from exc
    if arr.shape != (3,) or not np.all(np.isfinite(arr)):
        raise ValueError(f'{where}: {name} must be 3 finite floats; got {value!r}')
    return arr


def _validate_nonneg_int(value: Any, name: str, where: str='section_cut') -> int:
    if isinstance(value, bool) or not isinstance(value, (int, np.integer)) or int(value) < 0:
        raise ValueError(f'{where}: {name}={value!r} must be an integer >= 0')
    return int(value)


def _validate_pos_float(value: Any, name: str, where: str='section_cut',
                        allow_zero: bool=False) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float, np.integer, np.floating)):
        raise ValueError(f'{where}: {name}={value!r} must be a finite number')
    fval = float(value)
    if not np.isfinite(fval) or (fval < 0. if allow_zero else fval <= 0.):
        op = '>=' if allow_zero else '>'
        raise ValueError(f'{where}: {name}={value!r} must be finite and {op} 0')
    return fval


def validate_section_cut_options(
    p1: Any=None,
    p2: Any=None,
    p3: Any=None,
    zaxis: Any=None,
    method: Optional[str]=None,
    cid_p1: int=0,
    cid_p2: int=0,
    cid_p3: int=0,
    cid_zaxis: int=0,
    nplanes: Optional[int]=None,
    stations: Optional[Sequence[float]]=None,
    station_location: Optional[str]=None,
    cut_type: Optional[str]=None,
    itime: Optional[int]=None,
    nodes_tol: Optional[float]=None,
    ytol: Optional[float]=None,
    plane_atol: Optional[float]=None,
    length_scale: Optional[float]=None,
    force_scale: Optional[float]=None,
    moment_scale: Optional[float]=None,
    color: Optional[Sequence[float]]=None,
    opacity: Optional[float]=None,
    line_width: Optional[float]=None,
    point_size: Optional[float]=None,
    arrow_length: Optional[float]=None,
    where: str='section_cut',
) -> None:
    """
    Validates section-cut options upfront (before model load or execution).

    Raises
    ------
    ValueError
        if any provided option is invalid
    """
    if p1 is not None:
        _validate_vec3(p1, 'p1', where=where)
    if p2 is not None:
        _validate_vec3(p2, 'p2', where=where)
    if p3 is not None:
        _validate_vec3(p3, 'p3', where=where)
    if zaxis is not None:
        zvec = _validate_vec3(zaxis, 'zaxis', where=where)
        if method is None or str(method).strip().lower() in {'vector', 'z-axis projection'}:
            if float(np.linalg.norm(zvec)) == 0.:
                raise ValueError(f'{where}: zaxis must be non-zero; got {zaxis!r}')

    if method is not None:
        if not isinstance(method, str) or method.strip().lower() not in _SECTION_CUT_METHODS_LOWER:
            raise ValueError(
                f'{where}: method={method!r} not in {list(SECTION_CUT_METHODS)}')

    _validate_nonneg_int(cid_p1, 'cid_p1', where=where)
    _validate_nonneg_int(cid_p2, 'cid_p2', where=where)
    _validate_nonneg_int(cid_p3, 'cid_p3', where=where)
    _validate_nonneg_int(cid_zaxis, 'cid_zaxis', where=where)

    if nplanes is not None:
        if isinstance(nplanes, bool) or not isinstance(nplanes, (int, np.integer)) or int(nplanes) < 1:
            raise ValueError(f'{where}: nplanes={nplanes!r} must be an integer >= 1')

    if stations is not None:
        if isinstance(stations, (str, bytes, dict)):
            raise ValueError(f'{where}: stations must be a 1D sequence of finite floats')
        try:
            s_arr = np.asarray(stations, dtype='float64')
        except (TypeError, ValueError) as exc:
            raise ValueError(f'{where}: stations must be a 1D sequence of finite floats') from exc
        if s_arr.ndim != 1 or len(s_arr) == 0 or not np.all(np.isfinite(s_arr)):
            raise ValueError(f'{where}: stations must be a non-empty 1D sequence of finite floats')

    if station_location is not None:
        if (not isinstance(station_location, str) or
                station_location.strip().lower() not in _STATION_LOCATIONS_LOWER):
            raise ValueError(
                f'{where}: station_location={station_location!r} not in {list(STATION_LOCATIONS)}')

    if cut_type is not None:
        if not isinstance(cut_type, str) or cut_type.strip().lower() not in CUT_TYPES:
            raise ValueError(f'{where}: cut_type={cut_type!r} not in {list(CUT_TYPES)}')

    if itime is not None:
        _validate_nonneg_int(itime, 'itime', where=where)

    if nodes_tol is not None:
        _validate_pos_float(nodes_tol, 'nodes_tol', where=where, allow_zero=True)
    if ytol is not None:
        _validate_pos_float(ytol, 'ytol', where=where, allow_zero=False)
    if plane_atol is not None:
        _validate_pos_float(plane_atol, 'plane_atol', where=where, allow_zero=True)

    if length_scale is not None:
        _validate_pos_float(length_scale, 'length_scale', where=where)
    if force_scale is not None:
        _validate_pos_float(force_scale, 'force_scale', where=where)
    if moment_scale is not None:
        _validate_pos_float(moment_scale, 'moment_scale', where=where)

    if color is not None:
        cvec = _validate_vec3(color, 'color', where=where)
        if not np.all((cvec >= 0.) & (cvec <= 1.)):
            raise ValueError(f'{where}: color={color!r} entries must be in [0, 1]')

    if opacity is not None:
        op = _validate_pos_float(opacity, 'opacity', where=where, allow_zero=True)
        if op > 1.0:
            raise ValueError(f'{where}: opacity={opacity!r} must be in [0, 1]')

    if line_width is not None:
        _validate_pos_float(line_width, 'line_width', where=where)
    if point_size is not None:
        _validate_pos_float(point_size, 'point_size', where=where)
    if arrow_length is not None:
        _validate_pos_float(arrow_length, 'arrow_length', where=where)


def _get_bdf_model(gui: MainWindow) -> BDF:
    """Gets the loaded Nastran BDF model from ``gui`` or raises ValueError."""
    model = getattr(gui, 'model', None)
    if model is None:
        models = getattr(gui, 'models', None)
        if isinstance(models, dict):
            name = getattr(gui, 'name', 'main')
            model = models.get(name) if name in models else models.get('main')
    if model is None or not (hasattr(model, 'coords') and hasattr(model, 'elements') and
                             hasattr(model, 'get_displacement_index_xyz_cp_cd')):
        raise ValueError('Section cuts require a loaded Nastran BDF model (gui.model)')
    return model


def _resolve_gpforce_case(gui: MainWindow, icase: Optional[int | str]) -> tuple[int, Any, str, int]:
    """Resolves a GridPointForceResult case; auto-selects when icase is None and unique."""
    titles = get_case_titles(gui)
    if icase is None:
        candidates = [
            key for key, (obj, _res) in sorted(gui.result_cases.items())
            if hasattr(obj, 'gpforce_array')
        ]
        if len(candidates) == 0:
            raise ValueError(
                'No GridPointForceResult (GPFORCE) case found in loaded results; '
                'ensure GPFORCE output is present in the OP2')
        if len(candidates) > 1:
            listing = '\n'.join(f'  {k}: {titles.get(k, "")}' for k in candidates)
            raise ValueError(
                f'Found {len(candidates)} GridPointForceResult cases; specify icase:\n{listing}')
        resolved = candidates[0]
    else:
        resolved = find_case(gui, icase)

    obj, _res = gui.result_cases[resolved]
    title = titles.get(resolved, str(resolved))
    if not hasattr(obj, 'gpforce_array'):
        raise ValueError(
            f'icase={resolved} ({title!r}) is not a GridPointForceResult '
            '(missing gpforce_array)')
    return resolved, obj.gpforce_array, title, int(obj.subcase_id)


def _resolve_section_element_ids(
    gui: MainWindow,
    element_ids: Optional[int | str | Iterable[int]],
    group: Optional[str | dict[str, Any]],
) -> Optional[np.ndarray]:
    """Resolves optional element_ids and/or group into sorted unique int64 element IDs."""
    selected: Optional[np.ndarray] = None
    if element_ids is not None:
        selected = _parse_ids(element_ids)
    if group is not None:
        if isinstance(group, str):
            gui_groups = getattr(gui, 'groups', None)
            if not isinstance(gui_groups, dict) or group not in gui_groups:
                available = sorted(gui_groups) if isinstance(gui_groups, dict) else []
                raise ValueError(f'group={group!r} not found; available groups: {available}')
            grp_eids = np.unique(np.asarray(gui_groups[group].element_ids, dtype='int64'))
        elif isinstance(group, dict):
            grp_eids = resolve_group_spec(gui, group)
        else:
            raise ValueError(f'group must be a group name str or spec dict; got {group!r}')
        selected = grp_eids if selected is None else np.intersect1d(selected, grp_eids).astype('int64')
    return selected


def _max_abs_components(arr: np.ndarray) -> list[Optional[float]]:
    """Returns [max|c0|, max|c1|, max|c2|] across rows (None where all NaN)."""
    out: list[Optional[float]] = []
    for col in range(3):
        vals = arr[:, col]
        finite = vals[np.isfinite(vals)]
        out.append(float(np.abs(finite).max()) if len(finite) else None)
    return out


def _plot_section_cut_loads(
    plot_filename: str,
    stations: np.ndarray,
    force_sum: np.ndarray,
    moment_sum: np.ndarray,
    title: str,
    subcase_id: int,
    xlabel: str,
    length_unit: str,
    force_unit: str,
    moment_unit: str,
) -> None:
    """Saves a 2-panel (Forces + Moments vs Station) PNG without leaking figures."""
    import matplotlib.pyplot as plt

    length_sfx = f' ({length_unit})' if length_unit else ''
    force_sfx = f' ({force_unit})' if force_unit else ''
    moment_sfx = f' ({moment_unit})' if moment_unit else ''
    marker = '-o' if len(stations) > 1 else 'o'

    fig, (ax_f, ax_m) = plt.subplots(2, 1, sharex=True, figsize=(8, 6))
    try:
        ax_f.plot(stations, force_sum[:, 0], marker, label='Fx')
        ax_f.plot(stations, force_sum[:, 1], marker, label='Fy')
        ax_f.plot(stations, force_sum[:, 2], marker, label='Fz')
        ax_f.set_ylabel(f'Force{force_sfx}')
        ax_f.legend()
        ax_f.grid(True)

        ax_m.plot(stations, moment_sum[:, 0], marker, label='Mx')
        ax_m.plot(stations, moment_sum[:, 1], marker, label='My')
        ax_m.plot(stations, moment_sum[:, 2], marker, label='Mz')
        ax_m.set_xlabel(f'{xlabel}{length_sfx}')
        ax_m.set_ylabel(f'Moment{moment_sfx}')
        ax_m.legend()
        ax_m.grid(True)

        fig.suptitle(f'{title} (Subcase {subcase_id})')
        fig.tight_layout()
        fig.savefig(plot_filename, dpi=150)
    finally:
        plt.close(fig)


def _plot_section_cut_result(
    plot_filename: str,
    local_x: np.ndarray,
    values: np.ndarray,
    title: str,
) -> None:
    """Saves a Local X vs Value PNG without leaking figures."""
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(8, 4.5))
    try:
        marker = '-o' if len(local_x) > 1 else 'o'
        ax.plot(local_x, values, marker)
        ax.set_xlabel('Local X')
        ax.set_ylabel(title)
        ax.set_title(f'Section Cut: {title}')
        ax.grid(True)
        fig.tight_layout()
        fig.savefig(plot_filename, dpi=150)
    finally:
        plt.close(fig)


def section_cut_loads(
    gui: MainWindow,
    icase: Optional[int | str]=None,
    p1: Sequence[float] | np.ndarray=(0., 0., 0.),
    p2: Sequence[float] | np.ndarray=(1., 0., 0.),
    p3: Optional[Sequence[float] | np.ndarray]=None,
    zaxis: Sequence[float] | np.ndarray=(0., 0., 1.),
    method: str='Vector',
    cid_p1: int=0,
    cid_p2: int=0,
    cid_p3: int=0,
    cid_zaxis: int=0,
    nplanes: int=20,
    stations: Optional[Sequence[float]]=None,
    station_location: str='End-Origin',
    element_ids: Optional[int | str | Iterable[int]]=None,
    group: Optional[str | dict[str, Any]]=None,
    itime: int=0,
    nodes_tol: Optional[float]=None,
    length_scale: float=1.0,
    length_unit: str='',
    force_scale: float=1.0,
    force_unit: str='',
    moment_scale: float=1.0,
    moment_unit: str='',
    csv_filename: Optional[str]=None,
    plot_filename: Optional[str]=None,
) -> dict[str, Any]:
    """
    Computes GPFORCE section-cut resultant forces and moments (multi-station
    Shear-Moment-Torque sweep or single-station interface load resultant).

    Parameters
    ----------
    gui : MainWindow
        headless GUI instance with a loaded Nastran BDF model and OP2 results
    icase : int, str, or None; default=None
        GPFORCE result case (see ``find_case``). When ``None``, auto-selects
        if there is exactly one ``GridPointForceResult`` case.
    p1, p2 : (3,) float sequence
        Origin and XZ-plane definition (meaning depends on ``method``).
    p3 : (3,) float sequence or None; default=None
        End point for a multi-station SMT sweep. When ``None`` (or
        ``nplanes == 1`` or ``len(stations) == 1``), computes a single-station
        interface-load resultant at ``p1`` without calling the multi-station
        loop that requires ``len(stations) >= 2``.
    zaxis : (3,) float sequence; default=(0., 0., 1.)
        Z-axis direction/point depending on ``method``.
    method : str; default='Vector'
        One of ``'Vector'``, ``'CORD2R'``, ``'Coord ID'``,
        ``'Z-Axis Projection'``.
    cid_p1, cid_p2, cid_p3, cid_zaxis : int; default=0
        Coordinate system IDs for ``p1``, ``p2``, ``p3``, ``zaxis``.
    nplanes : int; default=20
        Number of stations for a sweep when ``stations`` is ``None``.
    stations : (n,) float sequence or None; default=None
        Explicit station offsets along the march axis.
    station_location : str; default='End-Origin'
        Station axis reporting mode: ``'End-Origin'``, ``'X'``, ``'Y'``, ``'Z'``.
    element_ids : int, str (Patran syntax), or iterable of int; default=None
        Subset of elements to include in the free-body cut.
    group : str or dict; default=None
        Group name in ``gui.groups`` or group spec dict (resolved via
        ``resolve_group_spec``). Intersected with ``element_ids`` if both given.
    itime : int; default=0
        Time/mode index into the GPFORCE array.
    nodes_tol : float or None; default=None
        Boundary node inclusion tolerance along the march axis.
    length_scale, force_scale, moment_scale : float; default=1.0
        Output unit scale factors.
    length_unit, force_unit, moment_unit : str; default=''
        Output unit labels.
    csv_filename : str or None; default=None
        Optional CSV output path (written with scaled stations, origins,
        forces, moments).
    plot_filename : str or None; default=None
        Optional 2-panel (Forces + Moments vs Station) PNG output path.

    Returns
    -------
    result : dict[str, Any]
        JSON-serializable dictionary containing ``icase``, ``title``,
        ``subcase_id``, ``itime``, ``method``, ``station_location``,
        ``units``, ``coord_origin``, ``coord_axes``, ``march_axis``,
        ``stations``, ``origins``, ``forces``, ``moments``, ``nelems``,
        ``nnodes``, ``max_abs_force``, ``max_abs_moment``.
    """
    validate_section_cut_options(
        p1=p1, p2=p2, p3=p3, zaxis=zaxis, method=method,
        cid_p1=cid_p1, cid_p2=cid_p2, cid_p3=cid_p3, cid_zaxis=cid_zaxis,
        nplanes=nplanes, stations=stations, station_location=station_location,
        itime=itime, nodes_tol=nodes_tol,
        length_scale=length_scale, force_scale=force_scale, moment_scale=moment_scale,
        where='section_cut_loads',
    )

    p1_arr = np.asarray(p1, dtype='float64')
    p2_arr = np.asarray(p2, dtype='float64')
    p3_arr = None if p3 is None else np.asarray(p3, dtype='float64')
    zaxis_arr = np.asarray(zaxis, dtype='float64')

    model = _get_bdf_model(gui)
    for cname, cid in (('cid_p1', cid_p1), ('cid_p2', cid_p2),
                       ('cid_p3', cid_p3), ('cid_zaxis', cid_zaxis)):
        if cid not in model.coords:
            raise ValueError(
                f'section_cut_loads: {cname}={cid} not in model.coords '
                f'({sorted(model.coords)})')

    icase_id, gpforce, title, subcase_id = _resolve_gpforce_case(gui, icase)
    ntimes = getattr(gpforce, 'ntimes', None)
    if ntimes is not None and not (0 <= itime < ntimes):
        raise ValueError(f'section_cut_loads: itime={itime} out of range [0, {ntimes})')

    nids, nid_cd, icd_transform, xyz_cid0 = get_nid_cd_xyz_cid0(model)
    eids, element_centroids_cid0 = get_bdf_element_centroids(model, fdtype='float64')

    selected_eids = _resolve_section_element_ids(gui, element_ids, group)
    if selected_eids is not None:
        in_model = np.isin(selected_eids, eids)
        if not in_model.all():
            missing = selected_eids[~in_model]
            gui.log.warning(
                f'section_cut_loads: skipping {len(missing)} element IDs not in model.elements')
        matched = selected_eids[in_model]
        if len(matched) == 0:
            raise ValueError('section_cut_loads: no matching elements selected for section cut')
        ieids = np.searchsorted(eids, matched)
        eids = matched
        element_centroids_cid0 = element_centroids_cid0[ieids, :]

    if len(eids) == 0:
        raise ValueError('section_cut_loads: model has no elements')

    dxyz = np.abs(xyz_cid0.max(axis=0) - xyz_cid0.min(axis=0))
    dim_max = float(dxyz.max()) if float(dxyz.max()) > 0. else 1.0

    is_single_station = (
        (stations is not None and len(stations) == 1) or
        (stations is None and (p3_arr is None or int(nplanes) == 1))
    )

    if is_single_station:
        xyz1, _xyz2, _z_global, _i, _k, origin, zaxis2, xzplane = p1_p2_zaxis_to_cord2r(
            model, p1_arr, p2_arr, zaxis_arr,
            cid_p1=cid_p1, cid_p2=cid_p2, cid_zaxis=cid_zaxis,
            method=method,
        )
        coord = CORD2R(-1, origin=origin, zaxis=zaxis2, xzplane=xzplane)
        if p3_arr is not None:
            xyz3 = model.coords[cid_p3].transform_node_to_global(p3_arr)
            march_vec = xyz3 - xyz1
            norm_m = float(np.linalg.norm(march_vec))
            iaxis_march = (march_vec / norm_m) if norm_m > 0. else coord.i.copy()
        else:
            iaxis_march = coord.i.copy()

        station_val = float(stations[0]) if stations is not None else 0.0
        stations_arr = np.array([station_val], dtype='float64')
        tol = float(nodes_tol) if nodes_tol is not None else 0.05 * dim_max

        element_centroids_coord = coord.transform_node_to_local_array(element_centroids_cid0)
        xyz_coord = coord.transform_node_to_local_array(xyz_cid0)

        offset = station_val * iaxis_march
        summation_point = coord.origin + offset
        station_x = float(coord.transform_node_to_local(summation_point)[0])

        ielem = np.where(element_centroids_coord[:, 0] <= station_x)[0]
        jnode = np.where(xyz_coord[:, 0] >= (station_x - tol))[0]

        nelems = np.array([len(ielem)], dtype='int64')
        nnodes = np.array([len(jnode)], dtype='int64')

        icoord = max(model.coords) + 1
        coord_save = CORD2R(
            icoord, rid=0,
            origin=summation_point,
            zaxis=summation_point + coord.k,
            xzplane=summation_point + coord.i,
        )
        new_coords = {icoord: coord_save}

        force_sum = np.full((1, 3), np.nan, dtype='float64')
        moment_sum = np.full((1, 3), np.nan, dtype='float64')
        if len(ielem) > 0 and len(jnode) > 0:
            force_sumi, moment_sumi = gpforce.extract_interface_loads(
                nids[jnode], eids[ielem],
                coord, model.coords, nid_cd, icd_transform,
                xyz_cid0, summation_point, assume_sorted=True,
                itime=itime, stop_on_nan=False,
                debug=False, log=gui.log,
            )
            if np.isfinite(force_sumi[0]):
                force_sum[0, :] = force_sumi
                moment_sum[0, :] = moment_sumi
    else:
        if p3_arr is not None:
            _xyz1, _xyz2, _xyz3, _i, _k, coord, iaxis_march, _dim_max, default_stations = (
                setup_coord_from_plane(
                    model, xyz_cid0,
                    p1_arr, p2_arr, p3_arr, zaxis_arr,
                    method=method,
                    cid_p1=cid_p1, cid_p2=cid_p2, cid_p3=cid_p3, cid_zaxis=cid_zaxis,
                    nplanes=max(int(nplanes), 2),
                )
            )
            stations_arr = (
                np.asarray(stations, dtype='float64')
                if stations is not None else default_stations
            )
        else:
            _xyz1, _xyz2, _z_global, _i, _k, origin, zaxis2, xzplane = p1_p2_zaxis_to_cord2r(
                model, p1_arr, p2_arr, zaxis_arr,
                cid_p1=cid_p1, cid_p2=cid_p2, cid_zaxis=cid_zaxis,
                method=method,
            )
            coord = CORD2R(-1, origin=origin, zaxis=zaxis2, xzplane=xzplane)
            iaxis_march = coord.i.copy()
            stations_arr = np.asarray(stations, dtype='float64')

        force_sum, moment_sum, new_coords, nelems, nnodes = gpforce.shear_moment_diagram(
            nids, xyz_cid0, nid_cd, icd_transform,
            eids, element_centroids_cid0,
            stations_arr, model.coords, coord,
            iaxis_march=iaxis_march,
            itime=itime, idir=0,
            nodes_tol=nodes_tol, debug=False, log=gui.log,
        )

    force_sum = np.asarray(force_sum, dtype='float64') * float(force_scale)
    moment_sum = np.asarray(moment_sum, dtype='float64') * float(moment_scale)

    cids, origins, xyz_stations, xlabel = get_xyz_stations(
        stations_arr * float(length_scale), new_coords,
        station_location=station_location,
    )
    origins_scaled = np.asarray(origins, dtype='float64') * float(length_scale)
    xyz_stations = np.asarray(xyz_stations, dtype='float64')
    if station_location.strip().lower() != 'end-origin':
        xyz_stations = xyz_stations * float(length_scale)

    if csv_filename:
        write_smt_to_csv(
            csv_filename,
            xyz_stations, nelems, nnodes, cids, origins_scaled,
            force_sum, moment_sum,
            length_unit=length_unit,
            force_unit=force_unit,
            moment_unit=moment_unit,
        )

    if plot_filename:
        _plot_section_cut_loads(
            plot_filename, xyz_stations, force_sum, moment_sum,
            title=title, subcase_id=subcase_id, xlabel=xlabel,
            length_unit=length_unit, force_unit=force_unit, moment_unit=moment_unit,
        )

    return {
        'icase': int(icase_id),
        'title': str(title),
        'subcase_id': int(subcase_id),
        'itime': int(itime),
        'method': str(method),
        'station_location': str(station_location),
        'units': {
            'length': str(length_unit),
            'force': str(force_unit),
            'moment': str(moment_unit),
        },
        'coord_origin': [float(v) for v in coord.origin],
        'coord_axes': {
            'i': [float(v) for v in coord.i],
            'j': [float(v) for v in coord.j],
            'k': [float(v) for v in coord.k],
        },
        'march_axis': [float(v) for v in iaxis_march],
        'stations': [_float_or_none(v) for v in xyz_stations],
        'origins': [[_float_or_none(v) for v in row] for row in origins_scaled],
        'forces': [[_float_or_none(v) for v in row] for row in force_sum],
        'moments': [[_float_or_none(v) for v in row] for row in moment_sum],
        'nelems': [int(v) for v in nelems],
        'nnodes': [int(v) for v in nnodes],
        'max_abs_force': _max_abs_components(force_sum),
        'max_abs_moment': _max_abs_components(moment_sum),
    }


def _map_centroid_to_node(gui: MainWindow, centroid_values: np.ndarray) -> np.ndarray:
    """Averages incident finite centroidal element values onto each VTK grid point."""
    npoints = gui.grid.GetNumberOfPoints()
    cells = gui.grid.GetCells()
    offsets = vtk_to_numpy(cells.GetOffsetsArray()).astype('int64')
    connectivity = vtk_to_numpy(cells.GetConnectivityArray()).astype('int64')
    counts_per_cell = np.diff(offsets)
    cell_of_pt = np.repeat(np.arange(len(counts_per_cell), dtype='int64'), counts_per_cell)

    vals = np.asarray(centroid_values, dtype='float64')[cell_of_pt]
    finite = np.isfinite(vals)
    sums = np.zeros(npoints, dtype='float64')
    hits = np.zeros(npoints, dtype='int64')
    if finite.any():
        np.add.at(sums, connectivity[finite], vals[finite])
        np.add.at(hits, connectivity[finite], 1)

    nodal = np.full(npoints, np.nan, dtype='float64')
    valid = hits > 0
    nodal[valid] = sums[valid] / hits[valid]
    return nodal


def _align_nodal_result_to_bdf(
    gui: MainWindow,
    bdf_nids: np.ndarray,
    gui_nodal: np.ndarray,
) -> np.ndarray:
    """Aligns a nodal result indexed by ``gui.node_ids`` to ``bdf_nids`` order."""
    gui_nids = np.asarray(gui.node_ids, dtype='int64')
    bdf_nids64 = np.asarray(bdf_nids, dtype='int64')
    if len(bdf_nids64) == len(gui_nids) and np.array_equal(bdf_nids64, gui_nids):
        return np.asarray(gui_nodal, dtype='float64')

    out = np.full(len(bdf_nids64), np.nan, dtype='float64')
    order = np.argsort(gui_nids)
    sorted_gui_nids = gui_nids[order]
    sorted_vals = np.asarray(gui_nodal, dtype='float64')[order]
    idx = np.searchsorted(sorted_gui_nids, bdf_nids64)
    in_bounds = idx < len(sorted_gui_nids)
    matched = np.zeros(len(bdf_nids64), dtype='bool')
    matched[in_bounds] = sorted_gui_nids[idx[in_bounds]] == bdf_nids64[in_bounds]
    out[matched] = sorted_vals[idx[matched]]
    return out


def section_cut_result(
    gui: MainWindow,
    icase: int | str,
    p1: Sequence[float] | np.ndarray,
    p2: Sequence[float] | np.ndarray,
    zaxis: Sequence[float] | np.ndarray=(0., 0., 1.),
    method: str='Z-Axis Projection',
    cid_p1: int=0,
    cid_p2: int=0,
    cid_zaxis: int=0,
    cut_type: str='edge',
    ytol: Optional[float]=None,
    plane_atol: float=1e-5,
    csv_filename: Optional[str]=None,
    plot_filename: Optional[str]=None,
) -> dict[str, Any]:
    """
    Slices a scalar/fringe result along a cutting plane and returns interpolated
    intersection points and values.

    Parameters
    ----------
    gui : MainWindow
        headless GUI instance with a loaded Nastran BDF model and results
    icase : int or str
        Result case (see ``find_case``). Centroidal results are mapped to nodes
        by averaging incident finite element values at each node.
    p1, p2 : (3,) float sequence
        Cutting-plane origin and XZ-plane definition.
    zaxis : (3,) float sequence; default=(0., 0., 1.)
        Z-axis direction/point depending on ``method``.
    method : str; default='Z-Axis Projection'
        One of ``'Z-Axis Projection'``, ``'Vector'``, ``'CORD2R'``,
        ``'Coord ID'``.
    cid_p1, cid_p2, cid_zaxis : int; default=0
        Coordinate system IDs for ``p1``, ``p2``, ``zaxis``.
    cut_type : str; default='edge'
        ``'edge'`` (via ``cut_edge_model_by_coord``) or ``'face'`` (via
        ``cut_face_model_by_coord``).
    ytol : float or None; default=None
        Edge pre-filter tolerance (defaults to model ``dim_max``).
    plane_atol : float; default=1e-5
        Cutting-plane intersection tolerance on local ``y == 0``.
    csv_filename : str or None; default=None
        Optional CSV output path.
    plot_filename : str or None; default=None
        Optional PNG plot path (``local_x`` vs ``value``).

    Returns
    -------
    result : dict[str, Any]
        JSON-serializable dictionary containing ``icase``, ``title``,
        ``cut_type``, ``coord_origin``, ``coord_axes``, ``npoints``,
        ``local_xyz``, ``global_xyz``, ``values``, ``min``, ``max``.
    """
    validate_section_cut_options(
        p1=p1, p2=p2, zaxis=zaxis, method=method,
        cid_p1=cid_p1, cid_p2=cid_p2, cid_zaxis=cid_zaxis,
        cut_type=cut_type, ytol=ytol, plane_atol=plane_atol,
        where='section_cut_result',
    )

    p1_arr = np.asarray(p1, dtype='float64')
    p2_arr = np.asarray(p2, dtype='float64')
    zaxis_arr = np.asarray(zaxis, dtype='float64')
    cut_type_lower = cut_type.strip().lower()

    model = _get_bdf_model(gui)
    for cname, cid in (('cid_p1', cid_p1), ('cid_p2', cid_p2), ('cid_zaxis', cid_zaxis)):
        if cid not in model.coords:
            raise ValueError(
                f'section_cut_result: {cname}={cid} not in model.coords '
                f'({sorted(model.coords)})')

    icase_id = find_case(gui, icase)
    title = get_case_titles(gui)[icase_id]
    location, fringe, _vector = _case_arrays(gui, icase_id)

    if location == 'centroid':
        gui_nodal = _map_centroid_to_node(gui, fringe)
    else:
        gui_nodal = np.asarray(fringe, dtype='float64')

    out = model.get_xyz_in_coord_array(cid=0, fdtype='float64', idtype='int32')
    nid_cp_cd, xyz_cid0, _xyz_cp, _icd_transform, _icp_transform = out
    bdf_nids = nid_cp_cd[:, 0]
    nodal_result = _align_nodal_result_to_bdf(gui, bdf_nids, gui_nodal)

    dxyz = np.abs(xyz_cid0.max(axis=0) - xyz_cid0.min(axis=0))
    dim_max = float(dxyz.max()) if float(dxyz.max()) > 0. else 1.0
    ytol_val = float(dim_max) if ytol is None else float(ytol)

    _xyz1, _xyz2, _z_global, _i, _k, origin, zaxis2, xzplane = p1_p2_zaxis_to_cord2r(
        model, p1_arr, p2_arr, zaxis_arr,
        cid_p1=cid_p1, cid_p2=cid_p2, cid_zaxis=cid_zaxis,
        method=method,
    )
    coord = CORD2R(1, rid=0, origin=origin, zaxis=zaxis2, xzplane=xzplane, comment='')

    if cut_type_lower == 'edge':
        local_pts, global_pts, res_arr = cut_edge_model_by_coord(
            model, coord, ytol_val, nodal_result,
            plane_atol=plane_atol, csv_filename=None,
        )
        if len(local_pts) == 0:
            local_xyz = np.zeros((0, 3), dtype='float64')
            global_xyz = np.zeros((0, 3), dtype='float64')
            values = np.zeros((0,), dtype='float64')
        else:
            local_xyz = np.asarray(local_pts, dtype='float64')
            global_xyz = np.asarray(global_pts, dtype='float64')
            values = np.asarray(res_arr[:, -1]).real.astype('float64')
    else:
        found_cut, _geom_arrays, results_arrays, _rods = cut_face_model_by_coord(
            model, coord, nodal_result,
            plane_atol=plane_atol,
            csv_filename='',
            plane_bdf_filename1=None,
            plane_bdf_filename2=None,
        )
        if not found_cut or results_arrays is None or len(results_arrays) == 0:
            local_xyz = np.zeros((0, 3), dtype='float64')
            global_xyz = np.zeros((0, 3), dtype='float64')
            values = np.zeros((0,), dtype='float64')
        else:
            if isinstance(results_arrays, list):
                non_empty = [
                    np.asarray(arr, dtype='float64')
                    for arr in results_arrays if len(arr) > 0
                ]
                arr = np.vstack(non_empty) if non_empty else np.zeros((0, 7), dtype='float64')
            else:
                arr = np.asarray(results_arrays, dtype='float64')
            if arr.ndim == 2 and arr.shape[0] > 0 and arr.shape[1] >= 7:
                local_xyz = arr[:, :3]
                global_xyz = arr[:, 3:6]
                values = arr[:, -1].real.astype('float64')
            else:
                local_xyz = np.zeros((0, 3), dtype='float64')
                global_xyz = np.zeros((0, 3), dtype='float64')
                values = np.zeros((0,), dtype='float64')

    if len(values) > 1:
        order = np.argsort(local_xyz[:, 0], kind='stable')
        local_xyz = local_xyz[order]
        global_xyz = global_xyz[order]
        values = values[order]

    if csv_filename:
        header = 'x_global,y_global,z_global,x_local,y_local,z_local,value'
        if len(values):
            data = np.column_stack([global_xyz, local_xyz, values])
            np.savetxt(csv_filename, data, delimiter=',', header=header,
                       comments='# ', fmt='%.8g', encoding='utf-8')
        else:
            with open(csv_filename, 'w', encoding='utf-8') as csv_file:
                csv_file.write(f'# {header}\n')

    if plot_filename:
        _plot_section_cut_result(
            plot_filename, local_xyz[:, 0] if len(values) else np.zeros((0,)),
            values, title=title,
        )

    finite_vals = values[np.isfinite(values)]
    vmin = float(finite_vals.min()) if len(finite_vals) else None
    vmax = float(finite_vals.max()) if len(finite_vals) else None

    return {
        'icase': int(icase_id),
        'title': str(title),
        'cut_type': cut_type_lower,
        'coord_origin': [float(v) for v in coord.origin],
        'coord_axes': {
            'i': [float(v) for v in coord.i],
            'j': [float(v) for v in coord.j],
            'k': [float(v) for v in coord.k],
        },
        'npoints': int(len(values)),
        'local_xyz': [[_float_or_none(v) for v in row] for row in local_xyz],
        'global_xyz': [[_float_or_none(v) for v in row] for row in global_xyz],
        'values': [_float_or_none(v) for v in values],
        'min': vmin,
        'max': vmax,
    }


def _create_quad_plane_actor(
    gui: MainWindow,
    center: np.ndarray,
    u_vec: np.ndarray,
    v_vec: np.ndarray,
    half_size: float,
    color: tuple[float, float, float],
    opacity: float,
) -> vtkActor:
    """Adds a temporary semi-transparent quad plane actor to ``gui.rend``."""
    corners = [
        center - half_size * u_vec - half_size * v_vec,
        center + half_size * u_vec - half_size * v_vec,
        center + half_size * u_vec + half_size * v_vec,
        center - half_size * u_vec + half_size * v_vec,
    ]
    points = vtkPoints()
    for pt in corners:
        points.InsertNextPoint(float(pt[0]), float(pt[1]), float(pt[2]))
    polys = vtkCellArray()
    polys.InsertNextCell(4)
    for idx in range(4):
        polys.InsertCellPoint(idx)

    poly = vtkPolyData()
    poly.SetPoints(points)
    poly.SetPolys(polys)

    mapper = vtkPolyDataMapper()
    mapper.SetInputData(poly)
    mapper.ScalarVisibilityOff()

    actor = vtkActor()
    actor.SetMapper(mapper)
    prop = actor.GetProperty()
    prop.SetColor(*color)
    prop.SetOpacity(opacity)
    prop.EdgeVisibilityOn()
    prop.SetEdgeColor(*color)
    prop.LightingOff()
    actor.PickableOff()
    gui.rend.AddActor(actor)
    return actor


def _create_polyline_actor(
    gui: MainWindow,
    xyz: np.ndarray,
    color: tuple[float, float, float],
    line_width: float,
) -> vtkActor:
    """Adds a temporary polyline actor through ``xyz`` to ``gui.rend``."""
    points = vtkPoints()
    for pt in xyz:
        points.InsertNextPoint(float(pt[0]), float(pt[1]), float(pt[2]))
    lines = vtkCellArray()
    lines.InsertNextCell(len(xyz))
    for idx in range(len(xyz)):
        lines.InsertCellPoint(idx)

    poly = vtkPolyData()
    poly.SetPoints(points)
    poly.SetLines(lines)

    mapper = vtkPolyDataMapper()
    mapper.SetInputData(poly)
    mapper.ScalarVisibilityOff()

    actor = vtkActor()
    actor.SetMapper(mapper)
    prop = actor.GetProperty()
    prop.SetColor(*color)
    prop.SetLineWidth(line_width)
    prop.LightingOff()
    actor.PickableOff()
    gui.rend.AddActor(actor)
    return actor


def _draw_load_arrows_safe(
    gui: MainWindow,
    arrow_specs: list[dict[str, Any]],
    length: Optional[float]=None,
) -> list[vtkProp]:
    """
    Calls ``draw_load_arrows`` from ``headless_draw.py`` when healthy, with a
    fallback using ``headless_draw``'s arrow primitives if ``draw_load_arrows``
    references an unbound ``declutter`` name.
    """
    code = draw_load_arrows.__code__
    has_unbound_declutter = (
        'declutter' in code.co_names and
        'declutter' not in inspect.signature(draw_load_arrows).parameters
    )
    if not has_unbound_declutter:
        return draw_load_arrows(gui, arrow_specs, length=length)

    if length is None:
        xyz_grid = vtk_to_numpy(gui.grid.GetPoints().GetData())
        length = 0.15 * float(np.ptp(xyz_grid, axis=0).max()) if len(xyz_grid) else 1.0
    scale: dict[str, float] = {}
    for arrow in arrow_specs:
        kind = arrow.get('kind', 'force')
        vec = np.asarray(arrow['vector'], dtype='float64')
        scale[kind] = max(scale.get(kind, 0.), float(np.linalg.norm(vec)))

    actors: list[vtkProp] = []
    for arrow in arrow_specs:
        kind = arrow.get('kind', 'force')
        color = tuple(arrow.get('color', FORCE_COLOR if kind == 'force' else MOMENT_COLOR))
        start = np.asarray(arrow['xyz'], dtype='float64')
        vec = np.asarray(arrow['vector'], dtype='float64')
        norm = float(np.linalg.norm(vec))
        tip = start
        if norm > 0. and scale.get(kind, 0.) > 0.:
            lengthi = length * norm / scale[kind]
            polys = [_arrow_polydata(start, vec, lengthi)]
            if kind == 'moment':
                polys.append(_arrow_polydata(start, vec, 0.82 * lengthi, tip_fraction=0.3))
            actors.append(_arrow_actor(gui, polys, color))
            tip = start + vec / norm * lengthi
        label = arrow.get('label')
        if label:
            actors.append(_create_label(gui, str(label), tip, color))
    return actors


def draw_section_cut(
    gui: MainWindow,
    p1: Sequence[float] | np.ndarray,
    p2: Sequence[float] | np.ndarray,
    zaxis: Sequence[float] | np.ndarray=(0., 0., 1.),
    p3: Optional[Sequence[float] | np.ndarray]=None,
    method: str='Vector',
    cid_p1: int=0,
    cid_p2: int=0,
    cid_p3: int=0,
    cid_zaxis: int=0,
    nplanes: int=20,
    color: tuple[float, float, float]=(1., 0., 1.),
    opacity: float=0.35,
    line_width: float=3.0,
    point_size: float=6.0,
    show_plane: bool=True,
    show_stations: bool=True,
    show_axes: bool=False,
    loads: Optional[dict[str, Any]]=None,
    arrow_length: Optional[float]=None,
) -> list[vtkProp]:
    """
    Adds temporary 3D VTK overlay actors for a section cut to ``gui.rend``
    without mutating ``gui.alt_grids`` or ``gui.axes``.

    Parameters
    ----------
    gui : MainWindow
        headless GUI instance
    p1, p2 : (3,) float sequence
        Origin and XZ-plane definition.
    zaxis : (3,) float sequence; default=(0., 0., 1.)
        Z-axis direction/point depending on ``method``.
    p3 : (3,) float sequence or None; default=None
        Optional end point for multi-station march line and station markers.
    method : str; default='Vector'
        Coordinate definition method (``'Vector'``, ``'CORD2R'``,
        ``'Coord ID'``, ``'Z-Axis Projection'``).
    cid_p1, cid_p2, cid_p3, cid_zaxis : int; default=0
        Coordinate system IDs for ``p1``, ``p2``, ``p3``, ``zaxis``.
    nplanes : int; default=20
        Number of station markers along ``p1 -> p3``.
    color : (r, g, b) floats in [0, 1]; default=magenta
        Plane, march-line, and station-marker color.
    opacity : float in [0, 1]; default=0.35
        Cutting-plane opacity.
    line_width : float; default=3.0
        March-line width in pixels.
    point_size : float; default=6.0
        Station-marker sphere size in pixels.
    show_plane : bool; default=True
        Draw the semi-transparent cutting quad plane at ``p1``.
    show_stations : bool; default=True
        Draw the march line and station markers when ``p3`` is provided.
    show_axes : bool; default=False
        Draw temporary local X/Y/Z axis lines (red/green/blue) at ``p1``.
    loads : dict or None; default=None
        Optional dict returned by ``section_cut_loads``; draws resultant
        force (red) and moment (blue, double-headed) arrows at station origins.
    arrow_length : float or None; default=None
        Maximum arrow length (defaults to 15% of model size).

    Returns
    -------
    actors : list[vtkProp]
        All temporary actors added to ``gui.rend``; remove them cleanly with
        ``for actor in actors: gui.rend.RemoveActor(actor)``.
    """
    validate_section_cut_options(
        p1=p1, p2=p2, p3=p3, zaxis=zaxis, method=method,
        cid_p1=cid_p1, cid_p2=cid_p2, cid_p3=cid_p3, cid_zaxis=cid_zaxis,
        nplanes=nplanes, color=color, opacity=opacity,
        line_width=line_width, point_size=point_size, arrow_length=arrow_length,
        where='draw_section_cut',
    )

    p1_arr = np.asarray(p1, dtype='float64')
    p2_arr = np.asarray(p2, dtype='float64')
    p3_arr = None if p3 is None else np.asarray(p3, dtype='float64')
    zaxis_arr = np.asarray(zaxis, dtype='float64')
    color_tuple = (float(color[0]), float(color[1]), float(color[2]))

    # Use loaded BDF coords if present, else fall back to basic coord 0
    class _CoordHost:
        def __init__(self, coords: dict[int, Any]):
            self.coords = coords

    raw_model = getattr(gui, 'model', None)
    if raw_model is None and isinstance(getattr(gui, 'models', None), dict):
        raw_model = gui.models.get(getattr(gui, 'name', 'main')) or gui.models.get('main')
    if raw_model is not None and hasattr(raw_model, 'coords'):
        coord_host = raw_model
    else:
        coord_host = _CoordHost({
            0: CORD2R(0, origin=np.zeros(3), zaxis=np.array([0., 0., 1.]),
                      xzplane=np.array([1., 0., 0.])),
        })

    for cname, cid in (('cid_p1', cid_p1), ('cid_p2', cid_p2),
                       ('cid_p3', cid_p3), ('cid_zaxis', cid_zaxis)):
        if cid not in coord_host.coords:
            raise ValueError(
                f'draw_section_cut: {cname}={cid} not in model.coords '
                f'({sorted(coord_host.coords)})')

    xyz1, _xyz2, _z_global, _i, _k, origin, zaxis2, xzplane = p1_p2_zaxis_to_cord2r(
        coord_host, p1_arr, p2_arr, zaxis_arr,
        cid_p1=cid_p1, cid_p2=cid_p2, cid_zaxis=cid_zaxis,
        method=method,
    )
    coord = CORD2R(-1, origin=origin, zaxis=zaxis2, xzplane=xzplane)

    node_xyz = get_node_xyz(gui)
    dim_max = float(np.ptp(node_xyz, axis=0).max()) if len(node_xyz) else 1.0
    if dim_max <= 0.:
        dim_max = 1.0

    actors: list[vtkProp] = []

    if show_plane:
        if method.strip().lower() == 'z-axis projection':
            # Normal along j -> plane lies in i-k
            u_vec, v_vec = coord.i, coord.k
        else:
            # Normal along i -> plane lies in j-k
            u_vec, v_vec = coord.j, coord.k
        actors.append(_create_quad_plane_actor(
            gui, xyz1, u_vec, v_vec, 0.5 * dim_max, color_tuple, float(opacity),
        ))

    if show_stations and p3_arr is not None:
        xyz3 = coord_host.coords[cid_p3].transform_node_to_global(p3_arr)
        if int(nplanes) >= 2:
            station_pts = np.linspace(xyz1, xyz3, num=int(nplanes))
            actors.append(_create_polyline_actor(gui, station_pts, color_tuple, float(line_width)))
        else:
            station_pts = xyz1.reshape(1, 3)
        actors.append(_create_point_actor(gui, station_pts, color_tuple, float(point_size)))

    if show_axes:
        axis_len = 0.15 * dim_max
        for axis_vec, axis_color in (
                (coord.i, (0.9, 0.1, 0.1)),
                (coord.j, (0.1, 0.75, 0.1)),
                (coord.k, (0.1, 0.3, 0.9)),
        ):
            seg = np.vstack([coord.origin, coord.origin + axis_len * axis_vec])
            actors.append(_create_polyline_actor(gui, seg, axis_color, max(float(line_width), 2.0)))

    if loads is not None:
        origins_list = loads.get('origins', [])
        forces_list = loads.get('forces', [])
        moments_list = loads.get('moments', [])
        axes_dict = loads.get('coord_axes')
        if axes_dict is not None:
            beta = np.vstack([
                np.asarray(axes_dict['i'], dtype='float64'),
                np.asarray(axes_dict['j'], dtype='float64'),
                np.asarray(axes_dict['k'], dtype='float64'),
            ])
        else:
            beta = np.vstack([coord.i, coord.j, coord.k])

        units = loads.get('units', {}) or {}
        f_unit = units.get('force', '')
        m_unit = units.get('moment', '')
        add_labels = len(origins_list) == 1

        arrow_specs: list[dict[str, Any]] = []
        for orig, f_loc, m_loc in zip(origins_list, forces_list, moments_list):
            if orig is None or any(v is None for v in orig):
                continue
            orig_arr = np.asarray(orig, dtype='float64')
            if f_loc is not None and all(v is not None for v in f_loc):
                f_vec = np.asarray(f_loc, dtype='float64') @ beta
                f_norm = float(np.linalg.norm(f_vec))
                if np.isfinite(f_norm) and f_norm > 0.:
                    spec: dict[str, Any] = {
                        'xyz': orig_arr,
                        'vector': f_vec,
                        'kind': 'force',
                    }
                    if add_labels:
                        sfx = f' {f_unit}' if f_unit else ''
                        spec['label'] = f'|F|={f_norm:.4g}{sfx}'
                    arrow_specs.append(spec)
            if m_loc is not None and all(v is not None for v in m_loc):
                m_vec = np.asarray(m_loc, dtype='float64') @ beta
                m_norm = float(np.linalg.norm(m_vec))
                if np.isfinite(m_norm) and m_norm > 0.:
                    spec = {
                        'xyz': orig_arr,
                        'vector': m_vec,
                        'kind': 'moment',
                    }
                    if add_labels:
                        sfx = f' {m_unit}' if m_unit else ''
                        spec['label'] = f'|M|={m_norm:.4g}{sfx}'
                    arrow_specs.append(spec)

        if arrow_specs:
            actors.extend(_draw_load_arrows_safe(gui, arrow_specs, length=arrow_length))

    return actors
