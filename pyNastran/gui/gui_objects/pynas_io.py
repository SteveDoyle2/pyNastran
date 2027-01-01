"""
Reads and writes pyNastranGUI session state to/from a ``.pynas`` HDF5 (PyTables) file.

Schema v1.0 layout::

    /  (attrs: version='1.0', pynastran_version, format)
    ├── files/                     (purely documentary source file list: 0, 1, 2, ...)
    ├── cameras/
    │   ├── current/               (position, focal_point, view_angle, ...)
    │   └── saved/                 (attrs: order; groups: 0/, 1/, ... with attr name)
    ├── actors/                    (integer-indexed: 0/, 1/, ... with attrs name, is_main, ifile)
    │   ├── 0/                     (name='main', is_main=True, ifile=0)
    │   │   ├── model/             (format model.write_h5(group) / load_h5(group))
    │   │   ├── coords/            (coord_id, ref_id, type, origin, beta, label, is_visible, scale)
    │   │   ├── points/            (xyz = undeformed xyz_nominal)
    │   │   ├── cells/             (cell_types, offsets, connectivity)
    │   │   ├── node_ids, element_ids, isubcase_name_map
    │   │   ├── results/
    │   │   │   ├── form           (JSON-encoded nested sidebar tree)
    │   │   │   ├── objects/<id>/  (attrs: class_obj, version, ifile; obj.write_h5(group))
    │   │   │   └── cases/<icase>/ (attrs: obj_id, i, resname, ifile)
    │   │   └── settings/          (AltGeometry properties)
    │   └── 1..N/                  (secondary actors, e.g. name='All SPCs id=100')
    │       ├── model/             (optional, if present and has write_h5)
    │       ├── points/            (xyz + point_data/*)
    │       ├── cells/             (cell_types, offsets, connectivity + cell_data/*)
    │       ├── follower/          (nodes, function)
    │       ├── results/
    │       └── settings/          (AltGeometry properties)
    ├── groups/                    (attrs: group_active, mask_key; mask_ids; 0/, 1/, ...)
    ├── state/                     (icase, icase_fringe/disp/vector, sidebar_kwargs, toggles)
    ├── legend/                    (ScalarBar state)
    ├── clipping/                  (ClippingObject state)
    ├── annotations/               (per-icase probe/mark labels + label_scale)
    └── split_view/                (layout_mode, active_view_id, sync_cameras, panes)

Preferences are intentionally excluded (they live in user QSettings).
"""
from __future__ import annotations
import importlib
import inspect
import json
import os
from typing import Any, Optional, TYPE_CHECKING

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy

import pyNastran
from pyNastran.utils import h5_tables, PathLike
from pyNastran.gui.vtk_interface import vtkUnstructuredGrid, vtkCellArray
from pyNastran.gui.gui_objects.alt_geometry_storage import AltGeometry
from pyNastran.gui.gui_objects.coord_properties import CoordProperties
from pyNastran.gui.gui_objects.gui_result import (
    GuiResult, GuiResultIDs, NormalResult, GridPointForceResult)
from pyNastran.gui.gui_objects.displacement_results import DisplacementResults
from pyNastran.gui.gui_objects.force_results import ForceResults
from pyNastran.converters.nastran.gui.result_objects.plate_stress_results import PlateStrainStressResults
from pyNastran.converters.nastran.gui.result_objects.solid_stress_results import SolidStrainStressResults
from pyNastran.converters.nastran.gui.result_objects.composite_stress_results import CompositeStrainStressResults
from pyNastran.gui.menus.groups_modify.groups import Group
from pyNastran.gui.menus.groups_modify.group_actors import remove_group_actors
from pyNastran.gui.utils.vtk.base_utils import (
    get_cell_types_array, numpy_to_vtk, numpy_to_vtk_idtype)
from pyNastran.gui.utils.vtk.vtk_utils import numpy_to_vtk_points

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow

PYNAS_SPEC_VERSION = '1.0'

#: Result classes supported by load_pynas (class_obj name -> class with load_h5)
RESULT_CLASS_MAP: dict[str, type] = {
    'GuiResult': GuiResult,
    'GuiResultIDs': GuiResultIDs,
    'NormalResult': NormalResult,
    'GridPointForceResult': GridPointForceResult,
    'DisplacementResults': DisplacementResults,
    'ForceResults': ForceResults,
    'PlateStrainStressResults': PlateStrainStressResults,
    'SolidStrainStressResults': SolidStrainStressResults,
    'CompositeStrainStressResults': CompositeStrainStressResults,
    'DisplacementResultsGui': DisplacementResults,
    'ForceResultsGui': ForceResults,
    'PlateStrainStressResultsGui': PlateStrainStressResults,
    'SolidStrainStressResultsGui': SolidStrainStressResults,
    'CompositeStrainStressResultsGui': CompositeStrainStressResults,
    # Legacy class names for backwards-compatible .pynas loading
    'DisplacementResults2': DisplacementResults,
    'ForceResults2': ForceResults,
    'PlateStrainStressResults2': PlateStrainStressResults,
    'SolidStrainStressResults2': SolidStrainStressResults,
    'CompositeStrainStressResults2': CompositeStrainStressResults,
}

#: Lazily imported format-specific result classes (class_obj name -> 'module:qualname')
RESULT_CLASS_PATHS: dict[str, str] = {
    'CentroidalNodalGuiResult': 'pyNastran.converters.nastran.gui.result_objects.energy_results:CentroidalNodalGuiResult',
    'SimpleTableResults': 'pyNastran.converters.nastran.gui.result_objects.simple_table_results:SimpleTableResults',
    'PlateForceTableResults': 'pyNastran.converters.nastran.gui.result_objects.simple_table_results:PlateForceTableResults',
    'LayeredTableResults': 'pyNastran.converters.nastran.gui.result_objects.layered_table_results:LayeredTableResults',
    'Cart3dGeometry': 'pyNastran.converters.cart3d.cart3d_result:Cart3dGeometry',
}


def _resolve_result_class(cls_name: str) -> Optional[type]:
    """Looks up a result class by name from ``RESULT_CLASS_MAP`` or ``RESULT_CLASS_PATHS``."""
    cls = RESULT_CLASS_MAP.get(cls_name)
    if cls is not None:
        return cls
    path = RESULT_CLASS_PATHS.get(cls_name)
    if path is None:
        return None
    mod_name, qualname = path.split(':', 1)
    obj: Any = importlib.import_module(mod_name)
    for part in qualname.split('.'):
        obj = getattr(obj, part)
    RESULT_CLASS_MAP[cls_name] = obj
    return obj


def _decode_str(val: Any) -> str:
    """Decodes PyTables/HDF5 bytes or numpy bytes to a Python ``str``."""
    if isinstance(val, (bytes, np.bytes_)):
        return bytes(val).decode('utf-8')
    return str(val)


def _to_json_safe(obj: Any) -> Any:
    """Recursively converts numpy scalars/arrays and tuples into JSON-safe values."""
    if obj is None or isinstance(obj, (bool, int, float, str)):
        return obj
    if isinstance(obj, np.bool_):
        return bool(obj)
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.floating):
        return float(obj)
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, (bytes, np.bytes_)):
        return bytes(obj).decode('utf-8', errors='replace')
    if isinstance(obj, (list, tuple)):
        return [_to_json_safe(item) for item in obj]
    if isinstance(obj, dict):
        return {str(k): _to_json_safe(v) for k, v in obj.items()}
    return str(obj)


def _log_warn(gui: Any, warnings_out: list[str], msg: str) -> None:
    """Logs a warning to the GUI logger and records it in ``warnings_out``."""
    warnings_out.append(msg)
    log_warning = getattr(gui, 'log_warning', None)
    if callable(log_warning):
        log_warning(msg)
    else:
        log = getattr(gui, 'log', None)
        if log is not None:
            log.warning(msg)


# ==============================================================================
# WRITE
# ==============================================================================

def _write_files(gui: MainWindow, h5_root: h5_tables.File) -> None:
    """Writes documentary list of loaded source files under ``files/`` (0, 1, 2, ...)."""
    files_grp = h5_root.create_group('files')
    paths: list[str] = []
    infile_name = getattr(gui, 'infile_name', None)
    if infile_name:
        paths.append(str(infile_name))
    for res_path in getattr(gui, 'results_filenames', None) or ():
        if res_path and str(res_path) not in paths:
            paths.append(str(res_path))
    out_filename = getattr(gui, 'out_filename', None)
    if out_filename and str(out_filename) not in paths:
        paths.append(str(out_filename))

    for ifile, path in enumerate(paths):
        files_grp.create_dataset(str(ifile), data=path)


def _write_camera_dict(h5_group: h5_tables.Group, camera_data: dict[str, Any]) -> None:
    """Writes a single camera dict (from ``CameraObject.get_camera_data``) to ``h5_group``."""
    for key in ('position', 'focal_point', 'view_up', 'clip_range'):
        if key in camera_data and camera_data[key] is not None:
            h5_group.create_dataset(key, data=np.asarray(camera_data[key], dtype='float64'))
    for key in ('view_angle', 'parallel_scale', 'distance'):
        if key in camera_data and camera_data[key] is not None:
            h5_group.attrs[key] = float(camera_data[key])
    if 'parallel_proj' in camera_data and camera_data['parallel_proj'] is not None:
        h5_group.attrs['parallel_proj'] = bool(camera_data['parallel_proj'])


def _write_cameras(gui: MainWindow, h5_root: h5_tables.File, warnings_out: list[str]) -> None:
    """Writes current and saved camera views under ``cameras/``."""
    cam_group = h5_root.create_group('cameras')
    camera_obj = getattr(gui, 'camera_obj', None)
    if camera_obj is None:
        _log_warn(gui, warnings_out, 'Skipping cameras: gui.camera_obj is missing')
        return

    if getattr(gui, 'rend', None) is not None:
        try:
            current_data = camera_obj.get_camera_data()
            _write_camera_dict(cam_group.create_group('current'), current_data)
        except Exception as exc:
            _log_warn(gui, warnings_out, f'Could not save current camera view: {exc}')

    saved_group = cam_group.create_group('saved')
    saved_cameras = getattr(camera_obj, 'cameras', {}) or {}
    order = list(saved_cameras.keys())
    saved_group.attrs['order'] = json.dumps(order)
    for idx, name in enumerate(order):
        sub = saved_group.create_group(str(idx))
        sub.attrs['name'] = str(name)
        _write_camera_dict(sub, saved_cameras[name])


def _write_alt_geometry_settings(h5_group: h5_tables.Group, prop: AltGeometry) -> None:
    """Writes an ``AltGeometry`` settings object to ``h5_group``."""
    h5_group.attrs['name'] = str(prop.name)
    color = prop.color_int
    if color is not None:
        h5_group.create_dataset('color', data=np.asarray(color, dtype='int32'))
    h5_group.attrs['line_width'] = int(prop.line_width)
    h5_group.attrs['opacity'] = float(prop.opacity)
    h5_group.attrs['point_size'] = int(prop.point_size)
    h5_group.attrs['bar_scale'] = float(prop.bar_scale)
    h5_group.attrs['representation'] = str(prop.representation)
    if prop.display is not None:
        h5_group.attrs['display'] = str(prop.display)
    h5_group.attrs['is_visible'] = bool(prop.is_visible)
    h5_group.attrs['is_pickable'] = bool(prop.is_pickable)
    h5_group.attrs['visible_in_geometry_properties'] = bool(prop.visible_in_geometry_properties)
    h5_group.attrs['point_value'] = str(prop.point_value)
    h5_group.attrs['point_scale'] = str(prop.point_scale)
    h5_group.attrs['merge_name'] = str(prop.merge_name)
    h5_group.attrs['has_shell_thickness'] = bool(prop.has_shell_thickness)
    h5_group.attrs['show_shell_thickness'] = bool(prop.show_shell_thickness)
    h5_group.attrs['shell_scale'] = float(prop.shell_scale)


def _write_vtk_grid(h5_actor: h5_tables.Group,
                    grid: Optional[vtkUnstructuredGrid],
                    xyz_override: Optional[np.ndarray]=None,
                    write_data_arrays: bool=False) -> None:
    """Writes points (xyz) and cells (cell_types, offsets, connectivity) of a VTK grid."""
    pts_group = h5_actor.create_group('points')
    cells_group = h5_actor.create_group('cells')

    xyz = None
    if xyz_override is not None and len(xyz_override) > 0:
        xyz = np.asarray(xyz_override)
    elif grid is not None:
        vtk_pts = grid.GetPoints()
        if vtk_pts is not None and vtk_pts.GetNumberOfPoints() > 0:
            xyz = vtk_to_numpy(vtk_pts.GetData())

    if xyz is not None and len(xyz) > 0:
        pts_group.create_dataset('xyz', data=xyz)

    if grid is None:
        return

    ncells = grid.GetNumberOfCells()
    if ncells > 0:
        cell_types = np.asarray(vtk_to_numpy(get_cell_types_array(grid)), dtype='uint8')
        cells_group.create_dataset('cell_types', data=cell_types)
        vtk_cells = grid.GetCells()
        if vtk_cells is not None:
            offsets = vtk_to_numpy(vtk_cells.GetOffsetsArray())
            connectivity = vtk_to_numpy(vtk_cells.GetConnectivityArray())
            cells_group.create_dataset('offsets', data=np.asarray(offsets))
            cells_group.create_dataset('connectivity', data=np.asarray(connectivity))
        # VTK_POLYHEDRON (42) requires face arrays in addition to cells
        if np.any(cell_types == 42):
            faces = grid.GetPolyhedronFaces() if hasattr(grid, 'GetPolyhedronFaces') else None
            face_locs = grid.GetPolyhedronFaceLocations() if hasattr(grid, 'GetPolyhedronFaceLocations') else None
            if faces is not None and face_locs is not None:
                cells_group.create_dataset('face_offsets', data=np.asarray(vtk_to_numpy(faces.GetOffsetsArray())))
                cells_group.create_dataset('face_connectivity', data=np.asarray(vtk_to_numpy(faces.GetConnectivityArray())))
                cells_group.create_dataset('face_loc_offsets', data=np.asarray(vtk_to_numpy(face_locs.GetOffsetsArray())))
                cells_group.create_dataset('face_loc_connectivity', data=np.asarray(vtk_to_numpy(face_locs.GetConnectivityArray())))

    if write_data_arrays:
        point_data = grid.GetPointData()
        if point_data is not None and point_data.GetNumberOfArrays() > 0:
            pd_group = pts_group.create_group('point_data')
            for iarr in range(point_data.GetNumberOfArrays()):
                vtk_arr = point_data.GetArray(iarr)
                if vtk_arr is None:
                    continue
                arr_name = vtk_arr.GetName() or f'array_{iarr}'
                safe_name = arr_name.replace('/', '_')
                ds = pd_group.create_dataset(safe_name, data=vtk_to_numpy(vtk_arr))
                if safe_name != arr_name:
                    ds.attrs['name'] = arr_name

        cell_data = grid.GetCellData()
        if cell_data is not None and cell_data.GetNumberOfArrays() > 0:
            cd_group = cells_group.create_group('cell_data')
            for iarr in range(cell_data.GetNumberOfArrays()):
                vtk_arr = cell_data.GetArray(iarr)
                if vtk_arr is None:
                    continue
                arr_name = vtk_arr.GetName() or f'array_{iarr}'
                safe_name = arr_name.replace('/', '_')
                ds = cd_group.create_dataset(safe_name, data=vtk_to_numpy(vtk_arr))
                if safe_name != arr_name:
                    ds.attrs['name'] = arr_name


def _write_coords(gui: MainWindow, h5_actor: h5_tables.Group) -> None:
    """Writes GUI coordinate systems under ``actors/0/coords/`` (format-agnostic)."""
    coords_group = h5_actor.create_group('coords')
    transforms = getattr(gui, 'transform', {}) or {}
    axes = getattr(gui, 'axes', {}) or {}
    geom_props = getattr(gui, 'geometry_properties', {}) or {}

    coord_ids_set = set(transforms.keys()) | set(axes.keys())
    if not coord_ids_set:
        return

    coord_ids: list[int] = []
    ref_ids: list[int] = []
    coord_types: list[str] = []
    origins: list[np.ndarray] = []
    betas: list[np.ndarray] = []
    labels: list[str] = []
    is_visibles: list[bool] = []
    scales: list[float] = []

    coord_prop_by_cid: dict[int, CoordProperties] = {}
    for prop in geom_props.values():
        if isinstance(prop, CoordProperties):
            if prop.label == 'Global XYZ':
                coord_prop_by_cid[0] = prop
            else:
                parts = prop.label.split()
                for token in reversed(parts):
                    if token.lstrip('-').isdigit():
                        coord_prop_by_cid[int(token)] = prop
                        break

    for cid in sorted(coord_ids_set):
        cid_int = int(cid)
        coord_ids.append(cid_int)
        # GUI transforms are resolved in the global frame (ref_id=0);
        # format-level coord hierarchies belong to the format's write_h5.
        ref_ids.append(0)

        origin = np.zeros(3, dtype='float64')
        beta = np.eye(3, dtype='float64')
        xform = transforms.get(cid)
        if xform is not None:
            mat = xform.GetMatrix()
            if mat is not None:
                m = np.array([[mat.GetElement(r, c) for c in range(4)] for r in range(4)],
                             dtype='float64')
                beta = m[:3, :3]
                origin = m[:3, 3]
        origins.append(origin)
        betas.append(beta.ravel())

        cprop = coord_prop_by_cid.get(cid_int)
        if cprop is not None:
            ctype = str(cprop.coord_type).upper()[:1] or 'R'
            if ctype not in {'R', 'C', 'S'}:
                ctype = 'R'
            coord_types.append(ctype)
            labels.append(str(cprop.label))
            is_visibles.append(bool(cprop.is_visible))
            scales.append(float(cprop.scale))
        else:
            coord_types.append('R')
            labels.append('Global XYZ' if cid_int == 0 else f'coord {cid_int}')
            actor = axes.get(cid)
            vis = bool(actor.GetVisibility()) if actor is not None else True
            is_visibles.append(vis)
            scales.append(1.0)

    coords_group.create_dataset('coord_id', data=np.asarray(coord_ids, dtype='int64'))
    coords_group.create_dataset('ref_id', data=np.asarray(ref_ids, dtype='int64'))
    coords_group.create_dataset('type', data=coord_types)
    coords_group.create_dataset('origin', data=np.asarray(origins, dtype='float64'))
    coords_group.create_dataset('beta', data=np.asarray(betas, dtype='float64'))
    coords_group.create_dataset('label', data=labels)
    coords_group.create_dataset('is_visible', data=np.asarray(is_visibles, dtype='bool'))
    coords_group.create_dataset('scale', data=np.asarray(scales, dtype='float64'))


def _write_results(gui: MainWindow, h5_actor: h5_tables.Group, warnings_out: list[str]) -> None:
    """
    Writes sidebar ``form`` and ``result_cases`` under ``actors/0/results/``.

    Deduplicates shared result objects into ``results/objects/<obj_id>/`` and
    maps each ``icase`` in ``results/cases/<icase>/``.  Any result class without
    a ``write_h5`` method is skipped with a warning.
    """
    res_group = h5_actor.create_group('results')

    try:
        form = gui.get_form()
    except Exception:
        form = []
    res_group.create_dataset('form', data=json.dumps(_to_json_safe(form)))

    objects_group = res_group.create_group('objects')
    cases_group = res_group.create_group('cases')

    result_cases = getattr(gui, 'result_cases', {}) or {}
    obj_id_map: dict[int, int] = {}
    skipped_obj_ids: set[int] = set()
    warned_classes: set[str] = set()
    next_obj_id = 0

    for icase in sorted(result_cases.keys()):
        obj, (i_key, resname) = result_cases[icase]
        py_id = id(obj)
        cls_name = type(obj).__name__

        if py_id in skipped_obj_ids:
            continue

        if py_id not in obj_id_map:
            write_h5 = getattr(obj, 'write_h5', None)
            if not callable(write_h5):
                skipped_obj_ids.add(py_id)
                if cls_name not in warned_classes:
                    warned_classes.add(cls_name)
                    _log_warn(
                        gui, warnings_out,
                        f'Skipping result class {cls_name!r} (icase={icase}): no write_h5 method'
                    )
                continue

            obj_id = next_obj_id
            next_obj_id += 1
            obj_grp = objects_group.create_group(str(obj_id))
            try:
                write_h5(obj_grp)
            except Exception as exc:
                skipped_obj_ids.add(py_id)
                _log_warn(
                    gui, warnings_out,
                    f'Failed to write result object {cls_name!r} (icase={icase}): {exc}'
                )
                continue
            if 'class_obj' not in obj_grp.attrs:
                obj_grp.attrs['class_obj'] = cls_name
            if 'version' not in obj_grp.attrs:
                obj_grp.attrs['version'] = '1.0'
            obj_grp.attrs['ifile'] = int(getattr(obj, 'ifile', 0))
            obj_id_map[py_id] = obj_id

        case_grp = cases_group.create_group(str(int(icase)))
        case_grp.attrs['obj_id'] = int(obj_id_map[py_id])
        case_grp.attrs['i'] = int(i_key)
        case_grp.attrs['resname'] = json.dumps(_to_json_safe(resname))
        case_grp.attrs['ifile'] = int(getattr(obj, 'ifile', 0))


def _write_model_object(gui: MainWindow,
                        h5_actor: h5_tables.Group,
                        actor_name: str,
                        model_obj: Any,
                        warnings_out: list[str]) -> None:
    """Calls ``model_obj.write_h5(model_group)`` if available; otherwise warns and skips."""
    if model_obj is None:
        return

    write_h5 = getattr(model_obj, 'write_h5', None)
    if not callable(write_h5):
        inner = getattr(model_obj, 'model', None)
        write_h5 = getattr(inner, 'write_h5', None) if inner is not None else None
        if callable(write_h5):
            model_obj = inner

    if not callable(write_h5):
        _log_warn(
            gui, warnings_out,
            f'Skipping model for actor {actor_name!r} ({type(model_obj).__name__}): no write_h5 method'
        )
        return

    model_group = h5_actor.create_group('model')
    try:
        write_h5(model_group)
    except Exception as exc:
        _log_warn(
            gui, warnings_out,
            f'Failed to write model for actor {actor_name!r} ({type(model_obj).__name__}): {exc}'
        )


def _write_follower(gui: MainWindow,
                    h5_actor: h5_tables.Group,
                    actor_name: str,
                    warnings_out: list[str]) -> None:
    """Writes follower nodes and function reference for a secondary actor."""
    follower_nodes = getattr(gui, 'follower_nodes', {}) or {}
    follower_functions = getattr(gui, 'follower_functions', {}) or {}
    if actor_name not in follower_nodes and actor_name not in follower_functions:
        return

    fgroup = h5_actor.create_group('follower')
    if actor_name in follower_nodes:
        nodes = follower_nodes[actor_name]
        if nodes is not None and len(nodes) > 0:
            fgroup.create_dataset('nodes', data=np.asarray(nodes, dtype='int64'))

    if actor_name in follower_functions:
        func = follower_functions[actor_name]
        mod = getattr(func, '__module__', None)
        qual = getattr(func, '__qualname__', None)
        if mod and qual and '<locals>' not in qual and '<lambda>' not in qual:
            fgroup.attrs['function'] = f'{mod}:{qual}'
        else:
            _log_warn(
                gui, warnings_out,
                f'Follower function for actor {actor_name!r} is not importable ({func!r}); skipping function reference'
            )
            fgroup.attrs['function_unserializable'] = repr(func)


def _write_actors(gui: MainWindow, h5_root: h5_tables.File, warnings_out: list[str]) -> None:
    """Writes main actor (index 0) and all secondary actors (indices 1..N)."""
    actors_group = h5_root.create_group('actors')
    load_actions = getattr(gui, 'load_actions', None)
    model_objs: dict[str, Any] = getattr(load_actions, 'model_objs', {}) or {}
    geom_props = getattr(gui, 'geometry_properties', {}) or {}

    # --- Actor 0: main ---
    main_grp = actors_group.create_group('0')
    main_grp.attrs['name'] = 'main'
    main_grp.attrs['is_main'] = True
    main_grp.attrs['ifile'] = 0

    main_model_obj = model_objs.get('main')
    if main_model_obj is None:
        main_model_obj = getattr(gui, 'model', None)

    _write_model_object(gui, main_grp, 'main', main_model_obj, warnings_out)
    _write_coords(gui, main_grp)

    xyz_nominal = getattr(gui, '_xyz_nominal', None)
    if xyz_nominal is None or len(xyz_nominal) == 0:
        xyz_cid0 = getattr(gui, 'xyz_cid0', None)
        if xyz_cid0 is not None and len(xyz_cid0) > 0:
            xyz_nominal = xyz_cid0
    _write_vtk_grid(main_grp, getattr(gui, 'grid', None), xyz_override=xyz_nominal)

    node_ids = getattr(gui, 'node_ids', None)
    if node_ids is not None and len(node_ids) > 0:
        main_grp.create_dataset('node_ids', data=np.asarray(node_ids))
    element_ids = getattr(gui, 'element_ids', None)
    if element_ids is not None and len(element_ids) > 0:
        main_grp.create_dataset('element_ids', data=np.asarray(element_ids))

    subcase_map = getattr(gui, 'isubcase_name_map', None)
    if subcase_map:
        main_grp.create_dataset('isubcase_name_map', data=json.dumps(_to_json_safe(subcase_map)))

    _write_results(gui, main_grp, warnings_out)

    main_prop = geom_props.get('main')
    if isinstance(main_prop, AltGeometry):
        _write_alt_geometry_settings(main_grp.create_group('settings'), main_prop)

    # --- Actors 1..N: secondary actors ---
    alt_grids = getattr(gui, 'alt_grids', {}) or {}
    actor_idx = 1
    for alt_name, alt_grid in alt_grids.items():
        if alt_name == 'main':
            continue
        sec_grp = actors_group.create_group(str(actor_idx))
        actor_idx += 1
        sec_grp.attrs['name'] = str(alt_name)
        sec_grp.attrs['is_main'] = False
        sec_grp.attrs['ifile'] = 0

        sec_model = model_objs.get(alt_name)
        if sec_model is not None:
            _write_model_object(gui, sec_grp, alt_name, sec_model, warnings_out)

        _write_vtk_grid(sec_grp, alt_grid, write_data_arrays=True)
        _write_follower(gui, sec_grp, alt_name, warnings_out)
        sec_grp.create_group('results')

        sec_prop = geom_props.get(alt_name)
        if isinstance(sec_prop, AltGeometry):
            _write_alt_geometry_settings(sec_grp.create_group('settings'), sec_prop)


def _write_groups(gui: MainWindow, h5_root: h5_tables.File) -> None:
    """Writes ``gui.groups``, ``gui.group_active``, and active visibility mask."""
    groups_grp = h5_root.create_group('groups')
    groups_grp.attrs['group_active'] = str(getattr(gui, 'group_active', 'main'))

    mask_ids = getattr(gui, '_mask_ids', None)
    if mask_ids is not None and len(mask_ids) > 0:
        groups_grp.create_dataset('mask_ids', data=np.asarray(mask_ids))
    mask_key = getattr(gui, '_mask_key', None)
    if mask_key is not None:
        groups_grp.attrs['mask_key'] = json.dumps(_to_json_safe(mask_key))

    groups = getattr(gui, 'groups', {}) or {}
    for idx, (gname, group) in enumerate(groups.items()):
        sub = groups_grp.create_group(str(idx))
        sub.attrs['name'] = str(getattr(group, 'name', gname))
        sub.attrs['editable'] = bool(getattr(group, 'editable', True))
        sub.attrs['elements_pound'] = int(getattr(group, 'elements_pound', 0))
        sub.attrs['nodes_pound'] = int(getattr(group, 'nodes_pound', 0))

        element_str = getattr(group, 'element_str', '')
        node_str = getattr(group, 'node_str', '')
        sub.create_dataset('element_str', data=str(element_str))
        sub.create_dataset('node_str', data=str(node_str))

        eids = getattr(group, 'element_ids', None)
        if eids is not None and len(eids) > 0:
            sub.create_dataset('element_ids', data=np.asarray(eids))
        nids = getattr(group, 'node_ids', None)
        if nids is not None and len(nids) > 0:
            sub.create_dataset('node_ids', data=np.asarray(nids))

        sub.attrs['is_visible'] = bool(getattr(group, 'is_visible', False))
        color = getattr(group, 'color', (1.0, 0.5, 0.0))
        sub.create_dataset('color', data=np.asarray(color, dtype='float64'))
        sub.attrs['opacity'] = float(getattr(group, 'opacity', 1.0))
        sub.attrs['line_width'] = int(getattr(group, 'line_width', 2))
        sub.attrs['point_size'] = int(getattr(group, 'point_size', 5))
        sub.attrs['representation'] = str(getattr(group, 'representation', 'surface'))
        sub.attrs['use_fringe'] = bool(getattr(group, 'use_fringe', False))


def _write_state(gui: MainWindow, h5_root: h5_tables.File) -> None:
    """Writes active result selection and display toggle state."""
    state_grp = h5_root.create_group('state')
    for attr in ('icase', 'icase_fringe', 'icase_disp', 'icase_vector'):
        val = getattr(gui, attr, None)
        if val is not None:
            state_grp.attrs[attr] = int(val)

    sidebar_kwargs = getattr(gui, 'active_sidebar_kwargs', None)
    if sidebar_kwargs:
        state_grp.create_dataset(
            'active_sidebar_kwargs', data=json.dumps(_to_json_safe(sidebar_kwargs))
        )

    geom_actor = getattr(gui, 'geom_actor', None)
    if geom_actor is not None:
        rep = geom_actor.GetProperty().GetRepresentation()
        state_grp.attrs['is_wireframe'] = bool(rep == 1)

    edge_actor = getattr(gui, 'edge_actor', None)
    if edge_actor is not None:
        state_grp.attrs['edges_visible'] = bool(edge_actor.GetVisibility())

    min_max_actors = getattr(gui, 'min_max_actors', None)
    if min_max_actors:
        state_grp.attrs['show_min_max'] = bool(min_max_actors[0].GetVisibility())

    settings = getattr(gui, 'settings', None)
    if settings is not None:
        state_grp.attrs['dim_max'] = float(getattr(settings, 'dim_max', 1.0))
        state_grp.attrs['show_ruler'] = bool(getattr(settings, 'show_ruler', False))

    state_grp.attrs['dim_mean'] = float(getattr(gui, 'dim_mean', 1.0))
    state_grp.attrs['glyph_scale_factor'] = float(getattr(gui, 'glyph_scale_factor', 1.0))
    state_grp.attrs['input_units'] = json.dumps(list(getattr(gui, 'input_units', ['', '', ''])))
    state_grp.attrs['display_units'] = json.dumps(list(getattr(gui, 'display_units', ['', '', ''])))


def _write_scalar_bar(h5_group: h5_tables.Group, scalar_bar: Any) -> None:
    """Writes a ``ScalarBar``'s state to ``h5_group``."""
    h5_group.attrs['is_shown'] = bool(getattr(scalar_bar, 'is_shown', True))
    h5_group.attrs['is_horizontal'] = bool(getattr(scalar_bar, 'is_horizontal', False))
    h5_group.attrs['colormap'] = str(getattr(scalar_bar, 'colormap', 'jet'))
    h5_group.attrs['colormap_space'] = str(getattr(scalar_bar, 'colormap_space', ''))
    h5_group.attrs['is_low_to_high'] = bool(getattr(scalar_bar, 'is_low_to_high', True))
    h5_group.attrs['min_value'] = float(getattr(scalar_bar, 'min_value', 0.0))
    h5_group.attrs['max_value'] = float(getattr(scalar_bar, 'max_value', 1.0))
    h5_group.attrs['nlabels'] = int(getattr(scalar_bar, 'nlabels', 11))
    h5_group.attrs['ncolors'] = int(getattr(scalar_bar, 'ncolors', 11))
    h5_group.attrs['data_format'] = str(getattr(scalar_bar, 'data_format', '%g'))
    h5_group.attrs['is_discrete'] = bool(getattr(scalar_bar, 'is_discrete', False))
    text_size = getattr(scalar_bar, 'text_size', None)
    if text_size is not None:
        h5_group.attrs['text_size'] = int(text_size)
    above_color = getattr(scalar_bar, '_above_color', None)
    if above_color is not None:
        h5_group.create_dataset('above_color', data=np.asarray(above_color, dtype='float64'))
    below_color = getattr(scalar_bar, '_below_color', None)
    if below_color is not None:
        h5_group.create_dataset('below_color', data=np.asarray(below_color, dtype='float64'))


def _write_legend(gui: MainWindow, h5_root: h5_tables.File) -> None:
    """Writes ``ScalarBar`` legend state under ``legend/``."""
    scalar_bar = getattr(gui, 'scalar_bar', None)
    if scalar_bar is None:
        return
    legend_grp = h5_root.create_group('legend')
    _write_scalar_bar(legend_grp, scalar_bar)


def _write_clipping(gui: MainWindow, h5_root: h5_tables.File) -> None:
    """Writes ``ClippingObject`` state under ``clipping/``."""
    clip_obj = getattr(gui, 'clipping_obj', None)
    if clip_obj is None:
        return
    clip_grp = h5_root.create_group('clipping')
    clip_grp.attrs['mode'] = str(getattr(clip_obj, 'mode', 'cut'))
    clip_grp.attrs['show_outlines'] = bool(getattr(clip_obj, 'show_outlines', True))
    clips = list(getattr(clip_obj, 'clips', []))
    enabled = list(getattr(clip_obj, 'enabled', []))
    clip_grp.create_dataset('clips', data=json.dumps(clips))
    if enabled:
        clip_grp.create_dataset('enabled', data=np.asarray(enabled, dtype='bool'))
    box = getattr(clip_obj, 'box', None)
    if box is not None:
        clip_grp.create_dataset('box', data=np.asarray(box, dtype='float64'))
    clip_grp.create_dataset('box_axes', data=np.asarray(clip_obj.box_axes, dtype='float64'))
    clip_grp.create_dataset('box_origin', data=np.asarray(clip_obj.box_origin, dtype='float64'))


def _write_annotations(gui: MainWindow, h5_root: h5_tables.File) -> None:
    """Writes probe/mark labels under ``annotations/``."""
    ann_grp = h5_root.create_group('annotations')
    ann_grp.attrs['label_scale'] = float(getattr(gui, 'label_scale', 1.0))

    label_actors = getattr(gui, 'label_actors', {}) or {}
    if not isinstance(label_actors, dict):
        return

    for icase, actors in label_actors.items():
        if not actors:
            continue
        texts: list[str] = []
        xyzs: list[np.ndarray] = []
        for actor in actors:
            if hasattr(actor, 'texts') and hasattr(actor, 'xyz'):
                texts.extend(str(t) for t in actor.texts)
                if len(actor.xyz) > 0:
                    xyzs.append(np.asarray(actor.xyz, dtype='float64'))
            elif hasattr(actor, 'GetInput') and hasattr(actor, 'GetPosition'):
                texts.append(str(actor.GetInput()))
                xyzs.append(np.asarray([actor.GetPosition()], dtype='float64'))
        if texts and xyzs:
            sub = ann_grp.create_group(str(int(icase)))
            sub.create_dataset('texts', data=texts)
            sub.create_dataset('xyz', data=np.vstack(xyzs))


def _write_split_view(gui: MainWindow, h5_root: h5_tables.File, warnings_out: list[str]) -> None:
    """Writes split-view layout and per-pane state under ``split_view/``."""
    mgr = getattr(gui, 'split_view_manager', None)
    if mgr is None:
        return
    sv_grp = h5_root.create_group('split_view')
    layout_mode = str(getattr(mgr, 'layout_mode', '1'))
    sv_grp.attrs['layout_mode'] = layout_mode
    sv_grp.attrs['active_view_id'] = int(getattr(mgr, 'active_view_id', 1))
    sv_grp.attrs['sync_cameras'] = bool(getattr(mgr, 'sync_cameras', False))

    if layout_mode == '1':
        return

    panes_grp = sv_grp.create_group('panes')
    panes = getattr(mgr, 'panes', {}) or {}
    visible_ids = getattr(mgr, 'visible_view_ids', ())
    for view_id in visible_ids:
        pane = panes.get(view_id)
        if pane is None:
            continue
        pgrp = panes_grp.create_group(str(int(view_id)))
        for attr in ('icase', 'icase_fringe', 'icase_disp', 'icase_vector'):
            val = getattr(pane, attr, None)
            if val is not None:
                pgrp.attrs[attr] = int(val)
        rend = getattr(pane, 'rend', None)
        if rend is not None:
            try:
                cam = rend.GetActiveCamera()
                cam_data = {
                    'position': cam.GetPosition(),
                    'focal_point': cam.GetFocalPoint(),
                    'view_angle': cam.GetViewAngle(),
                    'view_up': cam.GetViewUp(),
                    'clip_range': cam.GetClippingRange(),
                    'parallel_scale': cam.GetParallelScale(),
                    'parallel_proj': bool(cam.GetParallelProjection()),
                    'distance': cam.GetDistance(),
                }
                _write_camera_dict(pgrp.create_group('camera'), cam_data)
            except Exception as exc:
                _log_warn(gui, warnings_out, f'Could not save split-view pane {view_id} camera: {exc}')
        sbar = getattr(pane, 'scalar_bar', None)
        if sbar is not None:
            _write_scalar_bar(pgrp.create_group('legend'), sbar)


def write_pynas(gui: MainWindow, filename: PathLike) -> list[str]:
    """
    Saves the current pyNastranGUI state to a ``.pynas`` HDF5 (PyTables) file.

    Parameters
    ----------
    gui : MainWindow
        the active GUI instance
    filename : str / PathLike
        destination ``.pynas`` path

    Returns
    -------
    warnings : list[str]
        any warnings emitted for skipped/unserializable items
    """
    filename_str = os.fspath(filename)
    warnings_out: list[str] = []

    with h5_tables.File(filename_str, 'w') as h5_file:
        h5_file.attrs['version'] = PYNAS_SPEC_VERSION
        h5_file.attrs['pynastran_version'] = str(pyNastran.__version__)
        h5_file.attrs['format'] = str(gui.format or '')

        _write_files(gui, h5_file)
        _write_cameras(gui, h5_file, warnings_out)
        _write_actors(gui, h5_file, warnings_out)
        _write_groups(gui, h5_file)
        _write_state(gui, h5_file)
        _write_legend(gui, h5_file)
        _write_clipping(gui, h5_file)
        _write_annotations(gui, h5_file)
        _write_split_view(gui, h5_file, warnings_out)

    return warnings_out


# ==============================================================================
# READ / LOAD
# ==============================================================================

def _read_camera_dict(h5_group: h5_tables.Group) -> dict[str, Any]:
    """Reads a camera dict from ``h5_group``."""
    data: dict[str, Any] = {}
    for key in ('position', 'focal_point', 'view_up', 'clip_range'):
        if key in h5_group:
            data[key] = tuple(float(v) for v in h5_group[key][()])
    for key in ('view_angle', 'parallel_scale', 'distance'):
        if key in h5_group.attrs:
            data[key] = float(h5_group.attrs[key])
    if 'parallel_proj' in h5_group.attrs:
        data['parallel_proj'] = bool(h5_group.attrs['parallel_proj'])
    return data


def _read_alt_geometry_settings(gui: MainWindow, h5_group: h5_tables.Group, name: str) -> AltGeometry:
    """Reconstructs an ``AltGeometry`` from ``h5_group``."""
    color = None
    if 'color' in h5_group:
        color = tuple(int(c) for c in h5_group['color'][()])
    display = _decode_str(h5_group.attrs['display']) if 'display' in h5_group.attrs else None
    return AltGeometry(
        gui,
        name=name,
        color=color,
        line_width=int(h5_group.attrs['line_width']) if 'line_width' in h5_group.attrs else 1,
        opacity=float(h5_group.attrs['opacity']) if 'opacity' in h5_group.attrs else 1.0,
        point_size=int(h5_group.attrs['point_size']) if 'point_size' in h5_group.attrs else 1,
        bar_scale=float(h5_group.attrs['bar_scale']) if 'bar_scale' in h5_group.attrs else 1.0,
        representation=_decode_str(h5_group.attrs['representation']) if 'representation' in h5_group.attrs else 'main',
        display=display,
        is_visible=bool(h5_group.attrs['is_visible']) if 'is_visible' in h5_group.attrs else True,
        is_pickable=bool(h5_group.attrs['is_pickable']) if 'is_pickable' in h5_group.attrs else False,
        visible_in_geometry_properties=(
            bool(h5_group.attrs['visible_in_geometry_properties'])
            if 'visible_in_geometry_properties' in h5_group.attrs else True
        ),
        point_value=_decode_str(h5_group.attrs['point_value']) if 'point_value' in h5_group.attrs else '',
        point_scale=_decode_str(h5_group.attrs['point_scale']) if 'point_scale' in h5_group.attrs else '',
        merge_name=_decode_str(h5_group.attrs['merge_name']) if 'merge_name' in h5_group.attrs else '',
        has_shell_thickness=(
            bool(h5_group.attrs['has_shell_thickness'])
            if 'has_shell_thickness' in h5_group.attrs else False
        ),
        show_shell_thickness=(
            bool(h5_group.attrs['show_shell_thickness'])
            if 'show_shell_thickness' in h5_group.attrs else False
        ),
        shell_scale=float(h5_group.attrs['shell_scale']) if 'shell_scale' in h5_group.attrs else 1.0,
    )


def _read_vtk_grid(h5_actor: h5_tables.Group, grid: vtkUnstructuredGrid) -> Optional[np.ndarray]:
    """Populates ``grid`` from ``points/`` and ``cells/`` in ``h5_actor``. Returns ``xyz``."""
    xyz: Optional[np.ndarray] = None
    if 'points' in h5_actor:
        pts_grp = h5_actor['points']
        if 'xyz' in pts_grp:
            xyz = np.asarray(pts_grp['xyz'][()], dtype='float64')
            grid.SetPoints(numpy_to_vtk_points(xyz))
        if 'point_data' in pts_grp:
            pd_grp = pts_grp['point_data']
            for key in pd_grp.keys():
                ds = pd_grp[key]
                arr = ds[()]
                arr_name = _decode_str(ds.attrs['name']) if 'name' in ds.attrs else key
                vtk_arr = numpy_to_vtk(arr, deep=1)
                vtk_arr.SetName(arr_name)
                grid.GetPointData().AddArray(vtk_arr)

    if 'cells' in h5_actor:
        cells_grp = h5_actor['cells']
        if 'cell_types' in cells_grp and 'offsets' in cells_grp and 'connectivity' in cells_grp:
            cell_types = np.asarray(cells_grp['cell_types'][()], dtype='uint8')
            offsets = np.asarray(cells_grp['offsets'][()])
            connectivity = np.asarray(cells_grp['connectivity'][()])
            vtk_cell_types = numpy_to_vtk(cell_types, deep=1)
            vtk_offsets = numpy_to_vtk_idtype(offsets, deep=1)
            vtk_conn = numpy_to_vtk_idtype(connectivity, deep=1)
            cell_array = vtkCellArray()
            cell_array.SetData(vtk_offsets, vtk_conn)
            if ('face_offsets' in cells_grp and 'face_connectivity' in cells_grp and
                    'face_loc_offsets' in cells_grp and 'face_loc_connectivity' in cells_grp):
                faces = vtkCellArray()
                faces.SetData(
                    numpy_to_vtk_idtype(np.asarray(cells_grp['face_offsets'][()]), deep=1),
                    numpy_to_vtk_idtype(np.asarray(cells_grp['face_connectivity'][()]), deep=1),
                )
                face_locs = vtkCellArray()
                face_locs.SetData(
                    numpy_to_vtk_idtype(np.asarray(cells_grp['face_loc_offsets'][()]), deep=1),
                    numpy_to_vtk_idtype(np.asarray(cells_grp['face_loc_connectivity'][()]), deep=1),
                )
                grid.SetPolyhedralCells(vtk_cell_types, cell_array, face_locs, faces)
            else:
                grid.SetCells(vtk_cell_types, cell_array)
        if 'cell_data' in cells_grp:
            cd_grp = cells_grp['cell_data']
            for key in cd_grp.keys():
                ds = cd_grp[key]
                arr = ds[()]
                arr_name = _decode_str(ds.attrs['name']) if 'name' in ds.attrs else key
                vtk_arr = numpy_to_vtk(arr, deep=1)
                vtk_arr.SetName(arr_name)
                grid.GetCellData().AddArray(vtk_arr)

    grid.Modified()
    return xyz


def _prune_form(nodes: list[Any], valid_icases: set[int]) -> list[tuple[Any, Any, Any]]:
    """Converts JSON form lists back to tuples and drops skipped icases."""
    out: list[tuple[Any, Any, Any]] = []
    for item in nodes:
        if not isinstance(item, (list, tuple)) or len(item) != 3:
            continue
        name, icase, children = item
        if icase is None:
            pruned_children = _prune_form(children, valid_icases) if isinstance(children, (list, tuple)) else []
            if pruned_children:
                out.append((name, None, pruned_children))
        else:
            icase_int = int(icase)
            if icase_int in valid_icases:
                out.append((name, icase_int, children if isinstance(children, list) else []))
    return out


def _read_model_object(gui: MainWindow,
                       fmt: str,
                       h5_actor: h5_tables.Group,
                       actor_name: str,
                       warnings_out: list[str]) -> Any:
    """Loads ``actors/<idx>/model`` via the format's ``load_h5`` if available."""
    if 'model' not in h5_actor:
        return None

    model_group = h5_actor['model']
    cls_obj = None
    if fmt and fmt in gui.format_class_map:
        cls = gui.format_class_map[fmt]
        if cls is not None:
            cls_obj = cls(gui)
    elif fmt == 'nastran':
        from pyNastran.bdf.bdf import BDF
        cls_obj = BDF(debug=False, log=gui.log)
        gui.model = cls_obj

    if cls_obj is None:
        _log_warn(
            gui, warnings_out,
            f'Skipping model load for actor {actor_name!r} (format={fmt!r}): format class not available'
        )
        return None

    load_h5 = getattr(cls_obj, 'load_h5', None)
    if not callable(load_h5):
        inner = getattr(cls_obj, 'model', None)
        load_h5 = getattr(inner, 'load_h5', None) if inner is not None else None
        if not callable(load_h5):
            _log_warn(
                gui, warnings_out,
                f'Skipping model load for actor {actor_name!r} ({type(cls_obj).__name__}): no load_h5 method'
            )
            return None

    try:
        load_h5(model_group)
    except Exception as exc:
        _log_warn(
            gui, warnings_out,
            f'Failed to load model for actor {actor_name!r} ({type(cls_obj).__name__}): {exc}'
        )
        return None
    return cls_obj


def _read_coords(gui: MainWindow, h5_actor: h5_tables.Group, dim_max: float) -> None:
    """Restores GUI coordinate systems from ``actors/0/coords/``."""
    if 'coords' not in h5_actor:
        gui.create_global_axes(dim_max)
        return

    coords_grp = h5_actor['coords']
    if 'coord_id' not in coords_grp:
        gui.create_global_axes(dim_max)
        return

    cids = coords_grp['coord_id'][()]
    types = coords_grp['type'][()] if 'type' in coords_grp else ['R'] * len(cids)
    origins = coords_grp['origin'][()]
    betas = coords_grp['beta'][()]
    labels = coords_grp['label'][()] if 'label' in coords_grp else None
    visibles = coords_grp['is_visible'][()] if 'is_visible' in coords_grp else None
    scales = coords_grp['scale'][()] if 'scale' in coords_grp else None

    for idx, cid in enumerate(cids):
        cid_int = int(cid)
        origin = np.asarray(origins[idx], dtype='float64')
        beta = np.asarray(betas[idx], dtype='float64').reshape(3, 3)
        ctype_raw = _decode_str(types[idx])
        ctype_map = {'R': 'xyz', 'C': 'rtz', 'S': 'rtp'}
        ctype = ctype_map.get(ctype_raw.upper()[:1], 'xyz')
        label = _decode_str(labels[idx]) if labels is not None else ('Global XYZ' if cid_int == 0 else f'coord {cid_int}')
        is_vis = bool(visibles[idx]) if visibles is not None else True
        scale = float(scales[idx]) if scales is not None else 1.0

        if cid_int == 0:
            gui.create_global_axes(dim_max)
            if 0 in gui.axes:
                gui.axes[0].SetVisibility(is_vis)
            if 'Global XYZ' in gui.geometry_properties and isinstance(gui.geometry_properties['Global XYZ'], CoordProperties):
                gui.geometry_properties['Global XYZ'].is_visible = is_vis
                gui.geometry_properties['Global XYZ'].scale = scale
        else:
            gui.tool_actions.create_coordinate_system(
                cid_int, dim_max, label=label, origin=origin,
                matrix_3x3=beta, coord_type=ctype,
            )
            if cid_int in gui.axes:
                gui.axes[cid_int].SetVisibility(is_vis)
            for prop in gui.geometry_properties.values():
                if isinstance(prop, CoordProperties) and prop.label == label:
                    prop.is_visible = is_vis
                    prop.scale = scale


def _build_result_context(gui: MainWindow) -> dict[str, Any]:
    """Builds shared parent context (model, ids, xyz, coords, ResultGeometry) for result load_h5."""
    load_actions = getattr(gui, 'load_actions', None)
    model_objs = getattr(load_actions, 'model_objs', {}) or {}
    main_obj = model_objs.get('main')
    inner_model = getattr(main_obj, 'model', main_obj) if main_obj is not None else getattr(gui, 'model', None)

    node_id = getattr(gui, 'node_ids', None)
    element_id = getattr(gui, 'element_ids', None)
    xyz = getattr(gui, '_xyz_nominal', None)
    if xyz is None or len(xyz) == 0:
        xyz = getattr(gui, 'xyz_cid0', None)

    element_rows = None
    if element_id is not None and len(element_id) > 0:
        from pyNastran.femutils.utils import ElementRowMap
        element_rows = ElementRowMap(element_id)

    geometry = None
    coords = None
    if inner_model is not None and node_id is not None and xyz is not None and len(xyz) > 0:
        if hasattr(inner_model, 'coords') or hasattr(inner_model, 'coord'):
            try:
                from pyNastran.op2.tools.result_transforms import ResultGeometry
                geometry = ResultGeometry.from_bdf(inner_model, node_id=node_id, xyz_cid0=xyz)
                coords = geometry.coords
            except Exception:
                geometry = None
                coords = getattr(inner_model, 'coords', None)
    if coords is None and inner_model is not None:
        coords = getattr(inner_model, 'coords', None)

    return {
        'gui': gui,
        'model': inner_model,
        'node_id': node_id,
        'element_id': element_id,
        'nnodes': int(getattr(gui, 'nnodes', 0)),
        'xyz': xyz,
        'coords': coords,
        'geometry': geometry,
        'element_rows': element_rows,
    }


def _read_results(gui: MainWindow,
                  h5_actor: h5_tables.Group,
                  warnings_out: list[str]) -> tuple[list[Any], dict[int, Any]]:
    """Loads ``results/objects``, ``results/cases``, and ``results/form``."""
    if 'results' not in h5_actor:
        return [], {}

    res_grp = h5_actor['results']
    loaded_objects: dict[int, Any] = {}
    warned_classes: set[str] = set()
    context: Optional[dict[str, Any]] = None

    if 'objects' in res_grp:
        objs_grp = res_grp['objects']
        for oid_str in sorted(objs_grp.keys(), key=lambda s: int(s)):
            obj_grp = objs_grp[oid_str]
            cls_name = _decode_str(obj_grp.attrs['class_obj']) if 'class_obj' in obj_grp.attrs else ''
            cls = _resolve_result_class(cls_name)
            load_h5 = getattr(cls, 'load_h5', None) if cls is not None else None
            if not callable(load_h5):
                if cls_name not in warned_classes:
                    warned_classes.add(cls_name)
                    _log_warn(
                        gui, warnings_out,
                        f'Skipping result class {cls_name!r} (obj_id={oid_str}): no load_h5 method'
                    )
                continue
            try:
                params = inspect.signature(load_h5).parameters
                if len(params) >= 2:
                    if context is None:
                        context = _build_result_context(gui)
                    loaded_objects[int(oid_str)] = load_h5(obj_grp, context)
                else:
                    loaded_objects[int(oid_str)] = load_h5(obj_grp)
            except Exception as exc:
                _log_warn(
                    gui, warnings_out,
                    f'Failed to load result object {cls_name!r} (obj_id={oid_str}): {exc}'
                )

    cases: dict[int, Any] = {}
    if 'cases' in res_grp:
        cases_grp = res_grp['cases']
        for icase_str in sorted(cases_grp.keys(), key=lambda s: int(s)):
            cgrp = cases_grp[icase_str]
            obj_id = int(cgrp.attrs['obj_id'])
            if obj_id not in loaded_objects:
                continue
            i_key = int(cgrp.attrs['i'])
            resname = json.loads(_decode_str(cgrp.attrs['resname']))
            if isinstance(resname, list):
                resname = tuple(resname)
            cases[int(icase_str)] = (loaded_objects[obj_id], (i_key, resname))

    form: list[Any] = []
    if 'form' in res_grp:
        raw_form = json.loads(_decode_str(res_grp['form'][()]))
        form = _prune_form(raw_form, set(cases.keys()))

    return form, cases


def _read_follower(gui: MainWindow,
                   h5_actor: h5_tables.Group,
                   actor_name: str,
                   warnings_out: list[str]) -> None:
    """Restores follower nodes and function for a secondary actor."""
    if 'follower' not in h5_actor:
        return
    fgrp = h5_actor['follower']
    if 'nodes' in fgrp:
        gui.follower_nodes[actor_name] = [int(n) for n in fgrp['nodes'][()]]
    if 'function' in fgrp.attrs:
        func_ref = _decode_str(fgrp.attrs['function'])
        try:
            mod_name, qualname = func_ref.split(':', 1)
            obj = importlib.import_module(mod_name)
            for part in qualname.split('.'):
                obj = getattr(obj, part)
            gui.follower_functions[actor_name] = obj
        except Exception as exc:
            _log_warn(
                gui, warnings_out,
                f'Could not import follower function {func_ref!r} for actor {actor_name!r}: {exc}'
            )
    elif 'function_unserializable' in fgrp.attrs:
        _log_warn(
            gui, warnings_out,
            f'Follower function for actor {actor_name!r} was not serializable when saved; skipping'
        )


def _read_groups(gui: MainWindow, h5_root: h5_tables.File) -> None:
    """Restores ``gui.groups``, ``gui.group_active``, and visibility mask."""
    if 'groups' not in h5_root:
        return
    groups_grp = h5_root['groups']
    gui.groups = {}
    for key in sorted((k for k in groups_grp.keys() if k.isdigit()), key=int):
        sub = groups_grp[key]
        name = _decode_str(sub.attrs['name'])
        element_str = _decode_str(sub['element_str'][()]) if 'element_str' in sub else ''
        node_str = _decode_str(sub['node_str'][()]) if 'node_str' in sub else ''
        elements_pound = int(sub.attrs['elements_pound']) if 'elements_pound' in sub.attrs else 0
        nodes_pound = int(sub.attrs['nodes_pound']) if 'nodes_pound' in sub.attrs else 0
        editable = bool(sub.attrs['editable']) if 'editable' in sub.attrs else True
        group = Group(name, element_str, elements_pound, node_str, nodes_pound, editable=editable)
        color = tuple(float(c) for c in sub['color'][()]) if 'color' in sub else None
        group.set_display(
            is_visible=bool(sub.attrs['is_visible']) if 'is_visible' in sub.attrs else None,
            color=color,
            opacity=float(sub.attrs['opacity']) if 'opacity' in sub.attrs else None,
            line_width=int(sub.attrs['line_width']) if 'line_width' in sub.attrs else None,
            point_size=int(sub.attrs['point_size']) if 'point_size' in sub.attrs else None,
            representation=_decode_str(sub.attrs['representation']) if 'representation' in sub.attrs else None,
            use_fringe=bool(sub.attrs['use_fringe']) if 'use_fringe' in sub.attrs else None,
        )
        gui.groups[name] = group

    if 'group_active' in groups_grp.attrs:
        gui.group_active = _decode_str(groups_grp.attrs['group_active'])
    if 'mask_ids' in groups_grp:
        gui._mask_ids = np.asarray(groups_grp['mask_ids'][()])
    if 'mask_key' in groups_grp.attrs:
        gui._mask_key = json.loads(_decode_str(groups_grp.attrs['mask_key']))


def _read_scalar_bar(h5_group: h5_tables.Group, scalar_bar: Any) -> None:
    """Restores ``ScalarBar`` attributes from ``h5_group``."""
    if 'is_horizontal' in h5_group.attrs:
        scalar_bar.is_horizontal = bool(h5_group.attrs['is_horizontal'])
    if 'colormap' in h5_group.attrs:
        scalar_bar.colormap = _decode_str(h5_group.attrs['colormap'])
    if 'colormap_space' in h5_group.attrs:
        scalar_bar.colormap_space = _decode_str(h5_group.attrs['colormap_space'])
    if 'is_low_to_high' in h5_group.attrs:
        scalar_bar.is_low_to_high = bool(h5_group.attrs['is_low_to_high'])
    if 'min_value' in h5_group.attrs:
        scalar_bar.min_value = float(h5_group.attrs['min_value'])
    if 'max_value' in h5_group.attrs:
        scalar_bar.max_value = float(h5_group.attrs['max_value'])
    if 'nlabels' in h5_group.attrs:
        scalar_bar.nlabels = int(h5_group.attrs['nlabels'])
    if 'ncolors' in h5_group.attrs:
        scalar_bar.ncolors = int(h5_group.attrs['ncolors'])
    if 'data_format' in h5_group.attrs:
        scalar_bar.data_format = _decode_str(h5_group.attrs['data_format'])
    if 'is_discrete' in h5_group.attrs:
        scalar_bar.is_discrete = bool(h5_group.attrs['is_discrete'])
    if 'text_size' in h5_group.attrs:
        scalar_bar.text_size = int(h5_group.attrs['text_size'])
    if 'above_color' in h5_group:
        scalar_bar._above_color = tuple(float(c) for c in h5_group['above_color'][()])
    if 'below_color' in h5_group:
        scalar_bar._below_color = tuple(float(c) for c in h5_group['below_color'][()])
    if 'is_shown' in h5_group.attrs:
        scalar_bar.set_visibility(bool(h5_group.attrs['is_shown']))


def _read_cameras(gui: MainWindow, h5_root: h5_tables.File, warnings_out: list[str]) -> None:
    """Restores saved camera views and current camera from ``cameras/``."""
    if 'cameras' not in h5_root:
        return
    camera_obj = getattr(gui, 'camera_obj', None)
    if camera_obj is None:
        return

    cam_grp = h5_root['cameras']
    if 'saved' in cam_grp:
        saved_grp = cam_grp['saved']
        restored: dict[str, dict[str, Any]] = {}
        for idx_str in sorted((k for k in saved_grp.keys() if k.isdigit()), key=int):
            sub = saved_grp[idx_str]
            name = _decode_str(sub.attrs['name']) if 'name' in sub.attrs else idx_str
            restored[name] = _read_camera_dict(sub)
        if 'order' in saved_grp.attrs:
            order = json.loads(_decode_str(saved_grp.attrs['order']))
            camera_obj.cameras = {n: restored[n] for n in order if n in restored}
            for n, d in restored.items():
                if n not in camera_obj.cameras:
                    camera_obj.cameras[n] = d
        else:
            camera_obj.cameras = restored

    if 'current' in cam_grp and getattr(gui, 'rend', None) is not None:
        try:
            current_data = _read_camera_dict(cam_grp['current'])
            if all(k in current_data for k in ('position', 'focal_point', 'view_up')):
                camera_obj.on_set_camera_data(current_data, show_log=False)
        except Exception as exc:
            _log_warn(gui, warnings_out, f'Could not restore current camera view: {exc}')


def _read_clipping(gui: MainWindow, h5_root: h5_tables.File, warnings_out: list[str]) -> None:
    """Restores ``ClippingObject`` state from ``clipping/``."""
    if 'clipping' not in h5_root:
        return
    clip_obj = getattr(gui, 'clipping_obj', None)
    if clip_obj is None:
        return
    clip_grp = h5_root['clipping']
    clips = json.loads(_decode_str(clip_grp['clips'][()])) if 'clips' in clip_grp else []
    enabled = [bool(v) for v in clip_grp['enabled'][()]] if 'enabled' in clip_grp else [True] * len(clips)
    mode = _decode_str(clip_grp.attrs['mode']) if 'mode' in clip_grp.attrs else 'cut'
    show_outlines = bool(clip_grp.attrs['show_outlines']) if 'show_outlines' in clip_grp.attrs else True
    box = np.asarray(clip_grp['box'][()], dtype='float64') if 'box' in clip_grp else None
    box_axes = np.asarray(clip_grp['box_axes'][()], dtype='float64') if 'box_axes' in clip_grp else np.eye(3)
    box_origin = np.asarray(clip_grp['box_origin'][()], dtype='float64') if 'box_origin' in clip_grp else np.zeros(3)

    clip_obj.show_outlines = show_outlines
    if clips or box is not None:
        try:
            clip_obj.set_clip_planes(
                clips, enabled=enabled, mode=mode,
                box=box, box_axes=box_axes, box_origin=box_origin,
                show_log=False,
            )
        except Exception as exc:
            _log_warn(gui, warnings_out, f'Could not restore clipping state: {exc}')


def _read_annotations(gui: MainWindow, h5_root: h5_tables.File, warnings_out: list[str]) -> None:
    """Restores probe/mark labels from ``annotations/``."""
    if 'annotations' not in h5_root:
        return
    ann_grp = h5_root['annotations']
    if 'label_scale' in ann_grp.attrs:
        gui.label_scale = float(ann_grp.attrs['label_scale'])

    mark_actions = getattr(gui, 'mark_actions', None)
    if mark_actions is None:
        return

    for key in ann_grp.keys():
        if not key.lstrip('-').isdigit():
            continue
        icase = int(key)
        sub = ann_grp[key]
        if 'texts' not in sub or 'xyz' not in sub:
            continue
        texts = [_decode_str(t) for t in sub['texts'][()]]
        xyz = np.asarray(sub['xyz'][()], dtype='float64')
        gui.label_actors.setdefault(icase, [])
        for text, pt in zip(texts, xyz):
            try:
                actor = mark_actions.create_annotation(text, float(pt[0]), float(pt[1]), float(pt[2]))
                actor.SetVisibility(icase == getattr(gui, 'icase_fringe', None))
                gui.label_actors[icase].append(actor)
            except Exception as exc:
                _log_warn(gui, warnings_out, f'Could not restore annotation for icase={icase}: {exc}')
                break


def _read_state(gui: MainWindow, h5_root: h5_tables.File, plot: bool, warnings_out: list[str]) -> None:
    """Restores active case selection and display toggle state from ``state/``."""
    if 'state' not in h5_root:
        return
    state_grp = h5_root['state']
    if 'dim_max' in state_grp.attrs and getattr(gui, 'settings', None) is not None:
        gui.settings.dim_max = float(state_grp.attrs['dim_max'])
    if 'dim_mean' in state_grp.attrs:
        gui.dim_mean = float(state_grp.attrs['dim_mean'])
    if 'glyph_scale_factor' in state_grp.attrs:
        gui.glyph_scale_factor = float(state_grp.attrs['glyph_scale_factor'])
    if 'input_units' in state_grp.attrs:
        gui.input_units = json.loads(_decode_str(state_grp.attrs['input_units']))
    if 'display_units' in state_grp.attrs:
        gui.display_units = json.loads(_decode_str(state_grp.attrs['display_units']))
    if 'active_sidebar_kwargs' in state_grp:
        gui.active_sidebar_kwargs = json.loads(_decode_str(state_grp['active_sidebar_kwargs'][()]))

    if 'is_wireframe' in state_grp.attrs and getattr(gui, 'geom_actor', None) is not None:
        if bool(state_grp.attrs['is_wireframe']):
            gui.geom_actor.GetProperty().SetRepresentationToWireframe()
        else:
            gui.geom_actor.GetProperty().SetRepresentationToSurface()

    if 'edges_visible' in state_grp.attrs and getattr(gui, 'edge_actor', None) is not None:
        gui.edge_actor.SetVisibility(bool(state_grp.attrs['edges_visible']))

    if 'show_min_max' in state_grp.attrs and getattr(gui, 'min_max_actors', None):
        vis = bool(state_grp.attrs['show_min_max'])
        for actor in gui.min_max_actors:
            actor.SetVisibility(vis)

    if 'show_ruler' in state_grp.attrs and getattr(gui, 'settings', None) is not None:
        try:
            gui.settings.set_ruler(show=bool(state_grp.attrs['show_ruler']))
        except Exception:
            gui.settings.show_ruler = bool(state_grp.attrs['show_ruler'])

    if plot and gui.result_cases:
        icase_fringe = int(state_grp.attrs['icase_fringe']) if 'icase_fringe' in state_grp.attrs else None
        icase_disp = int(state_grp.attrs['icase_disp']) if 'icase_disp' in state_grp.attrs else None
        icase_vector = int(state_grp.attrs['icase_vector']) if 'icase_vector' in state_grp.attrs else None
        if icase_fringe is not None and icase_fringe in gui.result_cases:
            try:
                gui.cycle_results_explicit(icase_fringe, explicit=True)
            except Exception as exc:
                _log_warn(gui, warnings_out, f'Could not activate fringe icase={icase_fringe}: {exc}')
        if icase_disp is not None and icase_disp in gui.result_cases:
            gui.icase_disp = icase_disp
        if icase_vector is not None and icase_vector in gui.result_cases:
            gui.icase_vector = icase_vector


def _read_split_view(gui: MainWindow, h5_root: h5_tables.File, warnings_out: list[str]) -> None:
    """Restores split-view layout and per-pane state from ``split_view/``."""
    if 'split_view' not in h5_root:
        return
    mgr = getattr(gui, 'split_view_manager', None)
    if mgr is None:
        return
    sv_grp = h5_root['split_view']
    layout_mode = _decode_str(sv_grp.attrs['layout_mode']) if 'layout_mode' in sv_grp.attrs else '1'
    sync_cameras = bool(sv_grp.attrs['sync_cameras']) if 'sync_cameras' in sv_grp.attrs else False
    active_view_id = int(sv_grp.attrs['active_view_id']) if 'active_view_id' in sv_grp.attrs else 1

    if layout_mode != '1':
        try:
            mgr.set_layout(layout_mode)
            mgr.set_sync_cameras(sync_cameras)
            if 'panes' in sv_grp:
                panes_grp = sv_grp['panes']
                for vid_str in sorted((k for k in panes_grp.keys() if k.isdigit()), key=int):
                    pane = mgr.panes.get(int(vid_str))
                    if pane is None:
                        continue
                    pgrp = panes_grp[vid_str]
                    if 'camera' in pgrp and getattr(pane, 'rend', None) is not None:
                        cam_data = _read_camera_dict(pgrp['camera'])
                        cam = pane.rend.GetActiveCamera()
                        if 'position' in cam_data:
                            cam.SetPosition(*cam_data['position'])
                        if 'focal_point' in cam_data:
                            cam.SetFocalPoint(*cam_data['focal_point'])
                        if 'view_up' in cam_data:
                            cam.SetViewUp(*cam_data['view_up'])
                        if 'view_angle' in cam_data:
                            cam.SetViewAngle(cam_data['view_angle'])
                        if 'parallel_scale' in cam_data:
                            cam.SetParallelScale(cam_data['parallel_scale'])
                        if 'parallel_proj' in cam_data:
                            cam.SetParallelProjection(int(cam_data['parallel_proj']))
                    if 'legend' in pgrp and getattr(pane, 'scalar_bar', None) is not None:
                        _read_scalar_bar(pgrp['legend'], pane.scalar_bar)
            mgr.set_active_view(active_view_id)
        except Exception as exc:
            _log_warn(gui, warnings_out, f'Could not restore split_view state: {exc}')


def load_pynas(gui: MainWindow, filename: PathLike, plot: bool=True) -> list[str]:
    """
    Loads a ``.pynas`` HDF5 (PyTables) session file into ``gui``.

    Parameters
    ----------
    gui : MainWindow
        the target GUI instance
    filename : str / PathLike
        path to the ``.pynas`` file
    plot : bool; default=True
        whether to activate the saved result case and render

    Returns
    -------
    warnings : list[str]
        any warnings emitted for skipped/unsupported items
    """
    filename_str = os.fspath(filename)
    warnings_out: list[str] = []

    with h5_tables.File(filename_str, 'r') as h5_file:
        version = _decode_str(h5_file.attrs['version']) if 'version' in h5_file.attrs else ''
        if version and version.split('.')[0] != PYNAS_SPEC_VERSION.split('.')[0]:
            _log_warn(
                gui, warnings_out,
                f'Loading .pynas spec version {version!r} with reader v{PYNAS_SPEC_VERSION!r}'
            )
        fmt = _decode_str(h5_file.attrs['format']) if 'format' in h5_file.attrs else ''

        # Reset current GUI state
        gui.name = 'main'
        gui._reset_model('main')
        if not hasattr(gui.load_actions, 'model_objs'):
            gui.load_actions.model_objs = {}
        else:
            gui.load_actions.model_objs.clear()
        gui.groups = {}
        gui.group_active = 'main'
        remove_group_actors(gui, render=False)
        if getattr(gui, 'clipping_obj', None) is not None:
            gui.clipping_obj.clear()
        gui.format = fmt or None

        # files/ is purely documentary (no-op on load)

        # Actors
        if 'actors' in h5_file:
            actors_grp = h5_file['actors']
            actor_keys = sorted((k for k in actors_grp.keys() if k.isdigit()), key=int)

            # Find main actor first
            main_key = None
            for key in actor_keys:
                sub = actors_grp[key]
                if bool(sub.attrs['is_main']) if 'is_main' in sub.attrs else (
                    _decode_str(sub.attrs['name']) == 'main' if 'name' in sub.attrs else key == '0'
                ):
                    main_key = key
                    break

            if main_key is not None:
                main_grp = actors_grp[main_key]
                model_obj = _read_model_object(gui, fmt, main_grp, 'main', warnings_out)
                if model_obj is not None:
                    gui.load_actions.model_objs['main'] = model_obj

                xyz = _read_vtk_grid(main_grp, gui.grid)
                if xyz is not None and len(xyz) > 0:
                    gui.nnodes = int(len(xyz))
                    gui._xyz_nominal = xyz.copy()
                    gui.xyz_cid0 = xyz.copy()
                    dim_max = float((xyz.max(axis=0) - xyz.min(axis=0)).max())
                    if dim_max <= 0.0:
                        dim_max = 1.0
                else:
                    dim_max = 1.0
                gui.nelements = int(gui.grid.GetNumberOfCells())

                if 'node_ids' in main_grp:
                    gui.node_ids = np.asarray(main_grp['node_ids'][()])
                if 'element_ids' in main_grp:
                    gui.element_ids = np.asarray(main_grp['element_ids'][()])
                if 'isubcase_name_map' in main_grp:
                    raw_map = json.loads(_decode_str(main_grp['isubcase_name_map'][()]))
                    gui.isubcase_name_map = {
                        (int(k) if k.lstrip('-').isdigit() else k): v
                        for k, v in raw_map.items()
                    }

                _read_coords(gui, main_grp, dim_max)

                if 'settings' in main_grp:
                    gui.geometry_properties['main'] = _read_alt_geometry_settings(
                        gui, main_grp['settings'], 'main'
                    )

                form, cases = _read_results(gui, main_grp, warnings_out)
                if cases:
                    gui._finish_results_io2('main', form, cases)

            # Secondary actors
            for key in actor_keys:
                if key == main_key:
                    continue
                sec_grp = actors_grp[key]
                alt_name = _decode_str(sec_grp.attrs['name']) if 'name' in sec_grp.attrs else f'actor_{key}'

                if 'model' in sec_grp:
                    sec_model = _read_model_object(gui, fmt, sec_grp, alt_name, warnings_out)
                    if sec_model is not None:
                        gui.load_actions.model_objs[alt_name] = sec_model

                alt_grid = vtkUnstructuredGrid()
                _read_vtk_grid(sec_grp, alt_grid)
                gui.alt_grids[alt_name] = alt_grid

                if 'settings' in sec_grp:
                    gui.geometry_properties[alt_name] = _read_alt_geometry_settings(
                        gui, sec_grp['settings'], alt_name
                    )
                else:
                    gui.geometry_properties[alt_name] = AltGeometry(gui, alt_name, representation='surface')

                gui.tool_actions.add_alt_geometry(alt_grid, alt_name)
                _read_follower(gui, sec_grp, alt_name, warnings_out)

        _read_groups(gui, h5_file)
        _read_state(gui, h5_file, plot=plot, warnings_out=warnings_out)

        if 'legend' in h5_file and getattr(gui, 'scalar_bar', None) is not None:
            _read_scalar_bar(h5_file['legend'], gui.scalar_bar)

        _read_clipping(gui, h5_file, warnings_out)
        _read_annotations(gui, h5_file, warnings_out)
        _read_cameras(gui, h5_file, warnings_out)
        _read_split_view(gui, h5_file, warnings_out)

    gui.pynas_filename = filename_str
    return warnings_out
