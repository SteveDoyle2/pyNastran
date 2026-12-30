"""
Extrudes 2D shell cells (quads / triangles) of a VTK actor into 3D solid
elements (``VTK_HEXAHEDRON`` / ``VTK_WEDGE``) using registered per-cell (or
per-corner) thickness and optional normal offset.

Works for any actor (``'main'`` or any alternate VTK grid such as
``'caero_boxes'``), and integrates with ``Edit Geometry Properties`` via
``AltGeometry.has_shell_thickness``, ``show_shell_thickness``, and
``shell_scale``.

Examples
--------
>>> register_shell_thickness(gui, 'main', thickness=t, offset=zoffs,
...                          cell_indices=shell_cells)
>>> set_shell_thickness(gui, 'main', show=True, scale=1.0)
>>> set_shell_thickness(gui, 'main', show=False)

>>> # CAERO1 boxes have thickness (2*h from THICKJ) and no offset:
>>> register_shell_thickness(gui, 'caero_boxes', thickness=corner_2h,
...                          offset=None)
>>> set_shell_thickness(gui, 'caero_boxes', show=True, scale=5.0)
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Optional, TYPE_CHECKING

import numpy as np
from vtkmodules.vtkCommonCore import vtkPoints
from vtkmodules.vtkCommonDataModel import (
    vtkCellArray, vtkUnstructuredGrid,
    VTK_HEXAHEDRON, VTK_QUAD, VTK_QUADRATIC_QUAD,
    VTK_QUADRATIC_TRIANGLE, VTK_TRIANGLE, VTK_WEDGE,
)
from vtkmodules.util.numpy_support import numpy_to_vtk, vtk_to_numpy

from pyNastran.gui.utils.vtk.base_utils import get_cell_types_array, create_vtk_cell_array

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow

SHELL_CELL_TYPES = {
    VTK_TRIANGLE,
    VTK_QUAD,
    VTK_QUADRATIC_TRIANGLE,
    VTK_QUADRATIC_QUAD,
}


@dataclass
class ShellThicknessData:
    """
    Registered thickness and optional normal offset for an actor's 2D shells.

    Attributes
    ----------
    thickness : (nshell,) or (nshell, max_corners) float64 ndarray
        Total shell thickness (along the cell normal).  A 1-D array gives a
        uniform thickness per shell cell; a 2-D array gives per-corner
        thickness (up to 4 corners for quads, 3 for triangles), supporting
        tapered shells (``CQUAD4`` ``T1..T4``) and airfoil profiles
        (``CAERO1`` ``2*h(x)``).
    offset : None, (nshell,) or (nshell, max_corners) float64 ndarray
        Midplane offset along the cell normal (e.g., Nastran ``ZOFFS``).
        ``None`` means zero offset (e.g., symmetric ``CAERO1`` panels).
    normals : None or (nshell, 3) float64 ndarray
        Optional explicit unit normals per shell cell.  When ``None``,
        normals are computed from the cell's corner vertices.
    cell_indices : None or (nshell,) int64 ndarray
        Indices of the shell cells in the actor's source ``vtkUnstructuredGrid``.
        ``None`` means ``np.arange(len(thickness))`` (every cell in order).
    """
    thickness: np.ndarray
    offset: Optional[np.ndarray] = None
    normals: Optional[np.ndarray] = None
    cell_indices: Optional[np.ndarray] = None


def _normalize_shell_array(
    arr: np.ndarray,
    nshell: int,
    name: str,
) -> np.ndarray:
    """Validate and convert thickness/offset to 1-D ``(nshell,)`` or 2-D ``(nshell, k)``."""
    out = np.asarray(arr, dtype=np.float64)
    if out.ndim == 1:
        if out.shape[0] != nshell:
            raise ValueError(f'{name}.shape={out.shape}; expected ({nshell},)')
    elif out.ndim == 2:
        if out.shape[0] != nshell or out.shape[1] < 3:
            raise ValueError(f'{name}.shape={out.shape}; expected ({nshell}, >=3)')
    else:
        raise ValueError(f'{name}.ndim={out.ndim}; expected 1 or 2')
    return out


def _get_corner_values(arr: Optional[np.ndarray], idx: np.ndarray, ncorners: int) -> np.ndarray:
    """Return ``(len(idx), ncorners)`` float64 values for selected shell rows."""
    if arr is None:
        return np.zeros((len(idx), ncorners), dtype=np.float64)
    if arr.ndim == 1:
        return np.broadcast_to(arr[idx, np.newaxis], (len(idx), ncorners)).copy()
    return arr[idx, :ncorners].copy()


def _source_grid_and_actor(gui: MainWindow, name: str) -> tuple[vtkUnstructuredGrid, object]:
    """Return ``(source_ugrid, actor)`` for ``'main'`` or an alt grid name."""
    if name == 'main':
        if getattr(gui, 'grid', None) is None:
            raise ValueError("actor='main' has no loaded grid")
        actor = gui.geometry_actors.get('main', getattr(gui, 'geom_actor', None))
        if actor is None:
            raise ValueError("actor='main' not found in geometry_actors")
        return gui.grid, actor
    if name not in gui.alt_grids:
        raise ValueError(f'actor={name!r} not in alt_grids {list(gui.alt_grids)}')
    if name not in gui.geometry_actors:
        raise ValueError(f'actor={name!r} not in geometry_actors')
    return gui.alt_grids[name], gui.geometry_actors[name]


def extrude_shells_to_3d(
    ugrid: vtkUnstructuredGrid,
    data: ShellThicknessData,
    scale: float = 1.0,
    use_offset: bool = True,
) -> vtkUnstructuredGrid:
    """
    Build a new ``vtkUnstructuredGrid`` with 2D shell cells extruded into 3D
    solid elements (``VTK_HEXAHEDRON`` for quads, ``VTK_WEDGE`` for triangles).

    Non-shell cells (bars, solids, vertices) and shell cells with non-positive
    or non-finite thickness are preserved unchanged, keeping a strict 1-to-1
    cell-index correspondence with ``ugrid`` so all cell-data arrays (fringes
    and ``alt_grid_scalars``) map directly onto the 3D grid.

    Parameters
    ----------
    ugrid : vtkUnstructuredGrid
        Source grid containing 2D shell cells (and optionally other cell types).
    data : ShellThicknessData
        Registered thickness, optional offset, optional normals, and optional
        ``cell_indices``.
    scale : float; default=1.0
        Positive multiplier applied to ``data.thickness``.
    use_offset : bool; default=True
        If True and ``data.offset is not None``, shift each shell midplane by
        ``offset * normal`` before extruding ``±0.5 * scale * thickness``.

    Returns
    -------
    out : vtkUnstructuredGrid
        New grid with extruded 3D solid elements and copied cell/point data.
    """
    if scale <= 0.0:
        raise ValueError(f'scale={scale} must be > 0')

    ncells = ugrid.GetNumberOfCells()
    vtk_pts = ugrid.GetPoints()
    if ncells == 0 or vtk_pts is None or vtk_pts.GetNumberOfPoints() == 0:
        out = vtkUnstructuredGrid()
        out.ShallowCopy(ugrid)
        return out

    xyz = vtk_to_numpy(vtk_pts.GetData())
    pts_dtype = xyz.dtype if np.issubdtype(xyz.dtype, np.floating) else np.dtype(np.float32)
    xyz = xyz.astype(pts_dtype, copy=False)
    scale_val = pts_dtype.type(scale)
    half_val = pts_dtype.type(0.5)
    npoints_orig = xyz.shape[0]

    ct_arr = get_cell_types_array(ugrid)
    cell_types_in = vtk_to_numpy(ct_arr).astype(np.uint8, copy=False)
    vtk_cells = ugrid.GetCells()
    offsets_in = vtk_to_numpy(vtk_cells.GetOffsetsArray()).astype(np.int64, copy=False)
    conn_in = vtk_to_numpy(vtk_cells.GetConnectivityArray()).astype(np.int64, copy=False)

    # Map each cell id -> row index in data (-1 if not registered)
    nshell_data = data.thickness.shape[0]
    data_row = np.full(ncells, -1, dtype=np.int64)
    if data.cell_indices is None:
        nfill = min(ncells, nshell_data)
        data_row[:nfill] = np.arange(nfill, dtype=np.int64)
    else:
        valid_ci = (data.cell_indices >= 0) & (data.cell_indices < ncells)
        data_row[data.cell_indices[valid_ci]] = np.nonzero(valid_ci)[0]

    is_registered = data_row >= 0
    is_quad = is_registered & ((cell_types_in == VTK_QUAD) | (cell_types_in == VTK_QUADRATIC_QUAD))
    is_tri = is_registered & ((cell_types_in == VTK_TRIANGLE) | (cell_types_in == VTK_QUADRATIC_TRIANGLE))

    quad_cells = np.nonzero(is_quad)[0]
    tri_cells = np.nonzero(is_tri)[0]

    # Collect new extruded points and track their source point id (for point data)
    extra_xyz_list: list[np.ndarray] = []
    extra_src_pts_list: list[np.ndarray] = []
    next_pt = npoints_orig

    # Per-cell replacement descriptors: cell_id -> (new_type, new_conn_row)
    quad_new_conn: Optional[np.ndarray] = None
    quad_extrude_cells = np.zeros(0, dtype=np.int64)
    if quad_cells.size:
        q_rows = data_row[quad_cells]
        q_thick = _get_corner_values(data.thickness, q_rows, 4)
        valid_q = np.all(np.isfinite(q_thick), axis=1) & (np.max(q_thick, axis=1) > 0.0)
        if np.any(valid_q):
            quad_extrude_cells = quad_cells[valid_q]
            q_rows = q_rows[valid_q]
            q_thick = np.maximum(q_thick[valid_q].astype(pts_dtype, copy=False), pts_dtype.type(0.0)) * scale_val
            q_off = (
                _get_corner_values(data.offset, q_rows, 4).astype(pts_dtype, copy=False)
                if (use_offset and data.offset is not None)
                else np.zeros_like(q_thick)
            )
            q_off = np.where(np.isfinite(q_off), q_off, pts_dtype.type(0.0))

            # Extract first 4 corner point ids of each quad
            q_starts = offsets_in[quad_extrude_cells]
            q_pids = conn_in[q_starts[:, np.newaxis] + np.arange(4, dtype=np.int64)]
            p = xyz[q_pids]  # (nq, 4, 3)

            if data.normals is not None:
                normals = data.normals[q_rows].astype(pts_dtype, copy=False)
            else:
                # Diagonal cross product (p2 - p0) x (p3 - p1) is robust for
                # warped quads and matches right-hand rule for (p0, p1, p2, p3)
                normals = np.cross(p[:, 2, :] - p[:, 0, :], p[:, 3, :] - p[:, 1, :])
            n_norm = np.linalg.norm(normals, axis=1, keepdims=True)
            good_n = (n_norm[:, 0] > 0.0) & np.all(np.isfinite(normals), axis=1)
            if not np.all(good_n):
                quad_extrude_cells = quad_extrude_cells[good_n]
                q_thick = q_thick[good_n]
                q_off = q_off[good_n]
                q_pids = q_pids[good_n]
                p = p[good_n]
                normals = normals[good_n]
                n_norm = n_norm[good_n]

            if quad_extrude_cells.size:
                n_hat = normals / n_norm  # (nq, 3)
                half_t = half_val * q_thick
                p_bot = p + (q_off - half_t)[:, :, np.newaxis] * n_hat[:, np.newaxis, :]
                p_top = p + (q_off + half_t)[:, :, np.newaxis] * n_hat[:, np.newaxis, :]

                nq = quad_extrude_cells.size
                # VTK_HEXAHEDRON: bottom (0,1,2,3), top (4,5,6,7) along +n_hat
                pts_hex = np.concatenate([p_bot, p_top], axis=1).reshape(nq * 8, 3)
                src_hex = np.concatenate([q_pids, q_pids], axis=1).reshape(nq * 8)
                quad_new_conn = np.arange(next_pt, next_pt + nq * 8, dtype=np.int64).reshape(nq, 8)
                next_pt += nq * 8
                extra_xyz_list.append(pts_hex)
                extra_src_pts_list.append(src_hex)

    tri_new_conn: Optional[np.ndarray] = None
    tri_extrude_cells = np.zeros(0, dtype=np.int64)
    if tri_cells.size:
        t_rows = data_row[tri_cells]
        t_thick = _get_corner_values(data.thickness, t_rows, 3)
        valid_t = np.all(np.isfinite(t_thick), axis=1) & (np.max(t_thick, axis=1) > 0.0)
        if np.any(valid_t):
            tri_extrude_cells = tri_cells[valid_t]
            t_rows = t_rows[valid_t]
            t_thick = np.maximum(t_thick[valid_t].astype(pts_dtype, copy=False), pts_dtype.type(0.0)) * scale_val
            t_off = (
                _get_corner_values(data.offset, t_rows, 3).astype(pts_dtype, copy=False)
                if (use_offset and data.offset is not None)
                else np.zeros_like(t_thick)
            )
            t_off = np.where(np.isfinite(t_off), t_off, pts_dtype.type(0.0))

            t_starts = offsets_in[tri_extrude_cells]
            t_pids = conn_in[t_starts[:, np.newaxis] + np.arange(3, dtype=np.int64)]
            p = xyz[t_pids]  # (nt, 3, 3)

            if data.normals is not None:
                normals = data.normals[t_rows].astype(pts_dtype, copy=False)
            else:
                normals = np.cross(p[:, 1, :] - p[:, 0, :], p[:, 2, :] - p[:, 0, :])
            n_norm = np.linalg.norm(normals, axis=1, keepdims=True)
            good_n = (n_norm[:, 0] > 0.0) & np.all(np.isfinite(normals), axis=1)
            if not np.all(good_n):
                tri_extrude_cells = tri_extrude_cells[good_n]
                t_thick = t_thick[good_n]
                t_off = t_off[good_n]
                t_pids = t_pids[good_n]
                p = p[good_n]
                normals = normals[good_n]
                n_norm = n_norm[good_n]

            if tri_extrude_cells.size:
                n_hat = normals / n_norm  # (nt, 3)
                half_t = half_val * t_thick
                p_bot = p + (t_off - half_t)[:, :, np.newaxis] * n_hat[:, np.newaxis, :]
                p_top = p + (t_off + half_t)[:, :, np.newaxis] * n_hat[:, np.newaxis, :]

                nt = tri_extrude_cells.size
                # VTK_WEDGE positive-volume convention: face (0,1,2) normal points
                # outward (away from (3,4,5)), so top (0,1,2) then bottom (3,4,5)
                pts_wedge = np.concatenate([p_top, p_bot], axis=1).reshape(nt * 6, 3)
                src_wedge = np.concatenate([t_pids, t_pids], axis=1).reshape(nt * 6)
                tri_new_conn = np.arange(next_pt, next_pt + nt * 6, dtype=np.int64).reshape(nt, 6)
                next_pt += nt * 6
                extra_xyz_list.append(pts_wedge)
                extra_src_pts_list.append(src_wedge)

    if not extra_xyz_list:
        out = vtkUnstructuredGrid()
        out.ShallowCopy(ugrid)
        return out

    # Assemble output points
    all_xyz = np.vstack([xyz] + extra_xyz_list)
    all_src_pts = np.concatenate(
        [np.arange(npoints_orig, dtype=np.int64)] + extra_src_pts_list
    )

    # Assemble output cells preserving exact 1:1 cell order
    cell_types_out = cell_types_in.copy()
    lengths_out = np.diff(offsets_in).astype(np.int64, copy=True)

    if quad_extrude_cells.size:
        cell_types_out[quad_extrude_cells] = VTK_HEXAHEDRON
        lengths_out[quad_extrude_cells] = 8
    if tri_extrude_cells.size:
        cell_types_out[tri_extrude_cells] = VTK_WEDGE
        lengths_out[tri_extrude_cells] = 6

    offsets_out = np.empty(ncells + 1, dtype=np.int64)
    offsets_out[0] = 0
    np.cumsum(lengths_out, out=offsets_out[1:])
    conn_out = np.empty(int(offsets_out[-1]), dtype=np.int64)

    # Fill extruded cells in bulk
    replaced = np.zeros(ncells, dtype=bool)
    if quad_extrude_cells.size and quad_new_conn is not None:
        replaced[quad_extrude_cells] = True
        starts = offsets_out[quad_extrude_cells]
        conn_out[starts[:, np.newaxis] + np.arange(8, dtype=np.int64)] = quad_new_conn
    if tri_extrude_cells.size and tri_new_conn is not None:
        replaced[tri_extrude_cells] = True
        starts = offsets_out[tri_extrude_cells]
        conn_out[starts[:, np.newaxis] + np.arange(6, dtype=np.int64)] = tri_new_conn

    # Copy any untouched cells (bars, solids, zero-thickness shells)
    keep_cells = np.nonzero(~replaced)[0]
    if keep_cells.size:
        # Fast path when all kept cells share lengths or general loop over kept cells
        for cid in keep_cells:
            conn_out[offsets_out[cid]:offsets_out[cid + 1]] = (
                conn_in[offsets_in[cid]:offsets_in[cid + 1]]
            )

    out_points = vtkPoints()
    out_points.SetData(numpy_to_vtk(np.ascontiguousarray(all_xyz), deep=1))

    out_cells = create_vtk_cell_array(offsets_out, conn_out)

    out = vtkUnstructuredGrid()
    out.SetPoints(out_points)
    out.SetCells(numpy_to_vtk(cell_types_out, deep=1), out_cells)

    # Copy cell data 1:1 (exact same cell count and ordering)
    in_cd = ugrid.GetCellData()
    out_cd = out.GetCellData()
    out_cd.ShallowCopy(in_cd)

    # Map point data arrays onto extruded vertices via all_src_pts
    in_pd = ugrid.GetPointData()
    out_pd = out.GetPointData()
    active_pt_scalars = in_pd.GetScalars()
    active_pt_name = active_pt_scalars.GetName() if active_pt_scalars is not None else None
    for iarr in range(in_pd.GetNumberOfArrays()):
        arr = in_pd.GetArray(iarr)
        if arr is None:
            continue
        np_arr = vtk_to_numpy(arr)
        mapped = np_arr[all_src_pts]
        vtk_arr = numpy_to_vtk(mapped, deep=1)
        name_i = arr.GetName()
        if name_i:
            vtk_arr.SetName(name_i)
        out_pd.AddArray(vtk_arr)
        if active_pt_name is not None and name_i == active_pt_name:
            out_pd.SetActiveScalars(name_i)

    out.Modified()
    return out


def register_shell_thickness(
    gui: MainWindow,
    name: str,
    thickness: Optional[np.ndarray] = None,
    offset: Optional[np.ndarray] = None,
    normals: Optional[np.ndarray] = None,
    cell_indices: Optional[np.ndarray] = None,
    provider: Optional[Callable[[], Optional[ShellThicknessData]]] = None,
) -> Optional[ShellThicknessData]:
    """
    Register shell thickness and optional normal offset for an actor so it can
    be toggled to 3D solid elements from ``Edit Geometry Properties`` or via
    :func:`set_shell_thickness`.

    No 3D VTK geometry is built until the user toggles ``3D Shells`` on.
    Passing a ``provider`` callable makes even thickness/offset extraction
    lazy (zero cost at model load time until first toggled on).

    Parameters
    ----------
    gui : MainWindow
        The pyNastranGUI instance.
    name : str
        Actor name (``'main'`` or any alt grid name such as ``'caero_boxes'``).
    thickness : (nshell,) or (nshell, max_corners) array_like or None
        Total shell thickness per shell cell or per corner.  May be ``None``
        when ``provider`` is given.
    offset : None, (nshell,) or (nshell, max_corners) array_like; default=None
        Optional normal offset (e.g., ``ZOFFS``).  Pass ``None`` for symmetric
        shells with no offset (e.g., ``caero_boxes``).
    normals : None or (nshell, 3) array_like; default=None
        Optional explicit unit normals per shell cell.
    cell_indices : None or (nshell,) int array_like; default=None
        Cell indices in the actor's grid corresponding to each row of
        ``thickness``; ``None`` means ``0..nshell-1``.
    provider : callable() -> ShellThicknessData | None; default=None
        Optional lazy factory invoked on first toggle-on and then cached.
    """
    if provider is not None:
        gui.shell_thickness_data[name] = provider
        if name in gui.geometry_properties:
            gui.geometry_properties[name].has_shell_thickness = True
        return None

    if thickness is None:
        raise ValueError('either thickness or provider must be given')

    thickness_arr = np.asarray(thickness, dtype=np.float64)
    if thickness_arr.ndim not in (1, 2):
        raise ValueError(f'thickness.ndim={thickness_arr.ndim}; expected 1 or 2')
    nshell = thickness_arr.shape[0]
    thickness_arr = _normalize_shell_array(thickness_arr, nshell, 'thickness')

    offset_arr = (
        _normalize_shell_array(offset, nshell, 'offset')
        if offset is not None else None
    )
    normals_arr: Optional[np.ndarray] = None
    if normals is not None:
        normals_arr = np.asarray(normals, dtype=np.float64)
        if normals_arr.shape != (nshell, 3):
            raise ValueError(f'normals.shape={normals_arr.shape}; expected ({nshell}, 3)')
    cell_idx_arr: Optional[np.ndarray] = None
    if cell_indices is not None:
        cell_idx_arr = np.asarray(cell_indices, dtype=np.int64).ravel()
        if cell_idx_arr.shape != (nshell,):
            raise ValueError(f'cell_indices.shape={cell_idx_arr.shape}; expected ({nshell},)')

    data = ShellThicknessData(
        thickness=thickness_arr,
        offset=offset_arr,
        normals=normals_arr,
        cell_indices=cell_idx_arr,
    )
    gui.shell_thickness_data[name] = data
    if name in gui.geometry_properties:
        gui.geometry_properties[name].has_shell_thickness = True

    # If the actor is already toggled on, rebuild the 3D grid immediately
    if (name in gui.geometry_properties
            and gui.geometry_properties[name].show_shell_thickness
            and gui.geometry_properties[name].shell_scale > 0.0):
        set_shell_thickness(
            gui, name, show=True,
            scale=gui.geometry_properties[name].shell_scale,
            render=False,
        )
    return data


def set_shell_thickness(
    gui: MainWindow,
    name: str,
    show: bool = True,
    scale: Optional[float] = None,
    use_offset: bool = True,
    render: bool = True,
) -> Optional[vtkUnstructuredGrid]:
    """
    Toggle 3D shell extrusion on or off for a registered actor.

    Parameters
    ----------
    gui : MainWindow
        The pyNastranGUI instance.
    name : str
        Registered actor name (``'main'`` or an alt grid name).
    show : bool; default=True
        True to extrude shells into 3D solid elements; False to restore the
        original 2D shell grid.
    scale : float or None; default=None
        Thickness scale factor (> 0).  ``None`` keeps the actor's current
        ``AltGeometry.shell_scale`` (or ``1.0`` if <= 0).
    use_offset : bool; default=True
        Apply registered midplane offset when extruding.
    render : bool; default=True
        Render the VTK window afterwards.

    Returns
    -------
    ugrid_3d : vtkUnstructuredGrid or None
        The active 3D extruded grid when ``show=True``, or ``None`` when
        restored to 2D.
    """
    source_grid, actor = _source_grid_and_actor(gui, name)
    mapper = actor.GetMapper()
    geom_prop = gui.geometry_properties.get(name)

    if not show:
        gui.shell_thickness_grids.pop(name, None)
        mapper.SetInputData(source_grid)
        if geom_prop is not None:
            geom_prop.show_shell_thickness = False
        actor.Modified()
        if render and hasattr(gui, 'Render'):
            gui.Render()
        return None

    data = gui.shell_thickness_data.get(name)
    if callable(data):
        data = data()
        if data is None:
            gui.shell_thickness_data.pop(name, None)
            if geom_prop is not None:
                geom_prop.show_shell_thickness = False
            return None
        gui.shell_thickness_data[name] = data
    if data is None:
        raise ValueError(f'actor={name!r} has no registered shell thickness data')

    if scale is None:
        scale = geom_prop.shell_scale if (geom_prop is not None and geom_prop.shell_scale > 0.0) else 1.0
    scale = float(scale)
    if scale <= 0.0:
        raise ValueError(f'scale={scale} must be > 0')

    ugrid_3d = extrude_shells_to_3d(source_grid, data, scale=scale, use_offset=use_offset)
    gui.shell_thickness_grids[name] = ugrid_3d
    mapper.SetInputData(ugrid_3d)
    if geom_prop is not None:
        geom_prop.show_shell_thickness = True
        geom_prop.shell_scale = scale
    actor.Modified()
    if render and hasattr(gui, 'Render'):
        gui.Render()
    return ugrid_3d
