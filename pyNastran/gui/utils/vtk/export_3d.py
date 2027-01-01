"""
Standalone 3D export for the pyNastran GUI.

Exports the currently visible, deformed, clipped surface mesh (with active
fringe colors and legend) to:
 - ``.html`` : 100% self-contained offline interactive WebGL viewer
 - ``.glb``  : binary glTF 2.0
 - ``.gltf`` : embedded glTF 2.0 JSON
 - ``.vtp``  : VTK XML PolyData (visible surface with active scalars)
 - ``.vtu``  : VTK XML UnstructuredGrid (visible clipped mesh with active scalars)

defines:
 - VisibleSurface
 - extract_visible_surface(gui)
 - export_3d(gui, filename, title=None, include_edges=True,
             include_legend=True, background=None)
"""
from __future__ import annotations

import base64
from dataclasses import dataclass, field
import html
import json
import os
import struct
from typing import Any, Optional, TYPE_CHECKING

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkCommonCore import (
    VTK_COLOR_MODE_MAP_SCALARS,
    vtkDoubleArray,
    vtkPoints,
)
from vtkmodules.vtkCommonDataModel import (
    vtkDataSet,
    vtkPlanes,
    vtkPolyData,
    vtkUnstructuredGrid,
)
from vtkmodules.vtkFiltersCore import (
    vtkAppendFilter,
    vtkAppendPolyData,
    vtkTriangleFilter,
)
from vtkmodules.vtkFiltersGeneral import vtkTableBasedClipDataSet
from vtkmodules.vtkFiltersGeometry import vtkDataSetSurfaceFilter
from vtkmodules.vtkIOXML import (
    vtkXMLPolyDataWriter,
    vtkXMLUnstructuredGridWriter,
)

from pyNastran.gui.menus.clipping.clip_utils import _vtk_planes
from pyNastran.utils import PathLike

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow


SUPPORTED_3D_EXTENSIONS = ('.html', '.glb', '.gltf', '.vtp', '.vtu')

# VTK scalar mode constants (vtkMapper)
_VTK_SCALAR_MODE_DEFAULT = 0
_VTK_SCALAR_MODE_USE_POINT_DATA = 1
_VTK_SCALAR_MODE_USE_CELL_DATA = 2


@dataclass
class VisibleSurface:
    """Extracted visible, deformed, clipped surface mesh and metadata."""
    # Triangle surface mesh
    positions: np.ndarray  # (N, 3) float32
    normals: np.ndarray    # (N, 3) float32
    colors: np.ndarray     # (N, 4) uint8 RGBA [0..255]
    indices: np.ndarray    # (M,) uint32 (M = 3 * n_triangles)

    # 1D elements (CBAR/CBEAM/CROD/etc.), if any
    line_positions: np.ndarray  # (2*K, 3) float32
    line_colors: np.ndarray     # (2*K, 4) uint8 RGBA

    # Surface element outline edges (from pre-triangulated surface polygons)
    edge_positions: np.ndarray  # (2*E, 3) float32

    # Optional per-vertex raw scalar values for live client-side legend editing (NaN if solid/non-fringe)
    scalars: np.ndarray = field(default_factory=lambda: np.zeros((0,), dtype=np.float32))
    line_scalars: np.ndarray = field(default_factory=lambda: np.zeros((0,), dtype=np.float32))

    # Metadata for viewers
    legend: dict[str, Any] = field(default_factory=dict)
    camera: dict[str, Any] = field(default_factory=dict)
    background: tuple[float, float, float] = (0.12, 0.14, 0.18)
    model_name: str = ''

    # Clipped VTK datasets for .vtu / .vtp export
    vtk_datasets: list[vtkDataSet] = field(default_factory=list)
    vtk_surfaces: list[vtkPolyData] = field(default_factory=list)

    @property
    def n_triangles(self) -> int:
        return int(len(self.indices) // 3)

    @property
    def n_lines(self) -> int:
        return int(len(self.line_positions) // 2)

    @property
    def n_edges(self) -> int:
        return int(len(self.edge_positions) // 2)

    @property
    def has_transparency(self) -> bool:
        if len(self.colors) > 0 and np.any(self.colors[:, 3] < 255):
            return True
        if len(self.line_colors) > 0 and np.any(self.line_colors[:, 3] < 255):
            return True
        return False


# ---------------------------------------------------------------------------
# Clipping helpers
# ---------------------------------------------------------------------------
def _planes_from_mapper(mapper: Any) -> Optional[vtkPlanes]:
    """Builds a vtkPlanes (outward normals for InsideOutOn) from a mapper's GPU clip planes."""
    nplanes = mapper.GetNumberOfClippingPlanes()
    if nplanes <= 0:
        return None
    plane_col = mapper.GetClippingPlanes()
    if plane_col is None:
        return None
    points = vtkPoints()
    normals = vtkDoubleArray()
    normals.SetNumberOfComponents(3)
    plane_col.InitTraversal()
    for _ in range(nplanes):
        plane = plane_col.GetNextItem()
        if plane is None:
            break
        origin = plane.GetOrigin()
        normal = plane.GetNormal()
        points.InsertNextPoint(*origin)
        normals.InsertNextTuple3(-normal[0], -normal[1], -normal[2])
    if points.GetNumberOfPoints() == 0:
        return None
    planes = vtkPlanes()
    planes.SetPoints(points)
    planes.SetNormals(normals)
    return planes


def _clip_dataset_if_needed(dataset: vtkDataSet,
                            mapper: Any,
                            gui: MainWindow) -> vtkDataSet:
    """
    Applies CPU clipping with vtkTableBasedClipDataSet when the mapper is
    currently GPU-clipped.
    """
    clipping_obj = getattr(gui, 'clipping_obj', None)
    needs_gpu_clip = False
    planes: Optional[vtkPlanes] = None

    if (clipping_obj is not None and
            clipping_obj.is_clipped and
            clipping_obj.mode == 'cut' and
            not clipping_obj.is_cpu_cut):
        active_clips = clipping_obj.active_clips
        if active_clips:
            planes = _vtk_planes(active_clips)
            needs_gpu_clip = True

    if not needs_gpu_clip and mapper.GetNumberOfClippingPlanes() > 0:
        planes = _planes_from_mapper(mapper)
        needs_gpu_clip = planes is not None

    if not needs_gpu_clip or planes is None:
        return dataset

    clip_filter = vtkTableBasedClipDataSet()
    clip_filter.SetInputData(dataset)
    clip_filter.SetClipFunction(planes)
    clip_filter.InsideOutOn()
    clip_filter.Update()
    return clip_filter.GetOutput()


# ---------------------------------------------------------------------------
# Color & normal helpers
# ---------------------------------------------------------------------------
def _get_active_scalars(poly: vtkPolyData, mapper: Any) -> tuple[Any, Optional[str]]:
    """
    Returns ``(vtk_scalars, location)`` where location is ``'node'`` or
    ``'centroid'``, or ``(None, None)`` if no active scalars are present.
    """
    scalar_mode = mapper.GetScalarMode()
    point_scalars = poly.GetPointData().GetScalars()
    cell_scalars = poly.GetCellData().GetScalars()

    if scalar_mode == _VTK_SCALAR_MODE_USE_CELL_DATA:
        if cell_scalars is not None:
            return cell_scalars, 'centroid'
        return None, None
    if scalar_mode == _VTK_SCALAR_MODE_USE_POINT_DATA:
        if point_scalars is not None:
            return point_scalars, 'node'
        return None, None

    # Default mode: point scalars take precedence over cell scalars in VTK
    if point_scalars is not None:
        return point_scalars, 'node'
    if cell_scalars is not None:
        return cell_scalars, 'centroid'
    return None, None


def _map_scalars_to_rgba(vtk_scalars: Any,
                         lut: Any,
                         opacity: float=1.0) -> np.ndarray:
    """Maps a VTK scalar array through a lookup table to (N, 4) uint8 RGBA."""
    vtk_rgba = lut.MapScalars(vtk_scalars, VTK_COLOR_MODE_MAP_SCALARS, 0)
    rgba = np.array(vtk_to_numpy(vtk_rgba), dtype=np.uint8, copy=True)
    if rgba.ndim == 1:
        rgba = rgba.reshape(-1, 4)
    if opacity < 1.0:
        alpha = np.round(rgba[:, 3].astype(np.float32) * float(opacity))
        rgba[:, 3] = np.clip(alpha, 0, 255).astype(np.uint8)
    return rgba


def _solid_rgba(actor: Any) -> np.ndarray:
    """Returns (4,) uint8 RGBA from a VTK actor's diffuse color and opacity."""
    prop = actor.GetProperty()
    r, g, b = prop.GetDiffuseColor()
    opacity = prop.GetOpacity()
    return np.array([
        int(round(np.clip(r, 0.0, 1.0) * 255.0)),
        int(round(np.clip(g, 0.0, 1.0) * 255.0)),
        int(round(np.clip(b, 0.0, 1.0) * 255.0)),
        int(round(np.clip(opacity, 0.0, 1.0) * 255.0)),
    ], dtype=np.uint8)


def _compute_smooth_normals(positions: np.ndarray,
                            tri_indices: np.ndarray) -> np.ndarray:
    """Computes area-weighted smooth vertex normals for indexed triangles."""
    normals = np.zeros_like(positions, dtype=np.float32)
    if len(tri_indices) == 0:
        return normals
    v0 = positions[tri_indices[:, 0]]
    v1 = positions[tri_indices[:, 1]]
    v2 = positions[tri_indices[:, 2]]
    face_n = np.cross(v1 - v0, v2 - v0)
    np.add.at(normals, tri_indices[:, 0], face_n)
    np.add.at(normals, tri_indices[:, 1], face_n)
    np.add.at(normals, tri_indices[:, 2], face_n)
    lengths = np.linalg.norm(normals, axis=1, keepdims=True)
    valid = lengths > 1e-12
    normals = np.where(valid, normals / np.where(valid, lengths, 1.0),
                       np.array([0.0, 0.0, 1.0], dtype=np.float32))
    return normals.astype(np.float32)


def _compute_flat_normals(tri_pts: np.ndarray) -> np.ndarray:
    """
    Computes per-triangle flat normals for expanded triangle vertices.

    Parameters
    ----------
    tri_pts : (n_tri, 3, 3) float32
        Triangle vertex coordinates.

    Returns
    -------
    normals : (3 * n_tri, 3) float32
    """
    if len(tri_pts) == 0:
        return np.zeros((0, 3), dtype=np.float32)
    face_n = np.cross(tri_pts[:, 1] - tri_pts[:, 0],
                      tri_pts[:, 2] - tri_pts[:, 0])
    lengths = np.linalg.norm(face_n, axis=1, keepdims=True)
    valid = lengths > 1e-12
    unit_n = np.where(valid, face_n / np.where(valid, lengths, 1.0),
                      np.array([0.0, 0.0, 1.0], dtype=np.float32))
    return np.repeat(unit_n.astype(np.float32), 3, axis=0)


def _extract_poly_edges(surface_poly: vtkPolyData,
                        visible_poly_mask: Optional[np.ndarray]=None,
                        point_alpha: Optional[np.ndarray]=None) -> np.ndarray:
    """
    Extracts unique element outline edges from pre-triangulated surface polygons.

    Returns (2 * n_edges, 3) float32 edge segment endpoints.
    """
    polys = surface_poly.GetPolys()
    pts_obj = surface_poly.GetPoints()
    if polys is None or pts_obj is None or polys.GetNumberOfCells() == 0:
        return np.zeros((0, 3), dtype=np.float32)

    pts = vtk_to_numpy(pts_obj.GetData()).astype(np.float32, copy=False)
    offsets = vtk_to_numpy(polys.GetOffsetsArray())
    conn = vtk_to_numpy(polys.GetConnectivityArray())
    n_polys = len(offsets) - 1
    if n_polys <= 0:
        return np.zeros((0, 3), dtype=np.float32)

    edge_pairs: list[tuple[int, int]] = []
    seen: set[tuple[int, int]] = set()
    for i in range(n_polys):
        if visible_poly_mask is not None and not visible_poly_mask[i]:
            continue
        start = int(offsets[i])
        end = int(offsets[i + 1])
        k = end - start
        if k < 2:
            continue
        cell_pts = conn[start:end]
        if point_alpha is not None and np.all(point_alpha[cell_pts] == 0):
            continue
        for j in range(k):
            a = int(cell_pts[j])
            b = int(cell_pts[(j + 1) % k])
            key = (a, b) if a < b else (b, a)
            if key not in seen:
                seen.add(key)
                edge_pairs.append(key)

    if not edge_pairs:
        return np.zeros((0, 3), dtype=np.float32)
    pair_arr = np.asarray(edge_pairs, dtype=np.int64)
    return pts[pair_arr.ravel()].astype(np.float32, copy=True)


def _extract_actor_geometry(
        dataset: vtkDataSet,
        actor: Any,
        mapper: Any,
        gui: MainWindow,
        use_fringe: bool,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray,
           np.ndarray, np.ndarray, np.ndarray, vtkPolyData,
           np.ndarray, np.ndarray]:
    """
    Extracts triangles, normals, RGBA colors, 1D lines, element outline
    edges, and raw per-vertex scalar values from a single clipped VTK dataset + actor.
    """
    empty_pos = np.zeros((0, 3), dtype=np.float32)
    empty_col = np.zeros((0, 4), dtype=np.uint8)
    empty_idx = np.zeros((0,), dtype=np.uint32)
    empty_sca = np.zeros((0,), dtype=np.float32)

    if dataset is None or dataset.GetNumberOfPoints() == 0 or dataset.GetNumberOfCells() == 0:
        return (empty_pos, empty_pos, empty_col, empty_idx,
                empty_pos, empty_col, empty_pos, vtkPolyData(),
                empty_sca, empty_sca)

    # 1. Extract surface
    surface_filter = vtkDataSetSurfaceFilter()
    surface_filter.SetInputData(dataset)
    surface_filter.Update()
    surface_poly = surface_filter.GetOutput()

    # 2. Triangulate polygons while preserving 1D lines
    tri_filter = vtkTriangleFilter()
    tri_filter.SetInputData(surface_poly)
    tri_filter.PassLinesOn()
    tri_filter.PassVertsOff()
    tri_filter.Update()
    tri_poly = tri_filter.GetOutput()

    pts_obj = tri_poly.GetPoints()
    if pts_obj is None or tri_poly.GetNumberOfPoints() == 0:
        return (empty_pos, empty_pos, empty_col, empty_idx,
                empty_pos, empty_col, empty_pos, surface_poly,
                empty_sca, empty_sca)

    raw_pts = vtk_to_numpy(pts_obj.GetData()).astype(np.float32, copy=False)
    opacity = float(actor.GetProperty().GetOpacity())

    # 3. Determine active fringe scalars and LUT
    vtk_scalars = None
    scalar_loc: Optional[str] = None
    lut = None
    if use_fringe:
        vtk_scalars, scalar_loc = _get_active_scalars(tri_poly, mapper)
        if vtk_scalars is not None:
            scalar_bar = getattr(gui, 'scalar_bar', None)
            if scalar_bar is not None:
                lut = scalar_bar.model_lookup_table
            else:
                lut = mapper.GetLookupTable()

    solid_color = _solid_rgba(actor)

    # Cell ID offset in tri_poly: verts (0) -> lines -> polys
    n_verts = tri_poly.GetNumberOfVerts()
    n_lines = tri_poly.GetNumberOfLines()
    n_polys = tri_poly.GetNumberOfPolys()
    poly_cell_offset = n_verts + n_lines

    # 4. Compute colors and raw scalars for triangles and lines
    positions = empty_pos
    normals = empty_pos
    colors = empty_col
    indices = empty_idx
    scalars = empty_sca
    line_positions = empty_pos
    line_colors = empty_col
    line_scalars = empty_sca

    cell_rgba_all: Optional[np.ndarray] = None
    point_rgba_all: Optional[np.ndarray] = None
    cell_vals_all: Optional[np.ndarray] = None
    point_vals_all: Optional[np.ndarray] = None
    if vtk_scalars is not None and lut is not None:
        mapped = _map_scalars_to_rgba(vtk_scalars, lut, opacity=opacity)
        raw_vals = np.asarray(vtk_to_numpy(vtk_scalars), dtype=np.float32)
        if raw_vals.ndim > 1:
            raw_vals = raw_vals[:, 0]
        if scalar_loc == 'centroid':
            cell_rgba_all = mapped
            cell_vals_all = raw_vals
        else:
            point_rgba_all = mapped
            point_vals_all = raw_vals

    # --- Triangles ---
    if n_polys > 0:
        polys = tri_poly.GetPolys()
        conn = vtk_to_numpy(polys.GetConnectivityArray())
        offsets = vtk_to_numpy(polys.GetOffsetsArray())
        # vtkTriangleFilter outputs 3-vertex triangles
        if len(conn) == 3 * n_polys:
            tri_idx = conn.reshape(n_polys, 3).astype(np.int64, copy=False)
        else:
            # Fallback if any non-triangle slipped through
            tri_list = []
            for i in range(n_polys):
                s, e = int(offsets[i]), int(offsets[i + 1])
                if e - s == 3:
                    tri_list.append(conn[s:e])
            tri_idx = np.asarray(tri_list, dtype=np.int64) if tri_list else np.zeros((0, 3), dtype=np.int64)

        if len(tri_idx) > 0:
            if cell_rgba_all is not None:
                # Per-cell flat colors: split vertices per triangle
                poly_rgba = cell_rgba_all[poly_cell_offset:poly_cell_offset + len(tri_idx)]
                poly_vals = (cell_vals_all[poly_cell_offset:poly_cell_offset + len(tri_idx)]
                             if cell_vals_all is not None else None)
                keep = poly_rgba[:, 3] > 0
                tri_idx = tri_idx[keep]
                poly_rgba = poly_rgba[keep]
                if poly_vals is not None:
                    poly_vals = poly_vals[keep]
                if len(tri_idx) > 0:
                    tri_pts = raw_pts[tri_idx]  # (ntri, 3, 3)
                    positions = tri_pts.reshape(-1, 3).astype(np.float32, copy=True)
                    normals = _compute_flat_normals(tri_pts)
                    colors = np.repeat(poly_rgba, 3, axis=0)
                    scalars = (np.repeat(poly_vals, 3).astype(np.float32, copy=False)
                               if poly_vals is not None else np.full(len(positions), np.nan, dtype=np.float32))
                    indices = np.arange(len(positions), dtype=np.uint32)
            elif point_rgba_all is not None:
                # Nodal scalars: keep indexed vertices, drop all-alpha-0 triangles
                tri_alphas = point_rgba_all[tri_idx, 3]
                keep = np.any(tri_alphas > 0, axis=1)
                tri_idx = tri_idx[keep]
                if len(tri_idx) > 0:
                    used_verts, inv = np.unique(tri_idx.ravel(), return_inverse=True)
                    compact_tri = inv.reshape(-1, 3)
                    positions = raw_pts[used_verts].astype(np.float32, copy=True)
                    normals = _compute_smooth_normals(positions, compact_tri)
                    colors = point_rgba_all[used_verts].astype(np.uint8, copy=True)
                    scalars = (point_vals_all[used_verts].astype(np.float32, copy=True)
                               if point_vals_all is not None else np.full(len(positions), np.nan, dtype=np.float32))
                    indices = compact_tri.ravel().astype(np.uint32)
            else:
                # Solid actor color
                if solid_color[3] > 0:
                    used_verts, inv = np.unique(tri_idx.ravel(), return_inverse=True)
                    compact_tri = inv.reshape(-1, 3)
                    positions = raw_pts[used_verts].astype(np.float32, copy=True)
                    normals = _compute_smooth_normals(positions, compact_tri)
                    colors = np.broadcast_to(solid_color, (len(positions), 4)).copy()
                    scalars = np.full(len(positions), np.nan, dtype=np.float32)
                    indices = compact_tri.ravel().astype(np.uint32)

    # --- 1D Line elements (CBAR / CBEAM / CROD / etc.) ---
    if n_lines > 0:
        lines = tri_poly.GetLines()
        l_offsets = vtk_to_numpy(lines.GetOffsetsArray())
        l_conn = vtk_to_numpy(lines.GetConnectivityArray())
        seg_pts_list: list[np.ndarray] = []
        seg_col_list: list[np.ndarray] = []
        seg_val_list: list[float] = []
        for i in range(n_lines):
            s, e = int(l_offsets[i]), int(l_offsets[i + 1])
            if e - s < 2:
                continue
            c_idx = l_conn[s:e]
            cell_id = n_verts + i
            if cell_rgba_all is not None:
                c_rgba = cell_rgba_all[cell_id]
                if c_rgba[3] == 0:
                    continue
                c_val = float(cell_vals_all[cell_id]) if cell_vals_all is not None else float('nan')
                for j in range(len(c_idx) - 1):
                    seg_pts_list.append(raw_pts[c_idx[j]])
                    seg_pts_list.append(raw_pts[c_idx[j + 1]])
                    seg_col_list.append(c_rgba)
                    seg_col_list.append(c_rgba)
                    seg_val_list.append(c_val)
                    seg_val_list.append(c_val)
            elif point_rgba_all is not None:
                for j in range(len(c_idx) - 1):
                    a, b = int(c_idx[j]), int(c_idx[j + 1])
                    if point_rgba_all[a, 3] == 0 and point_rgba_all[b, 3] == 0:
                        continue
                    seg_pts_list.append(raw_pts[a])
                    seg_pts_list.append(raw_pts[b])
                    seg_col_list.append(point_rgba_all[a])
                    seg_col_list.append(point_rgba_all[b])
                    seg_val_list.append(float(point_vals_all[a]) if point_vals_all is not None else float('nan'))
                    seg_val_list.append(float(point_vals_all[b]) if point_vals_all is not None else float('nan'))
            else:
                if solid_color[3] == 0:
                    continue
                for j in range(len(c_idx) - 1):
                    seg_pts_list.append(raw_pts[c_idx[j]])
                    seg_pts_list.append(raw_pts[c_idx[j + 1]])
                    seg_col_list.append(solid_color)
                    seg_col_list.append(solid_color)
                    seg_val_list.append(float('nan'))
                    seg_val_list.append(float('nan'))
        if seg_pts_list:
            line_positions = np.asarray(seg_pts_list, dtype=np.float32)
            line_colors = np.asarray(seg_col_list, dtype=np.uint8)
            line_scalars = np.asarray(seg_val_list, dtype=np.float32)

    # --- Surface outline edges (from pre-triangulated surface_poly) ---
    visible_poly_mask: Optional[np.ndarray] = None
    surf_point_alpha: Optional[np.ndarray] = None
    if use_fringe and lut is not None:
        surf_scalars, surf_loc = _get_active_scalars(surface_poly, mapper)
        if surf_scalars is not None:
            surf_rgba = _map_scalars_to_rgba(surf_scalars, lut, opacity=opacity)
            if surf_loc == 'centroid':
                surf_offset = surface_poly.GetNumberOfVerts() + surface_poly.GetNumberOfLines()
                n_surf_polys = surface_poly.GetNumberOfPolys()
                visible_poly_mask = surf_rgba[surf_offset:surf_offset + n_surf_polys, 3] > 0
            else:
                surf_point_alpha = surf_rgba[:, 3]
    elif solid_color[3] == 0:
        visible_poly_mask = np.zeros(surface_poly.GetNumberOfPolys(), dtype=bool)

    edge_positions = _extract_poly_edges(
        surface_poly,
        visible_poly_mask=visible_poly_mask,
        point_alpha=surf_point_alpha,
    )

    return (positions, normals, colors, indices,
            line_positions, line_colors, edge_positions, surface_poly,
            scalars, line_scalars)


# ---------------------------------------------------------------------------
# Legend & camera metadata extraction
# ---------------------------------------------------------------------------
def _rgb_to_hex(rgb: tuple[float, float, float]) -> str:
    r = int(round(np.clip(rgb[0], 0.0, 1.0) * 255.0))
    g = int(round(np.clip(rgb[1], 0.0, 1.0) * 255.0))
    b = int(round(np.clip(rgb[2], 0.0, 1.0) * 255.0))
    return f'#{r:02x}{g:02x}{b:02x}'


def _format_tick(value: float, data_format: str) -> str:
    fmt = data_format or '%g'
    try:
        if 'i' in fmt or 'd' in fmt:
            return fmt % int(round(value))
        return fmt % value
    except (TypeError, ValueError):
        return f'{value:g}'


def _extract_legend_metadata(gui: MainWindow) -> dict[str, Any]:
    """Extracts legend metadata and CSS color stops from gui.scalar_bar."""
    scalar_bar = getattr(gui, 'scalar_bar', None)
    icase_fringe = getattr(gui, 'icase_fringe', None)
    if scalar_bar is None or icase_fringe is None or not scalar_bar.is_shown:
        return {'shown': False}

    cf = scalar_bar.color_function
    title_raw = scalar_bar.scalar_bar.GetTitle() or ''
    title = title_raw.strip() or str(getattr(gui, 'title', '') or '')
    min_val = float(scalar_bar.min_value)
    max_val = float(scalar_bar.max_value)
    data_format = str(scalar_bar.data_format or '%g')
    nlabels = max(2, int(scalar_bar.nlabels or 11))
    is_discrete = bool(scalar_bar.is_discrete)
    ncolors = max(1, int(scalar_bar.color_function_ncolors or 11))
    is_indexed = bool(cf.GetIndexedLookup())

    legend: dict[str, Any] = {
        'shown': True,
        'title': title,
        'min_value': min_val,
        'max_value': max_val,
        'data_format': data_format,
        'nlabels': nlabels,
        'is_discrete': is_discrete,
        'ncolors': ncolors,
        'is_indexed': is_indexed,
        'above_range_color': None,
        'below_range_color': None,
        'stops': [],
        'ticks': [],
        'categories': [],
    }

    if is_indexed:
        annotations = cf.GetAnnotations()
        n_ann = annotations.GetNumberOfTuples() if annotations is not None else 0
        cats = []
        for i in range(n_ann):
            label = str(annotations.GetValue(i))
            rgb = cf.GetColor(float(i))
            cats.append({'label': label, 'color': _rgb_to_hex(rgb)})
        legend['categories'] = cats
        return legend

    # Numeric legend: sample gradient stops (from min_val at bottom to max_val at top)
    if is_discrete:
        bands = []
        span = max_val - min_val
        for i in range(ncolors):
            t0 = i / ncolors
            t1 = (i + 1) / ncolors
            tm = 0.5 * (t0 + t1)
            v = min_val + tm * span
            hex_col = _rgb_to_hex(cf.GetColor(v))
            bands.append({'p0': round(t0 * 100.0, 3), 'p1': round(t1 * 100.0, 3), 'color': hex_col})
        legend['stops'] = bands
    else:
        nsamp = 64
        stops = []
        span = max_val - min_val
        for i in range(nsamp):
            t = i / (nsamp - 1)
            v = min_val + t * span
            hex_col = _rgb_to_hex(cf.GetColor(v))
            stops.append({'p': round(t * 100.0, 3), 'color': hex_col})
        legend['stops'] = stops

    # Tick labels (top = max_val down to bottom = min_val)
    tick_vals = np.linspace(max_val, min_val, nlabels)
    legend['ticks'] = [_format_tick(float(v), data_format) for v in tick_vals]

    if cf.GetUseAboveRangeColor():
        legend['above_range_color'] = _rgb_to_hex(cf.GetAboveRangeColor())
    if cf.GetUseBelowRangeColor():
        legend['below_range_color'] = _rgb_to_hex(cf.GetBelowRangeColor())

    return legend


def _extract_camera_metadata(gui: MainWindow) -> dict[str, Any]:
    """Extracts the active VTK camera orientation and projection settings."""
    rend = getattr(gui, 'rend', None)
    if rend is None:
        return {}
    cam = rend.GetActiveCamera()
    if cam is None:
        return {}
    return {
        'position': [float(v) for v in cam.GetPosition()],
        'focal_point': [float(v) for v in cam.GetFocalPoint()],
        'view_up': [float(v) for v in cam.GetViewUp()],
        'view_angle': float(cam.GetViewAngle()),
        'parallel_projection': bool(cam.GetParallelProjection()),
        'parallel_scale': float(cam.GetParallelScale()),
    }


# ---------------------------------------------------------------------------
# Public extraction API
# ---------------------------------------------------------------------------
def extract_visible_surface(gui: MainWindow) -> VisibleSurface:
    """
    Extracts the currently visible, deformed, clipped surface mesh from ``gui``.

    Parameters
    ----------
    gui : MainWindow
        A pyNastran GUI instance (interactive or headless) with a loaded model.

    Returns
    -------
    surface : VisibleSurface
        Triangulated surface positions, normals, RGBA colors, indices,
        1D lines, outline edges, legend/camera metadata, and clipped VTK datasets.
    """
    pos_parts: list[np.ndarray] = []
    nrm_parts: list[np.ndarray] = []
    col_parts: list[np.ndarray] = []
    idx_parts: list[np.ndarray] = []
    sca_parts: list[np.ndarray] = []
    line_pos_parts: list[np.ndarray] = []
    line_col_parts: list[np.ndarray] = []
    line_sca_parts: list[np.ndarray] = []
    edge_pos_parts: list[np.ndarray] = []
    vtk_datasets: list[vtkDataSet] = []
    vtk_surfaces: list[vtkPolyData] = []
    vert_offset = 0

    icase_fringe = getattr(gui, 'icase_fringe', None)

    def _collect_actor(actor: Any, mapper: Any, use_fringe: bool) -> None:
        nonlocal vert_offset
        if actor is None or mapper is None:
            return
        if not actor.GetVisibility():
            return
        mapper.Update()
        dataset = mapper.GetInput()
        if dataset is None or dataset.GetNumberOfPoints() == 0 or dataset.GetNumberOfCells() == 0:
            return
        clipped = _clip_dataset_if_needed(dataset, mapper, gui)
        if clipped is None or clipped.GetNumberOfPoints() == 0 or clipped.GetNumberOfCells() == 0:
            return
        vtk_datasets.append(clipped)

        (pos, nrm, col, idx,
         lpos, lcol, epos, surf_poly,
         sca, lsca) = _extract_actor_geometry(
            clipped, actor, mapper, gui, use_fringe=use_fringe)
        if surf_poly.GetNumberOfPoints() > 0:
            vtk_surfaces.append(surf_poly)

        if len(pos) > 0 and len(idx) > 0:
            pos_parts.append(pos)
            nrm_parts.append(nrm)
            col_parts.append(col)
            sca_parts.append(sca)
            idx_parts.append(idx + np.uint32(vert_offset))
            vert_offset += len(pos)
        if len(lpos) > 0:
            line_pos_parts.append(lpos)
            line_col_parts.append(lcol)
            line_sca_parts.append(lsca)
        if len(epos) > 0:
            edge_pos_parts.append(epos)

    # 1. Main model actor
    grid_mapper = getattr(gui, 'grid_mapper', None)
    geom_actor = getattr(gui, 'geom_actor', None)
    if grid_mapper is not None and geom_actor is not None:
        main_use_fringe = bool(icase_fringe is not None and grid_mapper.GetScalarVisibility())
        _collect_actor(geom_actor, grid_mapper, use_fringe=main_use_fringe)

    # 2. Visible group actors (if any)
    group_actors = getattr(gui, 'group_actors', None) or {}
    groups = getattr(gui, 'groups', None) or {}
    for name, g_actor in group_actors.items():
        if g_actor is None or not g_actor.GetVisibility():
            continue
        g_mapper = g_actor.GetMapper()
        if g_mapper is None:
            continue
        group_obj = groups.get(name)
        g_use_fringe = bool(
            icase_fringe is not None and
            group_obj is not None and
            getattr(group_obj, 'use_fringe', False) and
            g_mapper.GetScalarVisibility()
        )
        _collect_actor(g_actor, g_mapper, use_fringe=g_use_fringe)

    positions = np.vstack(pos_parts) if pos_parts else np.zeros((0, 3), dtype=np.float32)
    normals = np.vstack(nrm_parts) if nrm_parts else np.zeros((0, 3), dtype=np.float32)
    colors = np.vstack(col_parts) if col_parts else np.zeros((0, 4), dtype=np.uint8)
    scalars = np.concatenate(sca_parts) if sca_parts else np.zeros((0,), dtype=np.float32)
    indices = np.concatenate(idx_parts) if idx_parts else np.zeros((0,), dtype=np.uint32)
    line_positions = np.vstack(line_pos_parts) if line_pos_parts else np.zeros((0, 3), dtype=np.float32)
    line_colors = np.vstack(line_col_parts) if line_col_parts else np.zeros((0, 4), dtype=np.uint8)
    line_scalars = np.concatenate(line_sca_parts) if line_sca_parts else np.zeros((0,), dtype=np.float32)
    edge_positions = np.vstack(edge_pos_parts) if edge_pos_parts else np.zeros((0, 3), dtype=np.float32)

    settings = getattr(gui, 'settings', None)
    bg = tuple(float(c) for c in settings.background_color[:3]) if settings is not None else (0.12, 0.14, 0.18)
    infile = getattr(gui, 'infile_name', None)
    model_name = os.path.basename(str(infile)) if infile else ''

    return VisibleSurface(
        positions=positions,
        normals=normals,
        colors=colors,
        indices=indices,
        line_positions=line_positions,
        line_colors=line_colors,
        edge_positions=edge_positions,
        scalars=scalars,
        line_scalars=line_scalars,
        legend=_extract_legend_metadata(gui),
        camera=_extract_camera_metadata(gui),
        background=bg,
        model_name=model_name,
        vtk_datasets=vtk_datasets,
        vtk_surfaces=vtk_surfaces,
    )


# ---------------------------------------------------------------------------
# glTF 2.0 (.glb / .gltf) writer
# ---------------------------------------------------------------------------
def _pad4(data: bytes, pad_byte: bytes=b'\x00') -> bytes:
    rem = len(data) % 4
    return data if rem == 0 else data + pad_byte * (4 - rem)


def _build_gltf_dict_and_bin(surface: VisibleSurface,
                             title: str='') -> tuple[dict[str, Any], bytes]:
    """Builds a glTF 2.0 JSON dictionary and its single aligned BIN buffer."""
    bin_chunks: list[bytes] = []
    buffer_views: list[dict[str, Any]] = []
    accessors: list[dict[str, Any]] = []
    primitives: list[dict[str, Any]] = []
    byte_offset = 0

    def _add_view(raw: bytes, target: int) -> int:
        nonlocal byte_offset
        padded = _pad4(raw, b'\x00')
        idx = len(buffer_views)
        buffer_views.append({
            'buffer': 0,
            'byteOffset': byte_offset,
            'byteLength': len(raw),
            'target': target,
        })
        bin_chunks.append(padded)
        byte_offset += len(padded)
        return idx

    # Material
    alpha_mode = 'BLEND' if surface.has_transparency else 'OPAQUE'
    materials = [{
        'name': 'pyNastranSurface',
        'doubleSided': True,
        'alphaMode': alpha_mode,
        'pbrMetallicRoughness': {
            'baseColorFactor': [1.0, 1.0, 1.0, 1.0],
            'metallicFactor': 0.0,
            'roughnessFactor': 0.65,
        },
    }]

    # Triangle primitive
    if len(surface.positions) > 0 and len(surface.indices) > 0:
        pos = np.ascontiguousarray(surface.positions, dtype='<f4')
        nrm = np.ascontiguousarray(surface.normals, dtype='<f4')
        col = np.ascontiguousarray(surface.colors, dtype='u1')

        pos_bv = _add_view(pos.tobytes(), 34962)  # ARRAY_BUFFER
        pos_acc = len(accessors)
        accessors.append({
            'bufferView': pos_bv,
            'componentType': 5126,  # FLOAT
            'count': int(len(pos)),
            'type': 'VEC3',
            'min': [float(v) for v in pos.min(axis=0)],
            'max': [float(v) for v in pos.max(axis=0)],
        })

        nrm_bv = _add_view(nrm.tobytes(), 34962)
        nrm_acc = len(accessors)
        accessors.append({
            'bufferView': nrm_bv,
            'componentType': 5126,  # FLOAT
            'count': int(len(nrm)),
            'type': 'VEC3',
        })

        col_bv = _add_view(col.tobytes(), 34962)
        col_acc = len(accessors)
        accessors.append({
            'bufferView': col_bv,
            'componentType': 5121,  # UNSIGNED_BYTE
            'normalized': True,
            'count': int(len(col)),
            'type': 'VEC4',
        })

        idx_u32 = np.ascontiguousarray(surface.indices, dtype='<u4')
        idx_bv = _add_view(idx_u32.tobytes(), 34963)  # ELEMENT_ARRAY_BUFFER
        idx_acc = len(accessors)
        accessors.append({
            'bufferView': idx_bv,
            'componentType': 5125,  # UNSIGNED_INT
            'count': int(len(idx_u32)),
            'type': 'SCALAR',
            'min': [int(idx_u32.min())],
            'max': [int(idx_u32.max())],
        })

        primitives.append({
            'attributes': {
                'POSITION': pos_acc,
                'NORMAL': nrm_acc,
                'COLOR_0': col_acc,
            },
            'indices': idx_acc,
            'material': 0,
            'mode': 4,  # TRIANGLES
        })

    # Optional 1D line elements primitive
    if len(surface.line_positions) > 0:
        lpos = np.ascontiguousarray(surface.line_positions, dtype='<f4')
        lcol = np.ascontiguousarray(surface.line_colors, dtype='u1')

        lpos_bv = _add_view(lpos.tobytes(), 34962)
        lpos_acc = len(accessors)
        accessors.append({
            'bufferView': lpos_bv,
            'componentType': 5126,
            'count': int(len(lpos)),
            'type': 'VEC3',
            'min': [float(v) for v in lpos.min(axis=0)],
            'max': [float(v) for v in lpos.max(axis=0)],
        })

        lcol_bv = _add_view(lcol.tobytes(), 34962)
        lcol_acc = len(accessors)
        accessors.append({
            'bufferView': lcol_bv,
            'componentType': 5121,
            'normalized': True,
            'count': int(len(lcol)),
            'type': 'VEC4',
        })

        primitives.append({
            'attributes': {
                'POSITION': lpos_acc,
                'COLOR_0': lcol_acc,
            },
            'material': 0,
            'mode': 1,  # LINES
        })

    bin_data = b''.join(bin_chunks)
    gltf: dict[str, Any] = {
        'asset': {
            'version': '2.0',
            'generator': 'pyNastran GUI 3D Exporter',
        },
        'scene': 0,
        'scenes': [{'nodes': [0] if primitives else []}],
    }
    if primitives:
        gltf['nodes'] = [{'mesh': 0, 'name': title or surface.model_name or 'Model'}]
        gltf['meshes'] = [{'name': title or surface.model_name or 'Model', 'primitives': primitives}]
        gltf['materials'] = materials
        gltf['buffers'] = [{'byteLength': len(bin_data)}]
        gltf['bufferViews'] = buffer_views
        gltf['accessors'] = accessors

    return gltf, bin_data


def write_glb(surface: VisibleSurface, filename: PathLike, title: str='') -> str:
    """Writes a binary glTF 2.0 (.glb) file."""
    gltf, bin_data = _build_gltf_dict_and_bin(surface, title=title)
    json_bytes = _pad4(json.dumps(gltf, separators=(',', ':')).encode('utf-8'), b' ')
    bin_bytes = _pad4(bin_data, b'\x00')

    has_bin = len(bin_bytes) > 0
    total_length = 12 + 8 + len(json_bytes) + ((8 + len(bin_bytes)) if has_bin else 0)

    out_path = str(filename)
    with open(out_path, 'wb') as f:
        # 12-byte GLB header: magic, version=2, total_length
        f.write(struct.pack('<4sII', b'glTF', 2, total_length))
        # JSON chunk
        f.write(struct.pack('<I4s', len(json_bytes), b'JSON'))
        f.write(json_bytes)
        # BIN chunk
        if has_bin:
            f.write(struct.pack('<I4s', len(bin_bytes), b'BIN\x00'))
            f.write(bin_bytes)
    return out_path


def write_gltf(surface: VisibleSurface, filename: PathLike, title: str='') -> str:
    """Writes an embedded glTF 2.0 (.gltf) JSON file with base64 buffer URI."""
    gltf, bin_data = _build_gltf_dict_and_bin(surface, title=title)
    if 'buffers' in gltf and len(bin_data) > 0:
        b64 = base64.b64encode(bin_data).decode('ascii')
        gltf['buffers'][0]['uri'] = f'data:application/octet-stream;base64,{b64}'
    out_path = str(filename)
    with open(out_path, 'w', encoding='utf-8') as f:
        json.dump(gltf, f, separators=(',', ':'))
    return out_path


# ---------------------------------------------------------------------------
# VTK XML (.vtu / .vtp) writers
# ---------------------------------------------------------------------------
def write_vtu(surface: VisibleSurface, filename: PathLike) -> str:
    """Writes the visible, deformed, clipped mesh with active scalars to .vtu."""
    datasets = surface.vtk_datasets
    if len(datasets) == 0:
        ugrid = vtkUnstructuredGrid()
    elif len(datasets) == 1 and isinstance(datasets[0], vtkUnstructuredGrid):
        ugrid = datasets[0]
    else:
        appender = vtkAppendFilter()
        for ds in datasets:
            appender.AddInputData(ds)
        appender.Update()
        ugrid = appender.GetOutput()

    out_path = str(filename)
    writer = vtkXMLUnstructuredGridWriter()
    writer.SetFileName(out_path)
    writer.SetInputData(ugrid)
    writer.SetDataModeToBinary()
    writer.Write()
    return out_path


def write_vtp(surface: VisibleSurface, filename: PathLike) -> str:
    """Writes the visible, deformed, clipped surface with active scalars to .vtp."""
    surfaces = surface.vtk_surfaces
    if len(surfaces) == 0:
        poly = vtkPolyData()
    elif len(surfaces) == 1:
        poly = surfaces[0]
    else:
        appender = vtkAppendPolyData()
        for sp in surfaces:
            appender.AddInputData(sp)
        appender.Update()
        poly = appender.GetOutput()

    out_path = str(filename)
    writer = vtkXMLPolyDataWriter()
    writer.SetFileName(out_path)
    writer.SetInputData(poly)
    writer.SetDataModeToBinary()
    writer.Write()
    return out_path


# ---------------------------------------------------------------------------
# Self-contained offline interactive WebGL (.html) writer
# ---------------------------------------------------------------------------
def _build_legend_html(legend: dict[str, Any]) -> str:
    """Builds the crisp HTML/CSS colorbar legend markup."""
    if not legend or not legend.get('shown', False):
        return ''

    title_esc = html.escape(str(legend.get('title', '')))

    if legend.get('is_indexed', False):
        cats = legend.get('categories', [])
        rows = ''.join(
            f'<div class="cat-row">'
            f'<span class="cat-swatch" style="background:{html.escape(c["color"])}"></span>'
            f'<span class="cat-label">{html.escape(c["label"])}</span>'
            f'</div>'
            for c in cats
        )
        return (
            f'<div id="legend" class="legend">'
            f'<div class="legend-title">{title_esc}</div>'
            f'<div class="cat-list">{rows}</div>'
            f'</div>'
        )

    stops = legend.get('stops', [])
    if legend.get('is_discrete', False) and stops:
        grad_parts = [
            f'{s["color"]} {s["p0"]}%, {s["color"]} {s["p1"]}%'
            for s in stops
        ]
    else:
        grad_parts = [f'{s["color"]} {s["p"]}%' for s in stops]
    gradient_css = f'linear-gradient(to top, {", ".join(grad_parts)})' if grad_parts else '#888'

    above_html = ''
    if legend.get('above_range_color'):
        c = html.escape(legend['above_range_color'])
        above_html = (
            f'<div class="range-row">'
            f'<span class="range-swatch" style="background:{c}"></span>'
            f'<span class="range-label">above</span></div>'
        )
    below_html = ''
    if legend.get('below_range_color'):
        c = html.escape(legend['below_range_color'])
        below_html = (
            f'<div class="range-row">'
            f'<span class="range-swatch" style="background:{c}"></span>'
            f'<span class="range-label">below</span></div>'
        )

    ticks = legend.get('ticks', [])
    ticks_html = ''.join(f'<span>{html.escape(t)}</span>' for t in ticks)
    vmin_val = legend.get('min_value', None)
    vmax_val = legend.get('max_value', None)
    vmin_attr = ''
    vmax_attr = ''
    vmin_str = ''
    vmax_str = ''
    if vmin_val is not None and vmax_val is not None:
        try:
            vmin_f = float(vmin_val)
            vmax_f = float(vmax_val)
            vmin_str = f'{vmin_f:.6g}'
            vmax_str = f'{vmax_f:.6g}'
            vmin_attr = f' data-vmin="{vmin_f:.8g}"'
            vmax_attr = f' data-vmax="{vmax_f:.8g}"'
        except (ValueError, TypeError):
            pass
    elif ticks:
        try:
            vmax_f = float(ticks[0])
            vmin_f = float(ticks[-1])
            vmin_str = f'{vmin_f:.6g}'
            vmax_str = f'{vmax_f:.6g}'
            vmin_attr = f' data-vmin="{vmin_f:.8g}"'
            vmax_attr = f' data-vmax="{vmax_f:.8g}"'
        except (ValueError, TypeError):
            pass

    return (
        f'<div id="legend" class="legend"{vmin_attr}{vmax_attr}>'
        f'<div class="legend-header" id="legend-drag" title="Drag to move legend">'
        f'<span class="legend-title">{title_esc}</span>'
        f'<span class="legend-controls">'
        f'<button type="button" id="legend-dec" title="Smaller text">A−</button>'
        f'<button type="button" id="legend-inc" title="Larger text">A+</button>'
        f'<button type="button" id="legend-collapse" title="Collapse / expand">−</button>'
        f'</span>'
        f'</div>'
        f'<div class="legend-content" id="legend-content">'
        f'{above_html}'
        f'<div class="legend-body">'
        f'<div class="legend-bar" id="legend-bar" style="background:{gradient_css}"></div>'
        f'<div class="legend-ticks" id="legend-ticks">{ticks_html}</div>'
        f'</div>'
        f'<div class="legend-hover" id="legend-hover">Hover bar for value</div>'
        f'{below_html}'
        f'<div class="legend-edit" id="legend-edit">'
        f'<div class="le-row"><label>Max</label><input type="number" step="any" id="le-max" value="{html.escape(vmax_str)}"></div>'
        f'<div class="le-row"><label>Min</label><input type="number" step="any" id="le-min" value="{html.escape(vmin_str)}"></div>'
        f'<div class="le-row"><label>Map</label><select id="le-cmap">'
        f'<option value="original">Original</option>'
        f'<option value="viridis">Viridis</option>'
        f'<option value="jet">Jet</option>'
        f'<option value="plasma">Plasma</option>'
        f'<option value="magma">Magma</option>'
        f'<option value="inferno">Inferno</option>'
        f'<option value="turbo">Turbo</option>'
        f'<option value="gray">Grayscale</option>'
        f'</select></div>'
        f'<div class="le-row"><label>Bands</label><select id="le-bands">'
        f'<option value="0">Smooth</option>'
        f'<option value="5">5</option>'
        f'<option value="8">8</option>'
        f'<option value="10">10</option>'
        f'<option value="12">12</option>'
        f'<option value="16">16</option>'
        f'</select><label class="le-chk"><input type="checkbox" id="le-rev">Rev</label></div>'
        f'<div class="le-btns"><button type="button" id="le-apply">Apply</button><button type="button" id="le-reset">Reset</button></div>'
        f'</div>'
        f'</div>'
        f'</div>'
    )


def _b64(arr: np.ndarray) -> str:
    if arr.size == 0:
        return ''
    return base64.b64encode(np.ascontiguousarray(arr).tobytes()).decode('ascii')


def write_html(surface: VisibleSurface,
               filename: PathLike,
               title: Optional[str]=None,
               include_edges: bool=True,
               include_legend: bool=True,
               background: Optional[tuple[float, float, float]]=None) -> str:
    """
    Writes a 100% self-contained offline interactive WebGL1 HTML viewer.

    Zero external CDN links or network requests.
    """
    display_title = title or surface.legend.get('title') or surface.model_name or 'pyNastran 3D View'
    bg = background if background is not None else surface.background
    bg_rgb = [float(np.clip(c, 0.0, 1.0)) for c in bg[:3]]

    # Choose uint16 indices when small enough for universal WebGL1 support
    use_u32 = len(surface.positions) > 65535
    idx_arr = (np.ascontiguousarray(surface.indices, dtype='<u4') if use_u32
               else np.ascontiguousarray(surface.indices, dtype='<u2'))

    edge_arr = (np.ascontiguousarray(surface.edge_positions, dtype='<f4')
                if include_edges and len(surface.edge_positions) > 0
                else np.zeros((0, 3), dtype='<f4'))

    has_scalars = bool(
        len(surface.scalars) == len(surface.positions)
        and len(surface.scalars) > 0
        and np.any(np.isfinite(surface.scalars))
    )
    has_line_scalars = bool(
        len(surface.line_scalars) == len(surface.line_positions)
        and len(surface.line_scalars) > 0
        and np.any(np.isfinite(surface.line_scalars))
    )

    payload = {
        'pos': _b64(np.ascontiguousarray(surface.positions, dtype='<f4')),
        'nrm': _b64(np.ascontiguousarray(surface.normals, dtype='<f4')),
        'col': _b64(np.ascontiguousarray(surface.colors, dtype='u1')),
        'sca': _b64(np.ascontiguousarray(surface.scalars, dtype='<f4')) if has_scalars else '',
        'idx': _b64(idx_arr),
        'idx32': use_u32,
        'nVerts': int(len(surface.positions)),
        'nIdx': int(len(idx_arr)),
        'edgePos': _b64(edge_arr),
        'nEdgeVerts': int(len(edge_arr)),
        'linePos': _b64(np.ascontiguousarray(surface.line_positions, dtype='<f4')),
        'lineCol': _b64(np.ascontiguousarray(surface.line_colors, dtype='u1')),
        'lineSca': _b64(np.ascontiguousarray(surface.line_scalars, dtype='<f4')) if has_line_scalars else '',
        'nLineVerts': int(len(surface.line_positions)),
        'hasAlpha': surface.has_transparency,
        'camera': surface.camera,
        'bg': bg_rgb,
        'showEdges': bool(include_edges and len(edge_arr) > 0),
        'legend': surface.legend if include_legend else {},
    }
    payload_json = json.dumps(payload, separators=(',', ':'))
    legend_html = _build_legend_html(surface.legend) if include_legend else ''
    title_esc = html.escape(str(display_title))
    info_parts = [p for p in (surface.model_name, f'{surface.n_triangles:,} tris') if p]
    if surface.n_lines > 0:
        info_parts.append(f'{surface.n_lines:,} lines')
    info_esc = html.escape(' | '.join(info_parts))

    html_doc = _HTML_TEMPLATE.replace('__TITLE__', title_esc)
    html_doc = html_doc.replace('__INFO__', info_esc)
    html_doc = html_doc.replace('__LEGEND__', legend_html)
    html_doc = html_doc.replace('__PAYLOAD__', payload_json)

    out_path = str(filename)
    with open(out_path, 'w', encoding='utf-8') as f:
        f.write(html_doc)
    return out_path


# ---------------------------------------------------------------------------
# Public dispatch API
# ---------------------------------------------------------------------------
def export_3d(gui: MainWindow,
              filename: PathLike,
              title: Optional[str]=None,
              include_edges: bool=True,
              include_legend: bool=True,
              background: Optional[tuple[float, float, float]]=None) -> str:
    """
    Exports the current visible 3D view from ``gui`` to a standalone 3D file.

    Parameters
    ----------
    gui : MainWindow
        pyNastran GUI instance (interactive or headless).
    filename : PathLike
        Output file path. Extension selects format:
        ``.html``, ``.glb``, ``.gltf``, ``.vtp``, or ``.vtu``.
    title : str, optional
        Display title for HTML viewer / glTF mesh name.
    include_edges : bool; default=True
        Include element outline edges in ``.html`` export.
    include_legend : bool; default=True
        Include colorbar legend in ``.html`` export.
    background : (r, g, b) float tuple in [0, 1], optional
        Override initial background color in ``.html`` export.

    Returns
    -------
    out_filename : str
        The written file path.

    Raises
    ------
    ValueError
        If the file extension is not one of ``.html``, ``.glb``, ``.gltf``,
        ``.vtp``, ``.vtu``.
    """
    out_path = str(filename)
    ext = os.path.splitext(out_path)[1].lower()
    if ext not in SUPPORTED_3D_EXTENSIONS:
        raise ValueError(
            f'Unsupported 3D export extension {ext!r} for {out_path!r}; '
            f'supported extensions: {", ".join(SUPPORTED_3D_EXTENSIONS)}'
        )

    surface = extract_visible_surface(gui)
    if ext == '.html':
        return write_html(surface, out_path, title=title,
                          include_edges=include_edges,
                          include_legend=include_legend,
                          background=background)
    if ext == '.glb':
        return write_glb(surface, out_path, title=title or '')
    if ext == '.gltf':
        return write_gltf(surface, out_path, title=title or '')
    if ext == '.vtp':
        return write_vtp(surface, out_path)
    if ext == '.vtu':
        return write_vtu(surface, out_path)
    raise ValueError(f'Unsupported 3D export extension {ext!r}')


# ---------------------------------------------------------------------------
# Inline WebGL1 HTML template (100% offline, zero external CDN dependencies)
# ---------------------------------------------------------------------------
_HTML_TEMPLATE = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>__TITLE__</title>
<style>
*{box-sizing:border-box;margin:0;padding:0}
html,body{width:100%;height:100%;overflow:hidden;font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,Helvetica,Arial,sans-serif;user-select:none}
#canvas{display:block;width:100%;height:100%;cursor:grab}
#canvas:active{cursor:grabbing}
.hud-bar{position:fixed;top:12px;left:12px;display:flex;flex-wrap:wrap;gap:6px;z-index:10;background:rgba(20,24,32,0.78);backdrop-filter:blur(6px);padding:6px 8px;border-radius:8px;border:1px solid rgba(255,255,255,0.14)}
.hud-bar button{background:rgba(255,255,255,0.1);color:#f0f4f8;border:1px solid rgba(255,255,255,0.18);border-radius:5px;padding:5px 10px;font-size:12px;cursor:pointer;transition:background 0.15s}
.hud-bar button:hover{background:rgba(255,255,255,0.22)}
.hud-bar button.active{background:rgba(66,153,225,0.55);border-color:rgba(144,205,244,0.8)}
.info-badge{position:fixed;bottom:12px;left:12px;z-index:10;background:rgba(20,24,32,0.78);color:#e2e8f0;padding:6px 10px;border-radius:6px;font-size:12px;border:1px solid rgba(255,255,255,0.14);pointer-events:none}
.info-badge .info-title{font-weight:600;color:#fff;margin-bottom:2px}
.info-badge .info-sub{font-size:11px;opacity:0.85}
.legend{position:fixed;top:50%;right:16px;transform:translateY(-50%);z-index:12;background:rgba(20,24,32,0.86);backdrop-filter:blur(6px);color:#f0f4f8;padding:12px 14px;border-radius:10px;border:1px solid rgba(255,255,255,0.2);min-width:165px;max-height:85vh;display:flex;flex-direction:column;gap:8px;box-shadow:0 6px 20px rgba(0,0,0,0.35);font-size:13px}
.legend-header{display:flex;align-items:flex-start;justify-content:space-between;gap:8px;cursor:move}
.legend-title{font-size:1.15em;font-weight:600;text-align:left;white-space:pre-wrap;line-height:1.25}
.legend-controls{display:flex;gap:3px;flex-shrink:0}
.legend-controls button{background:rgba(255,255,255,0.12);color:#f0f4f8;border:1px solid rgba(255,255,255,0.2);border-radius:4px;padding:2px 6px;font-size:11px;cursor:pointer;line-height:1.2}
.legend-controls button:hover{background:rgba(255,255,255,0.26)}
.legend-content{display:flex;flex-direction:column;gap:8px}
.legend.collapsed .legend-content{display:none}
.legend-body{display:flex;align-items:stretch;gap:10px;height:300px}
.legend-bar{width:26px;border-radius:4px;border:1px solid rgba(255,255,255,0.3);flex-shrink:0;cursor:crosshair}
.legend-ticks{display:flex;flex-direction:column;justify-content:space-between;font-size:1em;font-weight:500;font-variant-numeric:tabular-nums;line-height:1.1}
.legend-hover{font-size:0.9em;color:#90cdf4;text-align:center;font-variant-numeric:tabular-nums;min-height:1.2em}
.legend-edit{display:flex;flex-direction:column;gap:4px;border-top:1px solid rgba(255,255,255,0.16);padding-top:6px;font-size:0.88em}
.le-row{display:flex;align-items:center;gap:5px}
.le-row label{min-width:34px;color:#cbd5e0;font-size:0.92em}
.le-row input[type=number],.le-row select{flex:1;min-width:0;background:rgba(255,255,255,0.1);color:#f0f4f8;border:1px solid rgba(255,255,255,0.22);border-radius:4px;padding:2px 5px;font-size:0.92em;font-variant-numeric:tabular-nums}
.le-row select option{background:#1a202c;color:#f0f4f8}
.le-chk{display:flex;align-items:center;gap:3px;min-width:auto!important;cursor:pointer}
.le-btns{display:flex;gap:5px;margin-top:2px}
.le-btns button{flex:1;background:rgba(66,153,225,0.45);color:#fff;border:1px solid rgba(144,205,244,0.55);border-radius:4px;padding:3px 6px;font-size:0.92em;cursor:pointer}
.le-btns button:hover{background:rgba(66,153,225,0.72)}
.le-btns button#le-reset{background:rgba(255,255,255,0.12);border-color:rgba(255,255,255,0.22)}
.le-btns button#le-reset:hover{background:rgba(255,255,255,0.24)}
.range-row,.cat-row{display:flex;align-items:center;gap:6px;font-size:0.95em}
.range-swatch,.cat-swatch{width:18px;height:13px;border-radius:2px;border:1px solid rgba(255,255,255,0.3);flex-shrink:0}
.cat-list{display:flex;flex-direction:column;gap:6px;overflow-y:auto;max-height:60vh}
.help-hint{position:fixed;bottom:12px;right:12px;z-index:10;background:rgba(20,24,32,0.72);color:#cbd5e0;padding:5px 10px;border-radius:5px;font-size:12px;pointer-events:none}
</style>
</head>
<body>
<canvas id="canvas"></canvas>
<div class="hud-bar">
  <button id="btn-reset" title="Reset camera (R or double-click)">Reset View</button>
  <button id="btn-edges" title="Toggle element edges (E)">Edges</button>
  <button id="btn-light" title="Toggle Shaded / Flat lighting (L)">Shaded</button>
  <button id="btn-bg" title="Toggle Dark / Light background (B)">Dark BG</button>
  <button id="btn-proj" title="Toggle Perspective / Orthographic (P)">Perspective</button>
  <button id="btn-legend" title="Show / Hide legend (C)">Legend</button>
</div>
<div class="info-badge">
  <div class="info-title">__TITLE__</div>
  <div class="info-sub">__INFO__</div>
</div>
__LEGEND__
<div class="help-hint">Drag: Orbit | Shift/Right-Drag: Pan | Scroll: Zoom | R: Reset</div>
<script>
(function(){
"use strict";
const DATA = __PAYLOAD__;

function b64ToBytes(b64){
  if(!b64) return new Uint8Array(0);
  const bin = atob(b64);
  const out = new Uint8Array(bin.length);
  for(let i=0;i<bin.length;i++) out[i]=bin.charCodeAt(i);
  return out;
}

const posArr = new Float32Array(b64ToBytes(DATA.pos).buffer);
const nrmArr = new Float32Array(b64ToBytes(DATA.nrm).buffer);
const colArr = b64ToBytes(DATA.col);
const origColArr = new Uint8Array(colArr);
const scaArr = DATA.sca ? new Float32Array(b64ToBytes(DATA.sca).buffer) : null;
const idxBytes = b64ToBytes(DATA.idx);
const idxArr = DATA.idx32 ? new Uint32Array(idxBytes.buffer) : new Uint16Array(idxBytes.buffer);
const edgeArr = new Float32Array(b64ToBytes(DATA.edgePos).buffer);
const linePosArr = new Float32Array(b64ToBytes(DATA.linePos).buffer);
const lineColArr = b64ToBytes(DATA.lineCol);
const origLineColArr = new Uint8Array(lineColArr);
const lineScaArr = DATA.lineSca ? new Float32Array(b64ToBytes(DATA.lineSca).buffer) : null;

const canvas = document.getElementById("canvas");
const gl = canvas.getContext("webgl", {antialias:true, alpha:false, preserveDrawingBuffer:true});
if(!gl){
  document.body.innerHTML = "<p style='color:#fff;background:#111;padding:24px'>WebGL is not available in this browser.</p>";
  return;
}
if(DATA.idx32){
  gl.getExtension("OES_element_index_uint");
}

// --- Vector & Matrix math ---
function sub(a,b){return [a[0]-b[0],a[1]-b[1],a[2]-b[2]];}
function add(a,b){return [a[0]+b[0],a[1]+b[1],a[2]+b[2]];}
function scale(a,s){return [a[0]*s,a[1]*s,a[2]*s];}
function dot(a,b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
function cross(a,b){return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];}
function len(a){return Math.hypot(a[0],a[1],a[2]);}
function norm(a){const l=len(a)||1;return [a[0]/l,a[1]/l,a[2]/l];}

function rotAxis(v, axis, angle){
  const k = norm(axis);
  const c = Math.cos(angle), s = Math.sin(angle);
  const d = dot(k, v), cr = cross(k, v);
  return [
    v[0]*c + cr[0]*s + k[0]*d*(1-c),
    v[1]*c + cr[1]*s + k[1]*d*(1-c),
    v[2]*c + cr[2]*s + k[2]*d*(1-c)
  ];
}

function lookAt(eye, target, up){
  const z = norm(sub(eye, target));
  const x = norm(cross(up, z));
  const y = cross(z, x);
  return new Float32Array([
    x[0], y[0], z[0], 0,
    x[1], y[1], z[1], 0,
    x[2], y[2], z[2], 0,
    -dot(x,eye), -dot(y,eye), -dot(z,eye), 1
  ]);
}

function perspective(fovyRad, aspect, near, far){
  const f = 1.0 / Math.tan(fovyRad / 2);
  const nf = 1 / (near - far);
  return new Float32Array([
    f/aspect, 0, 0, 0,
    0, f, 0, 0,
    0, 0, (far+near)*nf, -1,
    0, 0, 2*far*near*nf, 0
  ]);
}

function ortho(halfH, aspect, near, far){
  const t = halfH, b = -halfH, r = halfH*aspect, l = -r;
  return new Float32Array([
    2/(r-l), 0, 0, 0,
    0, 2/(t-b), 0, 0,
    0, 0, -2/(far-near), 0,
    -(r+l)/(r-l), -(t+b)/(t-b), -(far+near)/(far-near), 1
  ]);
}

function mulMat4(a, b){
  const out = new Float32Array(16);
  for(let c=0;c<4;c++){
    for(let r=0;r<4;r++){
      out[c*4+r] = a[r]*b[c*4] + a[4+r]*b[c*4+1] + a[8+r]*b[c*4+2] + a[12+r]*b[c*4+3];
    }
  }
  return out;
}

// --- Bounding sphere ---
let minX=Infinity,minY=Infinity,minZ=Infinity,maxX=-Infinity,maxY=-Infinity,maxZ=-Infinity;
function accBounds(arr){
  for(let i=0;i<arr.length;i+=3){
    const x=arr[i],y=arr[i+1],z=arr[i+2];
    if(x<minX)minX=x; if(x>maxX)maxX=x;
    if(y<minY)minY=y; if(y>maxY)maxY=y;
    if(z<minZ)minZ=z; if(z>maxZ)maxZ=z;
  }
}
accBounds(posArr);
accBounds(linePosArr);
if(!isFinite(minX)){minX=minY=minZ=-1;maxX=maxY=maxZ=1;}
const center = [(minX+maxX)*0.5,(minY+maxY)*0.5,(minZ+maxZ)*0.5];
const radius = Math.max(1e-4, 0.5*Math.hypot(maxX-minX, maxY-minY, maxZ-minZ));

// --- Camera state (initialized from VTK camera if present) ---
const camInit = (function(){
  const c = DATA.camera || {};
  if(c.position && c.focal_point && c.view_up && len(sub(c.position, c.focal_point)) > 1e-9){
    const dir = sub(c.position, c.focal_point);
    const dist = len(dir);
    return {
      eye: c.position.slice(),
      target: c.focal_point.slice(),
      up: norm(c.view_up),
      fovy: (c.view_angle || 30) * Math.PI / 180,
      ortho: !!c.parallel_projection,
      orthoScale: c.parallel_scale || dist * 0.5
    };
  }
  const dist = radius * 2.8;
  return {
    eye: [center[0]+dist*0.6, center[1]-dist*0.6, center[2]+dist*0.5],
    target: center.slice(),
    up: [0,0,1],
    fovy: 30 * Math.PI / 180,
    ortho: false,
    orthoScale: radius * 1.15
  };
})();

let camEye, camTarget, camUp, camOrtho, camOrthoScale;
function resetCamera(){
  camEye = camInit.eye.slice();
  camTarget = camInit.target.slice();
  camUp = camInit.up.slice();
  camOrtho = camInit.ortho;
  camOrthoScale = camInit.orthoScale;
  updateButtons();
}

// --- Shaders ---
const vsMesh = `
attribute vec3 aPos;
attribute vec3 aNrm;
attribute vec4 aCol;
uniform mat4 uMVP;
uniform mat4 uMV;
varying vec3 vNrm;
varying vec4 vCol;
void main(){
  vNrm = (uMV * vec4(aNrm, 0.0)).xyz;
  vCol = aCol;
  gl_Position = uMVP * vec4(aPos, 1.0);
}`;

const fsMesh = `
precision mediump float;
uniform float uShaded;
varying vec3 vNrm;
varying vec4 vCol;
void main(){
  if(vCol.a <= 0.001) discard;
  vec3 col = vCol.rgb;
  if(uShaded > 0.5){
    vec3 n = normalize(vNrm);
    if(!gl_FrontFacing) n = -n;
    vec3 l1 = normalize(vec3(0.4, 0.6, 0.9));
    vec3 l2 = normalize(vec3(-0.6, -0.3, 0.4));
    float diff = 0.28 + 0.58 * max(dot(n, l1), 0.0) + 0.22 * max(dot(n, l2), 0.0);
    col *= min(diff, 1.15);
  }
  gl_FragColor = vec4(col, vCol.a);
}`;

const vsEdge = `
attribute vec3 aPos;
uniform mat4 uMVP;
void main(){
  gl_Position = uMVP * vec4(aPos, 1.0);
}`;

const fsEdge = `
precision mediump float;
uniform vec4 uColor;
void main(){
  gl_FragColor = uColor;
}`;

const vsLine = `
attribute vec3 aPos;
attribute vec4 aCol;
uniform mat4 uMVP;
varying vec4 vCol;
void main(){
  vCol = aCol;
  gl_Position = uMVP * vec4(aPos, 1.0);
}`;

const fsLine = `
precision mediump float;
varying vec4 vCol;
void main(){
  if(vCol.a <= 0.001) discard;
  gl_FragColor = vCol;
}`;

function compileProgram(vsSrc, fsSrc){
  const vs = gl.createShader(gl.VERTEX_SHADER);
  gl.shaderSource(vs, vsSrc); gl.compileShader(vs);
  const fs = gl.createShader(gl.FRAGMENT_SHADER);
  gl.shaderSource(fs, fsSrc); gl.compileShader(fs);
  const p = gl.createProgram();
  gl.attachShader(p, vs); gl.attachShader(p, fs); gl.linkProgram(p);
  return p;
}

const progMesh = compileProgram(vsMesh, fsMesh);
const progEdge = compileProgram(vsEdge, fsEdge);
const progLine = compileProgram(vsLine, fsLine);

function makeBuf(target, data, usage){
  const b = gl.createBuffer();
  gl.bindBuffer(target, b);
  gl.bufferData(target, data, usage || gl.STATIC_DRAW);
  return b;
}

const bufPos = DATA.nVerts ? makeBuf(gl.ARRAY_BUFFER, posArr) : null;
const bufNrm = DATA.nVerts ? makeBuf(gl.ARRAY_BUFFER, nrmArr) : null;
const bufCol = DATA.nVerts ? makeBuf(gl.ARRAY_BUFFER, colArr, gl.DYNAMIC_DRAW) : null;
const bufIdx = DATA.nIdx ? makeBuf(gl.ELEMENT_ARRAY_BUFFER, idxArr) : null;
const bufEdge = DATA.nEdgeVerts ? makeBuf(gl.ARRAY_BUFFER, edgeArr) : null;
const bufLinePos = DATA.nLineVerts ? makeBuf(gl.ARRAY_BUFFER, linePosArr) : null;
const bufLineCol = DATA.nLineVerts ? makeBuf(gl.ARRAY_BUFFER, lineColArr, gl.DYNAMIC_DRAW) : null;

// --- Viewer toggles ---
let showEdges = !!DATA.showEdges;
let shaded = true;
const initBg = DATA.bg || [0.12,0.14,0.18];
const initIsDark = (initBg[0]*0.299 + initBg[1]*0.587 + initBg[2]*0.114) < 0.55;
let darkBg = initIsDark;
let customBg = true;

const btnReset = document.getElementById("btn-reset");
const btnEdges = document.getElementById("btn-edges");
const btnLight = document.getElementById("btn-light");
const btnBg = document.getElementById("btn-bg");
const btnProj = document.getElementById("btn-proj");

function updateButtons(){
  btnEdges.classList.toggle("active", showEdges);
  btnEdges.style.display = DATA.nEdgeVerts ? "" : "none";
  btnLight.textContent = shaded ? "Shaded" : "Flat";
  btnLight.classList.toggle("active", shaded);
  btnBg.textContent = darkBg ? "Dark BG" : "Light BG";
  btnProj.textContent = camOrtho ? "Ortho" : "Perspective";
}

btnReset.onclick = () => { resetCamera(); render(); };
btnEdges.onclick = () => { showEdges = !showEdges; updateButtons(); render(); };
btnLight.onclick = () => { shaded = !shaded; updateButtons(); render(); };
btnBg.onclick = () => { customBg = false; darkBg = !darkBg; updateButtons(); render(); };
btnProj.onclick = () => { camOrtho = !camOrtho; updateButtons(); render(); };

window.addEventListener("keydown", (e) => {
  if(e.target && (e.target.tagName==="INPUT" || e.target.tagName==="SELECT" || e.target.tagName==="TEXTAREA")) return;
  if(e.key==="r"||e.key==="R"){ resetCamera(); render(); }
  else if(e.key==="e"||e.key==="E"){ showEdges = !showEdges; updateButtons(); render(); }
  else if(e.key==="l"||e.key==="L"){ shaded = !shaded; updateButtons(); render(); }
  else if(e.key==="b"||e.key==="B"){ customBg = false; darkBg = !darkBg; updateButtons(); render(); }
  else if(e.key==="p"||e.key==="P"){ camOrtho = !camOrtho; updateButtons(); render(); }
});

// --- Mouse orbit / pan / zoom ---
let dragging = false, dragMode = "orbit", lastX = 0, lastY = 0;
canvas.addEventListener("contextmenu", (e) => e.preventDefault());
canvas.addEventListener("mousedown", (e) => {
  dragging = true;
  dragMode = (e.button === 2 || e.button === 1 || e.shiftKey) ? "pan" : "orbit";
  lastX = e.clientX; lastY = e.clientY;
});
window.addEventListener("mouseup", () => { dragging = false; });
window.addEventListener("mousemove", (e) => {
  if(!dragging) return;
  const dx = e.clientX - lastX, dy = e.clientY - lastY;
  lastX = e.clientX; lastY = e.clientY;
  const off = sub(camEye, camTarget);
  const dist = len(off);
  const right = norm(cross(camUp, off));
  const up = norm(cross(off, right));
  if(dragMode === "orbit"){
    const sens = 0.007;
    let o2 = rotAxis(off, up, -dx * sens);
    let r2 = norm(cross(up, o2));
    o2 = rotAxis(o2, r2, -dy * sens);
    const u2 = norm(cross(o2, r2));
    camEye = add(camTarget, o2);
    camUp = u2;
  } else {
    const panScale = camOrtho ? (2.0 * camOrthoScale / canvas.clientHeight) : (2.0 * dist * Math.tan(camInit.fovy/2) / canvas.clientHeight);
    const shift = add(scale(right, -dx * panScale), scale(up, dy * panScale));
    camEye = add(camEye, shift);
    camTarget = add(camTarget, shift);
  }
  render();
});
canvas.addEventListener("wheel", (e) => {
  e.preventDefault();
  const factor = Math.exp(e.deltaY * 0.0012);
  if(camOrtho){
    camOrthoScale = Math.max(radius * 1e-3, Math.min(radius * 100, camOrthoScale * factor));
  } else {
    const off = sub(camEye, camTarget);
    const newDist = Math.max(radius * 0.05, Math.min(radius * 100, len(off) * factor));
    camEye = add(camTarget, scale(norm(off), newDist));
  }
  render();
}, {passive:false});
canvas.addEventListener("dblclick", () => { resetCamera(); render(); });

function resize(){
  const dpr = window.devicePixelRatio || 1;
  const w = Math.max(1, Math.floor(canvas.clientWidth * dpr));
  const h = Math.max(1, Math.floor(canvas.clientHeight * dpr));
  if(canvas.width !== w || canvas.height !== h){
    canvas.width = w; canvas.height = h;
  }
  gl.viewport(0, 0, canvas.width, canvas.height);
}
window.addEventListener("resize", () => { resize(); render(); });

function render(){
  resize();
  const bg = customBg ? initBg : (darkBg ? [0.10,0.12,0.16] : [0.95,0.96,0.98]);
  gl.clearColor(bg[0], bg[1], bg[2], 1.0);
  gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
  gl.enable(gl.DEPTH_TEST);
  gl.depthFunc(gl.LEQUAL);
  if(DATA.hasAlpha){
    gl.enable(gl.BLEND);
    gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA);
  } else {
    gl.disable(gl.BLEND);
  }

  const aspect = canvas.width / Math.max(1, canvas.height);
  const dist = len(sub(camEye, camTarget));
  const near = Math.max(radius * 1e-4, dist - radius * 4.0);
  const far = Math.max(near + radius * 2.0, dist + radius * 6.0);
  const mv = lookAt(camEye, camTarget, camUp);
  const proj = camOrtho ? ortho(camOrthoScale, aspect, -far, far) : perspective(camInit.fovy, aspect, near, far);
  const mvp = mulMat4(proj, mv);

  // Draw triangles
  if(DATA.nIdx > 0){
    gl.useProgram(progMesh);
    gl.uniformMatrix4fv(gl.getUniformLocation(progMesh, "uMVP"), false, mvp);
    gl.uniformMatrix4fv(gl.getUniformLocation(progMesh, "uMV"), false, mv);
    gl.uniform1f(gl.getUniformLocation(progMesh, "uShaded"), shaded ? 1.0 : 0.0);

    const locP = gl.getAttribLocation(progMesh, "aPos");
    gl.bindBuffer(gl.ARRAY_BUFFER, bufPos);
    gl.enableVertexAttribArray(locP);
    gl.vertexAttribPointer(locP, 3, gl.FLOAT, false, 0, 0);

    const locN = gl.getAttribLocation(progMesh, "aNrm");
    gl.bindBuffer(gl.ARRAY_BUFFER, bufNrm);
    gl.enableVertexAttribArray(locN);
    gl.vertexAttribPointer(locN, 3, gl.FLOAT, false, 0, 0);

    const locC = gl.getAttribLocation(progMesh, "aCol");
    gl.bindBuffer(gl.ARRAY_BUFFER, bufCol);
    gl.enableVertexAttribArray(locC);
    gl.vertexAttribPointer(locC, 4, gl.UNSIGNED_BYTE, true, 0, 0);

    gl.enable(gl.POLYGON_OFFSET_FILL);
    gl.polygonOffset(1.0, 1.0);
    gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER, bufIdx);
    gl.drawElements(gl.TRIANGLES, DATA.nIdx, DATA.idx32 ? gl.UNSIGNED_INT : gl.UNSIGNED_SHORT, 0);
    gl.disable(gl.POLYGON_OFFSET_FILL);
  }

  // Draw 1D line elements
  if(DATA.nLineVerts > 0){
    gl.useProgram(progLine);
    gl.uniformMatrix4fv(gl.getUniformLocation(progLine, "uMVP"), false, mvp);
    const locP = gl.getAttribLocation(progLine, "aPos");
    gl.bindBuffer(gl.ARRAY_BUFFER, bufLinePos);
    gl.enableVertexAttribArray(locP);
    gl.vertexAttribPointer(locP, 3, gl.FLOAT, false, 0, 0);

    const locC = gl.getAttribLocation(progLine, "aCol");
    gl.bindBuffer(gl.ARRAY_BUFFER, bufLineCol);
    gl.enableVertexAttribArray(locC);
    gl.vertexAttribPointer(locC, 4, gl.UNSIGNED_BYTE, true, 0, 0);

    gl.drawArrays(gl.LINES, 0, DATA.nLineVerts);
  }

  // Draw surface element outline edges
  if(showEdges && DATA.nEdgeVerts > 0){
    gl.useProgram(progEdge);
    gl.uniformMatrix4fv(gl.getUniformLocation(progEdge, "uMVP"), false, mvp);
    gl.uniform4f(gl.getUniformLocation(progEdge, "uColor"), 0.05, 0.05, 0.08, 0.55);
    const locP = gl.getAttribLocation(progEdge, "aPos");
    gl.bindBuffer(gl.ARRAY_BUFFER, bufEdge);
    gl.enableVertexAttribArray(locP);
    gl.vertexAttribPointer(locP, 3, gl.FLOAT, false, 0, 0);
    gl.drawArrays(gl.LINES, 0, DATA.nEdgeVerts);
  }
}

// Interactive legend: toggle, drag, collapse, font size, colorbar hover readout
(function initLegend(){
  const leg = document.getElementById("legend");
  const btnLeg = document.getElementById("btn-legend");
  if(!leg){
    if(btnLeg) btnLeg.style.display = "none";
    return;
  }
  function syncLegBtn(){
    if(btnLeg) btnLeg.classList.toggle("active", leg.style.display !== "none");
  }
  if(btnLeg){
    btnLeg.addEventListener("click", ()=>{
      leg.style.display = (leg.style.display === "none") ? "" : "none";
      syncLegBtn();
    });
    syncLegBtn();
  }
  window.addEventListener("keydown", (e)=>{
    if(e.target && (e.target.tagName==="INPUT" || e.target.tagName==="SELECT" || e.target.tagName==="TEXTAREA")) return;
    if(e.key === "c" || e.key === "C"){
      leg.style.display = (leg.style.display === "none") ? "" : "none";
      syncLegBtn();
    }
  });
  const btnCol = document.getElementById("legend-collapse");
  if(btnCol){
    btnCol.addEventListener("click", (e)=>{
      e.stopPropagation();
      const collapsed = leg.classList.toggle("collapsed");
      btnCol.textContent = collapsed ? "+" : "−";
    });
  }
  let fontSize = 13;
  const btnDec = document.getElementById("legend-dec");
  const btnInc = document.getElementById("legend-inc");
  if(btnDec) btnDec.addEventListener("click", (e)=>{ e.stopPropagation(); fontSize = Math.max(10, fontSize - 2); leg.style.fontSize = fontSize + "px"; });
  if(btnInc) btnInc.addEventListener("click", (e)=>{ e.stopPropagation(); fontSize = Math.min(24, fontSize + 2); leg.style.fontSize = fontSize + "px"; });

  // Dragging by header
  const dragHandle = document.getElementById("legend-drag");
  if(dragHandle){
    let dragging = false, ox = 0, oy = 0;
    dragHandle.addEventListener("pointerdown", (e)=>{
      if(e.target.tagName === "BUTTON") return;
      dragging = true;
      const r = leg.getBoundingClientRect();
      leg.style.left = r.left + "px";
      leg.style.top = r.top + "px";
      leg.style.right = "auto";
      leg.style.transform = "none";
      ox = e.clientX - r.left;
      oy = e.clientY - r.top;
      dragHandle.setPointerCapture(e.pointerId);
    });
    dragHandle.addEventListener("pointermove", (e)=>{
      if(!dragging) return;
      const x = Math.max(4, Math.min(window.innerWidth - leg.offsetWidth - 4, e.clientX - ox));
      const y = Math.max(4, Math.min(window.innerHeight - leg.offsetHeight - 4, e.clientY - oy));
      leg.style.left = x + "px";
      leg.style.top = y + "px";
    });
    dragHandle.addEventListener("pointerup", ()=>{ dragging = false; });
  }

  // Hover value readout + live interactive legend editor (Min/Max, Colormap, Bands, Reverse)
  const bar = document.getElementById("legend-bar");
  const ticksEl = document.getElementById("legend-ticks");
  const hoverEl = document.getElementById("legend-hover");
  const editBox = document.getElementById("legend-edit");
  const origVmin = parseFloat(leg.dataset.vmin);
  const origVmax = parseFloat(leg.dataset.vmax);
  let curVmin = origVmin;
  let curVmax = origVmax;
  const origBarBg = bar ? bar.style.background : "";
  const origTicksHtml = ticksEl ? ticksEl.innerHTML : "";

  if(bar && hoverEl){
    bar.addEventListener("pointermove", (e)=>{
      if(!isFinite(curVmin) || !isFinite(curVmax)) return;
      const r = bar.getBoundingClientRect();
      const frac = Math.max(0, Math.min(1, 1.0 - (e.clientY - r.top) / Math.max(1, r.height)));
      const val = curVmin + frac * (curVmax - curVmin);
      hoverEl.textContent = "Value: " + val.toPrecision(4);
    });
    bar.addEventListener("pointerleave", ()=>{
      hoverEl.textContent = "Hover bar for value";
    });
  }

  // Built-in colormaps (0 = min -> 1 = max)
  const CMAPS = {
    viridis: [[68,1,84],[72,40,120],[62,74,137],[49,104,142],[38,130,142],[31,158,137],[53,183,121],[109,205,89],[180,222,44],[253,231,37]],
    jet:     [[0,0,131],[0,0,255],[0,128,255],[0,255,255],[128,255,128],[255,255,0],[255,128,0],[255,0,0],[128,0,0]],
    plasma:  [[13,8,135],[75,3,161],[125,3,168],[168,34,150],[203,70,121],[229,107,93],[248,148,65],[253,195,40],[240,249,33]],
    magma:   [[0,0,4],[28,16,68],[79,18,123],[129,37,129],[181,54,122],[229,80,100],[251,135,97],[254,194,135],[252,253,191]],
    inferno: [[0,0,4],[31,12,72],[85,15,109],[136,34,106],[186,54,85],[227,89,51],[249,140,10],[249,201,50],[252,255,164]],
    turbo:   [[48,18,59],[68,84,196],[44,150,238],[34,209,193],[110,244,116],[206,243,53],[254,186,56],[240,95,21],[122,4,3]],
    gray:    [[20,20,20],[128,128,128],[245,245,245]]
  };

  function hexToRgb(h){
    const m = /^#?([0-9a-f]{2})([0-9a-f]{2})([0-9a-f]{2})$/i.exec(h || "");
    return m ? [parseInt(m[1],16), parseInt(m[2],16), parseInt(m[3],16)] : [128,128,128];
  }

  // Extract original stops from DATA.legend so "Original" colormap can also be re-ranged
  const origStops = (function(){
    const L = DATA.legend || {};
    const st = L.stops || [];
    if(!st.length) return CMAPS.viridis;
    return st.map(s => hexToRgb(s.color));
  })();

  function sampleCmap(stops, t, rev, bands){
    let u = Math.max(0, Math.min(1, t));
    if(bands > 0) u = (Math.min(bands - 1, Math.floor(u * bands)) + 0.5) / bands;
    if(rev) u = 1.0 - u;
    const x = u * (stops.length - 1);
    const i0 = Math.min(stops.length - 2, Math.max(0, Math.floor(x)));
    const f = x - i0;
    const a = stops[i0], b = stops[i0 + 1];
    return [
      Math.round(a[0] + f * (b[0] - a[0])),
      Math.round(a[1] + f * (b[1] - a[1])),
      Math.round(a[2] + f * (b[2] - a[2]))
    ];
  }

  function formatNum(v){
    if(!isFinite(v)) return "";
    const a = Math.abs(v);
    if(a !== 0 && (a >= 1e5 || a < 1e-2)) return v.toExponential(3);
    return Number(v.toPrecision(5)).toString();
  }

  if(editBox){
    if(!scaArr && !lineScaArr){
      editBox.style.display = "none";
    } else {
      const inpMin = document.getElementById("le-min");
      const inpMax = document.getElementById("le-max");
      const selCmap = document.getElementById("le-cmap");
      const selBands = document.getElementById("le-bands");
      const chkRev = document.getElementById("le-rev");
      const btnApply = document.getElementById("le-apply");
      const btnResetLeg = document.getElementById("le-reset");

      function recolorArray(sArr, cArr, origCArr, buf, vmin, vmax, stops, rev, bands){
        if(!sArr || !buf) return;
        const span = (vmax > vmin) ? (vmax - vmin) : 1.0;
        for(let i = 0; i < sArr.length; i++){
          const v = sArr[i];
          const k = i * 4;
          if(!isFinite(v)){
            cArr[k]=origCArr[k]; cArr[k+1]=origCArr[k+1]; cArr[k+2]=origCArr[k+2]; cArr[k+3]=origCArr[k+3];
          } else {
            const rgb = sampleCmap(stops, (v - vmin) / span, rev, bands);
            cArr[k]=rgb[0]; cArr[k+1]=rgb[1]; cArr[k+2]=rgb[2]; cArr[k+3]=origCArr[k+3];
          }
        }
        gl.bindBuffer(gl.ARRAY_BUFFER, buf);
        gl.bufferSubData(gl.ARRAY_BUFFER, 0, cArr);
      }

      function applyLegend(){
        const vmin = parseFloat(inpMin.value);
        const vmax = parseFloat(inpMax.value);
        if(!isFinite(vmin) || !isFinite(vmax) || vmax <= vmin) return;
        curVmin = vmin;
        curVmax = vmax;
        const cmapKey = selCmap.value;
        const stops = (cmapKey === "original") ? origStops : (CMAPS[cmapKey] || CMAPS.viridis);
        const rev = !!chkRev.checked;
        const bands = parseInt(selBands.value, 10) || 0;

        recolorArray(scaArr, colArr, origColArr, bufCol, vmin, vmax, stops, rev, bands);
        recolorArray(lineScaArr, lineColArr, origLineColArr, bufLineCol, vmin, vmax, stops, rev, bands);

        if(bar){
          const parts = [];
          if(bands > 0){
            for(let i = 0; i < bands; i++){
              const p0 = (i / bands * 100).toFixed(2);
              const p1 = ((i + 1) / bands * 100).toFixed(2);
              const rgb = sampleCmap(stops, (i + 0.5) / bands, rev, bands);
              const c = "rgb(" + rgb[0] + "," + rgb[1] + "," + rgb[2] + ")";
              parts.push(c + " " + p0 + "%, " + c + " " + p1 + "%");
            }
          } else {
            const ns = 32;
            for(let i = 0; i < ns; i++){
              const t = i / (ns - 1);
              const rgb = sampleCmap(stops, t, rev, 0);
              parts.push("rgb(" + rgb[0] + "," + rgb[1] + "," + rgb[2] + ") " + (t * 100).toFixed(1) + "%");
            }
          }
          bar.style.background = "linear-gradient(to top, " + parts.join(", ") + ")";
        }
        if(ticksEl){
          const nticks = (DATA.legend && DATA.legend.nlabels) ? Math.max(2, DATA.legend.nlabels) : 7;
          let htmlTicks = "";
          for(let i = 0; i < nticks; i++){
            const val = vmax - (i / (nticks - 1)) * (vmax - vmin);
            htmlTicks += "<span>" + formatNum(val) + "</span>";
          }
          ticksEl.innerHTML = htmlTicks;
        }
        render();
      }

      function resetLegend(){
        curVmin = origVmin;
        curVmax = origVmax;
        if(isFinite(origVmin)) inpMin.value = formatNum(origVmin);
        if(isFinite(origVmax)) inpMax.value = formatNum(origVmax);
        selCmap.value = "original";
        selBands.value = "0";
        chkRev.checked = false;
        colArr.set(origColArr);
        if(bufCol){ gl.bindBuffer(gl.ARRAY_BUFFER, bufCol); gl.bufferSubData(gl.ARRAY_BUFFER, 0, colArr); }
        lineColArr.set(origLineColArr);
        if(bufLineCol){ gl.bindBuffer(gl.ARRAY_BUFFER, bufLineCol); gl.bufferSubData(gl.ARRAY_BUFFER, 0, lineColArr); }
        if(bar) bar.style.background = origBarBg;
        if(ticksEl) ticksEl.innerHTML = origTicksHtml;
        render();
      }

      btnApply.addEventListener("click", applyLegend);
      btnResetLeg.addEventListener("click", resetLegend);
      selCmap.addEventListener("change", applyLegend);
      selBands.addEventListener("change", applyLegend);
      chkRev.addEventListener("change", applyLegend);
      [inpMin, inpMax].forEach(el => el.addEventListener("keydown", (e)=>{ if(e.key === "Enter") applyLegend(); }));
    }
  }
})();

resetCamera();
render();
})();
</script>
</body>
</html>
"""
