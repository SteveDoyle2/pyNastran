"""
ANSYS Mechanical-style Path Probe utilities (Qt-free).

Supports:
 - Start/End specified as Node IDs or XYZ coordinates
 - 2D plane-intersection along a projection direction ('2d')
 - 3D surface geodesic along mesh edges ('3d_geodesic')
 - 3D surface-projected line ('3d_project')
 - Nodal and centroidal fringe sampling (plus geometry-only when icase is None)
 - 3D VTK path visualization (polyline, start/end spheres, sample ticks, hover marker)
 - 2D Value-vs-Distance Matplotlib plotting and CSV export
"""
from __future__ import annotations
import csv
import heapq
from typing import Any, Optional, Sequence, TYPE_CHECKING

import numpy as np

from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkCommonCore import vtkIdList, vtkPoints
from vtkmodules.vtkCommonDataModel import (
    vtkCellArray, vtkGenericCell, vtkPlane, vtkPolyData, vtkPolyLine, vtkVertex,
)
from vtkmodules.vtkFiltersCore import vtkCleanPolyData, vtkCutter
from vtkmodules.vtkFiltersGeneral import vtkOBBTree
from vtkmodules.vtkFiltersGeometry import vtkDataSetSurfaceFilter
from vtkmodules.vtkFiltersSources import vtkSphereSource
from vtkmodules.vtkCommonDataModel import vtkCellLocator
from vtkmodules.vtkRenderingCore import vtkActor, vtkPolyDataMapper, vtkProp

try:
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import dijkstra as _scipy_dijkstra
    HAS_SCIPY = True
except ImportError:  # pragma: no cover
    HAS_SCIPY = False

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow


PATH_MODES = ('2d', '3d_geodesic', '3d_project')

_AXIS_MAP = {
    'x': np.array([1.0, 0.0, 0.0], dtype='float64'),
    '+x': np.array([1.0, 0.0, 0.0], dtype='float64'),
    '-x': np.array([-1.0, 0.0, 0.0], dtype='float64'),
    'y': np.array([0.0, 1.0, 0.0], dtype='float64'),
    '+y': np.array([0.0, 1.0, 0.0], dtype='float64'),
    '-y': np.array([0.0, -1.0, 0.0], dtype='float64'),
    'z': np.array([0.0, 0.0, 1.0], dtype='float64'),
    '+z': np.array([0.0, 0.0, 1.0], dtype='float64'),
    '-z': np.array([0.0, 0.0, -1.0], dtype='float64'),
}


def _get_grid_xyz(gui: MainWindow) -> np.ndarray:
    """Returns the active (possibly deformed) (nnodes, 3) float64 coordinates from gui.grid."""
    pts = gui.grid.GetPoints()
    if pts is None or pts.GetNumberOfPoints() == 0:
        raise ValueError('Model grid has no points.')
    return np.asarray(vtk_to_numpy(pts.GetData()), dtype='float64')


def _lookup_node_index(gui: MainWindow, node_id: int) -> int:
    """Looks up the 0-based grid point index for a model Node ID."""
    node_ids = np.asarray(gui.node_ids)
    matches = np.where(node_ids == int(node_id))[0]
    if len(matches) == 0:
        raise ValueError(f'Node ID {node_id} not found in model.')
    return int(matches[0])


def _resolve_endpoint(
    gui: MainWindow,
    point: Any,
    grid_xyz: np.ndarray,
    is_node: Optional[bool] = None,
) -> tuple[np.ndarray, Optional[int]]:
    """
    Resolves a start/end specification into (xyz, orig_point_index_or_None).

    Accepts:
     - int / np.integer -> Node ID (unless is_node is False)
     - 3-element sequence -> XYZ coordinate (unless is_node is True)
     - dict {'node_id': int} or {'xyz': [x, y, z]}
    """
    if isinstance(point, dict):
        if 'node_id' in point:
            idx = _lookup_node_index(gui, int(point['node_id']))
            return grid_xyz[idx].copy(), idx
        if 'xyz' in point:
            xyz = np.asarray(point['xyz'], dtype='float64').ravel()
            if xyz.shape != (3,):
                raise ValueError(f"Expected 3-element 'xyz', got shape {xyz.shape}")
            return xyz, None
        raise ValueError(f"Endpoint dict must contain 'node_id' or 'xyz'; got {point!r}")

    if is_node is True:
        idx = _lookup_node_index(gui, int(point))
        return grid_xyz[idx].copy(), idx

    if is_node is None and isinstance(point, (int, np.integer)):
        idx = _lookup_node_index(gui, int(point))
        return grid_xyz[idx].copy(), idx

    xyz = np.asarray(point, dtype='float64').ravel()
    if xyz.shape != (3,):
        raise ValueError(f'Expected Node ID (int) or 3-element XYZ; got {point!r}')
    if not np.all(np.isfinite(xyz)):
        raise ValueError(f'Endpoint XYZ must be finite; got {xyz!r}')
    return xyz, None


def _resolve_projection_dir(
    gui: MainWindow,
    projection_dir: Optional[Sequence[float] | str],
) -> np.ndarray:
    """
    Resolves projection_dir into a unit 3-vector.

    If projection_dir is None, uses the active camera view direction
    (focal_point - position) from gui.rend.GetActiveCamera().
    """
    if projection_dir is None:
        vec = None
        rend = getattr(gui, 'rend', None)
        if rend is not None:
            cam = rend.GetActiveCamera()
            if cam is not None:
                fp = np.asarray(cam.GetFocalPoint(), dtype='float64')
                pos = np.asarray(cam.GetPosition(), dtype='float64')
                diff = fp - pos
                norm = float(np.linalg.norm(diff))
                if norm > 1e-12:
                    vec = diff / norm
        if vec is None:
            vec = np.array([0.0, 0.0, -1.0], dtype='float64')
        return vec

    if isinstance(projection_dir, str):
        key = projection_dir.strip().lower()
        if key in _AXIS_MAP:
            return _AXIS_MAP[key].copy()
        parts = [p.strip() for p in key.replace(',', ' ').split() if p.strip()]
        if len(parts) == 3:
            vec = np.array([float(p) for p in parts], dtype='float64')
        else:
            raise ValueError(f'Invalid projection_dir string: {projection_dir!r}')
    else:
        vec = np.asarray(projection_dir, dtype='float64').ravel()
        if vec.shape != (3,):
            raise ValueError(f'projection_dir must be a 3-vector; got {projection_dir!r}')

    norm = float(np.linalg.norm(vec))
    if not np.isfinite(norm) or norm < 1e-12:
        raise ValueError(f'projection_dir must be non-zero and finite; got {projection_dir!r}')
    return vec / norm


def _orthogonal_fallback(d_unit: np.ndarray) -> np.ndarray:
    """Returns a global coordinate axis most perpendicular to unit vector d_unit."""
    axes = (
        np.array([1.0, 0.0, 0.0], dtype='float64'),
        np.array([0.0, 1.0, 0.0], dtype='float64'),
        np.array([0.0, 0.0, 1.0], dtype='float64'),
    )
    return min(axes, key=lambda a: abs(float(np.dot(a, d_unit))))


def _extract_surface(gui: MainWindow) -> vtkPolyData:
    """Extracts the visible surface vtkPolyData preserving original point and cell IDs."""
    mapper = getattr(gui, 'grid_mapper', None)
    dataset = mapper.GetInput() if (mapper is not None and mapper.GetInput() is not None) else gui.grid
    if dataset is None:
        raise ValueError('No VTK dataset available on GUI.')

    surf_filter = vtkDataSetSurfaceFilter()
    surf_filter.SetInputData(dataset)
    surf_filter.PassThroughPointIdsOn()
    surf_filter.PassThroughCellIdsOn()
    surf_filter.Update()
    surface = surf_filter.GetOutput()
    if surface is None or surface.GetNumberOfPoints() == 0 or surface.GetNumberOfCells() == 0:
        raise ValueError('Extracted surface mesh is empty.')
    return surface


def _surface_diag(surface: vtkPolyData) -> float:
    """Returns the bounding-box diagonal length of a vtkPolyData."""
    b = surface.GetBounds()
    dx = b[1] - b[0]
    dy = b[3] - b[2]
    dz = b[5] - b[4]
    diag = float(np.sqrt(dx * dx + dy * dy + dz * dz))
    return diag if diag > 1e-12 else 1.0


def _cumulative_arclength(pts: np.ndarray) -> np.ndarray:
    """Computes cumulative Euclidean arc-length along an (N, 3) polyline."""
    n = len(pts)
    if n == 0:
        return np.zeros(0, dtype='float64')
    if n == 1:
        return np.zeros(1, dtype='float64')
    seg = np.linalg.norm(np.diff(pts, axis=0), axis=1)
    s = np.empty(n, dtype='float64')
    s[0] = 0.0
    np.cumsum(seg, out=s[1:])
    return s


def _resample_polyline(pts: np.ndarray, npoints: Optional[int]) -> tuple[np.ndarray, np.ndarray]:
    """
    Resamples an (M, 3) polyline uniformly by arc-length to npoints.

    Returns (resampled_pts, distances).
    If npoints is None or <= 0, returns the original points and their arc-lengths.
    """
    s = _cumulative_arclength(pts)
    if npoints is None or npoints <= 0 or len(pts) < 2 or s[-1] <= 1e-15:
        return pts.copy(), s

    n_out = max(2, int(npoints))
    s_new = np.linspace(0.0, s[-1], n_out)
    out = np.empty((n_out, 3), dtype='float64')
    for axis in range(3):
        out[:, axis] = np.interp(s_new, s, pts[:, axis])
    return out, s_new


def _dijkstra_shortest_path(
    n_nodes: int,
    edges_u: np.ndarray,
    edges_v: np.ndarray,
    weights: np.ndarray,
    source: int,
    target: int,
) -> tuple[float, list[int]]:
    """
    Finds the shortest path from source to target in an undirected weighted graph.

    Uses scipy.sparse.csgraph.dijkstra when available, falling back to heapq.
    Returns (total_distance, [v0, ..., vk]). If unreachable, returns (inf, []).
    """
    if source == target:
        return 0.0, [source]

    if HAS_SCIPY and len(edges_u) > 0:
        row = np.concatenate([edges_u, edges_v])
        col = np.concatenate([edges_v, edges_u])
        data = np.concatenate([weights, weights])
        graph = csr_matrix((data, (row, col)), shape=(n_nodes, n_nodes))
        dist_arr, predecessors = _scipy_dijkstra(
            graph, directed=False, indices=source, return_predecessors=True,
        )
        total = float(dist_arr[target])
        if not np.isfinite(total):
            return float('inf'), []
        path = []
        cur = int(target)
        while cur != -9999 and cur != source:
            path.append(cur)
            cur = int(predecessors[cur])
        if cur != source:
            return float('inf'), []
        path.append(source)
        path.reverse()
        return total, path

    # Pure-Python heapq fallback
    adj: list[list[tuple[int, float]]] = [[] for _ in range(n_nodes)]
    for u, v, w in zip(edges_u.tolist(), edges_v.tolist(), weights.tolist()):
        adj[u].append((v, w))
        adj[v].append((u, w))

    dist = [float('inf')] * n_nodes
    prev = [-1] * n_nodes
    dist[source] = 0.0
    heap: list[tuple[float, int]] = [(0.0, source)]
    while heap:
        d, u = heapq.heappop(heap)
        if d > dist[u]:
            continue
        if u == target:
            break
        for v, w in adj[u]:
            nd = d + w
            if nd < dist[v]:
                dist[v] = nd
                prev[v] = u
                heapq.heappush(heap, (nd, v))

    if not np.isfinite(dist[target]):
        return float('inf'), []
    path = []
    cur = target
    while cur != -1:
        path.append(cur)
        if cur == source:
            break
        cur = prev[cur]
    if not path or path[-1] != source:
        return float('inf'), []
    path.reverse()
    return dist[target], path


def _connected_components(n_nodes: int, edges_u: np.ndarray, edges_v: np.ndarray) -> list[list[int]]:
    """Finds connected components of an undirected graph."""
    adj: list[list[int]] = [[] for _ in range(n_nodes)]
    for u, v in zip(edges_u.tolist(), edges_v.tolist()):
        adj[u].append(v)
        adj[v].append(u)

    visited = [False] * n_nodes
    components: list[list[int]] = []
    for start in range(n_nodes):
        if visited[start] or not adj[start]:
            continue
        comp: list[int] = []
        stack = [start]
        visited[start] = True
        while stack:
            u = stack.pop()
            comp.append(u)
            for v in adj[u]:
                if not visited[v]:
                    visited[v] = True
                    stack.append(v)
        components.append(comp)
    return components


def _extract_surface_edges(surface: vtkPolyData) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Extracts surface vertex coordinates and undirected mesh edges with Euclidean weights.

    Returns (pts, edges_u, edges_v, weights).
    """
    pts = np.asarray(vtk_to_numpy(surface.GetPoints().GetData()), dtype='float64')
    u_list: list[int] = []
    v_list: list[int] = []

    def _add_cell_array(cell_array: vtkCellArray, closed: bool) -> None:
        if cell_array is None or cell_array.GetNumberOfCells() == 0:
            return
        offsets = vtk_to_numpy(cell_array.GetOffsetsArray()).astype('int64')
        conn = vtk_to_numpy(cell_array.GetConnectivityArray()).astype('int64')
        for ic in range(len(offsets) - 1):
            a = offsets[ic]
            b = offsets[ic + 1]
            m = b - a
            if m < 2:
                continue
            cell_pts = conn[a:b]
            for k in range(m - 1):
                p0 = int(cell_pts[k])
                p1 = int(cell_pts[k + 1])
                if p0 != p1:
                    u_list.append(p0)
                    v_list.append(p1)
            if closed and m >= 3:
                p0 = int(cell_pts[-1])
                p1 = int(cell_pts[0])
                if p0 != p1:
                    u_list.append(p0)
                    v_list.append(p1)

    _add_cell_array(surface.GetPolys(), closed=True)
    _add_cell_array(surface.GetLines(), closed=False)

    # Triangle strips if present
    strips = surface.GetStrips()
    if strips is not None and strips.GetNumberOfCells() > 0:
        offsets = vtk_to_numpy(strips.GetOffsetsArray()).astype('int64')
        conn = vtk_to_numpy(strips.GetConnectivityArray()).astype('int64')
        for ic in range(len(offsets) - 1):
            cell_pts = conn[offsets[ic]:offsets[ic + 1]]
            for k in range(len(cell_pts) - 2):
                tri = (int(cell_pts[k]), int(cell_pts[k + 1]), int(cell_pts[k + 2]))
                for p0, p1 in ((tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])):
                    if p0 != p1:
                        u_list.append(p0)
                        v_list.append(p1)

    if not u_list:
        empty_i = np.zeros(0, dtype='int64')
        empty_f = np.zeros(0, dtype='float64')
        return pts, empty_i, empty_i, empty_f

    u_arr = np.asarray(u_list, dtype='int64')
    v_arr = np.asarray(v_list, dtype='int64')
    # Canonicalize undirected edges and deduplicate
    lo = np.minimum(u_arr, v_arr)
    hi = np.maximum(u_arr, v_arr)
    n_pts = len(pts)
    keys = lo * n_pts + hi
    _, unique_idx = np.unique(keys, return_index=True)
    edges_u = lo[unique_idx]
    edges_v = hi[unique_idx]
    weights = np.linalg.norm(pts[edges_u] - pts[edges_v], axis=1)
    return pts, edges_u, edges_v, weights


def _probe_2d_plane_cut(
    surface: vtkPolyData,
    start_xyz: np.ndarray,
    end_xyz: np.ndarray,
    proj: np.ndarray,
    npoints: Optional[int],
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Slices the surface with a plane containing (start_xyz, end_xyz) parallel to proj,
    disambiguates multiple sheets/loops, orders from start to end, and resamples.

    Returns (xyz_pts, distances, proj_used).
    """
    d = end_xyz - start_xyz
    d_norm = float(np.linalg.norm(d))
    if d_norm < 1e-12:
        pts = start_xyz[None, :].copy()
        return pts, np.zeros(1, dtype='float64'), proj

    d_unit = d / d_norm
    normal = np.cross(d_unit, proj)
    n_norm = float(np.linalg.norm(normal))
    if n_norm < 1e-10:
        proj = _orthogonal_fallback(d_unit)
        normal = np.cross(d_unit, proj)
        n_norm = float(np.linalg.norm(normal))
    normal /= n_norm

    plane = vtkPlane()
    plane.SetOrigin(float(start_xyz[0]), float(start_xyz[1]), float(start_xyz[2]))
    plane.SetNormal(float(normal[0]), float(normal[1]), float(normal[2]))

    cutter = vtkCutter()
    cutter.SetCutFunction(plane)
    cutter.SetInputData(surface)
    cutter.Update()
    cut_poly = cutter.GetOutput()
    if cut_poly is None or cut_poly.GetNumberOfPoints() == 0 or cut_poly.GetNumberOfCells() == 0:
        raise ValueError('2D cutting plane did not intersect the model surface.')

    diag = _surface_diag(surface)
    cleaner = vtkCleanPolyData()
    cleaner.SetInputData(cut_poly)
    cleaner.ToleranceIsAbsoluteOn()
    cleaner.SetAbsoluteTolerance(1e-6 * diag)
    cleaner.Update()
    cleaned = cleaner.GetOutput()

    pts, edges_u, edges_v, weights = _extract_surface_edges(cleaned)
    if len(edges_u) == 0:
        raise ValueError('2D cutting plane produced no connected line segments.')

    components = _connected_components(len(pts), edges_u, edges_v)
    if not components:
        raise ValueError('2D cutting plane produced no connected branches.')

    tol = 1e-4 * diag
    best_key: Optional[tuple[float, float, float]] = None
    best_path_pts: Optional[np.ndarray] = None

    for comp in components:
        comp_arr = np.asarray(comp, dtype='int64')
        comp_pts = pts[comp_arr]

        d_start = np.linalg.norm(comp_pts - start_xyz[None, :], axis=1)
        d_end = np.linalg.norm(comp_pts - end_xyz[None, :], axis=1)

        # Tie-break equidistant snaps by front-most along projection_dir (smallest dot(p, proj))
        proj_dots = comp_pts @ proj
        min_ds = float(d_start.min())
        cand_s = np.where(d_start <= min_ds + tol)[0]
        u_local = int(cand_s[int(np.argmin(proj_dots[cand_s]))])
        u_node = int(comp_arr[u_local])

        min_de = float(d_end.min())
        cand_e = np.where(d_end <= min_de + tol)[0]
        v_local = int(cand_e[int(np.argmin(proj_dots[cand_e]))])
        v_node = int(comp_arr[v_local])

        path_len, path_ids = _dijkstra_shortest_path(
            len(pts), edges_u, edges_v, weights, u_node, v_node,
        )
        if not path_ids:
            continue

        # Check for symmetric closed-loop tie (e.g., 180 deg apart on a cylinder)
        if len(path_ids) >= 3:
            mid_idx = len(path_ids) // 2
            rem_a = min(path_ids[mid_idx - 1], path_ids[mid_idx])
            rem_b = max(path_ids[mid_idx - 1], path_ids[mid_idx])
            keep_mask = ~((edges_u == rem_a) & (edges_v == rem_b))
            alt_len, alt_ids = _dijkstra_shortest_path(
                len(pts), edges_u[keep_mask], edges_v[keep_mask], weights[keep_mask],
                u_node, v_node,
            )
            if alt_ids and abs(alt_len - path_len) <= 0.01 * max(path_len, tol):
                dot_primary = float(np.mean(pts[path_ids] @ proj))
                dot_alt = float(np.mean(pts[alt_ids] @ proj))
                if dot_alt < dot_primary:
                    path_len, path_ids = alt_len, alt_ids

        dist_score = float(d_start[u_local] + d_end[v_local])
        # Quantize dist_score by tol so tied sheets break cleanly on projection_dir
        dist_bucket = round(dist_score / max(tol, 1e-12)) * max(tol, 1e-12)
        mean_proj = float(np.mean(pts[path_ids] @ proj))
        key = (dist_bucket, mean_proj, path_len)
        if best_key is None or key < best_key:
            best_key = key
            best_path_pts = pts[path_ids]

    if best_path_pts is None:
        raise ValueError('Failed to extract a valid 2D cut path between start and end.')

    xyz_out, distances = _resample_polyline(best_path_pts, npoints)
    return xyz_out, distances, proj


def _probe_3d_geodesic(
    surface: vtkPolyData,
    start_xyz: np.ndarray,
    end_xyz: np.ndarray,
    start_orig_idx: Optional[int],
    end_orig_idx: Optional[int],
    npoints: Optional[int],
) -> tuple[np.ndarray, np.ndarray]:
    """
    Computes the shortest path along surface mesh edges using Dijkstra.

    Returns (xyz_pts, distances).
    """
    pts, edges_u, edges_v, weights = _extract_surface_edges(surface)
    if len(edges_u) == 0:
        raise ValueError('Surface mesh has no edges for 3D geodesic path.')

    orig_pt_arr = surface.GetPointData().GetArray('vtkOriginalPointIds')
    orig_pt_ids = vtk_to_numpy(orig_pt_arr) if orig_pt_arr is not None else None

    def _find_surface_vertex(target_xyz: np.ndarray, orig_idx: Optional[int]) -> int:
        if orig_idx is not None and orig_pt_ids is not None:
            hits = np.where(orig_pt_ids == orig_idx)[0]
            if len(hits) > 0:
                return int(hits[0])
        dists = np.linalg.norm(pts - target_xyz[None, :], axis=1)
        return int(np.argmin(dists))

    start_v = _find_surface_vertex(start_xyz, start_orig_idx)
    end_v = _find_surface_vertex(end_xyz, end_orig_idx)

    total_len, path_ids = _dijkstra_shortest_path(
        len(pts), edges_u, edges_v, weights, start_v, end_v,
    )
    if not path_ids or not np.isfinite(total_len):
        raise ValueError('No connected surface mesh path found between start and end.')

    path_pts = pts[path_ids]
    xyz_out, distances = _resample_polyline(path_pts, npoints)
    return xyz_out, distances


def _probe_3d_project(
    surface: vtkPolyData,
    start_xyz: np.ndarray,
    end_xyz: np.ndarray,
    proj: Optional[np.ndarray],
    npoints: int,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Projects a straight line from start_xyz to end_xyz onto the surface.

    When proj is provided, ray-casts along +/-proj via vtkOBBTree (picking the
    intersection closest to the line point, tie-breaking front-most along proj),
    falling back to vtkCellLocator.FindClosestPoint when a ray misses.
    When proj is None, projects every point via vtkCellLocator.FindClosestPoint.
    """
    n_out = max(2, int(npoints) if (npoints is not None and npoints > 0) else 50)
    t = np.linspace(0.0, 1.0, n_out)
    line_pts = start_xyz[None, :] + t[:, None] * (end_xyz - start_xyz)[None, :]

    cell_locator = vtkCellLocator()
    cell_locator.SetDataSet(surface)
    cell_locator.BuildLocator()

    obb = None
    diag = _surface_diag(surface)
    ray_len = 2.0 * diag
    tol = 1e-4 * diag
    if proj is not None:
        obb = vtkOBBTree()
        obb.SetDataSet(surface)
        obb.BuildLocator()

    projected = np.empty((n_out, 3), dtype='float64')
    generic_cell = vtkGenericCell()
    closest_pt = [0.0, 0.0, 0.0]
    cell_id = vtkIdList()  # unused placeholder; use reference via mutable wrapper below
    del cell_id

    for k in range(n_out):
        p = line_pts[k]
        hit_pt = None
        if obb is not None and proj is not None:
            p1 = p - ray_len * proj
            p2 = p + ray_len * proj
            hit_pts_vtk = vtkPoints()
            hit_cells_vtk = vtkIdList()
            obb.IntersectWithLine(
                (float(p1[0]), float(p1[1]), float(p1[2])),
                (float(p2[0]), float(p2[1]), float(p2[2])),
                hit_pts_vtk,
                hit_cells_vtk,
            )
            nhits = hit_pts_vtk.GetNumberOfPoints()
            if nhits > 0:
                hits = np.array([hit_pts_vtk.GetPoint(j) for j in range(nhits)], dtype='float64')
                dists = np.linalg.norm(hits - p[None, :], axis=1)
                min_d = float(dists.min())
                cands = np.where(dists <= min_d + tol)[0]
                if len(cands) == 1:
                    hit_pt = hits[cands[0]]
                else:
                    dots = hits[cands] @ proj
                    hit_pt = hits[cands[int(np.argmin(dots))]]

        if hit_pt is None:
            from vtkmodules.vtkCommonCore import reference
            cid_ref = reference(0)
            sub_ref = reference(0)
            d2_ref = reference(0.0)
            cell_locator.FindClosestPoint(
                (float(p[0]), float(p[1]), float(p[2])),
                closest_pt,
                generic_cell,
                cid_ref,
                sub_ref,
                d2_ref,
            )
            hit_pt = np.array(closest_pt, dtype='float64')

        projected[k] = hit_pt

    distances = _cumulative_arclength(projected)
    return projected, distances


def _sample_fringe(
    gui: MainWindow,
    surface: vtkPolyData,
    xyz_pts: np.ndarray,
    icase: Optional[int | str],
) -> tuple[Optional[int], str, Optional[str], list[Optional[float]]]:
    """
    Samples a nodal or centroidal fringe result at each (x, y, z) on surface.

    Returns (icase_used, title, location, values).
    """
    icase_used: Optional[int]
    if icase is None:
        cand = getattr(gui, 'icase_fringe', None)
        icase_used = int(cand) if (cand is not None and cand in gui.result_cases) else None
    elif isinstance(icase, str):
        from pyNastran.gui.headless_cases import find_case
        icase_used = int(find_case(gui, icase))
    else:
        icase_used = int(icase)
        if icase_used not in gui.result_cases:
            raise ValueError(f'icase={icase_used} not found in gui.result_cases.')

    n = len(xyz_pts)
    if icase_used is None:
        return None, '', None, [None] * n

    obj, (i, resname) = gui.result_cases[icase_used]
    title = str(obj.get_legend_title(i, resname))
    location = obj.get_location(i, resname)
    fringe_raw = obj.get_fringe_vector_result(i, resname)[0]
    if fringe_raw is None or location not in {'node', 'centroid'}:
        return icase_used, title, location, [None] * n

    fringe = np.asarray(fringe_raw).real.astype('float64')

    orig_pt_arr = surface.GetPointData().GetArray('vtkOriginalPointIds')
    orig_pt_ids = vtk_to_numpy(orig_pt_arr) if orig_pt_arr is not None else None
    orig_cell_arr = surface.GetCellData().GetArray('vtkOriginalCellIds')
    orig_cell_ids = vtk_to_numpy(orig_cell_arr) if orig_cell_arr is not None else None

    cell_locator = vtkCellLocator()
    cell_locator.SetDataSet(surface)
    cell_locator.BuildLocator()

    from vtkmodules.vtkCommonCore import reference
    generic_cell = vtkGenericCell()
    closest_pt = [0.0, 0.0, 0.0]
    closest_pt2 = [0.0, 0.0, 0.0]
    pcoords = [0.0, 0.0, 0.0]

    values: list[Optional[float]] = []
    for k in range(n):
        p = xyz_pts[k]
        cid_ref = reference(0)
        sub_ref = reference(0)
        d2_ref = reference(0.0)
        cell_locator.FindClosestPoint(
            (float(p[0]), float(p[1]), float(p[2])),
            closest_pt,
            generic_cell,
            cid_ref,
            sub_ref,
            d2_ref,
        )
        cid = int(cid_ref.get())
        if cid < 0:
            values.append(None)
            continue

        if location == 'centroid':
            orig_cid = int(orig_cell_ids[cid]) if orig_cell_ids is not None else cid
            if 0 <= orig_cid < len(fringe):
                val = float(fringe[orig_cid])
                values.append(val if np.isfinite(val) else None)
            else:
                values.append(None)
        else:
            # location == 'node': interpolate with cell shape-function weights
            cell = surface.GetCell(cid)
            ncpts = cell.GetNumberOfPoints()
            weights = [0.0] * ncpts
            sub2_ref = reference(0)
            d2_eval_ref = reference(0.0)
            cell.EvaluatePosition(
                closest_pt, closest_pt2, sub2_ref, pcoords, d2_eval_ref, weights,
            )
            w_sum = 0.0
            v_sum = 0.0
            for j in range(ncpts):
                w = float(weights[j])
                if abs(w) < 1e-12:
                    continue
                spid = int(cell.GetPointId(j))
                opid = int(orig_pt_ids[spid]) if orig_pt_ids is not None else spid
                if 0 <= opid < len(fringe):
                    fv = float(fringe[opid])
                    if np.isfinite(fv):
                        v_sum += w * fv
                        w_sum += w
            if w_sum > 1e-12:
                values.append(float(v_sum / w_sum))
            else:
                values.append(None)

    return icase_used, title, location, values


def write_path_probe_csv(result: dict[str, Any], csv_filename: str) -> None:
    """Writes path probe results to a CSV file with columns: distance,x,y,z,value."""
    distances = result['distances']
    xyz = result['xyz']
    values = result['values']
    with open(csv_filename, 'w', newline='', encoding='utf-8') as f:
        writer = csv.writer(f)
        writer.writerow(['distance', 'x', 'y', 'z', 'value'])
        for s, pt, val in zip(distances, xyz, values):
            val_str = '' if val is None else f'{val:.10g}'
            writer.writerow([f'{s:.10g}', f'{pt[0]:.10g}', f'{pt[1]:.10g}', f'{pt[2]:.10g}', val_str])


def probe_path(
    gui: MainWindow,
    start: Any,
    end: Any,
    icase: Optional[int | str] = None,
    mode: str = '3d_geodesic',
    projection_dir: Optional[Sequence[float] | str] = None,
    npoints: int = 50,
    start_is_node: Optional[bool] = None,
    end_is_node: Optional[bool] = None,
    csv_filename: Optional[str] = None,
    plot_filename: Optional[str] = None,
) -> dict[str, Any]:
    """
    Probes a fringe result along a 2D or 3D surface path between start and end.

    Parameters
    ----------
    gui : MainWindow
        Active pyNastran GUI (interactive or headless).
    start, end : int | Sequence[float] | dict
        Node ID (int), 3-element XYZ coordinate, or {'node_id': int} / {'xyz': [x, y, z]}.
    icase : int | str | None; default=None
        Result case to sample. If None, uses gui.icase_fringe (or geometry-only if none).
    mode : {'2d', '3d_geodesic', '3d_project'}; default='3d_geodesic'
        Path construction mode.
    projection_dir : Sequence[float] | str | None; default=None
        Projection direction for '2d' (defaults to camera view) and '3d_project'
        (defaults to closest-point projection when None).
    npoints : int; default=50
        Number of sample points along the path.
    start_is_node, end_is_node : bool | None; default=None
        Explicitly force Node ID (True) or XYZ (False) interpretation.
    csv_filename : str | None; default=None
        If provided, writes CSV (distance, x, y, z, value).
    plot_filename : str | None; default=None
        If provided, saves a 2D Value-vs-Distance PNG plot.

    Returns
    -------
    result : dict[str, Any]
        JSON-serializable dictionary of path geometry, distances, and sampled values.
    """
    mode_norm = str(mode).strip().lower()
    if mode_norm not in PATH_MODES:
        raise ValueError(f'Unknown mode={mode!r}; expected one of {PATH_MODES}')

    grid_xyz = _get_grid_xyz(gui)
    start_xyz, start_orig_idx = _resolve_endpoint(gui, start, grid_xyz, is_node=start_is_node)
    end_xyz, end_orig_idx = _resolve_endpoint(gui, end, grid_xyz, is_node=end_is_node)
    surface = _extract_surface(gui)

    proj_used: Optional[np.ndarray] = None
    if mode_norm == '2d':
        proj_init = _resolve_projection_dir(gui, projection_dir)
        xyz_pts, distances, proj_used = _probe_2d_plane_cut(
            surface, start_xyz, end_xyz, proj_init, npoints,
        )
    elif mode_norm == '3d_geodesic':
        xyz_pts, distances = _probe_3d_geodesic(
            surface, start_xyz, end_xyz, start_orig_idx, end_orig_idx, npoints,
        )
    else:  # '3d_project'
        if projection_dir is not None:
            proj_used = _resolve_projection_dir(gui, projection_dir)
        xyz_pts, distances = _probe_3d_project(
            surface, start_xyz, end_xyz, proj_used, npoints,
        )

    icase_used, title, location, values = _sample_fringe(gui, surface, xyz_pts, icase)

    finite_pairs = [(float(s), float(v)) for s, v in zip(distances, values) if v is not None and np.isfinite(v)]
    if finite_pairs:
        min_s, min_v = min(finite_pairs, key=lambda pair: pair[1])
        max_s, max_v = max(finite_pairs, key=lambda pair: pair[1])
    else:
        min_v = max_v = min_s = max_s = None

    total_length = float(distances[-1]) if len(distances) > 0 else 0.0
    result: dict[str, Any] = {
        'mode': mode_norm,
        'icase': icase_used,
        'title': title,
        'location': location,
        'start_xyz': [float(c) for c in start_xyz],
        'end_xyz': [float(c) for c in end_xyz],
        'projection_dir': [float(c) for c in proj_used] if proj_used is not None else None,
        'npoints': int(len(distances)),
        'total_length': total_length,
        'distances': [float(s) for s in distances],
        'xyz': [[float(c) for c in pt] for pt in xyz_pts],
        'values': values,
        'min': min_v,
        'max': max_v,
        'min_distance': min_s,
        'max_distance': max_s,
    }

    if csv_filename:
        write_path_probe_csv(result, csv_filename)
    if plot_filename:
        plot_path_probe(result, filename=plot_filename)

    return result


def _make_sphere_actor(
    xyz: Sequence[float],
    radius: float,
    color: tuple[float, float, float],
) -> vtkActor:
    """Creates a VTK sphere actor at xyz."""
    sphere = vtkSphereSource()
    sphere.SetCenter(float(xyz[0]), float(xyz[1]), float(xyz[2]))
    sphere.SetRadius(float(radius))
    sphere.SetThetaResolution(16)
    sphere.SetPhiResolution(16)
    sphere.Update()

    mapper = vtkPolyDataMapper()
    mapper.SetInputConnection(sphere.GetOutputPort())

    actor = vtkActor()
    actor.SetMapper(mapper)
    prop = actor.GetProperty()
    prop.SetColor(float(color[0]), float(color[1]), float(color[2]))
    prop.SetLighting(False)
    return actor


def create_hover_marker_actor(
    xyz: Sequence[float],
    radius: float,
    color: tuple[float, float, float] = (1.0, 0.9, 0.0),
) -> vtkActor:
    """Creates a 3D highlight sphere actor for plot-hover synchronization."""
    return _make_sphere_actor(xyz, radius=radius, color=color)


def draw_path_probe(
    gui: MainWindow,
    result: dict[str, Any],
    color: tuple[float, float, float] = (1.0, 0.0, 1.0),
    line_width: float = 4.0,
    show_endpoints: bool = True,
    show_ticks: bool = True,
) -> list[vtkProp]:
    """
    Draws the 3D path polyline, optional start/end spheres, and optional sample ticks on gui.rend.

    Returns the list of created vtkProp actors for clean removal.
    """
    xyz_list = result.get('xyz', [])
    if not xyz_list:
        return []

    xyz = np.asarray(xyz_list, dtype='float64')
    n = len(xyz)
    actors: list[vtkProp] = []

    # Polyline actor
    vtk_pts = vtkPoints()
    vtk_pts.SetNumberOfPoints(n)
    for k in range(n):
        vtk_pts.SetPoint(k, float(xyz[k, 0]), float(xyz[k, 1]), float(xyz[k, 2]))

    polyline = vtkPolyLine()
    polyline.GetPointIds().SetNumberOfIds(n)
    for k in range(n):
        polyline.GetPointIds().SetId(k, k)

    cells = vtkCellArray()
    cells.InsertNextCell(polyline)

    poly = vtkPolyData()
    poly.SetPoints(vtk_pts)
    poly.SetLines(cells)

    mapper = vtkPolyDataMapper()
    mapper.SetInputData(poly)

    line_actor = vtkActor()
    line_actor.SetMapper(mapper)
    line_prop = line_actor.GetProperty()
    line_prop.SetColor(float(color[0]), float(color[1]), float(color[2]))
    line_prop.SetLineWidth(float(line_width))
    line_prop.SetLighting(False)
    actors.append(line_actor)

    # Determine marker radius from path/model scale
    total_len = float(result.get('total_length', 0.0))
    model_diag = 1.0
    if getattr(gui, 'grid', None) is not None and gui.grid.GetNumberOfPoints() > 0:
        b = gui.grid.GetBounds()
        model_diag = float(np.sqrt((b[1] - b[0]) ** 2 + (b[3] - b[2]) ** 2 + (b[5] - b[4]) ** 2))
    radius = max(total_len * 0.015, model_diag * 0.008, 1e-4)

    if show_endpoints:
        # Green sphere at start, red sphere at end
        actors.append(_make_sphere_actor(xyz[0], radius=radius, color=(0.0, 0.85, 0.1)))
        actors.append(_make_sphere_actor(xyz[-1], radius=radius, color=(0.95, 0.15, 0.15)))

    if show_ticks and n > 2:
        verts = vtkCellArray()
        for k in range(n):
            v = vtkVertex()
            v.GetPointIds().SetId(0, k)
            verts.InsertNextCell(v)
        tick_poly = vtkPolyData()
        tick_poly.SetPoints(vtk_pts)
        tick_poly.SetVerts(verts)

        tick_mapper = vtkPolyDataMapper()
        tick_mapper.SetInputData(tick_poly)

        tick_actor = vtkActor()
        tick_actor.SetMapper(tick_mapper)
        tick_prop = tick_actor.GetProperty()
        tick_prop.SetColor(float(color[0]), float(color[1]), float(color[2]))
        tick_prop.SetPointSize(max(float(line_width) + 2.0, 6.0))
        tick_prop.RenderPointsAsSpheresOn()
        tick_prop.SetLighting(False)
        actors.append(tick_actor)

    rend = getattr(gui, 'rend', None)
    if rend is not None:
        for actor in actors:
            rend.AddActor(actor)
        interactor = getattr(gui, 'vtk_interactor', None)
        if interactor is not None:
            interactor.Render()
        else:
            rend.Render()

    return actors


def remove_path_probe_actors(
    gui: MainWindow,
    actors: Sequence[vtkProp],
    render: bool = True,
) -> None:
    """Removes path probe VTK actors from gui.rend."""
    if not actors:
        return
    rend = getattr(gui, 'rend', None)
    if rend is None:
        return
    for actor in actors:
        rend.RemoveActor(actor)
    if render:
        interactor = getattr(gui, 'vtk_interactor', None)
        if interactor is not None:
            interactor.Render()
        else:
            rend.Render()


def plot_path_probe(
    result: dict[str, Any],
    filename: Optional[str] = None,
    ax=None,
    show_min_max: bool = True,
):
    """
    Plots Value vs. Distance for a path probe result.

    Uses matplotlib.figure.Figure directly (no pyplot global state / zero figure leaks).
    If filename is provided, saves PNG and clears the created figure.
    Returns (fig, ax).
    """
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    created_fig = ax is None
    if created_fig:
        fig = Figure(figsize=(7.0, 4.0), dpi=120)
        FigureCanvasAgg(fig)
        ax = fig.add_subplot(111)
    else:
        fig = ax.figure
        ax.clear()

    distances = np.asarray(result.get('distances', []), dtype='float64')
    raw_vals = result.get('values', [])
    values = np.array([np.nan if v is None else float(v) for v in raw_vals], dtype='float64')

    title = result.get('title') or 'Value'
    mode = result.get('mode', '')

    if len(distances) > 0 and np.any(np.isfinite(values)):
        ax.plot(distances, values, '-o', markersize=3.5, linewidth=1.8, color='#1f77b4', label=title)
        if show_min_max and result.get('min') is not None and result.get('max') is not None:
            min_s = float(result['min_distance'])
            min_v = float(result['min'])
            max_s = float(result['max_distance'])
            max_v = float(result['max'])
            ax.plot([min_s], [min_v], 'v', color='#2ca02c', markersize=8, zorder=5,
                    label=f'Min: {min_v:.4g} @ {min_s:.4g}')
            ax.plot([max_s], [max_v], '^', color='#d62728', markersize=8, zorder=5,
                    label=f'Max: {max_v:.4g} @ {max_s:.4g}')
            ax.legend(loc='best', fontsize='small')
    else:
        ax.text(
            0.5, 0.5,
            f'Geometry-only path (length = {result.get("total_length", 0.0):.4g})',
            ha='center', va='center', transform=ax.transAxes,
        )

    ax.set_xlabel('Distance along path')
    ax.set_ylabel(title)
    plot_title = f'Path Probe ({mode})' + (f' - {title}' if result.get('title') else '')
    ax.set_title(plot_title)
    ax.grid(True, linestyle='--', alpha=0.4)

    if filename is not None:
        fig.tight_layout()
        fig.savefig(filename, dpi=150)
        if created_fig:
            fig.clear()

    return fig, ax
