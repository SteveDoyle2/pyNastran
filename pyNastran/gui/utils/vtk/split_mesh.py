"""
Splits a ``vtkUnstructuredGrid`` at averaging-domain boundaries (Property,
Material, Element Type, or per-element) by duplicating only boundary points.

This allows VTK to render discontinuous nodal fringes across property or
material boundaries (Patran-style averaging domain) while preserving the
exact cell count, cell types, and cell ordering of the source mesh.
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np
from vtkmodules.vtkCommonCore import vtkPoints, vtkUnsignedCharArray
from vtkmodules.vtkCommonDataModel import vtkCellArray, vtkUnstructuredGrid
from vtkmodules.util.numpy_support import numpy_to_vtk, vtk_to_numpy

from pyNastran.gui.utils.vtk.base_utils import get_cell_types_array, create_vtk_cell_array

PAIR_DTYPE = np.dtype([('p', '<i8'), ('d', '<i8')])


@dataclass
class SplitMesh:
    """
    A VTK unstructured grid split along an element-domain boundary.

    Attributes
    ----------
    ugrid : vtkUnstructuredGrid
        The split unstructured grid (same cells and cell order as source).
    split_to_orig_point : (n_split_points,) int64 np.ndarray
        Maps each split point index back to its original point index in the
        source grid.
    split_point_domain : (n_split_points,) int64 np.ndarray
        Domain ID of each split point.
    pair_keys : (n_split_points,) structured np.ndarray
        Sorted ``(orig_point_idx, domain_id)`` keys for O(n log n) scalar mapping.
    domain_name : str
        Canonical averaging domain name (e.g. 'By Property', 'By Material').
    """
    ugrid: vtkUnstructuredGrid
    split_to_orig_point: np.ndarray
    split_point_domain: np.ndarray
    pair_keys: np.ndarray
    domain_name: str = ''


def split_ugrid_by_domain(source_ugrid: vtkUnstructuredGrid,
                          cell_domain: np.ndarray,
                          domain_name: str='') -> SplitMesh:
    """
    Builds a split ``vtkUnstructuredGrid`` where points shared by cells with
    different domain IDs are duplicated once per distinct domain.

    Interior points (all incident cells share the same domain ID) are not
    duplicated.  Cell count, cell types, and cell order are preserved 1-to-1.

    Parameters
    ----------
    source_ugrid : vtkUnstructuredGrid
        The unsplit source mesh.
    cell_domain : (ncells,) int np.ndarray
        Integer domain ID for each cell (e.g., PID, MID, element type index,
        or cell/element ID for unaveraged results).
    domain_name : str; default=''
        Optional label stored on the returned ``SplitMesh``.

    Returns
    -------
    split_mesh : SplitMesh
    """
    ncells = source_ugrid.GetNumberOfCells()
    cell_domain = np.asarray(cell_domain, dtype='int64')
    if len(cell_domain) != ncells:
        raise ValueError(f'len(cell_domain)={len(cell_domain)} != ncells={ncells}')

    ugrid = vtkUnstructuredGrid()
    if ncells == 0:
        ugrid.SetPoints(vtkPoints())
        empty_i8 = np.zeros(0, dtype='int64')
        return SplitMesh(
            ugrid=ugrid,
            split_to_orig_point=empty_i8,
            split_point_domain=empty_i8,
            pair_keys=np.zeros(0, dtype=PAIR_DTYPE),
            domain_name=domain_name,
        )

    cells_in = source_ugrid.GetCells()
    offsets = np.asarray(vtk_to_numpy(cells_in.GetOffsetsArray()), dtype='int64')
    conn = np.asarray(vtk_to_numpy(cells_in.GetConnectivityArray()), dtype='int64')
    counts = np.diff(offsets)
    conn_domain = np.repeat(cell_domain, counts)

    pairs = np.empty(len(conn), dtype=PAIR_DTYPE)
    pairs['p'] = conn
    pairs['d'] = conn_domain
    unique_pairs, new_conn = np.unique(pairs, return_inverse=True)

    split_to_orig_point = unique_pairs['p'].copy()
    split_point_domain = unique_pairs['d'].copy()

    # Points
    src_pts = source_ugrid.GetPoints()
    orig_xyz = vtk_to_numpy(src_pts.GetData())
    split_xyz = np.ascontiguousarray(orig_xyz[split_to_orig_point])
    pts = vtkPoints()
    pts.SetData(numpy_to_vtk(split_xyz, deep=1))
    ugrid.SetPoints(pts)

    # Cells (exact same offsets and cell types, remapped connectivity)
    cells_out = create_vtk_cell_array(offsets, new_conn)
    cell_types = np.ascontiguousarray(get_cell_types_array(source_ugrid), dtype=np.uint8)
    vtk_types = vtkUnsignedCharArray()
    vtk_types.DeepCopy(numpy_to_vtk(cell_types, deep=1))
    ugrid.SetCells(vtk_types, cells_out)

    # Preserve cell data (same cell count & order)
    in_cd = source_ugrid.GetCellData()
    out_cd = ugrid.GetCellData()
    for iarr in range(in_cd.GetNumberOfArrays()):
        out_cd.AddArray(in_cd.GetArray(iarr))

    return SplitMesh(
        ugrid=ugrid,
        split_to_orig_point=split_to_orig_point,
        split_point_domain=split_point_domain,
        pair_keys=unique_pairs,
        domain_name=domain_name,
    )


def map_domain_values_to_split_points(split_mesh: SplitMesh,
                                      all_node_ids: np.ndarray,
                                      result_nids: np.ndarray,
                                      result_dids: np.ndarray,
                                      result_values: np.ndarray) -> np.ndarray:
    """
    Maps ``(node_id, domain_id) -> value`` onto the split mesh's point array.

    Parameters
    ----------
    split_mesh : SplitMesh
        The split mesh built by ``split_ugrid_by_domain``.
    all_node_ids : (nnode,) int np.ndarray
        Sorted node IDs matching the point order of the source grid.
    result_nids : (k,) int np.ndarray
        Node IDs of the combined domain results.
    result_dids : (k,) int np.ndarray
        Domain IDs of the combined domain results.
    result_values : (k,) float np.ndarray
        Scalar values for each ``(node_id, domain_id)`` pair.

    Returns
    -------
    split_values : (n_split_points,) float np.ndarray
        Dense point scalar array for ``split_mesh.ugrid`` (NaN where missing).
    """
    n_split = len(split_mesh.split_to_orig_point)
    result_values = np.asarray(result_values)
    out = np.full(n_split, np.nan, dtype=result_values.dtype)
    if n_split == 0 or len(result_nids) == 0:
        return out

    all_node_ids = np.asarray(all_node_ids, dtype='int64')
    result_nids = np.asarray(result_nids, dtype='int64')
    result_dids = np.asarray(result_dids, dtype='int64')

    orig_pts = np.searchsorted(all_node_ids, result_nids)
    in_bounds = orig_pts < len(all_node_ids)
    is_node_match = np.zeros(len(result_nids), dtype=bool)
    is_node_match[in_bounds] = all_node_ids[orig_pts[in_bounds]] == result_nids[in_bounds]
    if not np.any(is_node_match):
        return out

    query = np.empty(int(is_node_match.sum()), dtype=PAIR_DTYPE)
    query['p'] = orig_pts[is_node_match]
    query['d'] = result_dids[is_node_match]
    vals = result_values[is_node_match]

    idx = np.searchsorted(split_mesh.pair_keys, query)
    valid = (idx < n_split)
    matched = np.zeros(len(query), dtype=bool)
    matched[valid] = split_mesh.pair_keys[idx[valid]] == query[valid]
    out[idx[matched]] = vals[matched]
    return out


def update_split_mesh_points(split_mesh: SplitMesh, xyz: np.ndarray) -> None:
    """Updates split mesh point coordinates from unsplit ``(nnode, 3)`` xyz."""
    if len(split_mesh.split_to_orig_point) == 0:
        return
    pts_data = split_mesh.ugrid.GetPoints().GetData()
    target_dtype = vtk_to_numpy(pts_data).dtype if pts_data is not None else xyz.dtype
    split_xyz = np.ascontiguousarray(xyz[split_mesh.split_to_orig_point], dtype=target_dtype)
    split_mesh.ugrid.GetPoints().SetData(numpy_to_vtk(split_xyz, deep=1))
    split_mesh.ugrid.GetPoints().Modified()
    split_mesh.ugrid.Modified()
