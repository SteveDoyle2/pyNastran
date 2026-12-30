"""
Vectorized BDF (``bdfv``) cutting-plane utilities.

Defines:
 - ``get_nid_cd_xyz_cid0(model)``
 - ``get_element_centroids(model, idtype='int32', fdtype='float32')``
 - ``_setup_faces(bdf_filename, include_lines=True, include_solids=False)``
 - ``cut_face_model_by_coord(...)``
 - ``cut_face_model_by_plane(...)``
 - ``cut_edge_model_by_coord(...)``
 - ``split_to_trias(model)``
"""
from __future__ import annotations
from typing import Optional, Any, TYPE_CHECKING

import numpy as np
from cpylog import SimpleLogger

from pyNastran.bdf.cards.coordinate_systems import CORD2R, Coord
from pyNastran.bdf.mesh_utils.cut.cut_model_by_plane import (
    Elements,
    _cut_face_model_by_coord,
    _is_element_cut,
    _project_vectors,
    connect_face_rows,
    cut_faces,
    export_face_cut,
    get_close_faces,
    is_element_cut,
)
from pyNastran.bdf.mesh_utils.cut.cut_edge_model_by_plane import (
    _cut_edge_model_by_coord,
    export_edge_cut,
)
from pyNastran.bdf.mesh_utils.cut.utils import (
    _determine_cord2r,
    project_z_axis,
)
from pyNastran.bdfv.bdf import BDF, read_bdf

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.utils import PathLike
    from pyNastran.nptyping_interface import NDArrayNint, NDArray3float, NDArrayN3float, NDArrayN2int


def _get_bdfv_model(bdf_filename: PathLike | BDF,
                    xref: bool=False,
                    log: Optional[SimpleLogger]=None,
                    debug: bool=False) -> BDF:
    """Loads a ``bdfv.BDF`` model if given a path/StringIO, or returns it directly."""
    if isinstance(bdf_filename, BDF):
        model = bdf_filename
        if model.grid.n == 0 and len(model.grid.cards) > 0:
            model.setup()
        return model
    return read_bdf(bdf_filename, xref=xref, log=log, debug=debug)


def _resolve_coord(model: Optional[BDF], coord: Coord | int) -> Coord:
    """Converts an integer cid into a ``CORD2R`` using ``model.coord``, or returns ``coord``."""
    if isinstance(coord, Coord):
        return coord
    if isinstance(coord, (int, np.integer)):
        if model is None:
            raise ValueError(f'coord={coord} is an integer cid, but no BDF model was provided')
        cid = int(coord)
        if cid == 0:
            return CORD2R(0, rid=0, origin=[0., 0., 0.],
                          zaxis=[0., 0., 1.], xzplane=[1., 0., 0.])
        ic = int(np.searchsorted(model.coord.coord_id, cid))
        if ic >= model.coord.n or model.coord.coord_id[ic] != cid:
            raise KeyError(f'coord_id={cid} not found in model.coord')
        origin = model.coord.origin[ic]
        k = model.coord.k[ic]
        i = model.coord.i[ic]
        return CORD2R(cid, rid=0, origin=origin, zaxis=origin + k, xzplane=origin + i)
    raise TypeError(f'coord must be a Coord or int, got {type(coord)}')


def get_nid_cd_xyz_cid0(model: BDF) -> tuple[NDArrayNint, NDArrayNint,
                                             dict[int, NDArrayNint], NDArray3float]:
    """Gets node IDs, (nid, cd) pairs, cd transform index map, and xyz in cid=0."""
    if model.grid.n == 0 and len(model.grid.cards) > 0:
        model.setup()
    nids = model.grid.node_id.copy()
    cd = model.grid.cd
    xyz_cid0 = model.grid.xyz_cid0()

    # Ensure sorted by node_id
    if len(nids) > 1 and not np.all(nids[:-1] <= nids[1:]):
        isort = np.argsort(nids)
        nids = nids[isort]
        cd = cd[isort]
        xyz_cid0 = xyz_cid0[isort]

    nid_cd = np.column_stack([nids, cd])
    icd_transform: dict[int, NDArrayNint] = {}
    for cdi in np.unique(cd):
        icd_transform[int(cdi)] = np.where(cd == cdi)[0]
    return nids, nid_cd, icd_transform, xyz_cid0


def get_element_centroids(model: BDF,
                          idtype: str='int32',
                          fdtype: str='float32') -> tuple[NDArrayNint, NDArray3float]:
    """Gets sorted element IDs and their centroids in cid=0."""
    if model.grid.n == 0 and len(model.grid.cards) > 0:
        model.setup()
    eids_list: list[np.ndarray] = []
    centroids_list: list[np.ndarray] = []

    for card in model.element_cards:
        if card.n == 0:
            continue
        eids_list.append(card.element_id)
        if card.type == 'CVISC':
            centroids_list.append(np.zeros((card.n, 3), dtype='float64'))
        elif hasattr(card, 'centroid'):
            centroids_list.append(card.centroid())
        elif hasattr(card, 'center_of_mass'):
            centroids_list.append(card.center_of_mass())
        else:
            centroids_list.append(np.zeros((card.n, 3), dtype='float64'))

    if not eids_list:
        return np.empty(0, dtype=idtype), np.empty((0, 3), dtype=fdtype)

    eids = np.hstack(eids_list).astype(idtype, copy=False)
    centroids = np.vstack(centroids_list).astype(fdtype, copy=False)
    isort = np.argsort(eids)
    return eids[isort], centroids[isort]


def _setup_faces(bdf_filename: PathLike | BDF,
                 include_lines: bool=True,
                 include_solids: bool=False) -> tuple[SimpleLogger,
                                                      np.ndarray, np.ndarray, Elements]:
    """
    Vectorized extraction of node coordinates and element face/line/solid
    connectivity from a ``bdfv.BDF`` model.
    """
    model = _get_bdfv_model(bdf_filename, xref=False, log=None, debug=False)
    log = model.log

    nids = model.grid.node_id.astype('int32', copy=True)
    xyz_cid0 = model.grid.xyz_cid0().astype('float64', copy=False)
    if len(nids) > 1 and not np.all(nids[:-1] <= nids[1:]):
        isort = np.argsort(nids)
        nids = nids[isort]
        xyz_cid0 = xyz_cid0[isort]

    line_eids_list: list[np.ndarray] = []
    line_nids_list: list[np.ndarray] = []
    tri_eids_list: list[np.ndarray] = []
    tri_nids_list: list[np.ndarray] = []
    tri_zoffset_list: list[np.ndarray] = []
    tet_eids_list: list[np.ndarray] = []
    tet_nids_list: list[np.ndarray] = []

    skipped_types: list[str] = []

    for card in model.element_cards:
        if card.n == 0:
            continue
        etype = card.type
        if etype in ('CQUAD4', 'CQUAD8', 'CQUADR'):
            # Split each quad into two triangles: (n1, n2, n3) with +eid, (n1, n3, n4) with -eid
            eids = card.element_id.astype('int32')
            nodes4 = card.nodes[:, :4].astype('int32')
            zoff = (card.zoffset.astype('float64') if hasattr(card, 'zoffset')
                    else np.zeros(card.n, dtype='float64'))
            # Interleave [eid, -eid, ...] to match bdf ordering
            eids_split = np.empty(2 * card.n, dtype='int32')
            eids_split[0::2] = eids
            eids_split[1::2] = -eids

            tris_split = np.empty((2 * card.n, 3), dtype='int32')
            tris_split[0::2, :] = nodes4[:, [0, 1, 2]]
            tris_split[1::2, :] = nodes4[:, [0, 2, 3]]

            zoff_split = np.repeat(zoff, 2)

            tri_eids_list.append(eids_split)
            tri_nids_list.append(tris_split)
            tri_zoffset_list.append(zoff_split)
        elif etype in ('CTRIA3', 'CTRIA6', 'CTRIAR'):
            eids = card.element_id.astype('int32')
            nodes3 = card.nodes[:, :3].astype('int32')
            zoff = (card.zoffset.astype('float64') if hasattr(card, 'zoffset')
                    else np.zeros(card.n, dtype='float64'))
            tri_eids_list.append(eids)
            tri_nids_list.append(nodes3)
            tri_zoffset_list.append(zoff)
        elif etype == 'CTETRA' and include_solids:
            tet_eids_list.append(card.element_id.astype('int32'))
            tet_nids_list.append(card.nodes[:, :4].astype('int32'))
        elif etype in ('CBAR', 'CBEAM', 'CROD', 'CTUBE') and include_lines:
            line_eids_list.append(card.element_id.astype('int32'))
            line_nids_list.append(card.nodes[:, :2].astype('int32'))
        else:
            skipped_types.append(f'{etype} (n={card.n})')

    if skipped_types:
        log.warning('skipped element types: ' + ', '.join(skipped_types))

    line_eids = np.hstack(line_eids_list) if line_eids_list else np.empty(0, dtype='int32')
    line_nids = np.vstack(line_nids_list) if line_nids_list else np.empty((0, 2), dtype='int32')
    tri_eids = np.hstack(tri_eids_list) if tri_eids_list else np.empty(0, dtype='int32')
    tri_nids = np.vstack(tri_nids_list) if tri_nids_list else np.empty((0, 3), dtype='int32')
    tri_zoffset = np.hstack(tri_zoffset_list) if tri_zoffset_list else np.empty(0, dtype='float64')
    tet_eids = np.hstack(tet_eids_list) if tet_eids_list else np.empty(0, dtype='int32')
    tet_nids = np.vstack(tet_nids_list) if tet_nids_list else np.empty((0, 4), dtype='int32')

    elements: dict[str, Any] = {
        'line2': (line_eids, line_nids),
        'tri3': (tri_eids, tri_nids, tri_zoffset),
        'tet4': (tet_eids, tet_nids),
    }
    return log, nids, xyz_cid0, elements


def cut_face_model_by_coord(bdf_filename: PathLike | BDF,
                            coord: Coord | int,
                            nodal_result: Optional[np.ndarray]=None,
                            plane_atol: float=1e-5,
                            skip_cleanup: bool=True,
                            csv_filename: PathLike='',
                            plane_bdf_filename1: PathLike='plane_face1.bdf',
                            plane_bdf_filename2: PathLike='plane_face2.bdf',
                            plane_y_offset: float=0.0,
                            face_data=None,
                            debug_vectorize: bool=True,
                            stop_on_failure: bool=False,
                            debug_v3: bool=False,
                            ) -> tuple[bool, Any, Any, Any]:
    """
    Cuts a ``bdfv.BDF`` model with a cutting plane defined by ``coord``.

    The cutting plane is the local xz-plane (``y_local = 0``) of ``coord``.
    """
    model: Optional[BDF] = bdf_filename if isinstance(bdf_filename, BDF) else None
    log = model.log if model is not None else SimpleLogger()

    if face_data is None:
        if model is None:
            model = _get_bdfv_model(bdf_filename, xref=False, log=None, debug=False)
            log = model.log
        log, *face_data = _setup_faces(model)

    coord_obj = _resolve_coord(model, coord)
    node_ids, xyz_cid0, elements = face_data
    xyz_cid = coord_obj.transform_node_to_local_array(xyz_cid0)

    found_cut, unique_geometry_array, unique_results_array, rods = _cut_face_model_by_coord(
        log, node_ids, xyz_cid0, xyz_cid,
        elements, coord_obj,
        nodal_result, plane_atol=plane_atol,
        skip_cleanup=skip_cleanup,
        plane_bdf_filename1=plane_bdf_filename1,
        plane_bdf_filename2=plane_bdf_filename2,
        plane_y_offset=plane_y_offset,
        debug_vectorize=debug_vectorize,
        stop_on_failure=stop_on_failure,
    )
    if csv_filename and unique_geometry_array is not None:
        export_face_cut(csv_filename, unique_geometry_array, unique_results_array)
    return found_cut, unique_geometry_array, unique_results_array, rods


def cut_face_model_by_plane(bdf_filename: PathLike | BDF,
                            p1: np.ndarray | list[float],
                            p2: np.ndarray | list[float],
                            zaxis: np.ndarray | list[float],
                            nodal_result: Optional[np.ndarray]=None,
                            method: str='Z-Axis Projection',
                            plane_atol: float=1e-5,
                            skip_cleanup: bool=True,
                            csv_filename: PathLike='',
                            plane_bdf_filename1: PathLike='plane_face1.bdf',
                            plane_bdf_filename2: PathLike='plane_face2.bdf',
                            plane_y_offset: float=0.0,
                            face_data=None,
                            debug_vectorize: bool=True,
                            stop_on_failure: bool=False,
                            debug_v3: bool=False,
                            ) -> tuple[bool, Any, Any, Any]:
    """
    Cuts a ``bdfv.BDF`` model with a cutting plane specified by ``(p1, p2, zaxis)``.

    Parameters
    ----------
    bdf_filename : PathLike | BDF
        BDF path or ``bdfv.BDF`` model.
    p1 : (3,) float array-like
        Origin point on the cutting plane (basic frame).
    p2 : (3,) float array-like
        Point or vector defining the local x-axis / xz-plane (basic frame).
    zaxis : (3,) float array-like
        Point or vector defining the local z-axis (basic frame).
    nodal_result : (nnodes,) float ndarray | None
        Optional nodal result array aligned with sorted ``model.grid.node_id``.
    method : str; default='Z-Axis Projection'
        - ``'Z-Axis Projection'``: ``p1`` is origin, ``p2`` is a point in the xz-plane,
          ``zaxis`` is the z-axis direction vector.
        - ``'Vector'``: ``p1`` is origin, ``p2`` is the xz-plane direction vector,
          ``zaxis`` is the z-axis direction vector.
        - ``'CORD2R'``: ``p1`` is origin, ``zaxis`` is a point on the z-axis,
          ``p2`` is a point on the xz-plane.
    """
    p1_arr = np.asarray(p1, dtype='float64')
    p2_arr = np.asarray(p2, dtype='float64')
    z_arr = np.asarray(zaxis, dtype='float64')

    method_lower = method.lower().strip()
    if method_lower == 'vector':
        origin = p1_arr
        origin_zaxis = origin + z_arr
        origin_xzplane = origin + p2_arr
    elif method_lower == 'cord2r':
        origin = p1_arr
        origin_zaxis = z_arr
        origin_xzplane = p2_arr
        _determine_cord2r(origin, origin_zaxis - origin, origin_xzplane - origin)
    elif method_lower == 'z-axis projection':
        _i, _k, origin, origin_zaxis, origin_xzplane = project_z_axis(p1_arr, p2_arr, z_arr)
    else:
        raise NotImplementedError(
            f"method={method!r}; valid_methods=['CORD2R', 'Vector', 'Z-Axis Projection']")

    coord = CORD2R(-1, rid=0, origin=origin, zaxis=origin_zaxis, xzplane=origin_xzplane)
    return cut_face_model_by_coord(
        bdf_filename, coord, nodal_result,
        plane_atol=plane_atol,
        skip_cleanup=skip_cleanup,
        csv_filename=csv_filename,
        plane_bdf_filename1=plane_bdf_filename1,
        plane_bdf_filename2=plane_bdf_filename2,
        plane_y_offset=plane_y_offset,
        face_data=face_data,
        debug_vectorize=debug_vectorize,
        stop_on_failure=stop_on_failure,
        debug_v3=debug_v3,
    )


def _setup_edges(bdf_filename: PathLike | BDF) -> tuple[NDArrayNint, NDArrayN3float, np.ndarray]:
    """Vectorized extraction of unique 2D shell edges from a ``bdfv.BDF`` model."""
    model = _get_bdfv_model(bdf_filename, xref=False, log=None, debug=False)
    nids = model.grid.node_id.astype('int32', copy=True)
    xyz_cid0 = model.grid.xyz_cid0().astype('float64', copy=False)
    if len(nids) > 1 and not np.all(nids[:-1] <= nids[1:]):
        isort = np.argsort(nids)
        nids = nids[isort]
        xyz_cid0 = xyz_cid0[isort]

    edges_list: list[np.ndarray] = []
    for card in model.element_cards:
        if card.n == 0:
            continue
        etype = card.type
        if etype in ('CTRIA3', 'CTRIA6', 'CTRIAR'):
            n = card.nodes[:, :3]
            edges_list.append(n[:, [0, 1]])
            edges_list.append(n[:, [1, 2]])
            edges_list.append(n[:, [2, 0]])
        elif etype in ('CQUAD4', 'CQUAD8', 'CQUADR', 'CSHEAR'):
            n = card.nodes[:, :4]
            edges_list.append(n[:, [0, 1]])
            edges_list.append(n[:, [1, 2]])
            edges_list.append(n[:, [2, 3]])
            edges_list.append(n[:, [3, 0]])

    if not edges_list:
        return nids, xyz_cid0, np.empty((0, 2), dtype='int32')

    all_edges = np.vstack(edges_list).astype('int32', copy=False)
    all_edges.sort(axis=1)
    unique_edges = np.unique(all_edges, axis=0)
    return nids, xyz_cid0, unique_edges


def cut_edge_model_by_coord(bdf_filename: PathLike | BDF,
                            coord: Coord | int,
                            tol: float,
                            nodal_result: Optional[np.ndarray],
                            plane_atol: float=1e-5,
                            csv_filename: Optional[PathLike]=None,
                            header: str='x, y, z, Cp') -> tuple[Any, Any, Any]:
    """
    Cuts a ``bdfv.BDF`` shell model along element edges with a cutting plane.
    """
    assert isinstance(tol, float), tol
    model = _get_bdfv_model(bdf_filename, xref=False, log=None, debug=False)
    coord_obj = _resolve_coord(model, coord)
    nids, xyz_cid0, edges = _setup_edges(model)
    local_points_array, global_points_array, result_array = _cut_edge_model_by_coord(
        nids, xyz_cid0, edges, coord_obj, tol,
        nodal_result, plane_atol=plane_atol)
    if csv_filename:
        export_edge_cut(csv_filename, result_array, header=header)
    return local_points_array, global_points_array, result_array


def split_to_trias(model: BDF) -> None:
    """Splits all ``CQUAD4`` elements in ``model`` into ``CTRIA3`` elements in-place."""
    if model.cquad4.n == 0:
        return
    cquad4 = model.cquad4
    nquad = cquad4.n
    max_eid = int(max(
        cquad4.element_id.max(),
        model.ctria3.element_id.max() if model.ctria3.n > 0 else 0,
    ))
    for i in range(nquad):
        eid = int(cquad4.element_id[i])
        pid = int(cquad4.property_id[i])
        n1, n2, n3, n4 = [int(v) for v in cquad4.nodes[i]]
        theta_mcid = int(cquad4.mcid[i]) if cquad4.mcid[i] >= 0 else float(cquad4.theta[i])
        zoffset = float(cquad4.zoffset[i])
        tflag = int(cquad4.tflag[i])
        model.add_ctria3(eid, pid, [n1, n2, n3], theta_mcid=theta_mcid,
                         zoffset=zoffset, tflag=tflag)
        model.add_ctria3(eid + max_eid, pid, [n1, n3, n4], theta_mcid=theta_mcid,
                         zoffset=zoffset, tflag=tflag)
    cquad4.clear()
    model.ctria3.parse_cards()
    model.ctria3.sort()


__all__ = [
    'Elements',
    'get_nid_cd_xyz_cid0',
    'get_element_centroids',
    '_setup_faces',
    '_setup_edges',
    'cut_face_model_by_coord',
    'cut_face_model_by_plane',
    'cut_edge_model_by_coord',
    'split_to_trias',
    'export_face_cut',
    'connect_face_rows',
    'get_close_faces',
    'is_element_cut',
    '_is_element_cut',
    '_project_vectors',
    'cut_faces',
]
