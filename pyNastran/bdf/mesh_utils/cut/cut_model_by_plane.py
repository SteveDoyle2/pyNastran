"""
defines:
 - local_points_array, global_points_array, result_array = cut_edge_model_by_axes(
        bdf_filename, view_up, p1, p2, tol,
        nodal_result, plane_atol=1e-5)
 - local_points_array, global_points_array, result_array = cut_edge_model_by_coord(
        bdf_filename, coord, tol,
        nodal_result, plane_atol=1e-5)
 - slice_edges(xyz_cid0, xyz_cid, edges, nodal_result, plane_atol=1e-5)

"""
from __future__ import annotations
import os
from itertools import count
from typing import TextIO, Optional, Any, TypedDict, TYPE_CHECKING

import numpy as np

from cpylog import SimpleLogger
from pyNastran.bdf.bdf import BDF
from pyNastran.bdf.cards.coordinate_systems import CORD2R, Coord
from pyNastran.bdf.field_writer_8 import print_card_8
from pyNastran.bdf.mesh_utils.internal_utils import get_bdf_model
#from pyNastran.bdf.mesh_utils.cut.cut_edge_model_by_plane import cut_edge_model_by_coord

if TYPE_CHECKING:  # pragma: no cover
    from io import StringIO
    from pyNastran.utils import PathLike
    from pyNastran.nptyping_interface import NDArrayNint, NDArray3float

class Elements(TypedDict):
    line2: tuple[np.ndarray, np.ndarray]
    tri3:  tuple[np.ndarray, np.ndarray]
    tet4:  tuple[np.ndarray, np.ndarray]


def get_nid_cd_xyz_cid0(model: BDF) -> tuple[NDArrayNint, NDArrayNint,
                                             dict[int, NDArrayNint], NDArray3float]:
    out = model.get_displacement_index_xyz_cp_cd()
    icd_transform, icp_transform, xyz_cp, nid_cp_cd = out
    nids = nid_cp_cd[:, 0]
    nid_cd = nid_cp_cd[:, [0, 2]]
    xyz_cid0 = model.transform_xyzcp_to_xyz_cid(
        xyz_cp, nids, icp_transform,
        cid=0)
    return nids, nid_cd, icd_transform, xyz_cid0


def get_element_centroids(model: BDF,
                          idtype: str='int32',
                          fdtype: str='float32') -> tuple[NDArrayNint, NDArray3float]:
    """gets the element ids and their centroids"""
    eids_list = []
    element_centroids_cid0_list = []
    springs = (
        'CELAS1', 'CELAS2', 'CELAS3', 'CELAS4',
        'CDAMP1', 'CDAMP2', 'CDAMP3', 'CDAMP4',
    )
    for eid, elem in sorted(model.elements.items()):
        eids_list.append(eid)
        if elem.type in springs:
            centroid = np.zeros(3)
            nnodes = 0
            for node_ref in elem.nodes_ref:
                try:
                    centroid += node_ref.get_position()
                    nnodes += 1
                except AttributeError:
                    # spoint hack
                    pass
            if nnodes:
                centroid /= nnodes
        elif elem.type in {'CVISC'}:
            centroid = np.zeros(3)
        else:
            centroid = elem.Centroid()
        element_centroids_cid0_list.append(centroid)

    eids = np.array(eids_list, dtype=idtype)
    element_centroids_cid0 = np.array(element_centroids_cid0_list, dtype=fdtype)
    return eids, element_centroids_cid0


def _setup_faces(bdf_filename: PathLike | BDF,
                 include_lines: bool=True,
                 include_solids: bool=False) -> tuple[SimpleLogger,
                            np.ndarray, np.ndarray, Elements]:
    """helper method"""
    # TODO: should filter out unused nodes
    model = get_bdf_model(bdf_filename, xref=False, log=None, debug=False)
    log = model.log

    out = model.get_xyz_in_coord_array(cid=0, fdtype='float64', idtype='int32')
    nid_cp_cd, xyz_cid0, unused_xyz_cp, unused_icd_transform, unused_icp_transform = out
    nids = nid_cp_cd[:, 0]
    #eid_to_edge_map, nid_to_edge_map, edge_to_eid_map = create_maps(model)
    line_eids = []
    line_nids = []
    tri_eids = []
    tri_nids = []
    tri_zoffset = []
    tet_eids = []
    tet_nids = []

    # shells = {
    #     'CTRIA3', 'CTRIAX', 'CTRIA6', 'CTRIAX6',
    #     'CQUAD4', 'CQUAD', 'CQUAD8', 'CQUADR', 'CQUADX', 'CQUADX8',
    #     'CSHEAR'}

    elements_skipped = []
    # split the CQUAD4s/CTRIA3s into triangles
    for eid, elem in model.elements.items():
        # if elem.type in shells:
        if elem.type == 'CQUAD4':
            # split to 2 faces
            n1, n2, n3, n4 = elem.node_ids
            tri_eids.append(eid)
            tri_eids.append(-eid)
            tri_nids.append((n1, n2, n3))
            tri_nids.append((n1, n3, n4))
            tri_zoffset.append(elem.zoffset)
            tri_zoffset.append(elem.zoffset)
        elif elem.type == 'CTRIA3':
            tri_eids.append(eid)
            tri_nids.append(elem.node_ids)
            tri_zoffset.append(elem.zoffset)
        elif elem.type == 'CTETRA' and include_solids:
            tet_eids.append(eid)
            tet_nids.append(elem.node_ids)
        elif elem.type in ['CBAR', 'CBEAM', 'CROD', 'CTUBE'] and include_lines:
            line_eids.append(eid)
            line_nids.append(elem.node_ids)
        else:
            elements_skipped.append(str(elem))
    if elements_skipped:
        elems = ''.join(elements_skipped)
        model.log.warning(f'skipped\n{elems}')

    # out = model._get_maps(
    #     eids=None, map_names=None,
    #     consider_0d=False, consider_0d_rigid=False,
    #     consider_1d=False, consider_2d=True, consider_3d=False)
    # edge_to_eid_map = out['edge_to_eid_map']
    elements = {
        'line2': (np.array(line_eids, dtype='int32'),
                  np.array(line_nids, dtype='int32')),
        'tri3': (np.array(tri_eids, dtype='int32'),
                 np.array(tri_nids, dtype='int32'),
                 np.array(tri_zoffset, dtype='float64'),),
        'tet4': (np.array(tet_eids, dtype='int32'),
                 np.array(tet_nids, dtype='int32')),
    }
    return log, nids, xyz_cid0, elements


def cut_face_model_by_coord(bdf_filename: PathLike | BDF,
                            coord: CORD2R,
                            nodal_result: Optional[np.ndarray],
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
                            ) -> tuple[
                                bool,
                                np.ndarray, np.ndarray, np.ndarray]:
    """
    Cuts a Nastran model with a cutting plane

    Parameters
    ----------
    bdf_filename : PathLike | StringIO | BDF
        PathLike | StringIO : the bdf filename or StringIO
        BDF : a properly configured BDF object
    coord : Coord
        the coordinate system to cut the model with
        cutting plane is the y-axis
    nodal_result : (nelements, ) float np.ndarray
        the result to cut the model with
    plane_atol : float; default=1e-5
        the tolerance for a line that's located on the y=0 local plane
    skip_cleanup: bool; default=True
        ???
    csv_filename : str; default=''
        '' : don't write a csv
        str : write a csv
    plane_bdf_filename1 : str; default='plane_face1.bdf'
        the path to the simplified conrod model
    plane_bdf_filename2 : str; default='plane_face2.bdf'
        the path to the simplified conrod model
    debug_vectorize : bool; default=True
        verify the vectorization is correct
    stop_on_failure : bool; default=False
        useful for debugging or things you know should be cut
    plane_atol : float; default=0.
        A standard parameteric coordinate ranges from [0., 1.].
        This bumps that so it's [-plane, 1+plane_atol].

    """
    log = SimpleLogger()
    if isinstance(bdf_filename, BDF):
        log = bdf_filename.log
    if face_data is None:
        # TODO: could filter out unused nodes
        log, *face_data = _setup_faces(bdf_filename)

    node_ids, xyz_cid0, elements = face_data
    xyz_cid = coord.transform_node_to_local_array(xyz_cid0)
    tri_eids, tri_node_ids, zoffset = elements['tri3']
    ntri = len(tri_eids)
    if ntri and debug_v3:  # pragma: no cover
        eid0 = 1
        nid0 = 1
        rod_nid0 = 1
        # this block is currently unused

        # vectorized method for adjusting model for cutting a bag of triangles
        nid1 = np.searchsorted(node_ids, tri_node_ids[:, 0])
        nid2 = np.searchsorted(node_ids, tri_node_ids[:, 1])
        nid3 = np.searchsorted(node_ids, tri_node_ids[:, 2])
        xyz1_cid0 = xyz_cid0[nid1, :]
        xyz2_cid0 = xyz_cid0[nid2, :]
        xyz3_cid0 = xyz_cid0[nid3, :]
        if zoffset.max() > 0.0:
            # vectorized method for adjusting model for zoffsets
            #centroid = (xyz1_cid0 + xyz2_cid0 + xyz3_cid0) / 3.
            normals_cid0 = np.cross(xyz2_cid0 - xyz1_cid0, xyz3_cid0 - xyz2_cid0, axis=1)
            assert normals_cid0.shape == (ntri, 3), (normals_cid0.shape, ntri)
            normals_cid =  coord.transform_node_to_local_array(normals_cid0)
            xyz1_cid0 = xyz1_cid0 + (zoffset * normals_cid[:, 0])[:, np.newaxis]
            xyz2_cid0 = xyz2_cid0 + (zoffset * normals_cid[:, 1])[:, np.newaxis]
            xyz3_cid0 = xyz3_cid0 + (zoffset * normals_cid[:, 2])[:, np.newaxis]
        xyz1_cid = coord.transform_node_to_local_array(xyz1_cid0)
        xyz2_cid = coord.transform_node_to_local_array(xyz2_cid0)
        xyz3_cid = coord.transform_node_to_local_array(xyz3_cid0)
        y_tri = np.column_stack([xyz1_cid[:, 1], xyz2_cid[:, 1], xyz3_cid[:, 1]])
        is_tri_cut = _is_element_cut(y_tri, ntri)

        tri_eids_cut0 = tri_eids[is_tri_cut]
        tri_nodes_cut = tri_node_ids[is_tri_cut, :]
        ntri2 = len(tri_eids)
        if ntri2:
            # there are cuts to be made
            xyz1_cid_cut0 = xyz1_cid0[is_tri_cut, :]
            xyz2_cid_cut0 = xyz2_cid0[is_tri_cut, :]
            xyz3_cid_cut0 = xyz3_cid0[is_tri_cut, :]

            xyz1_cid_cut = xyz1_cid[is_tri_cut, :]
            xyz2_cid_cut = xyz2_cid[is_tri_cut, :]
            xyz3_cid_cut = xyz3_cid[is_tri_cut, :]
            # y = y1 + (y2 - y1) * t
            # 0 = y1 + (y2 - y1) * t
            # t = y1 / (y1 - y2)
            y1 = xyz1_cid_cut[:, 1]
            y2 = xyz2_cid_cut[:, 1]
            y3 = xyz3_cid_cut[:, 1]

            with np.errstate(divide='ignore'):
                # t = percent = (y - y1_local) / (y2_local - y1_local)
                # t = (0 -y1_local) / (y2_local - y1_local)
                #
                # Parameteric coords (n1 -> n2)
                # y = y1*(1-t) + y2*t
                # y = y1 + (y2-y1)*t
                # t = (y-y1) / (y2-y1)
                # let y=0
                # t = y1 / (y1-y2)

                # ****t is defined 1 -> 2****
                # y = y1*(1-t) + y2*t
                t1 = y1 / (y1 - y2)  # nodes 1->2 = edge 1
                t2 = y2 / (y2 - y3)  # nodes 2->3 = edge 2
                t3 = y3 / (y3 - y1)  # nodes 3->1 = edge 3

            t = np.column_stack([t1, t2, t3])
            print(f'percent t:\n{t}')
            is_cut = ((0.0 <= t) & (t <= 1.0))
            # print(is_cut)
            # # not_cut = ~is_cut_mat
            # xyz1_cid_cut = xyz1_cid_cut[is_cut]

            # t = t[is_cut_mat]
            # is_cut = ((0.0 <= t) & (t <= 1.0))
            # 3 cases (edge 1/2, 2/3, 3/1)
            # is_cut1 = is_cut[:, 0]
            # is_cut2 = is_cut[:, 1]
            # is_cut3 = is_cut[:, 2]
            not_dot = ~np.all(is_cut, axis=1)
            icut12 = np.all(is_cut[:, [0, 1]], axis=1) & not_dot
            icut23 = np.all(is_cut[:, [1, 2]], axis=1) & not_dot
            icut31 = np.all(is_cut[:, [2, 0]], axis=1) & not_dot
            assert len(icut12) == len(is_cut)
            assert len(icut23) == len(is_cut)
            assert len(icut31) == len(is_cut)
            # assert len(icut12) == ntri  # the 23 case
            # print(f'icut23 = {icut23}')
            eids_list = []
            nids_list = []
            cut_edges_list = []
            rod_eids_list = []
            rod_nids_list = []
            rod_xyz_global_list = []
            rod_xyz_local_list = []
            # rod_xyz_local_interp_list = []

            xyz_cid_cut0 = [xyz1_cid_cut0, xyz2_cid_cut0, xyz3_cid_cut0]
            xyz_cid_cut = [xyz1_cid_cut, xyz2_cid_cut, xyz3_cid_cut]

            assert len(xyz1_cid_cut0) == len(icut12), (len(xyz1_cid_cut0), len(icut12))
            eid0, nid0, rod_nid0 = _cut_facev(
                icut12, t, 0, 1,
                eid0, nid0, rod_nid0,
                tri_eids_cut0, tri_nodes_cut,
                # results
                xyz_cid_cut0, xyz_cid_cut,
                # geomety
                eids_list, nids_list, cut_edges_list,
                # rods
                rod_eids_list, rod_nids_list,
                rod_xyz_global_list, rod_xyz_local_list,
                # rod_xyz_local_interp_list,
            )

            eid0, nid0, rod_nid0 = _cut_facev(
                icut23, t, 1, 2,
                eid0, nid0, rod_nid0,
                tri_eids_cut0, tri_nodes_cut,
                # results
                xyz_cid_cut0, xyz_cid_cut,
                # geomety
                eids_list, nids_list, cut_edges_list,
                # rods
                rod_eids_list, rod_nids_list,
                rod_xyz_global_list, rod_xyz_local_list)

            eid0, nid0, rod_nid0 = _cut_facev(
                icut31, t, 2, 0,
                eid0, nid0, rod_nid0,
                tri_eids_cut0, tri_nodes_cut,
                # results
                xyz_cid_cut0, xyz_cid_cut,
                # geomety
                eids_list, nids_list, cut_edges_list,
                # rods
                rod_eids_list, rod_nids_list,
                rod_xyz_global_list, rod_xyz_local_list)

            # out = local_points, global_points, result, geometry
            rod_eids = np.hstack(rod_eids_list)
            rod_nids = np.hstack(rod_nids_list)
            nnode = len(rod_nids)
            rod_nids2d = rod_nids.reshape(nnode//2, 2)
            # print(f'rod_eids = {rod_eids}; n={len(rod_eids)}')
            # print(f'rod_nids = {rod_nids}; n={len(rod_nids)}')
            cut_edges = np.vstack(cut_edges_list)
            # rod_elements.append([eid_new, nid_new, nid_new+1])
            # rod_elements = np.column_stack([rod_eids, cut_edges])
            # neid = len(rod_eids) // 2
            # rod_eids_short = rod_eids.reshape(2, neid)[:, 0]
            rod_eids_short = rod_eids[::2]
            rod_eid_nodes = np.column_stack([
                rod_eids_short, rod_nids2d])

            rod_xyz_global = np.vstack(rod_xyz_global_list)
            rod_xyz_local = np.vstack(rod_xyz_local_list)
            # rod_xyz_local_interp = np.vstack(rod_xyz_local_interp_list)
            print(f'A-rod_eids={rod_eids}')
            print(f'A-rod_xyz_global:\n{rod_xyz_global}')
            print(f'A-rod_xyz_local:\n{rod_xyz_local}')
            print(f'A-rod_elements_short:\n{rod_eids_short}')
            print(f'A-rod_nodes:\n{rod_nids}')

            print(f'A-rod_eid_nodes:\n{rod_eid_nodes}')
            # print(f'A-rod_elements:\n{rod_elements}')
            results = np.column_stack([rod_xyz_local, rod_xyz_global])
            found_cut = (len(rod_nids) > 0)
            # rod_xyzs = rod_xyz_local

            # rod_nids
            rods = (rod_eid_nodes, rod_nids, rod_xyz_local)
            # rods = (rod_eid_nodes, rod_nids, rod_xyzs)

            nelemi = len(rod_eid_nodes)
            # print(f'nelemi={nelemi}')
            # nnodei = len(rod_nids_array)
            nnodei = 4 * nelemi
            # assert nelemi * 4 == nnodei, (nelemi, nnodei)
            # print(nelemi, nnodei)

            assert rod_eid_nodes.shape[1] == 3, rod_eid_nodes.shape

            # TODO: should be on - buggy
            assert rod_nids.ndim == 1, (nelemi, nnodei, rod_nids.shape)
            # assert len(rod_nids) == nnodei, (rod_nids.shape, rod_nids)

            # geometry_temp.append([eid, nid_new] + cut_edgei)
            print(rod_eids.shape, rod_nids.shape, cut_edges.shape)
            assert len(rod_eids) == len(rod_nids)
            assert len(rod_eids) == len(cut_edges)
            geometry = np.column_stack([
                rod_eids, rod_nids, cut_edges,
            ])
            print(f'geometry:\n{geometry}')
            assert geometry.shape == (2 * nelemi, 4), f'expected=({2*nelemi}, 4); geometry={geometry.shape} nelemi={nelemi}'
            # assert rod_xyzs.shape == (nnodei, 3),     f'expected=({nnodei}, 6); rod_xyzs={rod_xyzs.shape}'

            # curve_data = np.concatenate((geometry_array2, results_array), axis=1)
            # header2 = f'Curve {i+1:d}\n'
            # header2 += '[eid, nid1, nid2], [x, y, z, Cp']

            # results_temp.append([xl, yl, zl, xg, yg, zg, resulti])
            # return out, rods
            return found_cut, geometry, results, rods

    found_cut, unique_geometry_array, unique_results_array, rods = _cut_face_model_by_coord(
        log, node_ids, xyz_cid0, xyz_cid,
        elements, coord,
        nodal_result, plane_atol=plane_atol,
        skip_cleanup=skip_cleanup,
        plane_bdf_filename1=plane_bdf_filename1,
        plane_bdf_filename2=plane_bdf_filename2,
        plane_y_offset=plane_y_offset,
        debug_vectorize=debug_vectorize,
        stop_on_failure=stop_on_failure)
    if csv_filename and unique_geometry_array is not None:
        export_face_cut(csv_filename, unique_geometry_array, unique_results_array)
    #print('unique_geometry_array=%s unique_results_array=%s' % (
        #unique_geometry_array, unique_results_array))
    return found_cut, unique_geometry_array, unique_results_array, rods


def _cut_facev(
        icut: np.ndarray,
        t: np.ndarray,
        ia: int, ib: int,
        eid0: int, nid0: int, rod_nid0: int,
        tri_eids_cut0, tri_nodes_cut0,
        xyz_cid0: list[np.ndarray],
        xyz_cid: list[np.ndarray],
        eids_list: list[np.ndarray],
        nids_list: list[np.ndarray],
        cut_edges_list: list[np.ndarray],
        rod_eids_list: list[np.ndarray],
        rod_nids_list: list[np.ndarray],
        rod_xyz_global_list: list[np.ndarray],
        rod_xyz_local_list: list[np.ndarray],
        # rod_xyz_local_interp_list: : list[np.ndarray],
        ) -> tuple[int, int, int]:
    neid = icut.sum()
    if neid == 0:
        return eid0, nid0, rod_nid0

    xyz1_cid0, xyz2_cid0, xyz3_cid0 = xyz_cid0
    xyz1_cid, xyz2_cid, xyz3_cid = xyz_cid

    # the element ids that have been cut
    # -ids correspond to the tri-version of the parent element
    source_eids_ = tri_eids_cut0[icut]

    ic_set = {0, 1, 2}
    ic_set.remove(ia)
    ic_set.remove(ib)
    ic = ic_set.pop()
    nida = tri_nodes_cut0[0, ia]
    nidb = tri_nodes_cut0[0, ib]
    nidc = tri_nodes_cut0[0, ic]
    print(f'iabc=({ia},{ib},{ic}) -> nids0={nida},{nidb},{nidc}')
    # print(f'ic = {ic}')

    # these are the source node ids from eids_cut
    cut_edge2 = tri_nodes_cut0[icut, :][:, [ia, ib]] # nids=2,3
    cut_edge3 = tri_nodes_cut0[icut, :][:, [ib, ic]] # nids=3,1
    source_eids = np.column_stack([source_eids_, source_eids_]).reshape(2*neid)
    source_cut_nids = np.column_stack([cut_edge2, cut_edge3]).reshape(2*neid,2)
    rod_nids = np.arange(rod_nid0, rod_nid0 + 2 * neid)
    assert len(source_eids) == len(rod_nids)
    t2 = t[icut, ia]  # nodes 2-3
    t3 = t[icut, ib]  # nodes 3-1
    # edge 2 and 3 are cut
    xyz1_local = xyz1_cid[icut, :]
    xyz2_local = xyz2_cid[icut, :]
    xyz3_local = xyz3_cid[icut, :]
    xyz1_global = xyz1_cid0[icut, :]
    xyz2_global = xyz2_cid0[icut, :]
    xyz3_global = xyz3_cid0[icut, :]

    # avg_xyz = xyz2 * percent + xyz1 * (1 - percent)
    # Then we just crank the formula where we set the value of "y" to 0.0:
    #   percent = (0. - y1_local) / (y2_local - y1_local)
    # e2_local = xyz2_local + (xyz3_local - xyz2_local) * t2[:, np.newaxis]
    # e3_local = xyz3_local + (xyz1_local - xyz3_local) * t3[:, np.newaxis]

    # # y = y1*(1-t) + y2*t
    # t1 = y1 / (y1 - y2)  # nodes 1->2 = edge 1
    e2_local = xyz3_local * t2[:, np.newaxis] + xyz2_local * (1 - t2)[:, np.newaxis]
    e3_local = xyz1_local * t3[:, np.newaxis] + xyz3_local * (1 - t3)[:, np.newaxis]
    length = np.linalg.norm(e2_local - e3_local, axis=1)
    print(f'length={length}; sum={length.sum()}')

    print(f'e2_local={e2_local}')
    print(f'  t2={t2}')
    print(f'  xyz2_local={xyz2_local}')
    print(f'  xyz3_local={xyz3_local}')
    print(f'e3_local={e3_local}')
    print(f'  t3={t3}')
    print(f'  xyz3_local={xyz3_local}')
    print(f'  xyz1_local={xyz1_local}')

    # e2_global = xyz2_global + (xyz3_global - xyz2_global) * t2[:, np.newaxis]
    # e3_global = xyz3_global + (xyz1_global - xyz3_global) * t3[:, np.newaxis]
    e2_global = xyz3_global * t2[:, np.newaxis] + xyz2_global * (1 - t2)[:, np.newaxis]
    e3_global = xyz1_global * t3[:, np.newaxis] + xyz3_global * (1 - t3)[:, np.newaxis]

    # geometry_temp.append([eid, nid_new] + cut_edgei)
    ncuti = neid
    # nnodei = 2 * neid
    eids = np.arange(eid0, eid0 + neid + 1)
    nid_new = np.arange(nid0, nid0 + neid + 1)

    # source element and two interpolated node ids
    # rod_elements.append([eid_new, nid_new, nid_new + 1])
    eids_list.append(eids)
    cut_edges_list.append(source_cut_nids)

    # nids_list.append(nid_new)

    # i1 = np.arange(rod_nid0, rod_nid0 + neid + 1)
    # i2 = np.arange(rod_nid0 + neid, rod_nid0 + 2 * neid + 1)
    # i12 = np.column_stack([i1, i2])
    # i12 = rod_nid0 + np.arange(2*neid).reshape(2,neid).T
    # rod_nids = i12 # no
    # assert len(rod_nids) == 2*neid
    #
    # myrods.append((i0, i1, e2, e3))
    # print(f'e2 = {e2}')
    # print(f'e3 = {e3}')
    # print(t[icut23, :])
    # raise RuntimeError('icut23')
    rod_eids_list.append(source_eids)
    rod_nids_list.append(rod_nids)
    assert len(source_eids) == len(rod_nids)
    rod_eids_array = np.hstack(rod_eids_list)
    rod_nids_array = np.hstack(rod_nids_list)
    assert len(rod_eids_array) == len(rod_nids_array)
    rod_xyz_global_list.append(e2_global)
    rod_xyz_global_list.append(e3_global)
    rod_xyz_local_list.append(e2_local)
    rod_xyz_local_list.append(e3_local)
    # rod_xyz_local_interp_list.append(e_interp)

    # print(source_eids.shape, rod_nids.shape, source_cut_nids.shape)
    # geometryi = np.column_stack([
    #     source_eids, rod_nids, source_cut_nids,
    # ])
    # print(f'geometryi:\n{geometryi}')
    print(f'rod_xyz_local:\n{np.vstack(rod_xyz_local_list)}')
    eid0 += neid
    nid0 += neid
    rod_nid0 += len(rod_nids)
    return eid0, nid0, rod_nid0

def export_face_cut(csv_filename: PathLike,
                    geometry_arrays: np.ndarray,
                    results_arrays: np.ndarray,
                    header: str='') -> None:
    """
    Writes a face cut file of the format:

        header
        Curve 1
        eid, nid1, nid2, x, y, z, Cp
        ...

        Curve 2
        eid, nid1, nid2, x, y, z, Cp
        ...
    """
    assert geometry_arrays is not None
    assert results_arrays is not None
    with open(csv_filename, 'w') as csv_file:
        if header:
            csv_file.write(header)
        for i, geometry_array, results_array in zip(count(), geometry_arrays, results_arrays):
            geometry_array2 = geometry_array[:, [0, 2, 3]]
            assert geometry_array.shape[1] == 4, geometry_array.shape
            nints = geometry_array2.shape[1]
            nfloats = results_array.shape[1]
            #max_int = geometry_array.max()
            #len_max_int = len(str(max_int))
            #fmt = ('%%%ii,' % (len_max_int)) * nints + '%19.18e,' * nfloa# ts
            fmt = '%d,' * nints + '%19.18e,' * nfloats
            fmt = fmt.rstrip(',')
            # eid, nid, nid1, nid2 -> eid, nid1, nid2
            curve_data = np.concatenate((geometry_array2, results_array), axis=1)
            header2 = f'Curve {i+1:d}\n'
            header2 += 'eid, nid1, nid2, x, y, z, Cp'
            np.savetxt(csv_file, curve_data, fmt=fmt, newline='\n',
                       header=header2, footer='', comments='# ')
            csv_file.write('\n')


def _project_vectors(p1: NDArray3float,
                     p2: NDArray3float,
                     z_global: NDArray3float) -> tuple[NDArray3float, NDArray3float, NDArray3float,
                                                       NDArray3float, NDArray3float, NDArray3float]:
    """
    p1 defines the origin
    p2 defines the x-axis
    k is defined by the z-axis
    k = z / |z|
    xz = p2
    xz /= |xz|
    j = k × xz
    j /= |j|
    i = k × j
    """
    x = p2.astype('float64')
    origin = p1.astype('float64')

    norm_z =  np.linalg.norm(z_global)
    if norm_z == 0.:
        raise RuntimeError(f'p1={p1} is has no length')

    norm_x = np.linalg.norm(x)
    if norm_x == 0.:
        raise RuntimeError(f'p2={p2} is has no length')

    iprime = x / norm_x
    k = z_global / norm_z
    j = np.cross(k, iprime)
    jhat = j / np.linalg.norm(j)
    i = np.cross(jhat, k)

    # we want x to be normal to the plane
    origin_zaxis = origin + k
    origin_xzplane = origin + j

    # add the origin
    xyz2 = origin + i
    return xyz2, i, k, origin, origin_zaxis, origin_xzplane


# def _merge_bodies(local_points_array, global_points_array, result_array):
#     local_points_dict = {}
#     global_points_dict = {}
#     result_dict = {}
#     return local_points_dict, global_points_dict, result_dict
#     return NotImplementedError()


def _cut_face_model_by_coord(log: SimpleLogger,
                             node_ids: np.ndarray,
                             xyz_cid0: np.ndarray,
                             xyz_cid: np.ndarray,
                             elements: Elements,
                             coord: Coord,
                             nodal_result: np.ndarray,
                             plane_atol: float=1e-5,
                             skip_cleanup: bool=True,
                             plane_bdf_filename1: PathLike='plane_face1.bdf',
                             plane_bdf_filename2: PathLike='plane_face2.bdf',
                             plane_y_offset: float=0.0,
                             debug_vectorize: bool=True,
                             stop_on_failure: bool=False,
                             ) -> tuple[bool, np.ndarray, np.ndarray,
                                        tuple[np.ndarray, np.ndarray, np.ndarray]]:
    """
    Cuts a Nastran model with a cutting plane

    Parameters
    ----------
    node_ids : (nnodes, ) int ndarray
        the node ids in the model
    xyz_cid0 : (nnodes, 3) float ndarray
        the node xyzs in global frame
    xyz_cid : (nnodes, 3) float ndarray
        the node xyzs in coord frame
    elements : dict['line2'/'tri3', tuple[eids, element_nodes]]
        line2:
            line_eids : (nline,) int ndarray
                the parent element
            lines :  (nline, 2) int ndarray
                the node ids
        tri3:
            face_eids : (nface,) int ndarray
                the parent element
            faces :  (nface, 3) int ndarray
                the node ids of the CQUAD4s/CTRIA3s
                quads are split into two triangles
    coord : Coord
        the coordinate system to cut the model with
        cutting plane is the y-axis
    nodal_result : (nelements, ) float np.ndarray
        the result to cut the model with
    plane_atol : float; default=1e-5
        A standard parameteric coordinate ranges from [0., 1.].
        This bumps that so it's [-plane, 1+plane_atol].
        The tolerance for a line that's located on the y=0 local plane.
    plane_y_offset : float; default=0.
        shifts the plane ylocation (used to make many slices)
    debug_vectorize : bool; default=True
        verify the vectorization is correct

    Returns
    -------
    is_passed : bool
        was the model cut
    unique_geometry_array : (nelements, 4)
        the cut_edge part is lets you go back to the source node
        [eid, nid_new] + [cut_edge_nid1, cut_edge_nid2]
    unique_results_array : (nelements, 6+nresults)
        xl, yl, zl, xg, yg, zg, resulti
    rods : tuple
        rods_elements_array : (nedge) int ndarray
            [eid_new, nid_new, nid_new + 1]
        rod_nids_array : (2*nedge,) int ndarray
            The node ids in rod_xyz that define the cut edge
        rod_xyzs_array : (2*nedge,3) float ndarray
            The node ids in the local coord that define the cut edge
            # xyz1_local, xyz2_local

    """
    # y direction is normal to the plane
    y_cid = xyz_cid[:, 1]

    tri_eids, tris, _zoffset = elements['tri3']
    ntri = len(tri_eids)

    tet_eids, tets = elements['tet4']
    ntet = len(tet_eids)

    close_tri_eids = []
    close_tet_eids = []
    is_tri_cut = False
    is_tet_cut = False
    if ntri:
        is_tri_cut, close_tris, close_tri_eids = get_close_faces(
            tris, tri_eids, node_ids, y_cid)
        is_tri_cut = True
    if ntet:
        is_tet_cut, close_tets, close_tet_eids = get_close_faces(
            tets, tet_eids, node_ids, y_cid)
        is_tet_cut = True
        raise NotImplementedError(f'tets are not supported; only tris; ntet={ntet}')

    found_cut = len(close_tri_eids) >= 0 or len(close_tet_eids) == 0
    if not found_cut and stop_on_failure:
        ntri = len(tri_eids)
        raise RuntimeError(f'y_cid={y_cid}; ntri={ntri}\n'
                           f'is_tri_cut={is_tri_cut}\n'
                           f'is_tet_cut={is_tet_cut}\n'
                           # f'itri_nodes={itri_nodes.tolist()}'
                           )

    # if len(close_tri_eids) == 0:
    #     found_cut = False
    unique_geometry = None
    unique_results = None
    rods = (None, None, None)
    tets = (None, None, None)
    if not found_cut:
        assert stop_on_failure is False, 'no cuts found'
        # if you're failing here, either:
        #  - your coordinate system is not defined with roughly y down the axis
        #  - your plane normal is not roughly pointing in the y direction
        # check the range of the y values because it'll tell you if you're cutting/marching in the wrong direction
        log.warning(f'  nclose_faces = {len(close_tri_eids):d}; '
                    f'range=[{y_cid.min():g}, {y_cid.min():g}]')
        return found_cut, unique_geometry, unique_results, rods
    log.debug(f'  nclose_faces = {len(close_tri_eids):d}; '
              f'range=[{y_cid.min():g}, {y_cid.min():g}]')

    assert np.array_equal(node_ids, np.unique(node_ids)), 'not sorted or unique'
    if ntri:
        # print('close_faces:')
        # for edge in close_faces:
        #     print(face)
        # print(close_faces)
        iclose_faces = np.searchsorted(node_ids, close_tris.ravel()).reshape(
            close_tris.shape)

        #print('iclose_edges:')
        #print(iclose_edges)
        if len(close_tri_eids) == 0:
            found_cut = False
            log.warning(f'station={y_cid} close_tri_eids={close_tri_eids}')
            return found_cut, unique_geometry, unique_results, rods

        unique_geometry, unique_results, rods = cut_faces(
            node_ids, xyz_cid0, xyz_cid,
            iclose_faces, close_tri_eids,
            nodal_result, coord, plane_atol=plane_atol,
            skip_cleanup=skip_cleanup,
            plane_bdf_filename1=plane_bdf_filename1,
            plane_bdf_filename2=plane_bdf_filename2,
            plane_y_offset=plane_y_offset,
            debug_vectorize=debug_vectorize,
            stop_on_failure=True)
        #print(coord)
        # print(f'geometry:\n{unique_geometry}')
        # print(f'results={unique_results}')

        # print(f'rod_eids={rods[0]}')
        # print(f'rod_xyz_global:\n{rods[1]}')
        # print(f'rod_xyz_local:\n{rods[2]}')
        assert isinstance(rods, tuple), type(rods)
        assert isinstance(rods[0], np.ndarray), rods[0]
        assert isinstance(rods[1], np.ndarray), rods[1]
        assert isinstance(rods[2], np.ndarray), rods[2]

    if ntet:  # pragma: no cover
        raise RuntimeError(f'ntet={ntet:d}')
    return found_cut, unique_geometry, unique_results, rods


def get_close_faces(faces: np.ndarray,
                    face_eids: np.ndarray,
                    node_ids: np.ndarray,
                    y_cid: np.ndarray,
                    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    itri_nodes = np.searchsorted(node_ids, faces)
    ntri = len(face_eids)
    is_tri_cut = is_element_cut(y_cid, itri_nodes, ntri)
    close_faces = faces[is_tri_cut]
    close_face_eids = face_eids[is_tri_cut]
    return is_tri_cut, close_faces, close_face_eids


def get_close_tets(faces: np.ndarray,
                   face_eids: np.ndarray,
                   node_ids: np.ndarray,
                   y_cid: np.ndarray,
                   ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    itri_nodes = np.searchsorted(node_ids, faces)
    ntri = len(face_eids)
    is_tri_cut = is_element_cut(y_cid, itri_nodes, ntri)
    close_faces = faces[is_tri_cut]
    close_face_eids = face_eids[is_tri_cut]
    return is_tri_cut, close_faces, close_face_eids

# def faces_to_tri_faces(face_eids, faces):
#     """splits quads into tris"""
#     tri_face_eids = []
#     tri_faces = []
#     for eid, face in zip(face_eids, faces):
#         if len(face) == 4:
#             n1, n2, n3, n4 = face
#             tri_face_eids.append(eid)
#             tri_face_eids.append(-eid)
#             tri_faces.append((n1, n2, n3))
#             tri_faces.append((n1, n3, n4))
#         else:
#             tri_faces.append(face)
#     return tri_face_eids, tri_faces


def split_to_trias(model: BDF) -> None:
    elements2 = {}
    neids = len(model.elements)
    for eid, elem in model.elements.items():
        elem_a, elem_b = elem.split_to_ctria3(eid, eid + neids)
        elements2[elem_a.eid] = elem_a
        elements2[elem_b.eid] = elem_b
    model.elements = elements2


def cut_faces(node_ids: np.ndarray,
              xyz_cid0: np.ndarray, xyz_cid: np.ndarray,
              tri_ifaces: np.ndarray,
              tri_face_eids: np.ndarray,
              nodal_result: np.ndarray,
              coord: Coord, # CORD2R,
              plane_atol: float=1e-5,
              skip_cleanup: bool=True,
              plane_bdf_filename1: PathLike='plane_face1.bdf',
              plane_bdf_filename2: PathLike='plane_face2.bdf',
              plane_y_offset: float=0.,
              debug_vectorize: bool=True,
              stop_on_failure: bool=False,
              ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Cuts the shell elements

    Parameters
    ----------
    node_ids : (nnodes,) int ndarray
        the node ids for xyz_cid and xyz_cid0
    xyz_cid0 : (nnodes, 3) float ndarray
        the node xyzs in the model
    xyz_cid : (nnodes, 3) float ndarray
        the node xyzs in the model in the local plane
    tri_ifaces : (ntri, 3) int ndarray
        the faces of the model with node indices
    tri_face_eids : (ntri,) int ndarray
        the parent elements
    nodal_result : (nelements, ) float np.ndarray
        the result to cut the model with
    plane_atol : float; default=1e-5
        the tolerance for a line that's located on the y=0 local plane
    skip_cleanup : bool; default=True
        cleanup C and O loops
    plane_y_offset : float; default=0.
        shifts the plane ylocation (used to make many slices)
    stop_on_failure : bool; default=False
        useful for debugging or things you know should be cut

    Returns
    -------
    unique_geometry_array : (nelements, 4)
        the cut_edge part is lets you go back to the source node
        [eid, nid_new] + [cut_edge_nid1, cut_edge_nid2]
    unique_results_array : (nelements, 6+nresults)
        xl, yl, zl, xg, yg, zg, resulti
    rods : tuple
        rods_elements_array : (nedge) int ndarray
            ???
        rod_nids_array : (nedge,2) int ndarray
            ???
        rod_xyzs_array : (nedge,3) float ndarray
            ???

    """
    assert len(tri_face_eids) > 0, tri_face_eids
    #cid = 0
    fbdf1 = None
    fbdf2 = None
    if plane_bdf_filename1:
        fbdf1 = open(plane_bdf_filename1, 'w')
        fbdf1.write('$pyNastran: punch=True\n')
        fbdf1.write('MAT1,1,3.0e7,,0.3\n')
        fbdf1.write('MAT1,2,3.0e7,,0.3\n')

    if plane_bdf_filename2:
        fbdf2 = open(plane_bdf_filename2, 'w')
        fbdf2.write('$pyNastran: punch=True\n')
        fbdf2.write('MAT1,1,3.0e7,,0.3\n')
        fbdf2.write('MAT1,2,3.0e7,,0.3\n')

    assert len(tri_face_eids) > 0, tri_face_eids
    debug_vectorize = False
    tri_face_eids2, tri_ifaces2 = _filter_tri_faces(
        xyz_cid, xyz_cid0,
        tri_face_eids, tri_ifaces, plane_atol,
        debug_vectorize=debug_vectorize)

    if stop_on_failure:
        assert len(tri_face_eids2) > 0, 'no cut faces have been foud...'

    # crossings
    nid_new = 1
    eid_new = 1
    if 0:
        #print('  intersection-eid=%s face=%s' % (eid, face))
        out, rods = _interpolate_face_to_barv(
            tri_face_eids2, tri_ifaces2,
            xyz_cid, xyz_cid0,
            eid_new, nid_new,
            fbdf1, fbdf2,
            nodal_result,
            coord, plane_atol, plane_y_offset=plane_y_offset)
        local_points, global_points, result, geometry = out
        rod_nids, rod_xyzs, rod_eid_nodes = rods
    else:
        local_points_list: list[np.ndarray] = []
        global_points_list: list[np.ndarray] = []
        result_list: list[np.ndarray] = []
        geometry_list: list[np.ndarray] = []

        rod_nids_list: list[Any] = []
        rod_xyzs_list: list[np.ndarray] = []
        rod_eid_nodes_list: list[tuple[int, int, int]] = []
        for eid, iface in zip(tri_face_eids2, tri_ifaces2):
            inid1, inid2, inid3 = iface
            # local element is the triangle in the cut plane
            xyz1_local = xyz_cid[inid1, :]
            xyz2_local = xyz_cid[inid2, :]
            xyz3_local = xyz_cid[inid3, :]

            # global location of the triangle
            xyz1_global = xyz_cid0[inid1, :]
            xyz2_global = xyz_cid0[inid2, :]
            xyz3_global = xyz_cid0[inid3, :]

            #print('  intersection-eid=%s face=%s' % (eid, face))
            eid_new, nid_new = _interpolate_face_to_bar(
                eid, eid_new, nid_new,
                fbdf1, fbdf2,
                node_ids, inid1, inid2, inid3,
                xyz1_local, xyz2_local, xyz3_local,
                xyz1_global, xyz2_global, xyz3_global,
                nodal_result,
                local_points_list, global_points_list,
                geometry_list, result_list,
                rod_nids_list, rod_xyzs_list, rod_eid_nodes_list,
                coord, plane_atol,
                plane_y_offset=plane_y_offset)

            if len(local_points_list) != len(result_list):
                msg = 'lengths are not equal; local_points=%s result=%s' % (
                    len(local_points_list), len(result_list))
                raise RuntimeError(msg)
            if fbdf1 is not None:
                fbdf1.write('$------\n')
            if fbdf2 is not None:
                fbdf2.write('$------\n')
            #print('----------------------')
        if fbdf1 is not None:
            fbdf1.close()
        if fbdf2 is not None:
            fbdf2.close()

    if len(rod_eid_nodes_list) == 0:
        os.remove(plane_bdf_filename1)

    if len(geometry_list) == 0:
        if stop_on_failure:
            raise RuntimeError('no cut faces found...')
        return None, None, (None, None, None)
    # unused_local_points_array = np.array(local_points_list)
    # unused_global_points_array = np.array(global_points_list)
    results = np.array(result_list)
    #print('*result_list', result_list)
    #print('*results_array', results_array, type(results_array))

    geometry = np.array(geometry_list, dtype='int32')
    rod_eid_nodes = np.array(rod_eid_nodes_list, dtype='int32')
    rod_nids = np.array(rod_nids_list, dtype='int32')
    rod_xyzs = np.array(rod_xyzs_list, dtype='float64')
    if 0:
        print(f'rod_eid_nodes_good:\n{rod_eid_nodes}')
        print(f'rod_nids_good:\n{rod_nids}')
        print(f'rod_xyzs_good:\n{rod_xyzs}')
    rods = (rod_eid_nodes, rod_nids, rod_xyzs)

    nelemi = len(rod_eid_nodes)
    # nnodei = len(rod_nids)
    nnodei = 4 * nelemi
    # assert nelemi * 4 == nnodei, (nelemi, nnodei)
    # print(nelemi, nnodei)
    assert rod_eid_nodes.shape[1] == 3, rod_eid_nodes.shape
    assert rod_nids.ndim == 1, rod_nids.shape
    # assert len(rod_nids) == nnodei, f'nelem={nelemi} nnodei={nnodei} rod_nids={rod_nids.shape}'

    # generally close, but found an off by 1 case
    # assert geometry.shape == (2*nelemi, 4), f'geometry.shape={geometry.shape} nelemi={nelemi} 2*nelemi={2*nelemi}'

    # assert rod_xyzs.shape == (nnodei, 3), rod_xyzs.shape

    unique_geometry, unique_results = _unique_face_rows(
        geometry, results, node_ids, skip_cleanup=skip_cleanup)
    #print('*unique_results', unique_results, type(unique_results))
    return unique_geometry, unique_results, rods


def _filter_tri_faces(xyz_cid: np.ndarray,
                      xyz_cid0: np.ndarray,
                      tri_face_eids: np.ndarray,
                      tri_ifaces: np.ndarray,
                      plane_atol: float,
                      debug_vectorize: bool=True,
                      ) -> tuple[np.ndarray, np.ndarray]:
    """
    Filters triangles that do not cross the y=0 line
    Either they stay on the +y or -y side.

    Parameters
    ----------
    xyz_cid : (nnode, 3) float ndarray
        points in a local frame, but y is correct???
    xyz_cid0 : (nnode, 3) float ndarray
        points in global frame
    tri_face_eids: (ntri,) in ndarray
        tri element ids
    tri_ifaces: (ntri, 3) int ndarray
        tri node indices into xyz_cid/xyz_cid0
    plane_atol: float
        the tolerance for a line that's located on the y=0 local plane
    debug_vectorize : bool; default=True
        verify the vectorization is correct

    """
    assert isinstance(tri_face_eids, np.ndarray)
    assert isinstance(tri_ifaces, np.ndarray)
    neid = len(tri_face_eids)
    tri_face_eids2 = []
    tri_ifaces2 = []

    # xyz1_locals = xyz_cid[tri_faces[:, 0]]
    # xyz2_locals = xyz_cid[tri_faces[:, 1]]
    # xyz3_locals = xyz_cid[tri_faces[:, 2]]
    # y1_locals = xyz1_locals[:, 1]
    # y2_locals = xyz2_locals[:, 1]
    # y3_locals = xyz3_locals[:, 1]
    # y_locals = np.column_stack([y1_locals, y2_locals, y3_locals])
    # y_locals2 = xyz_cid[:, 1][tri_faces]
    # y_locals3 = xyz_cid[tri_faces, 1]
    # assert np.array_equal(y_locals, y_locals2)
    # assert np.array_equal(y_locals, y_locals3)
    # assert len(is_same_sign) == neid
    y1_locals = xyz_cid[tri_ifaces[:, 0], 1]

    y_locals = xyz_cid[tri_ifaces, 1]
    y_globals = xyz_cid0[tri_ifaces, 1]

    y_local_signs = np.sign(y_locals)
    is_same_signs = (
        (y_local_signs[:, 0] == y_local_signs[:, 1]) &
        (y_local_signs[:, 0] == y_local_signs[:, 2])
    )
    assert bool(np.any(is_same_signs)) is False, (is_same_signs, np.any(is_same_signs))
    # abs_y_globals = np.abs(y_globals)
    # is_far_from_plane = np.all(abs_y_globals > plane_atol, axis=1)

    yg123_y1 = np.column_stack([y_globals, y1_locals])
    maxi = yg123_y1.max(axis=1)
    mini = yg123_y1.min(axis=1)
    is_close = np.isclose(mini, maxi, atol=plane_atol)
    assert len(is_close) == neid

    filter_face = ~(
        is_same_signs |
        # (is_far_from_plane & is_same_signs) |
        is_close
    )
    # print(f'same_sign0   = {is_same_signs[:4]}')
    # print(f'is_close0    = {is_close[:4]}')
    # print(f'filter_face0 = {filter_face[:4]}')
    assert len(filter_face) == neid
    tri_face_eids3 = tri_face_eids[filter_face]
    tri_ifaces3 = tri_ifaces[filter_face, :]

    if debug_vectorize:
        keep_ids = np.full(neid, False, dtype='bool')
        for i, eid, iface in zip(count(), tri_face_eids, tri_ifaces):
            inid1, inid2, inid3 = iface
            # xyz1_local = xyz_cid[inid1]
            # xyz2_local = xyz_cid[inid2]
            # xyz3_local = xyz_cid[inid3]
            # xyz1_global = xyz_cid0[inid1]
            # xyz2_global = xyz_cid0[inid2]
            # xyz3_global = xyz_cid0[inid3]
            y1_local = xyz_cid[inid1, 1]
            y2_local = xyz_cid[inid2, 1]
            y3_local = xyz_cid[inid3, 1]

            y_local = xyz_cid0[iface, 1]
            abs_y_local = np.abs(y_local)
            #abs_y1_local = np.abs(y1_local)
            #abs_y2_local = np.abs(y2_local)
            #abs_y3_local = np.abs(y3_local)
            is_same_sign = np.sign(y1_local) == np.sign(y2_local) == np.sign(y3_local)
            is_far_from_plane = all(np.greater(abs_y_local, plane_atol))
            # print("  y_local = %s" % y_local)
            #print('  xyz1-local=%s xyz2-local=%s' % (xyz1_local, xyz2_local))
            #print('  xyz1-global=%s xyz2-global=%s' % (xyz1_global, xyz2_global))
            # if i in [124, 143, 144]: # , 163, 164
            #     print(f'  {i}: y_local: [{y1_local}, {y2_local}, {y3_local}]')
            #     print(f'  {i}: is_same_sign={is_same_sign} is_far_from_plane={is_far_from_plane}')
            if is_far_from_plane and is_same_sign:
                #print('  far-face=%s' % str(face))
                #print('skip y1_local=%.3f y2_local=%.3f plane_atol=%.e' % (
                    #y1_local, y2_local, plane_atol))
                continue
            elif np.allclose(y_local, y1_local, atol=plane_atol): # dot
                continue
                #print('  on_edge y12-face=%s' % (face))
                #print('  xyz1-local=%s' % (xyz1_local,))
                #print('  xyz2-local=%s' % (xyz2_local,))
                #print('  xyz3-local=%s' % (xyz3_local,))
                #eid_new, nid_new = _face_on_edge(eid_new, nid_new, face,
                                                 #xyz1_local, xyz2_local,
                                                 #cid, mid, area, J, bdf, geometry, result)
            #elif np.allclose(y2_local, y3_local, atol=plane_atol):
            #elif np.allclose(y1_local, y3_local, atol=plane_atol):

            elif is_same_sign:  # Labs == Lpos
                #print('  same sign-face=%s' % (face))
                # same sign, so no crossing
                #print('*edge =', edge)
                #print("  xyz1_global=%s xyz2_global=%s" % (xyz1_global, xyz2_global))
                #print("  xyz1_local =%s xyz2_local =%s" % (xyz1_local, xyz2_local))
                continue
            tri_face_eids2.append(eid)
            tri_ifaces2.append(iface)
            keep_ids[i] = True
            # print(f'filter_face[{i}] = {filter_face[i]}')

        assert len(keep_ids) == len(filter_face)
        is_equal = np.array_equal(keep_ids, filter_face)
        if not is_equal:  # pragma: no cover
            diff = np.logical_xor(keep_ids, filter_face)
            ibad = np.where(diff != 0)[0]
            ibadn = ibad[:3]
            # print(f'y_globals = \n'
            #       f'{y_globals[ibadn,:]}')
            # print(f'y_global_signs = \n'
            #       f'{y_global_signs[ibadn,:]}')
            msg = (
                f'ibad = {ibadn}\n'
                f'y_locals = \n'
                f'{y_locals[ibadn,:]}\n'
                f'y_local_signs = \n'
                f'{y_local_signs[ibadn,:]}\n'
                f'  same_sign   = {is_same_signs[ibadn]}\n'
                f'  is_close    = {is_close[ibadn]}\n'
                f'  filter_face = {filter_face[ibadn]}\n'
            )
            raise RuntimeError(msg)

        nout = len(tri_ifaces2)
        assert np.array_equal(keep_ids, filter_face)
        if nout > 0:
            assert filter_face.sum() == nout
            tri_ifaces2 = np.array(tri_ifaces2, dtype='int32')
            # tri_face_eids3 = tri_face_eids[keep_ids]
            # tri_faces3 = tri_faces[keep_ids, :]
            assert np.array_equal(tri_face_eids2, tri_face_eids3)
            assert tri_ifaces2.shape == tri_ifaces3.shape, (tri_ifaces2.shape, tri_ifaces3.shape)
            assert np.allclose(tri_ifaces2, tri_ifaces3)
            assert np.array_equal(tri_ifaces2, tri_ifaces3)
    return tri_face_eids3, tri_ifaces3


def _unique_face_rows(geometry_array: np.ndarray,
                      results_array: np.ndarray,
                      node_ids: np.ndarray,
                      skip_cleanup: bool=True) -> tuple[np.ndarray, np.ndarray]:
    """
    Returns
    -------
    unique_geometry_array : (nelements, 3?)
        eid, ???, ???
    unique_results_array : (nelements, 6+nresults)
        xl, yl, zl, xg, yg, zg, resulti
    skip_cleanup : bool; default=True
        cleanup C and O loops

    """
    #print(geometry_array)
    #iedges = geometry_array[:, 1:]
    #geometry_array[:, 1:] = nodes[iedges.flatten()].reshape(iedges.shape)
    #myrow = None

    # eid, nid, inid1, inid2
    # cut it as [eid, nid, | inid, inid2]
    # | = 2
    n = 2
    for irow, row in enumerate(geometry_array):
        #if row[0] == 11029:
            #myrow = irow
            #print('ids=%s' % row[1:])
            #print('nids=%s' % nodes[row[1:]])

        out = node_ids[row[n:]]
        geometry_array[irow, n:] = out

    #print('geometry_array:')
    #print(geometry_array)
    # eid, nid, n1, n2
    edges = geometry_array[:, n:]
    #print(edges)
    #print(','.join([str(val) for val in np.unique(edges)]))
    #print('geom =', geometry_array[myrow, :])

    # axis added in numpy 1.13
    unused_unique_edges, unique_edge_index = np.unique(
        edges,
        return_index=True, return_inverse=False, return_counts=False,
        axis=0)
    unique_geometry_array = geometry_array[unique_edge_index, :]
    unique_results_array = results_array[unique_edge_index, :]
    #for i in unique_edge_index:
        #(eid, nid1, nid2) = geometry_array[i, :]
        #if nid1 == 192 or nid2 == 192:
            #print('i=%s eid=%s nid1=%s nid2=%s' % (i, eid, nid1, nid2))
        #print(geometry_array[i, :])

    unused_iedges, unique_geometry_array2, unique_results_array2 = connect_face_rows(
        unique_geometry_array, unique_results_array, skip_cleanup=skip_cleanup)
    #print('iedges =', unused_iedges)
    return unique_geometry_array2, unique_results_array2


def connect_face_rows(geometry_array: np.ndarray,
                      results_array: np.ndarray,
                      skip_cleanup: bool=True,
                      ) -> tuple[list[Any], list[np.ndarray], list[np.ndarray]]:
    """
    Connects the faces by taking the count of how many times each node
    is used.  If a node is not used twice, then it is a starting/ending point,
    so we can find the C-shaped loops and O-shaped loops.  This is not intended
    to handle 3+ connected points, only 1 or 2.

    Parameters
    ----------
    skip_cleanup: bool; default=True
        cleanup C and O loops

    """
    # temp
    nedges = geometry_array.shape[0]
    #print('skip_cleanup=%s' % skip_cleanup)
    if skip_cleanup:
        iedges = np.arange(0, nedges)
        return [iedges], [geometry_array], [results_array]

    # TODO: need to handle the dot case first

    # grab (nid1, nid2) columns
    eid_edges = geometry_array
    eids_backup = geometry_array[:, 0]
    geometry_array[:, 0] = np.arange(0, nedges)
    edges = geometry_array[:, 1:]  # nodes, not inodes

    nodes, counts = np.unique(edges, return_counts=True)
    ibad = np.where(counts != 2)[0]
    include_end = False
    if len(ibad) == 0:
        ibad = np.array([0])
        include_end = True
    #print('ibad = ', ibad)
    node_start_end = nodes[ibad].tolist()
    #print('node_start_end = ', node_start_end)
    if len(ibad) == 2 or 1:
        iedges: list[int] = []
        iedges_all = []
        #print("ibad = %s" % ibad)
        #print("edges:")
        #print(edges)
        #print('nodes =', nodes)
        #print('counts =', counts)
        nid_start = node_start_end[0]
        node_start_end.remove(nid_start)
        #print('nid_start = %s' % nid_start)

        nedges = edges.shape[0]
        all_irows = list(range(nedges)) #np.arange(0, nedges)
        #print('------------')
        while len(all_irows):
            #print('all_irows =',all_irows)
            #print(eid_edges)
            irows = np.where(nid_start == edges)[0]
            if len(irows) == 0:
                # finished an O-ring or a C-ring
                if nid_start in node_start_end:
                    node_start_end.remove(nid_start)
                    nid_start = node_start_end[0]
                    node_start_end.remove(nid_start)
                else:
                    #print("**missing 1")
                    # include_end=True
                    iedges.append(iedges[0])
                    nid_start = edges[0, 0]
                    node_start_end = []

                #print('nid_end=%s' % nid_start)
                #print('*iedges=%s' % iedges)
                iedges_all.append(iedges)
                iedges = []
                continue
            irow = irows[0]
            #print('irow =', irow)

            eid_nodes_row = eid_edges[irow]
            eid = eid_nodes_row[0]
            nodes_list = eid_nodes_row[1:].tolist()
            #print('eid = %s' % eid)
            #print('nodes = %s' % nodes_list)
            nodes_list.remove(nid_start)

            nid_start = nodes_list[0]
            iedges.append(eid)
            #print('nid = %s' % nid_start)
            all_irows.remove(irow)
            #print('iedges =', iedges)
            #print('all_irows =', all_irows)

            eid_edges = eid_edges[all_irows, :]
            edges = edges[all_irows, :]
            nedges = edges.shape[0]
            all_irows = list(range(nedges))
            #print('------------')
        #print('iedges =', iedges)
        if include_end:
            iedges.append(iedges[0])
        if iedges:
            iedges_all.append(iedges)
        geometry_array[:, 0] = eids_backup
        #print('end!!!')
    else:  # pragma: no cover
        print("ibad = %s" % ibad)
        print("ibad.shape", ibad.shape)
        print("len(ibad) = %s" % len(ibad))
        print('nodes =', nodes)
        print('counts =', counts)
        print('unique = ', nodes[ibad])
        print(','.join([str(val) for val in nodes[ibad]]))

    geometry, results = iedges_to_geometry_results(
        iedges_all, geometry_array, results_array)
    #print(results, type(results))
    return iedges_all, geometry, results

def iedges_to_geometry_results(iedges_all,
                               geometry_array: np.ndarray,
                               results_array: np.ndarray,
                               ) -> tuple[list[np.ndarray], list[np.ndarray]]:
    """
    Takes the iedges and slices the geometry/results to isolate the rings
    or C shapes.
    """
    #print("iedges_all =", iedges_all)
    geometry = []
    results = []
    for iedges in iedges_all:
        geometryi = geometry_array[iedges, :]
        resultsi = results_array[iedges]
        geometry.append(geometryi)
        results.append(resultsi)
    return geometry, results

def _face_on_edge(eid: int, eid_new: int,
                  nid_new: int, mid: int,
                  area: float, J: float,
                  fbdf1: TextIO,
                  inid1: int, inid2: int, unused_inid3: int,
                  xyz1_local: np.ndarray, xyz2_local: np.ndarray, unused_xyz3_local: np.ndarray,
                  xyz1_global: np.ndarray, xyz2_global: np.ndarray, unused_xyz3_global: np.ndarray,
                  nodal_result: np.ndarray,
                  local_points, global_points,
                  geometry, result,
                  rod_elements, rod_nids, rod_xyzs,
                  unused_plane_atol: float) -> tuple[int, int]:
    """is this function necessary?"""
    #raise NotImplementedError('on edge-y1')
    #print('  y-sym; nid1=%s nid2=%s edge=%s' % (nid1, nid2, str(edge)))
    #print('     xyz1=%s xyz2=%s' % (xyz1_global, xyz2_global))
    cid = 0

    # TODO: hardcoded and wrong
    nid_a = inid1
    nid_b = inid2

    out_grid1 = ['GRID', nid_new, cid, ] + xyz1_local.tolist()
    out_grid2 = ['GRID', nid_new + 1, cid, ] + xyz2_local.tolist()
    conrod = ['CONROD', eid_new, nid_new, nid_new + 1, mid, area, J]
    conm2 = ['CONM2', eid_new+1, nid_new, 0, 100.]
    if fbdf1 is not None:
        fbdf1.write(print_card_8(out_grid1))
        fbdf1.write(print_card_8(out_grid2))
        fbdf1.write(print_card_8(conrod))
        fbdf1.write(print_card_8(conm2))
    rod_elements.append([eid_new, nid_new, nid_new + 1])
    rod_nids.extend([nid_new, nid_new + 1])
    rod_xyzs.append([xyz1_local, xyz2_local])

    local_points.append(xyz1_local)
    local_points.append(xyz2_local)

    global_points.append(xyz1_global)
    global_points.append(xyz2_global)

    # unused_x1, unused_y1, unused_z1 = xyz1_local
    # unused_x2, unused_y2, unused_z2 = xyz2_local
    x1g, y1g, z1g = xyz1_global
    x2g, y2g, z2g = xyz2_global
    result1 = nodal_result[inid1]
    result2 = nodal_result[inid2]
    #nid1, x1, y1, z1,
    #nid2, x2, y2, z2,

    geometry.append([eid, nid_new, nid_a, nid_b])
    result.append([x1g, y1g, z1g, result1])
    result.append([x2g, y2g, z2g, result2])

    eid_new += 2
    nid_new += 2
    return eid_new, nid_new


# tri_face_eids2,
# tri_ifaces2,
# xyz_cid, xyz_cid0,
# eid_new, nid_new, mid, area, J,
# fbdf1, fbdf2,
# nodal_result,
# coord, plane_atol, plane_y_offset = plane_y_offset)

def _interpolate_face_to_barv(eids: np.ndarray,
                              tri_ifaces: np.ndarray,
                              xyz_cid: np.ndarray,
                              xyz_cid0: np.ndarray,
                              eid_new: int, nid_new: int,
                              mid: int, area: float, J: float,
                              fbdf1: Optional[TextIO | StringIO],
                              fbdf2: Optional[TextIO | StringIO],
                              nodal_result: np.ndarray,
                              coord: CORD2R,
                              plane_atol: float,
                              plane_y_offset: float=0.):
    """
    Parameters
    ----------
    fbdf1 : TextIO
        open file for the local element cross section;
        one file per cross section
    fbdf2 : TextIO
        open file for the global element cross section;
        one file for all cross sections?
    plane_y_offset : float; default=0.
        shifts the plane ylocation (used to make many slices)

    These edges have crossings.  We rework:
     y = m*x + b

    into the long form:
     y = (y2-y1) / (x2-x1) * (x-x1) + y1

    to get:
      y = y2 * (x-x1)/(x2-x1) + y1 * (1 - (x-x1)/(x2-x1))

    or:
      p = (x-x1)/(x2-x1)  # percent
      y = y2 * p + y1 * (1 - p)

    Then we sub the y for the point (3 floats) and sub out x for the
    y-coordinate:
        percent = (y - y1_local) / (y2_local - y1_local)
        avg_xyz = xyz2  * percent + xyz1  * (1 - percent)

    Then we just crank the formula where we set the value of "y" to 0.0:

        percent = (0. - y1_local) / (y2_local - y1_local)

    That's how you do 1 edge, so we do this 3 times.  One of the edges
    won't be a crossing (the percent is not between 0 and 1.), but 2
    edges are.  Thus, two points create a line.

    We also need to handle the dot case.  We're using a triangle
    (nodes 1, 2, and 3), so we have 3 vectors:
        e0 = e12 = p2 - p1
        e1 = e13 = p3 - p1
        e2 = e23 = p3 - p2

    As mentioned previously, only two vectors are used (e.g., e12 and e13).
    When combined with the percentage, we find that for a dot, using e12
    and e13, node 1 must be a source (both vectors originate from node 1).
    Thus the percentages for e12=0. and e13=0.  Similarly, node 3 is a
    sink (both vectors end at node 3) and node 2 is a corner/mixed (one
    vector ends at node 2).  In summary:

    Node Combination Percentages for Dot
    ==== =========== ===================
    1    e12, e13    0., 0.
    2    e12, e23    1., 0.
    3    e13, e23    1., 1.
    """
    local_points_list: list[np.ndarray] = []
    global_points_list: list[np.ndarray] = []
    result_list: list[np.ndarray] = []
    geometry_list: list[np.ndarray] = []

    rod_nids_list: list[np.ndarray] = []
    rod_xyzs_list: list[np.ndarray] = []
    rod_elements_list: list[np.ndarray] = []

    inid1 = tri_ifaces[:, 0]
    inid2 = tri_ifaces[:, 1]
    inid3 = tri_ifaces[:, 2]
    xyz1_locals = xyz_cid[tri_ifaces[:, 0], :]
    xyz2_locals = xyz_cid[tri_ifaces[:, 1], :]
    xyz3_locals = xyz_cid[tri_ifaces[:, 2], :]
    xyz1_globals = xyz_cid0[tri_ifaces[:, 0], :]
    xyz2_globals = xyz_cid0[tri_ifaces[:, 1], :]
    xyz3_globals = xyz_cid0[tri_ifaces[:, 2], :]

    save_bdf_data = (fbdf1 is not None or fbdf2 is not None)
    #print('edge =', edge)
    #if eid == 11029:
        #print('eid=%s inid1=%s, inid2=%s, inid3=%s' % (eid, inid1, inid2, inid3))
        #print('nid1=%s, nid2=%s, nid3=%s' % (nodes[inid1], nodes[inid2], nodes[inid3]))

    # (nid_index, xyz in local frame, xyz in global frame
    edge12 = ((inid1, xyz1_locals, xyz1_globals),
              (inid2, xyz2_locals, xyz2_globals))  # edge 1-2
    edge23 = ((inid2, xyz2_locals, xyz2_globals),
              (inid3, xyz3_locals, xyz3_globals))  # edge 2-3
    edge31 = ((inid1, xyz1_locals, xyz1_globals),
              (inid3, xyz3_locals, xyz3_globals))  # edge 1-3
    edges = (edge12, edge23, edge31)

    neid = len(eids)
    # eids_new = np.arange(1, neid+1, dtype='int32')

    # has to be at least 3; 10 is nice
    # nnodes_each = 10
    # nids_all = np.arange(1, nnodes_each*neid+1, dtype='int32').reshape(neid, nnodes_each)
    # nids_new = nids_all[:, 0]
    # nid_a_prime = nids_new
    # nid_b_prime = nids_new + 1
    # not used, but we mabye calculated a dot that we'll filter
    # so we need to allocate for it
    # nid_c_prime = nids_new + 2

    #projected_points = []
    #lengths = []

    # we need to prevent dots
    is_result = nodal_result is not None

    sid = 1
    msg1s = []
    msg2s = []
    i_values = np.full((neid, 3), -1, dtype='int32')
    percent_values = np.full((neid, 3), np.nan, dtype='float64')
    for i, (point1, point2) in enumerate(edges):
        all_true = np.full(neid, True, dtype='bool')
        (inids_a, p1_locals, p1_globals) = point1
        (inids_b, p2_locals, p2_globals) = point2
        assert len(inids_a) == len(p1_locals)
        assert len(inids_a) == len(p1_globals)
        assert len(inids_a) == len(inids_b)
        assert len(inids_a) == len(p2_locals)
        assert len(inids_a) == len(p2_globals)
        #print('  inid_a=%s, p1_local=%s, p1_global=%s' % (inid_a, p1_local, p1_global))
        #print('  inid_b=%s, p2_local=%s, p2_global=%s' % (inid_b, p2_local, p2_global))
        py1_locals = p1_locals[:, 1]
        py2_locals = p2_locals[:, 1]
        #length = np.linalg.norm(p2_global - p1_global)
        #lengths.append(length)
        dy = py2_locals - py1_locals
        assert len(dy) == neid, (len(dy), neid)

        # We choose to ignore the triangle edge on/close to the symmetry plane.
        # Instead, we use the neighboring projected edges as it's more correct.
        # Also, that way do things in a more consistent way.
        iclose = np.isclose(dy, 0.0, atol=plane_atol)
        if iclose.sum():
            print(f'neid={neid}; iclose.sum()={iclose.sum()}')
            all_true[iclose] = False
        ivalid1 = ~iclose
        if ivalid1.sum() == 0:
            # everything was filtered
            continue
            # raise RuntimeError('isvalid1=False')
        # if np.allclose(dy, 0.0, atol=plane_atol):
        #     continue

        percents = np.full(neid, 0.5, dtype='float64')
        # the second number is on the top
        # print(len(percents), len(py1_locals), len(dy))
        percenti = -py1_locals[ivalid1] / dy[ivalid1]
        percents[ivalid1] = percenti
        abs_percent_shifted = np.abs(percents - 0.5)
        #print('  percent = %s' % percent)
        #print('  abs_percent_shifted = %s' % abs_percent_shifted)

        # catching the case where all edges will intersect with the plane
        # if the edges are extended to infinity
        #
        # a "valid" percent is ranged from [0.-tol, 1.+tol], so:
        # b = [0.-tol, 1.+tol] - 0.5 = [-0.5-tol, 0.5+tol] # is the same thing
        # in_range = abs(b) < 0.5+tol
        #
        in_range = abs_percent_shifted < 0.5 + plane_atol
        in_range2 = -plane_atol <= percents <= (1 + plane_atol)
        assert np.assert_equal(in_range, in_range2)

        ivalid2 = in_range
        # if not in_range:
        #     #print('  **too big...\n')
        #     continue
        if ivalid2.sum() == 0:
            # everything was filtered
            continue
            # raise RuntimeError('isvalid2=False')

        #-------------------------
        ivalid = (ivalid1 & ivalid2)
        nvalid = ivalid.sum()
        assert len(inids_a) == neid
        assert len(ivalid1) == neid
        assert len(ivalid2) == neid
        assert len(ivalid) == neid
        percent_col = percents[ivalid]
        percent = percent_col[:, np.newaxis]
        if 0:
            # eids_valid = eids[ivalid]
            inid_a = inids_a[ivalid]
            inid_b = inids_b[ivalid]
            p1_local = p1_locals[ivalid]
            p2_local = p2_locals[ivalid]
            p1_global = p1_globals[ivalid]
            p2_global = p2_globals[ivalid]
            cut_edgei = np.column_stack([inid_a, inid_b])
            cut_edgei.sort(axis=1)
            assert cut_edgei is not None
            avg_local  = p2_local  * percent + p1_local  * (1 - percent)
            avg_global = p2_global * percent + p1_global * (1 - percent)
            #projected_points.append(avg_global)

            # we calculated all intersections that made it here
            # we accidently added one extra point, so we need
            # a delta point size of 3
            local_points_temp.append(avg_local)
            global_points_temp.append(avg_global)

            #print('  inid1=%s inid2=%s edge1=%s' % (inid1, inid2, str(edge1)))
            #print('    xyz1_local=%s xyz2_local=%s' % (xyz1_local, xyz2_local))
            #print('    avg_local=%s' % avg_local)
            #print('    avg_global=%s' % avg_global)
            # ['GRID', nid_new, cp=None, x, y, z]
            rod_nids.append(nids_new)
            rod_xyzs.append(avg_local)
            if save_bdf_data:
                for nid_new, avg_locali, avg_globali in zip(nids_new, avg_local, avg_global):
                    out_grid1 = ['GRID', nid_new, None, ] + list(avg_locali)
                    out_grid2 = ['GRID', nid_new, None, ] + list(avg_globali)
                    #rod_elements, rod_nids, rod_xyzs
                    out_grid1[4] += plane_y_offset
                    msg1s.append(out_grid1)
                    msg2s.append(out_grid2)

            #print('  ', out_grid1)
            #print('  plane_atol=%s dy=%s\n' % (plane_atol, dy))
            eids_valid = eids[ivalid]
            if is_result:
                result1 = nodal_result[inids_a]
                result2 = nodal_result[inids_b]
                resulti = result2 * percent + result1 * (1 - percent)
                if save_bdf_data:
                    for val in resulti:
                        out_temp = ['TEMP', sid, nid_new, val] #+ resulti.tolist()
                        msg1s.append(out_temp)
                        msg2s.append(out_temp)

                assert len(eids) == len(nids_new), (len(eids), len(nids_new))
                assert len(eids_valid) == len(cut_edgei), (len(eids_valid), len(cut_edgei))
                geom_datai = np.column_stack([eids_valid, nids_new[ivalid], cut_edgei])
                # geom_datai = [eid, nid_new] + cut_edgei
                # TODO: doesn't handle results of length 2+
                result_datai = np.column_stack([avg_local, avg_global, resulti])
                # result_datai = [xl, yl, zl, xg, yg, zg, resulti]
            else:
                assert len(eids) == len(nids_new), (len(eids), len(nids_new))
                assert len(eids_valid) == len(cut_edgei), (len(eids[ivalid]), len(cut_edgei))
                geom_datai = np.column_stack([eids_valid, nids_new[ivalid], cut_edgei])
                # geom_datai = [eid, nid_new] + cut_edgei
                # result_datai = [xl, yl, zl, xg, yg, zg]
                result_datai = np.column_stack([avg_local, avg_global])
                assert len(result_datai) == nvalid, (len(result_datai), nvalid)

            geometry_temp.append(geom_datai)
            results_temp.append(result_datai)
        i_values[ivalid] = i
        percent_values[ivalid, i] = percent_col

    itri, i01, i02, i12 = _is_dotv(i_values, percent_values, plane_atol)
    ntri = itri.sum()
    if ntri == 0:
        return
    ninitial = len(itri)
    del i_values, itri, ntri

    # [1, 2]
    # [3, 4]
    # [5, 6]
    # ...
    nids_all = np.arange(1, 2*ninitial+1, dtype='int32').reshape(ninitial, 2)
    # nids_new = nids_all[:, 0]

    # nid_a_prime = nids_new
    # nid_b_prime = nids_new + 1
    nid_a_prime = nids_all[:, 0]
    nid_b_prime = nids_all[:, 1]
    iloops = [
        (0, 1, i01),
        (0, 2, i02),
        (1, 2, i12),
    ]

    # edges = (edge12, edge23, edge31)

    # we have to store the data for each valid edge of the
    # triangle-plane intersection
    #
    # make two GRIDs
    # then make a conrod between the GRIDs
    is_out = False
    for e0_e1_iloop in iloops:
        # go back over each correct edge pair
        e0, e1, iloop = e0_e1_iloop
        sumi = int(iloop.sum())
        if sumi == 0:
            continue

        is_out = True
        edges0 = edges[e0]
        edges1 = edges[e1]
        eids_valid = eids[iloop]
        assert iloop.sum(), ((e0, e1), sumi)

        nids_a_primei = nid_a_prime[iloop]
        nids_b_primei = nid_b_prime[iloop]

        iedges = (e0, e1)
        edgesi = (edges0, edges1)
        nids_grids = (nid_a_prime, nid_b_prime)  # correct length; no slicing

        # add an interpolated GRID on the edge
        for iedge, points, nids_grid in zip(iedges, edgesi, nids_grids):
            point1, point2 = points
            inids_a, p1_locals, p1_globals = point1
            inids_b, p2_locals, p2_globals = point2

            percent = percent_values[iloop, iedge][:, np.newaxis]
            inid_a = inids_a[iloop]
            inid_b = inids_b[iloop]
            # nids_a = nid_a_prime[iloop]
            # nids_b = nid_b_prime[iloop]
            p1_local = p1_locals[iloop]
            p2_local = p2_locals[iloop]
            p1_global = p1_globals[iloop]
            p2_global = p2_globals[iloop]

            cut_edgei = np.column_stack([inid_a, inid_b])
            assert len(eids_valid) == len(inid_a), (len(eids_valid), len(inid_a))
            assert len(eids_valid) == len(nids_grid), (len(eids_valid), len(nids_grid))
            geom_datai = np.column_stack([eids_valid, nids_grid, cut_edgei])

            avg_local  = p2_local  * percent + p1_local  * (1 - percent)
            avg_global = p2_global * percent + p1_global * (1 - percent)
            result_datai = np.column_stack([avg_local, avg_global])
            if is_results:
                bad_results
            local_points.extend(avg_local)
            global_points.extend(avg_global)
            geometry.extend(geom_datai)
            result.append(result_datai)

            assert len(nids_grids) == len(avg_local)
            assert len(nids_grids) == len(avg_global)
            rod_nids.append(nids_grids)
            rod_xyzs.append(avg_local)
            if save_bdf_data:
                for nidi, avg_locali, avg_globali in zip(nids_grids, avg_local, avg_global):
                    out_grid1 = ['GRID', nidi, '', ] + list(avg_locali)
                    out_grid2 = ['GRID', nidi, '', ] + list(avg_globali)
                    # rod_elements, rod_nids, rod_xyzs
                    out_grid1[4] += plane_y_offset
                    msg1s.append(out_grid1)
                    msg2s.append(out_grid2)

        # now that we have two GRIDs, draw a line
        rod_datai = np.column_stack([eids_valid, nids_a_primei, nids_b_primei])
        rod_elements.append(rod_datai)
        if save_bdf_data:
            conrod_msgs = []
            # if there are 3 nodes in the cut edge, it's fine
            # we'll take the first two
            for eid, nida, nidb in zip(eids_valid, nids_a_primei, nids_b_primei):
                conrod = ['CONROD', eid, nida, nidb, mid, area, J]
                conrod_msgs.append(print_card_8(conrod))

            conrod_msg = ''.join(conrod_msgs)
            if fbdf1 is not None:
                msg1 = ''.join(print_card_8(msg) for msg in msg1s)
                fbdf1.write(msg1)
                fbdf1.write(conrod_msg)
                fbdf1.close()
            if fbdf2 is not None:
                msg2 = ''.join(print_card_8(msg) for msg in msg2s)
                fbdf2.write(msg2)
                fbdf2.write(conrod_msg)
                fbdf2.close()

    assert len(local_points), local_points
    assert len(rod_nids), rod_nids
    assert is_out, is_out
    out = local_points, global_points, result, geometry

    # rod_elements.append([eid_new, nid_new, nid_new + 1])
    # rod_nids.extend([nid_new, nid_new + 1])
    # rod_xyzs.append([xyz1_local, xyz2_local])
    rods = (rod_nids, rod_xyzs, rod_elements)
    return out, rods


def _interpolate_face_to_bar(eid: int, eid_new: int,
                             nid_new: int,
                             fbdf1: TextIO, fbdf2: TextIO,
                             node_ids : np.ndarray,
                             inid1: int, inid2: int, inid3: int,
                             xyz1_local: np.ndarray, xyz2_local: np.ndarray, xyz3_local: np.ndarray,
                             xyz1_global: np.ndarray, xyz2_global: np.ndarray, xyz3_global: np.ndarray,
                             nodal_result,
                             local_points_list: list[np.ndarray],
                             global_points_list: list[np.ndarray],
                             geometry_list: list[np.ndarray],
                             result_list: list[np.ndarray],
                             # eid, nid_a_prime, nid_b_prime
                             rod_nids_list: list[int],
                             rod_xyzs_list: list[np.ndarray],
                             rod_eid_nodes_list: list[tuple[int, int, int]],
                             coord: CORD2R,
                             plane_atol: float,
                             plane_y_offset: float=0.,
                             mid: int=1, area: float=1.0, J: float=1.0) -> tuple[int, int]:
    """
    Parameters
    ----------
    inid1 : int
        node index for nid1
    inid2 : int
        node index for nid2
    inid3 : int
        node index for nid3
    plane_y_offset : float; default=0.
        shifts the plane ylocation (used to make many slices)
    plane_atol : float; default=1e-5
        A standard parameteric coordinate ranges from [0., 1.].
        This bumps that so it's [-plane, 1+plane_atol].
    fbdf1 : TextIO
        open file for the local element cross section;
        one file per cross section
    fbdf2 : TextIO
        open file for the global element cross section;
        one file for all cross sections?
    mid: float; default=1.0
        for CONROD debugging
    area: float; default=1.0
        for CONROD debugging
    J: float; default=1.0
        for CONROD debugging

    These edges have crossings.  We rework:
     y = m*x + b

    into the long form:
     y = (y2-y1) / (x2-x1) * (x-x1) + y1

    to get:
      y = y2 * (x-x1)/(x2-x1) + y1 * (1 - (x-x1)/(x2-x1))

    or:
      p = (x-x1)/(x2-x1)  # percent
      y = y2 * p + y1 * (1 - p)

    Then we sub the y for the point (3 floats) and sub out x for the
    y-coordinate:
        percent = (y - y1_local) / (y2_local - y1_local)
        avg_xyz = xyz2  * percent + xyz1  * (1 - percent)

    Then we just crank the formula where we set the value of "y" to 0.0:

        percent = (0. - y1_local) / (y2_local - y1_local)

    That's how you do 1 edge, so we do this 3 times.  One of the edges
    won't be a crossing (the percent is not between 0 and 1.), but 2
    edges are.  Thus, two points create a line.

    We also need to handle the dot case.  We're using a triangle
    (nodes 1, 2, and 3), so we have 3 vectors:
        e0 = e12 = p2 - p1
        e1 = e13 = p3 - p1
        e2 = e23 = p3 - p2

    As mentioned previously, only two vectors are used (e.g., e12 and e13).
    When combined with the percentage, we find that for a dot, using e12
    and e13, node 1 must be a source (both vectors originate from node 1).
    Thus the percentages for e12=0. and e13=0.  Similarly, node 3 is a
    sink (both vectors end at node 3) and node 2 is a corner/mixed (one
    vector ends at node 2).  In summary:

    Node Combination Percentages for Dot
    ==== =========== ===================
    1    e12, e13    0., 0.
    2    e12, e23    1., 0.
    3    e13, e23    1., 1.
    """
    #print('edge =', edge)
    #if eid == 11029:
        #print('eid=%s inid1=%s, inid2=%s, inid3=%s' % (eid, inid1, inid2, inid3))
        #print('nid1=%s, nid2=%s, nid3=%s' % (nodes[inid1], nodes[inid2], nodes[inid3]))

    edgesi = (
        # (nid_index, xyz in local frame, xyz in global frame
        ((inid1, xyz1_local, xyz1_global), (inid2, xyz2_local, xyz2_global)), # edge 1-2
        ((inid2, xyz2_local, xyz2_global), (inid3, xyz3_local, xyz3_global)), # edge 2-3
        ((inid1, xyz1_local, xyz1_global), (inid3, xyz3_local, xyz3_global)), # edge 1-3
    )
    nid_a_prime = nid_new
    nid_b_prime = nid_new + 1

    #projected_points = []
    #lengths = []

    # we need to prevent dots
    sid = 1
    msg1s = []
    msg2s = []
    results_temp = []
    geometry_temp = []
    i_values = []
    percent_values = []
    local_points_temp = []
    global_points_temp = []
    is_result = nodal_result is not None
    for i, (edge1, edge2) in enumerate(edgesi):
        (inid_a, p1_local, p1_global) = edge1
        (inid_b, p2_local, p2_global) = edge2
        #print('  inid_a=%s, p1_local=%s, p1_global=%s' % (inid_a, p1_local, p1_global))
        #print('  inid_b=%s, p2_local=%s, p2_global=%s' % (inid_b, p2_local, p2_global))
        py1_local = p1_local[1]
        py2_local = p2_local[1]
        #length = np.linalg.norm(p2_global - p1_global)
        #lengths.append(length)
        dy = py2_local - py1_local
        if np.allclose(dy, 0.0, atol=plane_atol):
            # We choose to ignore the triangle edge on/close to the symmetry plane.
            # Instead, we use the neighboring projected edges as it's more correct.
            # Also, that way do things in a more consistent way.
            #
            continue

        # the second number is on the top
        # percent = (0. - py1_local) / dy
        percent = -py1_local / dy
        abs_percent_shifted = abs(percent - 0.5)
        #print('  percent = %s' % percent)
        #print('  abs_percent_shifted = %s' % abs_percent_shifted)

        # catching the case where all edges will intersect with the plane
        # if the edges are extended to infinity
        #
        # a "valid" percent is ranged from [0.-tol, 1.+tol], so:
        # b = [0.-tol, 1.+tol] - 0.5 = [-0.5-tol, 0.5+tol] # is the same thing
        # in_range = abs(b) < 0.5+tol
        #
        in_range = abs_percent_shifted < 0.5 + plane_atol
        if not in_range:
            #print('  **too big...\n')
            continue
        cut_edgei = [inid_a, inid_b]
        cut_edgei.sort()

        # [ source_element_id1, 1, 1, 2]
        # [ source_element_id1, 2, 0, 2]
        # [-source_element_id1, 5, 1, 2]
        # [-source_element_id1, 6, 0, 3]
        geom_tempi = [eid, nid_new] + cut_edgei
        # print(f'geom_tempi = {geom_tempi}')
        geometry_temp.append(geom_tempi)

        avg_local  = p2_local  * percent + p1_local  * (1 - percent)
        avg_global = p2_global * percent + p1_global * (1 - percent)
        if 0:
            print(f'percent={percent} (a,b)=({inid_a},{inid_b}) -> ({node_ids[inid_a]},{node_ids[inid_b]})')
            print(f'  avg_local = {avg_local}')
            print(f'  p1_local  = {p1_local}')
            print(f'  p2_local  = {p2_local}')
        #projected_points.append(avg_global)

        xl, yl, zl = avg_local
        xg, yg, zg = avg_global
        local_points_temp.append(avg_local)
        global_points_temp.append(avg_global)

        #print('  inid1=%s inid2=%s edge1=%s' % (inid1, inid2, str(edge1)))
        #print('    xyz1_local=%s xyz2_local=%s' % (xyz1_local, xyz2_local))
        #print('    avg_local=%s' % avg_local)
        #print('    avg_global=%s' % avg_global)
        # ['GRID', nid_new, cp=None, x, y, z]
        out_grid1 = ['GRID', nid_new, None, ] + list(avg_local)
        out_grid2 = ['GRID', nid_new, None, ] + list(avg_global)
        #rod_elements, rod_nids, rod_xyzs
        rod_nids_list.append(nid_new)
        rod_xyzs_list.append(avg_local)
        out_grid1[4] += plane_y_offset
        msg1s.append(out_grid1)
        msg2s.append(out_grid2)
        # msg1 += print_card_8(out_grid1)
        # msg2 += print_card_8(out_grid2)

        #print('  ', out_grid1)
        #print('  plane_atol=%s dy=%s\n' % (plane_atol, dy))
        if is_result:
            result1 = nodal_result[inid_a]
            result2 = nodal_result[inid_b]
            resulti = result2 * percent + result1 * (1 - percent)
            out_temp = ['TEMP', sid, nid_new, resulti] #+ resulti.tolist()
            msg1s.append(out_temp)
            msg2s.append(out_temp)
            # msg1 += print_card_8(out_temp)
            # msg2 += print_card_8(out_temp)

            # TODO: doesn't handle results of length 2+
            results_temp.append([xl, yl, zl, xg, yg, zg, resulti])
        else:
            results_temp.append([xl, yl, zl, xg, yg, zg])
        i_values.append(i)
        percent_values.append(percent)
        nid_new += 1

    #p1 = global_points[-2]
    #p2 = global_points[-1]
    #dxyz = np.linalg.norm(p2 - p1)
    if _is_dot(i_values, percent_values, plane_atol):
        #print('dot!!!')
        return eid_new, nid_new

    if fbdf1 is not None:
        msg1 = ''.join(print_card_8(msg) for msg in msg1s)
        fbdf1.write(msg1)
    if fbdf2 is not None:
        msg2 = ''.join(print_card_8(msg) for msg in msg2s)
        fbdf2.write(msg2)
    local_points_list.extend(local_points_temp)
    global_points_list.extend(global_points_temp)
    geometry_list.extend(geometry_temp)
    result_list.extend(results_temp)

    #projected_points = np.array(projected_points)
    #p1 = projected_points[0, :]
    #p2 = projected_points[1, :]

    #min_edge_length = min(lengths)
    # hack to get rid of dot intersections
    #dist = np.linalg.norm(p2 - p1)
    #if dist < min_edge_length / 2.:
        ##print(projected_points)
        #print('removing dot...inid1=%s inid2=%s d=%s mel=%s' % (
            #inid1, inid2, dist, min_edge_length))
        #for unused_i in range(2):
            #global_points.pop()
            #local_points.pop()
            #geometry.pop()
            #result.pop()
            #return eid_new, nid_new

    #print('   cut_edge =', cut_edge)
    # if there are 3 nodes in the cut edge, it's fine
    # we'll take the first two
    conrod = ['CONROD', eid, nid_a_prime, nid_b_prime, mid, area, J]
    #print('  ', conrod)
    if fbdf1 is not None:
        fbdf1.write(print_card_8(conrod))
    if fbdf2 is not None:
        fbdf2.write(print_card_8(conrod))
    rod_eid_nodes_list.append([eid, nid_a_prime, nid_b_prime])

    eid_new += 1
    nid_new += 2
    return eid_new, nid_new

def _is_dotv(ivalues: np.ndarray,
             percent: np.ndarray,
             plane_atol: float) -> tuple[np.ndarray, np.ndarray,
                                         np.ndarray, np.ndarray]:
    """we don't want dots

    This is an array of:
    [
        [-1, 1, 2],
        [0,  1, 2],  # dot
        [0,  1, -1],
    ]
    where the -1 indicates no plane intersection was found.
    If you have 3 edge intersections, it can only be a dot.
    """
    nval = len(ivalues)
    i0 = ivalues[:, 0]
    i1 = ivalues[:, 1]
    i2 = ivalues[:, 2]
    i01 = ((i0 == 0) & (i1 == 1))
    i02 = ((i0 == 0) & (i2 == 2))
    i12 = ((i1 == 1) & (i2 == 2))
    is_dot = np.full(nval, -1, dtype='int32')

    #dot_type = 'source'
    is_dot[i01] = np.allclose(percent[i01], 0., atol=plane_atol)

    #dot_type = 'corner'
    shifted = np.abs(percent[i02] - 0.5)
    is_dot[i02] = np.allclose(shifted, 0.5, atol=plane_atol)

    #dot_type = 'sink'
    is_dot[i12] = np.allclose(percent[i12], 1., atol=plane_atol)

    # else:
    # if is_dot.min() == -1:
    #     raise RuntimeError('incorrect ivalues=-1')

    is_dot = (is_dot == 1)
    is_valid = ~is_dot

    #print('%s; percents=%s is_dot=%s' % (dot_type, percent, is_dot))
    i01b = ((i0 == 0)  & (i1 == 1)  & (i2 == -1))
    i02b = ((i0 == 0)  & (i1 == -1) & (i2 == 2))
    i12b = ((i0 == -1) & (i1 == 1)  & (i2 == 2))
    return is_valid, (is_valid & i01), (is_valid & i02), (is_valid & i12)


def _is_dot(ivalues: list[int],
            percent_values: list[float],
            plane_atol: float) -> np.ndarray:
    """we don't want dots"""
    percent = np.array(percent_values)
    #print('%s; percents=%s is_dot=%s' % (dot_type, percent_array, is_dot))
    if ivalues == [0, 1]:
        #dot_type = 'source'
        is_dot = np.allclose(percent, 0., atol=plane_atol)
    elif ivalues == [0, 2]:
        #dot_type = 'corner'
        shifted = np.abs(percent - 0.5)
        is_dot = np.allclose(shifted, 0.5, atol=plane_atol)
    elif ivalues == [1, 2]:
        #dot_type = 'sink'
        is_dot = np.allclose(percent, 1., atol=plane_atol)
    elif ivalues == [0, 1, 2]:
        is_close = np.isclose(percent, 1., atol=plane_atol)
        is_dot = (is_close.sum() == 2)
        # raise RuntimeError(f'incorrect ivalues={ivalues} percent_values={percent_values} is_close={is_close}')
    else:
        raise RuntimeError(f'incorrect ivalues={ivalues} percent_values={percent_values}')
    return is_dot


def is_element_cut(y_cid: np.ndarray,
                   itri_nodes: np.ndarray,
                   ntri: int) -> np.ndarray:
    """are the triangles/tets cut?"""
    y_tri = y_cid[itri_nodes]
    return _is_element_cut(y_tri, ntri)
    # y_tri_pos = (y_tri > 0)
    # y_tri_neg = ~y_tri_pos
    # is_tri_pos = np.all(y_tri_pos, axis=1)
    # is_tri_neg = np.all(y_tri_neg, axis=1)
    # assert len(is_tri_pos) == ntri, (len(is_tri_pos), ntri)
    # is_tri_cut = ~(is_tri_pos | is_tri_neg)
    # return is_tri_cut


def _is_element_cut(y_tri: np.ndarray, ntri: int) -> np.ndarray:
    """are the triangles/tets cut?"""
    y_tri_pos = (y_tri > 0)
    y_tri_neg = ~y_tri_pos
    is_tri_pos = np.all(y_tri_pos, axis=1)
    is_tri_neg = np.all(y_tri_neg, axis=1)
    assert len(is_tri_pos) == ntri, (len(is_tri_pos), ntri)
    is_tri_cut = ~(is_tri_pos | is_tri_neg)
    return is_tri_cut
