"""
https://2021.help.altair.com/2021/hwdesktop/hwx/topics/conversion_between_solvers/abaqus_nastran_conversion_mapping.htm
"""
from __future__ import annotations
import os
import sys
import argparse
from itertools import count
from collections import defaultdict
from typing import Callable, cast, Optional, TYPE_CHECKING

import numpy as np

from pyNastran.utils.numpy_utils import integer_types # , float_types
from pyNastran.bdf.bdf import BDF, CaseControlDeck, Subcase, CQUAD4, MAT1, MAT8
from pyNastran.bdf.mesh_utils.find_closest_nodes import find_closest_nodes
from pyNastran.converters.abaqus.abaqus import (
    Abaqus,
    read_abaqus, get_nodes_nnodes_nelements)
from pyNastran.converters.abaqus.abaqus_cards import (
    Elements, Step, Material,
)
if TYPE_CHECKING:  # pragma: no cover
    from cpylog import SimpleLogger
    from pyNastran.utils import PathLike

chexa_face_map = {
    # take the first and 3rd nodes
    1: (1-1, 3-1),  #face 1: 1-2-3-4
    2: (5-1, 7-1),  #face 2: 5-8-7-6
    3: (1-1, 6-1),  #face 3: 1-5-6-2
    4: (2-1, 7-1),  #face 4: 2-6-7-3
    5: (3-1, 8-1),  #face 5: 3-7-8-4
    6: (4-1, 5-1),  #face 6: 4-8-5-1
    # subtract 1 to make it 0 based
}

ctetra_face_map = {
    1: (1-1, 2-1, 3-1), # Face 1: 1-2-3
    2: (1-1, 4-1, 2-1), # Face 2: 1-4-2
    3: (2-1, 4-1, 3-1), # Face 3: 2-4-3
    4: (3-1, 4-1, 1-1), # Face 4: 3-4-1
}

tri_face_map = {
    #for triangular shell elements:
    1: -1.0,        #Face NEG or 1: in negative normal direction
    2: 1.0,         #Face POS or 2: in positive normal direction
    3: (1-1, 2-1),  #Face 3: 1-2
    4: (2-1, 3-1),  #Face 4: 2-3
    5: (3-1, 1-1),  #Face 5: 3-1
}

quad_face_map = {
    #for quadrilateral shell elements:
    1: -1.0,        #Face NEG or 1: in negative normal direction
    2: 1.0,         #Face POS or 2: in positive normal direction
    3: (1-1, 2-1),  #Face 3: 1-2
    4: (2-1, 3-1),  #Face 4: 2-3
    5: (3-1, 4-1),  #Face 5: 3-4
    6: (4-1, 1-1),  #Face 6: 4-1
}

def _add_part_to_nastran(nastran_model: BDF,
                         elements: Elements, pid: int,
                         nid_offset: int, eid_offset: int) -> int:
    log: SimpleLogger = nastran_model.log

    log.debug('starting part...')
    element_types = {etype: eids_nids
                     for etype, eids_nids in elements.element_types.items()
                     if eids_nids[0] is not None}

    unstacked_eids = [eids_nodes[0] for eids_nodes in element_types.values()]
    all_eids = np.hstack(unstacked_eids)
    ueids = np.unique(all_eids)
    map_eids = (len(all_eids) != len(ueids))
    abaqus_type_to_etype = {
        'mass': 'CONM2',
        't3d2': 'CROD',
        'b31': 'CBEAM',
        'b31h': 'CBEAM',
        'b31r': 'CBEAM',
        's3': 'CTRIA3',
        's3r': 'CTRIA3',
        'cpe3': 'CTRIA3',
        'cpe3r': 'CTRIA3',

        's4': 'CQUAD4',
        's4r': 'CQUAD4',
        'cpe4': 'CQUAD4',
        'cpe4r': 'CQUAD4',

        'c3d4': 'CTETRA',
        'c3d4r': 'CTETRA',
        'c3d10': 'CTETRA',
        'c3d10r': 'CTETRA',
        'c3d10h': 'CTETRA',

        'c3d6': 'CPENTA',
        'c3d15': 'CPENTA',
        'c3d6r': 'CPENTA',
        'c3d15r': 'CPENTA',

        'c3d8': 'CHEXA',
        'c3d20': 'CHEXA',
        'c3d8r': 'CHEXA',
        'c3d20r': 'CHEXA',

        'cohax4': None,
        'coh2d4': None,
        'cax3': None,
        'cax4r': None,
        'r2d2': None,
    }

    #pid = -1
    type_eid_map_to_eid = {}
    for etype, eids_nids in element_types.items():
        eids_, part_nids = eids_nids
        if eids_ is None and part_nids is None:
            continue

        # TODO: well that's annoying...abaqus can have duplicate ids
        #if eid_offset:
        #eids = (eid_offset + 1 - eids_.min()) + eids_
        if map_eids:
            nastran_etype = abaqus_type_to_etype[etype]
            eids = eid_offset + np.arange(len(eids_)) + 1
            for eid1, eid2 in zip(eids_, eids):
                type_eid_map_to_eid[(nastran_etype, eid1)] = eid2
        else:
            eids = eids_


        #print(f'eids[{etype} = {eids}; eid_offset={eid_offset}')
        #log.warning(f'writing etype={etype} eids={eids_}->{eids}')
        elset_name = elements.element_type_to_elset_name[etype]
        comment = elset_name
        if nid_offset > 0:
            # don't use += or it's an inplace operation
            part_nids = part_nids + nid_offset

        if etype == 'r2d2':
            log.warning('skipping r2d2; should this be a RBE1/RBAR?')
            continue

        if etype == 't3d2':
            for eid, nids in zip(eids, part_nids):
                nastran_model.add_crod(eid, pid, nids, comment=comment)
                comment = ''

        #Euler-Bernoulli beams (B23, B23H, B33, and B33H) are available only in Abaqus/Standard
        #Timoshenko beams (B21, B22, B31, B31OS, B32, B32OS, PIPE21, PIPE22, PIPE31, PIPE32, and their 'hybrid' equivalents)
        elif etype in {'b31', 'b31h', 'b31r'}:
            comment = f' etype={etype}; TODO: update this to a Timoshenko beam?'
            #g0 = nids[2]
            add_bars(nastran_model.add_cbar, pid, eids, part_nids, comment)

        elif etype in {'s3', 's3r', 'cpe3', 'cpe3r'}:
            for eid, nids in zip(eids, part_nids):
                nastran_model.add_ctria3(eid, pid, nids, theta_mcid=0.0, zoffset=0., tflag=0,
                                         T1=None, T2=None, T3=None, comment=comment)
                comment = ''
        elif etype in {'s4', 's4r', 'cpe4', 'cpe4r'}:
            for eid, nids in zip(eids, part_nids):
                nastran_model.add_cquad4(eid, pid, nids, theta_mcid=0.0, zoffset=0., tflag=0,
                                         T1=None, T2=None, T3=None, T4=None, comment=comment)
                comment = ''
        elif etype in {'s6', 's6r'}:
            for eid, nids in zip(eids, part_nids):
                nastran_model.add_ctria6(eid, pid, nids, theta_mcid=0.0, zoffset=0., tflag=0,
                                         T1=None, T2=None, T3=None, comment=comment)
                comment = ''
        elif etype in {'s8', 's8r'}:
            for eid, nids in zip(eids, part_nids):
                nastran_model.add_cquad8(eid, pid, nids, theta_mcid=0.0, zoffset=0., tflag=0,
                                         T1=None, T2=None, T3=None, T4=None, comment=comment)
                comment = ''
        elif etype in {'c3d4', 'c3d4r'}: # , 'c3d10', 'c3d10r', 'c3d10h'}:
            for eid, nids in zip(eids, part_nids):
                nastran_model.add_ctetra(eid, pid, nids, comment=comment)
                comment = ''
        elif etype in {'c3d10', 'c3d10r', 'c3d10h'}:
            #log.warning('found quadratic_tetra')
            for eid, nids in zip(eids, part_nids):
                nastran_model.add_ctetra(eid, pid, nids, comment=comment)
                comment = ''
        elif etype in {'c3d6', 'c3d6r'}:
            for eid, nids in zip(eids, part_nids):
                nastran_model.add_cpenta(eid, pid, nids, comment=comment)
                comment = ''
        elif etype in {'c3d15', 'c3d15r'}:
            log.warning('found quadratic_penta')
            for eid, nids in zip(eids, part_nids):
                nastran_model.add_cpenta(eid, pid, nids, comment=comment)
                comment = ''
        elif etype in {'c3d8', 'c3d8r'}:
            for eid, nids in zip(eids, part_nids):
                nastran_model.add_chexa(eid, pid, nids, comment=comment)
                comment = ''
        elif etype in {'c3d20', 'c3d20r'}:
            for eid, nids in zip(eids, part_nids):
                # the last 8 nodes are flipped in sets of 2
                (n1, n2, n3, n4,
                 n5, n6, n7, n8,
                 n9, n10, n11, n12,
                 n13, n14, n15, n16,
                 n17, n18, n19, n20) = nids
                nids2 = [
                    n1, n2, n3, n4,
                    n5, n6, n7, n8,
                    n9, n10, n11, n12,

                    n17, n18, n19, n20,
                    n13, n14, n15, n16,]
                nastran_model.add_chexa(eid, pid, nids2, comment=comment)
                comment = ''
        elif etype == 'mass':
            mass = 0.
            for eid, nids in zip(eids, part_nids):
                nid = nids[0]
                nastran_model.add_conm2(eid, nid, mass, cid=0, X=None, I=None, comment=comment)
                comment = ''

        elif etype in {'cohax4', 'coh2d4', 'cax3', 'cax4r'}:
            del eids, part_nids
            log.warning(f'skipping etype={etype!r}')
            continue
        else:
            raise NotImplementedError(etype)
        eid_offset += len(eids)
        del eids, part_nids
        #print(etype, eid_offset)

    #add_lines(grid, nidsi, part.r2d2, nid_offset)

    #add_tris(grid, nidsi, part.cps3, nid_offset)
    #add_tris(grid, nidsi, part.cpe3, nid_offset)

    #add_quads(grid, nidsi, part.cpe4, nid_offset)
    #add_quads(grid, nidsi, part.cpe4r, nid_offset)

    #add_quads(grid, nidsi, part.cps4, nid_offset)
    #add_quads(grid, nidsi, part.cps4r, nid_offset)

    #add_quads(grid, nidsi, part.coh2d4, nid_offset)
    #add_quads(grid, nidsi, part.cohax4, nid_offset)

    #add_tris(grid, nidsi, part.cax3, nid_offset)
    #add_quads(grid, nidsi, part.cax4, nid_offset)
    #add_quads(grid, nidsi, part.cax4r, nid_offset)

    ## solids
    #add_tetras(grid, nidsi, part.c3d10h, nid_offset)
    #add_hexas(grid, nidsi, part.c3d8r, nid_offset)
    assert eid_offset > 0, eid_offset
    return eid_offset

def add_bars(add_cbar_cbeam: Callable,
             pid: int,
             eids: np.ndarray,
             part_nids: np.ndarray,
             comment: str):
    """adds CBARs/CBEAMs"""
    is_g0 = (part_nids.shape[1] == 3)
    if is_g0:
        x = None
        for eid, part_nidsi in zip(eids, part_nids):
            nids = [part_nidsi[0], part_nidsi[1]]
            g0 = part_nidsi[2]
            add_cbar_cbeam(
                eid, pid, nids, x=x, g0=g0, offt='GGG',
                pa=0, pb=0, wa=None, wb=None,
                comment=comment)
            comment = ''
    else:
        # we will overwrite g0 later
        x = [1., 1., 1.]
        g0 = None
        for eid, part_nidsi in zip(eids, part_nids):
            nids = [part_nidsi[0], part_nidsi[1]]
            #nastran_model.add_cbeam(
                #eid, pid, nids, x, g0, offt='GGG', bit=None,
                #pa=0, pb=0, wa=None, wb=None, sa=0, sb=0, comment='')
            add_cbar_cbeam(
                eid, pid, nids, x=x, g0=g0, offt='GGG',
                pa=0, pb=0, wa=None, wb=None,
                comment=comment)
            comment = ''

def _create_nastran_nodes_elements(model: Abaqus,
                                   nastran_model: BDF) -> bool:
    log = model.log
    nid_offset = 0
    eid_offset = 0
    is_mcid = False

    pid = 1
    if model.nids is not None and len(model.nids):
        nnodesi = model.nodes.shape[0]
        elements = model.elements
        eid_offset = _add_part_to_nastran(
            nastran_model, elements, pid, nid_offset, eid_offset)
        _build_rigid_ties(model, nastran_model, elements, eid_offset)
        nid_offset += nnodesi

    eid_offset = 0
    for part_name, part in model.parts.items():
        log.warning(f'skipping part_name={part_name!r} eid_offset={eid_offset:d}')
        nnodesi = part.nodes.shape[0]
        #nidsi = part.nids

        elements = part.elements
        eid_offset = _add_part_to_nastran(
            nastran_model, elements, pid, nid_offset, eid_offset)
        #nids.append(nidsi)
        assert eid_offset > 0, eid_offset
        nid_offset += nnodesi
        for beam_section in part.beam_sections:
            log.info('   beam')
        for shell_section in part.shell_sections:
            log.info('  shell')
        for shell_section in part.solid_sections:
            log.info('  solid')
    #nids = np.hstack(nids)

    pid = 1
    mid = 1
    cid = 1
    mat_name_to_mid_dict = {}
    pid, mid = _create_solid_properties(
        model, nastran_model, log, pid, mid,
        mat_name_to_mid_dict)
    pid, mid, cid, is_mcid = _create_shell_properties(
        model, nastran_model, log, pid, mid, cid,
        mat_name_to_mid_dict)
    pid, mid = _create_bar_properties(
        model, nastran_model, log, pid, mid, cid,
        mat_name_to_mid_dict)
    return is_mcid

def _build_rigid_ties(model: Abaqus,
                      nastran_model: BDF,
                      elements: Elements,
                      eid_offset: int) -> int:
    ties = model.ties
    if len(ties) == 0:
        return eid_offset
    log = model.log
    eid = eid_offset + 1

    log.error(f'Ties found...not supported\n{ties}')
    #elset_name_to_element_type = {
        #value: key for key, value in
        #elements.element_type_to_elset_name.items()}

    all_nodes_xyz: np.ndarray = model.nodes
    all_nids: np.ndarray = model.nids

    # preallocate to avoid doing some faces multiple times
    face_to_nids_map: dict[tuple[str, str, str], list[int]] = {}
    for tie in ties:
        master_surface = model.surfaces[tie.master]
        slave_surface = model.surfaces[tie.slave]
        master_surface_type = master_surface.surface_type
        slave_surface_type = slave_surface.surface_type
        assert master_surface.surface_type == 'element', master_surface

        for set_name, face in zip(master_surface.set_names, master_surface.faces):
            face_to_nids_map[(master_surface_type, set_name, face)] = []
        for set_name, face in zip(slave_surface.set_names, slave_surface.faces):
            face_to_nids_map[(slave_surface_type, set_name, face)] = []

    _build_face_to_nids(model, elements, face_to_nids_map)

    for tie in ties:
        master_surface = model.surfaces[tie.master]
        slave_surface = model.surfaces[tie.slave]
        assert master_surface.surface_type == 'element', master_surface

        master_nids_list = []
        slave_nids_list = []
        for set_name, face in zip(master_surface.set_names, master_surface.faces):
            mnids = face_to_nids_map[(master_surface.surface_type, set_name, face)]
            master_nids_list.append(mnids)
        for set_name, face in zip(slave_surface.set_names, slave_surface.faces):
            snids = face_to_nids_map[(slave_surface.surface_type, set_name, face)]
            slave_nids_list.append(snids)
        master_nids = np.unique(np.hstack(master_nids_list))
        slave_nids = np.unique(np.hstack(slave_nids_list))

        #face_to_nids_map[(master_surface.surface_type, )]
        imaster = np.searchsorted(all_nids, master_nids)
        islave = np.searchsorted(all_nids, slave_nids)
        master_xyz = all_nodes_xyz[imaster, :]
        slave_xyz = all_nodes_xyz[islave, :]
        # 1 independent, 1 dependent
        try:
            master_nids2 = find_closest_nodes(
                master_xyz, master_nids, slave_xyz,
                neq_max=1, tol=1e-8, msg='')
        except IndexError:
            log.error(f'skipping contact face for tie={tie.name}')
            continue

        cm = '123456'
        #eid = eid_offset + 1
        for i, master_nid, slave_nid in zip(count(), master_nids, slave_nids):
            gn = master_nid
            Gmi = slave_nid
            nastran_model.add_rbe2(
                eid, gn,  # independent
                cm, Gmi,  # dependent
                alpha=0.0, tref=0.0, comment='', validate=False)
            eid += 1
        #islave2 = np.searchsorted(all_nids, slave_nids2)
        #slave_xyz2 = all_nodes_xyz[islave, :]
        #master_nids2 = find_closest_nodes(
            #slave_xyz2, slave_nids2, master_xyz,
            #neq_max=1, tol=None, msg='')
    eid_offset -= 1
    return eid_offset

def _build_face_to_nids(
        model: Abaqus,
        elements: Elements,
        face_to_nids_map: dict[tuple[str, str, str], np.ndarray]) -> None:
    #log: SimpleLogger = model.log

    for set_type, set_name, face in list(face_to_nids_map.keys()):
        face_int = int(face[-1])
        if set_type == 'element':
            eids = model.element_sets[set_name]
            #eids = elset_name_to_element_type[set_name]
        else:
            raise NotImplementedError(set_type)
        nids_list = []
        for etypei, seti in elements.element_type_to_elset_name.items():
            element_eids = getattr(elements, f'{etypei}_eids')
            common_eids = np.intersect1d(element_eids, eids)
            if len(common_eids):
                element_nodes = getattr(elements, etypei)
                ielement = np.searchsorted(element_eids, common_eids)
                if etypei == 'c3d10':
                    #face_int = int(face[-1])
                    in1, in2, in3 = ctetra_face_map[face_int]
                    element_nodes2 = element_nodes[ielement, :][:, [in1, in2, in3]]
                elif etypei == 's6':
                    #face_int = int(face[-1])
                    #if face_int == 4:
                        #log.error(f'etype=s6 and has a face_id={face} for eids={common_eids}?')
                        #continue
                    in1, in2 = tri_face_map[face_int]
                    element_nodes2 = element_nodes[ielement, :][:, [in1, in2]]

                elif etypei in {'cpe3', 'cps3'}:
                    #for triangular plane stress, plane strain and axisymmetric elements:
                    #Face 1: 1-2
                    #Face 2: 2-3
                    #Face 3: 3-1
                    #Face N: in negative normal direction (only for plane stress)
                    #Face P: in positive normal direction (only for plane stress)
                    asdf
                #elif etypei in {'cpe4', 'cps4'}:
                    #asdf
                elif etypei == 's8':
                    in1, in2 = quad_face_map[face_int]
                    element_nodes2 = element_nodes[ielement, :][:, [in1, in2]]
                else:  # pragma: no cover
                    raise RuntimeError(etypei)
                ravel_element_nodes = element_nodes2.ravel()
                nids_list.append(ravel_element_nodes)

        nids = np.hstack(nids_list)
        face_to_nids_map[(set_type, set_name, face)] = nids
    return

def _create_solid_properties(model: Abaqus, nastran_model: BDF,
                             log: SimpleLogger,
                             pid: int, mid: int,
                             mat_name_to_mid_dict: dict[str, int]) -> tuple[int, int]:
    """
    Creates PSOLIDs for each solid section.  We break the single PSOLID into
    multiple PSOLIDs in order to better define the integration parameters
    in order to match abaqus/calculix better.
    """
    for solid_section in model.solid_sections:
        #print(solid_section)

        mat_name = solid_section.material_name
        mat = model.materials[mat_name]
        element_set_name = solid_section.elset
        log.info(f'element_set_name = {element_set_name}')

        etypes_eids = map_solid_property_ids(model, nastran_model, element_set_name, pid)
        for etype, eids in etypes_eids.items():
            eid = eids[0]
            elem = nastran_model.elements[eid]
            etype_n = (etype, len(elem.nodes))
            if etype_n in {('CTETRA', 10), ('CHEXA', 20), ('CPENTA', 15), ('CPYRAM', 13)}:
                isop = 'FULL'
            else:
                assert etype_n in {('CTETRA', 4), ('CHEXA', 8), ('CPENTA', 6), ('CPYRAM', 5)}, etype_n
                isop = 'REDUCED'
            nastran_model.add_psolid(
                pid, mid, cordm=0,
                integ=None, stress=None, isop=isop,
                fctn='SMECH', comment=element_set_name + f'; etype={etype}')
            _create_material(
                nastran_model, mat, mid,
                comment=mat_name+f' for {etype}',
                is_solid=True)
            pid += 1
            mid += 1

        #if mat_name in mat_name_to_mid_dict:
            #midi = mat_name_to_mid_dict[mat_name]
        #else:
            #mat = model.materials[mat_name]
            #mat = _create_material(
                #nastran_model, mat, mid, comment=mat_name,
                #is_solid=True)
            #midi = mid
            #delta_mid = 1

    return pid, mid


def build_coord(model: Abaqus,
                nastran_model: BDF,
                cid: int,
                orientation_name: str) -> int:
    """
    Creates a coordinate system with a specified ID from an orientation_name

    supports:
      - rectangular with/without axis-alpha
      - cylindrical with/without axis-alpha
      - spherical with/without axis-alpha

    doesn't support:
     - rectangular z

    """
    try:
        orient = model.orientations[orientation_name]
    except KeyError:
        model.log.error(f'orientation_name={orientation_name}; allowed={list(model.orientations)}')
        raise
    if orient.axis is None:
        R = np.eye(3)
        comment = orient.name
    else:
        alpha = np.radians(orient.alpha)
        c = np.cos(alpha)
        s = np.sin(alpha)
        if orient.axis == 1:
            R = np.array([
                [1., 0., 0.],
                [0.,  c, -s],
                [0.,  s,  c],
            ])
        elif orient.axis == 2:
            R = np.array([
                [c,  0., -s],
                [0., 1., 0.],
                [-s, 0.,  c],
            ])
        elif orient.axis == 3:
            R = np.array([
                [c,  -s, 0.],
                [s,   c, 0.],
                [0., 0., 1.],
            ])
        else:  # pragma: no cover
            raise NotImplementedError(orient.axis)
        comment = orient.name + f'\n  axis={orient.axis}; alpha={orient.alpha}'

    if orient.system == 'rectangular':
        origin = orient.origin
        i = orient.x_axis - origin
        ijplane = orient.xy_plane - origin
        i /= np.linalg.norm(i)
        ijplane /= np.linalg.norm(ijplane)

        k = np.cross(i, ijplane)
        k /= np.linalg.norm(k)

        j = np.cross(k, i)
        beta = np.vstack([i, j, k])
        beta2 = R @ beta

        xzplane = origin + beta2[0, :]  # xaxis, xzplane
        #yaxis = beta2[:, 1]
        zaxis = origin + beta2[2, :]

        nastran_model.add_cord2r(
            cid, origin, zaxis, xzplane,
            rid=0, setup=True, comment=comment)
    elif orient.system in {'cylindrical', 'spherical'}:
        origin = orient.origin
        k = orient.z_axis - origin
        k_norm = np.linalg.norm(k)
        assert k_norm > 0.0, f'degenerate {orient.system} orientation axis: {origin}, {orient.z_axis}'
        k = k / k_norm

        # Construct a deterministic orthonormal frame (i, j, k) around polar axis k
        ref = np.array([1., 0., 0.]) if abs(k[0]) < 0.9 else np.array([0., 1., 0.])
        i = ref - np.dot(ref, k) * k
        i /= np.linalg.norm(i)
        j = np.cross(k, i)

        beta = np.vstack([i, j, k])
        beta2 = R @ beta
        xzplane = origin + beta2[0, :]
        zaxis = origin + beta2[2, :]

        if orient.system == 'cylindrical':
            nastran_model.add_cord2c(
                cid, origin, zaxis, xzplane,
                rid=0, setup=True, comment=comment)
        else:
            nastran_model.add_cord2s(
                cid, origin, zaxis, xzplane,
                rid=0, setup=True, comment=comment)
    else:  # pragma: no cover
        raise RuntimeError(orient.system)

    return cid

def map_bar_section_dimensions(section: str,
                               dimensions: np.ndarray) -> tuple[str, list[float]]:
    if section == 'RECT':
        return 'BAR', dimensions.tolist()
    elif section == 'PIPE':
        return 'TUBE2', dimensions.tolist()
    raise RuntimeError(section)

def _create_bar_properties(model: Abaqus, nastran_model: BDF,
                             log: SimpleLogger,
                             pid: int, mid: int, cid: int,
                             mat_name_to_mid_dict: dict[str, int]) -> tuple[int, int]:
    for elset, mass in model.masses.items():
        element_set_name = mass.elset
        log.debug(f'element_set_name={element_set_name!r}')
        comment = element_set_name
        value = mass.value
        map_mass_ids(model, nastran_model, element_set_name, value)


    for elset, beam_section in model.beam_sections.items():
        element_set_name = beam_section.elset
        log.debug(f'element_set_name={element_set_name!r}')
        comment = element_set_name

        mat_name = beam_section.material_name
        if isinstance(mat_name, str):
            mat = model.materials[mat_name]
            mat = _create_material(
                nastran_model, mat, mid,
                comment=mat_name,
                is_solid=False)
        else:  # pragma: no cover
            raise RuntimeError(mat_name)
        section = beam_section.section
        bar_section, dim = map_bar_section_dimensions(
            section, beam_section.dimensions)

        nastran_model.add_pbarl(pid, mid, bar_section, dim,
                                group='MSCBML0', nsm=0., comment=comment)

        x_vector = beam_section.x_vector
        map_bar_property_ids(
            model, nastran_model, element_set_name, pid, x_vector)
        pid += 1
        mid += 1
    return pid, mid

def _create_shell_properties(model: Abaqus, nastran_model: BDF,
                             log: SimpleLogger,
                             pid: int, mid: int, cid: int,
                             mat_name_to_mid_dict: dict[str, int],
                             ) -> tuple[int, int, int, bool]:
    """
    Creates a series of PSHELL/PCOMP and associated coordinate systems and
    materials.

    PSHELL
     - zoffset is applied to elements
     - material is split into mid1 and mid2
     - TODO: no NSM support

    PCOMP:
     - TODO: no theta support
     - TODO: no NSM support

    """
    is_mcid = False
    for shell_section in model.shell_sections:
        coord = -1
        #print(shell_section)
        orientation_name: str = shell_section.orientation
        element_set_name = shell_section.elset
        log.debug(f'element_set_name={element_set_name!r}')

        shell_comment = element_set_name
        if orientation_name:
            build_coord(model, nastran_model,
                        cid, orientation_name)
            is_mcid = True
            coord = cid
            shell_comment += f'; mcid={cid}'
            cid += 1

        delta_mid = 0
        mat_name = shell_section.material_name
        if isinstance(mat_name, str):
            # PSHELL
            if mat_name in mat_name_to_mid_dict:
                midi = mat_name_to_mid_dict[mat_name]
            else:
                midi = mid
                mat = model.materials[mat_name]
                mat = _create_material(
                    nastran_model, mat, mid,
                    comment=mat_name,
                    is_solid=False)
                mat_name_to_mid_dict[mat_name] = midi
                delta_mid = 1

            #*Shell section, Elset=Base, Orientation=OR1, Material=CF, Offset=0
            #1.
            thickness = shell_section.thickness
            assert len(thickness) == 1, shell_section
            t = thickness[0]
            nastran_model.add_pshell(
                pid, mid1=midi, t=t, mid2=midi, twelveIt3=1.0, mid3=None, tst=0.833333,
                nsm=0.0, z1=None, z2=None, mid4=None, comment=shell_comment)
        else:
            mat_names = shell_section.material_name
            #*Shell section, Elset=Internal_Selection-1_Shell_section-1, COMPOSITE
            #0.25,,Steel
            #0.25,,Steel
            umat_names = np.unique(mat_names)
            mids = np.zeros(len(mat_names), dtype='int32')
            imid = 0
            assert len(umat_names) > 0, shell_section
            mat_names_array = np.array(mat_names)
            for mat_name in umat_names:
                imidi = (mat_name == mat_names_array)

                if mat_name in mat_name_to_mid_dict:
                    midi = mat_name_to_mid_dict[mat_name]
                else:
                    midi = mid + imid
                    mat = model.materials[mat_name]
                    unused_material = _create_material(
                        nastran_model, mat, midi,
                        comment=mat_name,
                        is_solid=False)
                    mat_name_to_mid_dict[mat_name] = midi
                    imid += 1
                    delta_mid += 1
                assert midi > 0, (mat_name, imidi, midi)
                mids[imidi] = midi

            thicknesses = shell_section.thickness
            thetas = shell_section.theta
            mid_min = min(mids)
            assert mid_min > 0, mids
            comp = nastran_model.add_pcomp(
                pid, mids, thicknesses, thetas=thetas, souts=None,
                nsm=0., sb=0., ft=None, tref=0., ge=0.,
                lam=None, z0=None, comment=shell_comment)

        zoffset = shell_section.offset
        map_shell_property_ids(model, nastran_model, element_set_name, pid,
                               coord=coord, zoffset=zoffset)
        pid += 1
        mid += delta_mid
    return pid, mid, cid, is_mcid

def map_mass_ids(model: Abaqus, nastran_model: BDF,
                 element_set_name: str,
                 value: float) -> dict[str, list[int]]:
    """
    Updates all the bar elements in a given set to have new properties.
    Uses a unique property_id for each element type because we want to set
    the integration parameters per element type.  We may back off on this later.
    """
    log = model.log
    try:
        eids = get_eids_from_recursive_element_set(model, element_set_name)
    except KeyError:
        log.error(f'cant map section with elset={element_set_name}')
        raise
        return {}

    if isinstance(eids, str):
        log.debug(f'mapping section with elset={element_set_name} to {eids}')
        element_name_to_type = {value: key for key, value in
                                model.elements.element_type_to_elset_name.items()}
        try:
            etype = element_name_to_type[eids]
        except KeyError:
            log.error(f'element_name_to_type = {element_name_to_type}')
            raise
        eids = getattr(model.elements, f'{etype}_eids')
        #return
    etypes_eids = defaultdict(list)
    for eid in eids:
        elem = nastran_model.masses[eid]
        etypes_eids[elem.type].append(eid)

    for etype, eids in etypes_eids.items():
        for eid in eids:
            elem = nastran_model.masses[eid]
            elem.mass = value
    return etypes_eids

def map_bar_property_ids(model: Abaqus, nastran_model: BDF,
                           element_set_name: str,
                           pid: int, x_vector: np.ndarray) -> dict[str, list[int]]:
    """
    Updates all the bar elements in a given set to have new properties.
    Uses a unique property_id for each element type because we want to set
    the integration parameters per element type.  We may back off on this later.
    """
    log = model.log
    try:
        eids = get_eids_from_recursive_element_set(model, element_set_name)
    except KeyError:
        log.error(f'cant map section with elset={element_set_name}')
        return {}

    if isinstance(eids, str):
        log.debug(f'mapping section with elset={element_set_name} to {eids}')
        element_name_to_type = {value: key for key, value in
                                model.elements.element_type_to_elset_name.items()}
        try:
            etype = element_name_to_type[eids]
        except KeyError:
            log.error(f'element_name_to_type = {element_name_to_type}')
            raise
        eids = getattr(model.elements, f'{etype}_eids')
        #return
    etypes_eids = defaultdict(list)
    for eid in eids:
        elem = nastran_model.elements[eid]
        etypes_eids[elem.type].append(eid)

    for etype, eids in etypes_eids.items():
        for eid in eids:
            elem = nastran_model.elements[eid]
            elem.pid = pid
            elem.x = x_vector
        pid += 1
    return etypes_eids

def map_solid_property_ids(model: Abaqus, nastran_model: BDF,
                           element_set_name: str,
                           pid: int) -> dict[str, list[int]]:
    """
    Updates all the solid elements in a given set to have new properties.
    Uses a unique property_id for each element type because we want to set
    the integration parameters per element type.  We may back off on this later.
    """
    log = model.log
    try:
        eids = get_eids_from_recursive_element_set(model, element_set_name)
    except KeyError:
        log.error(f'cant map section with elset={element_set_name}')
        return {}

    if isinstance(eids, str):
        log.debug(f'mapping section with elset={element_set_name} to {eids}')
        element_name_to_type = {value: key for key, value in
                                model.elements.element_type_to_elset_name.items()}
        try:
            etype = element_name_to_type[eids]
        except KeyError:
            log.error(f'element_name_to_type = {element_name_to_type}')
            raise
        eids = getattr(model.elements, f'{etype}_eids')
        #return
    etypes_eids = defaultdict(list)
    for eid in eids:
        elem = nastran_model.elements[eid]
        etypes_eids[elem.type].append(eid)

    for etype, eids in etypes_eids.items():
        for eid in eids:
            elem = nastran_model.elements[eid]
            elem.pid = pid
        pid += 1
    return etypes_eids

def map_shell_property_ids(model: Abaqus, nastran_model: BDF,
                           element_set_name: str, pid: int,
                           coord: int=-1, zoffset: float=0.0) -> None:
    log = model.log
    try:
        eids = get_eids_from_recursive_element_set(model, element_set_name)
    except KeyError:
        log.error(f'cant map section with elset={element_set_name}; '
                f'names={list(model.element_sets)}')
        return

    if isinstance(eids, str):
        log.debug(f'mapping section with elset={element_set_name} to {eids}')
        element_name_to_type = {value: key for key, value in
                                model.elements.element_type_to_elset_name.items()}
        try:
            etype = element_name_to_type[eids]
        except KeyError:
            log.error(f'element_name_to_type = {element_name_to_type}')
            raise
        eids = getattr(model.elements, f'{etype}_eids')
        #return

    theta_mcid = 0. if coord == -1 else coord
    for eid in eids:
        elem = nastran_model.elements[eid]
        elem.pid = pid
        elem.zoffset = zoffset
        elem.theta_mcid = theta_mcid

def get_eids_from_recursive_element_set(model: Abaqus,
                                        element_set_name: str) -> np.ndarray | str:
    """returns None if we cant find a set of eids"""
    eids = model.element_sets[element_set_name]
    if isinstance(eids, str):
        return eids
    return eids

def _create_material(nastran_model: BDF,
                     mat: Material,
                     mid: int,
                     comment: str,
                     is_solid: bool=None) -> MAT1 | MAT8:
    """creates a material"""
    assert mid > 0, mid
    assert isinstance(is_solid, bool), is_solid
    G = None
    rho = 0.0
    tref = None
    alpha = None

    sections = mat.sections
    assert 'elastic' in sections or 'engineering constants' in sections, sections

    if 'density' in sections:
        densities = sections['density']
        assert len(densities) == 1, sections
        rho = densities[0]
    if 'expansion' in sections:
        tref, alpha = sections['expansion']

    if 'elastic' in sections:
        elastic = sections['elastic']
        E = elastic[0]
        nu = elastic[1]
        material = nastran_model.add_mat1(
            mid, E, G, nu, rho=rho, alpha=alpha, tref=tref,
            ge=0.0, St=0.0, Sc=0.0, Ss=0.0, mcsid=0, comment=comment)
    elif 'engineering constants' in sections:
        e11, e22, e3, nu12, nu13, n23, g12, g13, \
            g23, tref = sections['engineering constants']
        material = nastran_model.add_mat8(
            mid, e11, e22, nu12, g12=g12, g1z=g13, g2z=g23,
            rho=rho, a1=0., a2=0., tref=tref,
            Xt=0., Xc=None, Yt=0., Yc=None, S=0.,
            ge=0., F12=0., strn=0., comment=comment)
    else:  # pragma: no cover
        raise RuntimeError(sections)
    return material


def abaqus_to_nastran_filename(abaqus_inp_filename: PathLike,
                               nastran_filename_out: PathLike,
                               size: int=8,
                               xform: bool=False,
                               encoding: Optional[str]=None,
                               log: Optional[SimpleLogger]=None) -> BDF:
    if isinstance(abaqus_inp_filename, Abaqus):
        model = abaqus_inp_filename
    else:
        model = read_abaqus(abaqus_inp_filename, encoding=encoding, log=log, debug=True)
    log = model.log

    nnodes, nids, nodes, nelements = get_nodes_nnodes_nelements(
        model, stop_for_no_elements=True)
    assert nnodes > 0, nnodes
    assert nelements > 0, nelements

    nastran_model = BDF(debug=True, log=log, mode='msc')
    comment = '\n'.join(model.heading)
    nastran_model.add_param('POST', -1, comment=comment)
    for nid, xyz in zip(nids, nodes):
        nastran_model.add_grid(nid, xyz)
    is_mcid = _create_nastran_nodes_elements(model, nastran_model)
    #for step in model.steps:
        #print(step)

    _create_nastran_loads(model, nastran_model)
    try:
        str(nastran_model.case_control_deck)
    except AssertionError:
        log.error('No case control deck found...skipping')
        #print(f'{nastran_model.case_control_deck}')
        nastran_model.case_control_deck = None

    _xform_model(nastran_model, xform, is_mcid)
    nastran_model.write_bdf(
        nastran_filename_out, size=size,
        encoding=None,
        #nodes_size=None, elements_size=None,
        #loads_size=None, is_double=False, interspersed=False,
        enddata=True, write_header=True, close=True)
    return nastran_model

def _xform_model(nastran_model: BDF,
                 xform: bool,
                 is_mcid: bool):
    if not xform or not is_mcid:
        return
    log = nastran_model.log
    log.error('xform is super buggy and largely untested')
    nastran_model.cross_reference()
    for eid, elem in nastran_model.elements.items():
        if hasattr(elem, 'theta_mcid') and isinstance(elem.theta_mcid, integer_types):
            # mcid is active
            #elem = cast(CQUAD4, elem)
            dxyz2, centroid, imat, jmat, normal1 = elem.material_coordinate_system()
            # THETA is measured from the G1->G2 edge, which is not the
            # quad element x-axis (that one bisects the diagonals)
            xyz1 = elem.nodes_ref[0].get_position()
            xyz2 = elem.nodes_ref[1].get_position()
            ielement = (xyz2 - xyz1) / np.linalg.norm(xyz2 - xyz1)
            # angle between two normalized vectors
            # a o b = |a| |b| cos(theta)
            # a x b = |a| |b| sin(theta)
            # theta = acos(a o b)
            #
            # TODO: probably wrong sign on the angle...oh well
            theta = np.arccos(np.clip(np.dot(imat, ielement), -1, 1))
            theta_deg = np.degrees(theta)
            #axb = np.clip(np.linalg.norm(np.cross(imat, ielement)), -1, 1)
            axb = np.cross(imat, ielement)
            axb_norm = np.linalg.norm(axb)
            if axb_norm > 0.:
                # axb_norm=0. corresponds to imat=ielement
                axb /= axb_norm
                if np.allclose(axb, -normal1):
                    theta_deg *= -1.

            elem.uncross_reference()
            elem.theta_mcid = theta_deg
            #x = 1
    log.error('xform is super buggy and largely untested')

def _write_frequency(model: Abaqus,
                     step: Step,
                     nastran_model: BDF,
                     case_control_deck: CaseControlDeck) -> None:
    if not step.frequencies:
        return

    for ifreq, freqs in enumerate(step.frequencies):
        subcase_id = ifreq + 1
        freq_id = ifreq + 1
        if subcase_id in case_control_deck.subcases:
            subcase = case_control_deck.subcases[subcase_id]
        else:
            subcase = case_control_deck.create_new_subcase(subcase_id)

        nastran_model.add_eigrl(freq_id, nd=freqs.nmodes, comment=' per Frequency')
        subcase.add_integer_type('METHOD', freq_id)

def _write_boundary_as_nastran(model: Abaqus,
                               step: Step,
                               nastran_model: BDF,
                               case_control_deck: CaseControlDeck,
                               subcase: Subcase,
                               spc_id: int,
                               spc_ids: list[int]) -> int:
    if not step.boundaries:
        return spc_id

    all_comments_list = []
    for iboundary, boundary in enumerate(step.boundaries):
        comment_list = []
        fixed_spcs = defaultdict(list)
        for (nid, dof), value in boundary.nid_dof_to_value.items():
            if isinstance(nid, str) and nid not in comment_list:
                comment_list.append(nid)

            nids = _get_nodes(model, nid)
            #assert isinstance(nid, int), nid
            for nidi in nids:
                if value == 0.0:
                    fixed_spcs[dof].append(nidi)
                else:
                    raise RuntimeError((nidi, dof, value))

        # add the spcs
        for dof, nids in fixed_spcs.items():
            #  spc_id: int, components: str, nodes
            nastran_model.add_spc1(spc_id, str(dof), nids)

        # apply the comments
        all_comments_list += comment_list
        if comment_list:
            comment = '\n'.join(comment_list)
            nastran_model.spcs[spc_id][0].comment = comment

        spc_ids.append(spc_id)
        spc_id += 1

    assert len(spc_ids) > 0, spc_ids
    if len(spc_ids) > 1:
        if all_comments_list:
            comment = '\n'.join(all_comments_list)
        nastran_model.add_spcadd(spc_id, spc_ids, comment=comment)
        spc_id += 1
    subcase.add('SPC', spc_id-1, [], 'STRESS-type')
    return spc_id

def _create_nastran_loads(model: Abaqus,
                          nastran_model: BDF) -> None:
    log = nastran_model.log
    if nastran_model.case_control_deck is None:
        nastran_model.case_control_deck = CaseControlDeck([], log=nastran_model.log)

    case_control_deck = nastran_model.case_control_deck
    #spc_ids = []
    #_write_boundary_as_nastran(
        #model, model, nastran_model, case_control_deck,
        #subcase_id, spc_id, spc_ids)

    output_map = {
        'U': 'DISP',
        'RF': 'SPCFORCE',  # Reaction Force
        'S': 'STRESS',
        'E': 'STRAIN',
        'ENER': 'ESE',
        #'NOD': disables the error estimator; nastran doesn't have one :)
        #'NOE': disables the error estimator; nastran doesn't have one :)
    }
    spc_id = 1
    load_id = 1
    for istep, step in enumerate(model.steps):
        spc_ids = []
        subcase_id = istep + 1
        if subcase_id in nastran_model.subcases:
            subcase = nastran_model.subcases[subcase_id]
        else:
            subcase = case_control_deck.create_new_subcase(subcase_id)

        _write_frequency(model, step, nastran_model, case_control_deck)
        spc_id = _write_boundary_as_nastran(
            model, step, nastran_model, case_control_deck,
            subcase, spc_id, spc_ids)

        for output in step.node_output + step.element_output:
            output_upper = output.upper()
            if output_upper in {'NOD', 'NOE'}:
                log.warning(f'skipping output request={output}')
                continue

            try:
                base_output = output_map[output_upper]
            except KeyError:
                raise KeyError(f'output={output!r} is not in [u, rf, s, e, ener]')

            request_flags = ['PLOT', 'PRINT']
            if base_output in {'STRESS', 'STRAIN'}:
                request_flags.append('CENTER')
            subcase.add(base_output, 'ALL', request_flags, 'STRESS-type')

        load_comment_list = []
        load_id = _write_distributed_loads(
            model, step, nastran_model, subcase,
            load_id, load_comment_list)
        load_id = _write_concentrated_loads(
            model, step, nastran_model, subcase,
            load_id, load_comment_list)

        if load_comment_list:
            comment = '\n'.join(load_comment_list)
            nastran_model.loads[load_id][0].comment = comment

def _write_concentrated_loads(model: Abaqus,
                              step: Step,
                              nastran_model: BDF, subcase: Subcase,
                              load_id: int,
                              comment_list: list[str]) -> int:
    def fxyz():
        return np.zeros(3, dtype='float32')

    for cload in step.cloads:
        assert nastran_model.sol is None or nastran_model.sol == 101, nastran_model.sol
        nastran_model.sol = 101
        subcase.add('LOAD', load_id, [], 'STRESS-type')
        #subcase['LOAD'] = load_id
        forces = defaultdict(fxyz)
        moments = defaultdict(fxyz)
        for cloadi in cload:
            nid, dof, mag = cloadi
            if isinstance(nid, str) and nid not in comment_list:
                comment_list.append(nid)
            nids = _get_nodes(model, nid)
            assert dof in [1, 2, 3], cload

            for nid in nids:
                if dof in {1, 2, 3}:
                    forces[nid][dof - 1] = mag
                elif dof in {4, 5, 6}:
                    moments[nid][dof - 4] = mag
                else:
                    raise NotImplementedError(cloadi)

        mag = 1.0
        if len(forces):
            for nid, xyz in forces.items():
                assert isinstance(nid, integer_types), nid
                nastran_model.add_force(load_id, nid, mag, xyz, cid=0, comment='')
        if len(moments):
            for nid, xyz in moments.items():
                assert isinstance(nid, integer_types), nid
                nastran_model.add_moment(load_id, nid, mag, xyz, cid=0, comment='')
        #print(step.cloads)
    #step.cloads
    return load_id

def _write_distributed_loads(model: Abaqus,
                             step: Step,
                             nastran_model: BDF, subcase: Subcase,
                             load_id: int,
                             comment_list: list[str]) -> int:
    log = model.log
    for dload in step.dloads:
        assert nastran_model.sol is None or nastran_model.sol == 101, nastran_model.sol
        nastran_model.sol = 101
        subcase.add('LOAD', load_id, [], 'STRESS-type')
        #pressures = []
        for dloadi in dload:
            eid, tag = dloadi[:2]
            if tag in {'P1', 'P2', 'P3', 'P4', 'P5', 'P6'}:
                face = tag
                assert len(dloadi) == 3, dloadi
                mag = dloadi[-1]
                eids = _get_elements(model, eid)
                pressure = mag

                if isinstance(face, str):
                    assert face[0] == 'P' and len(face) == 2, face

                    #cquad4_cquad8_face_map = {
                        #1: (1-1, 2-1),  # Face 1: 1-2
                        #2: (2-1, 3-1),  # Face 2: 2-3
                        #3: (2-1, 3-1),  # Face 3: 3-4
                        #4: (2-1, 3-1),  # Face 4: 4-1
                    #}
                    pressures = [pressure, None, None, None]
                    face_int = int(face[-1])
                    for eid in eids:
                        element = nastran_model.elements[eid]
                        if element.type == 'CHEXA':
                            i1, i3 = chexa_face_map[face_int]
                            n1 = element.nodes[i1]
                            n3 = element.nodes[i3]
                            nastran_model.add_pload4(
                                load_id, [eid], pressures, g1=n1, g34=n3, cid=None, nvector=None,
                                surf_or_line='SURF', line_load_dir='NORM', comment='')

                        elif element.type in {'CTRIA6', 'CTRIA3'}:
                            mapped_face = tri_face_map[face_int]
                            if isinstance(mapped_face, float):
                                pressures = [mapped_face*pressure, None, None, None]
                            elif isinstance(mapped_face, tuple):
                                log.error(f'DLOAD uses P{face_int} for eid={eid} {element.type}?  Assuming normal')
                            else:  # pragma: no cover
                                raise RuntimeError(mapped_face)
                            #assert face_int == 1, face_int
                            nastran_model.add_pload4(
                                load_id, [eid], pressures, g1=None, g34=None, cid=None, nvector=None,
                                surf_or_line='SURF', line_load_dir='NORM', comment='')

                        elif element.type in {'CQUAD4', 'CQUAD8'}:
                            #if face_int != 1:
                            mapped_face = quad_face_map[face_int]
                            if isinstance(mapped_face, float):
                                pressures = [mapped_face*pressure, None, None, None]
                            elif isinstance(mapped_face, tuple):
                                log.error(f'DLOAD uses P{face_int} for eid={eid} {element.type}?  Assuming normal')
                            else:  # pragma: no cover
                                raise RuntimeError(mapped_face)

                            #assert face_int == 1, face_int
                            nastran_model.add_pload4(
                                load_id, [eid], pressures, g1=None, g34=None, cid=None, nvector=None,
                                surf_or_line='SURF', line_load_dir='NORM', comment='')
                        else:  # pragma: no cover
                            raise NotImplementedError(element)
                else:
                    for eid in eids:
                        raise NotImplementedError('tag is not a string.  '
                                                  f'distributed load eid={eid!r} tag={tag!r}')
                        nastran_model.add_pload2(load_id, pressure, [eid], comment='')
                        #nastran_model.add_pload(load_id, pressure, nodes, comment='')

            elif tag == 'GRAV':
                assert len(dloadi) == 6, dloadi
                mag, gx, gy, gz = dloadi[2:]
                N = [gx, gy, gz]
                nastran_model.add_grav(load_id, mag, N, cid=0, mb=0, comment='')
            else:
                raise RuntimeError(dloadi)
    return load_id

def _get_nodes(model: Abaqus, nid: int | str) -> list[int]:
    if isinstance(nid, integer_types):
        nids = [nid]
    else:
        assert isinstance(nid, str), nid
        try:
            nids = model.node_sets[nid.lower()]
        except KeyError:
            model.log.error(f'nid={nid!r} node_sets={list(model.node_sets)}')
            raise
    return nids

def _get_elements(model: Abaqus, eid: int | str) -> list[int]:
    if isinstance(eid, integer_types):
        eids = [eid]
    else:
        assert isinstance(eid, str), eid
        try:
            eids = model.element_sets[eid.lower()]
        except KeyError:
            model.log.error(f'eid={eid!r} element_sets={list(model.element_sets)}')
            raise
    return eids

def cmd_abaqus_to_nastran(argv: Optional[list[str]]=None,
                          log: Optional[SimpleLogger]=None,
                          quiet: bool=False) -> None:
    """Interface for abaqus_to_nastran"""
    if argv is None:  # pragma: no cover
        argv = sys.argv

    import pyNastran
    default_encoding = sys.getdefaultencoding()
    epilog = (
        'Examples:\n'
        '  # creates model.bdf\n'
        '  abaqus_to_nastran model.inp\n\n'
        '  # creates fem.bdf\n'
        '  abaqus_to_nastran model.inp fem.bdf\n\n'
        '  # creates model.bdf with large field format\n'
        '  abaqus_to_nastran model.inp --large\n\n'
        '  # creates model.bdf an alternate encoding\n'
        '  abaqus_to_nastran model.inp --encoding utf-8-sig\n'
    )
    parser = argparse.ArgumentParser(
        prog='abaqus_to_nastran', description='Converts an Abaqus .inp to a Nastran .bdf',
        epilog=epilog, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('ABAQUS_INP_IN', help='path to abaqus.inp file')
    parser.add_argument('NASTRAN_BDF_OUT', nargs='?', default=None,
                        help='path to nastran.bdf file (default=abaqus.bdf)')
    parser.add_argument('-v', '--version', action='version',
                        version=str(pyNastran.__version__))

    nastran_group = parser.add_argument_group('Nastran Options')
    nastran_group.add_argument('--large', action='store_true',
                               help='writes the data in large field format')
    nastran_group.add_argument('--xform', action='store_true',
                               help='transform the model')

    abaqus_group = parser.add_argument_group('Abaqus Options')
    abaqus_group.add_argument('--encoding', default=default_encoding,
                              help='Specify the encoding (e.g., latin1, cp1252, utf8, utf-8-sig); '
                              f'default={default_encoding!s}')
    abaqus_group.add_argument('--debug', action='store_true', help='Turns on debugging')

    args = parser.parse_args(argv[1:])
    if not quiet:  # pragma: no cover
        print(args)
    abaqus_inp_filename = args.ABAQUS_INP_IN
    nastran_filename_out = os.path.splitext(abaqus_inp_filename)[0] + '.bdf'

    if log is None:
        default_level = 'debug' if args.debug else 'info'
        level = 'warning' if quiet else default_level
        from cpylog import SimpleLogger
        log = SimpleLogger(level=level)

    if args.NASTRAN_BDF_OUT:
        nastran_filename_out = args.NASTRAN_BDF_OUT
    else:
        log.info(f"NASTRAN_BDF_OUT wasn't specified; using {nastran_filename_out!r}")

    size = 16 if args.large else 8
    nastran_model = abaqus_to_nastran_filename(
        abaqus_inp_filename, nastran_filename_out,
        encoding=args.encoding, size=size,
        xform=args.xform, log=log)
    nastran_model.log.info(f"finished creating Nastran BDF = '{nastran_filename_out}'")


if __name__ == '__main__':
    cmd_abaqus_to_nastran()
