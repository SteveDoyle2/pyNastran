"""
defines methods to access force/moment/pressure/temperature data:
  - get_forces_moments_array(model, p0, load_case_id,
                            eid_map, nnodes, normals, dependents_nodes,
                            nid_map=None, include_grav=False)
  - get_pressure_array(model, load_case, eids, stop_on_failure=True)
  - get_pressure_faces(model, load_case_id, stop_on_failure=True)
  - get_temperatures_array(model, load_case_id, nid_map=None,
                           fdtype='float32')
  - get_load_arrays(model, subcase_id, nid_map, eid_map, node_ids, normals)

"""
from __future__ import annotations
from typing import Optional, TYPE_CHECKING
import numpy as np

from pyNastran.utils.numpy_utils import integer_types
from pyNastran.bdf.cards.loads.static_loads import update_pload4_vector
from pyNastran.bdf.mesh_utils.loads import _mean_pressure_on_pload4, get_pload1_nodal_loads

if TYPE_CHECKING:  # pragma: no cover
    from cpylog import SimpleLogger
    from pyNastran.bdf.bdf import BDF, PLOAD4


def get_forces_moments_array(model: BDF,
                             p0: np.ndarray,
                             load_case_id: int,
                             eid_map: dict[int, int],
                             nnodes: int,
                             normals: np.ndarray,
                             dependents_nodes,
                             nid_map: Optional[dict[int, int]]=None,
                             include_grav: bool=False,
                             fdtype: str='float32') -> tuple[bool,
                                                             tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]]:
    """
    Gets the forces/moments on the nodes.

    Parameters
    ----------
    p0 : (3, ) float ndarray
        the reference location
    load_case_id : int
        the load id
    nid_map : dict[int nid : int index]
        mapping of node id to node index (e.g., forces)
    eid_map : dict[int eid : int index]
        mapping of element id to array index (e.g., normals)
    nnodes : int
        the number of nodes in nid_map
    normals : (nelements, 3) float ndarray
        the normal vectors for the shells
        what about solids???
    dependents_nodes : set[int]
        MPC/rigid element dependent node ids; loads applied to these
        nodes are warned about.  SPC'd nodes are not dependent nodes.
    include_grav : bool; default=False
        is the mass of the elements considered; unused

    Returns
    -------
    is_loads: bool
        are there any loads?
    temperature_data : tuple(temperature_key, temperatures)
        temperature_key : str
            One of the following:
              TEMPERATURE(MATERIAL)
              TEMPERATURE(INITIAL)
              TEMPERATURE(LOAD)
              TEMPERATURE(BOTH)
        temperatures : (nnodes, 1) float ndarray
            the temperatures
    load_data : tuple(centroidal_pressures, forces, moments, spcd)
        centroidal_pressures : (nelements, 1) float ndarray
            the pressure
        forces/moments : (nnodes, 3) float ndarray
            the forces/moments
        spcd : (nnodes, 3) float ndarray
            the SPCD load application

    Considers
    FORCE, FORCE1, FORCE2, MOMENT, MOMENT1, MOMENT2
    PLOAD
    PLOAD1 - CBAR, CBEAM (lever-rule split to GA/GB; see get_pload1_nodal_loads)
    PLOAD2 - CTRIA3, CQUAD4, CSHEAR
    PLOAD4 - CTRIA3, CTRIA6, CTRIAR
             CQUAD4, CQUAD8, CQUAD, CQUADR, CSHEAR
             CTETRA, CPENTA, CHEXA
    SPCD

    """
    is_loads = False
    if nid_map is None:
        nid_map = model.nid_map
    # model.loads is used instead of card_count, which is only filled in by
    # read_bdf (models built with add_* have an empty card_count)
    if not model.loads and not model.load_combinations:
        return is_loads, (None, None, None, None)
    assert len(nid_map) == nnodes, f'len(nid_map)={len(nid_map)} nnodes={nnodes}'

    loads, scale_factors = model.get_reduced_loads(
        load_case_id, skip_scale_factor0=True)[:2]

    #eids = sorted(model.elements.keys())
    centroidal_pressures = np.zeros(len(model.elements), dtype=fdtype)
    nodal_pressures = np.zeros(len(model.node_ids), dtype=fdtype)

    forces = np.zeros((nnodes, 3), dtype=fdtype)
    moments = np.zeros((nnodes, 3), dtype=fdtype)
    spcd = np.zeros((nnodes, 3), dtype=fdtype)
    # loop thru scaled loads and plot the pressure
    cards_ignored = set()

    assert normals is not None
    fail_nids = set()
    fail_count = 0
    fail_count_max = 3
    loads_to_skip = {'TEMP'}
    nodes = model.nodes

    log = model.log
    debugs_list: list[str] = []
    warnings_list: list[str] = []
    errors_list: list[str] = []
    for load, scale in zip(loads, scale_factors):
        load_type = load.type
        if load_type in loads_to_skip:
            pass
        elif load_type in {'FORCE', 'MOMENT', 'FORCE1', 'FORCE2', 'MOMENT1', 'MOMENT2'}:
            is_loads = True
            if load_type in {'FORCE', 'MOMENT'}:
                # xyz is in the CID frame
                vector = load.to_global() * scale
            else:
                # xyz is the basic unit vector defined by the nodes
                vector = load.xyz * (load.mag * scale)
            nid = load.node_id
            if nid in dependents_nodes:
                fail_nids.add(nid)
                fail_count += 1
                if fail_count < fail_count_max:
                    warnings_list.append(f'    nid={nid} is a dependent node and has a {load_type} applied\n{load}')
            inid = nid_map[nid]
            if load_type.startswith('FORCE'):
                forces[inid] += vector
            else:
                moments[inid] += vector

        elif load_type == 'PLOAD1':
            out = get_pload1_nodal_loads(model, load, scale, loadcase_id=load_case_id)
            if out is None:
                continue
            is_loads = True
            for nid, force, moment in zip(*out):
                if nid in dependents_nodes:
                    fail_nids.add(nid)
                    fail_count += 1
                    if fail_count < fail_count_max:
                        warnings_list.append(f'    nid={nid} is a dependent node and has a '
                                             f'PLOAD1 applied\n{load}')
                inid = nid_map[nid]
                forces[inid] += force
                moments[inid] += moment

        elif load_type == 'PLOAD':
            is_loads = True
            pressure = load.pressure * scale
            nnodes = len(load.nodes)
            if nnodes == 4:
                n1, n2, n3, n4 = load.nodes
                xyz1 = nodes[n1].get_position()
                xyz2 = nodes[n2].get_position()
                xyz3 = nodes[n3].get_position()
                xyz4 = nodes[n4].get_position()
                normal_area = 0.5 * np.cross(xyz3 - xyz1, xyz4 - xyz2)
            elif nnodes == 3:
                n1, n2, n3 = load.nodes
                xyz1 = nodes[n1].get_position()
                xyz2 = nodes[n2].get_position()
                xyz3 = nodes[n3].get_position()
                normal_area = 0.5 * np.cross(xyz2 - xyz1, xyz3 - xyz1)
            else:
                debugs_list.append(f'    case={load_case_id:d} nnodes={nnodes:d} loadtype={load.type!r} not supported')
                continue
            forcei = pressure * normal_area / nnodes
            for nid in load.nodes:
                forces[nid_map[nid]] += forcei

        elif load_type == 'PLOAD2':
            pressure = load.pressure * scale  # there are 4 pressures, but we assume p0
            for eid in load.eids:
                elem = model.elements[eid]
                if elem.type in {'CTRIA3', 'CQUAD4', 'CTRIAR', 'CQUADR', 'CSHEAR'}:
                    is_loads = True
                    node_ids = elem.node_ids
                    nnodes = len(node_ids)
                    ie = eid_map[eid]
                    normal = normals[ie, :]

                    area = elem.Area()
                    forcei = pressure * normal * area / nnodes
                    # r = elem.Centroid() - p0
                    # m = np.cross(r, f)
                    centroidal_pressures[ie] += pressure
                    for nid in node_ids:
                        if nid in dependents_nodes:
                            fail_nids.add(nid)
                            fail_count += 1
                            if fail_count < fail_count_max:
                                warnings_list.append(f'    nid={nid} is a dependent node and has a '
                                                     f'PLOAD2 applied\n{load}')
                        forces[nid_map[nid]] += forcei
                    # F += f
                    # M += m
                else:
                    log.debug('    case=%s etype=%r loadtype=%r not supported' % (
                        load_case_id, elem.type, load.type))

        elif load_type == 'PLOAD4':
            is_loads = True
            eids_missing = _get_forces_moments_pload4(
                model, nid_map, eid_map, normals, load,
                dependents_nodes,
                nodal_pressures, centroidal_pressures,
                forces, scale,
                fail_nids, fail_count, fail_count_max)
            if eids_missing:
                errors_list.append('missing PLOAD4 element ids=%s on:\n%s' % (
                    eids_missing, load.rstrip()))

        elif load_type == 'SPCD':
            is_loads = True
            #self.nodes = [integer(card, 2, 'G1'),]
            #self.constraints = [components_or_blank(card, 3, 'C1', '0')]
            #self.enforced = [double_or_blank(card, 4, 'D1', 0.0)]
            for nid, c1, d1 in zip(load.node_ids, load.components, load.enforced):
                if nid in dependents_nodes:
                    fail_nids.add(nid)
                    fail_count += 1
                    if fail_count < fail_count_max:
                        warnings_list.append(f'    nid={nid} is a dependent node and has an'
                                             f' SPCD applied\n{load}')
                c1 = int(c1)
                assert c1 in {1, 2, 3, 4, 5, 6}, c1
                if c1 < 4:
                    spcd[nid_map[nid], c1 - 1] = d1
        elif load_type == 'SLOAD':
            is_loads = True
            for nid, mag in zip(load.nodes, load.mags):
                forces[nid_map[nid]] += np.array([mag * scale, 0., 0.])
        else:
            if load_type not in cards_ignored:
                cards_ignored.add(load_type)
                warnings_list.append('  get_forces_moments_array - unsupported '
                                     f'load.type = {load_type}')

    if debugs_list:
        log.debug('\n'.join(debugs_list))
    if warnings_list:
        log.warning('\n'.join(warnings_list))
    if errors_list:
        log.error('\n'.join(errors_list))

    if fail_count:
        fail_nids_array = np.array(list(fail_nids))
        fail_nids_array.sort()
        log.warning('fail_nids = %s' % fail_nids_array)
    return is_loads, (centroidal_pressures, forces, moments, spcd)


def _get_forces_moments_pload4(model: BDF,
                               nid_map: dict[int, int],
                               eid_map: dict[int, int],
                               normals: np.ndarray,
                               load: PLOAD4,
                               dependents_nodes,
                               nodal_pressures: np.ndarray,
                               centroidal_pressures: np.ndarray,
                               forces: np.ndarray,
                               scale: float,
                               fail_nids: set[int],
                               fail_count: int, fail_count_max: int) -> list[int]:
    # multiple elements
    eids_missing = []

    log: SimpleLogger = model.log
    debugs_list = []
    warnings_list = []
    for elem in load.eids_ref:
        if isinstance(elem, integer_types):
            # Nastran is NOT OK with missing element ids
            eids_missing.append(elem)
            continue
        eid = elem.eid
        ie = eid_map[eid]
        normal = normals[ie, :]
        # pressures[eids.index(elem.eid)] += p
        if elem.type in {'CTRIA3', 'CTRIA6', 'CTRIAR'}:
            area = elem.get_area()
            elem_node_ids = elem.node_ids
            nface = len(elem_node_ids)

            if load.surf_or_line == 'SURF':
                cid = load.Cid()
                normal = update_pload4_vector(load, normal, cid)
            else:
                msg = (f'surf_or_line={load.surf_or_line!r} on PLOAD4 is not supported\n'
                       f'{load}')
                debugs_list.append(msg)
                continue

            pressures = load.pressures[:nface]
            pressure = scale * _mean_pressure_on_pload4(pressures, load, elem)

            forcei = pressure * area * normal / nface
            for nid in elem_node_ids:
                if nid in dependents_nodes:
                    fail_nids.add(nid)
                    fail_count += 1
                    if fail_count < fail_count_max:
                        warnings_list.append(
                            f'    nid={nid:d} is a dependent node and has a'
                            f' PLOAD4 applied\n{load}')
                #forces[nids.index(nid)] += F
                i = nid_map[nid]
                try:
                    forces[i, :] += forcei
                except IndexError:
                    print(f'i = {i}')
                    print('normals.shape = %s' %  str(normals.shape))
                    print('forces.shape = %s' % str(forces.shape))
                    print('normal = ', normal)
                    print('forces[i, :] = ', forces[i, :])
                    raise
            centroidal_pressures[ie] += pressure
            #nface = 3
        elif elem.type in {'CQUAD4', 'CQUAD8', 'CQUAD', 'CQUADR', 'CSHEAR'}:
            area = elem.get_area()
            elem_node_ids = elem.node_ids
            nface = len(elem_node_ids)

            if load.surf_or_line == 'SURF':
                cid = load.Cid()
                if cid in [0, None] and np.abs(load.nvector).max() == 0.0:
                    # element surface normal
                    pass
                else:
                    if np.linalg.norm(load.nvector) != 0.0 and cid in {0, None}:
                        normal = load.nvector / np.linalg.norm(load.nvector)
                    else:
                        raise NotImplementedError(f'cid={cid:d} nvector={load.nvector} on a '
                                                  f'PLOAD4 is not supported\n{load}')
            else:  # pragma: no cover
                msg = (f'surf_or_line={load.surf_or_line} on PLOAD4 is not supported\n'
                       f'{load}')
                debugs_list.append(msg)
                continue

            pressures = load.pressures[:nface]
            pressure = scale * _mean_pressure_on_pload4(pressures, load, elem)
            centroidal_pressures[ie] += pressure

            forcei = pressure * area * normal / nface

            for nid in elem_node_ids:
                if nid in dependents_nodes:
                    fail_nids.add(nid)
                    fail_count += 1
                    if fail_count < fail_count_max:
                        warnings_list.append(f'    nid={nid:d} is a dependent node and has a'
                                             f' PLOAD4 applied\n{load}')
                #forces[nids.index(nid)] += F
                i = nid_map[nid]
                try:
                    forces[i, :] += forcei
                except IndexError:
                    print('i = %s' % i)
                    print('normals.shape = %s' %  str(normals.shape))
                    print('forces.shape = %s' % str(forces.shape))
                    print('normal = ', normal)
                    print('forces[i, :] = ', forces[i, :])
                    raise
                nface = 4
        else:
            elem_node_ids = elem.node_ids
            if elem.type == 'CTETRA':
                #face1 = elem.get_face(load.g1_ref.nid, load.g34_ref.nid)
                facn = elem.get_face_area_centroid_normal(
                    load.g1_ref.nid, load.g34_ref.nid)
                face, area, face_centroid, normal = facn
                #assert face == face1
                nface = 3
            elif elem.type == 'CHEXA':
                #face1 = elem.get_face(load.g34_ref.nid, load.g1_ref.nid)
                facn = elem.get_face_area_centroid_normal(
                    load.g34_ref.nid, load.g1_ref.nid)
                face, area, face_centroid, normal = facn
                #assert face == face1
                nface = 4
            elif elem.type == 'CPENTA':
                g1 = load.g1_ref.nid
                if load.g34 is None:
                    #face1 = elem.get_face(g1)
                    facn = elem.get_face_area_centroid_normal(g1)
                    face, area, face_centroid, normal = facn
                    nface = 3
                else:
                    #face1 = elem.get_face(g1, load.g34.nid)
                    facn = elem.get_face_area_centroid_normal(g1, load.g34_ref.nid)
                    face, area, face_centroid, normal = facn
                    nface = 4
                #assert face == face1
            #elif elem.type == 'CPYRAM':
            else:
                #case={load_case_id}
                msg = (f'eid={eid} etype={elem.type!r} '
                       f'loadtype={load.type!r} not supported')
                debugs_list.append(msg)
                continue

            pressures = load.pressures[:nface]
            assert len(pressures) == nface
            cid = load.Cid()
            if load.surf_or_line == 'SURF':
                pressure = scale * _mean_pressure_on_pload4(pressures, load, elem)
                load_dir = update_pload4_vector(load, normal, cid)

                f = pressure * area * load_dir
            else:
                msg = (f'surf_or_line={load.surf_or_line!r} on PLOAD4 is not supported\n'
                       f'{load}')
                debugs_list.append(msg)
                continue

            for inid in face:
                inidi = nid_map[elem_node_ids[inid]]
                nodal_pressures[inid] += pressure / nface
                forces[inidi, :] += f / nface
            centroidal_pressures[ie] += pressure

            #r = centroid - p
            #load.cid.transformToGlobal()
            #m = np.cross(r, f)
            #M += m
    if debugs_list:
        log.warning('\n'.join(debugs_list))
    if warnings_list:
        log.warning('\n'.join(warnings_list))
    return eids_missing

def get_pressure_array(model: BDF, load_case_id: int, eids,
                       stop_on_failure: bool=True,
                       fdtype: str='float32') -> tuple[bool, np.ndarray]:
    """
    Gets the shell pressures for a load case.

    Parameters
    ----------
    load_case_id : int
        the load case to get the pressure contour for
    eids : (nelements, ) int ndarray
        the element ids in sorted order
    stop_on_failure : bool; default=True
        crashes if the load_case_id doesn't exist

    Returns
    -------
    is_pressure : bool
        is there pressure data
    pressures : (nelements, 1) float ndarray
        ndarray : the centroidal pressures

    """
    if not any(['PLOAD' in model.card_count, 'PLOAD2' in model.card_count,
                'PLOAD4' in model.card_count]):
        return False, np.array([])
    cards_ignored = set()
    pressure_loads = {'PLOAD', 'PLOAD1', 'PLOAD2', 'PLOAD4'}

    if not isinstance(load_case_id, integer_types):
        msg = 'load_case_id must be an integer; type=%s, load_case_id=\n%r' % (
            type(load_case_id), load_case_id)
        raise TypeError(msg)

    loads, scale_factors = model.get_reduced_loads(
        load_case_id, stop_on_failure=stop_on_failure)[:2]
    if len(scale_factors) == 0:
        return False, np.array([])
    pressures = np.zeros(len(model.elements), dtype=fdtype)

    shells = {
        'CTRIA3', 'CTRIA6', 'CTRIA', 'CTRIAR',
        'CQUAD4', 'CQUAD8', 'CQUAD', 'CQUADR', 'CSHEAR'}
    etypes_skipped = set()
    iload = 0
    nloads = len(loads)
    show_nloads = nloads > 5000
    # loop thru scaled loads and plot the pressure
    for load, scale in zip(loads, scale_factors):
        if show_nloads and iload % 5000 == 0:
            model.log.debug(f'  NastranIOv iload={iload:d}/{nloads:d}')
        if load.type == 'PLOAD4':
            #print(load.object_attributes())
            eids_missing = []
            for elem in load.eids_ref:
                #elem = model.elements[eid]
                if isinstance(elem, integer_types):
                    eids_missing.append(elem)
                    # Nastran is NOT OK with missing element ids
                    continue

                if elem.type in shells:
                    pressure = load.pressures[0] * scale

                    # single element per PLOAD
                    #eid = elem.eid
                    #pressures[eids.index(eid)] = pressure

                    # multiple elements
                    #for elem in load.eids:
                    ie = np.searchsorted(eids, elem.eid)
                    #pressures[ie] += p  # correct; we can't assume model orientation
                    pressures[ie] += pressure

                #elif elem.type in ['CTETRA', 'CHEXA', 'CPENTA']:
                    #A, centroid, normal = elem.get_face_area_centroid_normal(
                        #load.g34_ref.nid, load.g1_ref.nid)
                    #r = centroid - p
                else:
                    etypes_skipped.add(elem.type)
            if eids_missing:
                model.log.error('missing PLOAD4 element ids=%s on:\n%s' % (
                    eids_missing, load.rstrip()))

        elif load.type == 'PLOAD2':
            pressure = load.pressure * scale  # there are 4 pressures, but we assume p0
            for eid in load.eids:
                elem = model.elements[eid]
                ie = np.searchsorted(eids, elem.eid)
                pressures[ie] += pressure

        #elif load.type == 'PLOAD1':
            #pass
        #elif load.type == 'PLOAD':
            # applied to a node, not an element...
            #pressures[ie] = load.pressure * scale
        elif load.type not in pressure_loads:
            continue
        elif load.type in pressure_loads:
            if load.type not in cards_ignored:
                cards_ignored.add(load.type)
                model.log.warning('  get_pressure_array - unsupported '
                                  f'load.type = { load.type}')
        #else:
            #pass
        iload += 1

    if len(etypes_skipped):
        model.log.warning(f'skipping pressure on {list(etypes_skipped)}')
    return True, pressures


SHELL_PRESSURE_TYPES = {
    'CTRIA3', 'CTRIA6', 'CTRIAR',
    'CQUAD4', 'CQUAD8', 'CQUAD', 'CQUADR', 'CSHEAR'}
SOLID_PRESSURE_TYPES = {'CTETRA', 'CPENTA', 'CHEXA'}


class PressureFaces:
    """
    The loaded faces of a pressure load case (see ``get_pressure_faces``)

    Attributes
    ----------
    eids : (nfaces, ) int ndarray
        the element id of each face
    nnodes : (nfaces, ) int ndarray
        3 (triangle) or 4 (quad)
    xyz : (nfaces, 4, 3) float ndarray
        the corner positions in the basic frame; xyz[i, 3] = xyz[i, 0]
        for a triangle
    centroid : (nfaces, 3) float ndarray
        the face centroids in the basic frame
    area : (nfaces, ) float ndarray
        the face areas
    pressure : (nfaces, ) float ndarray
        the scaled mean pressure on each face (PLOAD4 P1-P4 are averaged)
    load_direction : (nfaces, 3) float ndarray
        the unit direction a positive pressure acts in
        (the force on a face is pressure * area * load_direction)
    outward : (nfaces, 3) float ndarray
        the unit normal pointing away from the element (solids) or the
        element normal (shells); used to offset a face so it's visible

    """
    def __init__(self, eids: np.ndarray, nnodes: np.ndarray, xyz: np.ndarray,
                 centroid: np.ndarray, area: np.ndarray, pressure: np.ndarray,
                 load_direction: np.ndarray, outward: np.ndarray):
        self.eids = eids
        self.nnodes = nnodes
        self.xyz = xyz
        self.centroid = centroid
        self.area = area
        self.pressure = pressure
        self.load_direction = load_direction
        self.outward = outward

    @property
    def nfaces(self) -> int:
        return len(self.eids)

    @property
    def force(self) -> np.ndarray:
        """(nfaces, 3) float ndarray: the resultant force on each face"""
        return (self.pressure * self.area)[:, np.newaxis] * self.load_direction

    def __repr__(self) -> str:
        return f'PressureFaces(nfaces={self.nfaces})'


def get_pressure_faces(model: BDF, load_case_id: int,
                       stop_on_failure: bool=True) -> Optional[PressureFaces]:
    """
    Gets the loaded faces (shell and solid) for a pressure load case

    Parameters
    ----------
    model : BDF
        a cross-referenced model
    load_case_id : int
        the LOAD id (LOAD combinations are reduced)
    stop_on_failure : bool; default=True
        crashes if the load_case_id doesn't exist

    Returns
    -------
    faces : PressureFaces or None
        None if there is no PLOAD2/PLOAD4 pressure

    Notes
    -----
    - Supports PLOAD4 (SURF) on CTRIA3/6/R, CQUAD4/8/R, CQUAD, CSHEAR,
      CTETRA, CPENTA, CHEXA and PLOAD2 on shells.
    - A positive pressure on a shell acts along the element normal; on a
      solid face it acts into the element (NX QRG PLOAD4).  The solid face
      normal is oriented with the element centroid because the
      ``get_face_area_centroid_normal`` normals don't have a consistent
      sign across element types.
    - A face loaded more than once (e.g., two PLOAD4s in a LOAD
      combination) is one face with the summed pressure; the direction of
      the first load is used.
    - TODO: PLOAD (grid-defined faces), CPYRAM, PLOAD4 LINE and PLOAD4
      with CID != 0 are skipped
    - TODO: PLOAD4 P1-P4 corner pressures are averaged (no variation
      across the face)

    """
    if not isinstance(load_case_id, integer_types):
        raise TypeError(f'load_case_id must be an integer; type={type(load_case_id)}, '
                        f'load_case_id=\n{load_case_id!r}')

    loads, scale_factors = model.get_reduced_loads(
        load_case_id, stop_on_failure=stop_on_failure)[:2]
    log = model.log

    # (eid, sorted face node ids) -> face index
    face_map: dict[tuple[int, tuple[int, ...]], int] = {}
    eids = []
    nnodes = []
    xyzs = []
    centroids = []
    areas = []
    pressures = []
    load_directions = []
    outwards = []
    etypes_skipped = set()
    messages = []

    def _add_face(eid: int, face_nids: list[int], xyz: np.ndarray,
                  pressure: float, load_direction: np.ndarray,
                  outward: np.ndarray) -> None:
        key = (eid, tuple(sorted(face_nids)))
        if key in face_map:
            pressures[face_map[key]] += pressure
            return
        face_map[key] = len(eids)
        nface = len(face_nids)
        centroid = xyz.mean(axis=0)
        if nface == 3:
            area = 0.5 * np.linalg.norm(np.cross(xyz[1] - xyz[0], xyz[2] - xyz[0]))
            xyz = np.vstack([xyz, xyz[0]])
        else:
            area = 0.5 * np.linalg.norm(np.cross(xyz[2] - xyz[0], xyz[3] - xyz[1]))
        eids.append(eid)
        nnodes.append(nface)
        xyzs.append(xyz)
        centroids.append(centroid)
        areas.append(area)
        pressures.append(pressure)
        load_directions.append(load_direction)
        outwards.append(outward)

    for load, scale in zip(loads, scale_factors):
        if load.type == 'PLOAD4':
            if load.surf_or_line != 'SURF':
                messages.append(f'surf_or_line={load.surf_or_line!r} on PLOAD4 is not supported\n{load}')
                continue
            cid = load.Cid()
            for elem in load.eids_ref:
                if isinstance(elem, integer_types):
                    messages.append(f'missing PLOAD4 element id={elem} on:\n{load.rstrip()}')
                    continue
                etype = elem.type
                if etype in SHELL_PRESSURE_TYPES:
                    nface = 3 if etype.startswith('CTRIA') else 4
                    face_nids = elem.node_ids[:nface]
                    xyz = np.array([node.get_position() for node in elem.nodes_ref[:nface]])
                    outward = elem.Normal()
                elif etype in SOLID_PRESSURE_TYPES:
                    # same argument order as _get_forces_moments_pload4
                    if etype == 'CTETRA':
                        face = elem.get_face_area_centroid_normal(load.g1_ref.nid, load.g34_ref.nid)[0]
                    elif etype == 'CHEXA':
                        face = elem.get_face_area_centroid_normal(load.g34_ref.nid, load.g1_ref.nid)[0]
                    else:
                        g34 = None if load.g34 is None else load.g34_ref.nid
                        face = elem.get_face_area_centroid_normal(load.g1_ref.nid, g34)[0]
                    all_nids = elem.node_ids
                    face_nids = [all_nids[iface] for iface in face]
                    xyz = np.array([elem.nodes_ref[iface].get_position() for iface in face])
                    nface = len(face)
                    if nface == 3:
                        normal = np.cross(xyz[1] - xyz[0], xyz[2] - xyz[0])
                    else:
                        normal = np.cross(xyz[2] - xyz[0], xyz[3] - xyz[1])
                    normal /= np.linalg.norm(normal)
                    if normal @ (xyz.mean(axis=0) - elem.Centroid()) < 0.:
                        normal *= -1.
                    outward = normal
                else:
                    etypes_skipped.add(etype)
                    continue

                # positive pressure acts into a solid
                default_direction = outward if etype in SHELL_PRESSURE_TYPES else -outward
                try:
                    load_direction = update_pload4_vector(load, default_direction, cid)
                except NotImplementedError as error:
                    # PLOAD4 with a CID; log it and skip the face
                    messages.append(str(error))
                    continue
                pressure = scale * _mean_pressure_on_pload4(load.pressures[:nface], load, elem)
                _add_face(elem.eid, face_nids, xyz, pressure, load_direction, outward)

        elif load.type == 'PLOAD2':
            for eid in load.element_ids:
                elem = model.elements[eid]
                etype = elem.type
                if etype not in SHELL_PRESSURE_TYPES:
                    etypes_skipped.add(etype)
                    continue
                nface = 3 if etype.startswith('CTRIA') else 4
                xyz = np.array([node.get_position() for node in elem.nodes_ref[:nface]])
                normal = elem.Normal()
                _add_face(eid, elem.node_ids[:nface], xyz, scale * load.pressure,
                          normal, normal)

    if messages:
        log.warning('\n'.join(messages))
    if etypes_skipped:
        log.warning(f'get_pressure_faces: skipping pressure on {sorted(etypes_skipped)}')
    if len(eids) == 0:
        return None

    faces = PressureFaces(
        np.array(eids, dtype='int32'), np.array(nnodes, dtype='int32'),
        np.array(xyzs, dtype='float64'), np.array(centroids, dtype='float64'),
        np.array(areas, dtype='float64'), np.array(pressures, dtype='float64'),
        np.array(load_directions, dtype='float64'), np.array(outwards, dtype='float64'))
    return faces

def get_temperatures_array(model: BDF,
                           load_case_id: int,
                           nid_map: Optional[dict[int, int]]=None,
                           fdtype: str='float32') -> tuple[bool, np.ndarray]:
    """
    Builds the temperature array based on thermal cards.

    Parameters
    ----------
    load_case_id : int
        the load id
    nid_map : dict[node_id, value] default=None -> auto
        node_id : int
            node id
        value : int
            index
    dtype : str; default='float32'
        the type of the temperature array

    Returns
    -------
    is_temperatures : bool
        is there temperature data
    temperatures : (nnodes, ) float ndarray
        the temperatures

    """
    if 'TEMP' not in model.card_count and 'TEMPD' not in model.card_count:
        return False, np.array([])
    is_temperatures = True

    if nid_map is None:
        nid_map = model.nid_map
    loads, scale_factors = model.get_reduced_loads(load_case_id)[:2]
    tempd = model.tempds[load_case_id].temperature if load_case_id in model.tempds else 0.
    temperatures = np.ones(len(nid_map), dtype=fdtype) * tempd

    skip_loads = {
        'FORCE', 'FORCE1', 'FORCE2',
        'MOMENT', 'MOMENT1', 'MOMENT2',
        'PLOAD', 'PLOAD1', 'PLOAD2', 'PLOAD4',
        'GRAV', 'ACCEL', 'ACCEL1',
        'ACSRCE', 'TLOAD1', 'TLOAD2', 'RLOAD1', 'RLOAD2',
        'RFORCE', 'RFORCE1', 'SPCD', 'DEFORM',
        'TEMPD',
        # 'GMLOAD',
    }
    for load, scale in zip(loads, scale_factors):
        if load.type in skip_loads:
            continue

        assert scale == 1.0, str(load)
        if load.type == 'TEMP':
            temps_dict = load.temperatures
            for nid, val in temps_dict.items():
                nidi = nid_map[nid]
                temperatures[nidi] = val
        else:
            model.log.debug(f'skipping card in get_temperatures_array\n{load.rstrip()}')
    return is_temperatures, temperatures

def get_load_arrays(model: BDF, subcase_id: int,
                    eid_map, node_ids,
                    normals,
                    nid_map=None,
                    dependents_nodes: Optional[set[int]]=None,
                    stop_on_failure: bool=True,
                    fdtype: str='float32') -> tuple[
                        #centroidal_pressures, forces, moments, spcd
                        np.ndarray, np.ndarray, np.ndarray, np.ndarray
                    ]:
    """
    Gets the following load arrays

    Loads include:
     - Temperature
     - Pressure (Centroidal)
     - Forces
     - SPCD

    Parameters
    ----------
    model : BDF()
        the BDF object
    subcase_id : int
        the subcase id
    eid_map : dict[int eid : int index]
        ???
    node_ids : list[int] / int ndarray
        the node ids in sorted order
    normals : (nelements, 3) ndarray?
        the normal vectors for the shells
        what about solids???
    dependents_nodes : set[int]; default=None -> set()
        MPC/rigid element dependent node ids; loads applied to these
        nodes are warned about.  SPC'd nodes are not dependent nodes.

    Returns
    -------
    found_load : bool
        a flag that indicates if load data was found
    found_temperature : bool
        a flag that indicates if temperature data was found
    temperature_data : tuple(temperature_key, temperatures)
        temperature_key : str
            One of the following:
              TEMPERATURE(MATERIAL)
              TEMPERATURE(INITIAL)
              TEMPERATURE(LOAD)
              TEMPERATURE(BOTH)
        temperatures : (nnodes, 1) float ndarray
            the temperatures
    load_data : tuple(centroidal_pressures, forces, moments, spcd)
        centroidal_pressures : (nelements, 1) float ndarray
            the pressure
        forces/moments : (nnodes, 3) float ndarray
            the forces/moments
        spcd : (nnodes, 3) float ndarray
            the SPCD load application

    """
    subcase = model.subcases[subcase_id]
    if nid_map is None:
        nid_map = model.nid_map
    if dependents_nodes is None:
        dependents_nodes = set()
    nnodes = len(node_ids)
    assert len(nid_map) == nnodes, 'len(nid_map)=%s nnodes=%s' % (len(nid_map), nnodes)
    is_loads = False
    is_temperatures = False

    load_keys = (
        'LOAD', 'TEMPERATURE(MATERIAL)', 'TEMPERATURE(INITIAL)',
        'TEMPERATURE(LOAD)', 'TEMPERATURE(BOTH)')
    temperature_keys = (
        'TEMPERATURE(MATERIAL)', 'TEMPERATURE(INITIAL)',
        'TEMPERATURE(LOAD)', 'TEMPERATURE(BOTH)')

    centroidal_pressures = np.array([])
    forces = np.array([])
    moments = np.array([])
    spcd = np.array([])
    temperature_key = None
    temperatures = np.array([])
    for key in load_keys:
        try:
            load_case_id = subcase.get_parameter(key)[0]
        except KeyError:
            # print('no %s for isubcase=%s' % (key, subcase_id))
            continue
        #model.log.debug('key=%s load_case_id=%s' % (key, load_case_id))

        try:
            unused_load_case = model.get_reduced_loads(
                load_case_id, scale=1.,
                consider_load_combinations=True,
                skip_scale_factor0=False,
                stop_on_failure=True,
                msg='')
        except KeyError:
            msg = f'LOAD={load_case_id} not found'
            if stop_on_failure:
                raise KeyError(msg)
            model.log.warning(msg)
            continue

        if key == 'LOAD':
            p0 = np.array([0., 0., 0.], dtype=fdtype)
            is_loadsi, load_results = get_forces_moments_array(
                model, p0, load_case_id,
                eid_map=eid_map,
                nnodes=nnodes,
                normals=normals,
                dependents_nodes=dependents_nodes,
                nid_map=nid_map,
                include_grav=False)
            centroidal_pressures, forces, moments, spcd = load_results
            #if (centroidal_pressures is not None) or np.abs(forces).max() > 0. or np.abs(moments).max() > 0.: # or any of the others
                #is_loads = True
            if is_loadsi:
                is_loads = True
        elif key in temperature_keys:
            is_temperatures, temperatures = get_temperatures_array(
                model, load_case_id, nid_map=nid_map, fdtype=fdtype)
            temperature_key = key
        else:  # pragma: no cover
            raise NotImplementedError(key)
    temperature_data = (temperature_key, temperatures)
    load_data = (centroidal_pressures, forces, moments, spcd)
    return is_loads, is_temperatures, temperature_data, load_data
