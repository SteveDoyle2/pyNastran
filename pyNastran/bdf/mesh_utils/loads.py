"""
Defines:
  - sum_forces_moments
      find the net force/moment on the model
  - sum_forces_moments_elements
      find the net force/moment on the model for a subset of elements

"""
from __future__ import annotations
from typing import Optional, TYPE_CHECKING
from math import radians, sin, cos
import numpy as np
from pyNastran.utils.numpy_utils import integer_types
from pyNastran.bdf.utils import get_xyz_cid0_dict, transform_load
from pyNastran.bdf.cards.loads.static_loads import update_pload4_vector, PLOAD, PLOAD2, PLOAD4
from pyNastran.femutils.inertia_relief import rforce_alpha_operator, skew_stack

SOLID_TYPES = {'CTETRA', 'CPENTA', 'CPYRAM', 'CHEXA'}

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.nptyping_interface import NDArray3float
    from pyNastran.bdf.bdf import (
        BDF, Subcase, Coord,
        CBAR, CQUAD4, CTRIA3,
        PLOAD1, PLOAD2, PLOAD4,
        FORCE, FORCE1, FORCE2,
        MOMENT, MOMENT1, MOMENT2, SLOAD,
        GRAV, RFORCE)
    FgLoad = (PLOAD | PLOAD2 | PLOAD4 |
              FORCE | FORCE1 | FORCE2 |
              MOMENT | MOMENT1 | MOMENT2 | SLOAD)


def isnan(value: Optional[float]) -> bool:
    return value is None or np.isnan(value)


def sum_forces_moments(model: BDF,
                       p0: int | np.ndarray,
                       loadcase_id: int,
                       cid: int=0,
                       include_grav: bool=False,
                       xyz_cid0: Optional[dict[int, NDArray3float]]=None,
                       include_rforce: bool=False,
                       ) -> tuple[NDArray3float, NDArray3float]:
    """
    Sums applied forces & moments about a reference point p0 for all
    load cases.

    Considers:
      - FORCE, FORCE1, FORCE2
      - MOMENT, MOMENT1, MOMENT2
      - PLOAD, PLOAD1 (CBAR/CBEAM), PLOAD2, PLOAD4
      - GRAV, RFORCE (with include_grav / include_rforce)
      - LOAD

    Parameters
    ----------
    model : BDF()
        a BDF object
    p0 : NUMPY.NDARRAY shape=(3,) or integer (node ID)
        the reference point
    loadcase_id : int
        the LOAD=ID to analyze
    cid : int; default=0
        the coordinate system for the summation
    include_grav : bool; default=False
        includes GRAV loads; off by default because it lumps the model mass
        to the grids, which is slow on large models
    xyz_cid0 : None / dict[int] = (3, ) ndarray
        the nodes in the global coordinate system
    include_rforce : bool; default=False
        includes RFORCE loads (same cost as include_grav).  GRAV and RFORCE
        use the lumped grid mass (see ``get_grid_mass_blocks``), matching
        Nastran's OLOAD, including PARAM,WTMASS and CONM2 offsets/inertia.

    Returns
    -------
    forces : NUMPY.NDARRAY shape=(3,)
        the forces
    moments : NUMPY.NDARRAY shape=(3,)
        the moments

    .. warning:: not full validated
    .. todo:: It's super slow for cid != 0.   We can speed this up a lot
             if we calculate the normal, area, centroid based on
             precomputed node locations.

    Pressure acts in the normal direction per model/real/loads.bdf and loads.f06

    """
    if not isinstance(loadcase_id, integer_types):
        raise RuntimeError('loadcase_id must be an integer; loadcase_id=%r' % loadcase_id)

    xyz_ref = _get_load_summation_point(model, p0, cid=0)
    loads, scale_factors, unused_is_grav = model.get_reduced_loads(
        loadcase_id, skip_scale_factor0=True)

    F = np.array([0., 0., 0.])
    M = np.array([0., 0., 0.])
    xyz = get_xyz_cid0_dict(model, xyz_cid0=xyz_cid0)

    unsupported_types = set()
    mass_blocks = None
    xyz_grid = None
    for load, scale in zip(loads, scale_factors):
        #if load.type not in ['FORCE1']:
            #continue
        if load.type == 'FORCE':
            if load.Cid() != 0:
                cp_ref = load.cid_ref
                #from pyNastran.bdf.bdf import CORD2R
                #cp_ref = CORD2R()
                f = load.mag * cp_ref.transform_vector_to_global(load.xyz) * scale
            else:
                f = load.mag * load.xyz * scale

            node = model.Node(load.node_id)
            r = xyz[node.nid] - xyz_ref
            m = np.cross(r, f)
            F += f
            M += m
        elif load.type == 'FORCE1':
            f = load.mag * load.xyz * scale
            node = model.Node(load.node_id)
            r = xyz[node.nid] - xyz_ref
            m = np.cross(r, f)
            F += f
            M += m
        elif load.type == 'FORCE2':
            f = load.mag * load.xyz * scale
            node = model.Node(load.node_id)
            r = xyz[node.nid] - xyz_ref
            m = np.cross(r, f)
            F += f
            M += m
        elif load.type == 'MOMENT':
            if load.Cid() != 0:
                cp = load.cid_ref
                #from pyNastran.bdf.bdf import CORD2R
                #cp = CORD2R()
                m = load.mag * cp.transform_vector_to_global(load.xyz) * scale
            else:
                m = load.mag * load.xyz * scale
            M += m
        elif load.type == 'MOMENT1':
            m = load.mag * load.xyz * scale
            M += m
        elif load.type == 'MOMENT2':
            m = load.mag * load.xyz * scale
            M += m

        elif load.type == 'PLOAD':
            nodes = load.node_ids
            nnodes = len(nodes)
            if nnodes == 3:
                n1, n2, n3 = xyz[nodes[0]], xyz[nodes[1]], xyz[nodes[2]]
                axb = np.cross(n1 - n2, n1 - n3)
                centroid = (n1 + n2 + n3) / 3.
            elif nnodes == 4:
                n1, n2, n3, n4 = xyz[nodes[0]], xyz[nodes[1]], xyz[nodes[2]], xyz[nodes[3]]
                axb = np.cross(n1 - n3, n2 - n4)
                centroid = (n1 + n2 + n3 + n4) / 4.
            else:
                msg = 'invalid number of nodes on PLOAD card; nodes=%s' % str(nodes)
                raise RuntimeError(msg)

            area, normal = _get_area_normal(axb, nodes, xyz)
            r = centroid - xyz_ref
            f = load.pressure * area * normal * scale
            m = np.cross(r, f)

            F += f
            M += m

        elif load.type == 'PLOAD1':
            _pload1_total(model, loadcase_id, load, scale, xyz, F, M, xyz_ref)

        elif load.type == 'PLOAD2':
            pressure = load.pressure * scale
            for eid in load.element_ids:
                elem = model.elements[eid]
                if elem.type in ['CTRIA3', 'CQUAD4', 'CSHEAR', 'CQUADR', 'CTRIAR']:
                    n = elem.Normal()
                    area = elem.Area()
                    f = pressure * n * area
                    r = elem.Centroid() - xyz_ref
                    m = np.cross(r, f)
                    F += f
                    M += m
                else:
                    model.log.warning('case=%s etype=%r loadtype=%r not supported' % (
                        loadcase_id, elem.type, load.type))
        elif load.type == 'PLOAD4':
            _pload4_total(loadcase_id, load, scale, xyz, F, M, xyz_ref)

        elif load.type in {'GRAV', 'RFORCE'}:
            if (load.type == 'GRAV' and not include_grav) or (
                    load.type == 'RFORCE' and not include_rforce):
                continue
            if mass_blocks is None:  # lump the mass once (slow)
                unused_nids, xyz_grid, mass_blocks = get_grid_mass_blocks(model, xyz)
            f, m = _mass_load_total(load, scale, xyz, xyz_grid, mass_blocks, xyz_ref)
            F += f
            M += m
        else:
            # we collect them so we only get one print
            unsupported_types.add(load.type)

    for load_type in unsupported_types:
        model.log.warning('case=%s loadtype=%r not supported' % (loadcase_id, load_type))

    #forces, moments = sum_forces_moments(self, p0, loadcase_id,
    #include_grav=include_grav, xyz_cid0=xyz_cid0)
    if cid == 0:
        return F, M
    cid0 = 0
    F2, M2 = transform_load(F, M, cid0, cid, model)
    return F2, M2


def _pload1_total(model: BDF, loadcase_id: int, load: PLOAD1,
                  scale: float, xyz: dict[int, np.ndarray],
                  F: np.ndarray, M: np.ndarray,
                  xyz_ref: np.ndarray) -> None:
    """helper method for ``sum_forces_moments``; F and M are updated in place"""
    out = get_pload1_nodal_loads(model, load, scale, xyz, loadcase_id=loadcase_id)
    if out is None:
        return
    nids, forces, moments = out
    for nid, force, moment in zip(nids, forces, moments):
        F += force
        M += np.cross(xyz[nid] - xyz_ref, force) + moment


def _pload1_elements(model: BDF, loadcase_id: int,
                     load: PLOAD1, scale: float, eids: list[int],
                     xyz: dict[int, np.ndarray], F: np.ndarray, M: np.ndarray,
                     xyz_ref: np.ndarray) -> None:
    """helper method for ``sum_forces_moments_elements``"""
    if load.Eid() not in eids:
        return
    _pload1_total(model, loadcase_id, load, scale, xyz, F, M, xyz_ref)


PLOAD1_BASIC_DIRECTIONS = {
    'FX': np.array([1., 0., 0.]), 'MX': np.array([1., 0., 0.]),
    'FY': np.array([0., 1., 0.]), 'MY': np.array([0., 1., 0.]),
    'FZ': np.array([0., 0., 1.]), 'MZ': np.array([0., 0., 1.]),
}


def get_pload1_nodal_loads(model: BDF, load: PLOAD1, scale: float,
                           xyz: Optional[dict[int, np.ndarray]]=None,
                           loadcase_id: int=0,
                           ) -> Optional[tuple[list[int], np.ndarray, np.ndarray]]:
    """
    Gets statically equivalent end-node loads for a PLOAD1 on a CBAR/CBEAM.

    Parameters
    ----------
    model : BDF
        the cross-referenced model
    load : PLOAD1
        the load
    scale : float
        the LOAD/LSEQ scale factor on the PLOAD1
    xyz : dict[nid] = (3, ) float ndarray; default=None
        the node locations in the basic frame; None -> GRID.get_position()
    loadcase_id : int; default=0
        used in warning messages

    Returns
    -------
    None
        the element type is not supported (CBEND); a warning is logged
    nids : [nid_a, nid_b]
        the end nodes (GA, GB)
    forces : (2, 3) float ndarray
        the forces at GA/GB in the basic frame
    moments : (2, 3) float ndarray
        the moments at GA/GB in the basic frame

    Notes
    -----
    Implements the NX QRG PLOAD1 remarks:
     - X2 == X1: concentrated load P1 at X1 (P2 unused)
     - X2 != X1: linear intensity P1 at X1 to P2 at X2, per unit length.
       A blank P2 on the card is 0.0 in Nastran.
     - LE/LEPR: X is a distance; FR/FRPR: X is a fraction of the length
     - LEPR/FRPR on a distributed FX..MZ load: the intensity is per
       projected length, so the total is scaled by sin(theta) =
       sqrt(1 - (ihat . d)^2), where theta is the angle between the
       element axis and the load direction (QRG: P1 (X2-X1) cos(alpha)).
       Projection is ignored for element (FXE..MZE) and concentrated loads.
     - element directions: x = GA->GB including offsets, y/z from v

    The load acts on the line between the offset ends (A + WA, B + WB).
    It is split to the ends with the lever rule (fraction s from end A):
    F_a = int(p (1 - s)), F_b = int(p s), so the total force and the moment
    about any point are exact.  This is not the consistent finite-element
    load vector (no fixed-end moments), so element forces/displacements
    from these loads are not exact; the resultant (OLOAD/SPC sum) is.

    TODO: CBEND is not supported.
    TODO: CBEAM loads act on the shear center line (QRG remark 14);
          the shear center offset is ignored.

    """
    elem = load.eid_ref
    if elem.type not in {'CBAR', 'CBEAM'}:
        if elem.type == 'CBEND':
            model.log.warning(f'case={loadcase_id} etype={elem.type!r} '
                              f'loadtype={load.type!r} not supported')
            return None
        raise RuntimeError(f'element.type={elem.type!r} is not a CBAR, CBEAM, or CBEND')

    nid_a, nid_b = elem.node_ids
    if xyz is None:
        xyz_a = elem.nodes_ref[0].get_position()
        xyz_b = elem.nodes_ref[1].get_position()
    else:
        xyz_a = xyz[nid_a]
        xyz_b = xyz[nid_b]

    # v, wa, wb are in the basic frame (OFFT respected)
    is_failed, (v, unused_ihat, unused_jhat, unused_khat, wa, wb) = elem.get_axes(model)
    if is_failed:
        raise RuntimeError(f'cannot get the axes for PLOAD1 on:\n{elem}')
    wa = np.asarray(wa, dtype='float64')
    wb = np.asarray(wb, dtype='float64')
    end_a = xyz_a + wa
    end_b = xyz_b + wb
    bar_vector = end_b - end_a
    length = np.linalg.norm(bar_vector)
    if length == 0.0:
        raise FloatingPointError(f'Length=0.0; nid1={nid_a} nid2={nid_b}\n{elem}')
    ihat = bar_vector / length

    load_type = load.Type
    if load_type in PLOAD1_BASIC_DIRECTIONS:
        direction = PLOAD1_BASIC_DIRECTIONS[load_type]
    else:
        khat = np.cross(ihat, v)
        khat /= np.linalg.norm(khat)
        jhat = np.cross(khat, ihat)
        axis = load_type[1]
        if load_type not in {'FXE', 'FYE', 'FZE', 'MXE', 'MYE', 'MZE'}:
            raise NotImplementedError(
                f'PLOAD1: Type={load_type!r} is not supported.\n'
                'Use [FX, FXE, FY, FYE, FZ, FZE, MX, MXE, MY, MYE, MZ, MZE]')
        direction = {'X': ihat, 'Y': jhat, 'Z': khat}[axis]

    load_scale = load.scale
    if load_scale in {'FR', 'FRPR'}:
        x1 = load.x1
        x2 = load.x2
    elif load_scale in {'LE', 'LEPR'}:
        x1 = load.x1 / length
        x2 = load.x2 / length
    else:
        raise NotImplementedError(f'PLOAD1: scale={load_scale!r} is not supported.  '
                                  'Use "FR", "LE", "FRPR", "LEPR".')
    if x1 > x2:
        raise ValueError(f'PLOAD1: x1={load.x1} > x2={load.x2}\n{load}')

    p1 = load.p1 * scale
    p2 = load.p2 * scale
    if x1 == x2:
        # concentrated load at x1 (p2 is unused)
        total = p1
        total_b = p1 * x1
    else:
        # linear intensity over [x1, x2]; s is the fraction from end A
        #   total   = L * int(p ds)   = L h (p1 + p2) / 2
        #   total_b = L * int(p s ds) = L h (p1 (2 x1 + x2) + p2 (x1 + 2 x2)) / 6
        dx = x2 - x1
        length_eff = length
        if load_scale in {'LEPR', 'FRPR'} and load_type in PLOAD1_BASIC_DIRECTIONS:
            cos_theta = ihat @ direction
            length_eff *= np.sqrt(max(0.0, 1.0 - cos_theta ** 2))
        total = length_eff * dx * (p1 + p2) / 2.
        total_b = length_eff * dx * (p1 * (2 * x1 + x2) + p2 * (x1 + 2 * x2)) / 6.
    total_a = total - total_b

    forces = np.zeros((2, 3), dtype='float64')
    moments = np.zeros((2, 3), dtype='float64')
    if load_type[0] == 'F':
        forces[0, :] = total_a * direction
        forces[1, :] = total_b * direction
        # move the force from the offset end to the grid
        moments[0, :] = np.cross(wa, forces[0, :])
        moments[1, :] = np.cross(wb, forces[1, :])
    else:
        moments[0, :] = total_a * direction
        moments[1, :] = total_b * direction
    return [nid_a, nid_b], forces, moments


def sum_forces_moments_elements(model: BDF,
                                p0: int | np.ndarray,
                                loadcase_id: int,
                                eids: Optional[list[int]],
                                nids: Optional[list[int]],
                                cid: int=0,
                                include_grav: bool=False,
                                xyz_cid0: Optional[dict[int, NDArray3float]]=None,
                                include_rforce: bool=False,
                                ) -> tuple[NDArray3float, NDArray3float]:
    """
    Sum the forces/moments based on a list of nodes and elements.

    Parameters
    ----------
    model : BDF()
        a BDF object
    eids : list[int]
        the list of elements to include (e.g. the loads due to a PLOAD4)
    nids : list[int]
        the list of nodes to include (e.g. the loads due to a FORCE card)
    p0 : int; (3,) ndarray
       the point to sum moments about
       type = int
           sum moments about the specified grid point
       type = (3, ) ndarray/list (e.g. [10., 20., 30]):
           the x, y, z location in the global frame
    loadcase_id : int
        the LOAD=ID to analyze
    include_grav : bool; default=False
        includes GRAV loads; off by default because it lumps the model mass
        to the grids, which is slow on large models
    xyz_cid0 : None / dict[int] = (3, ) ndarray
        the nodes in the global coordinate system
    include_rforce : bool; default=False
        includes RFORCE loads (same cost as include_grav).  GRAV and RFORCE
        use the lumped grid mass (see ``get_grid_mass_blocks``), matching
        Nastran's OLOAD, including PARAM,WTMASS and CONM2 offsets/inertia.

    Returns
    -------
    forces : NUMPY.NDARRAY shape=(3,)
        the forces
    moments : NUMPY.NDARRAY shape=(3,)
        the moments

    Nodal Types  : FORCE, FORCE1, FORCE2,
                   MOMENT, MOMENT1, MOMENT2,
                   PLOAD
    Element Types: PLOAD1, PLOAD2, PLOAD4, GRAV, RFORCE

    If you have a CQUAD4 (eid=3) with a PLOAD4 (sid=3) and a FORCE
    card (nid=5) acting on it, you can include the PLOAD4, but
    not the FORCE card by using:

    For just pressure:

    .. code-block:: python

       eids = [3]
       nids = []

    For just force:

    .. code-block:: python

       eids = []
       nids = [5]

    or both:

    .. code-block:: python

       eids = [3]
       nids = [5]

    .. note:: If you split the model into sections and sum the loads
              on each section, you may not get the same result as
              if you summed the loads on the total model.  This is
              due to the fact that nodal loads on the boundary are
              double/triple/etc. counted depending on how many breaks
              you have.

    .. todo:: not done...

    """
    if not isinstance(loadcase_id, integer_types):
        raise RuntimeError('loadcase_id must be an integer; loadcase_id=%r' % loadcase_id)
    xyz_ref = _get_load_summation_point(model, p0, cid=0)

    if eids is None:
        eids = list(model.element_ids)
    if nids is None:
        nids = list(model.node_ids)

    #for (key, load_case) in model.loads.items():
        #if key != loadcase_id:
            #continue

    loads, scale_factors, unused_is_grav = model.get_reduced_loads(
        loadcase_id, skip_scale_factor0=True)

    F = np.array([0., 0., 0.])
    M = np.array([0., 0., 0.])
    xyz = get_xyz_cid0_dict(model, xyz_cid0)

    unsupported_types = set()
    shell_elements = {
        'CTRIA3', 'CQUAD4', 'CTRIAR', 'CQUADR',
        'CTRIA6', 'CQUAD8', 'CQUAD', 'CSHEAR'}
    skip_loads = {'QVOL'}
    mass_blocks = None
    xyz_grid = None
    for load, scale in zip(loads, scale_factors):
        #if load.type not in ['FORCE1']:
            #continue
        #print(load.type)
        loadtype = load.type
        if loadtype == 'FORCE':
            if load.node_id not in nids:
                continue
            if load.Cid() != 0:
                cp_ref = load.cid_ref
                #from pyNastran.bdf.bdf import CORD2R
                #cp = CORD2R()
                f = load.mag * cp_ref.transform_vector_to_global(load.xyz) * scale
            else:
                f = load.mag * load.xyz * scale

            node = model.Node(load.node_id)
            r = xyz[node.nid] - xyz_ref
            m = np.cross(r, f)
            F += f
            M += m

        elif load.type == 'FORCE1':
            not_found_nid = False
            for nid in load.node_ids:
                if nid not in nids:
                    not_found_nid = True
                    break
            if not_found_nid:
                continue

            f = load.mag * load.xyz * scale
            node = model.Node(load.node_id)
            r = xyz[node.nid] - xyz_ref
            m = np.cross(r, f)
            F += f
            M += m
        elif load.type == 'FORCE2':
            not_found_nid = False
            for nid in load.node_ids:
                if nid not in nids:
                    not_found_nid = True
                    break
            if not_found_nid:
                continue

            f = load.mag * load.xyz * scale
            node = model.Node(load.node_id)
            r = xyz[node.nid] - xyz_ref
            m = np.cross(r, f)
            F += f
            M += m
        elif load.type == 'MOMENT':
            not_found_nid = False
            for nid in load.node_ids:
                if nid not in nids:
                    not_found_nid = True
                    break
            if not_found_nid:
                continue

            if load.Cid() != 0:
                cp_ref = load.cid_ref
                m = cp_ref.transform_vector_to_global(load.xyz)
            else:
                m = load.xyz
            M += load.mag * m * scale
        elif load.type == 'MOMENT1':
            not_found_nid = False
            for nid in load.node_ids:
                if nid not in nids:
                    not_found_nid = True
                    break
            if not_found_nid:
                continue
            m = load.mag * load.xyz * scale
            M += m
        elif loadtype == 'MOMENT2':
            not_found_nid = False
            for nid in load.node_ids:
                if nid not in nids:
                    not_found_nid = True
                    break
            if not_found_nid:
                continue
            m = load.mag * load.xyz * scale
            M += m

        elif loadtype == 'PLOAD':
            nodes = load.node_ids
            nnodes = len(nodes)
            nodesi = 0
            if nnodes == 3:
                n1, n2, n3 = xyz[nodes[0]], xyz[nodes[1]], xyz[nodes[2]]
                axb = np.cross(n1 - n2, n1 - n3)
                centroid = (n1 + n2 + n3) / 3.

            elif nnodes == 4:
                n1, n2, n3, n4 = xyz[nodes[0]], xyz[nodes[1]], xyz[nodes[2]], xyz[nodes[3]]
                axb = np.cross(n1 - n3, n2 - n4)
                centroid = (n1 + n2 + n3 + n4) / 4.
                if nodes[3] in nids:
                    nodesi += 1
            else:
                raise RuntimeError('invalid number of nodes on PLOAD card; '
                                   'nodes=%s' % str(nodes))
            if nodes[0] in nids:
                nodesi += 1
            if nodes[1] in nids:
                nodesi += 1
            if nodes[2] in nids:
                nodesi += 1

            area, normal = _get_area_normal(axb, nodes, xyz)
            r = centroid - xyz_ref
            f = load.pressure * area * normal * scale
            m = np.cross(r, f)

            node_scale = nodesi / float(nnodes)
            F += f * node_scale
            M += m * node_scale

        elif loadtype == 'PLOAD1':
            _pload1_elements(model, loadcase_id, load, scale, eids, xyz, F, M, xyz_ref)

        elif loadtype == 'PLOAD2':
            pressure = load.pressure * scale
            for eid in load.element_ids:
                if eid not in eids:
                    continue
                elem = model.elements[eid]
                if elem.type in shell_elements:
                    normal = elem.Normal()
                    area = elem.Area()
                    f = pressure * normal * area
                    r = elem.Centroid() - xyz_ref
                    m = np.cross(r, f)
                    F += f
                    M += m
                else:
                    #model.log.warning('case=%s etype=%r loadtype=%r not supported' % (
                        #loadcase_id, elem.type, loadtype))
                    raise NotImplementedError('case=%s etype=%r loadtype=%r not supported' % (
                        loadcase_id, elem.type, loadtype))
        elif loadtype == 'PLOAD4':
            _pload4_elements(loadcase_id, load, scale, eids, xyz, F, M, xyz_ref)

        elif loadtype in {'GRAV', 'RFORCE'}:
            if (loadtype == 'GRAV' and not include_grav) or (
                    loadtype == 'RFORCE' and not include_rforce):
                continue
            if mass_blocks is None:  # lump the selected mass once (slow)
                unused_nids, xyz_grid, mass_blocks = get_grid_mass_blocks(
                    model, xyz, eids=set(eids))
            f, m = _mass_load_total(load, scale, xyz, xyz_grid, mass_blocks, xyz_ref)
            F += f
            M += m
        elif loadtype in skip_loads:
            continue
        else:
            # we collect them so we only get one print
            unsupported_types.add(loadtype)

    for loadtype in unsupported_types:
        model.log.warning('case=%s loadtype=%r not supported' % (loadcase_id, loadtype))
    #model.log.info("case=%s F=%s M=%s\n" % (loadcase_id, F, M))

    if cid == 0:
        return F, M
    cid0 = 0
    F2, M2 = transform_load(F, M, cid0, cid, model)
    return F2, M2


def _pload4_total(loadcase_id: int, load: PLOAD4, scale: float,
                  xyz: dict[int, np.ndarray],
                  F: np.ndarray, M: np.ndarray,
                  xyz_ref: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """helper method for ``sum_forces_moments``"""
    assert load.line_load_dir == 'NORM', f'line_load_dir = {load.line_load_dir!r}'
    for elem in load.eids_ref:
        fi, mi = _pload4_helper(loadcase_id, load, scale, elem, xyz, xyz_ref)
        F += fi
        M += mi
    return F, M


def _pload4_elements(loadcase_id: int, load: PLOAD4,
                     scale: float, eids: list[int],
                     xyz: dict[int, np.ndarray],
                     F: np.ndarray, M: np.ndarray,
                     xyz_ref: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """helper method for ``sum_forces_moments_elements``"""
    assert load.line_load_dir == 'NORM', f'line_load_dir = {load.line_load_dir!r}'
    for elem in load.eids_ref:
        eid = elem.eid
        if eid not in eids:
            continue
        fi, mi = _pload4_helper(loadcase_id, load, scale, elem, xyz, xyz_ref)
        F += fi
        M += mi
    return F, M


def _get_pload4_area_centroid_normal_nface(
        loadcase_id: int, load: PLOAD4, elem: CTRIA3 | CQUAD4,
        xyz: dict[int, np.ndarray]) -> tuple[
                list[int], float,
                np.ndarray, np.ndarray, int]:
    """
    Gets the nodes, area, face_centroid, normal, and nface.

    ``nodes`` are the element's node ids for shells and the loaded face's
    corner node ids for solids.
    """
    etype = elem.type
    if etype in ['CTRIA3', 'CTRIA6', 'CTRIAR',]:
        # triangles
        nodes = elem.node_ids
        n1, n2, n3 = xyz[nodes[0]], xyz[nodes[1]], xyz[nodes[2]]
        axb = np.cross(n1 - n2, n1 - n3)
        area, normal = _get_area_normal(axb, nodes, xyz)
        face_centroid = (n1 + n2 + n3) / 3.
        nface = 3
    elif etype in ['CQUAD4', 'CQUAD8', 'CQUAD', 'CQUADR', 'CSHEAR']:
        # quads
        nodes = elem.node_ids
        n1, n2, n3, n4 = xyz[nodes[0]], xyz[nodes[1]], xyz[nodes[2]], xyz[nodes[3]]
        axb = np.cross(n1 - n3, n2 - n4)
        area, normal = _get_area_normal(axb, nodes, xyz)
        face_centroid = (n1 + n2 + n3 + n4) / 4.
        nface = 4

    elif etype == 'CTETRA':
        face_acn = elem.get_face_area_centroid_normal(load.g1_ref.nid, load.g34_ref.nid)
        face, area, face_centroid, normal = face_acn
        nodes = [elem.node_ids[i] for i in face]
        nface = 3

    elif etype == 'CHEXA':
        face_acn = elem.get_face_area_centroid_normal(load.g34_ref.nid, load.g1_ref.nid)
        # TODO: backwards?
        #face_acn = elem.get_face_area_centroid_normal(load.g1_ref.nid, load.g34_ref.nid)
        face, area, face_centroid, normal = face_acn
        nodes = [elem.node_ids[i] for i in face]
        nface = 4

    elif etype == 'CPENTA':
        g1 = load.g1_ref.nid
        if load.g34 is None:
            face_acn = elem.get_face_area_centroid_normal(g1)
            nface = 3
        else:
            face_acn = elem.get_face_area_centroid_normal(g1, load.g34_ref.nid)
            nface = 4
        face, area, face_centroid, normal = face_acn
        nodes = [elem.node_ids[i] for i in face]
    elif etype == 'CPYRAM':
        #C:\Program Files\Siemens\NX 12.0\NXNASTRAN\nxn12\nast\demo\sslv09c.dat
        g1 = load.g1_ref.nid
        g3 = load.g34_ref.nid
        nids = elem.node_ids[:5]
        in1 = nids.index(g1)
        in3 = nids.index(g3)
        in13 = [in1, in3]
        in13.sort()
        in13 = tuple(in13)

        xyzs = elem.get_node_positions()[:5]
        if in13 in [(0, 2), (1, 3)]:
            # G1 Identification number of a grid point connected to a corner of
            # the face. Required data for solid elements only.
            # (Integer > 0 or blank)

            # G3 For CHEXA, CPYRAM, or CPENTA quadrilateral faces, G3 is
            # the identification number of a grid point connected to a corner
            # diagonally opposite to G1. Required for quadrilateral faces of
            # CHEXA, CPYRAM and CPENTA elements only.
            p1, p2, p3, p4, unused_p5 = xyzs
            v31 = p3 - p1
            v42 = p4 - p2
            normal = np.cross(v31, v42)
            face_centroid = (p1 + p2 + p3 + p4) / 4.
            nodes = nids[:4]
            nface = 4
        elif in13 in [(0, 1), (1, 2), (2, 3), (0, 3)]:
            # For CPYRAM element triangle faces, G1 and G3 are adjacent
            # corner nodes on the quadrilateral face, and the load is applied
            # on the triangular face which includes those grids.
            #
            #    2
            #  /   \
            # 1-----3
            #
            # Walk the base edge in element order (i -> i+1, with 3 -> 0)
            # so the normal points into the element on all 4 side faces.
            # Sorting the pair is wrong for the 1-4 face: (0, 3) runs
            # against the base order and flips the normal outward.
            ia = in13[1] if in13 == (0, 3) else in13[0]
            ib = in13[0] if in13 == (0, 3) else in13[1]
            p1 = xyzs[ia]
            p3 = xyzs[ib]
            p2 = xyzs[4]  # top node
            v21 = p2 - p1  # towards the top
            v31 = p3 - p1  # towards the base
            normal = np.cross(v21, v31)
            face_centroid = (p1 + p2 + p3) / 3.
            nodes = [nids[ia], nids[4], nids[ib]]
            nface = 3
        else:
            msg = (
                'Invalid CPYRAM faces nodes.  Pick either:\n'
                ' - two opposite nodes on the quad face for pressure on the bottom face\n'
                ' - two adjacent nodes on the quad face for pressure on the side faces\n\n'
                'Do not pick a bottom and the top node for:\n%s' % str(load))
            raise RuntimeError(msg)
        ni = np.linalg.norm(normal)
        normal /= ni
        area = 0.5 * ni

        # centroid of face
        #print('nface=%s ni=%s normal=%s area=%s face_centroid=%s' % (
            #nface, ni, normal, area, face_centroid))
    else:
        eid = elem.eid
        msg = 'PLOAD4: case=%s eid=%s etype=%r loadtype=%r not supported\n%s%s' % (
            loadcase_id, eid, etype, load.type, str(load), str(elem))
        raise NotImplementedError(msg)
    return nodes, area, face_centroid, normal, nface


def _pload4_helper(loadcase_id: int, load: PLOAD4, scale: float,
                   elem: CTRIA3 | CQUAD4,
                   xyz: dict[int, np.ndarray],
                   xyz_ref: np.ndarray,
                   ) -> tuple[np.ndarray, np.ndarray]:
    """gets the contribution for a single PLOAD4 element"""
    #eid = elem.eid
    nodes, area, face_centroid, normal, nface = _get_pload4_area_centroid_normal_nface(
        loadcase_id, load, elem, xyz)

    pressures = load.pressures[:nface]
    assert len(pressures) == nface
    cid = load.Cid()
    if load.surf_or_line == 'SURF':
        load_dir = update_pload4_vector(load, normal, cid)
        if elem.type in SOLID_TYPES:
            # TODO: map P1-P4 to the solid face corners (P1 at G1); the
            #       corner order isn't verified against NX, so a
            #       non-uniform solid face uses the mean pressure
            pressure = _mean_pressure_on_pload4(pressures, load, elem)
            face_pressures = np.full(nface, pressure)
        else:
            # shells: P1-P4 are at G1-G4 (verified on NX:
            # models/unit/pload4/cquad4.bdf, ctria3.bdf)
            face_pressures = np.asarray(pressures, dtype='float64')
        xyz_face = np.array([xyz[nid] for nid in nodes[:nface]])
        p_da, p_r_da = _integrate_face_pressure(xyz_face, face_pressures)
        fi = p_da * load_dir * scale
        #load.cid_ref.transform_to_global()
        mi = np.cross(p_r_da - p_da * xyz_ref, load_dir) * scale

    elif load.surf_or_line == 'LINE':
        load_dir = update_pload4_vector(load, normal, cid)
        fi, mi = _pload4_helper_line(load, load_dir, elem, scale, pressures, nodes, xyz, xyz_ref)
    else:  # pragma: no cover
        msg = 'surf_or_line=%r on PLOAD4 is not supported\n%s' % (
            load.surf_or_line, str(load))
        raise NotImplementedError(msg)
    return fi, mi


def _integrate_face_pressure(xyz_face: np.ndarray,
                             pressures: np.ndarray) -> tuple[float, np.ndarray]:
    """
    Integrates a corner-interpolated pressure over a tri/quad face.

    Parameters
    ----------
    xyz_face : (3, 3) or (4, 3) np.ndarray
        the corner positions in face order
    pressures : (3,) or (4,) np.ndarray
        the corner pressures (linear on a tri, bilinear on a quad)

    Returns
    -------
    p_da : float
        int(p dA)
    p_r_da : (3,) np.ndarray
        int(p * r dA); the moment about xyz_ref of a load in the constant
        direction ``load_dir`` is (p_r_da - p_da * xyz_ref) x load_dir

    Notes
    -----
    Exact for a flat face: a tri uses int(Ni Nj dA) = A (1 + delta_ij) / 12;
    a quad uses 2x2 Gauss, which is exact because p, r and |J| are at most
    bilinear. The force acts at the center of pressure, not the vertex
    average (they differ for a non-parallelogram quad and for non-uniform
    pressure). Midside nodes (CTRIA6, CQUAD8, CHEXA20, ...) are ignored,
    so curved faces are treated as flat/bilinear.
    """
    nface = len(pressures)
    if nface == 3:
        p1, p2, p3 = xyz_face
        area = 0.5 * np.linalg.norm(np.cross(p2 - p1, p3 - p1))
        p_da = area * pressures.sum() / 3.
        p_r_da = area / 12. * (pressures.sum() * xyz_face.sum(axis=0) + pressures @ xyz_face)
        return p_da, p_r_da

    assert nface == 4, nface
    gauss = 1. / np.sqrt(3.)
    p_da = 0.
    p_r_da = np.zeros(3)
    for xi in (-gauss, gauss):
        for eta in (-gauss, gauss):
            shape = 0.25 * np.array([
                (1 - xi) * (1 - eta), (1 + xi) * (1 - eta),
                (1 + xi) * (1 + eta), (1 - xi) * (1 + eta)])
            dshape_dxi = 0.25 * np.array([-(1 - eta), (1 - eta), (1 + eta), -(1 + eta)])
            dshape_deta = 0.25 * np.array([-(1 - xi), -(1 + xi), (1 + xi), (1 - xi)])
            jacobian = np.linalg.norm(np.cross(dshape_dxi @ xyz_face, dshape_deta @ xyz_face))
            p_dai = (shape @ pressures) * jacobian  # unit Gauss weights
            p_da += p_dai
            p_r_da += p_dai * (shape @ xyz_face)
    return p_da, p_r_da


def _get_area_normal(axb: np.ndarray,
                     nodes: list[int],
                     xyz: dict[int, np.ndarray]) -> tuple[float, float]:
    """gets the area/normal vector"""
    nunit = np.linalg.norm(axb)
    area = 0.5 * nunit
    try:
        normal = axb / nunit
    except FloatingPointError:
        msg = ''
        for i, nid in enumerate(nodes):
            msg += 'nid%i=%i node=%s\n' % (i+1, nid, xyz[nodes[i]])
        msg += 'a x b = %s\n' % axb
        msg += 'nunit = %s\n' % nunit
        raise FloatingPointError(msg)
    return area, normal


def _mean_pressure_on_pload4(pressures: list[float],
                             load: PLOAD4,
                             unused_elem: CTRIA3 | CQUAD4) -> float:
    """gets the mean pressure"""
    if min(pressures) != max(pressures):
        pressure = np.mean(pressures)
        #msg = ('%s%s\npressure.min=%s != pressure.max=%s using average of %%s; '
               #'load=%s eid=%%s'  % (str(load), str(elem), min(pressures),
                                     #max(pressures), load.sid))
        #print(msg % (pressure, eid))
    else:
        pressure = load.pressures[0]
    return pressure


def _get_load_summation_point(model: BDF, p0: np.ndarray,
                              cid: int=0) -> np.ndarray:
    """
    helper method

    Parameters
    ----------
    model : BDF()
        a BDF object
    p0 : NUMPY.NDARRAY shape=(3,) or integer (node ID)
        the reference point

    """
    if isinstance(p0, integer_types):
        if cid == 0:
            p = model.nodes[p0].get_position()
        else:
            p = model.nodes[p0].get_position_wrt(model, cid)
    else:
        p = np.array(p0)
    return p


def _pload4_helper_line(load: PLOAD4, load_dir: np.ndarray,
                        elem: CQUAD4 | CTRIA3, scale: float,
                        pressures: list[float], nodes: list[int],
                        xyz: dict[int, np.ndarray],
                        xyz_ref: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    # this is pressure per unit length?
    # edge_length * thickness I assume?
    fi = np.zeros(3)
    mi = np.zeros(3)
    edges = []
    if len(pressures) == 4:
        p1, p2, p3, p4 = pressures
        if p1 or p2:
            edges.append((0, 1))
        if p2 or p3:
            edges.append((1, 2))
        if p3 or p4:
            edges.append((2, 3))
        if p4 or p1:
            edges.append((3, 1))
    elif len(pressures) == 3:
        p1, p2, p3 = pressures
        if p1 or p2:
            edges.append((0, 1))
        if p2 or p3:
            edges.append((1, 2))
        if p3 or p1:
            edges.append((2, 1))
    else:  # pragma: no cover
        raise NotImplementedError(pressures)

    thickness = elem.Thickness()
    for edge in edges:
        inode1, inode2 = edge
        ixyz1 = nodes[inode1]
        ixyz2 = nodes[inode2]
        xyz1 = xyz[ixyz1]
        xyz2 = xyz[ixyz2]
        p1 = pressures[inode1]
        p2 = pressures[inode2]
        area_edge = thickness * np.linalg.norm(xyz2 - xyz1)

        # TODO: fails on case where p1 and p2 are nan

        #The SORL field is ignored by all elements except QUADR and TRIAR. For QUADR or TRIAR
        #only, if SORL=LINE, the consistent edge loads are defined by the PLOAD4 entry. P1, P2, P3 and
        #P4 are load per unit length at the corner of the element.
        #If all four Ps are given, then the line loads along all four edges of the element are defined.
        #If any P is blank, then the line loads for only two edges are defined.
        #For example, if P1 is blank, the line loads of the two edges connecting to G1 are zero.
        #If two Ps are given, then the line load of the edge connecting to the two grid points is defined.
        #If only one P is given, the second P value default to the first P value. For example, P1 denotes
        #that the line load along edge G1 and G2 has the constant value of P1.

        #The direction of the line load (SORL=LINE) is defined by either (CID, N1, N2, N3) or LDIR.
        #Fatal error will be issued if both methods are given. TANG denotes that the line load is in
        #tangential direction of the edge, pointing from G1 to G2 if the edge is connecting G1 and G2.
        #NORM denotes that the line load is in the mean plan, normal to the edge, and pointing outward
        #from the element. X, Y, or Z denotes the line load is in the X, Y, or Z direction of the element
        #coordinate system.
        if isnan(p1):
            p1 = p2
        if isnan(p2):
            p2 = p1
        assert abs(p1) >= 0.0, f'pressures={pressures}\n{str(load)}{str(elem)}'
        assert abs(p2) >= 0.0, f'pressures={pressures}\n{str(load)}{str(elem)}'

        centroid1 = (xyz2 + xyz1) / 2.
        if p1 > p2:
            dp = p1 - p2
            pnominal = p2
            centroid2 = (2*xyz1 + xyz2) / 3.
        else:
            dp = p2 - p1
            centroid2 = (2*xyz2 + xyz1) / 3.
            pnominal = p1

        r1 = centroid1 - xyz_ref
        r2 = centroid2 - xyz_ref
        f1 = pnominal * area_edge * load_dir * scale
        f2 = dp * area_edge * load_dir * scale
        m1 = np.cross(r1, f1)
        m2 = np.cross(r2, f2)
        fi += f1 + f2
        mi += m1 + m2
        #assert abs(dp) >= 0.0, dp
        #assert f1.max() >= 0.0, f1
        #assert f2.max() >= 0.0, f2
        #assert m1.max() >= 0.0, m1
        #assert m2.max() >= 0.0, m2

    #assert fi.max() >= 0, fi
    #assert mi.max() >= 0, mi
    return fi, mi


def get_static_force_vector_from_subcase_id(model: BDF,
                                            subcase_id: int) -> np.ndarray:
    """
    solves for F in:
      [K]{x} = {F}

    """
    load_id, ndof_per_grid, ndof = _get_loadid_ndof(model, subcase_id)
    if load_id in model.load_combinations:
        loads = model.load_combinations[load_id]
        for load in loads:
            scale = load.scale
            F = np.zeros([ndof], dtype='float64')
            for load_id, loads_ref, scalei in zip(load.load_ids, load.load_ids_ref, load.scale_factors):
                Fi = _Fg_vector_from_loads(
                    model, loads_ref, ndof_per_grid, ndof)
                F += Fi * (scale * scalei)
            # print(load.get_stats())
    else:
        loads = model.loads[load_id]
        F = _Fg_vector_from_loads(model, loads, ndof_per_grid, ndof)
    return F


def get_ndof(model: BDF, subcase: Subcase) -> tuple[int, int, int]:
    """gets the size of the DOFs"""
    ndof_per_grid = 6
    if 'HEAT' in subcase:
        ndof_per_grid = 1
    ngrid = model.card_count['GRID'] if 'GRID' in model.card_count else 0
    nspoint = len(model.spoints)  # if 'SPOINT' in model.card_count else 0
    nepoint = len(model.epoints)  # if 'EPOINT' in model.card_count else 0
    ndof = ngrid * ndof_per_grid + nspoint + nepoint
    #print(f'ngrid={ngrid} nspoint={nspoint}')
    assert ndof > 0, model.card_count
    return ngrid, ndof_per_grid, ndof


def _get_loadid_ndof(model: BDF, subcase_id: int) -> tuple[int, int, int]:
    """helper method for ``get_static_force_vector_from_subcase_id``"""
    subcase = model.subcases[subcase_id]
    load_id = None
    if 'LOAD' in subcase:
        load_id, unused_options = subcase['LOAD']
    unused_ngrid, ndof_per_grid, ndof = get_ndof(model, subcase)
    return load_id, ndof_per_grid, ndof


def _get_dof_map(model: BDF) -> dict[tuple[int, int], int]:
    """helper method for ``get_static_force_vector_from_subcase_id``"""
    i = 0
    dof_map = {}
    spoints = []
    ps = []
    for nid, node_ref in model.nodes.items():
        if node_ref.type == 'GRID':
            for dof in range(1, 7):
                nid_dof = (nid, dof)
                # print(f'adding GRID {nid_dof}')
                dof_map[nid_dof] = i
                i += 1
            for psi in node_ref.ps:
                nid_dof = (nid, int(psi))
                # print(f'adding GRID {nid_dof}')
                j = dof_map[nid_dof]
                ps.append(j)
        elif node_ref.type == 'SPOINT':
            # print(f'adding SPOINT {node_ref}')
            spoints.append(node_ref)
            #dof_map[(nid, 0)] = i
            #i += 1
        else:
            raise NotImplementedError(node_ref)
    # we want the GRID points to be first
    assert len(spoints) == 0, spoints

    for nid in sorted(model.spoints.keys()):
        key = (nid, 0)
        if key not in dof_map:
            dof_map[key] = i
            i += 1
    assert len(dof_map) > 0
    return dof_map, ps


def _Fg_vector_from_loads(model: BDF, loads: list[FgLoad],
                          ndof_per_grid: int, ndof: int,
                          fdtype: str='float64'):
    """
    helper method for ``get_static_force_vector_from_subcase_id``
    requires cross-referencing
    """
    dof_map, unused_ps = _get_dof_map(model)
    Fg = np.zeros([ndof], dtype=fdtype)
    skipped_load_types = set([])
    not_static_loads = []
    show_force_warning = True
    log = model.log
    for load in loads:
        loadtype = load.type
        # print(load)
        if load.type in ['FORCE', 'MOMENT']:
            offset = 1 if load.type[0] == 'F' else 4
            show_force_warning = _add_force(Fg, dof_map, model, load, offset, ndof_per_grid,
                                            cid=load.cid, show_warning=show_force_warning)
        elif load.type in ['FORCE1', 'MOMENT1',
                           'FORCE2', 'MOMENT2']:
            offset = 1 if load.type[0] == 'F' else 4
            show_force_warning = _add_force(Fg, dof_map, model, load, offset, ndof_per_grid,
                                            cid=0, show_warning=show_force_warning)

        elif loadtype == 'SLOAD':
            for nid, mag in zip(load.nodes, load.mags):
                try:
                    irow = dof_map[(nid, 0)]
                except KeyError as error:
                    msg = (
                        f'SLOAD Error (must reference an SPOINT):\n{str(load)}'
                        f'SPOINTs: {model.spoints}\n'
                        f'dof_map: {dof_map}\n')
                    raise RuntimeError(msg) from error
                Fg[irow] += mag
        elif loadtype in not_static_loads:
            continue
        elif loadtype == 'PLOAD':
            _add_pload(Fg, dof_map, model, load)
        elif loadtype == 'PLOAD2':
            _add_pload2(Fg, dof_map, model, load)
        else:
            skipped_load_types.add(load.type)
    if skipped_load_types:
        skipped_load_types = list(skipped_load_types)
        skipped_load_types.sort()
        log.warning(f'skipping {skipped_load_types} in Fg')
    return Fg


def _force_to_local(cd_ref: Coord, vector: np.ndarray) -> np.ndarray:
    #if cd_ref.type[-1] in ['C', 'S']:
    return cd_ref.transform_vector_to_local(vector)
    #else:
        #print(cd_ref)
        #asdf


def _add_force(Fg: np.ndarray,
               dof_map: dict[tuple[int, int], int],
               model: BDF,
               load, offset: int, ndof_per_grid: int, cid: int=0,
               show_warning: bool=True):
    """adds the FORCE/MOMENT loads to Fg"""
    #cid = load.cid
    nid = load.node
    node_ref = load.node_ref
    ndofi = ndof_per_grid if node_ref.type == 'GRID' else 1
    assert ndofi == 6, f'GRID must have 6 DOF for structural analysis\n{node_ref}'

    if node_ref.cd == cid:
        fglobal = load.mag * load.xyz
    elif node_ref.cd != cid:
        fbasic = load.to_global()
        if show_warning:
            model.log.warning(f'differing cid & cd is not supported; cid={cid} cd={node_ref.cd}')
            show_warning = False
        cd_ref = node_ref.cd_ref
        Tbg = cd_ref.beta()
        fglobal = _force_to_local(cd_ref, fbasic)

        if 0:  # pragma: no cover
            if cd_ref.type[-1] in ['C', 'S']:
                ex = Tbg[0, :]
                ey = Tbg[1, :]
                #ez = Tbg[2, :]
                xyz_local = node_ref.get_position_wrt(model, node_ref.cd)
                if cd_ref.type[-1] == 'C':
                    theta = radians(xyz_local[1])
                    ct = cos(theta)
                    st = sin(theta)
                    T = np.array([
                        [ct, -st, 0.],
                        [st, ct, 0.],
                        [0., 0., 1.],
                    ])
                    Tbg = Tbg @ T
                else:
                    from pyNastran.bdf.cards.coordinate_systems import CORD2S
                    rho, thetad, phid = xyz_local
                    coord = CORD2S.add_ijk(-1, origin=cd_ref.origin, i=ex, j=ey, k=None, rid=0, comment='')
                    beta = coord.beta()
                    Tbg = Tbg @ beta
                    coord.transform_vector_to_local([rho, thetad, phid])
                    #theta = radians(xyz_local[1])
                    #phi = radians(xyz_local[2])
                    #ct = cos(theta)
                    #st = sin(theta)

                    #cp = cos(phi)
                    #sp = sin(phi)

                str(xyz_local)
            else:
                # rectangular
                pass
            Tgb = Tbg.T
            fglobal = Tgb @ fbasic
    else:
        raise NotImplementedError(f'node_ref.cd={node_ref.cd} cid={cid} load:\n{str(load)}')

    # TODO: how does this handle GRIDs vs. SPOINTs?
    #       GRIDs have a DOF 1-3
    #       SPOINTs have a DOF of 0
    for dof in range(3):
        irow = dof_map[(nid, dof+offset)]
        Fg[irow] += fglobal[dof]
    return show_warning


def _add_pload2(Fg: np.ndarray, dof_map: dict[int, int],
                model: BDF, load: PLOAD2) -> None:
    """adds the PLOAD2 loads to Fg"""
    #PLOAD2       150     1.5       1    THRU       7
    #print(load.get_stats())
    pressure = load.pressure
    for element in load.eids_ref:
        area = element.Area()
        normal = element.Normal()
        force_per_node = pressure * area / len(element.nodes)
        for nid, node_ref in zip(element.nodes, element.nodes_ref):
            if node_ref.cd == 0:
                force = force_per_node
            else:
                model.log.warning(f'PLOAD2 doesnt support CD frame\n{load}{node_ref}')
                continue
            fglobal = force * normal
            for dof in range(3):
                irow = dof_map[(nid, dof+1)]
                Fg[irow] += fglobal[dof]
            #model.log.warning('PLOAD2 havent been verified')


def _add_pload(Fg: np.ndarray,
               dof_map: dict[int, int],
               model: BDF, load: PLOAD) -> None:
    """adds the PLOAD loads to Fg"""
    scale = 1.0
    #print(load)
    #PLOAD        300     10.     302     303     403     402
    #PLOAD        300     10.     401     402     500
    #print(load.get_stats())
    nodes = load.node_ids
    nnodes = len(nodes)
    n1 = load.nodes_ref[0].get_position()
    n2 = load.nodes_ref[1].get_position()
    n3 = load.nodes_ref[2].get_position()
    if nnodes == 3:
        #n1, n2, n3 = xyz[nodes[0]], xyz[nodes[1]], xyz[nodes[2]]
        axb = np.cross(n1 - n2, n1 - n3)
        #centroid = (n1 + n2 + n3) / 3.
    elif nnodes == 4:
        n4 = load.nodes_ref[3].get_position()
        #n1, n2, n3, n4 = xyz[nodes[0]], xyz[nodes[1]], xyz[nodes[2]], xyz[nodes[3]]
        axb = np.cross(n1 - n3, n2 - n4)
        #centroid = (n1 + n2 + n3 + n4) / 4.
    else:
        msg = 'invalid number of nodes on PLOAD card; nodes=%s' % str(nodes)
        raise RuntimeError(msg)

    #area, normal = _get_area_normal(axb, nodes, xyz)
    nunit = np.linalg.norm(axb)
    area = 0.5 * nunit
    normal = axb / nunit

    #r = centroid - xyz_ref
    fglobal = load.pressure * area * normal * scale / nnodes

    for nid, node_ref in zip(load.nodes, load.nodes_ref):
        if node_ref.cd == 0:
            pass
        else:
            model.log.warning(f'PLOAD doesnt support CD frame\n{load}{node_ref}')
            continue
        for dof in range(3):
            irow = dof_map[(nid, dof+1)]
            Fg[irow] += fglobal[dof]
            #model.log.warning('PLOAD havent been verified')


def get_grid_mass_blocks(model: BDF,
                         xyz: dict[int, np.ndarray],
                         eids: Optional[set[int]] = None,
                         ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Builds the lumped (PARAM,COUPMASS,-1) 6x6 mass block at each grid.

    Element mass is split equally to the element's grids (translational
    only).  A CONM2 adds its full 6x6 block, including its offset and rotary
    inertia.  Blocks are in the basic frame and scaled by PARAM,WTMASS.

    Parameters
    ----------
    model : BDF
        the cross-referenced model
    xyz : dict[nid] = (3,) float ndarray
        grid locations in the basic frame
    eids : set[int]; default=None
        only include these element/mass ids (None = all)

    Returns
    -------
    nids : (ngrid,) int ndarray
        the grids with mass
    xyz_grid : (ngrid,3) float ndarray
        their locations in the basic frame
    mass_blocks : (ngrid,6,6) float ndarray
        their 6x6 mass blocks

    Notes
    -----
    - This matches how Nastran lumps mass for GRAV/RFORCE, which is not the
      same as putting each element's mass at its centroid: the force
      resultant agrees, but the moment of an angular acceleration depends on
      second moments (e.g., a rod lumped to its ends adds m L^2/4 about its
      center).
    - TODO: CONM1 and CMASS1-4 are skipped with a warning.
    - TODO: element offsets (CBAR/CBEAM WA/WB, shell ZOFFS) are ignored.

    """
    from pyNastran.bdf.mesh_utils.mass_properties import NO_MASS
    wtmass = model.wtmass
    blocks: dict[int, np.ndarray] = {}

    def block(nid: int) -> np.ndarray:
        if nid not in blocks:
            blocks[nid] = np.zeros((6, 6), dtype='float64')
        return blocks[nid]

    for eid, elem in model.elements.items():
        if eids is not None and eid not in eids:
            continue
        if elem.type in NO_MASS:
            continue
        try:
            mass = elem.Mass()
        except (AttributeError, NotImplementedError):
            # element types without a Mass() method carry no mass here
            continue
        if mass == 0.0:
            continue
        elem_nids = [nid for nid in elem.node_ids if nid is not None and nid in xyz]
        mass_node = wtmass * mass / len(elem_nids)
        for nid in elem_nids:
            mblock = block(nid)
            mblock[0, 0] += mass_node
            mblock[1, 1] += mass_node
            mblock[2, 2] += mass_node

    skipped = set()
    for eid, elem in model.masses.items():
        if eids is not None and eid not in eids:
            continue
        if elem.type != 'CONM2':
            skipped.add(elem.type)
            continue
        nid = elem.Nid()
        mass = wtmass * elem.Mass()
        offset = elem.Centroid() - xyz[nid]
        skew = skew_stack(offset[np.newaxis, :])[0]
        mblock = block(nid)
        mblock[:3, :3] += mass * np.eye(3)
        mblock[:3, 3:] += mass * skew.T
        mblock[3:, :3] += mass * skew
        # the tensor carries -I21, -I31, -I32 (QRG CONM2 remark 5)
        mblock[3:, 3:] += wtmass * elem.Inertia() + mass * (
            offset @ offset * np.eye(3) - np.outer(offset, offset))
    if skipped:
        model.log.warning(f'GRAV/RFORCE summation skips mass types {sorted(skipped)}')

    nids = np.array(sorted(blocks), dtype='int32')
    xyz_grid = np.array([xyz[nid] for nid in nids], dtype='float64').reshape(len(nids), 3)
    mass_blocks = np.array([blocks[nid] for nid in nids], dtype='float64').reshape(len(nids), 6, 6)
    return nids, xyz_grid, mass_blocks


def _mass_load_total(load: GRAV | RFORCE,
                     scale: float,
                     xyz: dict[int, np.ndarray],
                     xyz_grid: np.ndarray,
                     mass_blocks: np.ndarray,
                     xyz_ref: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """
    Sums a GRAV or RFORCE load about ``xyz_ref`` using lumped grid mass.

    See ``get_mass_load_grid`` for the per-grid load.
    """
    ngrid = len(xyz_grid)
    if ngrid == 0:
        return np.zeros(3), np.zeros(3)
    loads = get_mass_load_grid(load, scale, xyz, xyz_grid, mass_blocks)
    force = loads[:, :3].sum(axis=0)
    moment = loads[:, 3:].sum(axis=0) + np.cross(xyz_grid - xyz_ref, loads[:, :3]).sum(axis=0)
    return force, moment


def get_mass_load_grid(load: GRAV | RFORCE,
                       scale: float,
                       xyz: dict[int, np.ndarray],
                       xyz_grid: np.ndarray,
                       mass_blocks: np.ndarray) -> np.ndarray:
    """
    Gets the per-grid GRAV or RFORCE load using lumped grid mass.

    Parameters
    ----------
    load : GRAV | RFORCE
        the cross-referenced load
    scale : float
        the LOAD scale factor
    xyz : dict[nid] = (3,) float ndarray
        grid locations in the basic frame (for the RFORCE grid G)
    xyz_grid : (ngrid,3) float ndarray
        locations of the grids in ``mass_blocks``, basic frame
    mass_blocks : (ngrid,6,6) float ndarray
        basic-frame 6x6 mass blocks (see ``get_grid_mass_blocks``)

    Returns
    -------
    loads : (ngrid,6) float ndarray
        [Fx, Fy, Fz, Mx, My, Mz] at each grid, basic frame

    Notes
    -----
    GRAV (QRG GRAV remark 1): ``P = [M] D a`` with ``a = A * N``; CONM2
    offsets give ``m e x a`` grid moments.

    RFORCE (QRG RFORCE remarks 1-2)::

        omega = 2 pi A R,  alpha = 2 pi RACC R   (R is not normalized)
        F_i = -m_i omega x (omega x r_i)  +  rforce_alpha_operator @ alpha

    with ``r_i`` measured from grid G (G=0: the origin of the CID system).
    The LOAD scale multiplies the load vector, not omega (the centrifugal term
    is quadratic in omega; QRG RFORCE remarks 11 and 19).
    TODO: METHOD=1 CONM2 offset terms for the centrifugal (A) part.

    """
    ngrid = len(xyz_grid)
    loads = np.zeros((ngrid, 6), dtype='float64')
    if ngrid == 0:
        return loads
    if load.type == 'GRAV':
        accel = load.GravityVector()
        loads = mass_blocks[:, :, :3] @ accel
    else:
        assert load.type == 'RFORCE', load.type
        r123 = np.asarray(load.r123, dtype='float64')
        omega = 2 * np.pi * load.scale * r123
        alpha = 2 * np.pi * load.racc * r123
        cid_ref = load.cid_ref
        xyz_axis = np.zeros(3)
        if load.Cid() != 0:
            beta = cid_ref.beta()  # rows are the local axes in basic
            omega = beta.T @ omega
            alpha = beta.T @ alpha
            xyz_axis = cid_ref.origin
        if load.Nid() > 0:
            xyz_axis = xyz[load.Nid()]
        dxyz = xyz_grid - xyz_axis[np.newaxis, :]
        m_trans = np.diagonal(mass_blocks[:, :3, :3], axis1=1, axis2=2)
        loads[:, :3] = -m_trans * np.cross(omega[np.newaxis, :],
                                           np.cross(omega[np.newaxis, :], dxyz))
        loads += rforce_alpha_operator(mass_blocks, dxyz, load.method) @ alpha
    return loads * scale
