"""
Defines:
 - data_in_material_coord(bdf, op2, in_place=False)
 - data_in_coord(bdf, op2, coord='Material', in_place=False)

"""
from __future__ import annotations
import copy
from typing import TYPE_CHECKING

import numpy as np
from numpy.linalg import norm  # type: ignore

from pyNastran.utils.numpy_utils import integer_types
from pyNastran.op2.tools.result_transforms import (
    PLY, MATERIAL, ELEMENT,
    PLATE_NCORNER_BY_ELEMENT_TYPE, COMPOSITE_NCORNER_BY_ELEMENT_TYPE,
    ResultGeometry, normalize_transform_target, get_coord_axes,
    get_plate_element_axes_from_geometry, get_plate_material_axes,
    get_plate_axes_rotation, get_plate_transform,
    rotate_tensor_2d, transform_plate_force_data,
    get_solid_element_axes, get_solid_material_axes, transform_solid_stress_data,
)

if TYPE_CHECKING:  # pragma: no cover
    from cpylog import SimpleLogger
    from pyNastran.bdf.bdf import (BDF, CTRIA3, CTRIA6, CTRIAR,
                                   CQUAD4, CQUAD8, CQUADR)
    from pyNastran.op2.op2 import OP2
    from pyNastran.op2.tables.oes_stressStrain.real.oes_plates import RealPlateStressArray, RealPlateStrainArray
    from pyNastran.op2.tables.oef_forces.oef_force_objects import RealPlateForceArray, RealPlateBilinearForceArray
    #from pyNastran.op2.tables.oef_forces.oef_complex_force_objects import ComplexPlateForceArray, ComplexPlate2ForceArray

force_vectors = ['cquad4_force', 'cquad8_force', 'cquadr_force',
                 'ctria3_force', 'ctria6_force', 'ctriar_force']
stress_vectors = ['cquad4_stress', 'cquad8_stress', 'cquadr_stress',
                  'ctria3_stress', 'ctria6_stress', 'ctriar_stress']
strain_vectors = ['cquad4_strain', 'cquad8_strain', 'cquadr_strain',
                  'ctria3_strain', 'ctria6_strain', 'ctriar_strain']

def transform_Mohr(sxx: np.ndarray,
                   syy: np.ndarray,
                   sxy: np.ndarray,
                theta_rad: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Mohr's Circle-based Plane Stress Transformation

    Parameters
    ----------
    sxx, syy, sxy : array-like
        sigma_xx, sigma_yy, sigma_xy stresses.
    theta_rad : array-like
        Array with angles for which the stresses should be transformed.

    Returns
    -------
    sxx_theta, syy_theta, sxy_theta : np.ndarray
        Transformed stresses.

    """
    sxx = np.asarray(sxx)
    syy = np.asarray(syy)
    sxy = np.asarray(sxy)
    theta_rad = np.asarray(theta_rad)
    scenter = (sxx + syy) / 2.
    # hypot avoids the float32 underflow of the squares
    radius = np.hypot(sxx - scenter, sxy)
    theta_rad = np.arctan2(-sxy, sxx - scenter) + 2*theta_rad
    cos_theta = np.cos(theta_rad)
    sxx_theta = scenter + radius*cos_theta
    syy_theta = scenter - radius*cos_theta
    sxy_theta = -radius*np.sin(theta_rad)
    return sxx_theta, syy_theta, sxy_theta


def theta_deg_to_principal(sxx: np.ndarray,
                           syy: np.ndarray,
                           sxy: np.ndarray) -> np.ndarray:
    """Calculate the angle to the principal plane stress state

    Parameters
    ----------
    sxx, syy, sxy : array-like
        sigma_xx, sigma_yy, sigma_xy stresses.

    Returns
    -------
    thetadeg : np.ndarray
        Array with angles for which the given stresses are transformed to the
        principal stress state.

    """
    scenter = (sxx + syy) / 2.
    thetarad = np.arctan2(sxy, scenter - syy)
    return np.rad2deg(thetarad) / 2.


def get_eids_from_op2_vector(vector):
    """Obtain the element ids for a given op2 vector

    Parameters
    ----------
    vector : op2 vector
        An op2 vector obtained, for example, doing::

            vector = op2.op2_results.force.cquad4_force[1]
            vector = op2.op2_results.stress.cquad8_stress[1]
            vector = op2.op2_results.force.ctriar_force[1]
            vector = op2.op2_results.stress.ctria3_stress[1]

    """
    eids = getattr(vector, 'element', None)
    if eids is None:
        eids = vector.element_node[:, 0]
    return eids


def is_mcid(elem: CTRIA3 | CTRIA6 | CTRIAR |
                  CQUAD4 | CQUAD8 | CQUADR) -> bool:
    """
    Determines if the element uses:
     - theta
     - mcid (projected material coordinate system)

    Parameters
    ----------
    elem : varies
        an element object
        CQUAD4, CQUAD8, CQUADR
        CTRIA3, CTRIA6, CTRIAR

    Returns
    -------
    is_mcid : bool
        the projected material coordinate system is used

    """
    theta_mcid = getattr(elem, 'theta_mcid', None)
    return isinstance(theta_mcid, integer_types)


def check_theta(elem) -> float:
    theta = getattr(elem, 'theta_mcid', None)
    if theta is None:
        theta = 0.
    elif isinstance(theta, float):
        pass
    elif isinstance(theta, integer_types):
        raise ValueError('MCID is accepted by this function')
    return theta

def angle2vec(v1: np.ndarray, v2: np.ndarray) -> np.ndarray:
    """
    Using the definition of the dot product to get the angle

    v1 o v2 = |v1| * |v2| * cos(theta)
    theta = np.arccos( (v1 o v2) / (|v1|*|v2|))

    """
    denom = norm(v1, axis=1) * norm(v2, axis=1)
    theta = np.arccos((v1 * v2).sum(axis=1) / denom)
    return theta


def calc_imat(normals: np.ndarray, csysi: np.ndarray) -> np.ndarray:
    """
    Calculates the i vector in the material coordinate system.

    j = k x ihat
    jhat = j / |j|
    i = jhat x k

    Notes
    -----
    i is not a unit vector because k (the element normal)
    is not a unit vector.
    """
    jmat = np.cross(normals, csysi) # k x i
    jmat /= norm(jmat)
    imat = np.cross(jmat, normals)
    return imat

def data_in_material_coord(bdf: BDF, op2: OP2,
                           in_place: bool=False,
                           debug: bool=False) -> OP2:
    """Convert OP2 2D element outputs to material coordinates

    Nastran allows the use of 'PARAM,OMID,YES' to print 2D element forces,
    stresses and strains based on the material direction. However, the
    conversion only takes place in the F06 output file, whereas the OP2 output
    file remains in the element coordinate system.

    This function converts the 2D element vectors to the material OP2
    similarly to most of the post-processing tools (Patran, Femap, HyperView,
    etc). It handles both 2D elements with MCID or THETA.

    Parameters
    ----------
    bdf : :class:`.BDF` object
        A :class:`.BDF` object that corresponds to the 'op2'.
    op2 : :class:`.OP2` object
        A :class:`.OP2` object that corresponds to the 'bdf'.
    in_place : bool; default=False
        If true the original op2 object is modified, otherwise a new one
        is created.
    debug : bool; default=False
        adds some log messages

    Returns
    -------
    op2_new : :class:`.OP2` object
        A :class:`.OP2` object with the abovementioned changes.

    .. warning ::  doesn't handle composite stresses/strains/forces
    .. warning ::  doesn't handle solid stresses/strains/forces (e.g. MAT11)
    .. warning ::  zeros out data for CQUAD8s

    """
    log = bdf.log

    #eid_to_theta_rad = get_eid_to_theta_rad(bdf, debug)
    eid_to_theta_rad = get_eid_to_theta_rad2(bdf, debug)
    #assert len(eid_to_theta_rad) == len(eid_to_theta_rad2)
    #is_failed = False
    #for eid, theta1 in eid_to_theta_rad.items():
        #theta2 = eid_to_theta_rad2[eid]
        #theta1_deg = np.degrees(theta1)
        #theta2_deg = np.degrees(theta2)
        #if not np.allclose(theta1_deg, theta2_deg):
            #elem = bdf.elements[eid]
            #log.warning(f'eid={eid} {elem.type} theta/mcid={elem.theta_mcid} theta1={theta1_deg} theta2={theta2_deg}')
            #is_failed = True
    #if is_failed:
        #x = 1

    if in_place:
        op2_new = op2
    else:
        op2_new = copy.deepcopy(op2)
        op2_new.log = log

    for vec_name in force_vectors:
        op2_vectors = getattr(op2.op2_results.force, vec_name)
        new_vectors = getattr(op2_new.op2_results.force, vec_name)
        for subcase, vector in op2_vectors.items():
            new_vector = new_vectors[subcase]
            _transform_shell_force(
                vec_name,
                vector, new_vector,
                eid_to_theta_rad, log)
            if new_vector.data_frame is not None:
                new_vector.build_dataframe()

    for vec_name in stress_vectors:
        op2_vectors = getattr(op2.op2_results.stress, vec_name)
        new_vectors = getattr(op2_new.op2_results.stress, vec_name)
        for subcase, vector in op2_vectors.items():
            new_vector = new_vectors[subcase]
            _transform_shell_stress(
                vec_name,
                vector, new_vector,
                eid_to_theta_rad, log)
            if new_vector.data_frame is not None:
                new_vector.build_dataframe()

    for vec_name in strain_vectors:
        op2_vectors = getattr(op2.op2_results.strain, vec_name)
        new_vectors = getattr(op2_new.op2_results.strain, vec_name)
        for subcase, vector in op2_vectors.items():
            new_vector = new_vectors[subcase]
            _transform_shell_strain(
                vec_name,
                vector, new_vector,
                eid_to_theta_rad, log)
            if new_vector.data_frame is not None:
                new_vector.build_dataframe()
    return op2_new

def get_eid_to_theta_rad(model: BDF, debug: bool) -> dict[int, float]:
    eids = np.array(list(model.elements.keys()))
    elems = np.array(list(model.elements.values()))
    mcid = np.array([is_mcid(elem) for elem in elems])
    elems_mcid = elems[mcid]
    elems_theta = elems[~mcid]

    theta_deg = np.full(elems.shape, np.nan, dtype='float64')
    theta_deg[~mcid] = np.array([check_theta(elem) for elem in elems_theta])

    theta_rad = np.deg2rad(theta_deg)
    log = model.log
    if debug:
        log.info(f'eids = {str(eids)}')
        log.info(f'mcid = {str(mcid)}')
        log.info(f'theta_deg = {str(theta_deg)}')

    #NOTE separating quad types to get vectorizable "corner"
    cquad_types = ['CQUAD4', 'CQUAD8', 'CQUADR']
    for cquad_type in cquad_types:
        #if cquad_type not in bdf.card_count:
            #continue

        # elems with THETA
        this_quad = np.array([cquad_type == elem.type for elem in elems_theta])
        if not np.any(this_quad):
            continue
        quad_elems = elems_theta[this_quad]
        corner = np.array([elem.get_node_positions() for elem in quad_elems])
        g1 = corner[:, 0, :]
        g2 = corner[:, 1, :]
        g3 = corner[:, 2, :]
        g4 = corner[:, 3, :]
        beta_rad = angle2vec(g3 - g1, g2 - g1)
        gamma_rad = angle2vec(g4 - g2, g1 - g2)
        alpha_rad = (beta_rad + gamma_rad) / 2.
        tmp = theta_rad[~mcid]
        tmp[this_quad] += alpha_rad - beta_rad
        theta_rad[~mcid] = tmp

        # elems with MCID
        this_quad = np.array([cquad_type in elem.type for elem in elems_mcid])
        if not np.any(this_quad):
            continue
        quad_elems = elems_mcid[this_quad]
        corner = np.array([elem.get_node_positions() for elem in quad_elems])
        g1 = corner[:, 0, :]
        g2 = corner[:, 1, :]
        g3 = corner[:, 2, :]
        g4 = corner[:, 3, :]
        normals2 = np.array([elem.Normal() for elem in quad_elems])
        normals = _get_normal(g3 - g1, g4 - g2)
        assert np.allclose(normals, normals2)

        csysi = np.array([model.coords[elem.theta_mcid].i for elem in quad_elems])
        imat = calc_imat(normals, csysi)
        tmp = theta_rad[mcid]
        tmp[this_quad] = angle2vec(g2 - g1, imat)
        # getting sign of THETA
        check_normal = np.cross(g2 - g1, imat)
        tmp[this_quad] *= np.sign((check_normal * normals).sum(axis=1))
        beta_rad = angle2vec(g3 - g1, g2 - g1)
        gamma_rad = angle2vec(g4 - g2, g1 - g2)
        alpha_rad = (beta_rad + gamma_rad) / 2.
        tmp[this_quad] += alpha_rad - beta_rad
        theta_rad[mcid] = tmp

    ctria_types = ['CTRIA3', 'CTRIA6', 'CTRIAR']
    for ctria_type in ctria_types:
        #if ctria_type not in bdf.card_count:
            #continue
        # elems with MCID
        this_tria = np.array([ctria_type == elem.type for elem in elems_mcid])
        if debug:
            log.debug(f'found {ctria_type} with thistria={this_tria}')

        if not np.any(this_tria):
            continue
        tria_elems = elems_mcid[this_tria]
        #eids = [elem.eid for elem in triaelems]

        # corner: (nelments, 6, 3) for a CTRIA6
        corner = np.array([elem.get_node_positions() for elem in tria_elems])
        g1 = corner[:, 0, :]
        g2 = corner[:, 1, :]
        g3 = corner[:, 2, :]
        normals2 = np.array([elem.Normal() for elem in tria_elems])
        normals = _get_normal(g2 - g1, g3 - g1)
        assert np.allclose(normals, normals2)

        csysi = np.array([model.coords[elem.theta_mcid].i for elem in tria_elems])
        imat = calc_imat(normals, csysi)
        tmp = theta_rad[mcid]
        tmp[this_tria] = angle2vec(g2 - g1, imat)

        # getting sign of THETA
        check_normal = np.cross(g2 - g1, imat)
        tmp[this_tria] *= np.sign((check_normal * normals).sum(axis=1))
        theta_rad[mcid] = tmp

    eid_to_theta_rad = {eid: theta for eid, theta in zip(eids, theta_rad)}
    return eid_to_theta_rad

def _get_tri_nodes(nids: np.ndarray,
                   xyz_cid0: np.ndarray,
                   element_nodes: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    inode = np.searchsorted(nids, element_nodes)
    g1 = xyz_cid0[inode[:, 0], :]
    g2 = xyz_cid0[inode[:, 1], :]
    g3 = xyz_cid0[inode[:, 2], :]
    return g1, g2, g3

def _get_quad_nodes(nids: np.ndarray,
                    xyz_cid0: np.ndarray,
                    element_nodes: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    inode = np.searchsorted(nids, element_nodes)
    g1 = xyz_cid0[inode[:, 0], :]
    g2 = xyz_cid0[inode[:, 1], :]
    g3 = xyz_cid0[inode[:, 2], :]
    g4 = xyz_cid0[inode[:, 3], :]
    return g1, g2, g3, g4

def get_eid_to_theta_rad2(model: BDF, debug: bool) -> dict[int, float]:
    coords = model.coords
    nid_cp_cd, xyz_cid0, *unused = model.get_xyz_in_coord_array(
        cid=0, fdtype='float64', idtype='int32')
    nids = nid_cp_cd[:, 0]
    #eids = []
    #theta_deg = []

    #eid_theta_ = []
    #val_theta_ = []
    eid_tri_mcid_ = []
    val_tri_mcid_ = []
    eid_quad_mcid_ = []
    val_quad_mcid_ = []

    eid_tri_theta_ = []
    val_tri_theta_ = []
    eid_quad_theta_ = []
    val_quad_theta_ = []

    eid_to_theta_rad = {}
    #etype_to_mcid = {}

    node_tri_mcid_ = []
    node_quad_mcid_ = []

    node_tri_theta_ = []
    node_quad_theta_ = []
    for eid, elem in model.elements.items():
        etype = elem.type
        if etype in {'CQUAD4', 'CQUAD8', 'CQUADR'}:
            theta_mcid = elem.theta_mcid
            if isinstance(theta_mcid, float):
                #eids.append(eid)
                #theta_deg.append(theta_mcid)
                eid_quad_theta_.append(eid)
                val_quad_theta_.append(theta_mcid)
                node_quad_theta_.append(elem.nodes[:4])
                continue
            eid_quad_mcid_.append(eid)
            val_quad_mcid_.append(theta_mcid)
            node_quad_mcid_.append(elem.nodes[:4])
        elif etype in {'CTRIA3', 'CTRIA6', 'CTRIAR'}:
            theta_mcid = elem.theta_mcid
            if isinstance(theta_mcid, float):
                #eids.append(eid)
                #theta_deg.append(theta_mcid)
                eid_tri_theta_.append(eid)
                val_tri_theta_.append(theta_mcid)
                node_tri_theta_.append(elem.nodes[:3])
                continue
            eid_tri_mcid_.append(eid)
            val_tri_mcid_.append(theta_mcid)
            node_tri_mcid_.append(elem.nodes[:3])
        continue
    #theta_rad = np.radians(theta_deg)

    # put in dictionary form- maybe change later
    #eid_to_theta_rad = {eid: theta for eid, theta in zip(eids, theta_rad)}

    if len(eid_tri_theta_):
        # the triangle theta is defined from the line g1-g2
        eid_tri_theta = np.array(eid_tri_theta_, dtype='int32')
        val_tri_theta_deg = np.array(val_tri_theta_, dtype='float64')
        #node_tri_theta = np.array(node_tri_theta_, dtype='int32')
        tri_theta_rad = np.radians(val_tri_theta_deg)

        for eid, theta in zip(eid_tri_theta, tri_theta_rad):
            eid_to_theta_rad[eid] = theta

    if len(eid_quad_theta_):
        # the quad theta hs
        # For CQUAD4 elements which are not p-elements and not hyperelastic,
        # the reference coordinate system is the default for output is the
        # element coordinate system.
        eid_quad_theta = np.array(eid_quad_theta_, dtype='int32')
        val_quad_theta_deg = np.array(val_quad_theta_, dtype='float64')
        node_quad_theta = np.array(node_quad_theta_, dtype='int32')
        quad_theta_rad = np.radians(val_quad_theta_deg)

        g1, g2, g3, g4 = _get_quad_nodes(nids, xyz_cid0, node_quad_theta)
        g21 = g2 - g1
        g12 = -g21

        beta_rad = angle2vec(g3 - g1, g21)
        gamma_rad = angle2vec(g4 - g2, g12)
        alpha_rad = (beta_rad + gamma_rad) / 2.
        theta_radi = alpha_rad - beta_rad
        for eid, theta in zip(eid_quad_theta, quad_theta_rad+theta_radi):
            eid_to_theta_rad[eid] = theta


    if len(eid_quad_mcid_):
        eid_quad_mcid = np.array(eid_quad_mcid_, dtype='int32')
        val_quad_mcid = np.array(val_quad_mcid_, dtype='int32')
        node_quad_mcid = np.array(node_quad_mcid_, dtype='int32')

        g1, g2, g3, g4 = _get_quad_nodes(nids, xyz_cid0, node_quad_mcid)
        g42 = g4 - g2
        g31 = g3 - g1
        g21 = g2 - g1
        g12 = -g21
        normals = _get_normal(g31, g42)

        csysi = np.array([coords[mcid].i for mcid in val_quad_mcid])
        imat = calc_imat(normals, csysi)

        theta_radi = angle2vec(g21, imat)
        # getting sign of THETA
        check_normal = np.cross(g21, imat)
        theta_radi *= np.sign((check_normal * normals).sum(axis=1))
        beta_rad = angle2vec(g31, g21)
        gamma_rad = angle2vec(g42, g12)
        alpha_rad = (beta_rad + gamma_rad) / 2.
        theta_radi += alpha_rad - beta_rad
        for eid, theta in zip(eid_quad_mcid, theta_radi):
            eid_to_theta_rad[eid] = theta

    if len(eid_tri_mcid_):
        eid_tri_mcid = np.array(eid_tri_mcid_, dtype='int32')
        val_tri_mcid = np.array(val_tri_mcid_, dtype='int32')
        node_tri_mcid = np.array(node_tri_mcid_, dtype='int32')
        #eids.append(eid_tri_mcid)

        g1, g2, g3 = _get_tri_nodes(nids, xyz_cid0, node_tri_mcid)
        g21 = g2 - g1
        normals = _get_normal(g21, g3 - g1)

        csysi = np.array([coords[mcid].i for mcid in val_tri_mcid])
        imat = calc_imat(normals, csysi)

        theta_radi = angle2vec(g21, imat)
        # getting sign of THETA
        check_normal = np.cross(g21, imat)
        theta_radi *= np.sign((check_normal * normals).sum(axis=1))
        for eid, theta in zip(eid_tri_mcid, theta_radi):
            eid_to_theta_rad[eid] = theta
    return eid_to_theta_rad



def _get_normal(v1: np.ndarray, v2: np.ndarray) -> np.ndarray:
    """Cross product and divide by the magnitude so it's a unit normal"""
    normals = np.cross(v1, v2)
    normals /= np.linalg.norm(normals, axis=1)[:, np.newaxis]
    return normals

def _transform_shell_force(vec_name: str,
                           vector:     RealPlateForceArray | RealPlateBilinearForceArray,
                           new_vector: RealPlateForceArray | RealPlateBilinearForceArray,
                           eid_to_theta_rad: dict[int, float],
                           log: SimpleLogger):
    vec_eids = get_eids_from_op2_vector(vector)
    #NOTE assuming thetarad=0 for elements that exist in the op2 but
    #     not in the supplied bdf file
    vec_theta_rad = np.array([eid_to_theta_rad.get(eid, 0.0) for eid in vec_eids])

    if vec_eids.shape[0] == vector.data.shape[1] // 5:
        #log.debug(f'A: vec_eids.shape={vec_eids.shape} vector.data.shape={vector.data.shape}')
        steps = [5, 5, 5, 5, 5]
    else: # assuming  always that veceids.shape[0] == vector.data.shape[1]
        #log.debug(f'B: vec_eids.shape={vec_eids.shape} vector.data.shape={vector.data.shape}')
        steps = [1]

    for start, step in enumerate(steps):
        slicei = slice(start, vector.data.shape[1], step)
        # membrane terms
        sxx = vector.data[:, slicei, 0]
        syy = vector.data[:, slicei, 1]
        sxy = vector.data[:, slicei, 2]
        if vector.data.dtype == np.complex64 or vector.data.dtype == np.complex128:
            sxx_theta_real, syy_theta_real, sxy_theta_real = transform_Mohr(
                sxx.real, syy.real, sxy.real, vec_theta_rad)
            new_vector.data[:, slicei, 0].real = sxx_theta_real
            new_vector.data[:, slicei, 1].real = syy_theta_real
            new_vector.data[:, slicei, 2].real = sxy_theta_real
            sxx_theta_imag, syy_theta_imag, sxy_theta_imag = transform_Mohr(
                sxx.imag, syy.imag, sxy.imag, vec_theta_rad)
            new_vector.data[:, slicei, 0].imag = sxx_theta_imag
            new_vector.data[:, slicei, 1].imag = syy_theta_imag
            new_vector.data[:, slicei, 2].imag = sxy_theta_imag
        else:
            sxx_theta, syy_theta, sxy_theta = transform_Mohr(sxx, syy, sxy, vec_theta_rad)
            new_vector.data[:, slicei, 0] = sxx_theta
            new_vector.data[:, slicei, 1] = syy_theta
            new_vector.data[:, slicei, 2] = sxy_theta

        # bending terms
        sxx = vector.data[:, slicei, 3]
        syy = vector.data[:, slicei, 4]
        sxy = vector.data[:, slicei, 5]
        if vector.data.dtype == np.complex64 or vector.data.dtype == np.complex128:
            sxx_theta_real, syy_theta_real, sxy_theta_real = transform_Mohr(
                sxx.real, syy.real, sxy.real, vec_theta_rad)
            new_vector.data[:, slicei, 3].real = sxx_theta_real
            new_vector.data[:, slicei, 4].real = syy_theta_real
            new_vector.data[:, slicei, 5].real = sxy_theta_real
            sxx_theta_imag, syy_theta_imag, sxy_theta_imag = transform_Mohr(
                sxx.imag, syy.imag, sxy.imag, vec_theta_rad)
            new_vector.data[:, slicei, 3].imag = sxx_theta_imag
            new_vector.data[:, slicei, 4].imag = syy_theta_imag
            new_vector.data[:, slicei, 5].imag = sxy_theta_imag

        else:
            sxx_theta, syy_theta, sxy_theta = transform_Mohr(sxx, syy, sxy, vec_theta_rad)
            new_vector.data[:, slicei, 3] = sxx_theta
            new_vector.data[:, slicei, 4] = syy_theta
            new_vector.data[:, slicei, 5] = sxy_theta

        # transverse terms
        qx = vector.data[:, slicei, 6]
        qy = vector.data[:, slicei, 7]
        cos_theta = np.cos(vec_theta_rad)
        sin_theta = np.sin(vec_theta_rad)
        if vector.data.dtype == np.complex64 or vector.data.dtype == np.complex128:
            qx_new_real = cos_theta*qx.real + sin_theta*qy.real
            qy_new_real = -sin_theta*qx.real + cos_theta*qy.real
            new_vector.data[:, slicei, 6].real = qx_new_real
            new_vector.data[:, slicei, 7].real = qy_new_real

            qx_new_imag = cos_theta*qx.imag + sin_theta*qy.imag
            qy_new_imag = -sin_theta*qx.imag + cos_theta*qy.imag
            new_vector.data[:, slicei, 6].imag = qx_new_imag
            new_vector.data[:, slicei, 7].imag = qy_new_imag
        else:
            qx_new = cos_theta*qx + sin_theta*qy
            qy_new = -sin_theta*qx + cos_theta*qy
            new_vector.data[:, slicei, 6] = qx_new
            new_vector.data[:, slicei, 7] = qy_new

    #TODO implement transformation for corner nodes
    #     for now we just zero the wrong values
    if 'quad8' in vec_name:
        for j in [1, 2, 3, 4]:
            new_vector.data[:, j, :] = 0

def _transform_shell_stress(
        vec_name: str,
        vector: RealPlateStressArray,
        new_vector: RealPlateStressArray,
        eid_to_theta_rad: dict[int, float],
        log: SimpleLogger):
    vec_eids = get_eids_from_op2_vector(vector)
    check = (vec_eids != 0)
    if np.any(~check):
        log.warning(f'why are there 0 element ids?  vec_eids={vec_eids}')
    vec_eids = vec_eids[check]
    #NOTE assuming thetarad=0 for elements that exist in the op2 but
    #     not in the supplied bdf file
    vec_theta_rad = np.array([eid_to_theta_rad.get(eid, 0.0) for eid in vec_eids])

    # bottom and top in-plane stresses
    if vector.data.shape[2] > 3:
        sxx = vector.data[:, :, 1][:, check]
        syy = vector.data[:, :, 2][:, check]
        sxy = vector.data[:, :, 3][:, check]
    else:
        sxx = vector.data[:, :, 0][:, check]
        syy = vector.data[:, :, 1][:, check]
        sxy = vector.data[:, :, 2][:, check]
    if vector.data.dtype == np.complex64 or vector.data.dtype == np.complex128:
        sxx_theta_real, syy_theta_real, sxy_theta_real = transform_Mohr(sxx.real, syy.real, sxy.real, vec_theta_rad)
        sxx_theta_imag, syy_theta_imag, sxy_theta_imag = transform_Mohr(sxx.imag, syy.imag, sxy.imag, vec_theta_rad)
        tmp = np.zeros_like(new_vector.data[:, :, 0][:, check])
        tmp.real = sxx_theta_real
        tmp.imag = sxx_theta_imag
        new_vector.data[:, :, 0][:, check] = tmp
        tmp.real = syy_theta_real
        tmp.imag = syy_theta_imag
        new_vector.data[:, :, 1][:, check] = tmp
        tmp.real = sxy_theta_real
        tmp.imag = sxy_theta_imag
        new_vector.data[:, :, 2][:, check] = tmp
    else:
        sxx_theta, syy_theta, sxy_theta = transform_Mohr(sxx, syy, sxy, vec_theta_rad)
        new_vector.data[:, :, 1][:, check] = sxx_theta
        new_vector.data[:, :, 2][:, check] = syy_theta
        new_vector.data[:, :, 3][:, check] = sxy_theta
        theta_deg_new = theta_deg_to_principal(sxx_theta, syy_theta, sxy_theta)
        new_vector.data[:, :, 4][:, check] = theta_deg_new

    #TODO implement transformation for corner nodes
    #     for now we just zero the wrong values
    if 'quad8' in vec_name:
        for i in [2, 3, 4, 5, 6, 7, 8, 9]:
            new_vector.data[:, i, :] = 0

def _transform_shell_strain(
        vec_name: str,
        vector: RealPlateStrainArray,
        new_vector: RealPlateStrainArray,
        eid_to_theta_rad: dict[int, float],
        log: SimpleLogger):
    vec_eids = get_eids_from_op2_vector(vector)
    check = (vec_eids != 0)
    if np.any(~check):
        log.warning(f'why are there 0 element ids?  vec_eids={vec_eids}')

    vec_eids = vec_eids[check]
    #NOTE assuming thetarad=0 for elements that exist in the op2 but
    #     not in the supplied bdf file
    theta_rad = np.array([eid_to_theta_rad.get(eid, 0.0) for eid in vec_eids])

    # bottom and top in-plane strains
    if vector.data.shape[2] > 3:
        exx = vector.data[:, :, 1][:, check]
        eyy = vector.data[:, :, 2][:, check]
        exy = vector.data[:, :, 3][:, check] / 2.
    else:
        exx = vector.data[:, :, 0][:, check]
        eyy = vector.data[:, :, 1][:, check]
        exy = vector.data[:, :, 2][:, check] / 2.
    if vector.data.dtype == np.complex64 or vector.data.dtype == np.complex128:
        exx_theta_real, eyy_theta_real, exy_theta_real = transform_Mohr(exx.real, eyy.real, exy.real, theta_rad)
        exx_theta_imag, eyy_theta_imag, exy_theta_imag = transform_Mohr(exx.imag, eyy.imag, exy.imag, theta_rad)
        tmp = np.zeros_like(new_vector.data[:, :, 0][:, check])
        tmp.real = exx_theta_real
        tmp.imag = exx_theta_imag
        new_vector.data[:, :, 0][:, check] = tmp
        tmp.real = eyy_theta_real
        tmp.imag = eyy_theta_imag
        new_vector.data[:, :, 1][:, check] = tmp
        tmp.real = exy_theta_real * 2.
        tmp.imag = exy_theta_imag * 2.
        new_vector.data[:, :, 2][:, check] = tmp
    else:
        exx_theta, eyy_theta, exy_theta = transform_Mohr(exx, eyy, exy, theta_rad)
        theta_deg_new = theta_deg_to_principal(exx_theta, eyy_theta, exy_theta) # TODO: can we just add dtheta?
        new_vector.data[:, :, 1][:, check] = exx_theta
        new_vector.data[:, :, 2][:, check] = eyy_theta
        new_vector.data[:, :, 3][:, check] = exy_theta * 2.
        new_vector.data[:, :, 4][:, check] = theta_deg_new

    #TODO implement transformation for corner nodes
    #     for now we just zero the wrong values
    if 'quad8' in vec_name:
        for i in [2, 3, 4, 5, 6, 7, 8, 9]:
            new_vector.data[:, i, :] = 0


composite_stress_vectors = [
    'cquad4_composite_stress', 'cquad8_composite_stress', 'cquadr_composite_stress',
    'ctria3_composite_stress', 'ctria6_composite_stress', 'ctriar_composite_stress',
]
composite_strain_vectors = [
    'cquad4_composite_strain', 'cquad8_composite_strain', 'cquadr_composite_strain',
    'ctria3_composite_strain', 'ctria6_composite_strain', 'ctriar_composite_strain',
]
solid_stress_vectors = ['ctetra_stress', 'cpenta_stress', 'chexa_stress', 'cpyram_stress']
solid_strain_vectors = ['ctetra_strain', 'cpenta_strain', 'chexa_strain', 'cpyram_strain']


def data_in_coord(bdf: BDF | ResultGeometry,
                  op2: OP2,
                  coord: int | str=MATERIAL,
                  in_place: bool=False,
                  debug: bool=False) -> OP2:
    """
    Transforms OP2 stress, strain, and plate force tables into a target
    coordinate frame using ``pyNastran.op2.tools.result_transforms``.

    Supports both standard ``BDF`` and vectorized ``bdfv.BDF`` models (or a
    pre-built ``ResultGeometry``).

    Parameters
    ----------
    bdf : BDF | bdfv.BDF | ResultGeometry
        the geometry model
    op2 : OP2
        the results model
    coord : int | str; default='Material'
        target frame:
         - int cid (0=basic), 'Global', or 'Coord N'
         - 'Material' : shell THETA/MCID frame (laminate 0-deg for composites;
                        native PSOLID CORDM frame for solids)
         - 'Element'  : native element frame for plates; solid element frame
                        (CORDM=-1) for solids; shell element frame for composites
         - 'Ply'      : native ply frame for composites (no-op for other types)
    in_place : bool; default=False
        modify ``op2`` in place if True, else return a deep copy
    debug : bool; default=False
        unused (kept for signature parity with ``data_in_material_coord``)

    Returns
    -------
    op2_new : OP2
        the transformed OP2 object
    """
    target = normalize_transform_target(coord)
    geometry = bdf if isinstance(bdf, ResultGeometry) else ResultGeometry.from_bdf(bdf)
    if isinstance(target, int) and target not in geometry.coords:
        raise KeyError(f'coord id={target} not found in geometry.coords={geometry.coord_ids}')

    if in_place:
        op2_new = op2
    else:
        op2_new = copy.deepcopy(op2)
        if hasattr(bdf, 'log'):
            op2_new.log = bdf.log

    # 1. Plate forces (native frame: Element)
    if target not in {ELEMENT, PLY}:
        for vec_name in force_vectors:
            op2_vectors = getattr(op2_new.op2_results.force, vec_name)
            for vector in op2_vectors.values():
                _transform_plate_force_vector(vector, geometry, target)
                if vector.data_frame is not None:
                    vector.build_dataframe()

    # 2. Plate stress / strain (native frame: Element)
    if target not in {ELEMENT, PLY}:
        for is_stress, vec_names in ((True, stress_vectors), (False, strain_vectors)):
            res_obj = op2_new.op2_results.stress if is_stress else op2_new.op2_results.strain
            for vec_name in vec_names:
                op2_vectors = getattr(res_obj, vec_name)
                for vector in op2_vectors.values():
                    _transform_plate_stress_vector(vector, geometry, target, is_stress)
                    if vector.data_frame is not None:
                        vector.build_dataframe()

    # 3. Composite plate stress / strain (native frame: Ply)
    if target != PLY:
        for is_stress, vec_names in ((True, composite_stress_vectors),
                                     (False, composite_strain_vectors)):
            res_obj = op2_new.op2_results.stress if is_stress else op2_new.op2_results.strain
            for vec_name in vec_names:
                op2_vectors = getattr(res_obj, vec_name)
                for vector in op2_vectors.values():
                    if vector.is_complex or vector.table_name_str in {'OESCP', 'OESTRCP'}:
                        continue
                    _transform_composite_vector(vector, geometry, target, is_stress)
                    if vector.data_frame is not None:
                        vector.build_dataframe()

    # 4. Solid stress / strain (native frame: Material = PSOLID CORDM)
    if target not in {MATERIAL, PLY}:
        for is_stress, vec_names in ((True, solid_stress_vectors),
                                     (False, solid_strain_vectors)):
            res_obj = op2_new.op2_results.stress if is_stress else op2_new.op2_results.strain
            for vec_name in vec_names:
                op2_vectors = getattr(res_obj, vec_name, None)
                if not op2_vectors:
                    continue
                for vector in op2_vectors.values():
                    if vector.is_complex:
                        continue
                    _transform_solid_vector(vector, geometry, target, is_stress)
                    if vector.data_frame is not None:
                        vector.build_dataframe()

    return op2_new


def _get_plate_row_transform(geometry: ResultGeometry,
                             row_eids: np.ndarray,
                             row_nids: np.ndarray | None,
                             ncorner_val: int,
                             target: int | str,
                             ) -> tuple[np.ndarray, np.ndarray, np.ndarray | None, np.ndarray]:
    """Gets (cos, sin, flip, is_found) for each row of a plate OP2 table."""
    nrow = len(row_eids)
    ielem = geometry.element_index(row_eids, allow_missing=True)
    is_found = (row_eids > 0) & (ielem >= 0)
    cos = np.ones(nrow, dtype='float64')
    sin = np.zeros(nrow, dtype='float64')
    flip = np.ones(nrow, dtype='float64') if isinstance(target, int) else None
    if not np.any(is_found):
        return cos, sin, flip, is_found

    eids_found = row_eids[is_found]
    ueids, inv = np.unique(eids_found, return_inverse=True)
    ncorner = np.full(len(ueids), ncorner_val, dtype='int64')
    element_axes, centroid = get_plate_element_axes_from_geometry(geometry, ueids, ncorner)

    if target == MATERIAL:
        material_axes, _c = get_plate_material_axes(geometry, ueids, ncorner)
        ucos, usin = get_plate_axes_rotation(element_axes, material_axes)
        cos[is_found] = ucos[inv]
        sin[is_found] = usin[inv]
    else:
        assert isinstance(target, int), target
        coord = geometry.coords[target]
        xyz = centroid[inv]
        if row_nids is not None:
            nids_found = row_nids[is_found]
            is_node = nids_found > 0
            if np.any(is_node):
                xyz = xyz.copy()
                xyz[is_node] = geometry.node_xyz(nids_found[is_node])
        cos_f, sin_f, flip_f = get_plate_transform(element_axes[inv], coord, xyz)
        cos[is_found] = cos_f
        sin[is_found] = sin_f
        assert flip is not None
        flip[is_found] = flip_f
    return cos, sin, flip, is_found


def _transform_plate_force_vector(vector, geometry: ResultGeometry, target: int | str) -> None:
    ncorner = PLATE_NCORNER_BY_ELEMENT_TYPE.get(vector.element_type)
    if ncorner is None or vector.data.shape[2] != 8:
        return
    if hasattr(vector, 'element_node') and vector.element_node is not None:
        row_eids = vector.element_node[:, 0]
        row_nids = vector.element_node[:, 1]
    else:
        row_eids = vector.element
        row_nids = None
    cos, sin, flip, is_found = _get_plate_row_transform(
        geometry, row_eids, row_nids, ncorner, target)
    if not np.any(is_found):
        return
    vector.data = transform_plate_force_data(vector.data, cos, sin, flip)


def _transform_plate_stress_vector(vector, geometry: ResultGeometry,
                                   target: int | str, is_stress: bool) -> None:
    ncorner = PLATE_NCORNER_BY_ELEMENT_TYPE.get(vector.element_type)
    if ncorner is None:
        return
    row_eids = vector.element_node[:, 0]
    row_nids = vector.element_node[:, 1]
    cos, sin, flip, is_found = _get_plate_row_transform(
        geometry, row_eids, row_nids, ncorner, target)
    if not np.any(is_found):
        return

    shear_factor = 1.0 if is_stress else 0.5
    cosi = cos[np.newaxis, :]
    sini = sin[np.newaxis, :]
    flipi = 1.0 if flip is None else flip[np.newaxis, :]
    i0 = 1 if vector.data.shape[2] > 3 else 0
    sxx, syy, sxy = rotate_tensor_2d(
        vector.data[:, :, i0], vector.data[:, :, i0 + 1],
        vector.data[:, :, i0 + 2] * shear_factor, cosi, sini)
    sxy = sxy * flipi
    vector.data[:, :, i0] = sxx
    vector.data[:, :, i0 + 1] = syy
    vector.data[:, :, i0 + 2] = sxy / shear_factor
    if not vector.is_complex and vector.data.shape[2] > 4:
        vector.data[:, :, 4] = np.degrees(0.5 * np.arctan2(2 * sxy, sxx - syy))


def _transform_composite_vector(vector, geometry: ResultGeometry,
                                target: int | str, is_stress: bool) -> None:
    ncorner_val = COMPOSITE_NCORNER_BY_ELEMENT_TYPE.get(vector.element_type)
    if ncorner_val is None or vector.data.shape[2] < 6:
        return
    row_eids = vector.element_layer[:, 0]
    row_plys = vector.element_layer[:, 1]
    ielem = geometry.element_index(row_eids, allow_missing=True)
    is_found = (row_eids > 0) & (ielem >= 0)
    if not np.any(is_found):
        return

    ueids, inv = np.unique(row_eids[is_found], return_inverse=True)
    ncorner = np.full(len(ueids), ncorner_val, dtype='int64')
    if target == MATERIAL:
        ucos = np.ones(len(ueids), dtype='float64')
        usin = np.zeros(len(ueids), dtype='float64')
        uflip = np.ones(len(ueids), dtype='float64')
    elif target == ELEMENT:
        element_axes, _c = get_plate_element_axes_from_geometry(geometry, ueids, ncorner)
        material_axes, _c = get_plate_material_axes(geometry, ueids, ncorner)
        ucos, usin = get_plate_axes_rotation(material_axes, element_axes)
        uflip = np.ones(len(ueids), dtype='float64')
    else:
        assert isinstance(target, int), target
        material_axes, centroid = get_plate_material_axes(geometry, ueids, ncorner)
        ucos, usin, uflip = get_plate_transform(material_axes, geometry.coords[target], centroid)

    row_pids = geometry.element_pid[ielem[is_found]]
    ply_theta = np.array([
        geometry.property_ply_theta.get(int(pid), {}).get(int(ply), np.nan)
        for pid, ply in zip(row_pids.tolist(), row_plys[is_found].tolist())
    ], dtype='float64')

    psi = np.arctan2(usin[inv], ucos[inv])
    phi = psi - np.radians(ply_theta)
    cosi = np.cos(phi)[np.newaxis, :]
    sini = np.sin(phi)[np.newaxis, :]
    flipi = uflip[inv][np.newaxis, :]
    shear_factor = 1.0 if is_stress else 0.5

    d = vector.data[:, is_found, :]
    s11, s22, s12 = rotate_tensor_2d(
        d[:, :, 0], d[:, :, 1], d[:, :, 2] * shear_factor, cosi, sini)
    s12 = s12 * flipi
    t1z = d[:, :, 3]
    t2z = d[:, :, 4]
    d2 = d.copy()
    d2[:, :, 0] = s11
    d2[:, :, 1] = s22
    d2[:, :, 2] = s12 / shear_factor
    d2[:, :, 3] = cosi * t1z + sini * t2z
    d2[:, :, 4] = (-sini * t1z + cosi * t2z) * flipi
    d2[:, :, 5] = np.degrees(0.5 * np.arctan2(2 * s12, s11 - s22))
    vector.data[:, is_found, :] = d2


def _transform_solid_vector(vector, geometry: ResultGeometry,
                            target: int | str, is_stress: bool) -> None:
    row_eids = vector.element_node[:, 0]
    row_nids = vector.element_node[:, 1]
    ielem = geometry.element_index(row_eids, allow_missing=True)
    is_found = (row_eids > 0) & (ielem >= 0)
    if not np.any(is_found):
        return

    eids_f = row_eids[is_found]
    nids_f = row_nids[is_found]
    ueids, inv = np.unique(eids_f, return_inverse=True)
    centroid = geometry.element_centroid(ueids)
    row_xyz = centroid[inv].copy()
    is_node = nids_f > 0
    if np.any(is_node):
        row_xyz[is_node] = geometry.node_xyz(nids_f[is_node])

    material_axes, is_valid = get_solid_material_axes(geometry, eids_f, row_xyz)
    if target == ELEMENT:
        target_axes, target_valid = get_solid_element_axes(geometry, eids_f)
    else:
        assert isinstance(target, int), target
        target_axes = get_coord_axes(geometry.coords[target], row_xyz)
        target_valid = np.ones(len(eids_f), dtype='bool')

    valid = is_valid & target_valid
    data2 = transform_solid_stress_data(
        vector.data[:, is_found, :], material_axes, target_axes, is_stress)
    if not np.all(valid):
        data2[:, ~valid, :6] = np.nan
    vector.data[:, is_found, :] = data2
