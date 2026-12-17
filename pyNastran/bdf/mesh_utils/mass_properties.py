# coding: utf-8
# pylint: disable=C0103
"""
Defines:
  - mass_poperties
      get the mass & moment of inertia of the model

"""

from __future__ import annotations
import copy
from itertools import count
from collections import defaultdict
import warnings
from typing import cast, Optional, Any, TYPE_CHECKING

import numpy as np

# from pyNastran.bdf.cards.materials import get_mat_props_S
from pyNastran.utils.numpy_utils import integer_types, float_types
from pyNastran.utils.mathematics import integrate_positive_unit_line
from pyNastran.bdf.cards.elements.bars import get_bar_end_points

CHECK_MASS = False  # should additional checks be done

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.bdf import (
        BDF,
        NSM1,
        CBEAM,
        Element,
        CORD2R,
        # CQUAD4, CBAR, CROD, CONROD, CTRIA3,
    )

NO_MASS = {
    # has mass
    "CCONEAX",
    # no mass
    "GRID",
    "PARAM",
    "FORCE",
    "FORCE1",
    "FORCE2",
    "MOMENT1",
    "MOMENT2",
    "LOAD",
    "DVPREL1",
    "DVPREL2",
    "DVCREL1",
    "DVCREL2",
    "DVMREL1",
    "DVMREL2",
    "DCONSTR",
    "DESVAR",
    "DEQATN",
    "DRESP1",
    "DRESP2",
    "DRESP3",
    "SPC",
    "SPC1",
    "SPCADD",
    "MPC",
    "MPCADD",
    "MAT1",
    "MAT2",
    "MAT4",
    "MAT5",
    "MAT8",
    "MAT10",
    "MAT11",
    "MAT3D",
    "CREEP",
    "MATT1",
    "MATT3",
    "PELAS",
    "PVISC",
    "PBUSH",
    "PBUSH1D",
    "CELAS1",
    "CELAS2",
    "CELAS3",
    "CELAS4",  # 'CLEAS5',
    "CDAMP1",
    "CDAMP2",
    "CDAMP3",
    "CDAMP4",
    "CDAMP5",
    "PDAMP",
    "PGAP",
    "CBUSH",
    "CBUSH1D",
    "CBUSH2D",
    "CVISC",
    "CGAP",  # is this right?
    "CFAST",
    "GENEL",
    "CRAC2D",
    "CRAC3D",
    "CSSCHD",
    "CAERO1",
    "CAERO2",
    "CAERO3",
    "CAERO4",
    "CAERO5",
    "CBARAO",
    "CORD1R",
    "CORD2R",
    "CORD1C",
    "CORD2C",
    "CORD1S",
    "CORD2S",
    "CORD3G",
    "CONV",
    "CONVM",
    "CLOAD",
    "CHBDYG",
    "CHBDYE",
    "CHBDYP",
    "TEMP",
    "TEMPD",
    "QVECT",
    "CTRAX3",
    "CTRAX6",
    "CQUADX8",
    "CQUADX4",
    "CPLSTN3",
    "CPLSTN6",
    "CPLSTN4",
    "CPLSTN8",
    "ASET",
    "ASET1",
    "BSET",
    "BSET1",
    "CSET",
    "CSET1",
    "QSET",
    "QSET1",
    "USET",
    "USET1",
    "OMIT",
    "OMIT1",
    "DLOAD",
    "TLOAD1",
    "PLOAD",
    "PLOAD2",
    "PLOAD4",
    "TSTEP",
    "TSTEPNL",
    "TABLED1",
    "TABLED2",
    "TABLED3",
    "TABLED4",
    "TABLEM1",
    "TABLEM2",
    "TABLEM3",
    "TABLEM4",
    "TABLEST",
    # aero
    "MONPNT1",
    "MONPNT2",
    "MONPNT3",
    "MONDSP1",
    "AERO",
    "AEROS",
    "CAERO1",
    "CAERO2",
    "CAERO3",
    "CAERO4",
    "CAERO5",
    "SPLINE1",
    "SPLINE2",
    "SPLINE3",
    "SPLINE4",
    "SPLINE5",
    "SPLINE6",
    "SPLINE7",
    "AEPARM",
    "AEFACT",
    "AESURF",
    "AESURFS",
    "AELINK",
    "CSSCHD",
    "TRIM",
    "TRIM2",
    "DIVERG",
    "FLUTTER",
    "GUST",
    "DVPREL1",
    "DVPREL2",
    "DVMREL1",
    "DVMREL2",
    "DVCREL1",
    "DVCREL2",
    "DESVAR",
    "DCONADD",
    "DRESP1",
    "DRESP2",
    "DRESP3",
    "DEQATN",
    "DSCREEN",
    "SUPORT",
    "SUPORT1",
    "CYJOIN",
    # acoustic
    "CHACAB",
    "CAABSF",
}


def _transform_inertia(
    mass: float,
    xyz_cg: np.ndarray,
    xyz_ref1: np.ndarray,
    xyz_ref2: np.ndarray,
    inertia_ref1: np.ndarray,
    coord1: Optional[CORD2R] = None,
    coord2: Optional[CORD2R] = None,
) -> np.ndarray:  # pragma: no cover
    """
    Transforms mass moment of inertia using parallel-axis theorem.

    Parameters
    ----------
    mass : float
        the mass
    xyz_cg : (3, ) float ndarray
        the CG location
    xyz_ref1 : (3, ) float ndarray
        the original reference location
    xyz_ref2 : (3, ) float ndarray
        the new reference location
    inertia_ref1 : (6, ) float ndarray
        the mass moment of inertias about the original reference point
        [Ixx, Iyy, Izz, Ixy, Ixz, Iyz]

    Returns
    -------
    I_new : (6, ) float ndarray
        the mass moment of inertias about the new reference point
        [Ixx, Iyy, Izz, Ixy, Ixz, Iyz]

    """
    xcg, ycg, zcg = xyz_cg
    xref1, yref1, zref1 = xyz_ref1
    xref2, yref2, zref2 = xyz_ref2

    dx1 = xcg - xref1
    dy1 = ycg - yref1
    dz1 = zcg - zref1

    dx2 = xref2 - xcg
    dy2 = yref2 - ycg
    dz2 = zref2 - zcg

    # consistent with mass_properties, not CONM2
    ixx_ref, iyy_ref, izz_ref, ixy_ref, ixz_ref, iyz_ref = inertia_ref1
    dx = dx1**2 - dx2**2
    dy = dy1**2 - dy2**2
    dz = dz1**2 - dz2**2
    ixx2 = ixx_ref - mass * (dy + dz)
    iyy2 = iyy_ref - mass * (dx + dz)
    izz2 = izz_ref - mass * (dx + dy)
    ixy2 = ixy_ref - mass * (dx1 * dy1 - dx2 * dy2)
    ixz2 = ixz_ref - mass * (dx1 * dz1 - dx2 * dz2)
    iyz2 = iyz_ref - mass * (dy1 * dz1 - dy2 * dz2)
    inertia_new = np.array([ixx2, iyy2, izz2, ixy2, ixz2, iyz2])
    return inertia_new


def transform_inertia(
    mass: float,
    xyz_cg: np.ndarray,
    xyz_ref1: np.ndarray,
    xyz_ref2: np.ndarray,
    inertia_ref1: np.ndarray,
    coord_cg=None,
    coord_ref1=None,
    coord_ref2=None,
    coord1: Optional[CORD2R] = None,
    coord2: Optional[CORD2R] = None,
    debug: bool = False,
) -> np.ndarray:
    """
    Transforms mass moment of inertia using parallel-axis theorem.

    Parameters
    ----------
    mass : float
        the mass
    xyz_cg : (3, ) float ndarray
        the CG location in coord1
    xyz_ref1 : (3, ) float ndarray
        the original reference location in coord1
    xyz_ref2 : (3, ) float ndarray
        the new reference location in coord2
    coord_cg: CORD2R | None; default=None -> cid=0
        the coordinate system for xyz_cg
    coord_ref1: CORD2R | None; default=None -> cid=0
        the coordinate system for xyz_ref1
    coord_ref2: CORD2R | None; default=None -> cid=0
        the coordinate system for xyz_ref2
    inertia_ref1 : (6, ) float ndarray
        the mass moment of inertias about the original reference point
        [Ixx, Iyy, Izz, Ixy, Ixz, Iyz] in coord1
    coord1: CORD2R | None
        the coordinate system for inertia_ref1
        None: cid=0 (basic frame)
        not supported yet
    coord2: CORD2R | None
        the coordinate system for inertia_ref2
        None: cid=0 (basic frame)
        not validated yet

    Returns
    -------
    inertia_new : (6, ) float ndarray
        the mass moment of inertias about the new reference point
        [Ixx, Iyy, Izz, Ixy, Ixz, Iyz]

    """
    assert len(inertia_ref1) == 6, inertia_ref1

    eye = np.eye(3, dtype="float64")
    if coord_cg is not None:
        # the cg location in the basic frame
        xyz_cg = coord_cg.transform_node_to_global(xyz_cg)
    xcg, ycg, zcg = xyz_cg

    if coord_ref1 is not None:
        # the cg location in the basic frame
        xyz_ref1 = coord_ref1.transform_node_to_global(xyz_ref1)
    xref1, yref1, zref1 = xyz_ref1

    if coord_ref2 is not None:
        # the cg location in the basic frame
        xyz_ref2 = coord_ref2.transform_node_to_global(xyz_ref2)
    xref2, yref2, zref2 = xyz_ref2

    if coord1 is None:
        beta1 = eye
        is_beta1 = False
    else:
        beta1 = coord1.beta()
        is_beta1 = not np.array_equal(beta1, eye)
        assert not is_beta1, "coord1 xform not supported yet"
        assert coord1.type in {"CORD1R", "CORD2R"}, coord1

    # the cg/ref point is in coord1
    # this is the same frame as inertia
    # del beta1

    # xyz_ref2 is in coord2
    beta2 = eye
    if coord2 is not None:
        beta2 = coord2.beta()
        assert coord2.type in {"CORD1R", "CORD2R"}, coord2

    # is_beta2 = we need a transfom
    is_beta2 = not np.array_equal(beta2, eye)

    if is_beta2:
        warnings.warn("coord2 xform not validated yet")

    # ---------------------------------------------
    is_transform_required = is_beta1 or is_beta2
    # no_transforms_required = (not is_beta1 and not is_beta2)
    no_transform_required = not is_transform_required

    # in coord1
    dx1 = xcg - xref1
    dy1 = ycg - yref1
    dz1 = zcg - zref1

    # in coord2
    dx2 = xref2 - xcg
    dy2 = yref2 - ycg
    dz2 = zref2 - zcg
    ixx_ref, iyy_ref, izz_ref, ixy_ref, ixz_ref, iyz_ref = inertia_ref1

    if no_transform_required:
        # consistent with mass_properties, not CONM2
        dx = dx1**2 - dx2**2
        dy = dy1**2 - dy2**2
        dz = dz1**2 - dz2**2
        ixx2 = ixx_ref - mass * (dy + dz)
        iyy2 = iyy_ref - mass * (dx + dz)
        izz2 = izz_ref - mass * (dx + dy)
        ixy2 = ixy_ref - mass * (dx1 * dy1 - dx2 * dy2)
        ixz2 = ixz_ref - mass * (dx1 * dz1 - dx2 * dz2)
        iyz2 = iyz_ref - mass * (dy1 * dz1 - dy2 * dz2)
        inertia_new = np.array([ixx2, iyy2, izz2, ixy2, ixz2, iyz2])
    else:
        # transform to the cg
        dx = dx1**2
        dy = dy1**2
        dz = dz1**2
        ixx_cg = ixx_ref - mass * (dy + dz)
        iyy_cg = iyy_ref - mass * (dx + dz)
        izz_cg = izz_ref - mass * (dx + dy)
        ixy_cg = ixy_ref - mass * (dx1 * dy1)
        ixz_cg = ixz_ref - mass * (dx1 * dz1)
        iyz_cg = iyz_ref - mass * (dy1 * dz1)
        icg1 = np.array(
            [
                [ixx_cg, ixy_cg, ixz_cg],
                [ixy_cg, iyy_cg, iyz_cg],
                [ixz_cg, iyz_cg, izz_cg],
            ]
        )
        assert icg1.shape == (3, 3), icg1.shape

        # now rotate into the basic frame
        icg0 = icg1
        if is_beta1:
            # in coord1
            # beta is global to local
            print(beta1.shape, icg1.shape)
            icg0 = beta1.T @ icg1 @ beta1
            raise RuntimeError(f"coord1 is not supported; icg0={str(icg0)}")

        if is_beta2:
            # print(beta2.shape, icg0.shape)
            icg2 = beta2 @ icg0 @ beta2.T
            dx = dx2**2
            dy = dy2**2
            dz = dz2**2
            ixx2 = icg2[0, 0] + mass * (dy + dz)
            iyy2 = icg2[1, 1] + mass * (dx + dz)
            izz2 = icg2[2, 2] + mass * (dx + dy)
            ixy2 = icg2[0, 1] + mass * (dx2 * dy2)
            ixz2 = icg2[0, 2] + mass * (dx2 * dz2)
            iyz2 = icg2[1, 2] + mass * (dy2 * dz2)
            inertia_new = np.array([ixx2, iyy2, izz2, ixy2, ixz2, iyz2])
        else:
            inertia_new = np.array(
                [icg0[0, 0], icg0[1, 1], icg0[2, 2], icg0[0, 1], icg0[0, 2], icg0[1, 2]]
            )
    # print('  Iref = %s' % str(I_ref))
    # print('  Inew = %s' % str(inertia_new))
    return inertia_new


# def mass_inertia_to_array(Ixx: float, Iyy: float, Izz: float,
#                           Ixy: float, Ixz: float, Iyz: float) -> np.ndarray:
#     inertia = np.array([Ixx, Iyy, Izz, Ixy, Ixz, Iyz])
#     return inertia

# def mass_inertia_from_array(inertia: np.ndaray) -> tuple[float, float, float,
#                                                          float, float, float]:
#     Ixx, Iyy, Izz, Ixy, Ixz, Iyz = inertia
#     return Ixx, Iyy, Izz, Ixy, Ixz, Iyz


def _mass_properties_elements_init(
    model: BDF, element_ids: int | list[int], mass_ids: int | list[int]
) -> tuple[list[int], list[int], list[int], list[int]]:
    """helper method

    For both element_ids and mass_ids: None means "all", [] means "none".

    Returns element_ids, elements, mass_ids, masses
    """
    # if neither element_id nor mass_ids are specified, use everything
    if isinstance(element_ids, integer_types):
        element_ids = [element_ids]
    if isinstance(mass_ids, integer_types):
        mass_ids = [mass_ids]

    if element_ids is None and mass_ids is None:
        elements = model.elements.values()
        masses = model.masses.values()
        element_ids = [elem.eid for elem in elements]
        mass_ids = [elem.eid for elem in masses]

    # if either element_id or mass_ids are specified and the other is not,
    # None means "all" for that category, [] means "none"
    else:
        if element_ids is None:
            elements = list(model.elements.values())
            element_ids = [elem.eid for elem in elements]
        elif len(element_ids) == 0:
            elements = []
        else:
            assert len(model.elements) > 0
            elements = [element for eid, element in model.elements.items() if eid in element_ids]

        if mass_ids is None:
            masses = list(model.masses.values())
            mass_ids = [mass.eid for mass in masses]
        elif len(mass_ids) == 0:
            masses = []
        else:
            assert len(model.masses) > 0
            masses = [mass for eid, mass in model.masses.items() if eid in mass_ids]
    assert element_ids is not None, element_ids
    assert mass_ids is not None, mass_ids
    return element_ids, elements, mass_ids, masses


def mass_properties(
    model: BDF,
    element_ids: Optional[list[int]] = None,
    mass_ids: Optional[list[int]] = None,
    reference_point: Optional[np.ndarray] = None,
    sym_axis: str = "",
    scale: Optional[float] = None,
    inertia_reference: str = "cg",):
    """
    Calculates mass properties in the global system about the
    reference point, while considering WTMASS.

    Parameters
    ----------
    model : BDF()
        a BDF object
    element_ids : list[int]; ndarray
        the element ids to consider
    mass_ids : list[int]; ndarray
        the mass ids to consider
    reference_point : (3, ) ndarray; default = <0,0,0>.
        an array that defines the origin of the frame.
    inertia_reference : str; default='cg'
        'cg' : inertia is taken about the cg
        'ref' : inertia is about the reference point
    sym_axis : str; default=''
        'yz', 'xz', 'xy'
    scale : float; default=WTMASS
        scales weight to mass (1/g)
        overwrites PARAM,WTMASS

    Returns
    -------
    mass : float
        the mass of the model; wtmass is considered
    cg : (3, ) float ndarray
        the cg of the model as an array.
    I : (6, ) float ndarray
        moment of inertia array([Ixx, Iyy, Izz, Ixy, Ixz, Iyz]); wtmass is considered

    .. note:: Inertia matches FEMAP. Put negative signs on the cross terms when
              forming an inertia matrix.

    .. seealso:: model.mass_properties

    """
    scale = _check_scale(scale)
    coord1 = model.coords[0]
    reference_xyz, coord2, is_cg = _update_reference_point(
        model, reference_point, inertia_reference
    )
    del reference_point
    element_ids, elements, mass_ids, masses = _mass_properties_elements_init(
        model, element_ids, mass_ids
    )
    mass_list, cg_list, inertia_list, mass, cg, inertia = _mass_properties(
        model, elements, masses, reference_xyz, is_cg, coord1, coord2
    )

    if CHECK_MASS and len(mass_list):
        sum_mass_list = sum(mass_list)
        if not np.allclose(sum_mass_list, mass):
            raise RuntimeError(f"mass={mass} sum(mass_list)={sum_mass_list}")
    del mass_list, cg_list, inertia_list
    mass, cg, inertia = _apply_mass_symmetry(model, sym_axis, scale, mass, cg, inertia,
                                            is_cg=is_cg)
    return mass, cg, inertia


def _update_reference_point(
    model: BDF, reference_point: np.ndarray, inertia_reference: str = "cg"
) -> tuple[np.ndarray, CORD2R, bool]:
    """helper method for handling reference point"""
    inertia_reference = inertia_reference.lower()
    if inertia_reference == "cg":
        is_cg = True  # nastran-style inertia is always about the cg
    elif inertia_reference == "ref":
        is_cg = False  # inertia is about the reference point
    else:
        raise ValueError("inertia_reference=%r and must be 'cg' or 'ref'" % inertia_reference)

    coord = model.coords[0]
    if reference_point is None:
        reference_xyz = np.array([0.0, 0.0, 0.0])
    elif isinstance(reference_point, integer_types):
        nid_ref = model.nodes[reference_point]
        reference_xyz = nid_ref.get_position()
        coord = nid_ref.cd_ref
        assert coord is not None, nid_ref.get_stats()
        assert coord.type in {"CORD1R", "CORD2R"}, coord
    else:
        # TODO: this method doesn't support coord
        reference_xyz = np.asarray(reference_point, dtype="float64")
        if len(reference_xyz.shape) != 1 or len(reference_xyz) != 3:
            msg = (
                "reference_point=%r and must be None, "
                "a list of 3 floats, or an integer (node id)" % reference_point
            )
            raise ValueError(msg)
    return reference_xyz, coord, is_cg


def mass_properties_no_xref(
    model,
    element_ids=None,
    mass_ids=None,
    reference_point=None,
    sym_axis: str = "",
    scale: Optional[float]=None,
    inertia_reference="cg",):
    """
    Calculates mass properties without cross-referencing the model.

    .. see:: mass_properties

    """
    scale = _check_scale(scale)
    coord1 = model.coords[0]
    reference_xyz, coord2, is_cg = _update_reference_point(
        model, reference_point, inertia_reference
    )
    del reference_point
    element_ids, elements, mass_ids, masses = _mass_properties_elements_init(
        model, element_ids, mass_ids
    )
    # nelements = len(elements) + len(masses)

    mass, cg, inertia = _mass_properties_no_xref(
        model, elements, masses, reference_xyz, is_cg, coord1, coord2
    )

    # sum_mass_list = sum(mass_list)
    # if not np.allclose(sum_mass_list, mass):
    #     raise RuntimeError(f'mass={mass} sum(mass_list)={sum_mass_list}')
    # del mass_list, cg_list, inertia_list

    mass, cg, inertia = _apply_mass_symmetry(model, sym_axis, scale, mass, cg, inertia,
                                            is_cg=is_cg)
    return mass, cg, inertia


def _mass_properties(
    model: BDF,
    elements: list[Element],
    masses: list[Element],
    reference_xyz: np.ndarray,
    is_cg: bool,
    coord1: CORD2R,
    coord2: CORD2R,
) -> tuple[list[float], list[np.ndarray], list[np.ndarray], float, np.ndarray, np.ndarray]:
    """helper method for ``mass_properties``"""
    mass_list = []
    cg_list = []
    inertia_list = []
    mass = 0.0
    cg = np.array([0.0, 0.0, 0.0])
    inertia = np.zeros(6)

    # pre-compute node positions once
    xyz = {}
    for nid, node in model.nodes.items():
        xyz[nid] = node.get_position()

    # vectorized path for shell elements (CQUAD4, CTRIA3, etc.)
    mass, cg, inertia = _mass_properties_shells_vectorized(
        model, elements, xyz, reference_xyz, mass, cg, inertia, mass_list, cg_list, inertia_list
    )

    # vectorized path for line elements (CROD, CONROD, CBAR)
    mass, cg, inertia = _mass_properties_lines_vectorized(
        elements, xyz, reference_xyz, mass, cg, inertia, mass_list, cg_list, inertia_list
    )

    # handle remaining elements (CBEAM, CONM2, solids, etc.)
    no_mass = copy.deepcopy(NO_MASS)
    no_mass.add("CWELD")  # TODO: not sure
    shell_types = {"CQUAD4", "CQUAD8", "CQUADR", "CTRIA3", "CTRIA6", "CTRIAR"}
    line_types = {"CROD", "CONROD", "CBAR", "CTUBE"}
    # elements with a self-inertia tensor (CBEND: exact curved-beam integral)
    mass_inertia = {"CONM2", "CBEND"}
    batch_centroids = []
    batch_masses = []
    for elements_pack in (elements, masses):
        for element in elements_pack:
            if element.type in shell_types or element.type in line_types:
                continue
            if element.type == "CBEAM":
                mass = _get_cbeam_mass_no_nsm(
                    model,
                    element,
                    mass,
                    cg,
                    inertia,
                    mass_list,
                    cg_list,
                    inertia_list,
                    reference_xyz,
                )
                continue
            if element.type in mass_inertia:
                centroid, massi, dinertia = element.centroid_mass_inertia()
                # dinertia is the CONM2 tensor (QRG CONM2 remark 5: card I21 = int(rho x1 x2 dV),
                # matrix term = -I21).  The packed [Ixx, Iyy, Izz, Ixy, Ixz, Iyz] uses the
                # positive integrals (same as the point-mass sum(m*dx*dy) terms), so negate.
                di_list = [
                    dinertia[0][0],
                    dinertia[1][1],
                    dinertia[2][2],
                    -dinertia[0][1],
                    -dinertia[0][2],
                    -dinertia[1][2],
                ]

                # this is broken into mr^2 and self-inertia
                mass = increment_inertia(
                    centroid,
                    reference_xyz,
                    massi,
                    mass,
                    cg,
                    inertia,
                    mass_list,
                    cg_list,
                    inertia_list,
                )
                mass_list.append(0.0)
                cg_list.append(centroid - reference_xyz)
                inertia_list.append(di_list)
                # add in place: a list here makes a later `inertia += dinertia`
                # (CBEAM) extend the list instead of summing
                inertia += np.array(di_list)
                continue

            if hasattr(element, "centroid_mass"):
                centroid, massi = element.centroid_mass()
            else:
                try:
                    centroid = element.center_of_mass()
                except AttributeError:
                    if element.type in no_mass:
                        continue
                    model.log.error(element.rstrip())
                    raise

                try:
                    massi = element.Mass()
                except Exception:
                    if element.type in no_mass:
                        continue
                    # PLPLANE
                    if element.pid_ref.type == "PSHELL":
                        model.log.warning(
                            "centroid=%s reference_xyz=%s type(reference_xyz)=%s"
                            % (centroid, reference_xyz, type(reference_xyz))
                        )
                        raise
                    model.log.warning(
                        "could not get the inertia for element/property\n%s%s"
                        % (element, element.pid_ref)
                    )
                    continue
            if massi != 0.0:
                batch_centroids.append(centroid)
                batch_masses.append(massi)

    inertia = np.array(inertia)
    if batch_centroids:
        mass, cg, inertia = _accumulate_vectorized(
            np.array(batch_centroids),
            np.array(batch_masses),
            reference_xyz,
            mass,
            cg,
            inertia,
            mass_list,
            cg_list,
            inertia_list,
        )

    if mass:
        cg /= mass

    # only transform if we're calculating the inertia about the cg
    if is_cg:
        xyz_ref = reference_xyz
        xyz_ref2 = cg
        inertia = transform_inertia(
            mass, cg, xyz_ref, xyz_ref2, inertia, coord1=coord1, coord2=coord2
        )
    return mass_list, cg_list, inertia_list, mass, cg, inertia


def _get_shell_mpa(element, prop, pid_cache: dict[int, tuple]) -> float:
    """Get mass per area for a shell element, accounting for per-element thickness."""
    pid = element.pid
    if prop.type == "PSHELL":
        if pid not in pid_cache:
            pid_cache[pid] = (prop.nsm, prop.Rho(), prop.Thickness())
        nsm, rho, ti = pid_cache[pid]

        # check for per-element thickness override
        has_override = False
        t = None
        if element.type in ("CQUAD4", "CQUAD8", "CQUADR"):
            if (
                element.T1 is not None
                or element.T2 is not None
                or element.T3 is not None
                or element.T4 is not None
            ):
                has_override = True
                tflag = element.tflag
                if tflag == 0:
                    t1 = ti if element.T1 is None else element.T1
                    t2 = ti if element.T2 is None else element.T2
                    t3 = ti if element.T3 is None else element.T3
                    t4 = ti if element.T4 is None else element.T4
                else:
                    t1 = ti if element.T1 is None else element.T1 * ti
                    t2 = ti if element.T2 is None else element.T2 * ti
                    t3 = ti if element.T3 is None else element.T3 * ti
                    t4 = ti if element.T4 is None else element.T4 * ti
                t = (t1 + t2 + t3 + t4) / 4.0
        elif element.type in ("CTRIA3", "CTRIA6", "CTRIAR"):
            if element.T1 is not None or element.T2 is not None or element.T3 is not None:
                has_override = True
                tflag = element.tflag
                if tflag == 0:
                    t1 = ti if element.T1 is None else element.T1
                    t2 = ti if element.T2 is None else element.T2
                    t3 = ti if element.T3 is None else element.T3
                else:
                    t1 = ti if element.T1 is None else element.T1 * ti
                    t2 = ti if element.T2 is None else element.T2 * ti
                    t3 = ti if element.T3 is None else element.T3 * ti
                t = (t1 + t2 + t3) / 3.0

        if has_override:
            return nsm + rho * t
        return nsm + rho * ti
    elif prop.type in ("PCOMP", "PCOMPG"):
        if pid not in pid_cache:
            pid_cache[pid] = (prop.get_mass_per_area(),)
        return pid_cache[pid][0]
    elif prop.type in ("PLPLANE", "PPLANE", "PMIC"):
        return 0.0
    else:
        raise NotImplementedError(prop.type)


def _mass_properties_shells_vectorized(
    model: BDF,
    elements: list[Element],
    xyz: dict[int, np.ndarray],
    reference_xyz: np.ndarray,
    mass: float,
    cg: np.ndarray,
    inertia: np.ndarray,
    mass_list: list[float],
    cg_list: list[np.ndarray],
    inertia_list: list[np.ndarray],
) -> tuple[float, np.ndarray, np.ndarray]:
    """Vectorized mass properties for CQUAD4/CTRIA3 shell elements."""
    quad_types = {"CQUAD4", "CQUAD8", "CQUADR"}
    tri_types = {"CTRIA3", "CTRIA6", "CTRIAR"}

    # cache property data per pid
    pid_cache: dict[int, tuple] = {}

    # collect quad node arrays
    quad_n1 = []
    quad_n2 = []
    quad_n3 = []
    quad_n4 = []
    quad_mpa = []

    # collect tri node arrays
    tri_n1 = []
    tri_n2 = []
    tri_n3 = []
    tri_mpa = []

    for element in elements:
        if element.type in quad_types:
            prop = element.pid_ref
            mpa = _get_shell_mpa(element, prop, pid_cache)
            if mpa == 0.0:
                continue
            nids = element.nodes[:4]
            quad_n1.append(xyz[nids[0]])
            quad_n2.append(xyz[nids[1]])
            quad_n3.append(xyz[nids[2]])
            quad_n4.append(xyz[nids[3]])
            quad_mpa.append(mpa)
        elif element.type in tri_types:
            prop = element.pid_ref
            mpa = _get_shell_mpa(element, prop, pid_cache)
            if mpa == 0.0:
                continue
            nids = element.nodes[:3]
            tri_n1.append(xyz[nids[0]])
            tri_n2.append(xyz[nids[1]])
            tri_n3.append(xyz[nids[2]])
            tri_mpa.append(mpa)

    # vectorized quad computation
    if quad_n1:
        p1 = np.array(quad_n1)
        p2 = np.array(quad_n2)
        p3 = np.array(quad_n3)
        p4 = np.array(quad_n4)
        mpa_arr = np.array(quad_mpa)

        centroids = (p1 + p2 + p3 + p4) * 0.25
        areas = 0.5 * np.linalg.norm(np.cross(p3 - p1, p4 - p2), axis=1)
        masses_arr = areas * mpa_arr

        mass, cg, inertia = _accumulate_vectorized(
            centroids,
            masses_arr,
            reference_xyz,
            mass,
            cg,
            inertia,
            mass_list,
            cg_list,
            inertia_list,
        )

    # vectorized tri computation
    if tri_n1:
        p1 = np.array(tri_n1)
        p2 = np.array(tri_n2)
        p3 = np.array(tri_n3)
        mpa_arr = np.array(tri_mpa)

        centroids = (p1 + p2 + p3) / 3.0
        areas = 0.5 * np.linalg.norm(np.cross(p1 - p2, p1 - p3), axis=1)
        masses_arr = areas * mpa_arr

        mass, cg, inertia = _accumulate_vectorized(
            centroids,
            masses_arr,
            reference_xyz,
            mass,
            cg,
            inertia,
            mass_list,
            cg_list,
            inertia_list,
        )

    return mass, cg, inertia


def _mass_properties_lines_vectorized(
    elements: list[Any],
    xyz: dict[int, np.ndarray],
    reference_xyz: np.ndarray,
    mass: float,
    cg: np.ndarray,
    inertia: np.ndarray,
    mass_list: list[float],
    cg_list: list[np.ndarray],
    inertia_list: list[np.ndarray],
) -> tuple[float, np.ndarray, np.ndarray]:
    """Vectorized mass properties for CROD/CONROD/CBAR/CTUBE line elements."""
    line_types = {"CROD", "CONROD", "CBAR", "CTUBE"}
    n1_list = []
    n2_list = []
    mpl_list = []

    for element in elements:
        if element.type not in line_types:
            continue
        n1, n2 = element.node_ids[:2]
        mpl = element.MassPerLength()
        if mpl == 0.0:
            continue
        if element.type == "CBAR":
            # length and mass location between the offset ends (GA + WA, GB + WB)
            p1, p2 = get_bar_end_points(element)
        else:
            p1, p2 = xyz[n1], xyz[n2]
        n1_list.append(p1)
        n2_list.append(p2)
        mpl_list.append(mpl)

    if n1_list:
        p1 = np.array(n1_list)
        p2 = np.array(n2_list)
        mpl_arr = np.array(mpl_list)
        centroids = (p1 + p2) * 0.5
        lengths = np.linalg.norm(p2 - p1, axis=1)
        masses_arr = mpl_arr * lengths
        mass, cg, inertia = _accumulate_vectorized(
            centroids,
            masses_arr,
            reference_xyz,
            mass,
            cg,
            inertia,
            mass_list,
            cg_list,
            inertia_list,
        )
    return mass, cg, inertia


def _accumulate_vectorized(
    centroids: np.ndarray,
    masses_arr: np.ndarray,
    reference_xyz: np.ndarray,
    mass: float,
    cg: np.ndarray,
    inertia: np.ndarray,
    mass_list: list[float],
    cg_list: list[np.ndarray],
    inertia_list: list[np.ndarray],
) -> tuple[float, np.ndarray, np.ndarray]:
    """Accumulate mass/cg/inertia from vectorized element arrays."""
    # filter zero-mass elements
    nonzero = masses_arr != 0.0
    if not np.any(nonzero):
        return mass, cg, inertia
    centroids = centroids[nonzero]
    masses_arr = masses_arr[nonzero]

    # delta from reference
    dx = centroids[:, 0] - reference_xyz[0]
    dy = centroids[:, 1] - reference_xyz[1]
    dz = centroids[:, 2] - reference_xyz[2]

    x2 = dx * dx
    y2 = dy * dy
    z2 = dz * dz

    # accumulate inertia in bulk
    inertia[0] += np.dot(masses_arr, y2 + z2)  # Ixx
    inertia[1] += np.dot(masses_arr, x2 + z2)  # Iyy
    inertia[2] += np.dot(masses_arr, x2 + y2)  # Izz
    inertia[3] += np.dot(masses_arr, dx * dy)  # Ixy
    inertia[4] += np.dot(masses_arr, dx * dz)  # Ixz
    inertia[5] += np.dot(masses_arr, dy * dz)  # Iyz

    # accumulate total mass and cg
    total_mass = masses_arr.sum()
    mass += total_mass
    cg += np.dot(masses_arr, centroids)

    if CHECK_MASS:
        mass_list.extend(masses_arr.tolist())
        cg_list.extend(centroids.tolist())
        for i in range(len(masses_arr)):
            inertia_list.append(
                [
                    masses_arr[i] * (y2[i] + z2[i]),
                    masses_arr[i] * (x2[i] + z2[i]),
                    masses_arr[i] * (x2[i] + y2[i]),
                    masses_arr[i] * dx[i] * dy[i],
                    masses_arr[i] * dx[i] * dz[i],
                    masses_arr[i] * dy[i] * dz[i],
                ]
            )

    return mass, cg, inertia


def _mass_properties_no_xref(
    model: BDF,
    elements: list[int],
    masses: list[int],
    reference_xyz: np.ndarray,
    is_cg: bool,
    coord1: CORD2R,
    coord2: CORD2R,
) -> tuple[float, np.ndarray, np.ndarray]:  # pragma: no cover
    """
    Calculates mass properties in the global system about the
    reference point.

    Parameters
    ----------
    model : BDF()
        a BDF object
    elements : list[int]; ndarray
        the element ids to consider
    masses : list[int]; ndarray
        the mass ids to consider
    reference_xyz : (3, ) ndarray.
        an array that defines the origin of the frame.
    is_cg : bool
        is the reference point the CG

    Returns
    -------
    mass : float
        the mass of the model
    cg : (3, ) float NDARRAY
        the cg of the model as an array.
    inertia : (6, ) float NDARRAY
        moment of inertia array([Ixx, Iyy, Izz, Ixy, Ixz, Iyz])

    .. seealso:: mass_properties(...)

    """
    mass = 0.0
    cg = np.array([0.0, 0.0, 0.0])
    inertia = np.array(
        [
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
        ]
    )
    mass_list = []
    cg_list = []
    inertia_list = []
    for pack in [elements, masses]:
        for element in pack:
            try:
                centroid = element.Centroid_no_xref(model)
            except Exception:
                # continue
                raise

            try:
                massi = element.Mass_no_xref(model)
            except Exception:
                # PLPLANE
                pid_ref = model.Property(element.pid)
                if pid_ref.type == "PSHELL":
                    model.log.warning(
                        "centroid=%s reference_xyz=%s type(reference_point)=%s"
                        % (centroid, reference_xyz, type(reference_xyz))
                    )
                    raise
                model.log.warning(
                    "could not get the inertia for element/property\n%s%s"
                    % (element, element.pid_ref)
                )
                continue

            mass = increment_inertia(
                centroid, reference_xyz, massi, mass, cg, inertia, mass_list, cg_list, inertia_list
            )
            # (x, y, z) = centroid - reference_xyz
            # x2 = x * x
            # y2 = y * y
            # z2 = z * z
            # inertia[0] += massi * (y2 + z2)  # Ixx
            # inertia[1] += massi * (x2 + z2)  # Iyy
            # inertia[2] += massi * (x2 + y2)  # Izz
            # inertia[3] += massi * x * y      # Ixy
            # inertia[4] += massi * x * z      # Ixz
            # inertia[5] += massi * y * z      # Iyz
            # mass += massi
            # cg += massi * centroid

    if mass:
        cg /= mass

    # only transform if we're calculating the inertia about the cg
    if is_cg:
        xyz_ref = reference_xyz
        xyz_ref2 = cg
        inertia = transform_inertia(
            mass, cg, xyz_ref, xyz_ref2, inertia, coord1=coord1, coord2=coord2
        )
    return mass, cg, inertia


def increment_inertia(
    centroidi: np.ndarray,
    reference_xyz: np.ndarray,
    massi: float,
    mass: float,
    mass_cg: np.ndarray,
    inertia: np.ndarray,
    mass_list: list[float],
    cg_list: list[np.ndarray],
    inertia_list: list[np.ndarray],
) -> float:
    """
    helper method

    centroidi: (3,) float np.ndarray
        delta value
    reference_xyz : (3,) float np.ndarray
        origin
    massi : float
        delta value
    mass : float
        total value
    mass_cg: (3,) float np.ndarray
        total value
    inertia: (6,) float np.ndarray
        total value; [Ixx, Iyy, Izz, Ixy, Ixz, Iyz]
    """
    if massi == 0.0:
        return mass
    (x, y, z) = centroidi - reference_xyz
    x2 = x * x
    y2 = y * y
    z2 = z * z
    inertia[0] += massi * (y2 + z2)  # Ixx
    inertia[1] += massi * (x2 + z2)  # Iyy
    inertia[2] += massi * (x2 + y2)  # Izz
    inertia[3] += massi * x * y  # Ixy
    inertia[4] += massi * x * z  # Ixz
    inertia[5] += massi * y * z  # Iyz
    mass += massi
    mass_cg += massi * centroidi
    mass_list.append(massi)
    cg_list.append(centroidi)
    inertiai = [
        massi * (y2 + z2),  # Ixx
        massi * (x2 + z2),  # Iyy
        massi * (x2 + y2),  # Izz
        massi * x * y,  # Ixy
        massi * x * z,  # Ixz
        massi * y * z,  # Iyz
    ]
    inertia_list.append(inertiai)
    if CHECK_MASS:
        sum_mass_list = sum(mass_list)
        if not np.allclose(sum_mass_list, mass):
            cumsum = np.cumsum(mass_list)
            raise RuntimeError(f"mass={mass} sum(mass_list)={sum_mass_list}\ncumsum={cumsum}")
    return mass


def mass_properties_nsm(
    model: BDF,
    element_ids: Optional[list[int]] = None,
    mass_ids: Optional[list[int]] = None,
    nsm_id: Optional[int] = None,
    reference_point: Optional[np.ndarray] = None,
    sym_axis: str = "",
    scale: Optional[float] = None,
    inertia_reference: str = "cg",
    xyz_cid0_dict=None,
    debug: bool = False,
) -> tuple[float, np.ndarray, np.ndarray]:
    """
    Calculates mass properties in the global system about the
    reference point.  Considers NSM, NSM1, NSML, NSML1, and WTMASS.

    Parameters
    ----------
    model : BDF()
        a BDF object
    element_ids : list[int]; (n, ) ndarray, optional
        An array of element ids.
    mass_ids : list[int]; (n, ) ndarray, optional
        An array of mass ids.
    nsm_id : int
        the NSM id to consider
    reference_point : ndarray/int, optional
        type : ndarray
            An array that defines the origin of the frame.
            default = <0,0,0>.
        type : int
            the node id
    sym_axis : str; default=''
        The axis to which the model is symmetric.
        If AERO cards are used, this can be left blank.
        allowed_values = 'no', x', 'y', 'z', 'xy', 'yz', 'xz', 'xyz'
    scale : float; default=wtmass
        The WTMASS scaling value.
        default=None -> PARAM, WTMASS is used
        float > 0.0
    inertia_reference : str; default='cg'
        'cg' : inertia is taken about the cg
        'ref' : inertia is about the reference point
    xyz_cid0_dict : dict[nid] : xyz; default=None -> auto-calculate
        mapping of the node id to the global position
    debug : bool; default=False
        developer debug; may be removed in the future

    Returns
    -------
    mass : float
        The mass of the model; wtmass is considered
    cg : (3,) float ndarray
        The cg of the model
    inertia : (6,) float ndarray
        Moment of inertia array([Ixx, Iyy, Izz, Ixy, Ixz, Iyz]); wtmass is considered

    inertia = mass * centroid * centroid

    .. math:: I_{xx} = m (dy^2 + dz^2)

    .. math:: I_{yz} = -m * dy * dz

    where:

    .. math:: dx = x_{element} - x_{ref}

    .. seealso:: https://en.wikipedia.org/wiki/Moment_of_inertia#Moment_of_inertia_tensor

    .. note::
       This doesn't use the mass matrix formulation like Nastran.
       It assumes m*r^2 is the dominant term.
       If you're trying to get the mass of a single element, it
       will be wrong, but for real models will be correct.

    Examples
    --------
    **mass properties of entire structure**

    >>> mass, cg, inertia = mass_properties(model)
    >>> Ixx, Iyy, Izz, Ixy, Ixz, Iyz = inertia

    **mass properties of model based on Property ID**
    >>> pids = list(model.properties.keys())
    >>> pid_eids = model.get_element_ids_dict_with_pids(pids)
    >>> for pid, eids in sorted(pid_eids.items()):
    >>>     mass, cg, inertia = mass_properties(model, element_ids=eids)

    Warnings
    --------
     - Splitting NSM regions results in an incorrect mass.
     - If eids are requested, but don't exist, no warning is thrown.
       Decide if this is the desired behavior.
     - If the NSMx ALL option is used, the mass from all elements
       will be considered, even if not included in the element set

    """
    scale = _check_scale(scale)
    # TODO: check CG for F:\work\pyNastran\examples\Dropbox\move_tpl\ac11102g.bdf
    coord1 = model.coords[0]
    reference_xyz, coord2, is_cg = _update_reference_point(
        model, reference_point, inertia_reference
    )
    del reference_point

    xyz = _get_xyz_cid0_dict(model, xyz_cid0_dict)
    element_ids, unused_elements, mass_ids, unused_masses = _mass_properties_elements_init(
        model, element_ids, mass_ids
    )

    mass = 0.0
    cg = np.array([0.0, 0.0, 0.0])
    inertia = np.zeros(6)
    mass_list = []
    cg_list = []
    inertia_list = []

    idtype = model._upcast_int_dtype(dtype="int32")
    eids_list = list(model.elements.keys())
    all_eids = np.array(eids_list, dtype=idtype)
    all_eids.sort()

    all_mass_ids = np.array(list(model.masses.keys()), dtype=idtype)
    all_mass_ids.sort()

    # element_nsms, property_nsms = _get_nsm_data(model, nsm_id, debug=debug)
    # def increment_inertia0(centroid, reference_xyz, massi,
    #                        mass, cg, inertia):
    #     """helper method"""
    #     (x, y, z) = centroid - reference_point
    #     mass += massi
    #     cg += massi * centroid
    #     return mass

    etypes_skipped: set[str] = set()
    area_eids_pids: dict[str, list[tuple[int, int]]] = defaultdict(list)
    nsm_centroids_area: dict[str, list[np.ndarray]] = defaultdict(list)
    areas: dict[str, list[float]] = defaultdict(list)

    length_eids_pids: dict[str, list[tuple[int, int]]] = defaultdict(list)
    nsm_centroids_length: dict[str, list[np.ndarray]] = defaultdict(list)
    lengths: dict[str, list[float]] = defaultdict(list)

    no_mass = copy.deepcopy(NO_MASS)
    no_mass.add("CWELD")
    type_to_id_map = cast(dict[str, list[int]], model._type_to_id_map)
    for etype, eids in type_to_id_map.items():
        # assert isinstance(eids, list), f'etype={etype} eids={eids} type={type(eids)}'
        if etype in no_mass or len(eids) == 0:
            continue
        # assert isinstance(eids, list), 'etype=%r eids=%s'%  (etype, eids)
        mass, cg, inertia = _get_mass_nsm(
            model,
            element_ids,
            mass_ids,
            all_eids,
            all_mass_ids,
            etypes_skipped,
            etype,
            eids,
            xyz,
            length_eids_pids,
            nsm_centroids_length,
            lengths,
            area_eids_pids,
            nsm_centroids_area,
            areas,
            mass,
            cg,
            inertia,
            mass_list,
            cg_list,
            inertia_list,
            reference_xyz,
        )

    model_eids = np.array(eids_list, dtype=idtype)
    model_pids = np.array(list(model.properties.keys()), dtype=idtype)
    if debug:  # pragma: no cover
        model.log.debug("model_pids = %s" % model_pids)

    element_ids_set = set(element_ids)
    mass = _apply_nsm(
        model,
        nsm_id,
        model_eids,
        model_pids,
        area_eids_pids,
        areas,
        nsm_centroids_area,
        length_eids_pids,
        lengths,
        nsm_centroids_length,
        mass,
        cg,
        inertia,
        mass_list,
        cg_list,
        inertia_list,
        reference_xyz,
        element_ids_set=element_ids_set,
        debug=debug,
    )
    assert mass is not None, mass

    if CHECK_MASS and len(mass_list):
        sum_mass_list = sum(mass_list)
        if not np.allclose(sum_mass_list, mass):
            cumsum = np.cumsum(mass_list)
            raise RuntimeError(f"mass={mass} sum(mass_list)={sum_mass_list}\ncumsum={cumsum}")
    del mass_list, cg_list, inertia_list

    if mass:
        cg /= mass
    # ixx, iyy, izz, ixy, ixz, iyz = inertia

    # only transform if we're calculating the inertia about the cg
    if is_cg:
        xyz_ref = reference_xyz
        xyz_ref2 = cg
        inertia = transform_inertia(
            mass,
            cg,
            xyz_ref,
            xyz_ref2,
            inertia,
            coord1=coord1,
            coord2=coord2,
        )

    mass, cg, inertia = _apply_mass_symmetry(model, sym_axis, scale, mass, cg, inertia,
                                            is_cg=is_cg)
    return mass, cg, inertia


def _get_xyz_cid0_dict(
    model: BDF,
    xyz_cid0_dict: Optional[dict[int, np.ndarray]],
) -> dict[int, np.ndarray]:
    """gets the nodal positions as a dictionary"""
    if xyz_cid0_dict is None:
        xyz = {}
        for nid, node in model.nodes.items():
            xyz[nid] = node.get_position()
    else:
        xyz = xyz_cid0_dict
    return xyz


def _get_nid_xyzcid0(model: BDF) -> tuple[np.ndarray, np.ndarray]:
    out = model.get_xyz_in_coord_array(cid=0, fdtype="float64", idtype="int32")
    nid_cp_cd, xyz_cid0, unused_xyz_cp, unused_icd_transform, unused_icp_transform = out
    all_nids = nid_cp_cd[:, 0]
    return all_nids, xyz_cid0


def get_sub_eids(all_eids: np.ndarray, eids: list[int], etype: str) -> np.ndarray:
    """supports limiting the element/mass ids"""
    eids_ = np.array(eids)
    ieids = np.searchsorted(all_eids, eids_)
    try:
        eids2 = eids_[all_eids[ieids] == eids_]
    except IndexError:
        print(etype, all_eids, ieids, eids_)
        raise
    return eids2


def _get_mass_nsm(
    model: BDF,
    element_ids: list[int],
    mass_ids: list[int],
    all_eids: np.ndarray,
    all_mass_ids: np.ndarray,
    etypes_skipped: set[str],
    etype: str,
    eids: list[int],
    xyz: dict[int, np.ndarray],
    # length
    length_eids_pids: dict[str, list[tuple[int, int]]],
    nsm_centroids_length: dict[str, list[np.ndarray]],
    lengths: dict[str, list[float]],
    # area
    area_eids_pids: dict[str, list[tuple[int, int]]],
    nsm_centroids_area: dict[str, list[np.ndarray]],
    areas: dict[str, list[float]],
    # other
    mass: float,
    cg: np.ndarray,
    inertia: np.ndarray,
    mass_list: list[float],
    cg_list: list[np.ndarray],
    inertia_list: list[np.ndarray],
    reference_xyz: np.ndarray,
) -> tuple[float, np.ndarray, np.ndarray]:
    """helper method for ``mass_properties_nsm``"""
    element_ids_set = set(element_ids)
    mass_ids_set = set(mass_ids)
    # print(f'etype={etype}; mass0={mass}; masses0={mass_list}')
    if etype in {"CROD", "CONROD"}:
        eids2 = get_sub_eids(all_eids, eids, etype)
        for eid in eids2:
            elem = model.elements[eid]
            n1, n2 = elem.node_ids
            length = np.linalg.norm(xyz[n2] - xyz[n1])
            centroid = (xyz[n1] + xyz[n2]) / 2.0
            mpl = elem.MassPerLength()
            if elem.type == "CONROD":
                # nsm = property_nsms[nsm_id]['CONROD'][eid] + element_nsms[nsm_id][eid]
                length_eids_pids["CONROD"].append((eid, -42))  # faked number
                lengths["CONROD"].append(length)
                nsm_centroids_length["CONROD"].append(centroid)
            else:
                pid = elem.pid
                # nsm = property_nsms[nsm_id]['PROD'][pid] + element_nsms[nsm_id][eid]
                length_eids_pids["PROD"].append((eid, pid))
                nsm_centroids_length["PROD"].append(centroid)
                lengths["PROD"].append(length)
            # m = (mpl + nsm) * length
            massi = mpl * length
            # if massi != elem.Mass():  # pragma: no cover
            # msg = 'mass_new=%s mass_old=%s\n%s' % (massi, elem.Mass(), str(elem))
            # raise RuntimeError(msg)
            if eid in element_ids_set:
                mass = increment_inertia(
                    centroid,
                    reference_xyz,
                    massi,
                    mass,
                    cg,
                    inertia,
                    mass_list,
                    cg_list,
                    inertia_list,
                )
    elif etype == "CTUBE":
        eids2 = get_sub_eids(all_eids, eids, etype)
        for eid in eids2:
            elem = model.elements[eid]
            pid = elem.pid
            n1, n2 = elem.node_ids
            length = np.linalg.norm(xyz[n2] - xyz[n1])
            centroid = (xyz[n1] + xyz[n2]) / 2.0
            mpl = elem.pid_ref.MassPerLength()
            length_eids_pids["PTUBE"].append((eid, pid))
            lengths["PTUBE"].append(length)
            # nsm = property_nsms[nsm_id]['PTUBE'][pid] + element_nsms[nsm_id][eid]
            # m = (mpl + nsm) * length
            massi = mpl * length
            # if massi != elem.Mass():  # pragma: no cover
            # msg = 'mass_new=%s mass_old=%s\n%s' % (massi, elem.Mass(), str(elem))
            # raise RuntimeError(msg)
            if eid in element_ids_set:
                mass = increment_inertia(
                    centroid,
                    reference_xyz,
                    massi,
                    mass,
                    cg,
                    inertia,
                    mass_list,
                    cg_list,
                    inertia_list,
                )
    elif etype == "CBAR":
        mass = _get_cbar_mass(
            model,
            xyz,
            element_ids_set,
            all_eids,
            length_eids_pids,
            lengths,
            nsm_centroids_length,
            eids,
            mass,
            cg,
            inertia,
            mass_list,
            cg_list,
            inertia_list,
            reference_xyz,
        )

    elif etype == "CBEAM":
        mass = _get_cbeam_mass(
            model,
            xyz,
            element_ids_set,
            all_eids,
            length_eids_pids,
            lengths,
            nsm_centroids_length,
            eids,
            mass,
            cg,
            inertia,
            mass_list,
            cg_list,
            inertia_list,
            reference_xyz,
        )

    elif etype in {"CTRIA3", "CTRIA6", "CTRIAR"}:
        mass = _get_tri_mass(
            model,
            xyz,
            element_ids_set,
            all_eids,
            area_eids_pids,
            areas,
            nsm_centroids_area,
            eids,
            mass,
            cg,
            inertia,
            mass_list,
            cg_list,
            inertia_list,
            reference_xyz,
        )

    elif etype in {"CQUAD4", "CQUAD8", "CQUADR"}:
        mass = _get_quad_mass(
            model,
            xyz,
            element_ids_set,
            all_eids,
            area_eids_pids,
            areas,
            nsm_centroids_area,
            eids,
            mass,
            cg,
            inertia,
            mass_list,
            cg_list,
            inertia_list,
            reference_xyz,
        )

    elif etype == "CQUAD":
        eids2 = get_sub_eids(all_eids, eids, etype)
        for eid in eids2:
            elem = model.elements[eid]
            n1, n2, n3, n4 = elem.node_ids[:4]
            prop = elem.pid_ref
            centroid = (xyz[n1] + xyz[n2] + xyz[n3] + xyz[n4]) / 4.0
            area = 0.5 * np.linalg.norm(np.cross(xyz[n3] - xyz[n1], xyz[n4] - xyz[n2]))

            if prop.type == "PSHELL":
                t = prop.Thickness()
                mpa = prop.nsm + prop.Rho() * t
            elif prop.type in ["PCOMP", "PCOMPG"]:
                mpa = prop.get_mass_per_area()
            elif prop.type == "PLPLANE":
                continue
                # raise NotImplementedError(prop.type)
            else:
                raise NotImplementedError(prop.type)
            massi = area * mpa
            if CHECK_MASS and (
                massi != elem.Mass() or not np.array_equal(centroid, elem.Centroid())
            ):  # pragma: no cover
                msg = "mass_new=%s mass_old=%s\n" % (massi, elem.Mass())
                msg += "centroid_new=%s centroid_old=%s\n%s" % (
                    str(centroid),
                    str(elem.Centroid()),
                    str(elem),
                )
                raise RuntimeError(msg)
            if eid in element_ids_set:
                mass = increment_inertia(
                    centroid,
                    reference_xyz,
                    massi,
                    mass,
                    cg,
                    inertia,
                    mass_list,
                    cg_list,
                    inertia_list,
                )

    elif etype == "CSHEAR":
        mass = _get_cshear_mass(
            model,
            xyz,
            element_ids_set,
            all_eids,
            area_eids_pids,
            areas,
            nsm_centroids_area,
            eids,
            mass,
            cg,
            inertia,
            mass_list,
            cg_list,
            inertia_list,
            reference_xyz,
            etype,
        )

    elif etype == "CONM2":
        eids2 = get_sub_eids(all_mass_ids, eids, etype)
        for eid in eids2:
            elem = model.masses[eid]
            centroid, massi, dinertia = elem.centroid_mass_inertia()
            # dinertia is the CONM2 tensor (QRG CONM2 remark 5: card I21 = int(rho x1 x2 dV),
            # matrix term = -I21).  The packed [Ixx, Iyy, Izz, Ixy, Ixz, Iyz] uses the
            # positive integrals (same as the point-mass sum(m*dx*dy) terms), so negate.
            di_list = [
                dinertia[0][0],
                dinertia[1][1],
                dinertia[2][2],
                -dinertia[0][1],
                -dinertia[0][2],
                -dinertia[1][2],
            ]
            if eid in mass_ids_set:
                mass = increment_inertia(
                    centroid,
                    reference_xyz,
                    massi,
                    mass,
                    cg,
                    inertia,
                    mass_list,
                    cg_list,
                    inertia_list,
                )
                # inertia isn't added twice, we have an extra bit;
                # keep an ndarray (a list breaks inertia *= scale)
                inertia = np.asarray(inertia, dtype="float64") + di_list
                mass_list.append(0.0)
                cg_list.append(centroid)
                inertia_list.append(di_list)

    elif etype in {"CONM1", "CMASS1", "CMASS2", "CMASS3", "CMASS4"}:
        eids2 = get_sub_eids(all_mass_ids, eids, etype)
        for eid in eids2:
            elem = model.masses[eid]
            massi = elem.Mass()
            centroid = elem.Centroid()
            if eid in mass_ids_set:
                mass = increment_inertia(
                    centroid,
                    reference_xyz,
                    massi,
                    mass,
                    cg,
                    inertia,
                    mass_list,
                    cg_list,
                    inertia_list,
                )
    elif etype == "CTETRA":
        eids2 = get_sub_eids(all_eids, eids, etype)
        for eid in eids2:
            elem = model.elements[eid]
            n1, n2, n3, n4 = elem.node_ids[:4]
            centroid = (xyz[n1] + xyz[n2] + xyz[n3] + xyz[n4]) / 4.0
            # V = -np.dot(n1 - n4, np.cross(n2 - n4, n3 - n4)) / 6.
            volume = (
                -np.dot(xyz[n1] - xyz[n4], np.cross(xyz[n2] - xyz[n4], xyz[n3] - xyz[n4])) / 6.0
            )
            massi = elem.Rho() * volume
            # if massi != elem.Mass() or not np.array_equal(centroid, elem.Centroid()):  # pragma: no cover
            #     msg = 'mass_new=%s mass_old=%s\n' % (massi, elem.Mass())
            #     msg += 'centroid_new=%s centroid_old=%s\n%s' % (
            #         str(centroid), str(elem.Centroid()), str(elem))
            #     raise RuntimeError(msg)
            if eid in element_ids_set:
                mass = increment_inertia(
                    centroid,
                    reference_xyz,
                    massi,
                    mass,
                    cg,
                    inertia,
                    mass_list,
                    cg_list,
                    inertia_list,
                )

    elif etype == "CPYRAM":
        eids2 = get_sub_eids(all_eids, eids, etype)
        for eid in eids2:
            elem = model.elements[eid]
            n1, n2, n3, n4, n5 = elem.node_ids[:5]
            centroid1 = (xyz[n1] + xyz[n2] + xyz[n3] + xyz[n4]) / 4.0
            area1 = 0.5 * np.linalg.norm(np.cross(xyz[n3] - xyz[n1], xyz[n4] - xyz[n2]))
            centroid5 = xyz[n5]

            # V = (l * w) * h / 3
            # V = A * h / 3
            centroid = (centroid1 + centroid5) / 2.0

            # (n1, n2, n3, n4, n5) = self.get_node_positions()
            # area1, c1 = area_centroid(n1, n2, n3, n4)
            # volume = area1 / 3. * np.linalg.norm(c1 - n5)
            volume = area1 / 3.0 * np.linalg.norm(centroid1 - centroid5)
            massi = elem.Rho() * volume
            if CHECK_MASS and (
                massi != elem.Mass() or not np.array_equal(centroid, elem.Centroid())
            ):  # pragma: no cover
                msg = "mass_new=%s mass_old=%s\n" % (massi, elem.Mass())
                msg += "centroid_new=%s centroid_old=%s\n%s" % (
                    str(centroid),
                    str(elem.Centroid()),
                    str(elem),
                )
                raise RuntimeError(msg)
            # print('*eid=%s type=%s mass=%s rho=%s V=%s' % (
            # elem.eid, 'CPYRAM', massi, elem.Rho(), volume))
            if eid in element_ids_set:
                mass = increment_inertia(
                    centroid,
                    reference_xyz,
                    massi,
                    mass,
                    cg,
                    inertia,
                    mass_list,
                    cg_list,
                    inertia_list,
                )

    elif etype == "CPENTA":
        eids2 = get_sub_eids(all_eids, eids, etype)
        for eid in eids2:
            elem = model.elements[eid]
            n1, n2, n3, n4, n5, n6 = elem.node_ids[:6]
            area1 = 0.5 * np.linalg.norm(np.cross(xyz[n3] - xyz[n1], xyz[n2] - xyz[n1]))
            area2 = 0.5 * np.linalg.norm(np.cross(xyz[n6] - xyz[n4], xyz[n5] - xyz[n4]))
            centroid1 = (xyz[n1] + xyz[n2] + xyz[n3]) / 3.0
            centroid2 = (xyz[n4] + xyz[n5] + xyz[n6]) / 3.0
            centroid = (centroid1 + centroid2) / 2.0
            volume = (area1 + area2) / 2.0 * np.linalg.norm(centroid1 - centroid2)
            massi = elem.Rho() * volume
            # if massi != elem.Mass() or not np.array_equal(centroid, elem.Centroid()):  # pragma: no cover
            #     msg = 'mass_new=%s mass_old=%s\n' % (massi, elem.Mass())
            #     msg += 'centroid_new=%s centroid_old=%s\n%s' % (
            #         str(centroid), str(elem.Centroid()), str(elem))
            #     raise RuntimeError(msg)
            # print('*eid=%s type=%s mass=%s rho=%s V=%s' % (
            #     elem.eid, 'CPENTA', massi, elem.Rho(), volume))
            if eid in element_ids_set:
                mass = increment_inertia(
                    centroid,
                    reference_xyz,
                    massi,
                    mass,
                    cg,
                    inertia,
                    mass_list,
                    cg_list,
                    inertia_list,
                )

    elif etype == "CHEXA":
        eids2 = get_sub_eids(all_eids, eids, etype)
        for eid in eids2:
            elem = model.elements[eid]
            n1, n2, n3, n4, n5, n6, n7, n8 = elem.node_ids[:8]
            # (A1, c1) = area_centroid(n1, n2, n3, n4)
            centroid1 = (xyz[n1] + xyz[n2] + xyz[n3] + xyz[n4]) / 4.0
            area1 = 0.5 * np.linalg.norm(np.cross(xyz[n3] - xyz[n1], xyz[n4] - xyz[n2]))
            # (A2, c2) = area_centroid(n5, n6, n7, n8)
            centroid2 = (xyz[n5] + xyz[n6] + xyz[n7] + xyz[n8]) / 4.0
            area2 = 0.5 * np.linalg.norm(np.cross(xyz[n7] - xyz[n5], xyz[n8] - xyz[n6]))

            volume = (area1 + area2) / 2.0 * np.linalg.norm(centroid1 - centroid2)
            massi = elem.Rho() * volume
            centroid = (centroid1 + centroid2) / 2.0
            # if massi != elem.Mass() or not np.array_equal(centroid, elem.Centroid()):  # pragma: no cover
            #     msg = 'mass_new=%s mass_old=%s\n' % (massi, elem.Mass())
            #     msg = 'centroid_new=%s centroid_old=%s\n%s' % (
            #         str(centroid), str(elem.Centroid()), str(elem))
            #     raise RuntimeError(msg)
            # print('*centroid1=%s centroid2=%s' % (str(centroid1), str(centroid2)))
            # print('*area1=%s area2=%s length=%s' % (area1, area2, np.linalg.norm(centroid1 - centroid2)))
            # print('*eid=%s type=%s mass=%s rho=%s V=%s' % (
            #     elem.eid, 'CHEXA', massi, elem.Rho(), volume))
            if eid in element_ids_set:
                mass = increment_inertia(
                    centroid,
                    reference_xyz,
                    massi,
                    mass,
                    cg,
                    inertia,
                    mass_list,
                    cg_list,
                    inertia_list,
                )

    elif etype == "CBEND":
        eids2 = get_sub_eids(all_eids, eids, etype)
        for eid in eids2:
            elem = model.elements[eid]
            centroid, massi, dinertia = elem.centroid_mass_inertia()
            # NSM cards act on the arc length of the line of centroids
            length_eids_pids["PBEND"].append((eid, elem.pid))
            lengths["PBEND"].append(elem.Length())
            nsm_centroids_length["PBEND"].append(elem.Centroid())
            if eid not in element_ids_set:
                continue
            # dinertia uses the CONM2 tensor sign convention (see CONM2 above)
            di_list = [
                dinertia[0][0],
                dinertia[1][1],
                dinertia[2][2],
                -dinertia[0][1],
                -dinertia[0][2],
                -dinertia[1][2],
            ]
            mass = increment_inertia(
                centroid,
                reference_xyz,
                massi,
                mass,
                cg,
                inertia,
                mass_list,
                cg_list,
                inertia_list,
            )
            inertia = np.asarray(inertia, dtype="float64") + di_list
            mass_list.append(0.0)
            cg_list.append(centroid)
            inertia_list.append(di_list)

    elif etype == "CQUADX":
        pass
    elif etype in {"CTRIAX", "CTRIAX6"}:
        mass = _mass_catch_all(
            model,
            etype,
            etypes_skipped,
            element_ids_set,
            all_eids,
            eids,
            mass,
            cg,
            inertia,
            mass_list,
            cg_list,
            inertia_list,
            reference_xyz,
        )
    elif etype in {"CSUPER", "CSUPEXT"}:
        pass
    elif etype.startswith("C"):
        model.log.warning(f"etype={etype!r} should be explicit")
        # raise RuntimeError('etype=%r should be explicit' % etype) ## TODO: this is temporary
        mass = _mass_catch_all(
            model,
            etype,
            etypes_skipped,
            element_ids_set,
            all_eids,
            eids,
            mass,
            cg,
            inertia,
            mass_list,
            cg_list,
            inertia_list,
            reference_xyz,
        )

    # property_nsms[nsm_id][nsm.nsm_type][nsm_idi]
    # for nsm_id, prop_types in sorted(property_nsms.items()):
    #     for prop_type, prop_id_to_val in sorted(prop_types.items()):
    #         for pid, val in sorted(prop_id_to_val.items()):
    #     TODO: CRAC2D mass not supported...how does this work???
    #          I know it's an "area" element similar to a CQUAD4
    #     TODO: CCONEAX mass not supported...how does this work???
    #
    #     area_eids['PSHELL'].append(eid)
    #     areas['PSHELL'].append(area)
    return mass, cg, inertia


def _mass_catch_all(
    model: BDF,
    etype: str,
    etypes_skipped: set[str],
    element_ids: set[int],
    all_eids: np.ndarray,
    eids: list[int],
    mass: float,
    cg: np.ndarray,
    inertia: np.ndarray,
    mass_list: list[float],
    cg_list: list[np.ndarray],
    inertia_list: list[np.ndarray],
    reference_xyz: np.ndarray,
) -> float:
    """helper method for ``get_mass_new``"""
    eids2 = get_sub_eids(all_eids, eids, etype)
    for eid in eids2:
        elem = model.elements[eid]
        # if elem.pid_ref.type in ['PPLANE']:
        try:
            massi = elem.Mass()
        except Exception:
            model.log.error("etype = %r" % etype)
            model.log.error(elem)
            model.log.error(elem.pid_ref)
            raise
        centroid = elem.Centroid()
        if massi > 0.0:
            model.log.info("elem.type=%r is not supported in new mass properties method" % etype)
            if eid in element_ids:
                mass = increment_inertia(
                    centroid,
                    reference_xyz,
                    massi,
                    mass,
                    cg,
                    inertia,
                    mass_list,
                    cg_list,
                    inertia_list,
                )
        elif etype not in etypes_skipped:
            model.log.info("elem.type=%s doesnt have mass" % elem.type)
            etypes_skipped.add(etype)
    return mass


def _get_cbar_mass(
    model: BDF,
    xyz: dict[int, np.ndarray],
    element_ids_set: set[int],
    all_eids: np.ndarray,
    length_eids_pids,
    lengths,
    nsm_centroids_length,
    eids: list[int],
    mass: float,
    cg: np.ndarray,
    inertia: np.ndarray,
    mass_list: list[float],
    cg_list: list[np.ndarray],
    inertia_list: list[np.ndarray],
    reference_xyz,
) -> float:
    """helper method for ``get_mass_new``"""
    eids2 = get_sub_eids(all_eids, eids, "CBAR")
    for eid in eids2:
        elem = model.elements[eid]
        pid = elem.pid
        p1, p2 = get_bar_end_points(elem)   # GA + WA, GB + WB
        centroid = (p1 + p2) / 2.0
        length: float = np.linalg.norm(p2 - p1)
        mpl = elem.pid_ref.MassPerLength()
        length_eids_pids["PBAR"].append((eid, pid))
        lengths["PBAR"].append(length)
        nsm_centroids_length["PBAR"].append(centroid)
        # nsm = property_nsms[nsm_id]['PBAR'][pid] + element_nsms[nsm_id][eid]
        # m = (mpl + nsm) * length
        massi = mpl * length
        # if massi != elem.Mass() or not np.array_equal(centroid, elem.Centroid()):  # pragma: no cover
        # msg = 'mass_new=%s mass_old=%s\n' % (massi, elem.Mass())
        # msg += 'centroid_new=%s centroid_old=%s\n%s' % (
        # str(centroid), str(elem.Centroid()), str(elem))
        # raise RuntimeError(msg)
        if eid in element_ids_set:
            mass = increment_inertia(
                centroid, reference_xyz, massi, mass, cg, inertia, mass_list, cg_list, inertia_list
            )
    return mass


def _get_cbeam_mass(
    model,
    xyz,
    element_ids,
    all_eids,
    length_eids_pids,
    lengths,
    nsm_centroids_length,
    eids: np.ndarray,
    mass: float,
    cg: np.ndarray,
    inertia: np.ndarray,
    mass_list: list[float],
    cg_list: list[np.ndarray],
    inertia_list: list[np.ndarray],
    reference_xyz: np.ndarray,
):
    """helper method for ``get_mass_new``"""
    eids2 = get_sub_eids(all_eids, eids, "CBEAM")
    for eid in eids2:
        elem = model.elements[eid]
        prop = elem.pid_ref
        pid = elem.pid
        n1, n2 = elem.node_ids
        xyz1 = xyz[n1]
        xyz2 = xyz[n2]

        is_failed, out = elem.get_axes(model)
        if is_failed:
            model.log.error(out)
            raise RuntimeError(out)

        _v, _ihat, jhat, khat, wa, wb = out
        p1 = xyz1 + wa
        p2 = xyz2 + wb
        centroid = (p1 + p2) / 2.0   # length and mass location between the offset ends
        length = np.linalg.norm(p2 - p1)
        if prop.type == "PBEAM":
            rho = prop.Rho()

            # we don't call the MassPerLength method so we can put the NSM centroid
            # on a different axis (the PBEAM is weird)
            mass_per_lengths = []
            nsm_per_lengths = []
            for area, nsm in zip(prop.A, prop.nsm):
                mass_per_lengths.append(area * rho)
                nsm_per_lengths.append(nsm)
            mass_per_length = integrate_positive_unit_line(prop.xxb, mass_per_lengths)
            nsm_per_length = integrate_positive_unit_line(prop.xxb, nsm_per_lengths)
            nsm_n1 = p1 + jhat * prop.m1a + khat * prop.m2a
            nsm_n2 = p2 + jhat * prop.m1b + khat * prop.m2b
            nsm_centroid = (nsm_n1 + nsm_n2) / 2.0
            # if nsm != 0.:
            # p1_nsm = p1 + prop.ma
            # p2_nsm = p2 + prop.mb
        elif prop.type == "PBEAML":
            mass_per_lengths = prop.get_mass_per_lengths()
            # mass_per_length = prop.MassPerLength() # includes simplified nsm

            # m1a, m1b, m2a, m2b=0.
            nsm_centroid = (p1 + p2) / 2.0

            # mass_per_length already includes nsm
            mass_per_length = integrate_positive_unit_line(prop.xxb, mass_per_lengths)
            nsm_per_length = 0.0

            # nsm_centroid = np.zeros(3) # TODO: what is this...
            # nsm = prop.nsm[0] * length # TODO: simplified
        elif prop.type == "PBCOMP":
            mass_per_length = prop.MassPerLength()
            nsm_per_length = prop.nsm
            nsm_n1 = p1 + jhat * prop.m1 + khat * prop.m2
            nsm_n2 = p2 + jhat * prop.m1 + khat * prop.m2
            nsm_centroid = (nsm_n1 + nsm_n2) / 2.0
        elif prop.type == "PBMSECT":
            continue
            # mass_per_length = prop.MassPerLength()
            # m = mass_per_length * length
            # nsm = prop.nsm
        else:  # pragma: no cover
            raise NotImplementedError(prop.type)

        # mpl = elem.pid_ref.MassPerLength()
        # m = mpl * length

        length_eids_pids["PBEAM"].append((eid, pid))
        lengths["PBEAM"].append(length)
        nsm_centroids_length["PBEAM"].append(nsm_centroid)
        mstr = mass_per_length * length
        nsm = nsm_per_length * length

        if CHECK_MASS and (
            not np.isclose(mstr + nsm, elem.Mass()) or not np.allclose(centroid, elem.Centroid())
        ):  # pragma: no cover
            msg = "CBEAM-1; eid=%s; %s pid=%s; m/L=%s nsm/L=%s; length=%s\n" % (
                eid,
                pid,
                prop.type,
                mass_per_length,
                nsm_per_length,
                length,
            )
            msg += "mass_new=%s mass_old=%s\n" % (mstr, elem.Mass())
            msg += "centroid_new=%s centroid_old=%s\n%s" % (
                str(centroid),
                str(elem.Centroid()),
                str(elem),
            )
            raise RuntimeError(msg)

        if eid not in element_ids:
            continue
        # nsm = (nsm_per_length + nsmi) * length
        (x, y, z) = centroid - reference_xyz
        (xm, ym, zm) = nsm_centroid - reference_xyz
        x2 = x * x
        y2 = y * y
        z2 = z * z
        xm2 = xm * xm
        ym2 = ym * ym
        zm2 = zm * zm

        # Ixx, Iyy, Izz, Ixy, Ixz, Iyz
        dinertia = np.array(
            [
                mstr * (y2 + z2) + nsm * (ym2 + zm2),
                mstr * (x2 + z2) + nsm * (xm2 + zm2),
                mstr * (x2 + y2) + nsm * (xm2 + ym2),
                mstr * x * y + nsm * xm * ym,
                mstr * x * z + nsm * xm * zm,
                mstr * y * z + nsm * ym * zm,
            ]
        )
        massi = mstr + nsm
        if massi == 0.0:
            cgi = centroid
        else:
            # mass weighted centroid
            cgi = (mstr * centroid + nsm * nsm_centroid) / massi

        mass += massi
        cg += mstr * centroid + nsm * nsm_centroid
        inertia += dinertia
        mass_list.append(mstr + nsm)
        cg_list.append(cgi)
        inertia_list.append(dinertia)
        # print('length=%s mass=%s mass_per_length=%s nsm_per_length=%s m=%s nsm=%s centroid=%s nsm_centroid=%s' % (
        # length, mass, mass_per_length, nsm_per_length, massi, nsm, centroid, nsm_centroid))
        if CHECK_MASS and (
            not np.isclose(massi, elem.Mass()) or not np.allclose(centroid, elem.Centroid())
        ):  # pragma: no cover
            msg = "mass_new=%s mass_old=%s\n" % (massi, elem.Mass())
            msg += "centroid_new=%s centroid_old=%s\n%s" % (
                str(centroid),
                str(elem.Centroid()),
                str(elem),
            )
            raise RuntimeError(msg)
    return mass


def _get_cbeam_mass_no_nsm(
    model: BDF,
    elem: CBEAM,
    mass: float,
    cg: np.ndarray,
    inertia: np.ndarray,
    mass_list: list[float],
    cg_list: list[np.ndarray],
    inertia_list: list[np.ndarray],
    reference_xyz: np.ndarray,
) -> float:
    """helper method for mass_properties"""
    prop = elem.pid_ref
    xyz1, xyz2 = elem.get_node_positions()

    is_failed, out = elem.get_axes(model)
    if is_failed:
        model.log.error(str(out))
        raise RuntimeError(out)

    _v, _ihat, jhat, khat, wa, wb = out
    p1 = xyz1 + wa
    p2 = xyz2 + wb
    centroid = (p1 + p2) / 2.0   # length and mass location between the offset ends
    length = np.linalg.norm(p2 - p1)
    if prop.type == "PBEAM":
        rho = prop.Rho()
        # we don't call the MassPerLength method so we can put the NSM centroid
        # on a different axis (the PBEAM is weird)
        mass_per_lengths = []
        nsm_per_lengths = []
        for area, nsm in zip(prop.A, prop.nsm):
            mass_per_lengths.append(area * rho)
            nsm_per_lengths.append(nsm)
        mass_per_length = integrate_positive_unit_line(prop.xxb, mass_per_lengths)
        nsm_per_length = integrate_positive_unit_line(prop.xxb, nsm_per_lengths)
        # print('nsm/Ls=%s nsm/L=%s' % (nsm_per_lengths, nsm_per_length))
        # print('mass/Ls=%s mass/L=%s' % (mass_per_lengths, mass_per_length))
        nsm_n1 = p1 + jhat * prop.m1a + khat * prop.m2a
        nsm_n2 = p2 + jhat * prop.m1b + khat * prop.m2b
        nsm_centroid = (nsm_n1 + nsm_n2) / 2.0

    elif prop.type == "PBEAML":
        mass_per_lengths = prop.get_mass_per_lengths()
        # mass_per_length = prop.MassPerLength() # includes simplified nsm

        # m1a, m1b, m2a, m2b=0.
        nsm_centroid = (p1 + p2) / 2.0

        # mass_per_length already includes nsm
        mass_per_length = integrate_positive_unit_line(prop.xxb, mass_per_lengths)
        nsm_per_length = 0.0

        # nsm_centroid = np.zeros(3) # TODO: what is this...
        # nsm = prop.nsm[0] * length # TODO: simplified
    elif prop.type == "PBCOMP":
        mass_per_length = prop.MassPerLength()
        nsm_per_length = prop.nsm
        nsm_n1 = p1 + jhat * prop.m1 + khat * prop.m2
        nsm_n2 = p2 + jhat * prop.m1 + khat * prop.m2
        nsm_centroid = (nsm_n1 + nsm_n2) / 2.0
    elif prop.type == "PBMSECT":
        return mass
        # mass_per_length = prop.MassPerLength()
        # m = mass_per_length * length
        # nsm = prop.nsm
    else:  # pragma: no cover
        raise NotImplementedError(prop.type)

    massi = mass_per_length * length
    nsm = nsm_per_length * length
    if CHECK_MASS and (
        not np.isclose(massi + nsm, elem.Mass()) or not np.allclose(centroid, elem.Centroid())
    ):  # pragma: no cover
        msg = "CBEAM-2; eid=%s; %s pid=%s; m/L=%s nsm/L=%s; length=%s\n" % (
            elem.eid,
            elem.pid,
            prop.type,
            mass_per_length,
            nsm_per_length,
            length,
        )
        msg += "mass_new=%s mass_old=%s\n" % (massi, elem.Mass())
        msg += "centroid_new=%s centroid_old=%s\n%s" % (
            str(centroid),
            str(elem.Centroid()),
            str(elem),
        )
        raise RuntimeError(msg)

    # nsm = (nsm_per_length + nsmi) * length
    (x, y, z) = centroid - reference_xyz
    (xm, ym, zm) = nsm_centroid - reference_xyz
    x2 = x * x
    y2 = y * y
    z2 = z * z
    xm2 = xm * xm
    ym2 = ym * ym
    zm2 = zm * zm

    dinertia = np.array(
        [
            massi * (y2 + z2) + nsm * (ym2 + zm2),
            massi * (x2 + z2) + nsm * (xm2 + zm2),
            massi * (x2 + y2) + nsm * (xm2 + ym2),
            massi * x * y + nsm * xm * ym,
            massi * x * z + nsm * xm * zm,
            massi * y * z + nsm * ym * zm,
        ]
    )
    massj = massi + nsm
    if massj == 0.0:
        cgi = centroid
    else:
        # mass weihted centroid
        cgi = (massi * centroid + nsm * nsm_centroid) / massj
    mass += massj
    cg += massi * centroid + nsm * nsm_centroid
    # Ixx, Iyy, Izz, Ixy, Ixz, Iyz
    inertia += dinertia
    mass_list.append(massj)
    cg_list.append(cgi)
    inertia_list.append(dinertia)
    return mass


def _get_tri_mass(
    model: BDF,
    xyz: dict[int, np.ndarray],
    element_ids: set[int],
    all_eids: np.ndarray,
    # area
    area_eids_pids: dict[str, list[tuple[int, int]]],
    areas: dict[str, list[float]],
    nsm_centroids_area: dict[str, list[np.ndarray]],
    # other
    eids: list[int],
    mass: float,
    cg: np.ndarray,
    inertia: np.ndarray,
    mass_list: list[float],
    cg_list: list[np.ndarray],
    inertia_list: list[np.ndarray],
    reference_xyz: np.ndarray,
) -> float:
    """helper method for ``get_mass_new``"""
    eids2 = get_sub_eids(all_eids, eids, "tri")
    if len(eids2) == 0:
        return mass

    # cache property data per pid
    pid_cache: dict[int, tuple] = {}

    # collect arrays for vectorized geometry
    n1_list = []
    n2_list = []
    n3_list = []
    mpa_list = []
    eid_list = []
    pid_list = []

    for eid in eids2:
        elem = model.elements[eid]
        nids = elem.nodes[:3]
        prop = elem.pid_ref
        pid = elem.pid
        mpa = _get_shell_mpa(elem, prop, pid_cache)
        n1_list.append(xyz[nids[0]])
        n2_list.append(xyz[nids[1]])
        n3_list.append(xyz[nids[2]])
        mpa_list.append(mpa)
        eid_list.append(eid)
        pid_list.append(pid)

    if not n1_list:
        return mass

    p1 = np.array(n1_list)
    p2 = np.array(n2_list)
    p3 = np.array(n3_list)
    mpa_arr = np.array(mpa_list)

    centroids = (p1 + p2 + p3) / 3.0
    areas_arr = 0.5 * np.linalg.norm(np.cross(p1 - p2, p1 - p3), axis=1)
    masses_arr = areas_arr * mpa_arr

    # populate NSM tracking structures
    for i, (eid, pid) in enumerate(zip(eid_list, pid_list)):
        area_eids_pids["PSHELL"].append((eid, pid))
        areas["PSHELL"].append(areas_arr[i])
        nsm_centroids_area["PSHELL"].append(centroids[i])

    # accumulate mass/inertia vectorized for elements in the requested set
    if element_ids is None:
        mass, cg, inertia = _accumulate_vectorized(
            centroids,
            masses_arr,
            reference_xyz,
            mass,
            cg,
            inertia,
            mass_list,
            cg_list,
            inertia_list,
        )
    else:
        mask = np.array([eid in element_ids for eid in eid_list], dtype=bool)
        if np.any(mask):
            mass, cg, inertia = _accumulate_vectorized(
                centroids[mask],
                masses_arr[mask],
                reference_xyz,
                mass,
                cg,
                inertia,
                mass_list,
                cg_list,
                inertia_list,
            )
    return mass


def _get_quad_mass(
    model: BDF,
    xyz: dict[int, np.ndarray],
    element_ids: set[int],
    all_eids: np.ndarray,
    # area
    area_eids_pids: dict[str, list[tuple[int, int]]],
    areas: dict[str, list[float]],
    nsm_centroids_area: dict[str, list[np.ndarray]],
    # other
    eids: list[int],
    mass: float,
    cg: np.ndarray,
    inertia: np.ndarray,
    mass_list: list[float],
    cg_list: list[np.ndarray],
    inertia_list: list[np.ndarray],
    reference_xyz: np.ndarray,
) -> float:
    """helper method for ``get_mass_new``"""
    eids2 = get_sub_eids(all_eids, eids, "quad")
    if len(eids2) == 0:
        return mass

    # cache property data per pid
    pid_cache: dict[int, tuple] = {}

    # collect arrays for vectorized geometry
    n1_list = []
    n2_list = []
    n3_list = []
    n4_list = []
    mpa_list = []
    eid_list = []
    pid_list = []

    for eid in eids2:
        elem = model.elements[eid]
        nids = elem.nodes[:4]
        prop = elem.pid_ref
        pid = prop.pid
        mpa = _get_shell_mpa(elem, prop, pid_cache)
        n1_list.append(xyz[nids[0]])
        n2_list.append(xyz[nids[1]])
        n3_list.append(xyz[nids[2]])
        n4_list.append(xyz[nids[3]])
        mpa_list.append(mpa)
        eid_list.append(eid)
        pid_list.append(pid)

    if not n1_list:
        return mass

    p1 = np.array(n1_list)
    p2 = np.array(n2_list)
    p3 = np.array(n3_list)
    p4 = np.array(n4_list)
    mpa_arr = np.array(mpa_list)

    centroids = (p1 + p2 + p3 + p4) * 0.25
    areas_arr = 0.5 * np.linalg.norm(np.cross(p3 - p1, p4 - p2), axis=1)
    masses_arr = areas_arr * mpa_arr

    # populate NSM tracking structures
    for i, (eid, pid) in enumerate(zip(eid_list, pid_list)):
        area_eids_pids["PSHELL"].append((eid, pid))
        areas["PSHELL"].append(areas_arr[i])
        nsm_centroids_area["PSHELL"].append(centroids[i])

    # accumulate mass/inertia vectorized for elements in the requested set
    if element_ids is None:
        # all elements included
        mass, cg, inertia = _accumulate_vectorized(
            centroids,
            masses_arr,
            reference_xyz,
            mass,
            cg,
            inertia,
            mass_list,
            cg_list,
            inertia_list,
        )
    else:
        # subset - filter to requested eids
        mask = np.array([eid in element_ids for eid in eid_list], dtype=bool)
        if np.any(mask):
            mass, cg, inertia = _accumulate_vectorized(
                centroids[mask],
                masses_arr[mask],
                reference_xyz,
                mass,
                cg,
                inertia,
                mass_list,
                cg_list,
                inertia_list,
            )
    return mass


def _get_cshear_mass(
    model: BDF,
    xyz: dict[int, np.ndarray],
    element_ids_set: set[int],
    all_eids: np.ndarray,
    area_eids_pids,
    areas,
    nsm_centroids_area,
    eids: list[int],
    mass: float,
    cg: np.ndarray,
    inertia: np.ndarray,
    mass_list: list[float],
    cg_list: list[np.ndarray],
    inertia_list: list[np.ndarray],
    reference_xyz: np.ndarray,
    etype: str,
) -> float:
    """helper method for ``get_mass_new``"""
    eids2 = get_sub_eids(all_eids, eids, etype)
    for eid in eids2:
        elem = model.elements[eid]
        n1, n2, n3, n4 = elem.node_ids
        prop = elem.pid_ref
        pid = elem.pid
        centroid = (xyz[n1] + xyz[n2] + xyz[n3] + xyz[n4]) / 4.0
        area: float = 0.5 * np.linalg.norm(np.cross(xyz[n3] - xyz[n1], xyz[n4] - xyz[n2]))
        mpa = prop.MassPerArea()

        area_eids_pids["PSHEAR"].append((eid, pid))
        areas["PSHEAR"].append(area)
        nsm_centroids_area["PSHEAR"].append(centroid)

        # nsm = property_nsms[nsm_id]['PSHEAR'][pid] + element_nsms[nsm_id][eid]
        # massi = area * (mpa + nsm)
        massi = area * mpa
        # if massi != elem.Mass() or not np.array_equal(centroid, elem.Centroid()):  # pragma: no cover
        # msg = 'mass_new=%s mass_old=%s\n' % (m, elem.Mass())
        # msg += 'centroid_new=%s centroid_old=%s\n%s' % (
        # str(centroid), str(elem.Centroid()), str(elem))
        # raise RuntimeError(msg)
        if eid in element_ids_set:
            mass = increment_inertia(
                centroid, reference_xyz, massi, mass, cg, inertia, mass_list, cg_list, inertia_list
            )
    return mass


def _setup_apply_nsm(
    area_eids_pids: dict[str, list[tuple[int, int]]],
    areas: dict[str, list[float]],
    nsm_centroids_area: dict[str, list[np.ndarray]],
    length_eids_pids: dict[str, list[tuple[int, int]]],
    lengths: dict[str, list[float]],
    nsm_centroids_length: dict[str, list[np.ndarray]],
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Sets up the non-structural mass processing

    Parameters
    ----------
    area_eids_pids : ???
        ???
    areas : ???
        ???
    nsm_centroids_area : ???
        ???
    length_eids_pids : ???
        ???
    lengths : ???
        ???
    nsm_centroids_length : ???
        ???

    Returns
    -------
    all_eids_pids : ???
        ???
    area_length : ???
        ???
    is_area : (nelements, ) bool ndarray
        is this an area element
    nsm_centroids : (nelements, 3 ) float ndarray
        the centroids for the elements

    """
    # area_eids_pids: dict[int, np.ndarray],
    # areas: dict[int, np.ndarray],
    # nsm_centroids_area: np.ndarray,
    # length_eids_pids: dict[int, np.ndarray],
    # lengths: dict[int, np.ndarray],
    # nsm_centroids_length: dict[int, np.ndarray]) -> tuple[
    assert isinstance(area_eids_pids, dict), type(area_eids_pids)
    assert isinstance(areas, dict), type(area_eids_pids)
    assert isinstance(nsm_centroids_area, dict), type(nsm_centroids_area)

    assert isinstance(length_eids_pids, dict), type(length_eids_pids)
    assert isinstance(lengths, dict), type(lengths)
    assert isinstance(nsm_centroids_length, dict), type(nsm_centroids_length)

    nsm_centroids_list = []
    all_eids_pids_list: list[tuple[int, int]] = []
    area_length_list = []
    is_area_list = []
    # is_data = False
    # print(areas)
    for ptype, eids_pids in area_eids_pids.items():
        areasi = np.array(areas[ptype], dtype="float64")
        area_eids_pids[ptype] = np.array(eids_pids, dtype="int32")
        areas[ptype] = areasi
        assert len(areasi) > 0, areas
        all_eids_pids_list += eids_pids
        nsm_centroidsi = np.array(nsm_centroids_area[ptype])
        nsm_centroids_list.append(nsm_centroidsi)
        assert len(eids_pids) == len(nsm_centroids_area[ptype]), ptype
        area_length_list.append(areasi)
        is_area_list += [True] * len(areasi)
        # is_data = True
        nsm_centroids_area[ptype] = nsm_centroidsi

    for ptype, eids_pids in length_eids_pids.items():
        lengthsi = np.array(lengths[ptype], dtype="float64")
        length_eids_pids[ptype] = np.array(eids_pids, dtype="int32")
        lengths[ptype] = lengthsi
        assert len(lengthsi) > 0, lengthsi
        all_eids_pids_list += eids_pids
        nsm_centroidsi = np.array(nsm_centroids_length[ptype])
        nsm_centroids_list.append(nsm_centroidsi)
        assert len(eids_pids) == len(nsm_centroids_length[ptype]), ptype
        area_length_list.append(lengthsi)
        is_area_list += [False] * len(lengthsi)
        # is_data = True
        nsm_centroids_length[ptype] = nsm_centroidsi

    all_eids_pids = np.array(all_eids_pids_list, dtype="int32")
    nelements = len(is_area_list)
    if nelements == 0:
        all_eids_pids = np.zeros((0, 2), dtype="int32")
        area_length = np.zeros((0, 2), dtype="float64")
        is_area = np.array([], dtype="bool")
        nsm_centroids = np.zeros((0, 4), dtype="float64")
        return all_eids_pids, area_length, is_area, nsm_centroids

    isort = np.argsort(all_eids_pids[:, 0])
    all_eids_pids = all_eids_pids[isort, :]
    area_length = np.hstack(area_length_list)[isort]

    is_area = np.array(is_area_list, dtype="bool")[isort]
    nsm_centroids = np.vstack(nsm_centroids_list)[isort]
    return all_eids_pids, area_length, is_area, nsm_centroids


def _combine_prop_weighted_area_length_simple(
    model: BDF,
    eids: np.ndarray,
    area: np.ndarray,
    centroids: np.ndarray,
    nsm_value: np.ndarray,
    reference_xyz: np.ndarray,
    mass,
    cg,
    inertia,
    mass_list: list[float],
    cg_list: list[np.ndarray],
    inertia_list: list[np.ndarray],
    is_area: bool,
    divide_by_sum: bool,
    element_ids_set: Optional[set[int]] = None,
    debug: bool = True,
) -> float:
    """
    Calculates the contribution of NSM/NSML/NSM1 cards on mass properties.
    Area/Length are abstracted, so if you have a shell element, the area_sum
    is an area_sum, whereas if you have a line element, it's a lenght_sum.

    The standard (non-NSM card) shell mass is calculated as:
        mass = A * (nsm_per_unit_area + t * rho)

    For an NSM/NSM1 card, we simply modify nsm_per_unit_area either on a
    per element basis or property basis.

    The following NSM/NSML cards area identical (for any number of elements) ::

        NSML, 42, ELEMENT, 100, 0.1
        NSM,  42, ELEMENT, 100, 0.1

    However, the following NSM/NSML property cards are different:
        NSML, 42, PSHELL, 100, 0.1
        NSM,  42, PSHELL, 100, 0.1

    The NSM card defines nsm_unit_area,  while NSML defines
    total nsm  or ``A*nsm_per_unit_area``.

    """
    if debug:  # pragma: no cover
        model.log.debug("_combine_weighted_area_length_simple")
    assert nsm_value is not None
    if len(area) != len(centroids):
        msg = "len(area)=%s len(centroids)=%s " % (len(area), len(centroids))
        raise RuntimeError(msg)

    if is_area:
        word = "area"
    else:
        word = "length"
    if divide_by_sum:
        area_sum = area.sum()
        area = area / area_sum
        if debug:
            model.log.debug("dividing by %s=%s" % (word, area_sum))

    if element_ids_set is not None:
        mask = np.array([eid in element_ids_set for eid in eids], dtype=bool)
        eids = eids[mask]
        area = area[mask]
        centroids = centroids[mask]

    masses_arr = nsm_value * area
    if debug:  # pragma: no cover
        for eid, areai, massi in zip(eids, area, masses_arr):
            model.log.debug(
                "  eid=%s %si=%s nsm_value=%s mass=%s %s=%s"
                % (eid, word, areai, nsm_value, massi, word, areai)
            )

    mass, cg, inertia = _accumulate_vectorized(
        centroids, masses_arr, reference_xyz, mass, cg, inertia, mass_list, cg_list, inertia_list
    )
    if debug:  # pragma: no cover
        model.log.debug("mass = %s" % mass)
    return mass


def _combine_prop_weighted_area_length(
    model: BDF,
    areas_ipids: list[tuple[np.ndarray, np.ndarray]],
    eids_pids: np.ndarray,
    nsm_centroidsi: np.ndarray,
    is_area: bool,
    area_sum: float,
    nsm_value: float,
    reference_xyz: np.ndarray,
    mass: float,
    cg: np.ndarray,
    inertia: np.ndarray,
    mass_list: list[float],
    cg_list: list[np.ndarray],
    inertia_list: list[np.ndarray],
    element_ids_set: Optional[set[int]] = None,
    debug: bool = True,
):
    """
    Calculates the contribution of NSML cards on mass properties.
    Area/Length are abstracted, so if you have a shell element, the area_sum
    is an area_sum, whereas if you have a line element, it's a lenght_sum.

    The NSML mass contribution is calculated as a distrubted mass:
        mass = nsm_per_unit_area * areai / area_sum

    """
    assert area_sum is not None
    assert nsm_value is not None
    if is_area:
        word = "area"
    else:
        word = "length"

    for area, ipid in areas_ipids:
        if debug:  # pragma: no cover
            model.log.debug("  nsm_centroidsi = %s" % nsm_centroidsi)
        centroids = nsm_centroidsi[ipid, :]
        eids_for_ipid = eids_pids[ipid, 0]

        area2 = area / area_sum
        masses_arr = nsm_value * area2

        if element_ids_set is not None:
            mask = np.array([eid in element_ids_set for eid in eids_for_ipid], dtype=bool)
            centroids = centroids[mask]
            masses_arr = masses_arr[mask]

        if debug:  # pragma: no cover
            for areai, massi in zip(area2, masses_arr):
                model.log.debug(
                    "  %si=%s %s_sum=%s nsm_value=%s mass=%s"
                    % (word, areai * area_sum, word, area_sum, nsm_value, massi)
                )

        mass, cg, inertia = _accumulate_vectorized(
            centroids,
            masses_arr,
            reference_xyz,
            mass,
            cg,
            inertia,
            mass_list,
            cg_list,
            inertia_list,
        )
    return mass


def _apply_nsm(
    model: BDF,
    nsm_id: int,
    unused_model_eids: np.ndarray,
    unused_model_pids: np.ndarray,
    # area
    area_eids_pids: dict[str, list[tuple[int, int]]],
    areas: dict[str, list[float]],
    nsm_centroids_area: dict[str, list[np.ndarray]],
    # length
    length_eids_pids: dict[str, list[tuple[int, int]]],
    lengths: dict[str, list[float]],
    nsm_centroids_length: dict[str, list[np.ndarray]],
    #
    mass: float,
    cg: np.ndarray,
    inertia: np.ndarray,
    mass_list: list[float],
    cg_list: list[np.ndarray],
    inertia_list: list[np.ndarray],
    reference_xyz: np.ndarray,
    element_ids_set: Optional[set[int]] = None,
    debug: bool = False,
) -> float:
    """
    Applies NSM cards to the mass, cg, and inertia.

    Parameters
    ----------
    model : BDF()
        a BDF object
    nsm_id : int
        the NSM id to consider
    reference_xyz : (3,) float ndarray
        An array that defines the origin of the frame.
    area_eids_pids : dict[etype_ptype] = eids_pids
        etype_ptype : str
            the element or property type (e.g., CQUAD4, PSHELL)
        eids_pids : (neids, 2) ndarray
            (element_id, property_id) for area elements
    areas : dict[etype_ptype] = area
        area : (nelements, ) float ndarray
            area for area elements
    nsm_centroids_area : dict[etype_ptype] = centroids
        centroids : (nelements, 3) float ndarray
            centroids for area elements
    length_eids_pids : dict[etype_ptype] = eids_pids
        etype_ptype : str
            the element or property type (e.g., CQUAD4, PSHELL)
        eids_pids : (neids, 2) ndarray
            (element_id, property_id) for area elements
    lengths :  dict[etype_ptype] = length
        length : (nelements, ) float ndarray
            lengths for length elements (e.g., CBAR, PBEAM, CONROD)
    nsm_centroids_length : dict[etype_ptype] = centroids
        centroids : (nelements, 3) float ndarray
            centroids for length elements
    mass : float
        The mass of the model
    cg : ndarray
        The cg of the model as an array
    inertia : ndarray
        Moment of inertia array([Ixx, Iyy, Izz, Ixy, Ixz, Iyz])

    Returns
    -------
    mass : float
        The mass of the model

    per MSC QRG 2018.0.1: Undefined property/element IDs are ignored.
    TODO: support ALL

    """
    if not nsm_id:
        return mass

    nsms = model.get_reduced_nsms(nsm_id, consider_nsmadd=True, stop_on_failure=True)
    if debug:  # pragma: no cover
        for nsm in nsms:
            model.log.debug(nsm.rstrip())

    nsm_type_map = {
        "PSHELL": "PSHELL",
        "PCOMP": "PSHELL",
        "PCOMPG": "PSHELL",
        "PBAR": "PBAR",
        "PBARL": "PBAR",
        "PBEAM": "PBEAM",
        "PBEAML": "PBEAM",
        "PBCOMP": "PBEAM",
        "PROD": "PROD",
        "PBEND": "PBEND",
        "PSHEAR": "PSHEAR",
        "PTUBE": "PTUBE",
        "PCONEAX": "PCONEAX",
        "PRAC2D": "PRAC2D",
        "CONROD": "CONROD",
        "ELEMENT": "ELEMENT",
    }
    # all_eid_nsms = []
    if len(nsms) == 0:
        model.log.warning("no nsm...")
        return mass

    all_eids_pids, area_length, is_area_array, nsm_centroids = _setup_apply_nsm(
        area_eids_pids, areas, nsm_centroids_area, length_eids_pids, lengths, nsm_centroids_length
    )

    nelements = len(is_area_array)
    if nelements == 0:
        model.log.debug(f"  skipping NSM={nsm_id:d} calc because there are no elements\n")
        return mass

    # print('all_eids_pids =', all_eids_pids)
    # print('area_length =', area_length)
    # print('is_area_array =', is_area_array)
    neids = all_eids_pids.shape[0]
    assert neids == len(area_length), "len(eids)=%s len(area_length)=%s" % (neids, len(area_length))
    assert neids == len(is_area_array), "len(eids)=%s len(area_length)=%s" % (
        neids,
        len(is_area_array),
    )
    # area_length = area_length[isort]
    # is_area = is_area[isort]

    assert isinstance(is_area_array, np.ndarray), type(is_area_array)
    type_to_id_map = cast(dict[str, list[int]], model._type_to_id_map)

    for nsm in nsms:
        nsm_value = nsm.value
        nsm_type = nsm_type_map[nsm.nsm_type]
        if debug:  # pragma: no cover
            model.log.debug("-" * 80)
            model.log.debug(nsm)
            model.log.debug(f"nsm_type={nsm_type!r} value={nsm_value}")

        divide_by_sum = False
        if nsm.type in ["NSML1", "NSML"]:
            divide_by_sum = True

        if nsm.type == "NSML1":
            if nsm_type == "PSHELL":  # area
                mass = _get_nsml1_prop(
                    model,
                    nsm,
                    nsm_type,
                    nsm_value,
                    area_eids_pids,
                    areas,
                    nsm_centroids_area,
                    mass,
                    cg,
                    inertia,
                    mass_list,
                    cg_list,
                    inertia_list,
                    reference_xyz,
                    is_area=True,
                    element_ids_set=element_ids_set,
                    debug=debug,
                )
            elif nsm_type in ["PBAR", "PBEAM", "PROD", "PTUBE", "PBEND"]:
                mass = _get_nsml1_prop(
                    model,
                    nsm,
                    nsm_type,
                    nsm_value,
                    length_eids_pids,
                    lengths,
                    nsm_centroids_length,
                    mass,
                    cg,
                    inertia,
                    mass_list,
                    cg_list,
                    inertia_list,
                    reference_xyz,
                    is_area=False,
                    element_ids_set=element_ids_set,
                    debug=debug,
                )
            elif nsm_type in ["ELEMENT", "CONROD"]:
                if len(nsm.ids) == 1 and nsm.ids[0] == "ALL":
                    if nsm_type == "CONROD":
                        nsm_ids = type_to_id_map[nsm_type]
                    else:
                        nsm_ids = list(model.elements.keys())
                else:
                    nsm_ids = nsm.ids

                mass = _nsm1_element(
                    model,
                    nsm,
                    nsm_ids,
                    all_eids_pids,
                    area_length,
                    nsm_centroids,
                    mass,
                    cg,
                    inertia,
                    mass_list,
                    cg_list,
                    inertia_list,
                    element_ids_set,
                    reference_xyz,
                    is_area_array,
                    divide_by_sum,
                    debug=debug,
                )
            else:
                raise NotImplementedError(nsm_type)

        elif nsm.type in ["NSM1", "NSML", "NSM"]:
            if nsm_type == "PSHELL":  # area
                pids = nsm.ids
                if debug:  # pragma: no cover
                    model.log.debug(nsm.rstrip())
                eids_pids = area_eids_pids[nsm_type]
                if len(eids_pids) == 0:
                    model.log.warning(
                        "  *skipping because there are no elements associated with:\n%s" % str(nsm)
                    )
                    continue

                area_all = areas[nsm_type]
                all_eids = eids_pids[:, 0]
                all_pids = eids_pids[:, 1]

                is_area = True
                if len(pids) == 1 and pids[0] == "ALL":
                    # model.log.warning('  *skipping %s/PSHELL/ALL\n%s' % (nsm.type, str(nsm)))
                    centroidsi = nsm_centroids_area[nsm_type]
                    mass = _combine_prop_weighted_area_length_simple(
                        model,
                        all_eids,
                        area_all,
                        centroidsi,
                        nsm_value,
                        reference_xyz,
                        mass,
                        cg,
                        inertia,
                        mass_list,
                        cg_list,
                        inertia_list,
                        is_area,
                        divide_by_sum,
                        element_ids_set=element_ids_set,
                        debug=debug,
                    )
                else:
                    for pid in pids:
                        assert isinstance(pid, int), "pid=%s type=%s" % (pid, type(pid))
                        ieidsi = np.where(all_pids == pid)
                        eidsi = all_eids[ieidsi]
                        centroidsi = nsm_centroids_area[nsm_type][ieidsi]
                        areasi = area_all[ieidsi]
                        if len(centroidsi) != len(eidsi):
                            msg = "ncentroids=%s neids=%s" % (len(centroidsi), len(eidsi))
                            raise RuntimeError(msg)

                        if debug:  # pragma: no cover
                            # print('eids = %s' % all_eids)
                            model.log.debug("  eidsi = %s" % eidsi)
                            model.log.debug("  nsm_centroids_area = %s" % centroidsi)
                            model.log.debug("  centroidsi = %s" % centroidsi)

                        mass = _combine_prop_weighted_area_length_simple(
                            model,
                            eidsi,
                            areasi,
                            centroidsi,
                            nsm_value,
                            reference_xyz,
                            mass,
                            cg,
                            inertia,
                            mass_list,
                            cg_list,
                            inertia_list,
                            is_area,
                            divide_by_sum,
                            element_ids_set=element_ids_set,
                            debug=debug,
                        )
            elif nsm_type in ["PBAR", "PBEAM", "PROD", "PTUBE", "PBEND"]:
                length_all = np.array(lengths[nsm_type])
                pids = nsm.ids
                eids_pids = length_eids_pids[nsm_type]
                if len(eids_pids) == 0:
                    model.log.debug(
                        "  *skipping because there are no elements associated with:\n%s" % str(nsm)
                    )
                    continue

                length_all = np.array(lengths[nsm_type])
                all_eids = eids_pids[:, 0]
                all_pids = eids_pids[:, 1]
                is_area = False

                nsm_centroidsi = nsm_centroids_length[nsm_type]
                if len(pids) == 1 and pids[0] == "ALL":
                    lengthsi = length_all
                    centroidsi = nsm_centroidsi
                    mass = _combine_prop_weighted_area_length_simple(
                        model,
                        all_eids,
                        lengthsi,
                        centroidsi,
                        nsm_value,
                        reference_xyz,
                        mass,
                        cg,
                        inertia,
                        mass_list,
                        cg_list,
                        inertia_list,
                        is_area,
                        divide_by_sum,
                        element_ids_set=element_ids_set,
                        debug=debug,
                    )
                else:
                    for pid in pids:
                        assert isinstance(pid, int), "pid=%s type=%s" % (pid, type(pid))
                        ieidsi = np.where(all_pids == pid)
                        eidsi = all_eids[ieidsi]
                        centroidsi = nsm_centroidsi[ieidsi]
                        lengthsi = length_all[ieidsi]
                        if len(centroidsi) != len(eidsi):
                            msg = "ncentroids=%s neids=%s" % (len(centroidsi), len(eidsi))
                            raise RuntimeError(msg)

                        if debug:  # pragma: no cover
                            model.log.debug("  eidsi = %s" % eidsi)
                            model.log.debug("  nsm_centroids_lengthi = %s" % centroidsi)
                            model.log.debug("  centroidsi = %s" % centroidsi)

                        mass = _combine_prop_weighted_area_length_simple(
                            model,
                            eidsi,
                            lengthsi,
                            centroidsi,
                            nsm_value,
                            reference_xyz,
                            mass,
                            cg,
                            inertia,
                            mass_list,
                            cg_list,
                            inertia_list,
                            is_area,
                            divide_by_sum,
                            element_ids_set=element_ids_set,
                            debug=debug,
                        )
            elif nsm_type in ["ELEMENT", "CONROD"]:
                if len(nsm.ids) == 1 and nsm.ids[0] == "ALL":
                    if nsm_type == "CONROD":
                        nsm_ids = type_to_id_map[nsm_type]
                    else:
                        nsm_ids = list(model.elements.keys())
                else:
                    nsm_ids = nsm.ids

                mass = _nsm1_element(
                    model,
                    nsm,
                    nsm_ids,
                    all_eids_pids,
                    area_length,
                    nsm_centroids,
                    mass,
                    cg,
                    inertia,
                    mass_list,
                    cg_list,
                    inertia_list,
                    element_ids_set,
                    reference_xyz,
                    is_area_array,
                    divide_by_sum,
                    debug=debug,
                )
            else:
                raise NotImplementedError(nsm_type)
        else:
            model.log.warning("skipping %s\n%s" % (nsm.type, str(nsm)))

    # print('area:')
    # for ptype, eids_pids in sorted(area_eids_pids.items()):
    # eids = eids_pids[:, 0]
    # pids = eids_pids[:, 1]
    # area = np.array(areas[ptype])
    # ieids = np.argsort(eids)
    # eids_sorted = eids[ieids]
    # area_sorted = area[ieids]
    # print('  ', ptype, eids_sorted, area_sorted)

    # print('length:')
    # for ptype, length_eid in sorted(length_eids_pids.items()):
    # eids = np.array(length_eid, dtype='int32')
    # length = np.array(lengths[ptype])
    # print('  ', ptype, eids, length)
    return mass


def _get_nsml1_prop(
    model: BDF,
    nsm,
    nsm_type: str,
    nsm_value: float,
    area_eids_pids: dict[str, list[tuple[int, int]]],
    areas: dict[str, list[float]],
    nsm_centroids_area: dict[str, list[np.ndarray]],
    mass: float,
    cg: np.ndarray,
    inertia: np.ndarray,
    mass_list: list[float],
    cg_list: list[np.ndarray],
    inertia_list: list[np.ndarray],
    reference_xyz,
    is_area: bool = True,
    element_ids_set: Optional[set[int]] = None,
    debug: bool = True,
) -> float:
    """Gets the mass of a property"""
    if is_area:
        word = "area"
        key_map = {
            "PSHELL": ["PSHELL", "PCOMP", "PCOMPG"],
            "PCOMP": ["PSHELL", "PCOMP", "PCOMPG"],
            "PCOMPG": ["PSHELL", "PCOMP", "PCOMPG"],
        }
    else:
        word = "length"
        key_map = {
            "PBAR": ["PBAR", "PBARL"],
            "PBEAM": ["PBEAM", "PBEAML", "PBCOMP"],
            "PROD": ["PROD"],
        }
    keys = key_map[nsm_type]

    eids_pids = area_eids_pids[nsm_type]
    area_all = areas[nsm_type]
    if len(eids_pids) == 0:
        model.log.warning(
            "  skipping because there are no elements associated with:\n%s" % str(nsm)
        )
        return mass

    # all_eids = eids_pids[:, 0]
    all_pids = eids_pids[:, 1]
    if len(nsm.ids) == 1 and nsm.ids[0] == "ALL":
        type_to_id_map = cast(dict[str, list[int]], model._type_to_id_map)
        ids = np.hstack([type_to_id_map[key] for key in keys if key in type_to_id_map])
    else:
        assert "ALL" not in nsm.ids, str(nsm)
        ids = np.array(nsm.ids, dtype="int32")

    pids_to_apply = all_pids
    upids = np.unique(pids_to_apply)
    pids_to_apply = np.intersect1d(upids, ids)

    if debug:  # pragma: no cover
        model.log.debug("  all_pids = %s" % all_pids)
        model.log.debug("  nsm_pids = %s" % ids)
        model.log.debug("  pids_to_apply = %s" % pids_to_apply)
    assert len(pids_to_apply) > 0, pids_to_apply

    area_sum = 0.0
    areas_ipids = []
    for upid in pids_to_apply:
        ipid = np.where(all_pids == upid)[0]
        eids = eids_pids[ipid, 0]
        area = area_all[ipid]

        # eids_actual = eids[ipid]
        # area_actual = area[ipid]
        if debug:  # pragma: no cover
            model.log.debug("  eids = %s" % eids)
            model.log.debug("  %s = %s" % (word, area))
        area_sum += area.sum()
        areas_ipids.append((area, ipid))

    if debug:  # pragma: no cover
        model.log.debug("%s_sum = %s" % (word, area_sum))
    nsm_centroidsi = nsm_centroids_area[nsm_type]

    mass = _combine_prop_weighted_area_length(
        model,
        areas_ipids,
        eids_pids,
        nsm_centroidsi,
        is_area,
        area_sum,
        nsm_value,
        reference_xyz,
        mass,
        cg,
        inertia,
        mass_list,
        cg_list,
        inertia_list,
        element_ids_set=element_ids_set,
        debug=debug,
    )
    return mass


def _nsm1_element(
    model: BDF,
    nsm: NSM1,
    nsm_ids: list[int],
    all_eids_pids,
    area_length,
    nsm_centroids,
    mass: float,
    cg: np.ndarray,
    inertia: np.ndarray,
    mass_list: list[float],
    cg_list: list[np.ndarray],
    inertia_list: list[np.ndarray],
    element_ids_set: Optional[set[int]],
    reference_xyz: np.ndarray,
    is_area_array: np.ndarray,
    divide_by_sum: bool,
    debug: bool = False,
):
    """calculates the mass of an NSM1/NSML1 element"""
    nsm_value = nsm.value
    # model.log.warning('  *skipping NSM1/ELEMENT\n%s' % str(nsm))
    # print(nsm.rstrip())
    eids = all_eids_pids[:, 0]
    ids = np.array(nsm_ids, dtype="int32")
    if debug:  # pragma: no cover
        model.log.debug("  ids = %s" % ids)
        model.log.debug("  eids = %s" % eids)
        model.log.debug("  is_area_array = %s" % is_area_array)

    isort = np.searchsorted(eids, ids)

    eids_pids = all_eids_pids
    # area = area_length[is_area]
    # length = area_length[~is_area]
    if debug:  # pragma: no cover
        model.log.debug("  area_length = %s" % area_length)
    # print('  area =', area)
    # print('  length =', length)
    # area_length =
    if debug:  # pragma: no cover
        model.log.debug(nsm.nsm_type)
        model.log.debug(eids_pids)
    # pids = all_eids_pids[:, 1]

    # print('  pids =', pids)
    # print('  area =', area)
    # print('  length =', length)

    ipassed = isort != len(eids)
    if debug:  # pragma: no cover
        model.log.debug("  isort_1 = %s" % isort)
        model.log.debug("  ipassed = %s" % ipassed)

    isort = isort[ipassed]
    if len(isort) == 0:
        model.log.warning("  *no ids found")
        return mass

    if debug:  # pragma: no cover
        model.log.debug("  isort_2 = %s" % isort)
        model.log.debug("  eids[isort] = %s" % eids[isort])

    assert len(eids) == len(area_length), "len(eids)=%s len(area_length)=%s" % (
        len(eids),
        len(area_length),
    )
    assert len(eids) == len(is_area_array), "len(eids)=%s len(area_length)=%s" % (
        len(eids),
        len(is_area_array),
    )
    iwhere = eids[isort] == ids

    eids_actual = eids[isort][iwhere]
    area_length_actual = area_length[isort][iwhere]
    is_area_actual = is_area_array[isort][iwhere]
    if len(np.unique(is_area_actual)) != 1:
        # model.log.error('  eids = %s' % eids_actual)
        # model.log.error('  area_length_actual = %s' % area_length_actual)
        # model.log.error('  is_area_actual = %s' % is_area_actual)
        msg = "Mixed Line/Area element types for:\n%s" % str(nsm)
        for eid in eids_actual:
            msg += str(model.elements[eid])
        raise RuntimeError(msg)

    is_area = is_area_actual[0]
    if debug:  # pragma: no cover
        # print('  is_area_actual =', is_area_actual)
        if is_area:
            model.log.debug("  area!")
        else:
            model.log.debug("  length!")
    nsm_centroid = nsm_centroids[isort, :][iwhere, :]

    # this is area or length depending on eid type
    cgi = area_length_actual[:, np.newaxis] * nsm_centroid

    if debug:  # pragma: no cover
        model.log.debug("  nsm_centroid = %s" % nsm_centroid)
        model.log.debug("  area_length_actual = %s" % area_length_actual)
        model.log.debug("  cgi = %s" % cgi)

    # if is_area:
    # word = 'area'
    # else:
    # word = 'length'

    if divide_by_sum:
        area_sum = area_length_actual.sum()
        area_length_actual2 = area_length_actual / area_sum
    else:
        area_length_actual2 = area_length_actual

    if element_ids_set is not None:
        mask = np.array([eid in element_ids_set for eid in eids_actual], dtype=bool)
        area_length_actual2 = area_length_actual2[mask]
        nsm_centroid = nsm_centroid[mask]

    masses_arr = nsm_value * area_length_actual2
    mass, cg, inertia = _accumulate_vectorized(
        nsm_centroid, masses_arr, reference_xyz, mass, cg, inertia, mass_list, cg_list, inertia_list
    )
    return mass


def _get_sym_axis(model: BDF, sym_axis: str | list[str] | tuple[str] | set[str]):
    """update the sym_axis"""
    if sym_axis and isinstance(sym_axis, str):
        sym_axis_set = {sym_axis.lower()}
    elif isinstance(sym_axis, (list, tuple)):
        # basically overwrite the existing values on the AERO/AEROS card
        sym_axis_set = {sym_axisi.lower() for sym_axisi in sym_axis}
    else:
        sym_axis_set = set()

        # The symmetry flags on the AERO/AEROS must be the same, so
        # it doesn't matter which we one pick.  However, they might
        # not both be defined.
        #
        # Anti-symmetry refers to load, not geometry.  Geometry is
        # always symmetric.
        #
        if model.aero is not None:
            if model.aero.is_symmetric_xy or model.aero.is_anti_symmetric_xy:
                sym_axis_set.add("xy")
            if model.aero.is_symmetric_xz or model.aero.is_anti_symmetric_xz:
                sym_axis_set.add("xz")

        if model.aeros is not None:
            if model.aeros.is_symmetric_xy or model.aeros.is_anti_symmetric_xy:
                sym_axis_set.add("xy")
            if model.aeros.is_symmetric_xz or model.aeros.is_anti_symmetric_xz:
                sym_axis_set.add("xz")

    is_no = "no" in sym_axis_set
    if is_no and len(sym_axis_set) > 1:
        raise RuntimeError("no can only be used by itself; sym_axis=%s" % (str(list(sym_axis_set))))
    for sym_axisi in sym_axis_set:
        if sym_axisi.lower() not in ["no", "xy", "yz", "xz"]:
            msg = "sym_axis=%r is invalid; sym_axisi=%r; allowed=[no, xy, yz, xz]" % (
                sym_axis,
                sym_axisi,
            )
            raise RuntimeError(msg)
    return list(sym_axis_set)


def _apply_mass_symmetry(
    model: BDF,
    sym_axis: str,
    scale: float,
    mass: float,
    cg: np.ndarray,
    inertia: np.ndarray,
    is_cg: bool = False,
) -> tuple[float, np.ndarray, np.ndarray]:
    """
    Scales the mass & moment of inertia based on the symmetry axes
    and the PARAM WTMASS card

    Parameters
    ----------
    is_cg : bool; default=False
        True: the inertia is about the (half model's) cg, so it's moved to
        the mirrored model's cg on the symmetry plane before it's doubled

    Notes
    -----
    The mirrored model's cg is on the symmetry plane.  The half model's
    inertia about its own cg is first moved to that point (parallel axis:
    e.g., for xz symmetry, Ixx and Izz += m_half * y_cg^2), then doubled.
    Without the shift, a half model off the plane (a wing) lost
    2 m_half y_cg^2 (bwb_saero: Ixx 17.34e6 instead of 30.58e6).

    TODO: a reference point (is_cg=False) off the symmetry plane(s) gives
          the wrong products/moments.
    """
    sym_axis_set = _get_sym_axis(model, sym_axis)
    del sym_axis

    if sym_axis_set:
        # either we figured sym_axis out from the AERO cards or the user told us
        model.log.debug(f"Mass/MOI sym_axis = {sym_axis_set!r}")

        if "xz" in sym_axis_set:
            # y inertias are 0
            if is_cg:
                # move the half model's inertia from its cg to y=0
                inertia[0] += mass * cg[1] ** 2  # Ixx
                inertia[2] += mass * cg[1] ** 2  # Izz
            cg[1] = 0.0
            mass *= 2.0
            inertia[0] *= 2.0
            inertia[1] *= 2.0
            inertia[2] *= 2.0
            inertia[3] *= 0.0  # Ixy
            inertia[4] *= 2.0  # Ixz; no y
            inertia[5] *= 0.0  # Iyz

        if "xy" in sym_axis_set:
            # z inertias are 0
            if is_cg:
                # move the half model's inertia from its cg to z=0
                inertia[0] += mass * cg[2] ** 2  # Ixx
                inertia[1] += mass * cg[2] ** 2  # Iyy
            cg[2] = 0.0
            mass *= 2.0
            inertia[0] *= 2.0
            inertia[1] *= 2.0
            inertia[2] *= 2.0
            inertia[3] *= 2.0  # Ixy; no z
            inertia[4] *= 0.0  # Ixz
            inertia[5] *= 0.0  # Iyz

        if "yz" in sym_axis_set:
            # x inertias are 0
            if is_cg:
                # move the half model's inertia from its cg to x=0
                inertia[1] += mass * cg[0] ** 2  # Iyy
                inertia[2] += mass * cg[0] ** 2  # Izz
            cg[0] = 0.0
            mass *= 2.0
            inertia[0] *= 2.0
            inertia[1] *= 2.0
            inertia[2] *= 2.0
            inertia[3] *= 0.0  # Ixy
            inertia[4] *= 0.0  # Ixz
            inertia[5] *= 2.0  # Iyz; no x

    wtmass = model.wtmass
    if scale is None:
        scale = wtmass
        if scale != 1.0:
            model.log.info(f"WTMASS scale = {scale!r}")
    mass *= scale
    inertia *= scale
    return mass, cg, inertia


# -------------------------------------------------------------------------------
def mass_properties_breakdown(
    model: BDF,
    element_ids=None,
    mass_ids=None,
    nsm_id=None,
    reference_point=None,
    sym_axis: Optional[str] = None,
    scale: Optional[float] = None,
    inertia_reference: str = "cg",
    debug: bool = False,):
    """
    Gets a "incomplete" breakdown the mass properties on a per element basis.
    This lets you see that 20% of the shell mass came from area material density
     and 80% came from NSM id=2.

    Parameters
    ----------
    nsm_id : int; default=None
        the NSM/NSM1/NSML/NSML1/NSMADD set to apply; the NSM mass is
        lumped at the element centroid and reported in the nsm column
    """
    scale = _check_scale(scale)
    coord1 = model.coords[0]
    reference_xyz, coord2, is_cg = _update_reference_point(
        model, reference_point, inertia_reference
    )
    # print('is_cg =', is_cg)

    # mass, cg, inertia
    # [Ixx, Iyy, Izz, Ixy, Ixz, Iyz]
    all_nids, xyz_cid0 = _get_nid_xyzcid0(model)

    xyz_mean = xyz_cid0.mean(axis=0)
    assert len(xyz_mean) == 3, xyz_mean.shape
    # if 0:
    #     reference_xyz = np.array([xyz_mean[0], 0., 0.], dtype='float64')
    # else:
    reference_xyz = xyz_mean

    ncoords = len(model.coords)
    cids = np.zeros(ncoords, dtype="int32")
    coords = np.zeros((ncoords, 3, 3), dtype="float64")
    iaxes = np.zeros((ncoords, 3), dtype="float64")
    for icid, (cid, coord) in zip(count(), sorted(model.coords.items())):
        cids[icid] = cid
        iaxes[icid, :] = coord.i
        coords[icid, :, :] = coord.beta()
        icid += 1

    skip_elements = {
        "CELAS1",
        "CELAS2",
        "CELAS3",
        "CELAS4",
        "CDAMP1",
        "CDAMP2",
        "CDAMP3",
        "CDAMP4",
        #'CHBDYP', 'CHBDYG', 'CRAC2D', 'CRAC3D',
    }
    eids_dict = defaultdict(list)
    nids_dict = defaultdict(list)
    pids_dict = defaultdict(list)
    mids_dict = defaultdict(list)
    conrod_mass_per_length = []
    conrod_nsm_per_length = []
    theta_mcid_dict = defaultdict(list)
    g0_dict = defaultdict(list)
    x_dict = defaultdict(list)
    offt_dict = defaultdict(list)
    # element_nsm_dict = defaultdict(list)

    skipped_etypes = set()
    nan = np.full(3, np.nan, dtype="float64")
    for eid, elem in sorted(model.elements.items()):
        etype = elem.type
        if etype in NO_MASS:
            continue
        if etype in ["CQUAD4", "CTRIA3", "CQUAD8", "CTRIA6", "CTRIAR", "CQUADR", "CQUAD", "CTRIAX"]:
            nids_dict[etype].append(elem.nodes)
            pids_dict[etype].append(elem.pid)
            thetai = elem.theta_mcid
            theta_mcid_dict[etype].append(thetai)
        elif etype == "CTRIAX6":
            nids_dict[etype].append(elem.nodes)
            pids_dict[etype].append(elem.pid)
        elif etype == "CBEAM":
            if elem.bit is not None:
                continue
            nids_dict[etype].append(elem.nodes)
            pids_dict[etype].append(elem.pid)
            g0_dict[etype].append(-1 if elem.g0 is None else elem.g0)
            x_dict[etype].append(nan if elem.g0 is not None else elem.x)
            offt_dict[etype].append(elem.offt)
        elif etype == "CBAR":
            nids_dict[etype].append(elem.nodes)
            pids_dict[etype].append(elem.pid)
            g0_dict[etype].append(-1 if elem.g0 is None else elem.g0)
            x_dict[etype].append(nan if elem.g0 is not None else elem.x)
            offt_dict[etype].append(elem.offt)

        elif etype in ["CTETRA", "CPENTA", "CHEXA", "CPYRAM"]:
            nids_dict[etype].append(elem.nodes)
            pids_dict[etype].append(elem.pid)
        elif etype in ["CROD", "CTUBE"]:
            nids_dict[etype].append(elem.nodes)
            pids_dict[etype].append(elem.pid)
        elif etype == "CONROD":
            # CONROD has no property card; A, NSM and the material live on the
            # element, so store the per-element mass/length here
            nids_dict[etype].append(elem.nodes)
            mids_dict[etype].append(elem.mid)
            conrod_mass_per_length.append(elem.Rho() * elem.Area())
            conrod_nsm_per_length.append(elem.Nsm())
        elif etype in "CSHEAR":
            nids_dict[etype].append(elem.nodes)
            pids_dict[etype].append(elem.pid)
        elif etype == "CBEND":
            nids_dict[etype].append(elem.nodes)
            pids_dict[etype].append(elem.pid)
        # elif etype in ['??']:
        # lazy_eids.append(elem.eid)
        # lazy_mass.append(elem.Mass())
        # lazy_cg.append(elem.center_of_mass())
        else:
            skipped_etypes.add(etype)
            continue
        eids_dict[etype].append(eid)

    nmasses = len(model.masses)
    eids_mass_list = []
    # [mass + nsm, mass, nsm], [x, y, z], [Ixx, Iyy, Izz, Ixy, Ixz, Iyz]
    data_mass = np.zeros((nmasses, 12), dtype="float64")
    ieid = 0
    for eid, elem in sorted(model.masses.items()):
        etype = elem.type
        if etype in NO_MASS:
            continue

        if etype in ["CONM1", "CONM2", "CMASS1", "CMASS2", "CMASS3", "CMASS4"]:
            eids_mass_list.append(eid)
            massi = elem.Mass()
            centroid = elem.Centroid()
            data_mass[ieid, [0, 1, 2]] = [massi, massi, 0.0]
            data_mass[ieid, 3:6] = centroid
            ieid += 1
        else:
            skipped_etypes.add(etype)

    if len(eids_mass_list):
        eids_mass = np.hstack(eids_mass_list)
        del eids_mass
    # else:
    # eids_mass = np.zeros(0, dtype='float64')

    if skipped_etypes:
        model.log.warning("skipping mass_properties_breakdown for %s" % skipped_etypes)
    # -------------------------------------------------------------
    # --------------
    all_eids = hstack_dict_values(eids_dict)

    nelements = len(all_eids)
    if nelements + nmasses == 0:
        return 0.0, [0.0, 0.0, 0], [0.0, 0.0, 0.0, 0.0, 0.0, 0.0], None, None, None

    all_mids = hstack_dict_values(mids_dict)
    del all_mids

    dicts = _breakdown_property_dicts(model)
    (
        pids_per_length_dict,
        mass_per_length_dict,
        nsm_per_length_dict,
        pids_per_area_dict,
        mass_per_area_dict,
        nsm_per_area_dict,
        thickness_dict,
        pids_per_volume_dict,
        mass_per_volume_dict,
        # e2_dict, e3_dict,
    ) = dicts

    # xaxis = np.array([1., 0., 0.])
    # yaxis = np.array([0., 1., 0.])
    # zaxis = np.array([0., 0., 1.])

    def _get_mass(etype, eids, nids):
        nelementsi = nids.shape[0]
        # print(etype, nelementsi, eids)
        # Ax = 0.
        # Ay = 0.
        # Az = 0.
        if etype == "CROD":
            pids = pids_dict[etype]
            assert len(pids) > 0, pids
            all_pids = np.array(pids_per_length_dict["PROD"], dtype="int32")
            mass_per_length = np.array(mass_per_length_dict["PROD"], dtype="float64")
            nsm_per_length = np.array(nsm_per_length_dict["PROD"], dtype="float64")

            ipids = _breakdown_ipids(all_pids, pids, etype)
            inids = np.searchsorted(all_nids, nids.ravel()).reshape(nelementsi, 2)
            p1 = xyz_cid0[inids[:, 0], :]
            p2 = xyz_cid0[inids[:, 1], :]
            iaxis = p2 - p1
            length = np.linalg.norm(iaxis, axis=1)
            centroid = (p1 + p2) / 2.0
            assert len(length) == nelementsi, "len(length)=%s nelementsi=%s" % (
                len(length),
                nelementsi,
            )

            # e2i = np.array(e2_dict['rod'], dtype='float64')
            # e2 = e2i[ipids, :, :]
            # exx = eyy = ezz = 1. / e2[:, 0, 0]

            mpl = mass_per_length[ipids]
            npl = nsm_per_length[ipids]
            mass = mpl * length
            nsm = npl * length
            size = length
        elif etype == "CONROD":
            mids = mids_dict[etype]
            assert len(mids) > 0, mids
            # per-element values (sorted by eid, same order as eids/nids)
            mpl = np.array(conrod_mass_per_length, dtype="float64")
            npl = np.array(conrod_nsm_per_length, dtype="float64")
            inids = np.searchsorted(all_nids, nids.ravel()).reshape(nelementsi, 2)
            p1 = xyz_cid0[inids[:, 0], :]
            p2 = xyz_cid0[inids[:, 1], :]
            iaxis = p2 - p1
            length = np.linalg.norm(iaxis, axis=1)
            centroid = (p1 + p2) / 2.0
            assert len(length) == nelementsi, "len(length)=%s nelementsi=%s" % (
                len(length),
                nelementsi,
            )

            # e2i = np.array(e2_dict['rod'], dtype='float64')
            # e2 = e2i[imids, :, :]
            # exx = eyy = ezz = 1. / e2[:, 0, 0]
            # exx = eyy = ezz = 1.

            mass = mpl * length
            nsm = npl * length
            size = length
        elif etype == "CTUBE":
            pids = pids_dict[etype]
            assert len(pids) > 0, pids
            all_pids = np.array(pids_per_length_dict["PTUBE"], dtype="int32")
            mass_per_length = np.array(mass_per_length_dict["PTUBE"], dtype="float64")
            nsm_per_length = np.array(nsm_per_length_dict["PTUBE"], dtype="float64")

            ipids = _breakdown_ipids(all_pids, pids, etype)
            inids = np.searchsorted(all_nids, nids.ravel()).reshape(nelementsi, 2)
            p1 = xyz_cid0[inids[:, 0], :]
            p2 = xyz_cid0[inids[:, 1], :]
            iaxis = p2 - p1
            length = np.linalg.norm(iaxis, axis=1)
            centroid = (p1 + p2) / 2.0
            assert len(length) == nelementsi, "len(length)=%s nelementsi=%s" % (
                len(length),
                nelementsi,
            )
            # e2i = np.array(e2_dict['tube'], dtype='float64')
            # e2 = e2i[ipids, :, :]
            # exx = eyy = ezz = 1. / e2[:, 0, 0]

            mpl = mass_per_length[ipids]
            npl = nsm_per_length[ipids]
            mass = mpl * length
            nsm = npl * length
            size = length
        elif etype == "CBAR":
            pids = pids_dict[etype]
            assert len(pids) > 0, pids
            all_pids = np.array(pids_per_length_dict["bar"], dtype="int32")
            # g0 = np.array(g0_dict['CBAR'], dtype='int32')
            # offt = np.array(offt_dict['CBAR'], dtype='|S3')
            # x = np.vstack(x_dict['CBAR'])

            # jaxis = _bar_axes(all_nids, xyz_cid0, g0, offt, x, nelementsi)

            mass_per_length = np.array(mass_per_length_dict["bar"])
            nsm_per_length = np.array(nsm_per_length_dict["bar"])

            ipids = _breakdown_ipids(all_pids, pids, etype)
            inids = np.searchsorted(all_nids, nids.ravel()).reshape(nelementsi, 2)
            p1 = xyz_cid0[inids[:, 0], :]
            p2 = xyz_cid0[inids[:, 1], :]
            iaxis = p2 - p1
            length = np.linalg.norm(iaxis, axis=1)
            centroid = (p1 + p2) / 2.0
            assert len(length) == nelementsi, "len(length)=%s nelementsi=%s" % (
                len(length),
                nelementsi,
            )

            # zaxis = np.cross(iaxis, jaxis)
            # telem = np.zeros((nelementsi, 3, 3), dtype='float64')
            # telem[:, 0, :] = iaxis
            # telem[:, 1, :] = jaxis
            # telem[:, 2, :] = zaxis

            # e2i is (npids,3,3)
            # e2 is (nelementsi,3,3)
            # e2i = np.array(e2_dict['bar'], dtype='float64')
            # e2 = e2i[ipids, :, :]
            # assert e2.shape[0] == nelementsi

            # telem = transform_shell_material_coordinate_system(
            # cids, iaxes, theta_mcid, normal, p1, p2)
            # [T^T][e][T]
            # print(e2.shape, telem.shape)
            # exx, eyy, ezz = _breakdown_transform_shell(e2, telem)

            mpl = mass_per_length[ipids]
            npl = nsm_per_length[ipids]
            mass = mpl * length
            nsm = npl * length
            size = length
        elif etype == "CBEAM":
            pids = pids_dict[etype]
            assert len(pids) > 0, pids
            all_pids = np.array(pids_per_length_dict["beam"], dtype="int32")
            # g0 = np.array(g0_dict['CBEAM'], dtype='int32')
            # offt = np.array(offt_dict['CBEAM'], dtype='|S3')
            # x = np.vstack(x_dict['CBEAM'])

            # jaxis = _bar_axes(all_nids, xyz_cid0, g0, offt, x, nelementsi)

            mass_per_length = np.array(mass_per_length_dict["beam"])
            nsm_per_length = np.array(nsm_per_length_dict["beam"])
            ipids = _breakdown_ipids(all_pids, pids, etype)
            # print(all_pids, pids, ipids)
            inids = np.searchsorted(all_nids, nids.ravel()).reshape(nelementsi, 2)
            p1 = xyz_cid0[inids[:, 0], :]
            p2 = xyz_cid0[inids[:, 1], :]
            iaxis = p2 - p1
            length = np.linalg.norm(iaxis, axis=1)
            centroid = (p1 + p2) / 2.0
            assert len(length) == nelementsi, "len(length)=%s nelementsi=%s" % (
                len(length),
                nelementsi,
            )

            # zaxis = np.cross(iaxis, jaxis)
            # telem = np.zeros((nelementsi, 3, 3), dtype='float64')
            # telem[:, 0, :] = iaxis
            # telem[:, 1, :] = jaxis
            # telem[:, 2, :] = zaxis

            # e2i is (npids,3,3)
            # e2 is (nelementsi,3,3)
            # print(e2_dict)
            # e2i = np.array(e2_dict['beam'], dtype='float64')
            # assert len(e2i) > 0, e2_dict
            # e2 = e2i[ipids, :, :]
            # assert e2.shape[0] == nelementsi

            # telem = transform_shell_material_coordinate_system(
            # cids, iaxes, theta_mcid, normal, p1, p2)
            # [T^T][e][T]
            # print(e2.shape, telem.shape)
            # exx, eyy, ezz = _breakdown_transform_shell(e2, telem)

            mpl = mass_per_length[ipids]
            npl = nsm_per_length[ipids]
            mass = mpl * length
            nsm = npl * length
            size = length

        elif etype in {
            "CTRIA3",
            "CTRIA6",
            "CTRIAR",
        }:
            centroid, mass, nsm, size = _breakdown_tri(
                xyz_cid0,
                nids,
                nelementsi,
                etype,
                all_nids,
                pids_dict,
                pids_per_area_dict,
                mass_per_area_dict,
                nsm_per_area_dict,
                thickness_dict,
            )
        elif etype == "CSHEAR":
            centroid, mass, nsm, size = _breakdown_cshear(
                xyz_cid0,
                nids,
                nelementsi,
                etype,
                all_nids,
                pids_dict,
                pids_per_area_dict,
                mass_per_area_dict,
                nsm_per_area_dict,
                thickness_dict,
            )
        elif etype in {
            "CQUAD4",
            "CQUAD8",
            "CQUADR",
            "CQUAD",
        }:
            centroid, mass, nsm, size = _breakdown_quad(
                xyz_cid0,
                nids,
                nelementsi,
                etype,
                all_nids,
                pids_dict,
                pids_per_area_dict,
                mass_per_area_dict,
                nsm_per_area_dict,
                thickness_dict,
            )

        elif etype == "CBEND":
            # curved arc: not vectorized; the centroid is the exact center of mass
            mass = np.zeros(nelementsi, dtype="float64")
            nsm = np.zeros(nelementsi, dtype="float64")
            centroid = np.zeros((nelementsi, 3), dtype="float64")
            size = np.zeros(nelementsi, dtype="float64")
            for i, eid in enumerate(eids):
                elem = model.elements[eid]
                prop = elem.pid_ref
                length = elem.Length()
                centroid[i, :] = elem.centroid_mass_inertia()[0]
                mass[i] = prop.mid_ref.Rho() * prop.Area() * length
                nsm[i] = prop.Nsm() * length
                size[i] = length
        elif etype == "CTETRA":
            size = None  # NSM cards do not apply to solids
            centroid, mass, nsm = _breakdown_ctetra(
                xyz_cid0,
                nids,
                nelementsi,
                etype,
                all_nids,
                pids_dict,
                pids_per_volume_dict,
                mass_per_volume_dict,
            )
        elif etype == "CHEXA":
            size = None  # NSM cards do not apply to solids
            centroid, mass, nsm = _breakdown_chexa(
                xyz_cid0,
                nids,
                nelementsi,
                etype,
                all_nids,
                pids_dict,
                pids_per_volume_dict,
                mass_per_volume_dict,
            )
        elif etype == "CPENTA":
            size = None  # NSM cards do not apply to solids
            centroid, mass, nsm = _breakdown_cpenta(
                xyz_cid0,
                nids,
                nelementsi,
                etype,
                all_nids,
                pids_dict,
                pids_per_volume_dict,
                mass_per_volume_dict,
            )
        elif etype == "CPYRAM":
            size = None  # NSM cards do not apply to solids
            centroid, mass, nsm = _breakdown_cpyram(
                xyz_cid0,
                nids,
                nelementsi,
                etype,
                all_nids,
                pids_dict,
                pids_per_volume_dict,
                mass_per_volume_dict,
            )
        else:
            model.log.warning(f"skipping mass_properties_breakdown for {etype}")
            return None, None, None, None
        return mass, nsm, centroid, size

    data = np.zeros((nelements, 12), dtype="float64")
    # per-element area/length used to distribute NSM/NSM1/NSML/NSML1 cards;
    # nan means NSM cards cannot be applied to that element (e.g., solids)
    nsm_size = np.full(nelements, np.nan, dtype="float64")
    nsm_is_area = np.zeros(nelements, dtype="bool")
    for etype, nids_list in nids_dict.items():
        eids = np.hstack(eids_dict[etype])
        ieids = np.searchsorted(all_eids, eids)
        try:
            nids = np.vstack(nids_list)
        except ValueError as e:
            msg = f"error exctracting mass for {etype}; nids:\n"
            for nidsi in nids_list:
                msg += f"  {nidsi}; n={len(nidsi)}\n"
            raise ValueError(msg) from e

        try:
            mass, nsm, centroid, size = _get_mass(etype, eids, nids)
        except BreakdownPropertyError as error:
            pids = np.array(pids_dict[etype])
            msg = _breakdown_property_error_msg(model, etype, eids, pids, error.pids)
            raise BreakdownPropertyError(etype, error.pids, msg=msg) from None
        if mass is None:
            continue
        if size is not None:
            # area for shells/shear panels, length for line elements
            nsm_size[ieids] = size
            nsm_is_area[ieids] = etype in AREA_ETYPES

        # [mass + nsm, mass, nsm], [x, y, z], [Ixx, Iyy, Izz, Ixy, Ixz, Iyz]
        data[ieids, 0] = mass + nsm  # total mass
        data[ieids, 1] = mass
        data[ieids, 2] = nsm

        # 0         1     2    3  4  5  6     7    8    9    10   11   12
        # total_mass, mass, nsm, x, y, z, [Ixx, Iyy, Izz, Ixy, Ixz, Iyz]
        data[ieids, 3:6] = centroid
        # data[ieids, 6:11] = inertia
        # data[ieids, 12] = Ax
        # data[ieids, 13] = Ay
        # data[ieids, 14] = Az

    if nsm_id and nelements:
        # NSM cards are lumped at the element centroid, so only the mass
        # columns change: [mass + nsm, mass, nsm]
        nsm_card_mass = _breakdown_nsm_cards(model, nsm_id, all_eids, nsm_size, nsm_is_area)
        data[:, 0] += nsm_card_mass
        data[:, 2] += nsm_card_mass

    if nmasses and nelements:
        # [mass + nsm, mass, nsm], [x, y, z], [Ixx, Iyy, Izz, Ixy, Ixz, Iyz]
        data = np.vstack([data, data_mass])
    elif nmasses:
        data = data_mass
    # x2 = x * x
    # y2 = y * y
    # z2 = z * z
    # I[0] += m * (y2 + z2)  # Ixx
    # I[1] += m * (x2 + z2)  # Iyy
    # I[2] += m * (x2 + y2)  # Izz
    # I[3] += m * x * y      # Ixy
    # I[4] += m * x * z      # Ixz
    # I[5] += m * y * z      # Iyz
    ix = 3
    iy = 4
    iz = 5
    total_mass = data[:, 0]
    x = data[:, ix]
    y = data[:, iy]
    z = data[:, iz]
    x2 = x**2
    y2 = y**2
    z2 = z**2

    #  mass moi
    data[:, 6] = total_mass * (y2 + z2)  # ixx
    data[:, 7] = total_mass * (x2 + z2)  # iyy
    data[:, 8] = total_mass * (x2 + y2)  # izz
    data[:, 9] = total_mass * (x * y)  # ixy
    data[:, 10] = total_mass * (x * z)  # ixz
    data[:, 11] = total_mass * (y * z)  # iyz

    mass = data[:, :3]
    cg = data[:, 3:6]
    inertia = data[:, 6:12]
    # axyz = data[:, 12:15]
    assert mass.shape[1] == 3
    assert cg.shape[1] == 3
    assert inertia.shape[1] == 6

    #  area
    # ax = axyz[:, 0]
    # ay = axyz[:, 1]
    # az = axyz[:, 2]

    # only transform if we're calculating the inertia about the cg
    total_mass_overall = total_mass.sum()
    inertia_overall = inertia.sum(axis=0)
    assert len(inertia_overall) == 6, len(inertia_overall)

    cg_overall = np.zeros(3, dtype="float64")
    if total_mass_overall == 0.0:
        return total_mass_overall, cg_overall, inertia_overall, mass, cg, inertia
        # raise RuntimeError('total_mass_overall=%s' % total_mass_overall)
    cg_overall = (total_mass[:, np.newaxis] * cg).sum(axis=0) / total_mass_overall

    # if is_cg:
    # xyz_ref = reference_xyz
    # xyz_ref2 = (cg[:, 0], cg[:, 1], cg[:, 2])
    # inertia2 = (inertia[:, 0], inertia[:, 1], inertia[:, 2],
    # inertia[:, 3], inertia[:, 4], inertia[:, 5], )
    # print('cg_overall =', cg_overall)
    # inertia = transform_inertia(mass, cg_overall, xyz_ref, xyz_ref2, inertia2)

    make_plot = False
    if make_plot:
        plot_inertia(total_mass, cg, inertia)
    return total_mass_overall, cg_overall, inertia_overall, mass, cg, inertia


def _breakdown_ipids(all_pids: np.ndarray, pids: np.ndarray, etype: str) -> np.ndarray:
    """
    Maps element property ids to rows of the (sorted) per-property arrays.

    np.searchsorted returns an insertion point, not a match, so an element
    whose property wasn't tabulated would silently pick up a neighboring
    property's mass/area (or index out of bounds).  Fail loudly instead.
    """
    all_pids = np.asarray(all_pids)
    pids = np.asarray(pids)
    ipids = np.searchsorted(all_pids, pids)
    ipids_clipped = np.minimum(ipids, max(len(all_pids) - 1, 0))
    if len(all_pids) == 0:
        is_missing = np.ones(len(pids), dtype="bool")
    else:
        is_missing = all_pids[ipids_clipped] != pids
    if is_missing.any():
        raise BreakdownPropertyError(etype, np.unique(pids[is_missing]).tolist())
    return ipids


class BreakdownPropertyError(RuntimeError):
    """an element references a property the breakdown has no mass data for"""
    def __init__(self, etype: str, pids: list[int], msg: str = ""):
        self.etype = etype
        self.pids = pids
        if not msg:
            msg = (
                f"mass_properties_breakdown: {etype} references property ids {pids}, "
                "which have no mass data in the breakdown"
            )
        super().__init__(msg)


def _breakdown_property_error_msg(
    model: BDF, etype: str, eids: np.ndarray, pids: np.ndarray, missing_pids: list[int]
) -> str:
    """builds a message that says which property types/elements are the problem"""
    lines = [f"mass_properties_breakdown: {etype} elements reference unsupported properties:"]
    for pid in missing_pids:
        prop = model.properties.get(pid)
        ptype = "<missing property>" if prop is None else prop.type
        eids_pid = eids[pids == pid]
        neids = len(eids_pid)
        eids_str = str(eids_pid[:10].tolist())
        if neids > 10:
            eids_str = eids_str[:-1] + ", ...]"
        lines.append(f"  {ptype} pid={pid} is used by {neids} {etype}(s): eids={eids_str}")
    lines.append(f"  the breakdown can't compute {etype} mass for these property types")
    return "\n".join(lines)


AREA_ETYPES = {
    "CQUAD4", "CTRIA3", "CQUAD8", "CTRIA6", "CTRIAR", "CQUADR", "CQUAD", "CSHEAR",
}

# property type -> NSM property group; an NSM card of type PSHELL/PCOMP/PCOMPG
# applies to all three (same as mass_properties_nsm)
_BREAKDOWN_NSM_GROUP = {
    "PSHELL": "PSHELL",
    "PCOMP": "PSHELL",
    "PCOMPG": "PSHELL",
    "PSHEAR": "PSHEAR",
    "PBAR": "PBAR",
    "PBARL": "PBAR",
    "PBEAM": "PBEAM",
    "PBEAML": "PBEAM",
    "PBCOMP": "PBEAM",
    "PROD": "PROD",
    "PTUBE": "PTUBE",
    "PBEND": "PBEND",
    "CONROD": "CONROD",
}


def _breakdown_nsm_cards(
    model: BDF,
    nsm_id: int,
    all_eids: np.ndarray,
    size: np.ndarray,
    is_area: np.ndarray,
) -> np.ndarray:
    """
    Gets the per-element mass from the NSM/NSM1/NSML/NSML1 cards
    (including NSMADD) for mass_properties_breakdown.

    Parameters
    ----------
    all_eids : (nelements,) int ndarray
        sorted element ids
    size : (nelements,) float ndarray
        area (shells) or length (line elements); nan if NSM cards
        don't apply to the element (e.g., solids)
    is_area : (nelements,) bool ndarray
        is size an area

    Returns
    -------
    nsm_mass : (nelements,) float ndarray
        the NSM card mass for each element

    NSM/NSM1 : mass = value * area (or length)
    NSML/NSML1 : mass = value * area / sum(area), where the sum is over
                 all elements selected by the card
    Per MSC QRG, undefined property/element ids are ignored.
    """
    nelements = len(all_eids)
    nsm_mass = np.zeros(nelements, dtype="float64")
    nsms = model.get_reduced_nsms(nsm_id, consider_nsmadd=True, stop_on_failure=True)
    if len(nsms) == 0:
        model.log.warning(f"no NSM cards found for nsm_id={nsm_id}")
        return nsm_mass

    pids = np.full(nelements, -1, dtype="int64")
    groups = np.full(nelements, "", dtype=object)
    for i, eid in enumerate(all_eids):
        elem = model.elements[eid]
        if elem.type == "CONROD":
            groups[i] = "CONROD"
            continue
        pid = elem.pid
        pids[i] = pid
        prop = model.properties.get(pid)
        if prop is not None:
            groups[i] = _BREAKDOWN_NSM_GROUP.get(prop.type, prop.type)
    has_size = ~np.isnan(size)

    for nsm in nsms:
        nsm_type = nsm.nsm_type
        ids = nsm.ids
        is_all = len(ids) == 1 and ids[0] == "ALL"
        if nsm_type == "ELEMENT":
            if is_all:
                selected = np.ones(nelements, dtype="bool")
            else:
                selected = np.isin(all_eids, np.array(ids, dtype="int64"))
        else:
            group = _BREAKDOWN_NSM_GROUP.get(nsm_type)
            if group is None:
                raise NotImplementedError(
                    f"mass_properties_breakdown: NSM type={nsm_type!r} is not supported\n{nsm}"
                )
            selected = groups == group
            if not is_all:
                if group == "CONROD":
                    selected &= np.isin(all_eids, np.array(ids, dtype="int64"))
                else:
                    selected &= np.isin(pids, np.array(ids, dtype="int64"))

        no_size = selected & ~has_size
        if no_size.any():
            model.log.warning(
                f"mass_properties_breakdown: skipping NSM on elements without "
                f"an area/length: {all_eids[no_size].tolist()}\n{nsm}"
            )
        selected &= has_size
        if not selected.any():
            model.log.warning(f"no elements associated with:\n{nsm}")
            continue

        sizei = size[selected]
        if nsm.type in ("NSML", "NSML1"):
            if len(np.unique(is_area[selected])) != 1:
                raise RuntimeError(f"Mixed Line/Area element types for:\n{nsm}")
            size_sum = sizei.sum()
            nsm_mass[selected] += nsm.value * sizei / size_sum
        elif nsm.type in ("NSM", "NSM1"):
            nsm_mass[selected] += nsm.value * sizei
        else:
            model.log.warning(f"skipping {nsm.type}\n{nsm}")
    return nsm_mass


def hstack_dict_values(adict: dict[Any, list[int]]) -> np.ndarray:
    a_list = []
    for values in adict.values():
        a_list.append(values)

    if len(a_list):
        myarray = np.hstack(a_list)
        myarray.sort()
    else:
        myarray = np.zeros(0, dtype="int32")
    return myarray


def _breakdown_tri(
    xyz_cid0,
    nids,
    nelementsi,
    etype,
    all_nids,
    pids_dict,
    pids_per_area_dict,
    mass_per_area_dict,
    nsm_per_area_dict,
    thickness_dict,
):
    # no offsets
    nids2 = nids[:, :3]
    pids = np.array(pids_dict[etype], dtype="int32")
    assert len(pids) > 0, pids
    all_pids = np.array(pids_per_area_dict["shell"], dtype="int32")
    mass_per_area = np.array(mass_per_area_dict["shell"])
    nsm_per_area = np.array(nsm_per_area_dict["shell"])
    thickness = np.array(thickness_dict["shell"])

    ipids = _breakdown_ipids(all_pids, pids, etype)
    inids = np.searchsorted(all_nids, nids2.ravel()).reshape(nelementsi, 3)
    p1 = xyz_cid0[inids[:, 0], :]
    p2 = xyz_cid0[inids[:, 1], :]
    p3 = xyz_cid0[inids[:, 2], :]

    # normal is correct; matters for +rotation and offsets
    v12 = p1 - p2
    v13 = p1 - p3
    normal = np.cross(v12, v13)
    ni = np.linalg.norm(normal, axis=1)
    normal /= ni[:, np.newaxis]
    area = 0.5 * ni
    assert len(area) == nelementsi, "len(area)=%s nelementsi=%s" % (len(area), nelementsi)
    centroid = (p1 + p2 + p3) / 3.0

    # e2i is (npids,3,3)
    # e2 is (nelementsi,3,3)
    # e2i = np.array(e2_dict['shell'], dtype='float64')
    # e2 = e2i[ipids, :, :]
    # assert e2.shape[0] == nelementsi

    # [T^T][e][T]
    # theta_mcid = theta_mcid_dict[etype]
    # telem = transform_shell_material_coordinate_system(
    # cids, iaxes, theta_mcid, normal, p1, p2)
    # exx, eyy, ezz = _breakdown_transform_shell(e2, telem)
    # exx = eyy = ezz = 1.
    mpa = mass_per_area[ipids]
    npa = nsm_per_area[ipids]
    mass = mpa * area
    nsm = npa * area
    return centroid, mass, nsm, area


def _breakdown_quad(
    xyz_cid0,
    nids,
    nelementsi,
    etype,
    all_nids,
    pids_dict,
    pids_per_area_dict,
    mass_per_area_dict,
    nsm_per_area_dict,
    thickness_dict,
):
    # no offsets
    nids2 = nids[:, :4]
    assert nids2.shape[0] == nelementsi, nids2.shape
    pids = np.array(pids_dict[etype], dtype="int32")
    assert len(pids) > 0, pids
    all_pids = np.array(pids_per_area_dict["shell"])
    mass_per_area = np.array(mass_per_area_dict["shell"])
    nsm_per_area = np.array(nsm_per_area_dict["shell"])
    thickness = np.array(thickness_dict["shell"])

    ipids = _breakdown_ipids(all_pids, pids, etype)
    inids = np.searchsorted(all_nids, nids2.ravel()).reshape(nelementsi, 4)
    p1 = xyz_cid0[inids[:, 0], :]
    p2 = xyz_cid0[inids[:, 1], :]
    p3 = xyz_cid0[inids[:, 2], :]
    p4 = xyz_cid0[inids[:, 3], :]

    # normal is correct; matters for +rotation and offsets
    v13 = p1 - p3
    v24 = p2 - p4
    normal = np.cross(v13, v24)
    ni = np.linalg.norm(normal, axis=1)
    normal /= ni[:, np.newaxis]
    area = 0.5 * ni
    assert len(area) == nelementsi, "len(area)=%s nelementsi=%s" % (len(area), nelementsi)
    centroid = (p1 + p2 + p3 + p4) / 4.0

    # e2i is (npids,3,3)
    # e2 is (nelementsi,3,3)
    # e2i = np.array(e2_dict['shell'], dtype='float64')
    # e2 = e2i[ipids, :, :]
    # assert e2.shape[0] == nelementsi

    # [T^T][e][T]
    # theta_mcid = theta_mcid_dict[etype]
    # telem = transform_shell_material_coordinate_system(
    # cids, iaxes, theta_mcid, normal, p1, p2)
    # exx = eyy = ezz = 1.
    # exx, eyy, ezz = _breakdown_transform_shell(e2, telem)
    mpa = mass_per_area[ipids]
    npa = nsm_per_area[ipids]
    mass = mpa * area
    nsm = npa * area

    # assume the panel is square to calculate w; then multiply by t to get tw
    # tw = thickness[ipids] * np.sqrt(area)
    # Ax = tw * np.linalg.norm(np.cross(xaxis, normal), axis=1)
    # Ay = tw * np.linalg.norm(np.cross(yaxis, normal), axis=1)
    # Az = tw * np.linalg.norm(np.cross(zaxis, normal), axis=1)
    return centroid, mass, nsm, area


def _breakdown_cshear(
    xyz_cid0,
    nids,
    nelementsi,
    etype,
    all_nids,
    pids_dict,
    pids_per_area_dict,
    mass_per_area_dict,
    nsm_per_area_dict,
    thickness_dict,
):
    pids = np.array(pids_dict[etype], dtype="int32")
    assert len(pids) > 0, pids
    all_pids = np.array(pids_per_area_dict["shear"])
    mass_per_area = np.array(mass_per_area_dict["shear"])
    nsm_per_area = np.array(nsm_per_area_dict["shear"])
    thickness = np.array(thickness_dict["shear"])
    ipids = _breakdown_ipids(all_pids, pids, etype)
    inids = np.searchsorted(all_nids, nids.ravel()).reshape(nelementsi, 4)
    p1 = xyz_cid0[inids[:, 0], :]
    p2 = xyz_cid0[inids[:, 1], :]
    p3 = xyz_cid0[inids[:, 2], :]
    p4 = xyz_cid0[inids[:, 3], :]

    # normal is correct; matters for +rotation and offsets
    v13 = p1 - p3
    v24 = p2 - p4
    normal = np.cross(v13, v24)
    ni = np.linalg.norm(normal, axis=1)
    normal /= ni[:, np.newaxis]
    area = 0.5 * ni
    assert len(area) == nelementsi, "len(area)=%s nelementsi=%s" % (len(area), nelementsi)
    centroid = (p1 + p2 + p3 + p4) / 4.0
    # n = _normal(n1 - n3, n2 - n4)

    # e2i is (npids,3,3)
    # e2 is (nelementsi,3,3)
    # e2i = np.array(e2_dict['shear'], dtype='float64')
    # e2 = e2i[ipids, :, :]
    # assert e2.shape[0] == nelementsi

    # [T^T][e][T]
    # theta_mcid = theta_mcid_dict[etype]
    # telem = transform_shell_material_coordinate_system(
    # cids, iaxes, theta_mcid, normal, p1, p2)
    # exx = eyy = ezz = 1.
    # exx, eyy, ezz = _breakdown_transform_shell(e2, telem)
    mpa = mass_per_area[ipids]
    npa = nsm_per_area[ipids]
    mass = mpa * area
    nsm = npa * area

    # assume the panel is square to calculate w; then multiply by t to get tw
    tw = thickness[ipids] * np.sqrt(area)
    assert len(tw) > 0, tw
    # Ax = tw * np.linalg.norm(np.cross(xaxis, normal), axis=1)
    # Ay = tw * np.linalg.norm(np.cross(yaxis, normal), axis=1)
    # Az = tw * np.linalg.norm(np.cross(zaxis, normal), axis=1)
    return centroid, mass, nsm, area


def _breakdown_ctetra(
    xyz_cid0: np.ndarray,
    nids: np.ndarray,
    nelementsi: int,
    etype: str,
    all_nids: np.ndarray,
    pids_dict: dict[str, list[float]],
    pids_per_volume_dict: dict[str, list[float]],
    mass_per_volume_dict: dict[str, list[float]],
):
    nids2 = nids[:, :4]

    rho = _solid_density(etype, pids_dict[etype], pids_per_volume_dict, mass_per_volume_dict)

    inids = np.searchsorted(all_nids, nids2.ravel()).reshape(nelementsi, 4)
    p1 = xyz_cid0[inids[:, 0], :]
    p2 = xyz_cid0[inids[:, 1], :]
    p3 = xyz_cid0[inids[:, 2], :]
    p4 = xyz_cid0[inids[:, 3], :]
    centroid = (p1 + p2 + p3 + p4) / 4.0
    a = p1 - p4
    b = np.cross(p2 - p4, p3 - p4)
    # volume = -dot(a, b) / 6.
    # volume = -np.tensordot(a, b, axes=1)
    volume = -np.einsum("ij,ij->i", a, b) / 6.0
    mass = rho * volume
    nsm = np.zeros(nelementsi, dtype="float64")
    # exx = eyy = ezz = 1.
    # e2 = None
    return centroid, mass, nsm


def _solid_density(
    etype: str,
    pids_list: list[int],
    pids_per_volume_dict: [dict, list[int]],
    mass_per_volume_dict: dict[str, list[float]],
) -> np.ndarray:
    card_types = ["PSOLID"]
    pids_list_ = []
    rho_list_ = []
    for card_type in card_types:
        if card_type == "PSOLID":
            pids_list_.append(pids_per_volume_dict[card_type])  # pid
            rho_list_.append(mass_per_volume_dict[card_type])  # rho
        else:
            raise RuntimeError(card_type)

    pids_array = np.hstack(pids_list_).astype("int64")
    rhos_array = np.hstack(rho_list_).astype("float64")

    isort = np.argsort(pids_array)
    pids_sorted = pids_array[isort]
    rho_sorted = rhos_array[isort]
    ipids = _breakdown_ipids(pids_sorted, np.asarray(pids_list), etype)
    rho = rho_sorted[ipids]
    return rho


def _breakdown_chexa(
    xyz_cid0: np.ndarray,
    nids: np.ndarray,
    nelementsi: int,
    etype: str,
    all_nids: np.ndarray,
    pids_dict: dict[str, list[float]],
    pids_per_volume_dict: dict[str, list[float]],
    mass_per_volume_dict: dict[str, list[float]],
):
    nids2 = nids[:, :8]

    rho = _solid_density(etype, pids_dict[etype], pids_per_volume_dict, mass_per_volume_dict)

    inids = np.searchsorted(all_nids, nids2.ravel()).reshape(nelementsi, 8)
    p1 = xyz_cid0[inids[:, 0], :]
    p2 = xyz_cid0[inids[:, 1], :]
    p3 = xyz_cid0[inids[:, 2], :]
    p4 = xyz_cid0[inids[:, 3], :]
    p5 = xyz_cid0[inids[:, 4], :]
    p6 = xyz_cid0[inids[:, 5], :]
    p7 = xyz_cid0[inids[:, 6], :]
    p8 = xyz_cid0[inids[:, 7], :]

    v13 = p1 - p3
    v24 = p2 - p4
    normal = np.cross(v13, v24)
    ni = np.linalg.norm(normal, axis=1)
    c1 = (p1 + p2 + p3 + p4) / 4.0
    area1 = 0.5 * ni

    v57 = p5 - p7
    v68 = p6 - p8
    normal = np.cross(v57, v68)
    ni = np.linalg.norm(normal, axis=1)
    c2 = (p5 + p6 + p7 + p8) / 4.0
    area2 = 0.5 * ni

    centroid = (c1 + c2) / 2.0
    volume = (area1 + area2) / 2.0 * np.linalg.norm(c1 - c2, axis=1)
    assert len(volume) == nelementsi, len(volume)

    mass = rho * volume
    nsm = np.zeros(nelementsi, dtype="float64")
    # exx = eyy = ezz = 1.
    # e2 = None
    return centroid, mass, nsm


def _breakdown_cpenta(
    xyz_cid0: np.ndarray,
    nids: np.ndarray,
    nelementsi: int,
    etype: str,
    all_nids: np.ndarray,
    pids_dict: dict[str, list[float]],
    pids_per_volume_dict: dict[str, list[float]],
    mass_per_volume_dict: dict[str, list[float]],
):
    nids2 = nids[:, :6]

    rho = _solid_density(etype, pids_dict[etype], pids_per_volume_dict, mass_per_volume_dict)

    inids = np.searchsorted(all_nids, nids2.ravel()).reshape(nelementsi, 6)
    p1 = xyz_cid0[inids[:, 0], :]
    p2 = xyz_cid0[inids[:, 1], :]
    p3 = xyz_cid0[inids[:, 2], :]
    p4 = xyz_cid0[inids[:, 3], :]
    p5 = xyz_cid0[inids[:, 4], :]
    p6 = xyz_cid0[inids[:, 5], :]

    c1 = (p1 + p2 + p3) / 3.0
    c2 = (p4 + p5 + p6) / 3.0
    centroid = (c1 + c2) / 2.0

    area1 = 0.5 * np.linalg.norm(np.cross(p3 - p1, p2 - p1), axis=1)
    area2 = 0.5 * np.linalg.norm(np.cross(p6 - p4, p5 - p4), axis=1)
    volume = (area1 + area2) / 2.0 * np.linalg.norm(c1 - c2, axis=1)
    volume = np.abs(volume)

    mass = rho * volume
    nsm = np.zeros(nelementsi, dtype="float64")
    # exx = eyy = ezz = 1.
    # e2 = None
    return centroid, mass, nsm


def _breakdown_cpyram(
    xyz_cid0: np.ndarray,
    nids: np.ndarray,
    nelementsi: int,
    etype: str,
    all_nids: np.ndarray,
    pids_dict: dict[str, list[float]],
    pids_per_volume_dict: dict[str, list[float]],
    mass_per_volume_dict: dict[str, list[float]],
):
    nids2 = nids[:, :5]

    rho = _solid_density(etype, pids_dict[etype], pids_per_volume_dict, mass_per_volume_dict)

    inids = np.searchsorted(all_nids, nids2.ravel()).reshape(nelementsi, 5)
    p1 = xyz_cid0[inids[:, 0], :]
    p2 = xyz_cid0[inids[:, 1], :]
    p3 = xyz_cid0[inids[:, 2], :]
    p4 = xyz_cid0[inids[:, 3], :]
    p5 = xyz_cid0[inids[:, 4], :]

    v13 = p1 - p3
    v24 = p2 - p4
    normal = np.cross(v13, v24)
    ni = np.linalg.norm(normal, axis=1)
    c1 = (p1 + p2 + p3 + p4) / 4.0
    area1 = 0.5 * ni

    centroid = (c1 + p5) / 2.0

    volume = area1 / 3.0 * np.linalg.norm(c1 - p5, axis=1)
    # volume = np.abs(volume)
    # return abs(volume)
    mass = rho * volume
    nsm = np.zeros(nelementsi, dtype="float64")
    # exx = eyy = ezz = 1.
    # e2 = None
    return centroid, mass, nsm


def plot_inertia(
    total_mass: np.ndarray, cg: np.ndarray, inertia: np.ndarray
) -> None:  # pragma: no cover
    ycg = cg[:, 1]
    ixx = inertia[:, 0]
    iyy = inertia[:, 1]
    izz = inertia[:, 2]
    isort = np.argsort(ycg)
    ycg2 = ycg[isort]

    mass2 = total_mass[isort]
    ixx2 = ixx[isort]
    iyy2 = iyy[isort]
    izz2 = izz[isort]

    # cumulative moi; we integrate from the right side (the iyy2[::-1]
    # and then reverse it with cumsum(...)[::-1]
    cmass = np.cumsum(mass2[::-1])[::-1]
    cixx = np.cumsum(ixx2[::-1])[::-1]
    ciyy = np.cumsum(iyy2[::-1])[::-1]
    cizz = np.cumsum(izz2[::-1])[::-1]

    # import matplotlib
    # matplotlib.use('Qt5cairo')
    import matplotlib.pyplot as plt

    figsize = (8.0, 6.0)
    dpi = 100
    fig = plt.figure(figsize=figsize, dpi=dpi)
    ax = fig.gca()
    ax.plot(ycg2, cmass / cmass[0], label="mass=%g" % cmass[0])
    ax.plot(ycg2, cixx / cixx[0], label="Ixx=%.3e" % cixx[0])
    ax.plot(ycg2, ciyy / ciyy[0], label="Iyy=%.3e" % ciyy[0])
    ax.plot(ycg2, cizz / cizz[0], label="Izz=%.3e" % cizz[0])
    ax.legend()
    ax.set_xlabel("y")
    ax.set_ylabel("Mass Moment of Inertia")
    ax.set_title("Mass Moment of Inertia vs Span")
    ax.grid(True)
    fig.savefig("moi vs span.png")
    # plt.show()


def _breakdown_property_dicts(
    model: BDF,
) -> tuple[
    dict[str, list[int]],
    dict[str, list[int]],
    dict[str, list[int]],
    dict[str, list[int]],
    dict[str, list[int]],
    dict[str, list[int]],
    dict[str, list[int]],
    dict[str, list[int]],
    dict[str, list[int]],
]:
    """helper method"""
    # pids_per_length_dict, mass_per_length_dict, nsm_per_length_dict,
    # pids_per_area_dict, mass_per_area_dict, nsm_per_area_dict, thickness_dict,
    # pids_per_volume_dict, mass_per_volume_dict
    pids_per_length_dict = defaultdict(list)
    mass_per_length_dict = defaultdict(list)
    nsm_per_length_dict = defaultdict(list)

    pids_per_area_dict = defaultdict(list)
    mass_per_area_dict = defaultdict(list)
    nsm_per_area_dict = defaultdict(list)
    thickness_dict = defaultdict(list)

    pids_per_volume_dict = defaultdict(list)
    mass_per_volume_dict = defaultdict(list)
    # e2_dict = defaultdict(list)
    # e3_dict = defaultdict(list)
    for pid, prop in sorted(model.properties.items()):
        ptype = prop.type
        if ptype in NO_MASS:
            continue

        if ptype in "PROD":
            pids_per_length_dict[ptype].append(pid)
            mid_ref = prop.mid_ref
            # Sei2, unused_Sei3 = get_mat_props_S(mid_ref)
            # e2_dict['rod'].append(Sei2)
            nsm_per_length_dict[ptype].append(prop.nsm)
            mass_per_length_dict[ptype].append(mid_ref.rho * prop.A)
        elif ptype in "PTUBE":
            pids_per_length_dict[ptype].append(pid)
            mid_ref = prop.mid_ref
            # Sei2, unused_Sei3 = get_mat_props_S(mid_ref)
            # e2_dict['tube'].append(Sei2)
            nsm_per_length_dict[ptype].append(prop.nsm)
            mass_per_length_dict[ptype].append(mid_ref.rho * prop.Area())

        elif ptype == "PBAR":
            pids_per_length_dict["bar"].append(pid)
            mid_ref = prop.mid_ref
            rhoi = prop.Rho()
            areai = prop.Area()
            nsmi = prop.Nsm()
            # Sei2, unused_Sei3 = get_mat_props_S(mid_ref)
            # e2_dict['bar'].append(Sei2)
            nsm_per_length_dict["bar"].append(nsmi)
            mass_per_length_dict["bar"].append(areai * rhoi)
        elif ptype == "PBARL":
            pids_per_length_dict["bar"].append(pid)
            mid_ref = prop.mid_ref
            rhoi = prop.Rho()
            areai = prop.Area()
            nsmi = prop.Nsm()
            # Sei2, unused_Sei3 = get_mat_props_S(mid_ref)
            # e2_dict['bar'].append(Sei2)
            nsm_per_length_dict["bar"].append(nsmi)
            mass_per_length_dict["bar"].append(areai * rhoi)

        elif ptype == "PBEAM":
            pids_per_length_dict["beam"].append(pid)
            mid_ref = prop.mid_ref
            rhoi = prop.Rho()
            areai = prop.Area()
            nsmi = prop.Nsm()
            # Sei2, unused_Sei3 = get_mat_props_S(mid_ref)
            # e2_dict['beam'].append(Sei2)
            nsm_per_length_dict["beam"].append(nsmi)
            mass_per_length_dict["beam"].append(areai * rhoi)
        elif ptype == "PBEAML":
            pids_per_length_dict["beam"].append(pid)
            mid_ref = prop.mid_ref
            rhoi = prop.Rho()
            areai = prop.Area()
            nsmi = prop.Nsm()
            # Sei2, unused_Sei3 = get_mat_props_S(mid_ref)
            # e2_dict['beam'].append(Sei2)
            nsm_per_length_dict["beam"].append(nsmi)
            mass_per_length_dict["beam"].append(areai * rhoi)
        elif prop.type == "PBCOMP":
            pids_per_length_dict["beam"].append(pid)
            mid_ref = prop.mid_ref
            mass_per_length = prop.MassPerLength()
            nsm_per_length = prop.nsm
            # nsm_n1 = (p1 + jhat * prop.m1 + khat * prop.m2)
            # nsm_n2 = (p2 + jhat * prop.m1 + khat * prop.m2)
            # nsm_centroid = (nsm_n1 + nsm_n2) / 2.
            # Sei2, unused_Sei3 = get_mat_props_S(mid_ref)
            # e2_dict['beam'].append(Sei2)
            nsm_per_length_dict["beam"].append(nsm_per_length)
            mass_per_length_dict["beam"].append(mass_per_length)

        elif ptype == "PSHELL":
            pids_per_area_dict["shell"].append(pid)
            mid_ref = prop.mid_ref
            rhoi = mid_ref.Rho()
            # ei2, ei3 = get_mat_props_S(mid_ref)

            # e2_dict['shell'].append(ei2)
            # e3_dict['shell'].append(ei3)

            # doesn't consider tflag
            # thickness = self.Thickness(tflag=tflag, tscales=tscales)
            thickness = prop.t

            mass_per_area_dict["shell"].append(rhoi * thickness)
            nsm_per_area_dict["shell"].append(prop.nsm)
            thickness_dict["shell"].append(thickness)
        elif ptype == "PSHEAR":
            pids_per_area_dict["shear"].append(pid)
            mid_ref = prop.mid_ref
            rhoi = mid_ref.Rho()
            # ei2, ei3 = get_mat_props_S(mid_ref)
            # e2_dict['shear'].append(ei2)
            # e3_dict['shear'].append(ei3)

            # doesn't consider tflag
            # thickness = self.Thickness(tflag=tflag, tscales=tscales)
            thickness = prop.t

            thickness_dict["shear"].append(thickness)
            mass_per_area_dict["shear"].append(rhoi * thickness)
            nsm_per_area_dict["shear"].append(prop.nsm)
        elif ptype == "PLPLANE":
            pids_per_area_dict["shell"].append(pid)
            mid_ref = prop.mid_ref
            rhoi = mid_ref.Rho()
            # ei2, ei3 = get_mat_props_S(mid_ref)
            # e2_dict['shell'].append(ei2)
            # e3_dict['shell'].append(ei3)

            # doesn't consider tflag
            # thickness = self.Thickness(tflag=tflag, tscales=tscales)
            thickness = 0.0

            thickness_dict["shell"].append(thickness)
            mass_per_area_dict["shell"].append(rhoi * thickness)
            model.log.warning("assuming nsm for PLPLANE is 0.0")
            nsm_per_area_dict["shell"].append(0.0)
            # nsm_per_area_dict['shell'].append(prop.nsm)
        elif ptype == "PPLANE":
            pids_per_area_dict["shell"].append(pid)
            mid_ref = prop.mid_ref
            rhoi = mid_ref.Rho()
            # ei2, ei3 = get_mat_props_S(mid_ref)
            # e2_dict['shell'].append(ei2)
            # e3_dict['shell'].append(ei3)

            thickness = prop.Thickness()
            thickness_dict["shell"].append(thickness)
            mass_per_area_dict["shell"].append(rhoi * thickness)
            nsm_per_area_dict["shell"].append(prop.nsm)
        elif ptype == "PMIC":
            # acoustic microphone property; massless (same as mass_properties).
            # Allowed on CROD, CTRIA3, CQUAD4, CHEXA, CPENTA, CTETRA, CPYRAM,
            # so register it in the length (CROD), area and volume tables.
            pids_per_length_dict["PROD"].append(pid)
            mass_per_length_dict["PROD"].append(0.0)
            nsm_per_length_dict["PROD"].append(0.0)

            pids_per_area_dict["shell"].append(pid)
            thickness_dict["shell"].append(0.0)
            mass_per_area_dict["shell"].append(0.0)
            nsm_per_area_dict["shell"].append(0.0)

            pids_per_volume_dict["PSOLID"].append(pid)
            mass_per_volume_dict["PSOLID"].append(0.0)
        elif ptype in ("PCOMP", "PCOMPG"):
            # PCOMPG has the same mids/thicknesses/lam layout as PCOMP;
            # the global ply ids don't affect mass
            pids_per_area_dict["shell"].append(pid)
            mids_ref = prop.mids_ref

            # rhoi = [mid_ref.Rho() for mid_ref in mids_ref]
            ksym = 2 if prop.is_symmetrical else 1
            mpai = [ksym * mid_ref.Rho() * t for mid_ref, t in zip(mids_ref, prop.thicknesses)]
            thickness = ksym * sum(prop.thicknesses)
            # nlayers = ksym * len(prop.thicknesses)
            # ti = np.zeros((nlayers, 3, 3), dtype='float64')
            # if prop.is_symmetrical:
            # theta = np.radians(np.hstack([
            # prop.thetas[::-1],
            # prop.thetas,
            # ]))
            # else:
            # theta = np.radians(prop.thetas)

            # st = np.sin(theta)
            # ct = np.cos(theta)
            # ti[:, 0, 0] = ct
            # ti[:, 1, 1] = ct
            # ti[:, 0, 1] = st
            # ti[:, 1, 0] = -st
            # ti[:, 2, 2] = 1.
            # T = ti @ ti
            # T = np.einsum('ijk,ikj->ijk', ti, ti)

            # [o] = [Q][e]
            # [e] = [S][o]
            # the material matrix [S] rotated into the element frame
            # T = [t][t]^T
            # [Sbar] = [T_inv][S][T_inv^T]
            # S02 = np.zeros((3, 3), dtype='float64')
            # for mid_ref, sti, cti in zip(prop.mids_ref, st, ct):
            # ti = np.array([
            # [cti, sti, 0.],
            # [-sti, cti, 0.],
            # [0., 0., 1.],
            # ])
            # T = [t][t]^T
            # T = ti.dot(ti.T)
            # print(ti)
            # print(T)
            # Tinv = np.linalg.inv(T)
            # Sei2, unused_Sei3 = get_mat_props_S(mid_ref)

            # [Sbar] = [T_inv][S][T_inv^T]
            # S02 += Tinv.dot(Sei2.dot(Tinv.T))

            # Q2 = np.linalg.inv(Sei2)
            # Q3 = np.linalg.inv(Sei3)

            # doesn't consider tflag
            # thickness = self.Thickness(tflag=tflag, tscales=tscales)
            # thickness = prop.thickness

            # e2_dict['shell'].append(S02)
            mass_per_area_dict["shell"].append(sum(mpai))
            nsm_per_area_dict["shell"].append(prop.nsm)
            thickness_dict["shell"].append(thickness)

        elif ptype == "PSOLID":
            pids_per_volume_dict[ptype].append(pid)
            mid_ref = prop.mid_ref
            rho = mid_ref.rho
            assert rho >= 0.0, rho
            mass_per_volume_dict[ptype].append(rho)
        elif ptype == "PCOMPLS":
            # TODO: not sure how this works...
            mpai = [mid_ref.Rho() * t for mid_ref, t in zip(prop.mids_ref, prop.thicknesses)]
            assert min(mpai) >= 0.0
            thickness = sum(prop.thicknesses)
            pids_per_volume_dict[ptype].append(pid)
            # mid_ref = prop.mids_ref
            mass_per_volume_dict[ptype].append(mpai)
        elif ptype == "PBEND":
            # the CBEND arc is evaluated per element in _get_mass
            pass
        else:
            model.log.warning(f"skipping mass_properties_breakdown for {ptype}")

    # for mid, material in sorted(model.materials.items()):
    # mtype = material.type
    # if mtype == 'MAT1':
    # rho = material.rho
    # elif mtype == 'MAT2':
    # rho = material.rho
    # elif mtype == 'MAT8':
    # rho = material.rho
    # else:
    # model.log.warning('skipping mass_properties_breakdown for %s' % mtype)
    # ---------------------------------------------------------------------------
    dicts = (
        pids_per_length_dict,
        mass_per_length_dict,
        nsm_per_length_dict,
        pids_per_area_dict,
        mass_per_area_dict,
        nsm_per_area_dict,
        thickness_dict,
        pids_per_volume_dict,
        mass_per_volume_dict,
        # e2_dict, e3_dict,
    )
    return dicts


def _bar_axes(
    all_nids: np.ndarray,
    xyz_cid0: np.ndarray,
    g0: np.ndarray,
    offt: np.ndarray,
    x: np.ndarray,
    nelements: int,
) -> np.ndarray:  # pragma: no cover
    ix = np.where(g0 == -1)[0]
    ig0 = np.where(g0 != -1)[0]

    g0 = g0[ig0]
    x = x[ix, :]
    jaxis = np.full((nelements, 3), np.nan, dtype="float64")
    if len(g0):
        offti = offt[ig0]
        nofft = len(offti)

        iggg = np.where(b"GGG" == offti)[0]
        iig0 = np.searchsorted(all_nids, g0)

        # print('iggg =', iggg, len(iggg))
        # print('x.shape', x.shape)
        # x[iggg, :]
        # jaxis[iggg, :]
        x = xyz_cid0[iig0, :]
        nggg = len(iggg)
        nofft_found = nggg
        if nggg:
            jaxis[iggg, :] = x
        if nofft != nofft_found:
            raise RuntimeError(offti)

    if len(x):
        offti = offt[ix]
        nofft = len(offti)
        # print('g0 =', g0)
        # print('x =', x)
        # print('offt =', offt)
        iggg = np.where(b"GGG" == offti)[0]
        # print('iggg =', iggg, len(iggg))
        # print('x.shape', x.shape)
        # x[iggg, :]
        # jaxis[iggg, :]
        nggg = len(iggg)
        nofft_found = nggg
        if nggg:
            jaxis[iggg, :] = x[iggg, :]
        if nofft != nofft_found:
            raise RuntimeError(offti)
    # print('xmax', x.max())
    assert np.abs(x).max() > 0.0, "x has nan values...only supports GGG"
    return jaxis


# def _breakdown_transform_shell(e2, telem):
# """helper method for the breakdown"""
# https://www.brown.edu/Departments/Engineering/Courses/EN224/anis_general/anis_general.htm
# et = np.einsum('nij,njk->nik', e2, telem)
# tet = np.einsum('nij,njk->nik', telem, et)
# print(tet[0, :, :])

# exx_inv = tet[:, 0, 0]
# eyy_inv = tet[:, 1, 1]
# ezz_inv = tet[:, 2, 2]
# exx = np.zeros(exx_inv.shape, dtype=exx_inv.dtype)
# eyy = np.zeros(eyy_inv.shape, dtype=eyy_inv.dtype)
# ezz = np.zeros(ezz_inv.shape, dtype=ezz_inv.dtype)
# assert abs(exx_inv.max()) >= 0., exx_inv
# iexx = np.where(exx_inv > 0)[0]
# ieyy = np.where(eyy_inv > 0)[0]
# iezz = np.where(ezz_inv > 0)[0]
# exx[iexx] = 1 / exx_inv[iexx]
# eyy[ieyy] = 1 / eyy_inv[ieyy]
# ezz[iezz] = 1 / ezz_inv[iezz]
# print(exx.tolist())
# return exx, eyy, ezz

def _check_scale(scale: Optional[float]) -> Optional[float]:
    if scale is None:
        return scale
    scale = float(scale)  # cast int to float
    return scale
