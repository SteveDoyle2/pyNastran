"""
Transforms nodal vectors and element stress/strain/force results into a
user-selected coordinate system (rectangular, cylindrical, or spherical).

The GUI uses these through the 'Transform' pulldown, but they are
GUI-independent::

    from pyNastran.op2.tools.result_transforms import (
        ResultGeometry, get_coord_axes, transform_vectors_to_coord)
    from pyNastran.op2.tools.nodal_averaging import PlateStressStrainData

    geometry = ResultGeometry.from_bdf(bdf_model)
    plates = PlateStressStrainData.from_op2(op2_model, 1, bdf_model=bdf_model)
    plates_cid1 = plates.transform_to_coord(1, geometry)
    eids, oxx = plates_cid1.get_result('xx', derivation='Max')

Frames
------
 - nodal vectors (displacement, SPC force, ...) are expected in the basic
   frame (the GUI calls ``OP2.transform_displacements_to_global`` first)
 - plate stress/strain/force is in the element frame (the OP2 is always in
   the element frame; PARAM,OMID only changes the f06/punch)
 - solid stress/strain is in the PSOLID CORDM frame (default=basic)

Each result row is rotated using the local axes of the target coordinate
system at that row's location (node for nodal/corner values, element
centroid for centroidal values), so cylindrical/spherical systems give
radial/tangential components.

Plate (2D) results are only rotated in-plane about the element normal; a
shell can never have out-of-plane stress (no zz/xz/yz terms are created,
and the existing transverse shears only rotate into each other).  The target
x-axis is projected onto the element plane and defines the new x-axis; if it
is (nearly) normal to the element, the projection is singular and the
transformed components are NaN (the invariants are unchanged).

Principal values, von Mises, and max shear are invariant, so they aren't
transformed (the GUI only offers 'Material' for them).

Composite ply results are in the ply frame: the element material axis
(THETA from the projected G1->G2 edge, or the MCID x-axis projected onto the
element) rotated by the PCOMP/PCOMPG ply THETA.  The projected target x-axis
replaces the ply 1-axis.
"""
from __future__ import annotations
from typing import Any, Optional, TYPE_CHECKING

import numpy as np

from pyNastran.femutils.coord_transforms import (
    cylindrical_rotation_matrix, spherical_rotation_matrix)
from pyNastran.bdf.cards.coordinate_systems import CORD2R, CORD2C, CORD2S
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.bdf import BDF
    from pyNastran.bdf.cards.coordinate_systems import Coord

# the as-output frame of element results
MATERIAL = 'Material'
# cid=0
GLOBAL = 'Global'

# if |projected target x| < this (0.06 degrees from the normal), the
# projection is singular and the transformed components are NaN
_PROJECTION_TOL = 1e-3
# NX SYSTEM(489)=PERPTOL=1e-8 degrees for MCID; NX fatals below this
_MCID_TOL = np.sin(np.radians(1e-8))

_SOLID_TYPES = {'CTETRA', 'CPENTA', 'CHEXA', 'CPYRAM'}
_SHELL_TYPES = {'CTRIA3', 'CTRIA6', 'CTRIAR', 'CQUAD4', 'CQUAD8', 'CQUADR'}
# OP2 element type -> number of corners; 144 is the CQUAD4 with corner output
PLATE_NCORNER_BY_ELEMENT_TYPE = {
    74: 3, 70: 3, 75: 3,           # CTRIA3, CTRIAR, CTRIA6
    33: 4, 144: 4, 64: 4, 82: 4,   # CQUAD4, CQUAD4-bilinear, CQUAD8, CQUADR
}
# the result columns that depend on the frame; everything else (fiber
# distance, principal values, von Mises, max shear, abs principal) is
# invariant and isn't transformed
PLATE_TRANSFORM_COLUMNS = (1, 2, 3, 4)           # xx, yy, xy, theta
SOLID_TRANSFORM_COLUMNS = (0, 1, 2, 3, 4, 5)     # xx, yy, zz, xy, yz, xz
COMPOSITE_TRANSFORM_COLUMNS = (0, 1, 2, 3, 4, 5)  # 11, 22, 12, 1z, 2z, angle
# composite OP2 element type -> number of corners
COMPOSITE_NCORNER_BY_ELEMENT_TYPE = {
    95: 4, 96: 4, 232: 4,          # CQUAD4, CQUAD8, CQUADR
    97: 3, 98: 3, 233: 3,          # CTRIA3, CTRIA6, CTRIAR
}


class ResultGeometry:
    """
    The geometry needed to transform results into another coordinate system.

    Attributes
    ----------
    coords : dict[int, Coord]
        the coordinate systems (cid=0 is required)
    node_id : (nnode,) int np.ndarray
        sorted node ids
    xyz_cid0 : (nnode, 3) float np.ndarray
        the node locations in the basic frame
    eid_to_nid_map : dict[int, list[int]]
        element id -> node ids (corner nodes first)
    element_cordm : dict[int, int]
        solid element id -> PSOLID CORDM (0=basic, -1=element frame)
    element_theta_mcid : dict[int, float | int]
        shell element id -> THETA (float, degrees) or MCID (int)
    element_pid : dict[int, int]
        shell element id -> property id
    property_ply_theta : dict[int, dict[int, float]]
        PCOMP/PCOMPG property id -> {ply id: ply THETA (degrees)}; PCOMP ply
        ids are 1, 2, ... (including LAM=SYM plies), PCOMPG are global ply ids
    """
    def __init__(self, coords: dict[int, Coord],
                 node_id: np.ndarray,
                 xyz_cid0: np.ndarray,
                 eid_to_nid_map: dict[int, list[int]],
                 element_cordm: Optional[dict[int, int]]=None,
                 element_theta_mcid: Optional[dict[int, float | int]]=None,
                 element_pid: Optional[dict[int, int]]=None,
                 property_ply_theta: Optional[dict[int, dict[int, float]]]=None):
        assert 0 in coords, 'cid=0 is required'
        assert len(node_id) == len(xyz_cid0), (len(node_id), xyz_cid0.shape)
        self.coords = coords
        self.node_id = np.asarray(node_id)
        self.xyz_cid0 = np.asarray(xyz_cid0, dtype='float64')
        self.eid_to_nid_map = eid_to_nid_map
        self.element_cordm = {} if element_cordm is None else element_cordm
        self.element_theta_mcid = {} if element_theta_mcid is None else element_theta_mcid
        self.element_pid = {} if element_pid is None else element_pid
        self.property_ply_theta = {} if property_ply_theta is None else property_ply_theta

    @classmethod
    def from_bdf(cls, bdf_model: BDF) -> ResultGeometry:
        """builds the geometry from a cross-referenced BDF"""
        out = bdf_model.get_xyz_in_coord_array(cid=0, fdtype='float64', idtype='int64')
        nid_cp_cd, xyz_cid0 = out[0], out[1]
        node_id = nid_cp_cd[:, 0]
        isort = np.argsort(node_id)
        eid_to_nid_map = {eid: elem.node_ids for eid, elem in bdf_model.elements.items()}
        element_theta_mcid, element_pid, property_ply_theta = get_shell_material_info(bdf_model)
        return cls(bdf_model.coords, node_id[isort], xyz_cid0[isort, :], eid_to_nid_map,
                   element_cordm=get_solid_cordm(bdf_model),
                   element_theta_mcid=element_theta_mcid,
                   element_pid=element_pid,
                   property_ply_theta=property_ply_theta)

    @property
    def coord_ids(self) -> list[int]:
        return sorted(self.coords)

    def node_xyz(self, nids: np.ndarray) -> np.ndarray:
        """gets the basic xyz of the nodes"""
        inode = np.searchsorted(self.node_id, nids)
        inode = np.clip(inode, 0, len(self.node_id) - 1)
        if not np.array_equal(self.node_id[inode], nids):
            missing = np.setdiff1d(nids, self.node_id)
            raise KeyError(f'missing nodes={missing.tolist()}')
        return self.xyz_cid0[inode, :]

    def element_nodes(self, eids: np.ndarray, ncorner: np.ndarray,
                      ) -> np.ndarray:
        """
        Gets the corner nodes for each element.

        Returns
        -------
        nids : (nelement, ncorner_max) int np.ndarray
            0 for unused slots (e.g., the 4th node of a CTRIA3)
        """
        nmax = int(ncorner.max()) if len(ncorner) else 0
        nids = np.zeros((len(eids), nmax), dtype='int64')
        for i, (eid, nc) in enumerate(zip(eids.tolist(), ncorner.tolist())):
            nids[i, :nc] = self.eid_to_nid_map[eid][:nc]
        return nids


def get_solid_cordm(bdf_model: BDF) -> dict[int, int]:
    """solid element id -> PSOLID CORDM; non-PSOLID properties are assumed basic"""
    element_cordm = {}
    for eid, elem in bdf_model.elements.items():
        if elem.type not in _SOLID_TYPES:
            continue
        prop = bdf_model.properties.get(elem.pid)
        cordm = getattr(prop, 'cordm', 0) if prop is not None else 0
        element_cordm[eid] = 0 if cordm is None else cordm
    return element_cordm


def get_shell_material_info(bdf_model: BDF) -> tuple[dict[int, float | int],
                                                     dict[int, int],
                                                     dict[int, dict[int, float]]]:
    """
    Gets the shell material orientation and composite ply angles.

    Returns
    -------
    element_theta_mcid : dict[int, float | int]
        shell element id -> THETA (float) or MCID (int)
    element_pid : dict[int, int]
        shell element id -> property id
    property_ply_theta : dict[int, dict[int, float]]
        PCOMP/PCOMPG property id -> {ply id: ply THETA}
    """
    element_theta_mcid = {}
    element_pid = {}
    for eid, elem in bdf_model.elements.items():
        if elem.type not in _SHELL_TYPES:
            continue
        theta_mcid = elem.theta_mcid
        element_theta_mcid[eid] = 0.0 if theta_mcid is None else theta_mcid
        element_pid[eid] = elem.pid

    property_ply_theta = {}
    for pid, prop in bdf_model.properties.items():
        if prop.type == 'PCOMP':
            property_ply_theta[pid] = {iply + 1: float(theta)
                                       for iply, theta in enumerate(prop.get_thetas())}
        elif prop.type == 'PCOMPG':
            property_ply_theta[pid] = {ply_id: float(theta) for ply_id, theta in
                                       zip(prop.global_ply_ids, prop.get_thetas())}
    return element_theta_mcid, element_pid, property_ply_theta


def is_transformable_result(case_tuple: Any, columns: tuple[int, ...]) -> bool:
    """
    Does the result depend on the frame?

    Parameters
    ----------
    case_tuple : (itime, iresult, header) | Any
        the GUI result name; anything else is not transformable
    columns : tuple[int, ...]
        e.g., PLATE_TRANSFORM_COLUMNS
    """
    if not isinstance(case_tuple, tuple) or len(case_tuple) < 2:
        return False
    iresult = case_tuple[1]
    return isinstance(iresult, (int, np.integer)) and int(iresult) in columns


def get_transform_names(coord_ids: list[int], include_material: bool) -> list[str]:
    """
    Gets the GUI transform names.

    Nodal results: ['Global', 'Coord 1', 'Coord 2', ...]
    Element results: ['Material', 'Global', 'Coord 1', ...]
    """
    names = [MATERIAL] if include_material else []
    names.append(GLOBAL)
    names.extend(f'Coord {cid}' for cid in sorted(coord_ids) if cid != 0)
    return names


def transform_name_to_cid(name: str) -> Optional[int]:
    """'Material' -> None (no transform); 'Global' -> 0; 'Coord 5' -> 5"""
    if name in {MATERIAL, ''}:
        return None
    if name == GLOBAL:
        return 0
    word, cid = name.split()
    assert word == 'Coord', name
    return int(cid)


def create_coord(cid: int, coord_type: str,
                 origin: np.ndarray, zaxis: np.ndarray, xzplane: np.ndarray,
                 coords: dict[int, Coord], rid: int=0) -> Coord:
    """
    Creates a CORD2R/CORD2C/CORD2S from 3 points (e.g., for the GUI
    'Create Coordinate System' menu) without adding it to ``coords``.

    Parameters
    ----------
    cid : int
        the new coordinate system id (> 0; must not be in coords)
    coord_type : str
        'R' (rectangular), 'C' (cylindrical), 'S' (spherical)
    origin, zaxis, xzplane : (3, ) float ndarray
        the origin, a point on the z-axis, and a point in the xz-plane
        in the coordinates of ``rid`` (e.g., (R, theta, z) for a
        cylindrical rid, with theta in degrees)
    coords : dict[int, Coord]
        the existing coordinate systems (cross-referenced)
    rid : int; default=0
        the reference coordinate system of the points

    Returns
    -------
    coord : CORD2R/CORD2C/CORD2S
        the new coordinate system with rid=0 (the points are converted
        to the basic frame)

    Raises
    ------
    ValueError
        invalid/duplicate cid, unknown rid/coord_type, or degenerate points
        (coincident points or a colinear xz-plane point)

    Notes
    -----
    The coord is stored with rid=0 so it's resolved immediately and
    doesn't depend on ``rid`` being cross-referenced.
    """
    coord_classes = {'R': CORD2R, 'C': CORD2C, 'S': CORD2S}
    if coord_type not in coord_classes:
        raise ValueError(f'coord_type={coord_type!r} must be R, C, or S')
    if not isinstance(cid, (int, np.integer)) or cid <= 0:
        raise ValueError(f'cid={cid!r} must be a positive integer')
    if cid in coords:
        raise ValueError(f'cid={cid} already exists')
    if rid not in coords:
        raise ValueError(f'rid={rid} does not exist')

    rid_coord = coords[rid]
    xyz = np.array([origin, zaxis, xzplane], dtype='float64')
    assert xyz.shape == (3, 3), xyz.shape
    if rid != 0:
        xyz = np.array([rid_coord.transform_node_to_global(xyzi) for xyzi in xyz])

    origin2, zaxis2, xzplane2 = xyz
    z = zaxis2 - origin2
    xz = xzplane2 - origin2
    scale = max(np.abs(xyz).max(), 1.0)
    if np.linalg.norm(z) <= 1e-12 * scale:
        raise ValueError('the z-axis point is the same as the origin')
    if np.linalg.norm(np.cross(z, xz)) <= 1e-12 * scale ** 2:
        raise ValueError('the xz-plane point is on the z-axis')
    coord = coord_classes[coord_type](
        cid, origin2, zaxis2, xzplane2, rid=0,
        comment=f'created in the GUI (points from rid={rid})')
    return coord


def get_coord_axes(coord: Coord, xyz_cid0: np.ndarray) -> np.ndarray:
    """
    Gets the local unit axes of a coordinate system at each point.

    Parameters
    ----------
    coord : Coord
        rectangular, cylindrical (R, theta, Z), or spherical (R, theta, phi)
    xyz_cid0 : (n, 3) float np.ndarray
        the points in the basic frame

    Returns
    -------
    axes : (n, 3, 3) float np.ndarray
        row k is local axis k in the basic frame, so
        v_local = axes @ v_basic and v_basic = axes.T @ v_local

    Notes
    -----
    On the axis of a cylindrical/spherical system, theta (and phi) are
    undefined; the local rectangular x-axis is used (theta=0).
    """
    xyz_cid0 = np.asarray(xyz_cid0, dtype='float64').reshape(-1, 3)
    npoint = len(xyz_cid0)
    beta = coord.beta()  # rows: i, j, k in basic
    coord_type = coord.type[-1]  # CORD2R -> R
    if coord_type == 'R':
        return np.repeat(beta[np.newaxis, :, :], npoint, axis=0)

    local = coord.transform_node_to_local_array(xyz_cid0)
    if coord_type == 'C':
        # v_rect = rotation @ v_rtz
        rotation = cylindrical_rotation_matrix(np.radians(local[:, 1]))
    elif coord_type == 'S':
        rotation = spherical_rotation_matrix(np.radians(local[:, 1]), np.radians(local[:, 2]))
    else:  # pragma: no cover
        raise NotImplementedError(coord.type)
    # v_basic = beta.T @ rotation @ v_local -> axes = rotation.T @ beta
    axes = np.einsum('nji,jk->nik', rotation, beta)
    return axes


def transform_vectors_to_coord(vectors: np.ndarray, axes: np.ndarray) -> np.ndarray:
    """
    Transforms basic vectors into the local frames.

    Parameters
    ----------
    vectors : (..., n, 3) float/complex np.ndarray
        the vectors in the basic frame
    axes : (n, 3, 3) float np.ndarray
        see get_coord_axes

    Returns
    -------
    vectors_local : (..., n, 3) np.ndarray
    """
    return np.einsum('nij,...nj->...ni', axes, vectors)


def transform_vectors_to_basic(vectors: np.ndarray, axes: np.ndarray) -> np.ndarray:
    """inverse of transform_vectors_to_coord"""
    return np.einsum('nji,...nj->...ni', axes, vectors)


#------------------------------------------------------------------------------
# plates
def get_plate_element_axes(xyz_corner: np.ndarray, ncorner: np.ndarray) -> np.ndarray:
    """
    Gets the Nastran element coordinate system (the plate stress/strain/force
    output frame).

    Parameters
    ----------
    xyz_corner : (n, 4, 3) float np.ndarray
        the corner node locations in the basic frame; the 4th row is unused
        for triangles
    ncorner : (n,) int np.ndarray
        3 (CTRIA3/CTRIA6/CTRIAR) or 4 (CQUAD4/CQUAD8/CQUADR)

    Returns
    -------
    axes : (n, 3, 3) float np.ndarray
        rows are the element x, y, and normal (z) axes in the basic frame

    Notes
    -----
    - CTRIAx: x is G1->G2; z = (G2-G1) x (G3-G1)
    - CQUADx: z = (G3-G1) x (G4-G2); x bisects the diagonals
      (unit(G3-G1) - unit(G4-G2)), which is G1->G2 for a rectangle.  This is
      not the G1->G2 projection used by CQUAD4.element_coordinate_system.
    - Validated against NX 2412 (skewed CQUAD4/CTRIA3 patch test).
    - CTRIA6/CQUAD8 use the corner nodes, so curved elements use a single
      (flat) frame.  TODO: NX uses a local tangent frame at each point of a
      curved element.
    """
    xyz1 = xyz_corner[:, 0, :]
    xyz2 = xyz_corner[:, 1, :]
    xyz3 = xyz_corner[:, 2, :]
    xyz4 = xyz_corner[:, 3, :]
    nelement = len(ncorner)
    axes = np.zeros((nelement, 3, 3), dtype='float64')

    itri = np.where(ncorner == 3)[0]
    iquad = np.where(ncorner == 4)[0]
    assert len(itri) + len(iquad) == nelement, f'ncorner must be 3 or 4; {np.unique(ncorner)}'
    if len(itri):
        x = xyz2[itri] - xyz1[itri]
        z = np.cross(x, xyz3[itri] - xyz1[itri])
        axes[itri, 0, :] = _unit(x)
        axes[itri, 2, :] = _unit(z)
    if len(iquad):
        d13 = _unit(xyz3[iquad] - xyz1[iquad])
        d24 = _unit(xyz4[iquad] - xyz2[iquad])
        axes[iquad, 0, :] = _unit(d13 - d24)
        axes[iquad, 2, :] = _unit(np.cross(d13, d24))
    axes[:, 1, :] = np.cross(axes[:, 2, :], axes[:, 0, :])
    return axes


def get_plate_element_axes_from_geometry(geometry: ResultGeometry,
                                         element_id: np.ndarray,
                                         ncorner: np.ndarray,
                                         ) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets the element frames and centroids of plate elements.

    Parameters
    ----------
    geometry : ResultGeometry
        the nodes/connectivity
    element_id : (n,) int np.ndarray
        the plate element ids
    ncorner : (n,) int np.ndarray
        3 (tri) or 4 (quad)

    Returns
    -------
    element_axes : (n, 3, 3) float np.ndarray
        see get_plate_element_axes
    centroid : (n, 3) float np.ndarray
        the mean of the corner nodes
    """
    xyz_corner = _get_corner_xyz(geometry, element_id, ncorner)
    element_axes = get_plate_element_axes(xyz_corner, ncorner)
    centroid = xyz_corner.sum(axis=1) / ncorner[:, np.newaxis]
    return element_axes, centroid


def get_plate_material_axes(geometry: ResultGeometry,
                            element_id: np.ndarray,
                            ncorner: np.ndarray,
                            ) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets the shell material coordinate system (the composite ply 0 degree
    direction).

    Returns
    -------
    material_axes : (n, 3, 3) float np.ndarray
        rows are the material x, y, z axes in the basic frame; NaN where the
        MCID x-axis is normal to the element (NX fatals)
    centroid : (n, 3) float np.ndarray

    Notes
    -----
    Validated against NX 2412 (skewed PCOMP patch; THETA and MCID give the
    same ply stresses):
     - the normal is the element z-axis (G1-G3 x G2-G4 for quads)
     - THETA is measured from the G1->G2 edge projected onto the element
       (not the element x-axis, which bisects the diagonals)
     - MCID: the MCID x-axis is projected along the normal onto the
       element.  A cylindrical/spherical MCID uses its local axes at the
       centroid (not validated).
    """
    xyz_corner = _get_corner_xyz(geometry, element_id, ncorner)
    element_axes = get_plate_element_axes(xyz_corner, ncorner)
    centroid = xyz_corner.sum(axis=1) / ncorner[:, np.newaxis]
    normal = element_axes[:, 2, :]

    theta_mcid = [geometry.element_theta_mcid.get(eid, 0.0) for eid in element_id.tolist()]
    is_mcid = np.array([isinstance(value, (int, np.integer)) for value in theta_mcid])
    material_x = np.zeros((len(element_id), 3), dtype='float64')

    itheta = np.where(~is_mcid)[0]
    if len(itheta):
        g12 = _unit(_project(xyz_corner[itheta, 1, :] - xyz_corner[itheta, 0, :], normal[itheta]))
        y12 = np.cross(normal[itheta], g12)
        theta = np.radians(np.array([theta_mcid[i] for i in itheta], dtype='float64'))
        material_x[itheta] = (np.cos(theta)[:, np.newaxis] * g12 +
                              np.sin(theta)[:, np.newaxis] * y12)

    mcids = np.array([theta_mcid[i] if is_mcid[i] else -1 for i in range(len(element_id))])
    for mcid in np.unique(mcids[is_mcid]).tolist():
        imcid = np.where(mcids == mcid)[0]
        axes = get_coord_axes(geometry.coords[mcid], centroid[imcid])
        xproj = _project(axes[:, 0, :], normal[imcid])
        norm = np.linalg.norm(xproj, axis=1)
        is_singular = norm < _MCID_TOL
        norm[is_singular] = np.nan
        material_x[imcid] = xproj / norm[:, np.newaxis]

    material_axes = np.zeros(element_axes.shape, dtype='float64')
    material_axes[:, 0, :] = material_x
    material_axes[:, 1, :] = np.cross(normal, material_x)
    material_axes[:, 2, :] = normal
    return material_axes, centroid


def get_plate_rotation(element_axes: np.ndarray,
                       coord_axes: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets the in-plane rotation from the element frame to the projected
    target frame.

    Parameters
    ----------
    element_axes : (n, 3, 3) float np.ndarray
        rows are the element x, y, z axes (see get_plate_element_axes)
    coord_axes : (n, 3, 3) float np.ndarray
        rows are the target x, y, z axes (see get_coord_axes)

    Returns
    -------
    cos, sin : (n,) float np.ndarray
        the angle from the element x-axis to the projected target x-axis
        (positive about the element normal); NaN where the target x-axis
        is within 0.06 degrees of the normal (singular projection)
    """
    normal = element_axes[:, 2, :]
    target_x = _project(coord_axes[:, 0, :], normal)
    norm_x = np.linalg.norm(target_x, axis=1)
    # the target x-axis is (nearly) normal to the plate -> singular -> NaN
    norm_x[norm_x < _PROJECTION_TOL] = np.nan
    target_x /= norm_x[:, np.newaxis]
    cos = np.einsum('ni,ni->n', target_x, element_axes[:, 0, :])
    sin = np.einsum('ni,ni->n', target_x, element_axes[:, 1, :])
    return cos, sin


def rotate_tensor_2d(sxx: np.ndarray, syy: np.ndarray, sxy: np.ndarray,
                     cos: np.ndarray, sin: np.ndarray,
                     ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Rotates a 2D (tensor shear) stress-like quantity into a frame rotated by
    theta (cos, sin) about the normal.
    """
    cos2 = cos * cos
    sin2 = sin * sin
    sincos = sin * cos
    sxx2 = sxx * cos2 + syy * sin2 + 2 * sxy * sincos
    syy2 = sxx * sin2 + syy * cos2 - 2 * sxy * sincos
    sxy2 = (syy - sxx) * sincos + sxy * (cos2 - sin2)
    return sxx2, syy2, sxy2


def transform_plate_stress_data(data: np.ndarray,
                                cos: np.ndarray, sin: np.ndarray,
                                is_stress: bool) -> np.ndarray:
    """
    Rotates plate stress/strain data.

    Parameters
    ----------
    data : (ntime, n, nlayer, 8) float np.ndarray
        [fiber, xx, yy, xy, theta, max_principal, min_principal, ovm/max_shear]
    cos, sin : (n,) float np.ndarray
        see get_plate_rotation
    is_stress : bool
        strains use engineering shear (gamma_xy = 2 * eps_xy)

    Returns
    -------
    data2 : (ntime, n, nlayer, 8) float np.ndarray
        a copy; xx, yy, xy, and theta are changed

    Notes
    -----
    The principal values and von Mises/max shear are invariant.  theta is
    the angle of the max principal value from the new x-axis
    (0.5 * atan2(2*txy, oxx-oyy) in degrees; matches Nastran).
    """
    shear_factor = 1.0 if is_stress else 0.5
    cosi = cos[np.newaxis, :, np.newaxis]
    sini = sin[np.newaxis, :, np.newaxis]
    data2 = data.copy()
    sxx, syy, sxy = rotate_tensor_2d(
        data[..., 1], data[..., 2], data[..., 3] * shear_factor, cosi, sini)
    data2[..., 1] = sxx
    data2[..., 2] = syy
    data2[..., 3] = sxy / shear_factor
    data2[..., 4] = np.degrees(0.5 * np.arctan2(2 * sxy, sxx - syy))
    return data2


def transform_plate_force_data(data: np.ndarray,
                               cos: np.ndarray, sin: np.ndarray) -> np.ndarray:
    """
    Rotates plate forces.

    Parameters
    ----------
    data : (ntime, n, 8) float np.ndarray
        [mx, my, mxy, bmx, bmy, bmxy, tx, ty]; membrane forces/length,
        bending moments/length, and transverse shears/length
    cos, sin : (n,) float np.ndarray
        see get_plate_rotation

    Returns
    -------
    data2 : (ntime, n, 8) float np.ndarray
        a copy
    """
    cosi = cos[np.newaxis, :]
    sini = sin[np.newaxis, :]
    data2 = data.copy()
    for i0 in (0, 3):
        data2[..., i0], data2[..., i0+1], data2[..., i0+2] = rotate_tensor_2d(
            data[..., i0], data[..., i0+1], data[..., i0+2], cosi, sini)
    tx = data[..., 6]
    ty = data[..., 7]
    data2[..., 6] = cosi * tx + sini * ty
    data2[..., 7] = -sini * tx + cosi * ty
    return data2


def transform_composite_data(data: np.ndarray,
                             cos: np.ndarray, sin: np.ndarray,
                             ply_theta: np.ndarray,
                             is_stress: bool) -> np.ndarray:
    """
    Rotates composite ply stress/strain from the ply frame to the projected
    target frame.

    Parameters
    ----------
    data : (ntime, n, nply, 9) float np.ndarray
        [o11, o22, t12, t1z, t2z, angle, major, minor, ovm/max_shear]
    cos, sin : (n,) float np.ndarray
        the angle from the material x-axis to the projected target x-axis
        (see get_plate_rotation with the material axes)
    ply_theta : (n, nply) float np.ndarray
        the ply angles (degrees) from the material x-axis
    is_stress : bool
        strains use engineering shear (e12, e1z, e2z)

    Returns
    -------
    data2 : (ntime, n, nply, 9) float np.ndarray
        a copy; o11, o22, t12 are the target xx, yy, xy; t1z, t2z are the
        target xz, yz; the angle is the principal angle from the target
        x-axis; the principal and von Mises values are unchanged
    """
    # angle from the ply 1-axis to the target x-axis = psi - ply_theta
    psi = np.arctan2(sin, cos)[:, np.newaxis]
    phi = psi - np.radians(ply_theta)
    cosi = np.cos(phi)[np.newaxis, :, :]
    sini = np.sin(phi)[np.newaxis, :, :]
    shear_factor = 1.0 if is_stress else 0.5
    data2 = data.copy()
    s11, s22, s12 = rotate_tensor_2d(
        data[..., 0], data[..., 1], data[..., 2] * shear_factor, cosi, sini)
    data2[..., 0] = s11
    data2[..., 1] = s22
    data2[..., 2] = s12 / shear_factor
    t1z = data[..., 3]
    t2z = data[..., 4]
    data2[..., 3] = cosi * t1z + sini * t2z
    data2[..., 4] = -sini * t1z + cosi * t2z
    data2[..., 5] = np.degrees(0.5 * np.arctan2(2 * s12, s11 - s22))
    return data2


#------------------------------------------------------------------------------
# solids
def get_solid_material_axes(geometry: ResultGeometry,
                            row_eids: np.ndarray,
                            row_xyz: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets the solid stress output frame (PSOLID CORDM) for each result row.

    Returns
    -------
    axes : (n, 3, 3) float np.ndarray
        see get_coord_axes
    is_valid : (n,) bool np.ndarray
        False for CORDM=-1 (element frame); TODO: not supported
    """
    nrow = len(row_eids)
    cordm = np.array([geometry.element_cordm.get(eid, 0) for eid in row_eids.tolist()],
                     dtype='int64')
    axes = np.zeros((nrow, 3, 3), dtype='float64')
    is_valid = cordm >= 0
    for cid in np.unique(cordm[is_valid]).tolist():
        irow = np.where(cordm == cid)[0]
        axes[irow] = get_coord_axes(geometry.coords[cid], row_xyz[irow])
    return axes, is_valid


def transform_solid_stress_data(data: np.ndarray,
                                material_axes: np.ndarray,
                                coord_axes: np.ndarray,
                                is_stress: bool) -> np.ndarray:
    """
    Rotates solid stress/strain data.

    Parameters
    ----------
    data : (ntime, n, 10) float np.ndarray
        [xx, yy, zz, xy, yz, xz, max, mid, min, ovm/max_shear]
    material_axes : (n, 3, 3) float np.ndarray
        the output (CORDM) frame of each row; see get_solid_material_axes
    coord_axes : (n, 3, 3) float np.ndarray
        the target frame of each row; see get_coord_axes
    is_stress : bool
        strains use engineering shear

    Returns
    -------
    data2 : (ntime, n, 10) float np.ndarray
        a copy; the principal values and von Mises/max shear are invariant
    """
    shear_factor = 1.0 if is_stress else 0.5
    # a = target <- material
    a = np.einsum('nij,nkj->nik', coord_axes, material_axes)
    sxx, syy, szz = data[..., 0], data[..., 1], data[..., 2]
    sxy = data[..., 3] * shear_factor
    syz = data[..., 4] * shear_factor
    sxz = data[..., 5] * shear_factor
    tensor = np.stack([
        np.stack([sxx, sxy, sxz], axis=-1),
        np.stack([sxy, syy, syz], axis=-1),
        np.stack([sxz, syz, szz], axis=-1),
    ], axis=-2)  # (ntime, n, 3, 3)
    tensor2 = np.einsum('nij,...njk,nlk->...nil', a, tensor, a)
    data2 = data.copy()
    data2[..., 0] = tensor2[..., 0, 0]
    data2[..., 1] = tensor2[..., 1, 1]
    data2[..., 2] = tensor2[..., 2, 2]
    data2[..., 3] = tensor2[..., 0, 1] / shear_factor
    data2[..., 4] = tensor2[..., 1, 2] / shear_factor
    data2[..., 5] = tensor2[..., 0, 2] / shear_factor
    return data2


def _unit(vectors: np.ndarray) -> np.ndarray:
    return vectors / np.linalg.norm(vectors, axis=1)[:, np.newaxis]


def _project(vectors: np.ndarray, normal: np.ndarray) -> np.ndarray:
    """projects vectors onto the plane with the given unit normal"""
    dot = np.einsum('ni,ni->n', vectors, normal)
    return vectors - dot[:, np.newaxis] * normal


def _get_corner_xyz(geometry: ResultGeometry, element_id: np.ndarray,
                    ncorner: np.ndarray) -> np.ndarray:
    """(n, 4, 3) corner locations; the 4th row is 0 for triangles"""
    nids = geometry.element_nodes(element_id, ncorner)
    xyz_corner = np.zeros((len(element_id), 4, 3), dtype='float64')
    for icorner in range(nids.shape[1]):
        iexist = nids[:, icorner] > 0
        xyz_corner[iexist, icorner, :] = geometry.node_xyz(nids[iexist, icorner])
    return xyz_corner
