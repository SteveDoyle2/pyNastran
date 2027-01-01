"""
Transforms nodal vectors and element stress/strain/force results into a
user-selected coordinate system (rectangular, cylindrical, or spherical).

The GUI uses these through the 'Transform' pulldown, but they are
GUI-independent::

    from pyNastran.op2.tools.result_transforms import (
        ResultGeometry, get_coord_axes, transform_vectors_to_coord)
    from pyNastran.op2.tools.results.nodal_averaging import PlateStressStrainData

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

For a cylindrical/spherical system, plates project the system's z-axis
(the cylinder axis) instead of its x-axis, and y is the hoop (+theta/+phi)
direction, so a cylindrical skin gives xx=axial, yy=hoop regardless of the
element normal direction (see get_plate_transform).  Where z is normal to
the plate (end caps), the local R axis is projected instead (xx=radial,
yy=hoop).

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

# element/ply/material/global frame names for the GUI 'Transform' pulldown
PLY = 'Ply'
MATERIAL = 'Material'
ELEMENT = 'Element'
GLOBAL = 'Global'

# Patran-style nodal averaging domain names
AVERAGING_DOMAIN_ALL = 'All'
AVERAGING_DOMAIN_PROPERTY = 'By Property'
AVERAGING_DOMAIN_MATERIAL = 'By Material'
AVERAGING_DOMAIN_ELEMENT_TYPE = 'By Element Type'
AVERAGING_DOMAIN_NONE = 'None'
AVERAGING_DOMAINS = (
    AVERAGING_DOMAIN_ALL,
    AVERAGING_DOMAIN_PROPERTY,
    AVERAGING_DOMAIN_MATERIAL,
    AVERAGING_DOMAIN_ELEMENT_TYPE,
    AVERAGING_DOMAIN_NONE,
)
_AVERAGING_DOMAIN_ALIASES = {
    'all': AVERAGING_DOMAIN_ALL,
    'all entities': AVERAGING_DOMAIN_ALL,
    'property': AVERAGING_DOMAIN_PROPERTY,
    'by property': AVERAGING_DOMAIN_PROPERTY,
    'pid': AVERAGING_DOMAIN_PROPERTY,
    'material': AVERAGING_DOMAIN_MATERIAL,
    'by material': AVERAGING_DOMAIN_MATERIAL,
    'mid': AVERAGING_DOMAIN_MATERIAL,
    'element type': AVERAGING_DOMAIN_ELEMENT_TYPE,
    'by element type': AVERAGING_DOMAIN_ELEMENT_TYPE,
    'etype': AVERAGING_DOMAIN_ELEMENT_TYPE,
    'none': AVERAGING_DOMAIN_NONE,
    'unaveraged': AVERAGING_DOMAIN_NONE,
    'element': AVERAGING_DOMAIN_NONE,
}


def normalize_averaging_domain(domain: str) -> str:
    """Normalizes a Patran-style averaging domain name to its canonical form."""
    if not isinstance(domain, str):
        raise ValueError(f'averaging_domain={domain!r} must be a string; '
                         f'allowed={list(AVERAGING_DOMAINS)}')
    key = domain.strip().lower()
    if key in _AVERAGING_DOMAIN_ALIASES:
        return _AVERAGING_DOMAIN_ALIASES[key]
    raise ValueError(f'averaging_domain={domain!r} is not supported; '
                     f'allowed={list(AVERAGING_DOMAINS)}')


# Patran-style nodal averaging method names (order of tensor derivation vs nodal averaging)
AVERAGING_METHOD_DERIVE_AVERAGE = 'Derive/Average'
AVERAGING_METHOD_AVERAGE_DERIVE = 'Average/Derive'
AVERAGING_METHODS = (
    AVERAGING_METHOD_DERIVE_AVERAGE,
    AVERAGING_METHOD_AVERAGE_DERIVE,
)
_AVERAGING_METHOD_ALIASES = {
    'derive/average': AVERAGING_METHOD_DERIVE_AVERAGE,
    'derive_average': AVERAGING_METHOD_DERIVE_AVERAGE,
    'derive/avg': AVERAGING_METHOD_DERIVE_AVERAGE,
    'derive_avg': AVERAGING_METHOD_DERIVE_AVERAGE,
    'average/derive': AVERAGING_METHOD_AVERAGE_DERIVE,
    'average_derive': AVERAGING_METHOD_AVERAGE_DERIVE,
    'avg/derive': AVERAGING_METHOD_AVERAGE_DERIVE,
    'avg_derive': AVERAGING_METHOD_AVERAGE_DERIVE,
}


def normalize_averaging_method(method: str) -> str:
    """Normalizes a Patran-style averaging method name to its canonical form."""
    if not isinstance(method, str):
        raise ValueError(f'averaging_method={method!r} must be a string; '
                         f'allowed={list(AVERAGING_METHODS)}')
    key = method.strip().lower()
    if key in _AVERAGING_METHOD_ALIASES:
        return _AVERAGING_METHOD_ALIASES[key]
    raise ValueError(f'averaging_method={method!r} is not supported; '
                     f'allowed={list(AVERAGING_METHODS)}')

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

    Everything element-based is a sorted array, so it can be built from
    either BDF (``from_bdf``) or from a vectorized model without a dict of
    element objects.

    Attributes
    ----------
    coords : dict[int, Coord]
        the coordinate systems (cid=0 is required); only ``cid``, ``type``,
        ``beta()``, and ``transform_node_to_local_array`` are used, so rid=0
        CORD2R/CORD2C/CORD2S built from resolved axes work
    node_id : (nnode,) int np.ndarray
        sorted node ids
    xyz_cid0 : (nnode, 3) float np.ndarray
        the node locations in the basic frame
    element_id : (nelement,) int np.ndarray
        sorted element ids
    element_node_offset : (nelement+1,) int np.ndarray
        CSR offsets into element_node_id
    element_node_id : (noffset,) int np.ndarray
        the node ids of each element (corner nodes first); 0 is an unused
        slot (e.g., a missing CTETRA10 midside node)
    element_cordm : (nelement,) int np.ndarray
        PSOLID CORDM (0=basic, -1=element frame); 0 for non-solids
    element_theta : (nelement,) float np.ndarray
        shell THETA (degrees); 0.0 when unused
    element_mcid : (nelement,) int np.ndarray
        shell MCID; -1 means THETA is used
    element_pid : (nelement,) int np.ndarray
        property id; -1 if unknown
    element_mid : (nelement,) int np.ndarray
        material id; -1 if unknown (multi-material PCOMP/PCOMPG uses -(pid+1)
        so distinct multi-material laminates stay in separate material domains)
    property_ply_theta : dict[int, dict[int, float]]
        PCOMP/PCOMPG property id -> {ply id: ply THETA (degrees)}; PCOMP ply
        ids are 1, 2, ... (including LAM=SYM plies), PCOMPG are global ply ids
    element_type_names : (ntype,) str np.ndarray
        the sorted element types (e.g., ['CQUAD4', 'CTRIA3']); '' if unknown
    element_type_index : (nelement,) int np.ndarray
        index into element_type_names; see get_element_type
    """
    def __init__(self, coords: dict[int, Coord],
                 node_id: np.ndarray,
                 xyz_cid0: np.ndarray,
                 element_id: np.ndarray,
                 element_node_offset: np.ndarray,
                 element_node_id: np.ndarray,
                 element_cordm: Optional[np.ndarray]=None,
                 element_theta: Optional[np.ndarray]=None,
                 element_mcid: Optional[np.ndarray]=None,
                 element_pid: Optional[np.ndarray]=None,
                 element_mid: Optional[np.ndarray]=None,
                 property_ply_theta: Optional[dict[int, dict[int, float]]]=None,
                 element_type: Optional[np.ndarray]=None):
        """
        Parameters
        ----------
        see the class attributes; the element arrays may be unsorted (they
        are sorted here) and the per-element arrays default to
        cordm=0, theta=0.0, mcid=-1, pid=-1, element_type=''
        element_type : (nelement,) str np.ndarray; default=None
            the element type (e.g., 'CQUAD4') of each element

        Notes
        -----
        The coords dict is stored by reference, so coords the GUI adds later
        (e.g., 'Create Coordinate System') are available to the results.
        """
        assert 0 in coords, 'cid=0 is required'
        assert len(node_id) == len(xyz_cid0), (len(node_id), xyz_cid0.shape)
        element_id = np.asarray(element_id, dtype='int64')
        element_node_offset = np.asarray(element_node_offset, dtype='int64')
        element_node_id = np.asarray(element_node_id, dtype='int64')
        nelement = len(element_id)
        assert len(element_node_offset) == nelement + 1, (len(element_node_offset), nelement)
        assert element_node_offset[-1] == len(element_node_id), (
            element_node_offset[-1], len(element_node_id))

        element_cordm = _default_array(element_cordm, nelement, 0, 'int64')
        element_theta = _default_array(element_theta, nelement, 0.0, 'float64')
        element_mcid = _default_array(element_mcid, nelement, -1, 'int64')
        element_pid = _default_array(element_pid, nelement, -1, 'int64')
        element_mid = _default_array(element_mid, nelement, -1, 'int64')
        if element_type is None:
            element_type = np.full(nelement, '', dtype='|U1')
        assert len(element_type) == nelement, (len(element_type), nelement)
        element_type_names, element_type_index = np.unique(
            np.asarray(element_type, dtype='str'), return_inverse=True)
        element_type_index = element_type_index.astype('int16')

        if nelement > 1 and not np.all(element_id[1:] > element_id[:-1]):
            isort = np.argsort(element_id, kind='stable')
            element_id = element_id[isort]
            assert np.all(element_id[1:] > element_id[:-1]), 'element ids must be unique'
            element_node_offset, element_node_id = _sort_csr(
                element_node_offset, element_node_id, isort)
            element_cordm = element_cordm[isort]
            element_theta = element_theta[isort]
            element_mcid = element_mcid[isort]
            element_pid = element_pid[isort]
            element_mid = element_mid[isort]
            element_type_index = element_type_index[isort]

        self.coords = coords
        self.node_id = np.asarray(node_id)
        self.xyz_cid0 = np.asarray(xyz_cid0, dtype='float64')
        self.element_id = element_id
        self.element_node_offset = element_node_offset
        self.element_node_id = element_node_id
        self.element_cordm = element_cordm
        self.element_theta = element_theta
        self.element_mcid = element_mcid
        self.element_pid = element_pid
        self.element_mid = element_mid
        self.property_ply_theta = {} if property_ply_theta is None else property_ply_theta
        self.element_type_names = element_type_names
        self.element_type_index = element_type_index

    @classmethod
    def from_bdf(cls, bdf_model: BDF,
                 node_id: Optional[np.ndarray]=None,
                 xyz_cid0: Optional[np.ndarray]=None) -> ResultGeometry:
        """
        Builds the geometry from a cross-referenced BDF.

        Parameters
        ----------
        bdf_model : BDF
            the standard BDF (``elements`` dict) or the vectorized BDF
            (``element_cards`` with element_id/nodes arrays)
        node_id : (nnode,) int np.ndarray; default=None
            sorted node ids (e.g., the GUI's); None -> from bdf_model
        xyz_cid0 : (nnode, 3) float np.ndarray; default=None
            the matching basic locations; required with node_id

        Notes
        -----
        The vectorized BDF is duck-typed (it has element_cards), so
        nothing from pyNastran.dev is imported.
        """
        if hasattr(bdf_model, 'element_cards'):
            return cls._from_vectorized_bdf(bdf_model, node_id=node_id, xyz_cid0=xyz_cid0)
        if node_id is None:
            out = bdf_model.get_xyz_in_coord_array(cid=0, fdtype='float64', idtype='int64')
            nid_cp_cd, xyz_cid0 = out[0], out[1]
            node_id = nid_cp_cd[:, 0]
            isort = np.argsort(node_id)
            node_id = node_id[isort]
            xyz_cid0 = xyz_cid0[isort, :]
        assert xyz_cid0 is not None, 'xyz_cid0 is required with node_id'

        nelement = len(bdf_model.elements)
        element_id = np.zeros(nelement, dtype='int64')
        nnode = np.zeros(nelement, dtype='int64')
        element_cordm = np.zeros(nelement, dtype='int64')
        element_theta = np.zeros(nelement, dtype='float64')
        element_mcid = np.full(nelement, -1, dtype='int64')
        element_pid = np.full(nelement, -1, dtype='int64')
        element_mid = np.full(nelement, -1, dtype='int64')
        element_type = []
        node_ids = []
        properties = bdf_model.properties
        pid_to_mid = _get_property_mid_map(properties)
        for i, (eid, elem) in enumerate(bdf_model.elements.items()):
            element_id[i] = eid
            element_type.append(elem.type)
            nids = [0 if nid is None else nid for nid in elem.node_ids]
            nnode[i] = len(nids)
            node_ids.extend(nids)
            # CELAS2/CDAMP4/CONROD have no property (no pid, or pid <= 0);
            # pid is an int (pid_ref is the card)
            pid = getattr(elem, 'pid', None)
            if pid is not None and pid > 0:
                element_pid[i] = pid
                mid = pid_to_mid.get(pid, -1)
                if mid != -1:
                    element_mid[i] = mid
            else:
                # CONROD has mid directly on the element
                mid = getattr(elem, 'mid', None)
                if isinstance(mid, (int, np.integer)) and mid > 0:
                    element_mid[i] = int(mid)
            etype = elem.type
            if etype in _SHELL_TYPES:
                theta_mcid = elem.theta_mcid
                if isinstance(theta_mcid, (int, np.integer)):
                    element_mcid[i] = theta_mcid
                elif theta_mcid is not None:
                    element_theta[i] = theta_mcid
            elif etype in _SOLID_TYPES:
                prop = properties.get(pid)
                cordm = getattr(prop, 'cordm', 0) if prop is not None else 0
                element_cordm[i] = 0 if cordm is None else cordm

        element_node_offset = np.zeros(nelement + 1, dtype='int64')
        np.cumsum(nnode, out=element_node_offset[1:])
        return cls(bdf_model.coords, node_id, xyz_cid0,
                   element_id, element_node_offset,
                   np.array(node_ids, dtype='int64'),
                   element_cordm=element_cordm,
                   element_theta=element_theta,
                   element_mcid=element_mcid,
                   element_pid=element_pid,
                   element_mid=element_mid,
                   property_ply_theta=get_property_ply_theta(bdf_model),
                   element_type=np.array(element_type, dtype='str'))

    @classmethod
    def _from_vectorized_bdf(cls, model: Any,
                             node_id: Optional[np.ndarray]=None,
                             xyz_cid0: Optional[np.ndarray]=None) -> ResultGeometry:
        """
        Builds the geometry from a vectorized BDF with array operations
        (no per-element Python loop).

        Notes
        -----
        - Only element cards with a 2D ``nodes`` array are included (e.g.,
          not CELAS3/CELAS4/CDAMP3/CDAMP4, which are scalar-point based);
          mass elements are skipped (like BDF.elements).
        - Blank (midside) node slots are 0.
        - THETA is NaN on the vectorized shell when MCID is used; it's
          stored as 0.0 (MCID >= 0 wins).
        """
        if node_id is None:
            node_id = model.grid.node_id
            xyz_cid0 = model.grid.xyz_cid0()
            isort = np.argsort(node_id)
            node_id = node_id[isort]
            xyz_cid0 = xyz_cid0[isort, :]
        assert xyz_cid0 is not None, 'xyz_cid0 is required with node_id'

        shell_types = _SHELL_TYPES | {'CQUAD'}
        solid_types = _SOLID_TYPES
        mass_types = {'CONM1', 'CONM2', 'CMASS1', 'CMASS2', 'CMASS3', 'CMASS4'}
        psolid = model.psolid
        element_ids = []
        nnodes = []
        node_ids = []
        cordms = []
        thetas = []
        mcids = []
        pids = []
        mids = []
        etypes = []
        prop_pid_sorted, prop_mid_sorted = _get_vectorized_property_mid_arrays(model)
        for card in model.element_cards:
            nodes = getattr(card, 'nodes', None)
            if card.n == 0 or card.type in mass_types or nodes is None or nodes.ndim != 2:
                continue
            nelement, nnode = nodes.shape
            element_ids.append(card.element_id)
            etypes.append(np.full(nelement, card.type))
            nnodes.append(np.full(nelement, nnode, dtype='int64'))
            node_ids.append(np.where(nodes > 0, nodes, 0).ravel())

            pid = getattr(card, 'property_id', None)
            pid_arr = np.full(nelement, -1, dtype='int64') if pid is None else np.asarray(pid, dtype='int64')
            pids.append(pid_arr)
            elem_mid = getattr(card, 'material_id', None)
            if elem_mid is not None:
                mid_arr = np.where(elem_mid > 0, elem_mid, -1).astype('int64', copy=False)
            elif len(prop_pid_sorted) and pid is not None:
                ip = np.clip(np.searchsorted(prop_pid_sorted, pid_arr), 0, len(prop_pid_sorted) - 1)
                is_match = (pid_arr > 0) & (prop_pid_sorted[ip] == pid_arr)
                mid_arr = np.where(is_match, prop_mid_sorted[ip], -1)
            else:
                mid_arr = np.full(nelement, -1, dtype='int64')
            mids.append(mid_arr)
            cordm = np.zeros(nelement, dtype='int64')
            theta = np.zeros(nelement, dtype='float64')
            mcid = np.full(nelement, -1, dtype='int64')
            if card.type in shell_types:
                mcid[:] = card.mcid
                theta[:] = np.where(np.isnan(card.theta), 0.0, card.theta)
            elif card.type in solid_types and psolid.n:
                iprop = np.clip(np.searchsorted(psolid.property_id, pid), 0, psolid.n - 1)
                is_psolid = psolid.property_id[iprop] == pid
                cordm[is_psolid] = psolid.coord_id[iprop[is_psolid]]
            cordms.append(cordm)
            thetas.append(theta)
            mcids.append(mcid)

        if element_ids:
            nnode = np.hstack(nnodes)
            element_node_offset = np.zeros(len(nnode) + 1, dtype='int64')
            np.cumsum(nnode, out=element_node_offset[1:])
            out = (np.hstack(element_ids), element_node_offset, np.hstack(node_ids),
                   np.hstack(cordms), np.hstack(thetas), np.hstack(mcids),
                   np.hstack(pids), np.hstack(mids), np.hstack(etypes))
        else:
            out = (np.zeros(0, dtype='int64'), np.zeros(1, dtype='int64'),
                   np.zeros(0, dtype='int64'), None, None, None, None, None, None)
        (element_id, element_node_offset, element_node_id,
         cordm, theta, mcid, pid, mid, etype) = out
        return cls(get_resolved_coords(model.coord), node_id, xyz_cid0,
                   element_id, element_node_offset, element_node_id,
                   element_cordm=cordm, element_theta=theta,
                   element_mcid=mcid, element_pid=pid, element_mid=mid,
                   property_ply_theta=_get_vectorized_property_ply_theta(model),
                   element_type=etype)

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

    def element_index(self, eids: np.ndarray, allow_missing: bool=False) -> np.ndarray:
        """
        Gets the index of each element.

        Parameters
        ----------
        eids : (n,) int np.ndarray
            the element ids
        allow_missing : bool; default=False
            True: missing elements are -1; False: raise a KeyError
        """
        eids = np.asarray(eids)
        nelement = len(self.element_id)
        if nelement == 0:
            if len(eids) and not allow_missing:
                raise KeyError(f'missing elements={np.unique(eids).tolist()}')
            return np.full(len(eids), -1, dtype='int64')
        ielement = np.clip(np.searchsorted(self.element_id, eids), 0, nelement - 1)
        is_found = self.element_id[ielement] == eids
        if not is_found.all():
            if not allow_missing:
                missing = np.setdiff1d(eids, self.element_id)
                raise KeyError(f'missing elements={missing.tolist()}')
            ielement = np.where(is_found, ielement, -1)
        return ielement

    def get_element_type(self, eids: np.ndarray) -> np.ndarray:
        """
        Gets the element type (e.g., 'CQUAD4') of each element.

        Returns
        -------
        element_type : (n,) str np.ndarray
            '' for elements that aren't in the geometry (e.g., CELAS3)
        """
        ielement = self.element_index(eids, allow_missing=True)
        names = np.append(self.element_type_names, '')
        itype = np.where(ielement >= 0, self.element_type_index[ielement], -1)
        return names[itype]

    def get_element_domain_id(self, eids: np.ndarray, domain: str) -> np.ndarray:
        """
        Gets the integer averaging-domain ID for each element (Patran logic).

        Parameters
        ----------
        eids : (n,) int np.ndarray
            element ids
        domain : str
            'All', 'By Property', 'By Material', 'By Element Type', 'None'

        Returns
        -------
        domain_id : (n,) int64 np.ndarray
            Elements with the same domain_id are averaged together at shared nodes;
            elements with different domain_ids are not averaged across the boundary.
        """
        domain = normalize_averaging_domain(domain)
        eids = np.asarray(eids, dtype='int64')
        if domain == AVERAGING_DOMAIN_ALL:
            return np.zeros(len(eids), dtype='int64')
        if domain == AVERAGING_DOMAIN_NONE:
            return eids.copy()

        ielement = self.element_index(eids, allow_missing=True)
        if domain == AVERAGING_DOMAIN_PROPERTY:
            if len(self.element_pid) == 0:
                return np.full(len(eids), -1, dtype='int64')
            return np.where(ielement >= 0, self.element_pid[np.maximum(ielement, 0)], -1)
        if domain == AVERAGING_DOMAIN_MATERIAL:
            if len(self.element_mid) == 0:
                return np.full(len(eids), -1, dtype='int64')
            return np.where(ielement >= 0, self.element_mid[np.maximum(ielement, 0)], -1)
        if domain == AVERAGING_DOMAIN_ELEMENT_TYPE:
            if len(self.element_type_index) == 0:
                return np.full(len(eids), -1, dtype='int64')
            return np.where(
                ielement >= 0,
                self.element_type_index[np.maximum(ielement, 0)].astype('int64'),
                -1)
        raise RuntimeError(domain)  # pragma: no cover

    def element_nodes(self, eids: np.ndarray, ncorner: np.ndarray,
                      ) -> np.ndarray:
        """
        Gets the corner nodes for each element.

        Returns
        -------
        nids : (nelement, ncorner_max) int np.ndarray
            0 for unused slots (e.g., the 4th node of a CTRIA3)
        """
        ncorner = np.asarray(ncorner, dtype='int64')
        nmax = int(ncorner.max()) if len(ncorner) else 0
        ielement = self.element_index(eids)
        start = self.element_node_offset[ielement]
        nnode = self.element_node_offset[ielement + 1] - start
        ncolumn = np.minimum(ncorner, nnode)
        column = np.arange(nmax)
        is_used = column[np.newaxis, :] < ncolumn[:, np.newaxis]
        nids = np.zeros((len(ielement), nmax), dtype='int64')
        nids[is_used] = self.element_node_id[(start[:, np.newaxis] + column)[is_used]]
        return nids

    def element_centroid(self, eids: np.ndarray) -> np.ndarray:
        """
        Gets the mean of all the (nonzero) nodes of each element.

        Returns
        -------
        centroid : (n, 3) float np.ndarray
        """
        ielement = self.element_index(eids)
        start = self.element_node_offset[ielement]
        nnode = self.element_node_offset[ielement + 1] - start
        irow = np.repeat(np.arange(len(ielement)), nnode)
        inode = np.repeat(start - np.cumsum(nnode) + nnode, nnode) + np.arange(nnode.sum())
        nids = self.element_node_id[inode]
        is_used = nids > 0
        irow = irow[is_used]
        centroid = np.zeros((len(ielement), 3), dtype='float64')
        np.add.at(centroid, irow, self.node_xyz(nids[is_used]))
        count = np.bincount(irow, minlength=len(ielement))
        return centroid / count[:, np.newaxis]


def _default_array(values: Optional[np.ndarray], n: int,
                   default: float | int, dtype: str) -> np.ndarray:
    """values as an array of length n, or n default values"""
    if values is None:
        return np.full(n, default, dtype=dtype)
    values = np.asarray(values, dtype=dtype)
    assert len(values) == n, (len(values), n)
    return values


def _sort_csr(offset: np.ndarray, values: np.ndarray,
              isort: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """reorders the rows of a CSR (offset, values) pair"""
    count = np.diff(offset)[isort]
    offset2 = np.zeros(len(offset), dtype='int64')
    np.cumsum(count, out=offset2[1:])
    ivalue = np.repeat(offset[:-1][isort] - offset2[:-1], count) + np.arange(offset2[-1])
    return offset2, values[ivalue]


def get_resolved_coords(coord: Any) -> dict[int, Coord]:
    """
    Converts the vectorized COORD (resolved origin/i/j/k arrays) into
    rid=0 CORD2R/CORD2C/CORD2S objects.

    Notes
    -----
    There are few coords, so a dict is fine and gives the same interface
    as BDF.coords (get_coord_axes, create_coord, the GUI 'Transform'
    pulldown).  CORD1x/CORD2x and rid chains are already resolved by the
    vectorized COORD.
    """
    coord_classes = {'R': CORD2R, 'C': CORD2C, 'S': CORD2S}
    coords = {}
    for cid, coord_type, origin, i, k in zip(coord.coord_id.tolist(), coord.coord_type.tolist(),
                                             coord.origin, coord.i, coord.k):
        coords[cid] = coord_classes[coord_type](cid, origin, origin + k, origin + i, rid=0)
    return coords


def _get_property_mid_map(properties: dict[int, Any]) -> dict[int, int]:
    """Maps property id -> representative material id (-1 if none)."""
    pid_to_mid: dict[int, int] = {}
    for pid, prop in properties.items():
        ptype = prop.type
        if ptype == 'PSHELL':
            for attr in ('mid1', 'mid2', 'mid3', 'mid4'):
                mid = getattr(prop, attr, None)
                if isinstance(mid, (int, np.integer)) and mid > 0:
                    pid_to_mid[pid] = int(mid)
                    break
        elif ptype in {'PCOMP', 'PCOMPG'}:
            mids = [int(m) for m in getattr(prop, 'mids', []) if m is not None and m > 0]
            unique_mids = set(mids)
            if len(unique_mids) == 1:
                pid_to_mid[pid] = mids[0]
            elif len(unique_mids) > 1:
                # distinct multi-material laminates don't share a single MID
                pid_to_mid[pid] = -(int(pid) + 1)
        else:
            mid = getattr(prop, 'mid', None)
            if isinstance(mid, (int, np.integer)) and mid > 0:
                pid_to_mid[pid] = int(mid)
    return pid_to_mid


def _get_vectorized_property_mid_arrays(model: Any) -> tuple[np.ndarray, np.ndarray]:
    """Returns sorted (property_id, material_id) arrays for a vectorized BDF."""
    pids_list = []
    mids_list = []
    for card in getattr(model, 'property_cards', []):
        if card.n == 0:
            continue
        pid = getattr(card, 'property_id', None)
        mat = getattr(card, 'material_id', None)
        if pid is None or mat is None:
            continue
        pid_arr = np.asarray(pid, dtype='int64')
        ptype = card.type
        if ptype == 'PSHELL':
            # (n, 4): mid1, mid2, mid3, mid4; pick first positive entry per row
            mat2d = np.asarray(mat, dtype='int64')
            if mat2d.ndim == 2:
                mid_arr = np.full(len(pid_arr), -1, dtype='int64')
                for col in range(mat2d.shape[1]):
                    need = (mid_arr < 0) & (mat2d[:, col] > 0)
                    mid_arr[need] = mat2d[need, col]
            else:
                mid_arr = np.where(mat2d > 0, mat2d, -1)
        elif ptype in {'PCOMP', 'PCOMPG', 'PCOMPS'}:
            mat1d = np.asarray(mat, dtype='int64')
            mid_arr = np.full(len(pid_arr), -1, dtype='int64')
            for i, (pidi, (i0, i1)) in enumerate(zip(pid_arr.tolist(), card.ilayer.tolist())):
                umids = np.unique(mat1d[i0:i1])
                umids = umids[umids > 0]
                if len(umids) == 1:
                    mid_arr[i] = int(umids[0])
                elif len(umids) > 1:
                    mid_arr[i] = -(int(pidi) + 1)
        else:
            mat1d = np.asarray(mat, dtype='int64')
            if mat1d.ndim == 1 and len(mat1d) == len(pid_arr):
                mid_arr = np.where(mat1d > 0, mat1d, -1)
            else:
                continue
        pids_list.append(pid_arr)
        mids_list.append(mid_arr)
    if not pids_list:
        return np.zeros(0, dtype='int64'), np.zeros(0, dtype='int64')
    all_pids = np.hstack(pids_list)
    all_mids = np.hstack(mids_list)
    isort = np.argsort(all_pids, kind='stable')
    return all_pids[isort], all_mids[isort]


def _get_vectorized_property_ply_theta(model: Any) -> dict[int, dict[int, float]]:
    """vectorized version of get_property_ply_theta (PCOMP LAM=SYM plies are mirrored)"""
    property_ply_theta = {}
    pcomp = model.pcomp
    for pid, lam, (i0, i1) in zip(pcomp.property_id.tolist(), pcomp.lam.tolist(),
                                  pcomp.ilayer.tolist()):
        theta = pcomp.theta[i0:i1]
        if lam == 'SYM':
            theta = np.hstack([theta, theta[::-1]])
        property_ply_theta[pid] = {iply + 1: float(thetai)
                                   for iply, thetai in enumerate(theta.tolist())}
    pcompg = model.pcompg
    for pid, (i0, i1) in zip(pcompg.property_id.tolist(), pcompg.ilayer.tolist()):
        property_ply_theta[pid] = dict(zip(pcompg.global_ply_id[i0:i1].tolist(),
                                           pcompg.theta[i0:i1].astype('float64').tolist()))
    return property_ply_theta


def get_property_ply_theta(bdf_model: BDF) -> dict[int, dict[int, float]]:
    """
    Gets the composite ply angles.

    Returns
    -------
    property_ply_theta : dict[int, dict[int, float]]
        PCOMP/PCOMPG property id -> {ply id: ply THETA}
    """
    property_ply_theta = {}
    for pid, prop in bdf_model.properties.items():
        if prop.type == 'PCOMP':
            property_ply_theta[pid] = {iply + 1: float(theta)
                                       for iply, theta in enumerate(prop.get_thetas())}
        elif prop.type == 'PCOMPG':
            property_ply_theta[pid] = {ply_id: float(theta) for ply_id, theta in
                                       zip(prop.global_ply_ids, prop.get_thetas())}
    return property_ply_theta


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


def get_transform_names(coord_ids: list[int],
                        include_material: bool=False,
                        include_element: bool=False,
                        include_ply: bool=False,
                        native: Optional[str]=None) -> list[str]:
    """
    Gets the GUI transform names, with the native (as-output) frame first.

    Nodal results: ['Global', 'Coord 1', 'Coord 2', ...]
    Plate stress/strain/force: ['Element', 'Material', 'Global', 'Coord 1', ...]
    Solid stress/strain: ['Material', 'Element', 'Global', 'Coord 1', ...]
    Composite stress/strain: ['Ply', 'Material', 'Element', 'Global', 'Coord 1', ...]
    """
    names: list[str] = []
    if include_ply:
        names.append(PLY)
    if include_material:
        names.append(MATERIAL)
    if include_element:
        names.append(ELEMENT)
    if native is not None and native in names:
        names.remove(native)
        names.insert(0, native)
    names.append(GLOBAL)
    names.extend(f'Coord {cid}' for cid in sorted(coord_ids) if cid != 0)
    return names


def transform_name_to_cid(name: str) -> Optional[int]:
    """'Ply'/'Material'/'Element'/'' -> None (not a cid); 'Global' -> 0; 'Coord 5' -> 5"""
    if name in {PLY, MATERIAL, ELEMENT, ''}:
        return None
    if name == GLOBAL:
        return 0
    word, cid = name.split()
    assert word == 'Coord', name
    return int(cid)


def normalize_transform_target(target: int | str) -> int | str:
    """
    Normalizes a transform target to an int cid or one of PLY/MATERIAL/ELEMENT.

    Accepts:
     - int (0, 1, ...) -> int
     - 'Global' -> 0
     - 'Coord 5' -> 5
     - 'Ply', 'Material', 'Element' (case-insensitive) -> canonical str
    """
    if isinstance(target, (int, np.integer)):
        return int(target)
    if not isinstance(target, str):
        raise TypeError(f'target={target!r} must be an int or str')
    text = target.strip()
    lower = text.lower()
    if lower == 'global':
        return 0
    if lower == 'material':
        return MATERIAL
    if lower == 'element':
        return ELEMENT
    if lower == 'ply':
        return PLY
    parts = text.split()
    if len(parts) == 2 and parts[0].lower() == 'coord':
        return int(parts[1])
    raise ValueError(f'unsupported transform target={target!r}; expected an int cid, '
                     f"'Global', 'Coord N', 'Element', 'Material', or 'Ply'")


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

    ielement = geometry.element_index(element_id)
    mcids = geometry.element_mcid[ielement]
    is_mcid = mcids >= 0
    material_x = np.zeros((len(element_id), 3), dtype='float64')

    itheta = np.where(~is_mcid)[0]
    if len(itheta):
        g12 = _unit(_project(xyz_corner[itheta, 1, :] - xyz_corner[itheta, 0, :], normal[itheta]))
        y12 = np.cross(normal[itheta], g12)
        theta = np.radians(geometry.element_theta[ielement[itheta]])
        material_x[itheta] = (np.cos(theta)[:, np.newaxis] * g12 +
                              np.sin(theta)[:, np.newaxis] * y12)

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


def get_plate_transform(element_axes: np.ndarray, coord: Coord, xyz_cid0: np.ndarray,
                        ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Gets the in-plane transform from the element (or material) frame to
    coordinate system coord.

    Parameters
    ----------
    element_axes : (n, 3, 3) float np.ndarray
        rows are the element x, y, z axes (see get_plate_element_axes)
    coord : Coord
        the target coordinate system
    xyz_cid0 : (n, 3) float np.ndarray
        the points (element centroids or nodes) in the basic frame

    Returns
    -------
    cos, sin : (n,) float np.ndarray
        the angle from the element x-axis to the target x-axis
        (see get_plate_rotation)
    flip : (n,) float np.ndarray
        +1: target y = normal x target x; -1: target y = -(normal x target x)

    Notes
    -----
    - rectangular: the x-axis is projected; y = normal x x (flip=+1)
    - cylindrical: the z-axis (cylinder axis) is projected; y is the
      direction of +theta (hoop).  A cylinder skin gives xx=axial,
      yy=hoop, xy=axial-hoop shear, independent of the element normal
      direction.  Where z is normal to the plate (end caps), R is projected
      instead: xx=radial, yy=hoop.
    - spherical: same as cylindrical with phi (azimuth) as the hoop
      direction; xx is meridional (pointing toward the +z pole), yy=hoop.
      At the poles, R and z are both normal -> NaN.
    """
    xyz_cid0 = np.asarray(xyz_cid0, dtype='float64').reshape(-1, 3)
    npoint = len(xyz_cid0)
    beta = coord.beta()
    coord_type = coord.type[-1]
    if coord_type == 'R':
        cos, sin = get_plate_rotation(element_axes, np.repeat(beta[np.newaxis, 0, :], npoint, axis=0))
        return cos, sin, np.ones(npoint, dtype='float64')

    coord_axes = get_coord_axes(coord, xyz_cid0)
    target_x = np.repeat(beta[np.newaxis, 2, :], npoint, axis=0)
    cos, sin = get_plate_rotation(element_axes, target_x, fallback_x=coord_axes[:, 0, :])

    # hoop direction: cylindrical theta / spherical phi
    hoop = coord_axes[:, 1, :] if coord_type == 'C' else coord_axes[:, 2, :]
    # y = normal x x = -sin*ex + cos*ey
    y = -sin[:, np.newaxis] * element_axes[:, 0, :] + cos[:, np.newaxis] * element_axes[:, 1, :]
    flip = np.where(np.einsum('ni,ni->n', y, hoop) < 0., -1., 1.)
    return cos, sin, flip


def get_plate_axes_rotation(from_axes: np.ndarray,
                            to_axes: np.ndarray,
                            ) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets the in-plane rotation from ``from_axes`` to ``to_axes`` when both
    share the element normal (e.g., element <-> material axes).

    Parameters
    ----------
    from_axes, to_axes : (n, 3, 3) float np.ndarray
        rows are the x, y, and normal (z) axes in the basic frame

    Returns
    -------
    cos, sin : (n,) float np.ndarray
        the angle from ``from_axes`` x to ``to_axes`` x (positive about the
        element normal); NaN where either frame is NaN
    """
    cos = np.einsum('ni,ni->n', to_axes[:, 0, :], from_axes[:, 0, :])
    sin = np.einsum('ni,ni->n', to_axes[:, 0, :], from_axes[:, 1, :])
    return cos, sin


def get_plate_rotation(element_axes: np.ndarray,
                       target_x: np.ndarray,
                       fallback_x: Optional[np.ndarray]=None,
                       ) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets the in-plane rotation from the element frame to the projected
    target frame.

    Parameters
    ----------
    element_axes : (n, 3, 3) float np.ndarray
        rows are the element x, y, z axes (see get_plate_element_axes)
    target_x : (n, 3) float np.ndarray
        the vector projected onto the element as the new x-axis
        (see get_plate_transform)
    fallback_x : (n, 3) float np.ndarray; default=None
        projected where target_x is singular

    Returns
    -------
    cos, sin : (n,) float np.ndarray
        the angle from the element x-axis to the projected target x-axis
        (positive about the element normal); NaN where the projection is
        singular (within 0.06 degrees of the normal) and there's no
        (non-singular) fallback

    Notes
    -----
    The new y-axis is normal x new x, so it follows the element normal.
    """
    normal = element_axes[:, 2, :]
    xproj = _project(target_x, normal)
    norm_x = np.linalg.norm(xproj, axis=1)
    is_singular = norm_x < _PROJECTION_TOL
    if fallback_x is not None and is_singular.any():
        xproj[is_singular] = _project(fallback_x[is_singular], normal[is_singular])
        norm_x[is_singular] = np.linalg.norm(xproj[is_singular], axis=1)
    # the target x-axis is (nearly) normal to the plate -> singular -> NaN
    norm_x[norm_x < _PROJECTION_TOL] = np.nan
    xproj /= norm_x[:, np.newaxis]
    cos = np.einsum('ni,ni->n', xproj, element_axes[:, 0, :])
    sin = np.einsum('ni,ni->n', xproj, element_axes[:, 1, :])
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
                                is_stress: bool,
                                flip: Optional[np.ndarray]=None) -> np.ndarray:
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
    flip : (n,) float np.ndarray; default=None (+1)
        -1 where the target y-axis is -(normal x x); see get_plate_transform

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
    if flip is not None:
        sxy = sxy * flip[np.newaxis, :, np.newaxis]
    data2[..., 1] = sxx
    data2[..., 2] = syy
    data2[..., 3] = sxy / shear_factor
    data2[..., 4] = np.degrees(0.5 * np.arctan2(2 * sxy, sxx - syy))
    return data2


def transform_plate_force_data(data: np.ndarray,
                               cos: np.ndarray, sin: np.ndarray,
                               flip: Optional[np.ndarray]=None) -> np.ndarray:
    """
    Rotates plate forces.

    Parameters
    ----------
    data : (ntime, n, 8) float np.ndarray
        [mx, my, mxy, bmx, bmy, bmxy, tx, ty]; membrane forces/length,
        bending moments/length, and transverse shears/length
    cos, sin : (n,) float np.ndarray
        see get_plate_rotation
    flip : (n,) float np.ndarray; default=None (+1)
        -1 where the target y-axis is -(normal x x); see get_plate_transform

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
    if flip is not None:
        # mxy, bmxy, ty
        flipi = flip[np.newaxis, :]
        for icol in (2, 5, 7):
            data2[..., icol] *= flipi
    return data2


def transform_composite_data(data: np.ndarray,
                             cos: np.ndarray, sin: np.ndarray,
                             ply_theta: np.ndarray,
                             is_stress: bool,
                             flip: Optional[np.ndarray]=None) -> np.ndarray:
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
    flip : (n,) float np.ndarray; default=None (+1)
        -1 where the target y-axis is -(normal x x); see get_plate_transform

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
    flipi = 1. if flip is None else flip[np.newaxis, :, np.newaxis]
    s12 = s12 * flipi
    data2[..., 0] = s11
    data2[..., 1] = s22
    data2[..., 2] = s12 / shear_factor
    t1z = data[..., 3]
    t2z = data[..., 4]
    data2[..., 3] = cosi * t1z + sini * t2z
    data2[..., 4] = (-sini * t1z + cosi * t2z) * flipi
    data2[..., 5] = np.degrees(0.5 * np.arctan2(2 * s12, s11 - s22))
    return data2


#------------------------------------------------------------------------------
# solids
def _polar_ortho(j_mat: np.ndarray) -> np.ndarray:
    """
    Closest proper rotation to the columns of each 3x3 matrix in ``j_mat``.

    Parameters
    ----------
    j_mat : (n, 3, 3) float np.ndarray
        columns are the three reference-frame tangent vectors [r, s, t]

    Returns
    -------
    axes : (n, 3, 3) float np.ndarray
        rows are the orthogonalized unit axes (xe, ye, ze) in the basic frame
    """
    u, _s, vt = np.linalg.svd(j_mat)
    q = np.einsum('nij,njk->nik', u, vt)
    neg = np.linalg.det(q) < 0.0
    if np.any(neg):
        u[neg, :, -1] *= -1.0
        q[neg] = np.einsum('nij,njk->nik', u[neg], vt[neg])
    return np.swapaxes(q, 1, 2)


def get_solid_element_axes(geometry: ResultGeometry,
                           element_id: np.ndarray,
                           ) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets the Nastran solid element coordinate system (PSOLID CORDM=-1).

    Parameters
    ----------
    geometry : ResultGeometry
        the nodes, connectivity, and element types
    element_id : (n,) int np.ndarray
        the solid element ids (may contain duplicates, e.g. corner rows)

    Returns
    -------
    axes : (n, 3, 3) float np.ndarray
        rows are the element x, y, z axes in the basic frame
    is_valid : (n,) bool np.ndarray
        True for CHEXA/CPENTA/CTETRA/CPYRAM present in geometry

    Notes
    -----
    Validated against NX Nastran 2412 (PSOLID CORDM=-1 on rotated/skewed
    solids):
     - CHEXA: polar orthogonalization of the three mid-face vectors
       (r = face2367 - face1458, s = face3478 - face1256,
        t = face5678 - face1234)
     - CTETRA: polar orthogonalization of the three mid-edge vectors
       (r = (n3+n4)-(n1+n2), s = (n2+n4)-(n1+n3), t = (n2+n3)-(n1+n4))
     - CPENTA: polar orthogonalization of the equilateral mid-triangle
       and prism-axis vectors
     - CPYRAM: basic coordinate system (CORDM=-1 matches basic in NX 2412)
    """
    element_id = np.asarray(element_id)
    nrow = len(element_id)
    axes = np.zeros((nrow, 3, 3), dtype='float64')
    is_valid = np.zeros(nrow, dtype='bool')
    if nrow == 0:
        return axes, is_valid

    ueids, inv = np.unique(element_id, return_inverse=True)
    etypes = geometry.get_element_type(ueids)
    uaxes = np.zeros((len(ueids), 3, 3), dtype='float64')
    uvalid = np.zeros(len(ueids), dtype='bool')

    for etype, ncorner in (('CHEXA', 8), ('CPENTA', 6), ('CTETRA', 4), ('CPYRAM', 5)):
        idx = np.where(etypes == etype)[0]
        if len(idx) == 0:
            continue
        if etype == 'CPYRAM':
            uaxes[idx] = np.eye(3)[np.newaxis, :, :]
            uvalid[idx] = True
            continue
        nids = geometry.element_nodes(ueids[idx], np.full(len(idx), ncorner))
        xyz = geometry.node_xyz(nids.ravel()).reshape(len(idx), ncorner, 3)
        if etype == 'CHEXA':
            n1, n2, n3, n4, n5, n6, n7, n8 = (xyz[:, k, :] for k in range(8))
            r = (n2 + n3 + n6 + n7) - (n1 + n4 + n5 + n8)
            s = (n3 + n4 + n7 + n8) - (n1 + n2 + n5 + n6)
            t = (n5 + n6 + n7 + n8) - (n1 + n2 + n3 + n4)
        elif etype == 'CTETRA':
            n1, n2, n3, n4 = (xyz[:, k, :] for k in range(4))
            r = (n3 + n4) - (n1 + n2)
            s = (n2 + n4) - (n1 + n3)
            t = (n2 + n3) - (n1 + n4)
        else:  # CPENTA
            n1, n2, n3, n4, n5, n6 = (xyz[:, k, :] for k in range(6))
            m1 = 0.5 * (n1 + n4)
            m2 = 0.5 * (n2 + n5)
            m3 = 0.5 * (n3 + n6)
            r = m2 - m1
            s = (2.0 * (m3 - m1) - r) / np.sqrt(3.0)
            t = ((n4 + n5 + n6) - (n1 + n2 + n3)) * (np.sqrt(1.5) / 3.0)
        j_mat = np.stack([r, s, t], axis=2)  # (n, 3, 3) columns=[r, s, t]
        uaxes[idx] = _polar_ortho(j_mat)
        uvalid[idx] = True

    axes[:] = uaxes[inv]
    is_valid[:] = uvalid[inv]
    return axes, is_valid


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
        False if CORDM=-1 and the element isn't a known solid in geometry
    """
    nrow = len(row_eids)
    ielement = geometry.element_index(row_eids, allow_missing=True)
    cordm = np.where(ielement >= 0, geometry.element_cordm[ielement], 0)
    axes = np.zeros((nrow, 3, 3), dtype='float64')
    is_valid = np.zeros(nrow, dtype='bool')
    is_cid = cordm >= 0
    is_valid[is_cid] = True
    for cid in np.unique(cordm[is_cid]).tolist():
        irow = np.where(cordm == cid)[0]
        axes[irow] = get_coord_axes(geometry.coords[cid], row_xyz[irow])
    is_elem = cordm == -1
    if np.any(is_elem):
        irow = np.where(is_elem)[0]
        axes[irow], is_valid[irow] = get_solid_element_axes(geometry, row_eids[irow])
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
