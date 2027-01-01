from __future__ import annotations
from abc import abstractmethod
from itertools import zip_longest
from typing import Optional, Any, TYPE_CHECKING

import numpy as np
from pyNastran.bdf.field_writer_8 import print_field_8, array_float_8_ascii
from pyNastran.bdf.field_writer_16 import print_field_16, print_card_16
#from pyNastran.bdf.field_writer_double import print_scientific_double
from pyNastran.utils.numpy_utils import integer_types
from pyNastran.bdf.bdf_interface.assign_type import (
    integer, # string, # double,
    integer_or_blank, integers, integers_or_blank, double_or_blank, doubles_or_blank,
    integer_double_or_blank, blank)
from pyNastran.bdf.bdf_interface.assign_type_force import force_double_or_blank
from pyNastran.bdf.cards.elements.bars import set_blank_if_default

from pyNastran.bdfv.bdf_interface.geom_check import geom_check, stack_node_ids
from pyNastran.bdfv.cards.base_card import (
    VectorizedBaseCard, Element, slice_element_by_property_id,
    parse_check, save_ifile_comment,
    #hslice_by_idim, make_idim,
    searchsorted_filter)
from pyNastran.bdfv.cards.write_utils import (
    array_str, array_default_int, array_float,
    array_default_float, array_float_nan,
    array_default_float_nan, array_int_8_ascii, array_int_16_ascii,
    array_float_16_ascii,
    print_card_8_comment, print_card_16_comment,
    get_print_card_size,
)
from .utils import expanded_mass_material_id, check_partial_midside_nodes

from .shell_coords import (
    _cross3 as _shell_cross3,
    _norm3 as _shell_norm3,
    element_coordinate_system, quad_element_coordinate_system,
    material_coordinate_system,
)
from .solid_coords import _node_indices_T
from .shell_utils import (
    tri_area, tri_area_centroid_normal, tri_centroid,
    quad_area, quad_area_centroid_normal, quad_centroid,
    shell_mass_per_area, shell_mass_per_area_breakdown, shell_nonstructural_mass,
    shell_thickness,
)
from .shell_quality import tri_quality_nodes, quad_quality_nodes
from .jacobian_ratio import tria_jacobian_ratio, quad_jacobian_ratio
from .shell_mass import (
    consistent_mass_ctria3, consistent_mass_ctria6,
    consistent_mass_cquad4, consistent_mass_cquad8,
)
from pyNastran.bdfv.utils import hstack_msg

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdfv.bdf import BDF
NUMPY_INTS = {'int32', 'int64'}
NUMPY_FLOATS = {'float32', 'float64'}


if TYPE_CHECKING:  # pragma: no cover
    #from pyNastran.bdfv.bdf import BDF
    from pyNastran.bdfv.types import TextIOLike
    from pyNastran.bdf.bdf_interface.bdf_card import BDFCard
    #from pyNastran.bdf.cards.materials import MAT1, MAT8
    #from pyNastran.bdfv.cards.grid import GRID


class SNORM(VectorizedBaseCard):
    """
    Defines a surface normal vector at a grid point for CQUAD4, CQUADR,
    CTRIA3, and CTRIAR shell elements.

    +-------+-----+-----+----+----+----+
    |   1   |  2  |  3  |  4 |  5  | 6  |
    +=======+=====+=====+====+=====+====+
    | SNORM | GID | CID | N1 | N2  | N3 |
    +-------+-----+-----+----+-----+----+
    | SNORM |  3  |  2  | 0. | -1. | 0. |
    +-------+-----+-----+----+-----+----+

    Notes
    -----
    The normal is stored as entered (it is not normalized) in coordinate
    system ``coord_id``; Nastran normalizes it internally.

    """
    _id_name = 'node_id'

    def clear(self) -> None:
        self.n = 0
        self.node_id = np.array([], dtype='int32')
        self.coord_id = np.array([], dtype='int32')
        self.normal = np.zeros((0, 3), dtype=self.model.fdtype)

    def add(self, nid: int, normal: list[float], cid: int=0,
            ifile: int=0, comment: str='') -> int:
        """
        Creates an SNORM card

        Parameters
        ----------
        nid : int
            node id
        normal : list[float]
            normal vector (n1, n2, n3)
        cid : int; default=0
            coordinate system of the normal
        ifile : int; default=0
            the file index
        comment : str; default=''
            a comment for the card

        Returns
        -------
        i : int
            the index of the card

        """
        normal = np.asarray(normal, dtype=self.model.fdtype)
        assert normal.shape == (3,), f'SNORM nid={nid}: normal={normal}'
        self.cards.append((nid, cid, normal, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """
        Adds an SNORM card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        ifile : int
            the file index
        comment : str; default=''
            a comment for the card

        """
        nid = integer(card, 1, 'nid')
        cid = integer_or_blank(card, 2, 'cid', default=0)
        normal = np.array(
            doubles_or_blank(card, 3, 6, ('n1', 'n2', 'n3'), default=0.0),
            dtype=self.model.fdtype,
        )
        assert len(card) <= 6, f'len(SNORM card) = {len(card):d}\ncard={card}'
        self.cards.append((nid, cid, normal, ifile, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        node_id = np.zeros(ncards, dtype='int32')
        coord_id = np.zeros(ncards, dtype='int32')
        normal = np.zeros((ncards, 3), dtype=self.model.fdtype)
        ifile = np.zeros(ncards, dtype='int32')
        comment = {}
        for icard, card in enumerate(self.cards):
            (nid, cid, normali, ifilei, commenti) = card
            node_id[icard] = nid
            coord_id[icard] = cid
            normal[icard, :] = normali
            ifile[icard] = ifilei
            if commenti:
                comment[nid] = commenti
        self._save(node_id, coord_id, normal, ifile=ifile, comment=comment)
        self.sort()
        self.cards = []

    def _save(self, node_id: np.ndarray, coord_id: np.ndarray,
              normal: np.ndarray,
              ifile: Optional[np.ndarray]=None,
              comment: Optional[dict[int, str]]=None) -> None:
        if ifile is None:
            ifile = np.zeros(len(node_id), dtype='int32')
        if len(self.node_id) != 0:
            node_id = np.hstack([self.node_id, node_id])
            coord_id = np.hstack([self.coord_id, coord_id])
            normal = np.vstack([self.normal, normal])
            ifile = np.hstack([self.ifile, ifile])
        save_ifile_comment(self, ifile, comment)
        self.node_id = node_id
        self.coord_id = coord_id
        self.normal = normal
        self.n = len(node_id)

    def __apply_slice__(self, snorm: SNORM, i: np.ndarray) -> None:
        self._slice_comment(snorm, i)
        snorm.n = len(i)
        snorm.ifile = self.ifile[i]
        snorm.node_id = self.node_id[i]
        snorm.coord_id = self.coord_id[i]
        snorm.normal = self.normal[i, :]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['node_id'].append(self.node_id)
        used_dict['coord_id'].append(self.coord_id)

    def equivalence_nodes(self, nid_old_to_new: dict[int, int]) -> None:
        """helper for bdf_equivalence_nodes"""
        nodes = self.node_id
        for i, nid1 in enumerate(nodes):
            nodes[i] = nid_old_to_new.get(nid1, nid1)

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        nid = self.model.grid.node_id
        cid = self.model.coord.coord_id
        geom_check(self, missing,
                   node=(nid, self.node_id),
                   coord=(cid, self.coord_id))

    @property
    def max_id(self) -> int:
        return max(self.node_id.max(), self.coord_id.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        node_ids = array_str(self.node_id, size=size)
        coord_ids = array_default_int(self.coord_id, default=0, size=size)
        normals = array_float(self.normal, size=size, is_double=is_double).tolist()
        for node_id, coord_id, normal in zip(node_ids, coord_ids, normals):
            list_fields = ['SNORM', node_id, coord_id] + normal
            bdf_file.write(print_card(list_fields))
        return


class ShellElement(Element):
    _skip_equal_check = ['allowed_properties', 'all_properties']
    @Element.clear_check
    def clear(self) -> None:
        self.nodes = np.array([], dtype='int32')
        self.property_id = np.array([], dtype='int32')
        self.tflag = np.array([], dtype='int32')
        self.T = np.array([], dtype='int32')

    def slice_card_by_property_id(self, property_id: np.ndarray):
        return slice_element_by_property_id(self, property_id)

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['property_id'].append(self.property_id)
        nodes = np.unique(self.nodes.flatten())
        nodes = nodes[nodes > 0]
        used_dict['node_id'].append(nodes)

    def check_types(self):
        assert self.element_id.dtype.name in NUMPY_INTS, self.element_id.dtype.name
        assert self.property_id.dtype.name in NUMPY_INTS, self.property_id.dtype.name
        assert self.tflag.dtype.name in {'int8', 'int32', 'int64'}, self.tflag.dtype.name

    @property
    def all_properties(self) -> list[Any]:
        model = self.model
        all_props = [
            model.pshell, model.pcomp,
            model.pcompg, model.plplane,
            model.pmic,  # massless microphone
            ]  # shells
        parent = getattr(model, '_parent_model', None)
        if parent is not None:
            all_props.extend([
                parent.pshell, parent.pcomp,
                parent.pcompg, parent.plplane,
                parent.pmic,
            ])
        return all_props

    @property
    def allowed_properties(self) -> list[Any]:
        all_props = self.all_properties
        props = [prop for prop in all_props if prop.n > 0]
        assert len(props) > 0, f'{self.type}: all_props={all_props}'
        return props

    def get_edge_axes(self) -> tuple[np.ndarray, np.ndarray]:
        grid = self.model.grid
        xyz = grid.xyz_cid0()
        nid = grid.node_id

        nnodes_per_element = self.nodes.shape[1]
        if nnodes_per_element in {3, 6}:
            inids = np.searchsorted(nid, self.nodes[:, :3])
            assert self.nodes.shape[1] == 3, inids.shape
            xyz1 = xyz[inids[:, 0]]
            xyz2 = xyz[inids[:, 1]]
            xyz3 = xyz[inids[:, 2]]
        elif nnodes_per_element in {4, 8}:
            inids = np.searchsorted(nid, self.nodes[:, :4])
            assert self.nodes.shape[1] == 4, inids.shape
            xyz1 = xyz[inids[:, 0], :]
            xyz2 = xyz[inids[:, 1], :]
            xyz3 = xyz[inids[:, 2], :]
            xyz4 = xyz[inids[:, 3], :]

            g12 = (xyz1 + xyz2) / 2.
            g23 = (xyz2 + xyz3) / 2.
            g34 = (xyz3 + xyz4) / 2.
            g14 = (xyz1 + xyz4) / 2.
            x = g23 - g14
            yprime = g34 - g12
            normal = np.cross(x, yprime)
            assert x.shape == normal.shape
            y = np.cross(normal, x)
            assert y.shape == normal.shape
        else:
            raise RuntimeError(nnodes_per_element)
        return x, y

    def material_coordinate_system(self,
                                   stop_on_failure: bool = True) -> tuple[float,
                                                                          np.ndarray, np.ndarray,
                                                                          np.ndarray, np.ndarray]:
        """
        Determines the material coordinate system

        Parameters
        ----------
        normal (3, ) float ndarray
            the unit normal vector
        xyz1234 (4, 3) float ndarray
            the xyz coordinates

        Returns
        -------
        dxyz : float
            the mean length of the element
        centroid : (3, ) float ndarray
            the centroid of the element
        imat : (3, ) float ndarray
            the element unit i vector
        jmat : (3, ) float ndarray
            the element unit j vector
        normal : (3, ) float ndarray
            the unit normal vector

        .. todo:: rotate the coordinate system by the angle theta

        """
        nnodes_per_element = self.nodes.shape[1]
        if nnodes_per_element in {3, 6}:
            dxyz, centroid, normal, xyz1, xyz2 = self._dxyz_centroid_normal_xyz1_xyz2(ndim=3)
            imat, jmat = material_coordinate_system(
                self, normal, xyz1, xyz2, centroid=centroid, stop_on_failure=stop_on_failure)
        else:
            dxyz, centroid, normal, xyz1, xyz2 = self._dxyz_centroid_normal_xyz1_xyz2(ndim=4)
            imat, jmat = material_coordinate_system(
                self, normal, xyz1, xyz2, centroid=centroid, stop_on_failure=stop_on_failure)
        return dxyz, centroid, imat, jmat, normal

    def element_coordinate_system(self,
                                  stop_on_failure: bool = True) -> tuple[float,
                                                                         np.ndarray, np.ndarray,
                                                                         np.ndarray, np.ndarray]:
        """
        Determines the element coordinate system

        Parameters
        ----------
        normal (3, ) float ndarray
            the unit normal vector
        xyz1234 (4, 3) float ndarray
            the xyz coordinates

        Returns
        -------
        dxyz : float
            the mean length of the element
        centroid : (3, ) float ndarray
            the centroid of the element
        imat : (3, ) float ndarray
            the element unit i vector
        jmat : (3, ) float ndarray
            the element unit j vector
        normal : (3, ) float ndarray
            the unit normal vector

        .. todo:: rotate the coordinate system by the angle theta

        """
        nnodes_per_element = self.nodes.shape[1]
        if nnodes_per_element in {3, 6}:
            dxyz, centroid, normal, xyz1, xyz2 = self._dxyz_centroid_normal_xyz1_xyz2(ndim=3)
            ielement, jelement = element_coordinate_system(
                self, normal, xyz1, xyz2, stop_on_failure=stop_on_failure)
        else:
            dxyz, centroid, normal, xyz1, xyz2, xyz3, xyz4 = self._dxyz_centroid_normal_xyz1234()
            ielement, jelement = quad_element_coordinate_system(
                self, normal, xyz1, xyz2, xyz3, xyz4, stop_on_failure=stop_on_failure)
        return dxyz, centroid, ielement, jelement, normal

    def _dxyz_centroid_normal_xyz1234(self) -> tuple[np.ndarray, np.ndarray, np.ndarray,
                                                     np.ndarray, np.ndarray,
                                                     np.ndarray, np.ndarray]:
        grid = self.model.grid
        xyz = grid.xyz_cid0()
        nid = grid.node_id

        base_nodes = self.base_nodes
        assert base_nodes.shape[1] == 4, base_nodes.shape
        inode_T = _node_indices_T(nid, base_nodes)
        b = np.take(xyz, inode_T, axis=0)  # (4, neid, 3) C-contiguous
        xyz1, xyz2, xyz3, xyz4 = b[0], b[1], b[2], b[3]

        centroid = xyz1 + xyz2
        centroid += xyz3
        centroid += xyz4
        centroid *= 0.25

        normal = _shell_cross3(xyz3 - xyz1, xyz4 - xyz2)
        norm = _shell_norm3(normal)
        if np.all(norm > 0.):
            normal *= np.reciprocal(norm)[:, np.newaxis]
        else:
            ipos = norm > 0.
            unit_normal = np.full(normal.shape, np.nan, dtype=normal.dtype)
            unit_normal[ipos] = normal[ipos] / norm[ipos, np.newaxis]
            normal = unit_normal

        # take the mean edge length / 2 to size the vectors in the GUI
        dxyz = _shell_norm3(xyz2 - xyz1)
        dxyz += _shell_norm3(xyz3 - xyz2)
        dxyz += _shell_norm3(xyz4 - xyz3)
        dxyz += _shell_norm3(xyz1 - xyz4)
        dxyz *= 0.125
        return dxyz, centroid, normal, xyz1, xyz2, xyz3, xyz4

    def _dxyz_centroid_normal_xyz1_xyz2(self, ndim: int) -> tuple[np.ndarray, np.ndarray, np.ndarray,
                                                                  np.ndarray, np.ndarray]:
        if ndim == 4:
            dxyz, centroid, normal, xyz1, xyz2, _, _ = self._dxyz_centroid_normal_xyz1234()
            return dxyz, centroid, normal, xyz1, xyz2

        grid = self.model.grid
        xyz = grid.xyz_cid0()
        nid = grid.node_id

        base_nodes = self.base_nodes
        assert base_nodes.shape[1] == 3, base_nodes.shape
        inode_T = _node_indices_T(nid, base_nodes)
        b = np.take(xyz, inode_T, axis=0)  # (3, neid, 3) C-contiguous
        xyz1, xyz2, xyz3 = b[0], b[1], b[2]

        centroid = xyz1 + xyz2
        centroid += xyz3
        centroid *= (1.0 / 3.0)

        a = xyz1 - xyz2
        b_edge = xyz1 - xyz3
        normal = _shell_cross3(a, b_edge)
        norm = _shell_norm3(normal)
        if np.all(norm > 0.):
            normal *= np.reciprocal(norm)[:, np.newaxis]
        else:
            ipos = norm > 0.
            unit_normal = np.full(normal.shape, np.nan, dtype=normal.dtype)
            unit_normal[ipos] = normal[ipos] / norm[ipos, np.newaxis]
            normal = unit_normal

        # take the mean edge length / 2 to size the vectors in the GUI
        # reuse a = xyz1 - xyz2 and b_edge = xyz1 - xyz3
        dxyz = _shell_norm3(a)
        dxyz += _shell_norm3(b_edge)
        dxyz += _shell_norm3(xyz3 - xyz2)
        dxyz *= (1.0 / 6.0)
        return dxyz, centroid, normal, xyz1, xyz2

    @abstractmethod
    def area(self):
        ...

    def volume(self) -> np.ndarray:
        A = self.area()
        t = self.total_thickness()
        volume = A * t
        inan = np.isnan(volume)
        if np.any(inan):
            msg = (f'{self.type} has nan volume; volume={volume[inan]}\n'
                   f'element_id={self.element_id[inan]}'
                   f'property_id={self.property_id[inan]}\n')
            if not np.all(np.isfinite(A[inan])):
                msg += f'area={A[inan]}\n'
            if not np.all(np.isfinite(t[inan])):
                msg += f't={t[inan]}\n'
            if np.any(np.isnan(t[inan])):
                msg += (
                    f'tflag={self.tflag[inan]}\n'
                    f'T={self.T[inan, :]}')
            model = self.model
            model.log.error(msg)
            if not model.allow_nan_thickness:
                raise RuntimeError(msg)
        return volume

    def get_allowed_property_index(self, allowed_properties: list[Any]) -> np.ndarray:
        indexi = np.full(len(self.property_id), -1, dtype='int32')
        assert len(allowed_properties) > 0, allowed_properties
        for i, prop in enumerate(allowed_properties):
            ilookup, iall = searchsorted_filter(prop.property_id, self.property_id)
            if len(iall) == 0:
                continue
            indexi[ilookup] = i
        return indexi

    def mass_material_id(self) -> np.ndarray:
        element_id, property_id, material_id = expanded_mass_material_id(
            self.element_id, self.property_id, self.allowed_properties)
        _check_mass_material_id(self.model, property_id, material_id)
        return material_id

    def detailed_mass(self) -> np.ndarray:
        element_id, property_id, material_id = expanded_mass_material_id(
            self.element_id, self.property_id, self.allowed_properties)
        _check_mass_material_id(self.model, property_id, material_id)
        return material_id

    def total_thickness(self) -> np.ndarray:
        #print(self.tflag)
        #print(self.T)
        thickness = shell_thickness(self.model,
                                    self.tflag, self.T,
                                    self.property_id, self.allowed_properties,
                                    self.type)
        inan = np.isnan(thickness)
        if np.any(inan):
            log = self.model.log
            pids = np.unique(self.property_id[inan])
            log.warning(f'eids={self.element_id[inan]} with pids={pids} has nan thickness')
            allowed_properties = self.allowed_properties
            iprops = self.get_allowed_property_index(allowed_properties)
            #print('iprops =', iprops)
            #print(self.type, '.properties', self.property_id)
            uprops = np.unique(iprops)
            for iprop in uprops:
                #print('pids in pshell', self.model.pshell.property_id)
                i = np.where(iprop == iprops)[0]
                pids = self.property_id[i]
                #print('iprop =', iprop, type(iprop))
                #print('pids =', pids, type(pids))
                propcard = allowed_properties[iprop]
                prop = propcard.slice_card_by_property_id(pids)
                log.warning(prop.write(size=8))

        #thickness = shell_thickness(self.model,
                                    #self.tflag, self.T,
                                    #self.property_id, self.allowed_properties)
        #inan = np.isnan(thickness)
        if inan.sum():
            self.model.log.error(thickness[inan])
        if not self.model.allow_nan_thickness:
            # PMIC (microphone) shells are massless and have no thickness
            is_pmic = np.isin(self.property_id, self.model.pmic.property_id)
            assert thickness.sum() > 0. or is_pmic.all(), thickness
        return thickness

    def mass_per_area(self) -> np.ndarray:
        nelement = len(self.element_id)
        assert nelement > 0, nelement
        mass_per_area = shell_mass_per_area(
            self.model, self.tflag, self.T,
            self.property_id, self.allowed_properties)
        assert len(mass_per_area) == nelement, mass_per_area
        #if np.isnan(mass_per_area.max()):
            #inan = np.isnan(mass_per_area)
            #eid = self.element_id[inan]
            #raise RuntimeError(f'element_id={eid} has nan mass_per_area')
        return mass_per_area

    #def total_thickness(self) -> np.ndarray:
        #"""TODO: doesn't consider differential thickness"""
        #total_thickness = shell_total_thickness(
            #self.property_id, self.allowed_properties)
        #return total_thickness

    def nsm_per_area(self) -> np.ndarray:
        total_thickness = shell_nonstructural_mass(
            self.property_id, self.allowed_properties)
        return total_thickness

    def mass_breakdown(self) -> np.ndarray:
        """
        [area, nsm, rho, t, mass_per_area, mass]
        TODO: doesn't consider differential thickness
        """
        nelement = len(self.element_id)
        assert nelement > 0, nelement
        mass_per_area_breakdown = shell_mass_per_area_breakdown(
            self.model, self.tflag, self.T,
            self.property_id, self.allowed_properties)
        assert len(mass_per_area_breakdown) == nelement, mass_per_area_breakdown

        mass_per_area = mass_per_area_breakdown[:, -1]
        area = self.area()
        mass = mass_per_area * area

        _check_shell_mass(self, mass, area)
        breakdown = np.column_stack([area, mass_per_area_breakdown, mass])
        assert breakdown.shape[1] == 6, breakdown.shape
        return breakdown

    def mass(self) -> np.ndarray:
        """TODO: doesn't consider differential thickness"""
        mass_per_area = self.mass_per_area()

        area = self.area()

        #print('mass_per_area =', mass_per_area)
        #print('area =', area)
        mass = mass_per_area * area
        #print('*mass =', mass)
        _check_shell_mass(self, mass, area)
        return mass
        #tscales = self.get_thickness_scale()
        #try:
            #mpa = self.pid_ref.MassPerArea(tflag=self.tflag, tscales=tscales)
        #except TypeError:
            #print(self.pid_ref)
            #raise

        #if mpa == 0.0:
            #return 0.0

        #area = self.area()
        #try:
            #return mpa * A
        #except TypeError:
            #msg = 'mass/area=%s area=%s prop_type=%s' % (mpa, A, self.pid_ref.type)
            #raise TypeError(msg)

    def set_from_op2(self, element_id, property_id, nodes, zoffset=None,
                     tflag=None, T=None, theta=None, mcid=None):
        """
        Sets the elements from an OP2 record

        Notes
        -----
        Appends to existing elements (e.g., CQUAD4F/CTRIAF records are also
        read as CQUAD4/CTRIA3).
        """
        #(eid, pid, n1, n2, n3, n4, n5, n6, theta, zoffs, t1, t2, t3) = out
        if self.n > 0 and len(self.element_id) == self.n:
            old = (self.element_id, self.property_id, self.nodes, self.zoffset,
                   self.tflag, self.T, self.theta, self.mcid)
            self.n = 0
            self.set_from_op2(element_id, property_id, nodes, zoffset=zoffset,
                              tflag=tflag, T=T, theta=theta, mcid=mcid)
            new = (self.element_id, self.property_id, self.nodes, self.zoffset,
                   self.tflag, self.T, self.theta, self.mcid)
            (self.element_id, self.property_id, self.nodes, self.zoffset,
             self.tflag, self.T, self.theta, self.mcid) = [
                 np.concatenate([oldi, newi]) for oldi, newi in zip(old, new)]
            self.n = len(self.element_id)
            self.ifile = np.zeros(self.n, dtype='int32')
            self.check_types()
            return
        ncards = len(element_id)
        assert element_id.min() > 0, element_id
        assert property_id.min() > 0, property_id
        assert nodes.min() >= 0, nodes

        if mcid is not None:
            assert mcid.min() >= -1, nodes

        idtype = element_id.dtype
        self.ifile = np.zeros(ncards, dtype='int32')
        self.element_id = element_id
        self.property_id = property_id
        self.nodes = nodes

        if zoffset is None:
            zoffset = np.full(ncards, np.nan, dtype=self.model.fdtype)
        assert zoffset is not None
        fdtype = zoffset.dtype.name
        assert zoffset.dtype.name in NUMPY_FLOATS, zoffset.dtype.name
        self.zoffset = zoffset

        if theta is None:
            theta = np.full(ncards, np.nan, dtype=fdtype)
        self.theta = theta

        if mcid is None:
            mcid = np.full(ncards, -1, dtype=idtype)
        self.mcid = mcid

        if tflag is None:
            tflag = np.zeros(ncards, dtype=idtype)
        else:
            utflag = np.unique(tflag)
            assert tflag.min() in {0, 1}, utflag
            assert tflag.max() in {0, 1}, utflag
        self.tflag = tflag

        nbase_nodes = self.base_nodes.shape[1]
        if T is None:
            T = np.zeros((ncards, nbase_nodes), dtype=fdtype)
        assert T.shape == (ncards, nbase_nodes), T.shape
        self.T = T

        self.n = ncards
        self.check_types()

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        nid = stack_node_ids(self.model)
        props = list(self.allowed_properties)
        parent = getattr(self.model, '_parent_model', None)
        if parent is not None:
            props.extend(parent.shell_property_cards)
        pids = hstack_msg([prop.property_id for prop in props],
                          msg=f'no shell properties for {self.type}')
        #for prop in self.allowed_properties:
            #print(prop.write(size=8))
        assert len(pids) > 0, self.allowed_properties
        pids.sort()

        base_nodes = self.base_nodes
        midside_nodes = self.midside_nodes
        assert base_nodes is not None
        #print(self.base_nodes)
        geom_check(self,
                   missing,
                   node=(nid, base_nodes), filter_node0=False,
                   property_id=(pids, self.property_id))
        if midside_nodes is not None:
            geom_check(self,
                       missing,
                       node=(nid, midside_nodes), filter_node0=True)

    @property
    def max_id(self) -> int:
        return max(self.element_id.max(), self.property_id.max(),
                   self.nodes.max(), self.mcid.max())

    @parse_check
    def write_file(self, file_obj: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        if self.max_id >= 100_000_000:
            size = 16
        if size == 8:
            self.write_file_8(file_obj, write_card_header=write_card_header)
        else:
            self.write_file_16(file_obj, is_double=is_double, write_card_header=write_card_header)
        return


def _check_shell_mass(element: ShellElement, mass: np.ndarray, area=np.ndarray):
    inan = np.isnan(mass)
    if np.any(inan):
        #pids = np.unique(self.property_id[inan])
        msg = f'{element.type} has nan mass\n'
        msg += f'element_id={element.element_id[inan]}\n'
        msg += f'property_id={element.property_id[inan]}\n'
        msg += f'area={area[inan]}\n'
        mass_per_area = element.mass_per_area()
        t = element.total_thickness()
        msg += f'mass_per_area={mass_per_area[inan]}\n'
        msg += f't={t[inan]}\n'
        msg += f'all_properties={element.all_properties}\n'
        model: BDF = element.model
        model.log.warning(msg)
        if not model.allow_nan_mass:
            raise RuntimeError(msg)
        #self.model.log.warning(f'eids={self.element_id[inan]} with pids={pids} has nan mass')


class CTRIA3(ShellElement):
    """
    +--------+-------+-------+----+----+----+------------+---------+
    |   1    |   2   |   3   |  4 |  5 |  6 |     7      |    8    |
    +========+=======+=======+=====+===+====+============+=========+
    | CTRIA3 |  EID  |  PID  | N1 | N2 | N3 | THETA/MCID | ZOFFSET |
    +--------+-------+-------+----+----+----+------------+---------+
    |        |       | TFLAG | T1 | T2 | T3 |            |         |
    +--------+-------+-------+----+----+----+------------+---------+

    """
    @Element.clear_check
    def clear(self):
        fdtype = self.model.fdtype
        self.element_id = np.array([], dtype='int32')
        self.property_id = np.array([], dtype='int32')
        self.nodes = np.zeros((0, 3), dtype='int32')
        self.mcid = np.array([], dtype='int32')
        self.theta = np.array([], dtype=fdtype)
        self.zoffset = np.array([], dtype=fdtype)
        self.tflag = np.array([], dtype='int32')
        self.T = np.zeros((0, 3), dtype=fdtype)

    def add(self, eid: int, pid: int, nids: list[int],
            theta_mcid: int|float=0.0, zoffset: float=0.,
            tflag: int=0, T1=None, T2=None, T3=None,
            ifile: int=0, comment: str='') -> int:
        self.cards.append(((eid, pid, nids,
                            theta_mcid, zoffset,
                            tflag, T1, T2, T3,
                            ifile, comment)))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int,
                 comment: str='') -> int:
        if self.debug:
            self.model.log.debug(f'adding card {card}')
        #: Element ID
        eid = integer(card, 1, 'eid')
        #: Property ID
        pid = integer_or_blank(card, 2, 'pid', default=eid)

        nids = integers(card, 3, 6, 'n%d')
        if len(card) > 6:
            fdouble_or_blank = double_or_blank if self.model.is_strict_card_parser else force_double_or_blank
            theta_mcid = integer_double_or_blank(card, 6, 'theta_mcid', default=0.0)
            zoffset = fdouble_or_blank(card, 7, 'zoffset', default=0.0)
            blank(card, 8, 'blank')
            blank(card, 9, 'blank')

            tflag = integer_or_blank(card, 10, 'tflag', default=0)
            T1 = fdouble_or_blank(card, 11, 'T1')
            T2 = fdouble_or_blank(card, 12, 'T2')
            T3 = fdouble_or_blank(card, 13, 'T3')
            assert len(card) <= 14, f'len(CTRIA3 card) = {len(card):d}\ncard={card}\n tflag={tflag} T123=[{T1}, {T2}, {T3}]'
        else:
            theta_mcid = 0.0
            zoffset = 0.0
            tflag = 0
            T1 = None
            T2 = None
            T3 = None
        self.cards.append((eid, pid, nids,
                            theta_mcid, zoffset,
                            tflag, T1, T2, T3,
                            ifile, comment))
        self.n += 1
        return self.n - 1

    @Element.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        element_id = np.zeros(ncards, dtype=idtype)
        property_id = np.zeros(ncards, dtype=idtype)
        nodes = np.zeros((ncards, 3), dtype=idtype)
        tflag = np.zeros(ncards, dtype='int8')
        mcid = np.full(ncards, -1, dtype=idtype)
        theta = np.full(ncards, np.nan, dtype=fdtype)
        zoffset = np.full(ncards, np.nan, dtype=fdtype)
        T = np.zeros((ncards, 3), dtype=fdtype)
        for icard, card in enumerate(self.cards):
            (eid, pid, nids,
             theta_mcid, zoffseti,
             tflagi, T1, T2, T3,
             ifilei, comment) = card

            ifile[icard] = ifilei
            element_id[icard] = eid
            property_id[icard] = pid
            nodes[icard, :] = nids
            zoffset[icard] = zoffseti
            tflag[icard] = tflagi
            if isinstance(theta_mcid, float):
                theta[icard] = theta_mcid
            else:
                mcid[icard] = theta_mcid
            T[icard, :] = [T1, T2, T3]
        self._save(element_id, property_id, nodes,
                   zoffset=zoffset, mcid=mcid, theta=theta,
                   tflag=tflag, T=T, ifile=ifile)
        self.sort()
        self.cards = []

    def convert(self, xyz_scale: float=1.0,
                **kwargs):
        self.zoffset *= xyz_scale

        # T is a thickness if tflag == 0 (unless T=nan)
        itflag = (self.tflag == 0)
        self.T[itflag] *= xyz_scale

    def _save(self, element_id, property_id, nodes,
              zoffset, mcid, theta,
              tflag, T, ifile=None, comment=None):
        assert element_id.min() >= 0, element_id
        assert property_id.min() >= 0, property_id
        assert nodes.min() >= 0, nodes
        ncards_existing = len(self.element_id)
        if ifile is None:
            ifile = np.zeros(len(element_id), dtype='int32')
        if ncards_existing > 0:
            ifile = np.hstack([self.ifile, ifile])
            element_id = np.hstack([self.element_id, element_id])
            property_id = np.hstack([self.property_id, property_id])
            nodes = np.vstack([self.nodes, nodes])
            mcid = np.hstack([self.mcid, mcid])
            theta = np.hstack([self.theta, theta])
            tflag = np.hstack([self.tflag, tflag])
            T = np.vstack([self.T, T])
            zoffset = np.hstack([self.zoffset, zoffset])
        assert len(ifile) == len(element_id)
        save_ifile_comment(self, ifile, comment)
        self.element_id = element_id
        self.property_id = property_id
        self.nodes = nodes
        self.tflag = tflag
        self.mcid = mcid
        self.theta = theta
        self.zoffset = zoffset
        self.T = T
        self.n = len(element_id)

    def __apply_slice__(self, element: CTRIA3, i: np.ndarray) -> None:  # ignore[override]
        element.ifile = self.ifile[i]
        element.element_id = self.element_id[i]
        element.property_id = self.property_id[i]
        element.nodes = self.nodes[i, :]
        element.tflag = self.tflag[i]
        element.mcid = self.mcid[i]
        element.theta = self.theta[i]
        element.zoffset = self.zoffset[i]
        element.T = self.T[i, :]
        element.n = len(element.element_id)

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        used_dict['property_id'].append(self.property_id)
        used_dict['node_id'].append(self.nodes.ravel())
        used_dict['coord_id'].append(self.mcid[self.mcid >= 0])

    def card_headers(self, size: int=8) -> list[str]:
        theta_mcid = 'th_mcid' if size == 8 else 'theta_mcid'
        headers = [
            'CTRIA3', 'eid', 'pid', 'node1', 'node2', 'node3',
            theta_mcid, 'zoffset', 'blank', 'blank', 'tflag', 'T1', 'T2', 'T3',
        ]
        return headers

    def write_h5(self, h5file, element_group,
                 write_ifile: bool=False, write_comments: bool=False):
        neid, nnode = self.nodes.shape
        nnode_midside = self.base_nodes.shape[1]
        if neid == 0:
            return
        from tables import Int64Col, Float64Col
        from pyNastran.bdfv.bdf_interface.h5_pytables.utils import (
            add_optional_h5_columns, fill_optional_h5_columns)
        h5_dict = {
            'EID': Int64Col(pos=0),  # Signed 64-bit integer
            'PID': Int64Col(pos=1),  # Signed 64-bit integer
            'G': Int64Col(shape=(nnode,), pos=2),  # double (double-precision)
            'THETA': Float64Col(pos=3),
            'ZOFFS': Float64Col(pos=4),
            'TFLAG': Int64Col(pos=5),
            'T': Float64Col(shape=(nnode_midside,), pos=6),
            'MCID': Int64Col(pos=7),
            'DOMAIN_ID': Int64Col(pos=8),
        }
        ifile_arr, comments_bytes = add_optional_h5_columns(
            h5_dict, self, self.element_id,
            write_ifile=write_ifile, write_comments=write_comments,
        )
        table = h5file.create_table(element_group, self.type, h5_dict)
        T = self.T.copy()
        inan = np.isnan(T)
        T[inan] = -1.0
        arr = np.empty(neid, dtype=table.dtype)
        arr["EID"] = self.element_id
        arr["PID"] = self.property_id
        arr["G"] = self.nodes
        arr["THETA"] = self.theta
        arr["ZOFFS"] = self.zoffset
        arr["TFLAG"] = self.tflag
        arr["T"] = T
        arr["MCID"] = self.mcid
        arr["DOMAIN_ID"] = np.ones(neid, dtype='int64')
        fill_optional_h5_columns(arr, ifile_arr, comments_bytes)
        table.append(arr)

    @parse_check
    def write_file_8(self, bdf_file: TextIOLike,
                     write_card_header: bool=False) -> None:
        assert self.max_id < 100_000_000, self.max_id
        if write_card_header:
            bdf_file.write(print_card_8_comment(self.card_headers()))
        n = len(self.element_id)
        if n == 0:
            return

        no_zoffset = bool(np.all(self.zoffset == 0.0))
        no_theta_mcid = bool(
            np.all(self.mcid == -1) and
            np.all(np.isnan(self.theta) | (self.theta == 0.0))
        )
        remove_tflag = bool(
            np.all(self.tflag == 0) and
            np.all(np.isnan(self.T))
        )

        chunk = 65_536
        ctria3_prefix = np.frombuffer(b'CTRIA3', dtype=np.uint8)

        if remove_tflag:
            width = 49 if (no_zoffset and no_theta_mcid) else (57 if no_zoffset else 65)
            line_buf = np.full((min(n, chunk), width), 32, dtype=np.uint8)
            line_buf[:, 0:6] = ctria3_prefix
            line_buf[:, width - 1] = 10  # '\n'
            for i0 in range(0, n, chunk):
                i1 = min(i0 + chunk, n)
                m = i1 - i0
                lb = line_buf[:m]
                lb[:, 8:16] = array_int_8_ascii(self.element_id[i0:i1])
                lb[:, 16:24] = array_int_8_ascii(self.property_id[i0:i1])
                lb[:, 24:48] = array_int_8_ascii(self.nodes[i0:i1].ravel()).reshape(m, 24)
                if not no_theta_mcid:
                    lb[:, 48:56] = _combine_theta_mcid_8_ascii(self.mcid[i0:i1], self.theta[i0:i1])
                if not no_zoffset:
                    lb[:, 56:64] = _float_nan_8_ascii(self.zoffset[i0:i1], default=0.0)
                bdf_file.write(lb.tobytes().decode('ascii'))
            return

        # Multiline-capable path (some elements have tflag != 0 or non-default T)
        for i0 in range(0, n, chunk):
            i1 = min(i0 + chunk, n)
            m = i1 - i0
            tflag_c = self.tflag[i0:i1]
            T_c = self.T[i0:i1]
            has_line2 = (tflag_c != 0) | np.any(~np.isnan(T_c) & (T_c != 1.0), axis=1)

            line1 = np.full((m, 65), 32, dtype=np.uint8)
            line1[:, 0:6] = ctria3_prefix
            line1[:, 8:16] = array_int_8_ascii(self.element_id[i0:i1])
            line1[:, 16:24] = array_int_8_ascii(self.property_id[i0:i1])
            line1[:, 24:48] = array_int_8_ascii(self.nodes[i0:i1].ravel()).reshape(m, 24)
            if not no_theta_mcid:
                line1[:, 48:56] = _combine_theta_mcid_8_ascii(self.mcid[i0:i1], self.theta[i0:i1])
            if not no_zoffset:
                line1[:, 56:64] = _float_nan_8_ascii(self.zoffset[i0:i1], default=0.0)
            line1[:, 64] = 10

            n_line2 = int(np.count_nonzero(has_line2))
            if n_line2 == 0:
                bdf_file.write(line1.tobytes().decode('ascii'))
            elif n_line2 == m:
                buf2 = np.full((m, 114), 32, dtype=np.uint8)
                buf2[:, :65] = line1
                buf2[:, 81:89] = array_int_8_ascii(tflag_c, default=0)
                buf2[:, 89:113] = _float_nan_8_ascii(T_c, default=1.0).reshape(m, 24)
                buf2[:, 113] = 10
                bdf_file.write(buf2.tobytes().decode('ascii'))
            else:
                line2 = np.full((n_line2, 49), 32, dtype=np.uint8)
                line2[:, 16:24] = array_int_8_ascii(tflag_c[has_line2], default=0)
                line2[:, 24:48] = _float_nan_8_ascii(T_c[has_line2], default=1.0).reshape(n_line2, 24)
                line2[:, 48] = 10

                splits = np.flatnonzero(has_line2[1:] != has_line2[:-1]) + 1
                starts = np.concatenate(([0], splits))
                ends = np.concatenate((splits, [m]))
                parts = []
                l2_pos = 0
                for s, e in zip(starts.tolist(), ends.tolist()):
                    if has_line2[s]:
                        k = e - s
                        pair = np.empty((k, 114), dtype=np.uint8)
                        pair[:, :65] = line1[s:e]
                        pair[:, 65:] = line2[l2_pos:l2_pos + k]
                        parts.append(pair.tobytes())
                        l2_pos += k
                    else:
                        parts.append(line1[s:e].tobytes())
                bdf_file.write(b''.join(parts).decode('ascii'))
        return

    @parse_check
    def write_file_16(self, bdf_file: TextIOLike,
                      is_double: bool=False,
                      write_card_header: bool=False) -> None:
        n = len(self.element_id)
        if n == 0:
            return
        headers = self.card_headers(size=16)
        if write_card_header:
            bdf_file.write(print_card_16_comment(headers))
        no_zoffset = bool(np.all(np.isnan(self.zoffset) | (self.zoffset == 0.0)))
        no_theta_mcid = bool(
            np.all(self.mcid == -1) and
            np.all(np.isnan(self.theta) | (self.theta == 0.0))
        )
        remove_tflag = bool(
            np.all(self.tflag == 0) and
            np.all(np.isnan(self.T))
        )
        if remove_tflag and no_zoffset and no_theta_mcid:
            # Fast vectorized ASCII buffer path:
            # Line 1: 'CTRIA3* '(8) + eid(16) + pid(16) + n1(16) + n2(16) + '\n'(1) = 73
            # Line 2: '*       '(8) + n3(16) + '\n'(1) = 25  -> total 98 bytes
            chunk = 65_536
            line_buf = np.full((min(n, chunk), 98), 32, dtype=np.uint8)
            line_buf[:, 0:7] = np.frombuffer(b'CTRIA3*', dtype=np.uint8)
            line_buf[:, 72] = 10
            line_buf[:, 73] = 42
            line_buf[:, 97] = 10
            for i0 in range(0, n, chunk):
                i1 = min(i0 + chunk, n)
                m = i1 - i0
                lb = line_buf[:m]
                lb[:, 8:24] = array_int_16_ascii(self.element_id[i0:i1])
                lb[:, 24:40] = array_int_16_ascii(self.property_id[i0:i1])
                lb[:, 40:56] = array_int_16_ascii(self.nodes[i0:i1, 0])
                lb[:, 56:72] = array_int_16_ascii(self.nodes[i0:i1, 1])
                lb[:, 81:97] = array_int_16_ascii(self.nodes[i0:i1, 2])
                bdf_file.write(lb.tobytes().decode('ascii'))
            return

        size = 16
        blank_str = ' ' * 16
        #from pyNastran.bdf.field_writer import print_card_8
        element_id = array_str(self.element_id, size=size)
        property_id = array_str(self.property_id, size=size)
        nodes_ = array_str(self.nodes, size=size)
        tflags = array_default_int(self.tflag, default=0, size=size)
        zoffsets = array_default_float(self.zoffset, default=0.0, size=size, is_double=is_double)
        Ts = array_default_float_nan(self.T, default=1.0, size=size, is_double=is_double)
        theta_mcids = combine_int_float_array(
            self.mcid, self.theta,
            int_default=-1, float_default=0.0, size=size, is_double=is_double)
        for eid, pid, nodes, theta_mcid, zoffset, tflag, T in zip_longest(
            element_id, property_id, nodes_, theta_mcids, zoffsets, tflags, Ts):

            row1 = [eid, pid] + nodes.tolist()
            T1, T2, T3 = T
            #if np.isnan(theta):
                #theta_mcid = '%8d' % mcid
            #else:
                #theta_mcid = print_field_8(theta)

            row2_data0 = [theta_mcid, zoffset,  # actually part of line 1
                         tflag, T1, T2, T3]
            #if row2_data0 == [0.0, 0.0, 0, 1.0, 1.0, 1.0]:
            if row2_data0 == ['', '', '', blank_str, blank_str, blank_str]:
                msg = (
                    'CTRIA3* %16s%16s%16s%16s\n'
                    '*       %16s\n') % tuple(row1)
            else:
                row2_data = [theta_mcid, zoffset, '',
                             '', tflag, T1, T2, T3]
                list_fields = ['CTRIA3'] + row1 + row2_data
                msg = print_card_16(list_fields)
            bdf_file.write(msg)
        return

    def area(self):
        return tri_area(self.model.grid, self.nodes)

    def centroid(self) -> np.ndarray:
        """centroid ignores density and zoffset"""
        centroid = tri_centroid(self.model.grid, self.nodes)
        return centroid

    def center_of_mass(self) -> np.ndarray:
        """center_of_mass considers density and zoffset"""
        return shell_center_of_mass(self)

    def normal(self) -> np.ndarray:
        normal = self.area_centroid_normal()[2]
        return normal

    def area_centroid_normal(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        area, centroid, normal = tri_area_centroid_normal(self.model.grid, self.nodes)
        return area, centroid, normal

    def consistent_mass_matrix(self) -> np.ndarray:
        """Consistent mass matrix (translational DOFs only).

        Returns (nelements, 9, 9).
        """
        xyz = self.model.grid.xyz_cid0()
        nid = self.model.grid.node_id
        inode = np.searchsorted(nid, self.nodes)
        all_xyz = xyz[inode]
        mpa = self.mass_per_area()
        return consistent_mass_ctria3(all_xyz, mpa)

    def edges(self) -> np.ndarray:
        n1 = self.nodes[:, 0]
        n2 = self.nodes[:, 1]
        n3 = self.nodes[:, 2]
        e1 = np.column_stack([n1, n2])
        e2 = np.column_stack([n2, n3])
        e3 = np.column_stack([n3, n1])
        edges = np.vstack([e1, e2, e3])
        edges.sort(axis=1)
        return edges

    @property
    def base_nodes(self) -> np.ndarray:
        return self.nodes

    @property
    def midside_nodes(self):
        return None

    def flip_normal(self, i=None) -> None:
        """
        Flips normal of element.

        ::

               1           1            2
              * *   -->   * *    -->   * *
             *   *       *   *        *   *
            2-----3     3-----2      3-----1
            nominal     fast flip   perserve material orientation

        """
        if i is None:
            i = slice(len(self.element_id))
        #self.nodes[i, :] = self.nodes[i, [0, 2, 1]] # fast flip
        self.nodes[i, :] = self.nodes[i, [1, 0, 2]]  # preserve material orientation

    def quality(self):
        return tri_quality_nodes(self.model.grid, self.nodes)

    def jacobian_ratio(self) -> np.ndarray:
        """min(det J) / max(|det J|) at the corner nodes; 1.0 is ideal"""
        return tria_jacobian_ratio(self.model.grid, self.nodes)


class CTRIAR(ShellElement):
    """
    +--------+-------+-------+----+----+----+------------+---------+
    |   1    |   2   |   3   |  4 |  5 |  6 |     7      |    8    |
    +========+=======+=======+=====+===+====+============+=========+
    | CTRIAR |  EID  |  PID  | N1 | N2 | N3 | THETA/MCID | ZOFFSET |
    +--------+-------+-------+----+----+----+------------+---------+
    |        |       | TFLAG | T1 | T2 | T3 |            |         |
    +--------+-------+-------+----+----+----+------------+---------+

    """

    @Element.clear_check
    def clear(self):
        fdtype = self.model.fdtype
        self.element_id = np.array([], dtype='int32')
        self.property_id = np.array([], dtype='int32')
        self.nodes = np.zeros((0, 3), dtype='int32')
        self.mcid = np.array([], dtype='int32')
        self.theta = np.array([], dtype=fdtype)
        self.zoffset = np.array([], dtype=fdtype)
        self.tflag = np.array([], dtype='int32')
        self.T = np.zeros((0, 3), dtype=fdtype)

    def add(self, eid: int, pid: int, nids: list[int],
            theta_mcid: int|float=0.0, zoffset: float=0.,
            tflag: int=0, T1=None, T2=None, T3=None,
            ifile: int=0, comment: str='') -> int:
        """
        Creates a CTRIAR card

        Parameters
        ----------
        eid : int
            element id
        pid : int
            property id (PSHELL/PCOMP/PCOMPG)
        nids : list[int, int, int]
            node ids
        zoffset : float; default=0.0
            Offset from the surface of grid points to the element reference
            plane.  Requires MID1 and MID2.
        theta_mcid : float; default=0.0
            float : material coordinate system angle (theta) is defined
                    relative to the element coordinate system
            int : x-axis from material coordinate system angle defined by
                  mcid is projected onto the element
        tflag : int; default=0
            0 : Ti are actual user specified thicknesses
            1 : Ti are fractions relative to the T value of the PSHELL
        T1 / T2 / T3 : float; default=None
            If it is not supplied, then T1 through T3 will be set equal
            to the value of T on the PSHELL entry.
        comment : str; default=''
            a comment for the card

        """
        self.cards.append((eid, pid, nids,
                           theta_mcid, zoffset,
                           tflag, [T1, T2, T3],
                           ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        if self.debug:
            self.model.log.debug(f'adding card {card}')
        #: Element ID
        #: Element ID
        eid = integer(card, 1, 'eid')
        pid = integer(card, 2, 'pid')

        nids = integers(card, 3, 6, 'n%d')

        fdouble_or_blank = double_or_blank if self.model.is_strict_card_parser else force_double_or_blank
        theta_mcid = integer_double_or_blank(card, 6, 'theta_mcid', default=0.0)
        zoffset = fdouble_or_blank(card, 7, 'zoffset', default=0.0)
        blank(card, 8, 'blank')
        blank(card, 9, 'blank')

        tflag = integer_or_blank(card, 10, 'tflag', default=0)
        T1 = fdouble_or_blank(card, 11, 'T1')
        T2 = fdouble_or_blank(card, 12, 'T2')
        T3 = fdouble_or_blank(card, 13, 'T3')
        assert len(card) <= 14, f'len(CTRIAR card) = {len(card):d}\ncard={card}'

        card = (eid, pid, nids,
                theta_mcid, zoffset,
                tflag, [T1, T2, T3],
                ifile, comment)
        self.cards.append(card)
        self.n += 1
        return self.n - 1

    @Element.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        element_id = np.zeros(ncards, dtype=idtype)
        property_id = np.zeros(ncards, dtype=idtype)
        nodes = np.zeros((ncards, 3), dtype=idtype)
        tflag = np.zeros(ncards, dtype='int8')
        mcid = np.full(ncards, -1, dtype='int32')
        theta = np.full(ncards, np.nan, dtype=fdtype)
        zoffset = np.full(ncards, np.nan, dtype=fdtype)
        T = np.zeros((ncards, 3), dtype=fdtype)
        for icard, card in enumerate(self.cards):
            (eid, pid, nids,
             theta_mcid, zoffseti,
             tflagi, Ti,
             ifilei, comment) = card

            ifile[icard] = ifilei
            element_id[icard] = eid
            property_id[icard] = pid
            nodes[icard, :] = nids
            zoffset[icard] = zoffseti
            tflag[icard] = tflagi
            if isinstance(theta_mcid, float):
                theta[icard] = theta_mcid
            else:
                mcid[icard] = theta_mcid
            T[icard, :] = Ti
        self._save(element_id, property_id, nodes,
                   zoffset=zoffset, theta=theta, mcid=mcid,
                   tflag=tflag, T=T, ifile=ifile)
        self.sort()
        self.cards = []

    def _save(self, element_id, property_id, nodes,
              zoffset, theta, mcid,
              tflag, T, ifile=None, comment=None):
        assert element_id.min() >= 0, element_id
        assert property_id.min() >= 0, property_id
        assert nodes.min() >= 0, nodes
        ncards = len(element_id)
        ncards_existing = len(self.element_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if ncards_existing > 0:
            ifile = np.hstack([self.ifile, ifile])
            element_id = np.hstack([self.element_id, element_id])
            property_id = np.hstack([self.property_id, property_id])
            nodes = np.vstack([self.nodes, nodes])
            mcid = np.hstack([self.mcid, mcid])
            theta = np.hstack([self.theta, theta])
            tflag = np.hstack([self.tflag, tflag])
            T = np.vstack([self.T, T])
            zoffset = np.hstack([self.zoffset, zoffset])
        save_ifile_comment(self, ifile, comment)
        self.element_id = element_id
        self.property_id = property_id
        self.nodes = nodes
        self.tflag = tflag
        self.mcid = mcid
        self.theta = theta
        self.zoffset = zoffset
        self.T = T
        self.n = len(element_id)

    def __apply_slice__(self, element: CTRIAR, i: np.ndarray) -> None:  # ignore[override]
        element.ifile = self.ifile[i]
        element.element_id = self.element_id[i]
        element.property_id = self.property_id[i]
        element.nodes = self.nodes[i, :]
        element.tflag = self.tflag[i]
        element.mcid = self.mcid[i]
        element.theta = self.theta[i]
        element.zoffset = self.zoffset[i]
        element.T = self.T[i, :]
        element.n = len(self.element_id)

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        used_dict['property_id'].append(self.property_id)
        used_dict['node_id'].append(self.nodes.ravel())
        used_dict['coord_id'].append(self.mcid[self.mcid >= 0])

    def convert(self, xyz_scale: float=1.0,
                **kwargs):
        self.zoffset *= xyz_scale

        # T is a thickness if tflag == 0 (unless T=nan)
        itflag = (self.tflag == 0)
        self.T[itflag] *= xyz_scale

    def write_h5(self, h5file, element_group,
                 write_ifile: bool=False, write_comments: bool=False):
        neid, nnode = self.nodes.shape
        nnode_midside = self.base_nodes.shape[1]
        if neid == 0:
            return
        from tables import Int64Col, Float64Col
        from pyNastran.bdfv.bdf_interface.h5_pytables.utils import (
            add_optional_h5_columns, fill_optional_h5_columns)
        h5_dict = {
            'EID': Int64Col(pos=0),  # Signed 64-bit integer
            'PID': Int64Col(pos=1),  # Signed 64-bit integer
            'G': Int64Col(shape=(nnode,), pos=2),  # double (double-precision)
            'THETA': Float64Col(pos=3),
            'ZOFFS': Float64Col(pos=4),
            'TFLAG': Int64Col(pos=5),
            'T': Float64Col(shape=(nnode_midside,), pos=6),
            'MCID': Int64Col(pos=7),
            'DOMAIN_ID': Int64Col(pos=8),
        }
        ifile_arr, comments_bytes = add_optional_h5_columns(
            h5_dict, self, self.element_id,
            write_ifile=write_ifile, write_comments=write_comments,
        )
        table = h5file.create_table(element_group, self.type, h5_dict)
        T = self.T.copy()
        inan = np.isnan(T)
        T[inan] = -1.0
        arr = np.empty(neid, dtype=table.dtype)
        arr["EID"] = self.element_id
        arr["PID"] = self.property_id
        arr["G"] = self.nodes
        arr["THETA"] = self.theta
        arr["ZOFFS"] = self.zoffset
        arr["TFLAG"] = self.tflag
        arr["T"] = T
        arr["MCID"] = self.mcid
        arr["DOMAIN_ID"] = np.ones(neid, dtype='int64')
        fill_optional_h5_columns(arr, ifile_arr, comments_bytes)
        table.append(arr)

    def write_file_8(self, bdf_file: TextIOLike,
                   write_card_header: bool=False) -> None:
        self.write_file(bdf_file, size=8, is_double=False,
                        write_card_header=write_card_header)

    def write_file_16(self, bdf_file: TextIOLike,
                      is_double=False, write_card_header: bool=False) -> None:
        self.write_file(bdf_file, size=16, is_double=is_double,
                        write_card_header=write_card_header)

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        assert self.nodes.shape[1] == 3, self.nodes.shape
        print_card, size = get_print_card_size(size, self.max_id)
        n = len(self.element_id)
        if n == 0:
            return

        no_zoffset = bool(np.all(np.isnan(self.zoffset) | (self.zoffset == 0.0)))
        no_theta_mcid = bool(
            np.all(self.mcid == -1) and
            np.all(np.isnan(self.theta) | (self.theta == 0.0))
        )
        remove_tflag = bool(
            np.all(self.tflag == 0) and
            np.all(np.isnan(self.T))
        )

        if remove_tflag:
            chunk = 65_536
            if size == 8:
                width = 49 if (no_zoffset and no_theta_mcid) else (57 if no_zoffset else 65)
                line_buf = np.full((min(n, chunk), width), 32, dtype=np.uint8)
                line_buf[:, 0:6] = np.frombuffer(b'CTRIAR', dtype=np.uint8)
                line_buf[:, width - 1] = 10
                for i0 in range(0, n, chunk):
                    i1 = min(i0 + chunk, n)
                    m = i1 - i0
                    lb = line_buf[:m]
                    lb[:, 8:16] = array_int_8_ascii(self.element_id[i0:i1])
                    lb[:, 16:24] = array_int_8_ascii(self.property_id[i0:i1])
                    lb[:, 24:48] = array_int_8_ascii(self.nodes[i0:i1].ravel()).reshape(m, 24)
                    if not no_theta_mcid:
                        lb[:, 48:56] = _combine_theta_mcid_8_ascii(self.mcid[i0:i1], self.theta[i0:i1])
                    if not no_zoffset:
                        lb[:, 56:64] = _float_nan_8_ascii(self.zoffset[i0:i1], default=0.0)
                    bdf_file.write(lb.tobytes().decode('ascii'))
                return
            else:
                # Line 1: 'CTRIAR* '(8) + eid(16) + pid(16) + n1(16) + n2(16) + '\n'(1) = 73
                # Line 2: '*       '(8) + n3(16) [+ theta_mcid(16)] [+ zoffset(16)] + '\n'(1)
                width = 98 if (no_zoffset and no_theta_mcid) else (114 if no_zoffset else 130)
                line_buf = np.full((min(n, chunk), width), 32, dtype=np.uint8)
                line_buf[:, 0:7] = np.frombuffer(b'CTRIAR*', dtype=np.uint8)
                line_buf[:, 72] = 10
                line_buf[:, 73] = 42
                line_buf[:, width - 1] = 10
                for i0 in range(0, n, chunk):
                    i1 = min(i0 + chunk, n)
                    m = i1 - i0
                    lb = line_buf[:m]
                    lb[:, 8:24] = array_int_16_ascii(self.element_id[i0:i1])
                    lb[:, 24:40] = array_int_16_ascii(self.property_id[i0:i1])
                    lb[:, 40:56] = array_int_16_ascii(self.nodes[i0:i1, 0])
                    lb[:, 56:72] = array_int_16_ascii(self.nodes[i0:i1, 1])
                    lb[:, 81:97] = array_int_16_ascii(self.nodes[i0:i1, 2])
                    if not no_theta_mcid:
                        lb[:, 97:113] = _combine_theta_mcid_16_ascii(
                            self.mcid[i0:i1], self.theta[i0:i1], is_double=is_double)
                    if not no_zoffset:
                        lb[:, 113:129] = _float_nan_16_ascii(
                            self.zoffset[i0:i1], default=0.0, is_double=is_double)
                    bdf_file.write(lb.tobytes().decode('ascii'))
                return

        element_ids = array_str(self.element_id, size=size)
        property_ids = array_str(self.property_id, size=size)
        nodes = array_str(self.nodes, size=size)

        theta_mcids = combine_int_float_array(
            self.mcid, self.theta,
            int_default=-1, float_default=0.0,
            size=size)
        zoffsets = array_default_float(self.zoffset, default=0., size=size, is_double=False)
        for eid, pid, nodes, theta_mcid, zoffset, tflag, T in zip_longest(
                element_ids, property_ids, nodes, theta_mcids,
                zoffsets, self.tflag, self.T):
            if np.all(np.isnan(T)):
                T1 = T2 = T3 = None
            else:
                T1, T2, T3 = T
            #if np.isnan(theta):
                #theta_mcid = '%8d' % mcid
            #else:
                #theta_mcid = print_field_8(theta)

            #+--------+-------+-------+----+----+----+------------+---------+
            #|   1    |   2   |   3   |  4 |  5 |  6 |     7      |    8    |
            #+========+=======+=======+=====+===+====+============+=========+
            #| CTRIAR |  EID  |  PID  | N1 | N2 | N3 | THETA/MCID | ZOFFSET |
            #|        |       | TFLAG | T1 | T2 | T3 |            |         |
            #+--------+-------+-------+----+----+----+------------+---------+
            list_fields = ['CTRIAR', eid, pid] + nodes.tolist() + [
                theta_mcid, zoffset, None, None, tflag, T1, T2, T3]
            bdf_file.write(print_card(list_fields))
        return

    def area(self):
        return tri_area(self.model.grid, self.nodes)

    def centroid(self) -> np.ndarray:
        """centroid ignores density and zoffset"""
        centroid = tri_centroid(self.model.grid, self.nodes)
        return centroid

    def center_of_mass(self) -> np.ndarray:
        """center_of_mass considers density and zoffset"""
        return shell_center_of_mass(self)

    def normal(self) -> np.ndarray:
        normal = self.area_centroid_normal()[2]
        return normal

    def area_centroid_normal(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        area, centroid, normal = tri_area_centroid_normal(self.model.grid, self.nodes)
        return area, centroid, normal

    def consistent_mass_matrix(self) -> np.ndarray:
        """Consistent mass matrix (translational DOFs only).

        Returns (nelements, 9, 9).
        """
        xyz = self.model.grid.xyz_cid0()
        nid = self.model.grid.node_id
        inode = np.searchsorted(nid, self.nodes)
        all_xyz = xyz[inode]
        mpa = self.mass_per_area()
        return consistent_mass_ctria3(all_xyz, mpa)

    @property
    def base_nodes(self) -> np.ndarray:
        return self.nodes

    @property
    def midside_nodes(self):
        return None

    def flip_normal(self, i=None):
        """
        1-2-3
        3-1-2
        """
        if i is None:
            i = slice(len(self.element_id))
        self.nodes[i, :] = self.nodes[i, [2, 0, 1]]

    def quality(self):
        return tri_quality_nodes(self.model.grid, self.nodes)

    def jacobian_ratio(self) -> np.ndarray:
        """min(det J) / max(|det J|) at the corner nodes; 1.0 is ideal"""
        return tria_jacobian_ratio(self.model.grid, self.nodes)


class CQUAD4(ShellElement):
    """
    +--------+-------+-------+----+----+----+----+------------+---------+
    |   1    |   2   |   3   |  4 |  5 |  6 | 7  |     8      |    9    |
    +========+=======+=======+=====+===+====+====+============+=========+
    | CQUAD4 |  EID  |  PID  | N1 | N2 | N3 | N4 | THETA/MCID | ZOFFSET |
    +--------+-------+-------+----+----+----+----+------------+---------+
    |        |       | TFLAG | T1 | T2 | T3 | T4 |            |         |
    +--------+-------+-------+----+----+----+----+------------+---------+

    """
    @Element.clear_check
    def clear(self):
        fdtype = self.model.fdtype
        self.element_id = np.array([], dtype='int32')
        self.property_id = np.array([], dtype='int32')
        self.nodes = np.zeros((0, 4), dtype='int32')
        self.mcid = np.array([], dtype='int32')
        self.theta = np.array([], dtype=fdtype)
        self.zoffset = np.array([], dtype=fdtype)
        self.tflag = np.array([], dtype='int32')
        self.T = np.zeros((0, 4), dtype=fdtype)

    def add(self, eid: int, pid: int, nids: list[int],
            theta_mcid: int|float=0.0, zoffset: float=np.nan,
            tflag: int=0, T1=None, T2=None, T3=None, T4=None,
            ifile:  int=0, comment: str='') -> int:
        self.cards.append((eid, pid, nids,
            theta_mcid, zoffset,
            tflag, T1, T2, T3, T4,
            ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        if self.debug:
            self.model.log.debug(f'adding card {card}')
        eid = integer(card, 1, 'eid')
        pid = integer_or_blank(card, 2, 'pid', default=eid)
        nids = integers(card, 3, 7, 'n%d')
        if len(card) > 7:
            fdouble_or_blank = double_or_blank if self.model.is_strict_card_parser else force_double_or_blank
            theta_mcid = integer_double_or_blank(card, 7, 'theta_mcid', default=0.0)
            zoffset = fdouble_or_blank(card, 8, 'zoffset', default=np.nan)
            blank(card, 9, 'blank')
            tflag = integer_or_blank(card, 10, 'tflag', default=0)
            T1 = fdouble_or_blank(card, 11, 'T1')
            T2 = fdouble_or_blank(card, 12, 'T2')
            T3 = fdouble_or_blank(card, 13, 'T3')
            T4 = fdouble_or_blank(card, 14, 'T4')
            assert len(card) <= 15, f'len(CQUAD4 card) = {len(card):d}\ncard={card}'
        else:
            theta_mcid = 0.0
            zoffset = 0.0
            tflag = 0
            T1 = None
            T2 = None
            T3 = None
            T4 = None

        self.cards.append((eid, pid, nids,
            theta_mcid, zoffset,
            tflag, T1, T2, T3, T4,
            ifile, comment))
        self.n += 1
        return self.n - 1

    @Element.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype=idtype)
        element_id = np.zeros(ncards, dtype=idtype)
        property_id = np.zeros(ncards, dtype=idtype)
        nodes = np.zeros((ncards, 4), dtype=idtype)
        tflag = np.zeros(ncards, dtype='int8')
        mcid = np.full(ncards, -1, dtype='int32')
        theta = np.full(ncards, np.nan, dtype=fdtype)
        zoffset = np.full(ncards, np.nan, dtype=fdtype)
        T = np.zeros((ncards, 4), dtype=fdtype)

        for icard, card in enumerate(self.cards):
            (eid, pid, nids,
             theta_mcid, zoffseti,
             tflagi, T1, T2, T3, T4,
             ifilei, comment) = card
            ifile[icard] = ifilei
            element_id[icard] = eid
            property_id[icard] = pid
            nodes[icard, :] = nids
            #assert zoffseti is not None, zoffseti
            zoffset[icard] = zoffseti
            tflag[icard] = tflagi
            if isinstance(theta_mcid, float):
                theta[icard] = theta_mcid
            else:
                mcid[icard] = theta_mcid
            # setting None as a float -> nan
            T[icard, :] = [T1, T2, T3, T4]

        self._save(element_id, property_id, nodes,
                   zoffset=zoffset, theta=theta, mcid=mcid,
                   tflag=tflag, T=T, ifile=ifile)
        self.sort()
        self.cards = []

    def _save(self, element_id: np.ndarray, property_id: np.ndarray, nodes: np.ndarray,
              zoffset=None, theta=None, mcid=None,
              tflag=None, T=None, ifile=None) -> None:
        if self.model.is_nx and len(element_id) > 0:
            is_missing = np.any(nodes == 0, axis=1)
            if np.any(is_missing):
                bad_eids = element_id[is_missing]
                bad_nnodes = np.count_nonzero(nodes[is_missing] > 0, axis=1)
                raise RuntimeError(
                    f'NX Nastran does not support missing nodes on {self.type} '
                    f'(must be 4 nodes); '
                    f'eids={bad_eids[:10].tolist()}, nnodes={bad_nnodes[:10].tolist()}'
                )
        _save_quad(self, element_id, property_id, nodes,
                   zoffset=zoffset, theta=theta, mcid=mcid,
                   tflag=tflag, T=T, ifile=ifile)

    def __apply_slice__(self, element: CQUAD4, i: np.ndarray) -> None:  # ignore[override]
        element.ifile = self.ifile[i]
        element.element_id = self.element_id[i]
        element.property_id = self.property_id[i]
        element.nodes = self.nodes[i, :]
        element.tflag = self.tflag[i]
        element.mcid = self.mcid[i]
        element.theta = self.theta[i]
        element.zoffset = self.zoffset[i]
        element.T = self.T[i, :]
        element.n = len(i)
        self.check_types()

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        used_dict['property_id'].append(self.property_id)
        used_dict['node_id'].append(self.nodes.ravel())
        used_dict['coord_id'].append(self.mcid[self.mcid >= 0])

    def Ke(self):
        """
        https://www.youtube.com/watch?v=f1JUfXf2b8A&list=PLLSzlda_AXa1HUjKvPiM9i98Vl6goijab&ab_channel=Dr.ClaytonPettit"""
        raise NotImplementedError()
    def strain(Self):
        """
              {  e11}
        {e} = {  e22} = [B]{v1, u1, ..., u4, v4}^T
              {2*e12}
        {e} = [B]{u}

        https://www.youtube.com/watch?v=rl8QPPNrWSY&list=PLLSzlda_AXa1HUjKvPiM9i98Vl6goijab&index=3&ab_channel=Dr.ClaytonPettit
               {  e11}   {du/dx1}
               {  e22}   {dv/dx2}
        {e6} = {  e33} = {dw/dx3}           = [B]{u}
               {2*e12}   {du/dx2 + dv/dx1}
               {2*e13}   {du/dx3 + dw/dx1}
               {2*e23}   {dv/dx3 + dw/dx2}
                    [1/k2  nu/k2     0]

        Solids
        ------
        [C6] = k1 * [1-nu   nu     nu     0   0   0]
                    [nu     1-nu   nu     0   0   0]
                    [nu     nu     1-nu   0   0   0]
                    [0      0      0     k2   0   0]
                    [0      0      0      0  k2   0]
                    [0      0      0      0   0  k2]
        k1 = E / ((1-2*nu)*(1+nu))
        k2 = (1-2*nu) / 2

        Tri
        ---
        Ni = [1-X1-X2, X1, X2]
        Ntri = [N1,  0, N2,  0, N3,  0]
               [ 0, N1,  0, N2,  0, N3]
        Fbody = integral([N]^T rho*b, dx)
        Ftraction = inegral([N]^T t)
        b = {b1, b2}^T
        t = {t1, t2}^T
               [-1,  0, 1, 0, 0, 0]
        Btri = [ 0, -1, 0, 0, 0, 1]  = constant
               [-1, -1, 0, 1, 1, 0]

        """
        raise NotImplementedError()
    def stress(Self):
        """
        https://www.youtube.com/watch?v=rl8QPPNrWSY&list=PLLSzlda_AXa1HUjKvPiM9i98Vl6goijab&index=3&ab_channel=Dr.ClaytonPettit

        {u} = [N]{ue}

        {o} = [C][B]{u}
              {o11}      {  e11}
        {o} = {o22} = [C]{  e22}
              {t12}      {2*e12}

        Plane Strain (o33=0)
        --------------------
                   [1/k2  nu/k2     0]
        [C] = k1 * [nu/k2 1/k2      0]
                   [0     0       1/2]
        k1 = E / (1 + nu)
        k2 = 1 - nu

        Plane Strain (e33=0)
        --------------------
                   [1-nu  nu               0]
        [C] = k3 * [nu    1-nu             0]
                   [0     0       (1-2*nu)/2]
        k3 = E / ((1+nu)*(1-nu))

        TODO: rewrite E33 to use G
        """
        raise NotImplementedError()

    def split_to_ctria3(self) -> np.ndarray:
        """TODO: support quadratic faces"""
        base_nodes = self.base_nodes
        n1 = base_nodes[:, 0]
        n2 = base_nodes[:, 1]
        n3 = base_nodes[:, 2]
        n4 = base_nodes[:, 3]
        # get faces
        tri1 = np.column_stack([n1, n2, n3])
        tri2 = np.column_stack([n1, n3, n4])
        tris = np.vstack([tri1, tri2])
        return tris

    def convert(self, xyz_scale: float=1.0,
                **kwargs):
        self.zoffset *= xyz_scale

        # T is a thickness if tflag == 0 (unless T=nan)
        itflag = (self.tflag == 0)
        self.T[itflag] *= xyz_scale

    def check_types(self):
        super().check_types()
        assert self.T.dtype.name in NUMPY_FLOATS, self.T.dtype.name

    def write_h5(self, h5file, element_group,
                 write_ifile: bool=False, write_comments: bool=False):
        neid, nnode = self.nodes.shape
        nnode_midside = self.base_nodes.shape[1]
        if neid == 0:
            return
        from tables import Int64Col, Float64Col
        from pyNastran.bdfv.bdf_interface.h5_pytables.utils import (
            add_optional_h5_columns, fill_optional_h5_columns)
        h5_dict = {
            'EID': Int64Col(pos=0),  # Signed 64-bit integer
            'PID': Int64Col(pos=1),  # Signed 64-bit integer
            'G': Int64Col(shape=(nnode,), pos=2),  # double (double-precision)
            'THETA': Float64Col(pos=3),
            'ZOFFS': Float64Col(pos=4),
            'TFLAG': Int64Col(pos=5),
            'T': Float64Col(shape=(nnode_midside,), pos=6),
            'MCID': Int64Col(pos=7),
            'DOMAIN_ID': Int64Col(pos=8),
        }
        ifile_arr, comments_bytes = add_optional_h5_columns(
            h5_dict, self, self.element_id,
            write_ifile=write_ifile, write_comments=write_comments,
        )
        table = h5file.create_table(element_group, self.type, h5_dict)
        T = self.T.copy()
        inan = np.isnan(T)
        T[inan] = -1.0
        arr = np.empty(neid, dtype=table.dtype)
        arr["EID"] = self.element_id
        arr["PID"] = self.property_id
        arr["G"] = self.nodes
        arr["THETA"] = self.theta
        arr["ZOFFS"] = self.zoffset
        arr["TFLAG"] = self.tflag
        arr["T"] = T
        arr["MCID"] = self.mcid
        arr["DOMAIN_ID"] = np.ones(neid, dtype='int64')
        fill_optional_h5_columns(arr, ifile_arr, comments_bytes)
        table.append(arr)

    def _setup_write(self, size: int=8) -> tuple[np.ndarray, np.ndarray, np.ndarray,
                                                 np.ndarray, np.ndarray, np.ndarray]:
        self.check_types()
        element_id = array_str(self.element_id, size=size)
        property_id = array_str(self.property_id, size=size)
        #nodes_ = array_str(self.nodes, size=size)
        remove_tflag = (
            np.all(self.tflag == 0) and
            np.all(np.isnan(self.T))
        )

        theta_mcids = combine_int_float_array(
            self.mcid, self.theta,
            int_default=-1, float_default=0.0,
            size=size, is_double=False)
        no_zoffset = np.all(np.isnan(self.zoffset))

        no_theta_mcid = np.all(theta_mcids == '')
        #CQUAD4    307517     105  247597  262585  262586  247591      -1     0.0
        return element_id, property_id, remove_tflag, no_zoffset, theta_mcids, no_theta_mcid

    def card_headers(self, size: int=8) -> list[str]:
        theta_mcid = 'th_mcid' if size == 8 else 'theta_mcid'
        headers = ['CQUAD4', 'eid', 'pid', 'node1', 'node2', 'node3', 'node4',
                   theta_mcid, 'zoffset', 'blank', 'tflag', 'T1', 'T2', 'T3', 'T4']
        return headers

    @parse_check
    def write_file_8(self, bdf_file: TextIOLike,
                     write_card_header: bool=False) -> None:
        assert self.max_id < 100_000_000, self.max_id
        if write_card_header:
            bdf_file.write(print_card_8_comment(self.card_headers()))
        self.check_types()
        n = len(self.element_id)
        if n == 0:
            return

        no_zoffset = bool(np.all(np.isnan(self.zoffset)))
        no_theta_mcid = bool(
            np.all(self.mcid == -1) and
            np.all(np.isnan(self.theta) | (self.theta == 0.0))
        )
        remove_tflag = bool(
            np.all(self.tflag == 0) and
            np.all(np.isnan(self.T))
        )

        chunk = 65_536
        cquad4_prefix = np.frombuffer(b'CQUAD4', dtype=np.uint8)

        if remove_tflag:
            width = 57 if (no_zoffset and no_theta_mcid) else (65 if no_zoffset else 73)
            line_buf = np.full((min(n, chunk), width), 32, dtype=np.uint8)
            line_buf[:, 0:6] = cquad4_prefix
            line_buf[:, width - 1] = 10  # '\n'
            for i0 in range(0, n, chunk):
                i1 = min(i0 + chunk, n)
                m = i1 - i0
                lb = line_buf[:m]
                lb[:, 8:16] = array_int_8_ascii(self.element_id[i0:i1])
                lb[:, 16:24] = array_int_8_ascii(self.property_id[i0:i1])
                lb[:, 24:56] = array_int_8_ascii(self.nodes[i0:i1].ravel()).reshape(m, 32)
                if not no_theta_mcid:
                    lb[:, 56:64] = _combine_theta_mcid_8_ascii(self.mcid[i0:i1], self.theta[i0:i1])
                if not no_zoffset:
                    lb[:, 64:72] = _float_nan_8_ascii(self.zoffset[i0:i1])
                bdf_file.write(lb.tobytes().decode('ascii'))
            return

        # Multiline-capable path (some elements have tflag != 0 or non-default T)
        for i0 in range(0, n, chunk):
            i1 = min(i0 + chunk, n)
            m = i1 - i0
            tflag_c = self.tflag[i0:i1]
            T_c = self.T[i0:i1]
            has_line2 = (tflag_c != 0) | np.any(~np.isnan(T_c) & (T_c != 1.0), axis=1)

            line1 = np.full((m, 73), 32, dtype=np.uint8)
            line1[:, 0:6] = cquad4_prefix
            line1[:, 8:16] = array_int_8_ascii(self.element_id[i0:i1])
            line1[:, 16:24] = array_int_8_ascii(self.property_id[i0:i1])
            line1[:, 24:56] = array_int_8_ascii(self.nodes[i0:i1].ravel()).reshape(m, 32)
            if not no_theta_mcid:
                line1[:, 56:64] = _combine_theta_mcid_8_ascii(self.mcid[i0:i1], self.theta[i0:i1])
            if not no_zoffset:
                line1[:, 64:72] = _float_nan_8_ascii(self.zoffset[i0:i1])
            line1[:, 72] = 10

            n_line2 = int(np.count_nonzero(has_line2))
            if n_line2 == 0:
                bdf_file.write(line1.tobytes().decode('ascii'))
            elif n_line2 == m:
                buf2 = np.full((m, 130), 32, dtype=np.uint8)
                buf2[:, :73] = line1
                buf2[:, 89:97] = array_int_8_ascii(tflag_c, default=0)
                buf2[:, 97:129] = _float_nan_8_ascii(T_c, default=1.0).reshape(m, 32)
                buf2[:, 129] = 10
                bdf_file.write(buf2.tobytes().decode('ascii'))
            else:
                line2 = np.full((n_line2, 57), 32, dtype=np.uint8)
                line2[:, 16:24] = array_int_8_ascii(tflag_c[has_line2], default=0)
                line2[:, 24:56] = _float_nan_8_ascii(T_c[has_line2], default=1.0).reshape(n_line2, 32)
                line2[:, 56] = 10

                # Emit contiguous runs of 1-line and 2-line cards
                splits = np.flatnonzero(has_line2[1:] != has_line2[:-1]) + 1
                starts = np.concatenate(([0], splits))
                ends = np.concatenate((splits, [m]))
                parts = []
                l2_pos = 0
                for s, e in zip(starts.tolist(), ends.tolist()):
                    if has_line2[s]:
                        k = e - s
                        pair = np.empty((k, 130), dtype=np.uint8)
                        pair[:, :73] = line1[s:e]
                        pair[:, 73:] = line2[l2_pos:l2_pos + k]
                        parts.append(pair.tobytes())
                        l2_pos += k
                    else:
                        parts.append(line1[s:e].tobytes())
                bdf_file.write(b''.join(parts).decode('ascii'))
        return

    @parse_check
    def write_file_16(self, bdf_file: TextIOLike,
                      is_double: bool=False,
                      write_card_header: bool=False) -> None:
        print_card = print_card_16
        headers = self.card_headers(size=16)
        if write_card_header:
            bdf_file.write(print_card_16_comment(headers))
        (element_id, property_id, remove_tflag,
         no_zoffset, theta_mcids, no_theta_mcid) = self._setup_write(size=16)
        if remove_tflag:
            if no_zoffset and no_theta_mcid:
                # Fast vectorized ASCII buffer path:
                # Line 1: 'CQUAD4* '(8) + eid(16) + pid(16) + n1(16) + n2(16) + '\n'(1) = 73
                # Line 2: '*       '(8) + n3(16) + n4(16) + '\n'(1) = 41  -> total 114 bytes
                n = len(self.element_id)
                if n == 0:
                    return
                chunk = 65_536
                line_buf = np.full((min(n, chunk), 114), 32, dtype=np.uint8)
                line_buf[:, 0:7] = np.frombuffer(b'CQUAD4*', dtype=np.uint8)
                line_buf[:, 72] = 10
                line_buf[:, 73] = 42
                line_buf[:, 113] = 10
                for i0 in range(0, n, chunk):
                    i1 = min(i0 + chunk, n)
                    m = i1 - i0
                    lb = line_buf[:m]
                    lb[:, 8:24] = array_int_16_ascii(self.element_id[i0:i1])
                    lb[:, 24:40] = array_int_16_ascii(self.property_id[i0:i1])
                    lb[:, 40:56] = array_int_16_ascii(self.nodes[i0:i1, 0])
                    lb[:, 56:72] = array_int_16_ascii(self.nodes[i0:i1, 1])
                    lb[:, 81:97] = array_int_16_ascii(self.nodes[i0:i1, 2])
                    lb[:, 97:113] = array_int_16_ascii(self.nodes[i0:i1, 3])
                    bdf_file.write(lb.tobytes().decode('ascii'))
                return
            elif no_zoffset:
                for eid, pid, nodes, theta_mcid in zip(element_id, property_id, self.nodes, theta_mcids):
                    data = ['CQUAD4', eid, pid, nodes[0], nodes[1], nodes[2], nodes[3], theta_mcid]
                    bdf_file.write(print_card(data))
            elif no_theta_mcid:
                for eid, pid, nodes, zoffset in zip(element_id, property_id, self.nodes, self.zoffset):
                    zoffset_str = '' if np.isnan(zoffset) else print_field_16(zoffset)
                    data = ['CQUAD4', eid, pid, nodes[0], nodes[1], nodes[2], nodes[3], '', zoffset]
                    bdf_file.write(print_card(data))
            else:
                for eid, pid, nodes, theta_mcid, zoffset in zip(element_id, property_id, self.nodes, theta_mcids, self.zoffset):
                    zoffset_str = '' if np.isnan(zoffset) else print_field_16(zoffset)
                    data = ['CQUAD4', eid, pid, nodes[0], nodes[1], nodes[2], nodes[3], theta_mcid, zoffset_str]
                    bdf_file.write(print_card(data))
        else:
            for eid, pid, nodes, theta_mcid, zoffset, tflag, T in zip(element_id, property_id, self.nodes, theta_mcids,
                                                                      self.zoffset, self.tflag, self.T):
                #zoffset = '' if np.isnan(zoffset) else zoffset
                T1, T2, T3, T4 = T
                #if np.isnan(theta):
                    #theta_mcid = '%8s' % mcid
                #else:
                    #theta_mcid = print_field_8(theta)

                row2_data = [theta_mcid, zoffset,  # actually part of line 1
                             tflag, T1, T2, T3, T4]
                if row2_data == ['', 0.0, 0, 1.0, 1.0, 1.0, 1.0]:
                    data = [eid, pid] + nodes.tolist()
                    msg = ('CQUAD4* %16s%16s%16d%16d\n'
                           '*       %16d%16d\n' % tuple(data))
                    #return self.comment + msg
                else:
                    zoffset = set_blank_if_default(zoffset, 0.0)
                    tflag = set_blank_if_default(tflag, 0)
                    T1 = set_blank_if_default(T1, 1.0)
                    T2 = set_blank_if_default(T2, 1.0)
                    T3 = set_blank_if_default(T3, 1.0)
                    T4 = set_blank_if_default(T4, 1.0)

                    row2_data = [theta_mcid, zoffset,
                                 tflag, T1, T2, T3, T4]
                    row2 = [print_field_16(field) for field in row2_data]
                    is_stripped = [field.strip() == '' for field in row2]
                    if all(is_stripped[2:]): # tflag, t1234 are blank
                        data = [eid, pid] + nodes.tolist() + row2[:2]
                        msg = ('CQUAD4* %16s%16s%16d%16d\n'
                               '*       %16d%16d%16s%16s\n'
                               % tuple(data))
                    else:
                        data = [eid, pid] + nodes.tolist() + row2
                        msg = ('CQUAD4* %16s%16s%16d%16d\n'
                               '*       %16d%16d%16s%16s\n'
                               '*                     %16s%16s%16s\n'
                               '*       %16s%16s\n'
                               % tuple(data)).rstrip('*\n ') + '\n'
                    #return self.comment + msg.rstrip('*\n ') + '\n'
                bdf_file.write(msg)
        return

    def area(self) -> np.ndarray:
        area = quad_area(self.model.grid, self.nodes)
        return area

    def centroid(self) -> np.ndarray:
        """centroid ignores density and zoffset"""
        centroid = quad_centroid(self.model.grid, self.nodes)
        return centroid

    def center_of_mass(self) -> np.ndarray:
        """center_of_mass considers density and zoffset"""
        return shell_center_of_mass(self)

    def normal(self) -> np.ndarray:
        normal = self.area_centroid_normal()[2]
        return normal

    def area_centroid_normal(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        area, centroid, normal = quad_area_centroid_normal(self.model.grid, self.nodes)
        return area, centroid, normal

    def edges(self) -> np.ndarray:
        n1 = self.nodes[:, 0]
        n2 = self.nodes[:, 1]
        n3 = self.nodes[:, 2]
        n4 = self.nodes[:, 3]
        e1 = np.column_stack([n1, n2])
        e2 = np.column_stack([n2, n3])
        e3 = np.column_stack([n3, n4])
        e4 = np.column_stack([n4, n1])
        edges = np.vstack([e1, e2, e3, e4])
        edges.sort(axis=1)
        return edges

    def consistent_mass_matrix(self) -> np.ndarray:
        """Consistent mass matrix (translational DOFs only).

        Returns (nelements, 12, 12).
        """
        xyz = self.model.grid.xyz_cid0()
        nid = self.model.grid.node_id
        inode = np.searchsorted(nid, self.nodes)
        all_xyz = xyz[inode]
        mpa = self.mass_per_area()
        return consistent_mass_cquad4(all_xyz, mpa)

    @property
    def base_nodes(self) -> np.ndarray:
        return self.nodes

    @property
    def midside_nodes(self):
        return None

    def flip_normal(self, i=None) -> None:
        r"""
        ::

          1---2       1---4         2---1
          |   |  -->  |   |   -->   |   |
          |   |       |   |         |   |
          4---3       2---3         3---4
          nominal     fast flip     preserves material orientation

        """
        if i is None:
            i = slice(len(self.element_id))
        #self.nodes[i, :] = self.nodes[i, [0, 3, 2, 1]] # fast flip
        self.nodes[i, :] = self.nodes[i, [1, 0, 3, 2]]  # preserve material orientation

    def quality(self):
        return quad_quality_nodes(self.model.grid, self.nodes)

    def jacobian_ratio(self) -> np.ndarray:
        """min(det J) / max(|det J|) at the corner nodes; 1.0 is ideal"""
        return quad_jacobian_ratio(self.model.grid, self.nodes)

def _set_shell(elem, eid: int, pid: int, nids: list[int],
               theta_mcid: int | str, zoffset: float, tflag: int):
    elem.element_id = np.hstack([elem.element_id, eid])
    elem.property_id = np.hstack([elem.property_id, pid])
    elem.nodes = np.vstack([elem.nodes, nids])
    if isinstance(theta_mcid, integer_types):
        mcid = theta_mcid
        theta = np.nan
    else:
        mcid = -1
        theta = theta_mcid

    zoffset = np.nan if zoffset is None else zoffset
    elem.mcid = np.hstack([elem.mcid, mcid])
    elem.theta = np.hstack([elem.theta, theta])
    elem.zoffset = np.hstack([elem.zoffset, zoffset])
    elem.tflag = np.hstack([elem.tflag, tflag])


class CQUADR(ShellElement):
    """
    +--------+-------+-------+----+----+----+----+------------+---------+
    |   1    |   2   |   3   |  4 |  5 |  6 | 7  |     8      |    9    |
    +========+=======+=======+=====+===+====+====+============+=========+
    | CQUADR |  EID  |  PID  | N1 | N2 | N3 | N4 | THETA/MCID | ZOFFSET |
    +--------+-------+-------+----+----+----+----+------------+---------+
    |        |       | TFLAG | T1 | T2 | T3 | T4 |            |         |
    +--------+-------+-------+----+----+----+----+------------+---------+

    """
    @Element.clear_check
    def clear(self):
        fdtype = self.model.fdtype
        self.element_id = np.array([], dtype='int32')
        self.property_id = np.array([], dtype='int32')
        self.nodes = np.zeros((0, 4), dtype='int32')
        self.mcid = np.array([], dtype='int32')
        self.theta = np.array([], dtype=fdtype)
        self.zoffset = np.array([], dtype=fdtype)
        self.tflag = np.array([], dtype='int32')
        self.T = np.zeros((0, 4), dtype=fdtype)

    def add(self, eid: int, pid: int, nids: list[int],
            theta_mcid: int|float=0.0, zoffset: float=0., tflag: int=0,
            T1=None, T2=None, T3=None, T4=None,
            ifile: int=0, comment: str='') -> int:
        """
        Creates a CQUADR card

        Parameters
        ----------
        eid : int
            element id
        pid : int
            property id (PSHELL/PCOMP/PCOMPG)
        nids : list[int, int, int, int]
            node ids
        zoffset : float; default=0.0
            Offset from the surface of grid points to the element reference
            plane.  Requires MID1 and MID2.
        theta_mcid : float; default=0.0
            float : material coordinate system angle (theta) is defined
                    relative to the element coordinate system
            int : x-axis from material coordinate system angle defined by
                  mcid is projected onto the element
        tflag : int; default=0
            0 : Ti are actual user specified thicknesses
            1 : Ti are fractions relative to the T value of the PSHELL
        T1 / T2 / T3 / T4 : float; default=None
            If it is not supplied, then T1 through T4 will be set equal
            to the value of T on the PSHELL entry.
        comment : str; default=''
            a comment for the card

        """
        #_set_shell(self, eid, pid, nids, theta_mcid, zoffset, tflag)
        #self.element_id = np.hstack([self.element_id, eid])
        #self.property_id = np.hstack([self.property_id, pid])
        #self.nodes = np.vstack([self.nodes, nids])
        #if isinstance(theta_mcid, integer_types):
            #mcid = theta_mcid
            #theta = np.nan
        #else:
            #mcid = -1
            #theta = theta_mcid
        #self.mcid = np.hstack([self.mcid, mcid])
        #self.theta = np.hstack([self.theta, theta])
        #self.zoffset = np.hstack([self.zoffset, zoffset])
        #self.tflag = np.hstack([self.tflag, tflag])
        #self.T = np.vstack([self.T, np.array([T1, T2, T3, T4], dtype='float64')])
        self.cards.append((eid, pid, nids, theta_mcid, zoffset, tflag,
                           [T1, T2, T3, T4], ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        eid = integer(card, 1, 'eid')
        pid = integer(card, 2, 'pid')
        nids = integers_or_blank(card, 3, 7, 'n%d')

        fdouble_or_blank = double_or_blank if self.model.is_strict_card_parser else force_double_or_blank
        theta_mcid = integer_double_or_blank(card, 7, 'theta_mcid', default=0.0)
        zoffset = fdouble_or_blank(card, 8, 'zoffset', default=0.0)

        tflag = integer_or_blank(card, 10, 'tflag', default=0)
        T1 = fdouble_or_blank(card, 11, 'T1')
        T2 = fdouble_or_blank(card, 12, 'T2')
        T3 = fdouble_or_blank(card, 13, 'T3')
        T4 = fdouble_or_blank(card, 14, 'T4')
        assert len(card) <= 15, f'len(CQUADR card) = {len(card):d}\ncard={card}'
        self.cards.append((eid, pid, nids, theta_mcid, zoffset, tflag,
                           [T1, T2, T3, T4], ifile, comment))
        self.n += 1
        return self.n - 1

    @Element.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        element_id = np.zeros(ncards, dtype=idtype)
        property_id = np.zeros(ncards, dtype=idtype)
        nodes = np.zeros((ncards, 4), dtype=idtype)
        tflag = np.zeros(ncards, dtype='int8')
        mcid = np.full(ncards, -1, dtype='int32')
        theta = np.full(ncards, np.nan, dtype=fdtype)
        zoffset = np.full(ncards, np.nan, dtype=fdtype)
        T = np.zeros((ncards, 4), dtype=fdtype)

        for icard, card in enumerate(self.cards):
            (eid, pid, nids, theta_mcid, zoffseti, tflagi, Ti, ifilei, comment) = card
            ifile[icard] = ifilei
            element_id[icard] = eid
            property_id[icard] = pid
            nodes[icard, :] = nids
            zoffset[icard] = zoffseti
            tflag[icard] = tflagi
            if isinstance(theta_mcid, float):
                theta[icard] = theta_mcid
            else:
                mcid[icard] = theta_mcid
            T[icard, :] = Ti
        self._save(element_id, property_id, nodes,
                   zoffset=zoffset, theta=theta, mcid=mcid,
                   tflag=tflag, T=T, ifile=ifile)
        self.sort()
        self.cards = []

    def _save(self, element_id: np.ndarray, property_id: np.ndarray, nodes: np.ndarray,
              zoffset=None, theta=None, mcid=None,
              tflag=None, T=None, ifile=None) -> None:
        if self.model.is_nx and len(element_id) > 0:
            is_missing = np.any(nodes == 0, axis=1)
            if np.any(is_missing):
                bad_eids = element_id[is_missing]
                bad_nnodes = np.count_nonzero(nodes[is_missing] > 0, axis=1)
                raise RuntimeError(
                    f'NX Nastran does not support missing nodes on {self.type} '
                    f'(must be 4 nodes); '
                    f'eids={bad_eids[:10].tolist()}, nnodes={bad_nnodes[:10].tolist()}'
                )
        _save_quad(self, element_id, property_id, nodes,
                   zoffset=zoffset, theta=theta, mcid=mcid,
                   tflag=tflag, T=T, ifile=ifile)

    def __apply_slice__(self, element: CQUADR, i: np.ndarray) -> None:  # ignore[override]
        element.ifile = self.ifile[i]
        element.element_id = self.element_id[i]
        element.property_id = self.property_id[i]
        element.nodes = self.nodes[i, :]
        element.tflag = self.tflag[i]
        element.mcid = self.mcid[i]
        element.theta = self.theta[i]
        element.zoffset = self.zoffset[i]
        element.T = self.T[i, :]
        element.n = len(i)

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        used_dict['property_id'].append(self.property_id)
        used_dict['node_id'].append(self.nodes.ravel())
        used_dict['coord_id'].append(self.mcid[self.mcid >= 0])

    def convert(self, xyz_scale: float=1.0,
                **kwargs):
        self.zoffset *= xyz_scale

        # T is a thickness if tflag == 0 (unless T=nan)
        itflag = (self.tflag == 0)
        self.T[itflag] *= xyz_scale

    @property
    def max_id(self) -> int:
        return max(self.element_id.max(), self.property_id.max(),
                   self.nodes.max(), self.mcid.max())

    def write_h5(self, h5file, element_group,
                 write_ifile: bool=False, write_comments: bool=False):
        neid, nnode = self.nodes.shape
        nnode_midside = self.base_nodes.shape[1]
        if neid == 0:
            return
        from tables import Int64Col, Float64Col
        from pyNastran.bdfv.bdf_interface.h5_pytables.utils import (
            add_optional_h5_columns, fill_optional_h5_columns)
        h5_dict = {
            'EID': Int64Col(pos=0),  # Signed 64-bit integer
            'PID': Int64Col(pos=1),  # Signed 64-bit integer
            'G': Int64Col(shape=(nnode,), pos=2),  # double (double-precision)
            'THETA': Float64Col(pos=3),
            'ZOFFS': Float64Col(pos=4),
            'TFLAG': Int64Col(pos=5),
            'T': Float64Col(shape=(nnode_midside,), pos=6),
            'MCID': Int64Col(pos=7),
            'DOMAIN_ID': Int64Col(pos=8),
        }
        ifile_arr, comments_bytes = add_optional_h5_columns(
            h5_dict, self, self.element_id,
            write_ifile=write_ifile, write_comments=write_comments,
        )
        table = h5file.create_table(element_group, self.type, h5_dict)
        T = self.T.copy()
        inan = np.isnan(T)
        T[inan] = -1.0
        arr = np.empty(neid, dtype=table.dtype)
        arr["EID"] = self.element_id
        arr["PID"] = self.property_id
        arr["G"] = self.nodes
        arr["THETA"] = self.theta
        arr["ZOFFS"] = self.zoffset
        arr["TFLAG"] = self.tflag
        arr["T"] = T
        arr["MCID"] = self.mcid
        arr["DOMAIN_ID"] = np.ones(neid, dtype='int64')
        fill_optional_h5_columns(arr, ifile_arr, comments_bytes)
        table.append(arr)

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        n = len(self.element_id)
        if n == 0:
            return

        no_zoffset = bool(np.all(np.isnan(self.zoffset) | (self.zoffset == 0.0)))
        no_theta_mcid = bool(
            np.all(self.mcid == -1) and
            np.all(np.isnan(self.theta) | (self.theta == 0.0))
        )
        remove_tflag = bool(
            np.all(self.tflag == 0) and
            np.all(np.isnan(self.T))
        )

        if remove_tflag:
            chunk = 65_536
            if size == 8:
                width = 57 if (no_zoffset and no_theta_mcid) else (65 if no_zoffset else 73)
                line_buf = np.full((min(n, chunk), width), 32, dtype=np.uint8)
                line_buf[:, 0:6] = np.frombuffer(b'CQUADR', dtype=np.uint8)
                line_buf[:, width - 1] = 10
                for i0 in range(0, n, chunk):
                    i1 = min(i0 + chunk, n)
                    m = i1 - i0
                    lb = line_buf[:m]
                    lb[:, 8:16] = array_int_8_ascii(self.element_id[i0:i1])
                    lb[:, 16:24] = array_int_8_ascii(self.property_id[i0:i1])
                    lb[:, 24:56] = array_int_8_ascii(self.nodes[i0:i1].ravel()).reshape(m, 32)
                    if not no_theta_mcid:
                        lb[:, 56:64] = _combine_theta_mcid_8_ascii(self.mcid[i0:i1], self.theta[i0:i1])
                    if not no_zoffset:
                        lb[:, 64:72] = _float_nan_8_ascii(self.zoffset[i0:i1], default=0.0)
                    bdf_file.write(lb.tobytes().decode('ascii'))
                return
            else:
                # Line 1: 'CQUADR* '(8) + eid(16) + pid(16) + n1(16) + n2(16) + '\n'(1) = 73
                # Line 2: '*       '(8) + n3(16) + n4(16) [+ theta_mcid(16)] [+ zoffset(16)] + '\n'(1)
                width = 114 if (no_zoffset and no_theta_mcid) else (130 if no_zoffset else 146)
                line_buf = np.full((min(n, chunk), width), 32, dtype=np.uint8)
                line_buf[:, 0:7] = np.frombuffer(b'CQUADR*', dtype=np.uint8)
                line_buf[:, 72] = 10
                line_buf[:, 73] = 42
                line_buf[:, width - 1] = 10
                for i0 in range(0, n, chunk):
                    i1 = min(i0 + chunk, n)
                    m = i1 - i0
                    lb = line_buf[:m]
                    lb[:, 8:24] = array_int_16_ascii(self.element_id[i0:i1])
                    lb[:, 24:40] = array_int_16_ascii(self.property_id[i0:i1])
                    lb[:, 40:56] = array_int_16_ascii(self.nodes[i0:i1, 0])
                    lb[:, 56:72] = array_int_16_ascii(self.nodes[i0:i1, 1])
                    lb[:, 81:97] = array_int_16_ascii(self.nodes[i0:i1, 2])
                    lb[:, 97:113] = array_int_16_ascii(self.nodes[i0:i1, 3])
                    if not no_theta_mcid:
                        lb[:, 113:129] = _combine_theta_mcid_16_ascii(
                            self.mcid[i0:i1], self.theta[i0:i1], is_double=is_double)
                    if not no_zoffset:
                        lb[:, 129:145] = _float_nan_16_ascii(
                            self.zoffset[i0:i1], default=0.0, is_double=is_double)
                    bdf_file.write(lb.tobytes().decode('ascii'))
                return

        #remove_tflag = (
            #np.all(self.tflag == 0) and
            #np.all(np.isnan(self.T))
        #)
        theta_mcids = combine_int_float_array(
            self.mcid, self.theta,
            int_default=-1, float_default=0.0,
            size=size)
        zoffsets = array_default_float(self.zoffset, default=0., size=size, is_double=False)
        #no_zoffset = np.all(np.isnan(self.zoffset))
        #no_mcid = np.all(mcids == '')
        #CQUAD4    307517     105  247597  262585  262586  247591      -1     0.0
        Ts = array_float_nan(self.T, size=size, is_double=False)
        for eid, pid, nodes, theta_mcid, zoffset, tflag, (T1, T2, T3, T4) in zip_longest(
                self.element_id, self.property_id, self.nodes.tolist(), theta_mcids,
                zoffsets, self.tflag, Ts):
            #zoffset = '' if np.isnan(zoffset) else zoffset
            #if np.isnan(theta):
                #theta_mcid = '%8s' % mcid
            #else:
                #theta_mcid = print_field_8(theta)

            #if np.all(np.isnan(T)):
                #T1 = T2 = T3 = T4 = '' # , None, None, None
            #else:
                #T1, T2, T3, T4 = T
                #T1 = None if np.isnan(T3) else T1
                #T2 = None if np.isnan(T3) else T2
                #T3 = None if np.isnan(T3) else T3
                #T4 = None if np.isnan(T4) else T4

            list_fields = (['CQUADR', eid, pid] + nodes +
                           [theta_mcid, zoffset, None, tflag, T1, T2, T3, T4])
            bdf_file.write(print_card(list_fields))
        return

    def area(self) -> np.ndarray:
        area = quad_area(self.model.grid, self.nodes)
        return area

    def centroid(self) -> np.ndarray:
        """centroid ignores density and zoffset"""
        centroid = quad_centroid(self.model.grid, self.nodes)
        return centroid

    def center_of_mass(self) -> np.ndarray:
        """center_of_mass considers density and zoffset"""
        return shell_center_of_mass(self)

    def normal(self) -> np.ndarray:
        normal = self.area_centroid_normal()[2]
        return normal

    def area_centroid_normal(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        area, centroid, normal = quad_area_centroid_normal(self.model.grid, self.nodes)
        return area, centroid, normal

    def consistent_mass_matrix(self) -> np.ndarray:
        """Consistent mass matrix (translational DOFs only).

        Returns (nelements, 12, 12).
        """
        xyz = self.model.grid.xyz_cid0()
        nid = self.model.grid.node_id
        inode = np.searchsorted(nid, self.nodes)
        all_xyz = xyz[inode]
        mpa = self.mass_per_area()
        return consistent_mass_cquad4(all_xyz, mpa)

    @property
    def base_nodes(self) -> np.ndarray:
        return self.nodes

    @property
    def midside_nodes(self):
        return None

    def flip_normal(self, i=None):
        """
        1-2-3-4
        2-1-4-3
        """
        if i is None:
            i = slice(len(self.element_id))
        self.nodes[i, :] = self.nodes[i, [1, 0, 3, 2]]

    def quality(self):
        return quad_quality_nodes(self.model.grid, self.nodes)

    def jacobian_ratio(self) -> np.ndarray:
        """min(det J) / max(|det J|) at the corner nodes; 1.0 is ideal"""
        return quad_jacobian_ratio(self.model.grid, self.nodes)


class CTRIA6(ShellElement):
    """
    +--------+------------+---------+----+----+----+----+----+-----+
    |   1    |      2     |    3    |  4 |  5 |  6 | 7  | 8  |  9  |
    +========+============+=========+=====+===+====+====+====+=====+
    | CTRIA6 |    EID     |   PID   | N1 | N2 | N3 | N4 | N5 | N6  |
    +--------+------------+---------+----+----+----+----+----+-----+
    |        | THETA/MCID | ZOFFSET | T1 | T2 | T3 |    |    |     |
    +--------+------------+---------+----+----+----+----+----+-----+

    """
    @Element.clear_check
    def clear(self):
        fdtype = self.model.fdtype
        self.element_id = np.array([], dtype='int32')
        self.property_id = np.array([], dtype='int32')
        self.nodes = np.zeros((0, 6), dtype='int32')
        self.mcid = np.array([], dtype='int32')
        self.theta = np.array([], dtype=fdtype)
        self.zoffset = np.array([], dtype=fdtype)
        self.tflag = np.array([], dtype='int32')
        self.T = np.zeros((0, 3), dtype=fdtype)

    def add(self, eid: int, pid: int, nids: list[int],
            theta_mcid: float=0., zoffset: float=0.,
            tflag: int=0, T1=None, T2=None, T3=None,
            ifile: int=0, comment: str='') -> int:
        """
        Creates a CTRIA6 card

        Parameters
        ----------
        eid : int
            element id
        pid : int
            property id (PSHELL/PCOMP/PCOMPG)
        nids : list[int, int, int, int/None, int/None, int/None]
            node ids
        zoffset : float; default=0.0
            Offset from the surface of grid points to the element reference
            plane.  Requires MID1 and MID2.
        theta_mcid : float; default=0.0
            float : material coordinate system angle (theta) is defined
                    relative to the element coordinate system
            int : x-axis from material coordinate system angle defined by
                  mcid is projected onto the element
        tflag : int; default=0
            0 : Ti are actual user specified thicknesses
            1 : Ti are fractions relative to the T value of the PSHELL
        T1 / T2 / T3 : float; default=None
            If it is not supplied, then T1 through T3 will be set equal
            to the value of T on the PSHELL entry.
        comment : str; default=''
            a comment for the card

        """
        #self.element_id = np.hstack([self.element_id, eid])
        #self.property_id = np.hstack([self.property_id, pid])
        #self.nodes = np.vstack([self.nodes, nids])
        #if isinstance(theta_mcid, integer_types):
            #mcid = theta_mcid
            #theta = np.nan
        #else:
            #mcid = -1
            #theta = theta_mcid
        #self.mcid = np.hstack([self.mcid, mcid])
        #self.theta = np.hstack([self.theta, theta])
        #self.zoffset = np.hstack([self.zoffset, zoffset])
        #self.tflag = np.hstack([self.tflag, tflag])
        #self.T = np.vstack([self.T, [T1, T2, T3]])
        card = (eid, pid, nids, theta_mcid, zoffset,
                tflag, T1, T2, T3, ifile, comment)
        self.cards.append(card)
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """
        Adds a CTRIA6 card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        #: Element ID
        eid = integer(card, 1, 'eid')
        #: Property ID
        pid = integer(card, 2, 'pid')

        nids = (
            integers(card, 3, 6, 'n%d') +
            integers_or_blank(card, 6, 9, 'n%d', default=0, istart_name=4)
        )
        if len(card) > 9:
            fdouble_or_blank = double_or_blank if self.model.is_strict_card_parser else force_double_or_blank
            theta_mcid = integer_double_or_blank(card, 9, 'theta_mcid', default=0.0)
            zoffset = fdouble_or_blank(card, 10, 'zoffset', default=0.0)

            T1 = fdouble_or_blank(card, 11, 'T1')
            T2 = fdouble_or_blank(card, 12, 'T2')
            T3 = fdouble_or_blank(card, 13, 'T3')
            tflag = integer_or_blank(card, 14, 'tflag', default=0)
            assert len(card) <= 15, f'len(CTRIA6 card) = {len(card):d}\ncard={card}'
        else:
            theta_mcid = 0.0
            zoffset = 0.0
            T1 = None
            T2 = None
            T3 = None
            tflag = 0
        #return CTRIA6(eid, pid, nids, theta_mcid, zoffset,
                      #tflag, T1, T2, T3, comment=comment)
        card = (eid, pid, nids, theta_mcid, zoffset,
                tflag, T1, T2, T3, ifile, comment)
        self.cards.append(card)
        self.n += 1
        return self.n - 1

    @Element.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        element_id = np.zeros(ncards, dtype=idtype)
        property_id = np.zeros(ncards, dtype=idtype)
        nodes = np.zeros((ncards, 6), dtype=idtype)
        tflag = np.zeros(ncards, dtype='int8')
        mcid = np.full(ncards, -1, dtype='int32')
        theta = np.full(ncards, np.nan, dtype=fdtype)
        zoffset = np.full(ncards, np.nan, dtype=fdtype)
        T = np.zeros((ncards, 3), dtype=fdtype)

        for icard, card in enumerate(self.cards):
            (eid, pid, nids, theta_mcid, zoffseti,
             tflagi, T1, T2, T3, ifilei, comment) = card
            ifile[icard] = ifilei
            element_id[icard] = eid
            property_id[icard] = pid
            nodes[icard, :] = nids
            zoffset[icard] = zoffseti
            tflag[icard] = tflagi
            if isinstance(theta_mcid, float):
                theta[icard] = theta_mcid
            else:
                mcid[icard] = theta_mcid
            T[icard, :] = [T1, T2, T3]
        self.sort()
        self.cards = []

        self._save(element_id, property_id, nodes,
                   zoffset=zoffset, theta=theta, mcid=mcid,
                   tflag=tflag, T=T, ifile=ifile)
        self.sort()
        self.cards = []

    def _save(self, element_id, property_id, nodes,
              zoffset=None, theta=None, mcid=None,
              tflag=None, T=None,
              ifile=None, comment=None):
        fdtype = self.model.fdtype
        assert element_id.min() >= 0, element_id
        assert property_id.min() >= 0, property_id
        assert nodes.min() >= 0, nodes
        ncards = len(element_id)
        check_partial_midside_nodes(
            self.type, element_id, nodes, 3,
            self.model.log, is_version_dependent=True)

        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if zoffset is None:
            zoffset = np.full(ncards, np.nan, dtype=fdtype)
        if theta is None:
            theta = np.full(ncards, 0., dtype=fdtype)
        if mcid is None:
            mcid = np.full(ncards, -1, dtype='int32')
        if tflag is None:
            tflag = np.zeros(ncards, dtype='int32')
        if T is None:
            T = np.full((ncards, 4), np.nan, dtype=fdtype)

        if len(self.element_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            element_id = np.hstack([self.element_id, element_id])
            property_id = np.hstack([self.property_id, property_id])
            nodes = np.vstack([self.nodes, nodes])
            zoffset = np.hstack([self.zoffset, zoffset])
            theta = np.hstack([self.theta, theta])
            mcid = np.hstack([self.mcid, mcid])
            tflag = np.hstack([self.tflag, tflag])
            T = np.vstack([self.T, T])

        save_ifile_comment(self, ifile, comment)
        self.element_id = element_id
        self.property_id = property_id
        self.nodes = nodes
        assert zoffset is not None
        self.zoffset = zoffset
        self.theta = theta
        self.mcid = mcid
        self.tflag = tflag
        self.T = T
        self.n = len(element_id)

    def __apply_slice__(self, element: CTRIA6, i: np.ndarray) -> None:  # ignore[override]
        #assert element.type == 'CTRIA6'
        element.ifile = self.ifile[i]
        element.element_id = self.element_id[i]
        element.property_id = self.property_id[i]
        element.nodes = self.nodes[i, :]
        element.tflag = self.tflag[i]
        element.mcid = self.mcid[i]
        element.theta = self.theta[i]
        element.zoffset = self.zoffset[i]
        element.T = self.T[i, :]
        element.n = len(i)

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        used_dict['property_id'].append(self.property_id)
        used_dict['node_id'].append(self.nodes.ravel())
        used_dict['coord_id'].append(self.mcid[self.mcid >= 0])

    def convert(self, xyz_scale: float=1.0, **kwargs):
        self.zoffset *= xyz_scale

        # T is a thickness if tflag == 0 (unless T=nan)
        itflag = (self.tflag == 0)
        self.T[itflag] *= xyz_scale

    def write_h5(self, h5file, element_group,
                 write_ifile: bool=False, write_comments: bool=False):
        neid, nnode = self.nodes.shape
        nnode_midside = self.base_nodes.shape[1]
        if neid == 0:
            return
        from tables import Int64Col, Float64Col
        from pyNastran.bdfv.bdf_interface.h5_pytables.utils import (
            add_optional_h5_columns, fill_optional_h5_columns)
        h5_dict = {
            'EID': Int64Col(pos=0),  # Signed 64-bit integer
            'PID': Int64Col(pos=1),  # Signed 64-bit integer
            'G': Int64Col(shape=(nnode,), pos=2),  # double (double-precision)
            'THETA': Float64Col(pos=3),
            'ZOFFS': Float64Col(pos=4),
            'TFLAG': Int64Col(pos=5),
            'T': Float64Col(shape=(nnode_midside,), pos=6),
            'MCID': Int64Col(pos=7),
            'DOMAIN_ID': Int64Col(pos=8),
        }
        ifile_arr, comments_bytes = add_optional_h5_columns(
            h5_dict, self, self.element_id,
            write_ifile=write_ifile, write_comments=write_comments,
        )
        table = h5file.create_table(element_group, self.type, h5_dict)
        T = self.T.copy()
        inan = np.isnan(T)
        T[inan] = -1.0
        arr = np.empty(neid, dtype=table.dtype)
        arr["EID"] = self.element_id
        arr["PID"] = self.property_id
        arr["G"] = self.nodes
        arr["THETA"] = self.theta
        arr["ZOFFS"] = self.zoffset
        arr["TFLAG"] = self.tflag
        arr["T"] = T
        arr["MCID"] = self.mcid
        arr["DOMAIN_ID"] = np.ones(neid, dtype='int64')
        fill_optional_h5_columns(arr, ifile_arr, comments_bytes)
        table.append(arr)

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        n = len(self.element_id)
        if n == 0:
            return

        no_zoffset = bool(np.all(np.isnan(self.zoffset) | (self.zoffset == 0.0)))
        no_theta_mcid = bool(
            np.all(self.mcid == -1) and
            np.all(np.isnan(self.theta) | (self.theta == 0.0))
        )
        no_t = bool(
            np.all(self.tflag == 0) and
            np.all(np.isnan(self.T) | (self.T == 1.0))
        )

        if no_t:
            chunk = 65_536
            if size == 8:
                if no_theta_mcid and no_zoffset:
                    line_buf = np.full((min(n, chunk), 73), 32, dtype=np.uint8)
                    line_buf[:, 0:6] = np.frombuffer(b'CTRIA6', dtype=np.uint8)
                    line_buf[:, 72] = 10
                    for i0 in range(0, n, chunk):
                        i1 = min(i0 + chunk, n)
                        m = i1 - i0
                        lb = line_buf[:m]
                        lb[:, 8:16] = array_int_8_ascii(self.element_id[i0:i1])
                        lb[:, 16:24] = array_int_8_ascii(self.property_id[i0:i1])
                        lb[:, 24:72] = array_int_8_ascii(
                            self.nodes[i0:i1].ravel(), default=0).reshape(m, 48)
                        bdf_file.write(lb.tobytes().decode('ascii'))
                    return
                else:
                    # Line 1: 73 bytes; Line 2: '        '(8) + theta_mcid(8) [+ zoffset(8)] + '\n'(1)
                    width = 90 if no_zoffset else 98
                    line_buf = np.full((min(n, chunk), width), 32, dtype=np.uint8)
                    line_buf[:, 0:6] = np.frombuffer(b'CTRIA6', dtype=np.uint8)
                    line_buf[:, 72] = 10
                    line_buf[:, width - 1] = 10
                    for i0 in range(0, n, chunk):
                        i1 = min(i0 + chunk, n)
                        m = i1 - i0
                        lb = line_buf[:m]
                        lb[:, 8:16] = array_int_8_ascii(self.element_id[i0:i1])
                        lb[:, 16:24] = array_int_8_ascii(self.property_id[i0:i1])
                        lb[:, 24:72] = array_int_8_ascii(
                            self.nodes[i0:i1].ravel(), default=0).reshape(m, 48)
                        if not no_theta_mcid:
                            lb[:, 81:89] = _combine_theta_mcid_8_ascii(
                                self.mcid[i0:i1], self.theta[i0:i1])
                        if not no_zoffset:
                            lb[:, 89:97] = _float_nan_8_ascii(
                                self.zoffset[i0:i1], default=0.0)
                        bdf_file.write(lb.tobytes().decode('ascii'))
                    return
            else:
                if no_theta_mcid and no_zoffset:
                    # Line 1: 'CTRIA6* '(8) + eid(16) + pid(16) + n1(16) + n2(16) + '\n'(1) = 73
                    # Line 2: '*       '(8) + n3(16) + n4(16) + n5(16) + n6(16) + '\n'(1) = 73
                    line_buf = np.full((min(n, chunk), 146), 32, dtype=np.uint8)
                    line_buf[:, 0:7] = np.frombuffer(b'CTRIA6*', dtype=np.uint8)
                    line_buf[:, 72] = 10
                    line_buf[:, 73] = 42
                    line_buf[:, 145] = 10
                    for i0 in range(0, n, chunk):
                        i1 = min(i0 + chunk, n)
                        m = i1 - i0
                        lb = line_buf[:m]
                        lb[:, 8:24] = array_int_16_ascii(self.element_id[i0:i1])
                        lb[:, 24:40] = array_int_16_ascii(self.property_id[i0:i1])
                        lb[:, 40:72] = array_int_16_ascii(
                            self.nodes[i0:i1, 0:2].ravel(), default=0).reshape(m, 32)
                        lb[:, 81:145] = array_int_16_ascii(
                            self.nodes[i0:i1, 2:6].ravel(), default=0).reshape(m, 64)
                        bdf_file.write(lb.tobytes().decode('ascii'))
                    return
                else:
                    # Line 1 (73) + Line 2 (73) + Line 3 (25 or 41) + Line 4 ('*\n', 2)
                    line3_w = 25 if no_zoffset else 41
                    width = 146 + line3_w + 2
                    line_buf = np.full((min(n, chunk), width), 32, dtype=np.uint8)
                    line_buf[:, 0:7] = np.frombuffer(b'CTRIA6*', dtype=np.uint8)
                    line_buf[:, 72] = 10
                    line_buf[:, 73] = 42
                    line_buf[:, 145] = 10
                    line_buf[:, 146] = 42
                    line_buf[:, 146 + line3_w - 1] = 10
                    line_buf[:, width - 2] = 42
                    line_buf[:, width - 1] = 10
                    for i0 in range(0, n, chunk):
                        i1 = min(i0 + chunk, n)
                        m = i1 - i0
                        lb = line_buf[:m]
                        lb[:, 8:24] = array_int_16_ascii(self.element_id[i0:i1])
                        lb[:, 24:40] = array_int_16_ascii(self.property_id[i0:i1])
                        lb[:, 40:72] = array_int_16_ascii(
                            self.nodes[i0:i1, 0:2].ravel(), default=0).reshape(m, 32)
                        lb[:, 81:145] = array_int_16_ascii(
                            self.nodes[i0:i1, 2:6].ravel(), default=0).reshape(m, 64)
                        if not no_theta_mcid:
                            lb[:, 154:170] = _combine_theta_mcid_16_ascii(
                                self.mcid[i0:i1], self.theta[i0:i1], is_double=is_double)
                        if not no_zoffset:
                            lb[:, 170:186] = _float_nan_16_ascii(
                                self.zoffset[i0:i1], default=0.0, is_double=is_double)
                        bdf_file.write(lb.tobytes().decode('ascii'))
                    return

        #remove_tflag = (
            #np.all(self.tflag == 0) and
            #np.all(np.isnan(self.T))
        #)
        element_ids = array_str(self.element_id, size=size)
        property_ids = array_str(self.property_id, size=size)
        nodes_ = array_default_int(self.nodes, default=0, size=size).tolist()
        #mcids = array_default_int(self.mcid, default=-1, size=size)
        #no_zoffset = np.all(np.isnan(self.zoffset))
        #no_mcid = np.all(mcids == '')
        theta_mcids = combine_int_float_array(
            self.mcid, self.theta,
            int_default=-1, float_default=0.0,
            size=size)
        zoffsets = array_float_nan(self.zoffset, size=size, is_double=False)
        Ts = array_default_float_nan(self.T, default=1.0, size=size, is_double=False)
        for eid, pid, nodes, theta_mcid, zoffset, tflag, (T1, T2, T3) in zip_longest(
            element_ids, property_ids, nodes_, theta_mcids,
            zoffsets, self.tflag, Ts):
            #zoffset = '' if np.isnan(zoffset) else zoffset
            #T1, T2, T3 = T
            #if np.isnan(theta):
                #theta_mcid = '%8s' % mcid
            #else:
                #theta_mcid = print_field_8(theta)

            #zoffset = set_blank_if_default(zoffset, 0.0)
            tflag = set_blank_if_default(tflag, 0)
            #T1 = set_blank_if_default(T1, 1.0)
            #T2 = set_blank_if_default(T2, 1.0)
            #T3 = set_blank_if_default(T3, 1.0)
            #nodes2 = [None if node == 0 else node for node in nodes]
            list_fields = (['CTRIA6', eid, pid] + nodes +
                       [theta_mcid, zoffset, T1, T2, T3, tflag])
            bdf_file.write(print_card(list_fields))
        return

    def area(self):
        return tri_area(self.model.grid, self.base_nodes)

    def centroid(self) -> np.ndarray:
        """centroid ignores density and center of mass"""
        centroid = tri_centroid(self.model.grid, self.base_nodes)
        return centroid

    def center_of_mass(self) -> np.ndarray:
        """center_of_mass considers density and zoffset"""
        return shell_center_of_mass(self)

    def normal(self) -> np.ndarray:
        normal = self.area_centroid_normal()[2]
        return normal

    def area_centroid_normal(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        area, centroid, normal = tri_area_centroid_normal(self.model.grid, self.base_nodes)
        return area, centroid, normal

    def consistent_mass_matrix(self) -> np.ndarray:
        """Consistent mass matrix (translational DOFs only).

        Returns (nelements, 18, 18).
        """
        xyz = self.model.grid.xyz_cid0()
        nid = self.model.grid.node_id
        inode = np.searchsorted(nid, self.nodes)
        all_xyz = xyz[inode]
        mpa = self.mass_per_area()
        return consistent_mass_ctria6(all_xyz, mpa)

    @property
    def base_nodes(self):
        return self.nodes[:, :3]

    @property
    def midside_nodes(self):
        return self.nodes[:, 3:]

    def flip_normal(self, i=None):
        r"""
        Flips normal of element.

        ::

               1                1
               **               **
              *  *             *  *
             4    6   -->     6    4
            *      *         *      *
           2----5---3       3----5---2

        """
        if i is None:
            i = slice(len(self.element_id))
        self.nodes[i, :] = self.nodes[i, [0, 2, 1, 5, 4, 3]]

    def quality(self):
        return tri_quality_nodes(self.model.grid, self.base_nodes)

    def jacobian_ratio(self) -> np.ndarray:
        """min(det J) / max(|det J|) at the corner nodes; 1.0 is ideal"""
        return tria_jacobian_ratio(self.model.grid, self.nodes)


class CQUAD8(ShellElement):
    """
    +--------+-------+-----+----+----+----+----+------------+-------+
    |    1   |   2   |  3  |  4 |  5 |  6 |  7 |      8     |   9   |
    +========+=======+=====+====+====+====+====+============+=======+
    | CQUAD8 |  EID  | PID | G1 | G2 | G3 | G4 |     G5     |  G6   |
    +--------+-------+-----+----+----+----+----+------------+-------+
    |        |   G7  | G8  | T1 | T2 | T3 | T4 | THETA/MCID | ZOFFS |
    +--------+-------+-----+----+----+----+----+------------+-------+
    |        | TFLAG |     |    |    |    |    |            |       |
    +--------+-------+-----+----+----+----+----+------------+-------+

    """
    @Element.clear_check
    def clear(self):
        fdtype = self.model.fdtype
        self.element_id = np.array([], dtype='int32')
        self.property_id = np.array([], dtype='int32')
        self.nodes = np.zeros((0, 8), dtype='int32')
        self.mcid = np.array([], dtype='int32')
        self.theta = np.array([], dtype=fdtype)
        self.zoffset = np.array([], dtype=fdtype)
        self.tflag = np.array([], dtype='int32')
        self.T = np.zeros((0, 4), dtype=fdtype)

    def add(self, eid: int, pid: int, nids: list[int],
            theta_mcid: int|float=0.0, zoffset: float=0.,
            tflag: int=0, T1=None, T2=None, T3=None, T4=None,
            ifile: int=0, comment: str='') -> int:
        """
        Creates a CQUAD8 card

        Parameters
        ----------
        eid : int
            element id
        pid : int
            property id (PSHELL/PCOMP/PCOMPG)
        nids : list[int, int, int, int, int/None, int/None, int/None, int/None]
            node ids
        zoffset : float; default=0.0
            Offset from the surface of grid points to the element reference
            plane.  Requires MID1 and MID2.
        theta_mcid : float; default=0.0
            float : material coordinate system angle (theta) is defined
                    relative to the element coordinate system
            int : x-axis from material coordinate system angle defined by
                  mcid is projected onto the element
        tflag : int; default=0
            0 : Ti are actual user specified thicknesses
            1 : Ti are fractions relative to the T value of the PSHELL
        T1 / T2 / T3 / T4 : float; default=None
            If it is not supplied, then T1 through T4 will be set equal
            to the value of T on the PSHELL entry.
        comment : str; default=''
            a comment for the card

        """
        #self.element_id = np.hstack([self.element_id, eid])
        #self.property_id = np.hstack([self.property_id, pid])
        #self.nodes = np.vstack([self.nodes, nids])
        #if isinstance(theta_mcid, integer_types):
            #mcid = theta_mcid
            #theta = np.nan
        #else:
            #mcid = -1
            #theta = theta_mcid
        #self.mcid = np.hstack([self.mcid, mcid])
        #self.theta = np.hstack([self.theta, theta])
        #self.zoffset = np.hstack([self.zoffset, zoffset])
        #self.tflag = np.hstack([self.tflag, tflag])
        #self.T = np.vstack([self.T, np.array([T1, T2, T3, T4], dtype='float64')])
        card = (eid, pid, nids, theta_mcid, zoffset,
                tflag, T1, T2, T3, T4, ifile, comment)
        self.cards.append(card)
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """
        Adds a CQUAD8 card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        eid = integer(card, 1, 'eid')
        pid = integer(card, 2, 'pid')
        nids = (
            integers(card, 3, 7, 'n%d') +
            integers_or_blank(card, 7, 11, 'n%d', default=0, istart_name=5)
        )
        if len(card) > 11:
            fdouble_or_blank = double_or_blank if self.model.is_strict_card_parser else force_double_or_blank
            T1 = fdouble_or_blank(card, 11, 'T1')
            T2 = fdouble_or_blank(card, 12, 'T2')
            T3 = fdouble_or_blank(card, 13, 'T3')
            T4 = fdouble_or_blank(card, 14, 'T4')
            theta_mcid = integer_double_or_blank(card, 15, 'theta_mcid', default=0.0)
            zoffset = fdouble_or_blank(card, 16, 'zoffset', default=0.0)
            tflag = integer_or_blank(card, 17, 'tflag', default=0)
            assert len(card) <= 18, f'len(CQUAD8 card) = {len(card):d}\ncard={card}'
        else:
            theta_mcid = 0.0
            zoffset = 0.0
            T1 = None
            T2 = None
            T3 = None
            T4 = None
            tflag = 0
        #return CQUAD8(eid, pid, nids, theta_mcid=theta_mcid, zoffset=zoffset,
                      #tflag=tflag, T1=T1, T2=T2, T3=T3, T4=T4,
                      #comment=comment)
        card = (eid, pid, nids, theta_mcid, zoffset,
                tflag, T1, T2, T3, T4, ifile, comment)
        self.cards.append(card)
        self.n += 1
        return self.n - 1

    @Element.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        element_id = np.zeros(ncards, dtype=idtype)
        property_id = np.zeros(ncards, dtype=idtype)
        nodes = np.zeros((ncards, 8), dtype=idtype)
        tflag = np.zeros(ncards, dtype='int8')
        mcid = np.full(ncards, -1, dtype='int32')
        theta = np.full(ncards, np.nan, dtype=fdtype)
        zoffset = np.full(ncards, np.nan, dtype=fdtype)
        T = np.zeros((ncards, 4), dtype=fdtype)

        for icard, card in enumerate(self.cards):
            (eid, pid, nids, theta_mcid, zoffseti,
             tflagi, T1, T2, T3, T4, ifilei, comment) = card
            #card, comment = card_comment

            #eid = integer(card, 1, 'eid')
            #pid = integer(card, 2, 'pid')
            #nids = [integer(card, 3, 'n1'),
                    #integer(card, 4, 'n2'),
                    #integer(card, 5, 'n3'),
                    #integer(card, 6, 'n4'),
                    #integer_or_blank(card, 7, 'n5', default=0),
                    #integer_or_blank(card, 8, 'n6', default=0),
                    #integer_or_blank(card, 9, 'n7', default=0),
                    #integer_or_blank(card, 10, 'n8', default=0),]
            #if len(card) > 11:
                #T1 = double_or_blank(card, 11, 'T1')
                #T2 = double_or_blank(card, 12, 'T2')
                #T3 = double_or_blank(card, 13, 'T3')
                #T4 = double_or_blank(card, 14, 'T4')
                #theta_mcid = integer_double_or_blank(card, 15, 'theta_mcid', default=0.0)
                #zoffseti = double_or_blank(card, 16, 'zoffset', default=0.0)
                #tflagi = integer_or_blank(card, 17, 'tflag', default=0)
                #assert len(card) <= 18, f'len(CQUAD8 card) = {len(card):d}\ncard={card}'
            #else:
                #theta_mcid = 0.0
                #zoffseti = 0.0
                #T1 = None
                #T2 = None
                #T3 = None
                #T4 = None
                #tflagi = 0

            ifile[icard] = ifilei
            element_id[icard] = eid
            property_id[icard] = pid
            nodes[icard, :] = nids
            zoffset[icard] = zoffseti
            tflag[icard] = tflagi
            if isinstance(theta_mcid, float):
                theta[icard] = theta_mcid
            else:
                mcid[icard] = theta_mcid
            T[icard, :] = [T1, T2, T3, T4]

        self._save(element_id, property_id, nodes,
                   zoffset=zoffset, theta=theta, mcid=mcid,
                   tflag=tflag, T=T, ifile=ifile)
        self.sort()
        self.cards = []

    def _save(self, element_id, property_id, nodes,
              zoffset=None, theta=None, mcid=None,
              tflag=None, T=None, ifile=None, comment=None):
        fdtype = self.model.fdtype
        assert element_id.min() >= 0, element_id
        assert property_id.min() >= 0, property_id
        assert nodes.min() >= 0, nodes
        ncards = len(element_id)
        check_partial_midside_nodes(
            self.type, element_id, nodes, 4,
            self.model.log, is_version_dependent=True)

        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if zoffset is None:
            zoffset = np.full(ncards, np.nan, dtype=fdtype)
        if theta is None:
            theta = np.full(ncards, 0., dtype=fdtype)
        if mcid is None:
            mcid = np.full(ncards, -1, dtype='int32')
        if tflag is None:
            tflag = np.zeros(ncards, dtype='int32')
        if T is None:
            T = np.full((ncards, 4), np.nan, dtype=fdtype)

        if len(self.element_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            element_id = np.hstack([self.element_id, element_id])
            property_id = np.hstack([self.property_id, property_id])
            nodes = np.vstack([self.nodes, nodes])
            zoffset = np.hstack([self.zoffset, zoffset])
            theta = np.hstack([self.theta, theta])
            mcid = np.hstack([self.mcid, mcid])
            tflag = np.hstack([self.tflag, tflag])
            T = np.vstack([self.T, T])

        save_ifile_comment(self, ifile, comment)
        self.element_id = element_id
        self.property_id = property_id
        self.nodes = nodes
        assert zoffset is not None
        self.zoffset = zoffset
        self.theta = theta
        self.mcid = mcid
        self.tflag = tflag
        self.T = T
        self.n = len(element_id)

    def __apply_slice__(self, element: CQUAD8, i: np.ndarray) -> None:  # ignore[override]
        element.ifile = self.ifile[i]
        element.element_id = self.element_id[i]
        element.property_id = self.property_id[i]
        element.nodes = self.nodes[i, :]
        element.tflag = self.tflag[i]
        element.mcid = self.mcid[i]
        element.theta = self.theta[i]
        element.zoffset = self.zoffset[i]
        element.T = self.T[i, :]
        element.n = len(i)

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        used_dict['property_id'].append(self.property_id)
        used_dict['node_id'].append(self.nodes.ravel())
        used_dict['coord_id'].append(self.mcid[self.mcid >= 0])

    def convert(self, xyz_scale: float=1.0, **kwargs):
        self.zoffset *= xyz_scale

        # T is a thickness if tflag == 0 (unless T=nan)
        itflag = (self.tflag == 0)
        self.T[itflag] *= xyz_scale

    def card_headers(self, size: int=8) -> list[str]:
        theta_mcid = 'th_mcid' if size == 8 else 'theta_mcid'
        headers = ['CQUAD8', 'eid', 'pid', 'node1', 'node2', 'node3', 'node4', 'node5', 'node6',
                   'node7', 'node8', 'T1', 'T2', 'T3', 'T4', theta_mcid, 'zoffset',
                   'tflag', ]
        return headers

    @property
    def max_id(self) -> int:
        return max(self.element_id.max(), self.property_id.max(),
                   self.nodes.max(), self.mcid.max())

    def write_h5(self, h5file, element_group,
                 write_ifile: bool=False, write_comments: bool=False):
        neid, nnode = self.nodes.shape
        nnode_midside = self.base_nodes.shape[1]
        if neid == 0:
            return
        from tables import Int64Col, Float64Col
        from pyNastran.bdfv.bdf_interface.h5_pytables.utils import (
            add_optional_h5_columns, fill_optional_h5_columns)
        h5_dict = {
            'EID': Int64Col(pos=0),  # Signed 64-bit integer
            'PID': Int64Col(pos=1),  # Signed 64-bit integer
            'G': Int64Col(shape=(nnode,), pos=2),  # double (double-precision)
            'THETA': Float64Col(pos=3),
            'ZOFFS': Float64Col(pos=4),
            'TFLAG': Int64Col(pos=5),
            'T': Float64Col(shape=(nnode_midside,), pos=6),
            'MCID': Int64Col(pos=7),
            'DOMAIN_ID': Int64Col(pos=8),
        }
        ifile_arr, comments_bytes = add_optional_h5_columns(
            h5_dict, self, self.element_id,
            write_ifile=write_ifile, write_comments=write_comments,
        )
        table = h5file.create_table(element_group, self.type, h5_dict)
        T = self.T.copy()
        inan = np.isnan(T)
        T[inan] = -1.0
        arr = np.empty(neid, dtype=table.dtype)
        arr["EID"] = self.element_id
        arr["PID"] = self.property_id
        arr["G"] = self.nodes
        arr["THETA"] = self.theta
        arr["ZOFFS"] = self.zoffset
        arr["TFLAG"] = self.tflag
        arr["T"] = T
        arr["MCID"] = self.mcid
        arr["DOMAIN_ID"] = np.ones(neid, dtype='int64')
        fill_optional_h5_columns(arr, ifile_arr, comments_bytes)
        table.append(arr)

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        n = len(self.element_id)
        if n == 0:
            return

        no_zoffset = bool(np.all(np.isnan(self.zoffset) | (self.zoffset == 0.0)))
        no_theta_mcid = bool(
            np.all(self.mcid == -1) and
            np.all(np.isnan(self.theta) | (self.theta == 0.0))
        )
        no_t = bool(
            np.all(self.tflag == 0) and
            np.all(np.isnan(self.T) | (self.T == 0.0))
        )

        if no_t:
            chunk = 65_536
            has_n78 = bool(np.any(self.nodes[:, 6:8] != 0))
            if size == 8:
                if no_theta_mcid and no_zoffset:
                    width = 98 if has_n78 else 73
                    line_buf = np.full((min(n, chunk), width), 32, dtype=np.uint8)
                    line_buf[:, 0:6] = np.frombuffer(b'CQUAD8', dtype=np.uint8)
                    line_buf[:, 72] = 10
                    if has_n78:
                        line_buf[:, 97] = 10
                    for i0 in range(0, n, chunk):
                        i1 = min(i0 + chunk, n)
                        m = i1 - i0
                        lb = line_buf[:m]
                        lb[:, 8:16] = array_int_8_ascii(self.element_id[i0:i1])
                        lb[:, 16:24] = array_int_8_ascii(self.property_id[i0:i1])
                        lb[:, 24:72] = array_int_8_ascii(
                            self.nodes[i0:i1, 0:6].ravel(), default=0).reshape(m, 48)
                        if has_n78:
                            lb[:, 81:97] = array_int_8_ascii(
                                self.nodes[i0:i1, 6:8].ravel(), default=0).reshape(m, 16)
                        bdf_file.write(lb.tobytes().decode('ascii'))
                    return
                else:
                    # Line 1: 73 bytes
                    # Line 2: '        '(8) + n7(8) + n8(8) + T1..T4(32 blank) + theta_mcid(8) [+ zoffset(8)] + '\n'(1)
                    width = 138 if no_zoffset else 146
                    line_buf = np.full((min(n, chunk), width), 32, dtype=np.uint8)
                    line_buf[:, 0:6] = np.frombuffer(b'CQUAD8', dtype=np.uint8)
                    line_buf[:, 72] = 10
                    line_buf[:, width - 1] = 10
                    for i0 in range(0, n, chunk):
                        i1 = min(i0 + chunk, n)
                        m = i1 - i0
                        lb = line_buf[:m]
                        lb[:, 8:16] = array_int_8_ascii(self.element_id[i0:i1])
                        lb[:, 16:24] = array_int_8_ascii(self.property_id[i0:i1])
                        lb[:, 24:72] = array_int_8_ascii(
                            self.nodes[i0:i1, 0:6].ravel(), default=0).reshape(m, 48)
                        if has_n78:
                            lb[:, 81:97] = array_int_8_ascii(
                                self.nodes[i0:i1, 6:8].ravel(), default=0).reshape(m, 16)
                        if not no_theta_mcid:
                            lb[:, 129:137] = _combine_theta_mcid_8_ascii(
                                self.mcid[i0:i1], self.theta[i0:i1])
                        if not no_zoffset:
                            lb[:, 137:145] = _float_nan_8_ascii(
                                self.zoffset[i0:i1], default=0.0)
                        bdf_file.write(lb.tobytes().decode('ascii'))
                    return
            else:
                if no_theta_mcid and no_zoffset:
                    if has_n78:
                        # Line 1 (73) + Line 2 (73) + Line 3 (41) + Line 4 ('*\n', 2) = 189
                        line_buf = np.full((min(n, chunk), 189), 32, dtype=np.uint8)
                        line_buf[:, 0:7] = np.frombuffer(b'CQUAD8*', dtype=np.uint8)
                        line_buf[:, 72] = 10
                        line_buf[:, 73] = 42
                        line_buf[:, 145] = 10
                        line_buf[:, 146] = 42
                        line_buf[:, 186] = 10
                        line_buf[:, 187] = 42
                        line_buf[:, 188] = 10
                    else:
                        # Line 1 (73) + Line 2 (73) = 146
                        line_buf = np.full((min(n, chunk), 146), 32, dtype=np.uint8)
                        line_buf[:, 0:7] = np.frombuffer(b'CQUAD8*', dtype=np.uint8)
                        line_buf[:, 72] = 10
                        line_buf[:, 73] = 42
                        line_buf[:, 145] = 10
                    for i0 in range(0, n, chunk):
                        i1 = min(i0 + chunk, n)
                        m = i1 - i0
                        lb = line_buf[:m]
                        lb[:, 8:24] = array_int_16_ascii(self.element_id[i0:i1])
                        lb[:, 24:40] = array_int_16_ascii(self.property_id[i0:i1])
                        lb[:, 40:72] = array_int_16_ascii(
                            self.nodes[i0:i1, 0:2].ravel(), default=0).reshape(m, 32)
                        lb[:, 81:145] = array_int_16_ascii(
                            self.nodes[i0:i1, 2:6].ravel(), default=0).reshape(m, 64)
                        if has_n78:
                            lb[:, 154:186] = array_int_16_ascii(
                                self.nodes[i0:i1, 6:8].ravel(), default=0).reshape(m, 32)
                        bdf_file.write(lb.tobytes().decode('ascii'))
                    return
                else:
                    # Line 1 (73): eid, pid, n1, n2
                    # Line 2 (73): n3, n4, n5, n6
                    # Line 3 (41 if has_n78 else 2): n7, n8, T1(blank), T2(blank)
                    # Line 4 (57 if no_zoffset else 73): T3(blank), T4(blank), theta_mcid [, zoffset]
                    line3_w = 41 if has_n78 else 2
                    line4_w = 57 if no_zoffset else 73
                    l4_start = 146 + line3_w
                    width = l4_start + line4_w
                    line_buf = np.full((min(n, chunk), width), 32, dtype=np.uint8)
                    line_buf[:, 0:7] = np.frombuffer(b'CQUAD8*', dtype=np.uint8)
                    line_buf[:, 72] = 10
                    line_buf[:, 73] = 42
                    line_buf[:, 145] = 10
                    line_buf[:, 146] = 42
                    line_buf[:, l4_start - 1] = 10
                    line_buf[:, l4_start] = 42
                    line_buf[:, width - 1] = 10
                    for i0 in range(0, n, chunk):
                        i1 = min(i0 + chunk, n)
                        m = i1 - i0
                        lb = line_buf[:m]
                        lb[:, 8:24] = array_int_16_ascii(self.element_id[i0:i1])
                        lb[:, 24:40] = array_int_16_ascii(self.property_id[i0:i1])
                        lb[:, 40:72] = array_int_16_ascii(
                            self.nodes[i0:i1, 0:2].ravel(), default=0).reshape(m, 32)
                        lb[:, 81:145] = array_int_16_ascii(
                            self.nodes[i0:i1, 2:6].ravel(), default=0).reshape(m, 64)
                        if has_n78:
                            lb[:, 154:186] = array_int_16_ascii(
                                self.nodes[i0:i1, 6:8].ravel(), default=0).reshape(m, 32)
                        if not no_theta_mcid:
                            lb[:, l4_start + 40:l4_start + 56] = _combine_theta_mcid_16_ascii(
                                self.mcid[i0:i1], self.theta[i0:i1], is_double=is_double)
                        if not no_zoffset:
                            lb[:, l4_start + 56:l4_start + 72] = _float_nan_16_ascii(
                                self.zoffset[i0:i1], default=0.0, is_double=is_double)
                        bdf_file.write(lb.tobytes().decode('ascii'))
                    return

        #remove_tflag = (
            #np.all(self.tflag == 0) and
            #np.all(np.isnan(self.T))
        #)
        element_id = array_str(self.element_id, size=size)
        property_id = array_str(self.property_id, size=size)
        #mcids = array_default_int(self.mcid, default=-1, size=size)
        tflags = array_default_int(self.tflag, default=0, size=size)
        nodes_ = array_default_int(self.nodes, default=0, size=size).tolist()
        #no_zoffset = np.all(np.isnan(self.zoffset))
        #no_mcid = np.all(mcids == '')
        #CQUAD4    307517     105  247597  262585  262586  247591      -1     0.0
        zoffsets = array_default_float(self.zoffset, default=0., size=size, is_double=False)
        Ts = array_default_float_nan(self.T, default=0., size=size, is_double=False)
        theta_mcids = combine_int_float_array(
            self.mcid, self.theta,
            int_default=-1, float_default=0.0,
            size=size)
        for eid, pid, nodes, theta_mcid, zoffset, tflag, T in zip_longest(
            element_id, property_id, nodes_, theta_mcids,
            zoffsets, tflags, Ts):
            #zoffset = '' if np.isnan(zoffset) else zoffset
            T1, T2, T3, T4 = T
            #if np.isnan(theta):
                #theta_mcid = '%8s' % mcid
            #else:
                #theta_mcid = print_field_8(theta)

            #zoffset = set_blank_if_default(zoffset, 0.0)
            #tflag = set_blank_if_default(tflag, 0)
            #T1 = set_blank_if_default(T1, 1.0)
            #T2 = set_blank_if_default(T2, 1.0)
            #T3 = set_blank_if_default(T3, 1.0)
            #T4 = set_blank_if_default(T4, 1.0)
            #nodes2 = [None if node == 0 else node for node in nodes]
            list_fields = ['CQUAD8', eid, pid] + nodes + [
                T1, T2, T3, T4, theta_mcid, zoffset, tflag]
            bdf_file.write(print_card(list_fields))
        return

    def area(self) -> np.ndarray:
        area = quad_area(self.model.grid, self.base_nodes)
        return area

    def centroid(self) -> np.ndarray:
        """centroid ignores density and zoffset"""
        centroid = quad_centroid(self.model.grid, self.base_nodes)
        return centroid

    def center_of_mass(self) -> np.ndarray:
        """center_of_mass considers density and zoffset"""
        return shell_center_of_mass(self)

    def normal(self) -> np.ndarray:
        normal = self.area_centroid_normal()[2]
        return normal

    def area_centroid_normal(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        area, centroid, normal = quad_area_centroid_normal(self.model.grid, self.base_nodes)
        return area, centroid, normal

    def consistent_mass_matrix(self) -> np.ndarray:
        """Consistent mass matrix (translational DOFs only).

        Returns (nelements, 24, 24).
        """
        xyz = self.model.grid.xyz_cid0()
        nid = self.model.grid.node_id
        inode = np.searchsorted(nid, self.nodes)
        all_xyz = xyz[inode]
        mpa = self.mass_per_area()
        return consistent_mass_cquad8(all_xyz, mpa)

    @property
    def base_nodes(self):
        return self.nodes[:, :4]

    @property
    def midside_nodes(self):
        return self.nodes[:, 4:]

    def flip_normal(self, i=None) -> None:
        r"""
        ::

          1--5--2       1--8--4
          |     |  -->  |     |
          8     6       5     7
          |     |       |     |
          4--7--3       2--6--3

        """
        if i is None:
            i = slice(len(self.element_id))
        self.nodes[i, :] = self.nodes[i, [0, 3, 2, 1, 7, 6, 5, 4]]

    def quality(self):
        return quad_quality_nodes(self.model.grid, self.base_nodes)

    def jacobian_ratio(self) -> np.ndarray:
        """min(det J) / max(|det J|) at the corner nodes; 1.0 is ideal"""
        return quad_jacobian_ratio(self.model.grid, self.nodes)


class CQUAD(ShellElement):
    """
    +-------+-------+-----+----+------------+----+----+----+----+
    |    1  |   2   |  3  |  4 |     5      |  6 |  7 | 8  |  9 |
    +=======+=======+=====+====+============+====+====+====+====+
    | CQUAD |  EID  | PID | G1 |     G2     | G3 | G4 | G5 | G6 |
    +-------+-------+-----+----+------------+----+----+----+----+
    |       |   G7  | G8  | G9 | THETA/MCID |    |    |    |    |
    +-------+-------+-----+----+------------+----+----+----+----+

    theta_mcid is an MSC specific variable

    """
    @Element.clear_check
    def clear(self):
        self.element_id = np.array([], dtype='int32')
        self.property_id = np.array([], dtype='int32')
        self.nodes = np.zeros((0, 9), dtype='int32')
        self.mcid = np.array([], dtype='int32')
        self.theta = np.array([], dtype=self.model.fdtype)

        # fake
        self.tflag = None
        self.T = None

    def add(self, eid: int, pid: int, nids: list[int],
            theta_mcid: int|float=0.,
            ifile: int=0, comment: str='') -> int:
        """
        Creates a CQUAD card

        Parameters
        ----------
        eid : int
            element id
        pid : int
            property id (PSHELL/PCOMP/PCOMPG)
        nids : list[int, int, int, int, int/None, int/None,
                    int/None, int/None, int/None]
            node ids
        theta_mcid : float; default=0.0
            float : material coordinate system angle (theta) is defined
                    relative to the element coordinate system
            int : x-axis from material coordinate system angle defined by
                  mcid is projected onto the element
        comment : str; default=''
            a comment for the card

        """
        self.cards.append((eid, pid, nids, theta_mcid, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """
        Adds a CQUAD card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        if self.debug:
            self.model.log.debug(f'adding card {card}')

        eid = integer(card, 1, 'eid')
        pid = integer(card, 2, 'pid')
        nids = (
            integers(card, 3, 7, 'n%d') +
            integers_or_blank(card, 7, 12, 'n%d', default=0, istart_name=5)
        )
        theta_mcid = integer_double_or_blank(card, 12, 'theta_mcid', default=0.)
        assert len(card) <= 13, f'len(CQUAD card) = {len(card):d}\ncard={card}'
        #return CQUAD(eid, pid, nids, theta_mcid=theta_mcid, comment=comment)

        self.cards.append((eid, pid, nids, theta_mcid, ifile, comment))
        self.n += 1
        return self.n - 1

    @Element.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        element_id = np.zeros(ncards, dtype=idtype)
        property_id = np.zeros(ncards, dtype=idtype)
        nodes = np.zeros((ncards, 9), dtype=idtype)
        mcid = np.full(ncards, -1, dtype='int32')
        theta = np.full(ncards, np.nan, dtype=self.model.fdtype)

        for icard, card in enumerate(self.cards):
            (eid, pid, nids, theta_mcid, ifilei, comment) = card
            ifile[icard] = ifilei
            element_id[icard] = eid
            property_id[icard] = pid
            nodes[icard, :] = nids
            if isinstance(theta_mcid, float):
                theta[icard] = theta_mcid
            else:
                mcid[icard] = theta_mcid
        self._save(element_id, property_id, nodes, theta, mcid, ifile=ifile)
        self.sort()
        self.cards = []

    def _save(self, element_id, property_id, nodes, theta, mcid,
              ifile=None, comment=None):
        if ifile is None:
            ifile = np.zeros(len(element_id), dtype='int32')
        check_partial_midside_nodes(
            self.type, element_id, nodes, 4,
            self.model.log, is_version_dependent=True)
        save_ifile_comment(self, ifile, comment)
        self.element_id = element_id
        self.property_id = property_id
        self.nodes = nodes
        self.mcid = mcid
        self.theta = theta

    def __apply_slice__(self, element: CQUAD, i: np.ndarray) -> None:  # ignore[override]
        element.ifile = self.ifile[i]
        element.element_id = self.element_id[i]
        element.property_id = self.property_id[i]
        element.nodes = self.nodes[i, :]
        element.mcid = self.mcid[i]
        element.theta = self.theta[i]
        element.n = len(i)

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        used_dict['property_id'].append(self.property_id)
        used_dict['node_id'].append(self.nodes.ravel())
        used_dict['coord_id'].append(self.mcid[self.mcid >= 0])

    def write_h5(self, h5file, element_group,
                 write_ifile: bool=False, write_comments: bool=False):
        neid, nnode = self.nodes.shape
        if neid == 0:
            return
        from tables import Int64Col, Float64Col
        from pyNastran.bdfv.bdf_interface.h5_pytables.utils import (
            add_optional_h5_columns, fill_optional_h5_columns)
        h5_dict = {
            'EID': Int64Col(pos=0),  # Signed 64-bit integer
            'PID': Int64Col(pos=1),  # Signed 64-bit integer
            'G': Int64Col(shape=(nnode,), pos=2),  # 9-node quad connectivity
            'THETA': Float64Col(pos=3),
            'MCID': Int64Col(pos=4),
            'DOMAIN_ID': Int64Col(pos=5),
        }
        ifile_arr, comments_bytes = add_optional_h5_columns(
            h5_dict, self, self.element_id,
            write_ifile=write_ifile, write_comments=write_comments,
        )
        table = h5file.create_table(element_group, self.type, h5_dict)
        arr = np.empty(neid, dtype=table.dtype)
        arr["EID"] = self.element_id
        arr["PID"] = self.property_id
        arr["G"] = self.nodes
        arr["THETA"] = self.theta
        arr["MCID"] = self.mcid
        arr["DOMAIN_ID"] = np.ones(neid, dtype='int64')
        fill_optional_h5_columns(arr, ifile_arr, comments_bytes)
        table.append(arr)

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)

        element_ids = array_str(self.element_id, size=size)
        property_ids = array_str(self.property_id, size=size)
        nodes = array_default_int(self.nodes, default=0, size=size)
        #mcids = array_default_int(self.mcid, default=-1, size=size)
        theta_mcids = combine_int_float_array(
            self.mcid, self.theta,
            int_default=-1, float_default=0.0,
            size=size)
        for eid, pid, nodesi, theta_mcid in zip_longest(element_ids, property_ids, nodes,
                                                         theta_mcids):
            #if np.isnan(theta):
                #theta_mcid = '%8s' % mcid
            #else:
                #theta_mcid = print_field_8(theta)

            #nodes2 = ['' if node is None else '%8d' % node for node in nodes[4:]]
            #data = [eid, pid] + nodes[:4].tolist() + nodes2 + [theta_mcid]
            #msg = ('CQUAD   %8s%8i%8i%8i%8i%8i%8s%8s\n'  # 6 nodes
                   #'        %8s%8s%8s%8s\n' % tuple(data))
            data = [eid, pid] + nodesi.tolist() + [theta_mcid]
            msg = ('CQUAD   %8s%8s%8s%8s%8s%8s%8s%8s\n'  # 6 nodes
                   '        %8s%8s%8s%8s\n' % tuple(data))
            bdf_file.write(msg)
        return

    def area(self) -> np.ndarray:
        area = quad_area(self.model.grid, self.base_nodes)
        return area

    def centroid(self) -> np.ndarray:
        """centroid ignores density and zoffset"""
        centroid = quad_centroid(self.model.grid, self.base_nodes)
        return centroid

    def normal(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        normal = quad_area_centroid_normal(self.model.grid, self.base_nodes)[2]
        return normal

    def area_centroid_normal(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        area, centroid, normal = quad_area_centroid_normal(self.model.grid, self.base_nodes)
        return area, centroid, normal

    def center_of_mass(self) -> np.ndarray:
        """center_of_mass considers density (no zoffset for the CQUAD)"""
        return self.centroid()

    @property
    def base_nodes(self):
        return self.nodes[:, :4]

    @property
    def midside_nodes(self):
        return self.nodes[:, 4:]

    def flip_normal(self, i: Optional[np.ndarray]=None) -> None:
        r"""
        ::

          1--5--2       1--8--4
          |     |  -->  |     |
          8  9  6       5  9  7
          |     |       |     |
          4--7--3       2--6--3

        """
        if i is None:
            i = slice(len(self.element_id))
        self.nodes[i, :] = self.nodes[i, [0, 3, 2, 1, 7, 6, 5, 4, 8]]

    def quality(self):
        return quad_quality_nodes(self.model.grid, self.base_nodes)

    def jacobian_ratio(self) -> np.ndarray:
        """min(det J) / max(|det J|) at the corner nodes; 1.0 is ideal"""
        return quad_jacobian_ratio(self.model.grid, self.nodes)


class CAABSF(Element):
    """
    Frequency-Dependent Acoustic Absorber Element

    Defines a frequency-dependent acoustic absorber element in coupled
    fluid-structural analysis.

    +--------+-------+-------+----+----+----+----+
    |   1    |   2   |   3   |  4 |  5 |  6 | 7  |
    +========+=======+=======+====+====+====+====+
    | CAABSF |  EID  |  PID  | N1 | N2 | N3 | N4 |
    +--------+-------+-------+----+----+----+----+
    """
    _skip_equal_check = ['allowed_properties']
    #type = 'CAABSF'
    @Element.clear_check
    def clear(self) -> None:
        self.element_id = np.array([], dtype='int32')
        self.property_id = np.array([], dtype='int32')
        self.nodes = np.zeros((0, 4), dtype='int32')

    def add(self, eid: int, pid: int, nodes: list[int],
            ifile: int=0, comment: str='') -> int:
        self.cards.append((eid, pid, nodes, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """
        Adds a CHACAB card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        eid = integer(card, 1, 'eid')
        pid = integer_or_blank(card, 2, 'pid', default=eid)  # NX QRG: PID defaults to EID
        nids = [
            integer(card, 3, 'nid1'),
            integer_or_blank(card, 4, 'nid2', default=0),
            integer_or_blank(card, 5, 'nid3', default=0),
            integer_or_blank(card, 6, 'nid4', default=0),
        ]
        assert len(card) <= 7, f'len(CAABSF card) = {len(card):d}\ncard={card}'
        self.cards.append((eid, pid, nids, ifile, comment))
        self.n += 1
        return self.n - 1

    @Element.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        element_id = np.zeros(ncards, dtype=idtype)
        property_id = np.zeros(ncards, dtype=idtype)
        nodes = np.zeros((ncards, 4), dtype=idtype)

        for icard, card in enumerate(self.cards):
            (eid, pid, nids, ifilei, comment) = card
            ifile[icard] = ifilei
            element_id[icard] = eid
            property_id[icard] = pid
            nodes[icard, :] = nids
        self._save(element_id, property_id, nodes, ifile=ifile)
        self.sort()
        self.cards = []

    def _save(self, element_id, property_id, nodes,
              ifile=None, comment=None):
        assert element_id.min() >= 0, element_id
        assert property_id.min() >= 0, property_id
        assert nodes.min() >= 0, nodes
        ncards = len(element_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        save_ifile_comment(self, ifile, comment)
        self.element_id = element_id
        self.property_id = property_id
        self.nodes = nodes
        self.n = ncards

    def __apply_slice__(self, element: CAABSF, i: np.ndarray) -> None:
        element.ifile = self.ifile[i]
        element.element_id = self.element_id[i]
        element.property_id = self.property_id[i]
        element.nodes = self.nodes[i, :]
        #element.tflag = self.tflag[i]
        #element.mcid = self.mcid[i]
        #element.theta = self.theta[i]
        #element.zoffset = self.zoffset[i]
        #element.T = self.T[i, :]
        element.n = len(i)

    def set_from_op2(self, element_id, property_id, nodes):
        ncards = len(element_id)
        assert element_id.min() > 0, element_id
        assert property_id.min() > 0, property_id
        self.ifile = np.zeros(ncards, dtype='int32')
        self.element_id = element_id
        self.property_id = property_id
        self.nodes = nodes
        self.n = ncards

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        used_dict['property_id'].append(self.property_id)
        # blank nodes (1-3 grid absorbers, triangles) are 0
        nodes = self.nodes.ravel()
        used_dict['node_id'].append(nodes[nodes > 0])

    def geom_check(self, missing: dict[str, np.ndarray]):
        nid = self.model.grid.node_id
        #pids = hstack_msg([prop.property_id for prop in self.allowed_properties],
                          #msg=f'no shell properties for {self.type}')
        #for prop in self.allowed_properties:
            #print(prop.write(size=8))
        #assert len(pids) > 0, self.allowed_properties
        #pids.sort()

        geom_check(self,
                   missing,
                   node=(nid, self.nodes), filter_node0=True,
                   #property_id=(pids, self.property_id),
                   )

    def area(self) -> np.ndarray:
        area = quad_area(self.model.grid, self.nodes)
        return area

    #def centroid(self) -> np.ndarray:
        #"""centroid ignores density"""
        #centroid = quad_centroid(self.model.grid, self.nodes)
        #return centroid

    #def center_of_mass(self) -> np.ndarray:
        #"""center_of_mass considers density"""
        #return self.centroid()

    #def normal(self) -> np.ndarray:
        #normal = self.area_centroid_normal()[2]
        #return normal
    #def area_centroid_normal(self) -> np.ndarray:
        #normal = quad_area_centroid_normal(self.model.grid, self.nodes)
        #return normal

    @property
    def max_id(self) -> int:
        return max(self.element_id.max(), self.property_id.max(), self.nodes.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)

        element_ids = array_str(self.element_id, size=size)
        property_ids = array_str(self.property_id, size=size)
        nodes = array_str(self.nodes, size=size).tolist()
        #nodes = array_default_int(self.nodes, default=0, size=size).tolist()
        for eid, pid, nodesi in zip_longest(element_ids, property_ids, nodes):
            list_fields = ['CAABSF', eid, pid] + nodesi
            bdf_file.write(print_card(list_fields))


def _save_quad(element: CQUAD4 | CQUADR,
               element_id: np.ndarray, property_id: np.ndarray, nodes: np.ndarray,
               zoffset=None, theta=None, mcid=None,
               tflag=None, T=None, ifile=None):
    assert element_id.min() >= 0, element_id
    assert property_id.min() >= 0, property_id
    assert nodes.min() >= 0, nodes
    ncards = len(element_id)

    if ifile is None:
        ifile = np.zeros(ncards, dtype='int32')
    if zoffset is None:
        zoffset = np.full(ncards, np.nan, dtype='float64')
    if theta is None:
        theta = np.full(ncards, 0., dtype='float64')
    if mcid is None:
        mcid = np.full(ncards, -1, dtype='int32')
    if tflag is None:
        tflag = np.zeros(ncards, dtype='int32')
    if T is None:
        T = np.full((ncards, 4), np.nan, dtype='float64')

    assert zoffset is not None
    element.ifile = ifile
    element.element_id = element_id
    element.property_id = property_id
    element.nodes = nodes
    element.zoffset = zoffset
    element.theta = theta
    element.mcid = mcid
    element.tflag = tflag
    element.T = T
    element.n = ncards

def _float_nan_8_ascii(arr: np.ndarray, default: Optional[float]=None) -> np.ndarray:
    """Format a float array to (*shape, 8) uint8 ASCII, leaving NaN/default as spaces."""
    out = np.full(arr.shape + (8,), 32, dtype=np.uint8)
    mask = ~np.isnan(arr)
    if default is not None:
        mask &= (arr != default)
    if np.any(mask):
        out[mask] = array_float_8_ascii(arr[mask])
    return out


def _combine_theta_mcid_8_ascii(mcid: np.ndarray, theta: np.ndarray) -> np.ndarray:
    """Combine mcid (int, default=-1) and theta (float, default=0.0/NaN) into (N, 8) uint8 ASCII."""
    out = array_int_8_ascii(mcid, default=-1)
    use_theta = (mcid == -1) & ~np.isnan(theta) & (theta != 0.0)
    if np.any(use_theta):
        out[use_theta] = array_float_8_ascii(theta[use_theta])
    return out


def _float_nan_16_ascii(arr: np.ndarray, default: Optional[float]=None,
                        is_double: bool=False) -> np.ndarray:
    """Format a float array to (*shape, 16) uint8 ASCII, leaving NaN/default as spaces."""
    out = np.full(arr.shape + (16,), 32, dtype=np.uint8)
    mask = ~np.isnan(arr)
    if default is not None:
        mask &= (arr != default)
    if np.any(mask):
        out[mask] = array_float_16_ascii(arr[mask], is_double=is_double)
    return out


def _combine_theta_mcid_16_ascii(mcid: np.ndarray, theta: np.ndarray,
                                 is_double: bool=False) -> np.ndarray:
    """Combine mcid (int, default=-1) and theta (float, default=0.0/NaN) into (N, 16) uint8 ASCII."""
    out = array_int_16_ascii(mcid, default=-1)
    use_theta = (mcid == -1) & ~np.isnan(theta) & (theta != 0.0)
    if np.any(use_theta):
        out[use_theta] = array_float_16_ascii(theta[use_theta], is_double=is_double)
    return out


def combine_int_float_array(int_array,
                            float_array,
                            int_default: int,
                            float_default: float,
                            size: int=8, is_double: bool=False) -> np.ndarray:
    mcids = array_default_int(int_array, default=-1, size=size)
    thetas = array_default_float_nan(float_array, default=0.0, size=size)
    itheta = (mcids == '')
    mcids[itheta] = thetas[itheta]
    theta_mcids = mcids
    return theta_mcids

def shell_center_of_mass(self) -> np.ndarray:
    """center_of_mass considers density and zoffset"""
    centroid, normal = self.area_centroid_normal()[1:]
    is_finite = np.isfinite(self.zoffset)
    if np.any(is_finite):
        zoffset = self.zoffset.copy()
        zoffset[~is_finite] = 0.
        return centroid + zoffset[:, np.newaxis] * normal
    return centroid


def _check_mass_material_id(model, property_id: np.ndarray,
                            material_id: np.ndarray) -> None:
    """
    Every shell has a material, except massless PMIC (microphone) shells,
    which have a material id of -1
    """
    is_pmic = np.isin(property_id, model.pmic.property_id)
    material_id_check = material_id[~is_pmic]
    assert len(material_id_check) == 0 or material_id_check.min() > 0, material_id
