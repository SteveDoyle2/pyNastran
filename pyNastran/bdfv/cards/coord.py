from __future__ import annotations
from itertools import count
from collections import defaultdict
from typing import Any, TYPE_CHECKING
import numpy as np
#from pyNastran.bdf.field_writer_8 import print_float_8 # print_card_8
#from pyNastran.bdf.field_writer_16 import print_card_16 #, print_scientific_16, print_field_16
#from pyNastran.bdf.field_writer_double import print_scientific_double
from pyNastran.utils.numpy_utils import integer_types
from pyNastran.bdf.bdf_interface.assign_type import (
    integer, integer_or_blank, integer_or_string, double_or_blank,
)
from pyNastran.bdf.bdf_interface.assign_type_force import force_double_or_blank
from pyNastran.femutils.coord_transforms import (
    xyz_to_rtz_array,
    xyz_to_rtp_array,  # xyz to xxx transforms
    rtz_to_xyz_array as cylindrical_to_rectangular,
    rtp_to_xyz_array as spherical_to_rectangular,  # xxx to xyz transforms
    #rtz_to_rtp_array, rtp_to_rtz_array, # rtp/rtz and rtz/rtp transforms
    cylindrical_rotation_matrix, spherical_rotation_matrix,
)

from pyNastran.bdf.bdf_interface.bdf_card import BDFCard
from pyNastran.bdf.cards.coordinate_systems import (
    #_fix_xyz_shape,
    setup_add_axes,
    setup_add_ijk,
    transform_cylindrical_to_rectangular,
    transform_spherical_to_rectangular,
)
# ------------------------------------------------------------------------------
from pyNastran.bdfv.cards.base_card import (
    VectorizedBaseCard, parse_check, save_ifile_comment,
    make_idim, hslice_by_idim, make_ifile_iline,
)
from pyNastran.bdfv.bdf_interface.geom_check import geom_check
from pyNastran.bdfv.cards.write_utils import (
    get_print_card_size, array_float, array_str, array_default_int,
    array_int_8_ascii, array_int_16_ascii,
    array_float_8_ascii, array_float_16_ascii)
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdfv.bdf import BDF
    from pyNastran.bdfv.types import TextIOLike
    from .grid import GRID

class COORD(VectorizedBaseCard):
    """
    TODO: cleanup API

    methods:
        transform_node_to_*_xyz (local/global)
        transform_node_to_*_coord_id (local)
        transform_local_xyz_to_global
        transform_global_xyz_to_local_coord_id
    """
    _id_name = 'coord_id'
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.cards1: list = []
        self.cards2: list = []
        self.comment: dict[Any, str] = {}
        self._comment_list: dict[Any, list[str]] = {}
        self.ifile_iline = make_ifile_iline(1, 0, -1)
        self.coord_type = np.array(['R'], dtype='|U1')
        self.icoord = np.array([2], dtype='int8')
        self.is_resolved = np.array([True], dtype='bool')
        idtype = self.model.idtype
        self.nodes = np.full((1, 3), -1, dtype=idtype)

        self.e1 = np.array([[0., 0., 0.]], dtype=fdtype)
        self.e2 = np.array([[0., 0., 1.]], dtype=fdtype)
        self.e3 = np.array([[1., 0., 0.]], dtype=fdtype)
        self.origin = np.array([[0., 0., 0.]], dtype=fdtype)
        self.i = np.array([[1., 0., 0.]], dtype=fdtype)
        self.j = np.array([[0., 1., 0.]], dtype=fdtype)
        self.k = np.array([[0., 0., 1.]], dtype=fdtype)
        ones = np.eye(3, dtype=fdtype)
        self.T = np.array([ones], dtype=fdtype)
        self.xyz_to_global_transform = {0: ones}
        assert ones.shape == (3, 3), ones
        assert self.T.shape == (1, 3, 3), self.T.shape

        self.coord_id = np.array([0], dtype=idtype)
        self.ref_coord_id = np.array([0], dtype=idtype)
        self.origin = np.zeros((1, 3), dtype=fdtype)
        self.z_axis = np.zeros((1, 3), dtype=fdtype)
        self.xz_plane = np.zeros((1, 3), dtype=fdtype)
        #self.origin[0, :] = [0., 0., 0.]
        #self.z_axis[0, :] = [0., 0., 1.]
        #self.xz_plane[0, :] = [1., 0., 0.]
        self.n = 1
        self.setup()

    #@classmethod
    #def slice_card_by_coord_id(cls, coord_id: np.ndarray) -> COORD:
        #i = cls.index(coord_id)
        #coord = cls.slice_card_by_index(i)
        #return coord

    @property
    def coord_type_int(self) -> np.ndarray:
        mapper = {'R': 1, 'C': 2, 'S': 3}
        coord_type_int = np.array([mapper[coord_type] for coord_type in self.coord_type])
        return coord_type_int

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        is_cord1 = (self.icoord == 1)
        is_cord2 = ~is_cord1
        if is_cord1.sum():
            used_dict['node_id'].append(self.nodes[is_cord1, :].ravel())
        if is_cord2.sum():
            used_dict['coord_id'].append(self.ref_coord_id)

    def remove_unused(self, used_dict: dict[str, np.ndarray]) -> int:
        # used ids may reference missing coords
        coord_id = np.intersect1d(used_dict['coord_id'], self.coord_id)
        ncards_removed = len(self.coord_id) - len(coord_id)
        if ncards_removed:
            self.slice_card_by_id_inplace(coord_id)
        return ncards_removed

    def convert(self, xyz_scale: float=1.0, **kwargs) -> None:
        is_xyz = (self.icoord == 2) & (self.coord_type == 'R')
        is_rtz = (self.icoord == 2) & (self.coord_type == 'C')
        is_rtp = (self.icoord == 2) & (self.coord_type == 'S')
        for res in [self.origin, self.z_axis, self.xz_plane, self.e1, self.e2, self.e3]:
            res[is_xyz, :] *= xyz_scale # xyz
            res[is_rtz, 0] *= xyz_scale # R
            res[is_rtz, 2] *= xyz_scale # z
            res[is_rtp, 0] *= xyz_scale # rho

    def __apply_slice__(self, coord: COORD, i: np.ndarray) -> None:
        # general
        self._slice_comment(coord, i)
        coord.n = len(i)
        coord.icoord = self.icoord[i]
        coord.coord_type = self.coord_type[i]
        coord.coord_id = self.coord_id[i]

        # CORD1
        coord.nodes = self.nodes[i, :]

        # CORD2
        coord.ref_coord_id = self.ref_coord_id[i]
        coord.e1 = self.e1[i, :]
        coord.e2 = self.e2[i, :]
        coord.e3 = self.e3[i, :]

        # general
        coord.origin = self.origin[i, :]
        coord.z_axis = self.z_axis[i, :]
        coord.xz_plane = self.xz_plane[i, :]
        coord.i = self.i[i, :]
        coord.j = self.j[i, :]
        coord.k = self.k[i, :]
        coord.T = self.T[i, :, :]
        coord.is_resolved = self.is_resolved[i]
        coord.xyz_to_global_transform = {cid: self.xyz_to_global_transform[cid]
                                         for cid in coord.coord_id}
        #assert np.all(np.isfinite(coord.e1)), coord.e1
        #assert np.all(np.isfinite(coord.origin)), coord.origin
        #assert np.all(np.isfinite(coord.T)), coord.T

    def _set_global_coord(self):
        """being lazy with setting coordinate systems with NANs means we have
        to fix the global coordinate system..."""
        icoords = np.where(self.coord_id == 0)[0]
        for icoord in icoords:
            self.e1[icoord, :] = [0., 0., 0.]
            self.e2[icoord, :] = [0., 0., 1.]
            self.e3[icoord, :] = [1., 0., 0.]

            self.origin[icoord, :] = [0., 0., 0.]
            self.z_axis[icoord, :] = [0., 0., 1.]
            self.xz_plane[icoord, :] = [1., 0., 0.]

            self.i[icoord, :] = [1., 0., 0.]
            self.j[icoord, :] = [0., 1., 0.]
            self.k[icoord, :] = [0., 0., 1.]
            self.T[icoord, :] = np.eye(3)
            self.is_resolved[icoord] = True
            self.xyz_to_global_transform[0] = self.T[icoord, :]

    def add_axes(self, cid: int, coord_type: str, rid: int=0, origin=None,
                 xaxis=None, yaxis=None, zaxis=None,
                 xyplane=None, yzplane=None, xzplane=None,
                 ifile: int=0, comment: str=''):
        """
        Create a coordinate system based on a defined axis and point on the
        plane.  This is the generalized version of the CORD2x card.

        Parameters
        ----------
        cid : int
            the new coordinate system id
        coord_type: str
            R, C, S
        rid : int; default=0
            the new reference coordinate system id
        origin : (3,) ndarray
             defines the location of the origin in the global coordinate frame
        xaxis : (3,) ndarray
            defines the x axis (default=None)
        yaxis : (3,) ndarray
            defines the y axis (default=None)
        zaxis : (3,) ndarray
            defines the z axis (default=None)

        Notes
        -----
        One axis (xaxis, yaxis, zaxis) and one plane
        (xyplane, yzplane, xz plane) must be defined; the others
        must be None

        The axes and planes are defined in the rid coordinate system

        """
        origin, i, j, k = setup_add_axes(
            cid, coord_type, rid=rid, origin=origin,
            xaxis=xaxis, yaxis=yaxis, zaxis=zaxis,
            xyplane=xyplane, yzplane=yzplane, xzplane=xzplane,)
        n = self.add_ijk(cid, coord_type, origin, i, j, k, rid=rid, comment=comment)
        return n

    def add_ijk(self, cid: int, coord_type: str,
                origin=None, i=None, j=None, k=None,
                rid: int=0, ifile: int=0, comment: str=''):
        """
        Create a coordinate system based on 2 or 3 perpendicular unit vectors

        Parameters
        ----------
        cid : int
            the new coordinate system id
        coord_type : str
            R, C, S
        origin : (3,) float ndarray
            defines the location of the origin in the global coordinate frame
        rid : int; default=0
            the new reference coordinate system id
        i : (3,) float ndarray
            defines the i unit vector
        j : (3,) float ndarray
            defines the j unit vector
        k : (3,) float ndarray
            defines the k unit vector

        """
        origin, e1, e2, e3 = setup_add_ijk(coord_type, origin, i, j, k)
        cardi = (2, coord_type, cid), (rid, e1, e2, e3), ifile, comment
        self.cards2.append(cardi)
        self.n += 1
        return self.n - 1
        #return cls(cid, e1, e2, e3, rid=rid, comment=comment)

    def sort(self) -> None:
        if np.array_equal(self.coord_id, np.unique(self.coord_id)):
            return
        # stable, so the last duplicate stays last (see parse_cards)
        isort = np.argsort(self.coord_id, kind='stable')
        self.__apply_slice__(self, isort)

    #def slice_card_by_coord_id(self, coord_id: np.ndarray) -> COORD:
        #assert len(self.coord_id) > 0, self.coord_id
        #i = self.index(coord_id)
        #coord = COORD(self.model)
        #self.__apply_slice__(coord, i)
        #return coord

    def add_cord1r(self, cid: int, g1: int, g2: int, g3: int,
                   ifile: int=0, comment: str='') -> int:
        cardi = (1, 'R', cid), (g1, g2, g3), ifile, comment
        self.cards1.append(cardi)
        self.n += 1
        return self.n - 1

    def add_cord1c(self, cid: int, g1: int, g2: int, g3: int,
                   ifile: int=0, comment: str='') -> int:
        cardi = (1, 'C', cid), (g1, g2, g3), ifile, comment
        self.cards1.append(cardi)
        self.n += 1
        return self.n - 1

    def add_cord1s(self, cid: int, g1: int, g2: int, g3: int,
                   ifile: int=0, comment: str='') -> int:
        cardi = (1, 'S', cid), (g1, g2, g3), ifile, comment
        self.cards1.append(cardi)
        self.n += 1
        return self.n - 1

    def add_cord1r_bdf(self, card: BDFCard, icard: int, ifile: int, comment: str='',
                       iline: int=-1) -> int:
        """
        Creates the CORD1R card, which defines a rectangular coordinate
        system using 3 GRIDs.
        """
        ncoord = icard * 5
        cid = integer(card, 1 + ncoord, 'cid')
        grid_origin = integer(card, 2 + ncoord, 'g1')
        grid_zaxis = integer(card, 3 + ncoord, 'g2')
        grid_xzplane = integer(card, 4 + ncoord, 'g3')
        cardi = (1, 'R', cid), (grid_origin, grid_zaxis, grid_xzplane), (ifile, iline), comment
        self.cards1.append(cardi)
        self.n += 1
        return self.n - 1

    def add_cord1c_bdf(self, card: BDFCard, icard: int,
                       ifile: int, comment: str='', iline: int=-1) -> int:
        """
        Creates the CORD1C card, which defines a rectangular coordinate
        system using 3 GRIDs.
        """
        ncoord = icard * 5
        cid = integer(card, 1 + ncoord, 'cid')
        grid_origin = integer(card, 2 + ncoord, 'g1')
        grid_zaxis = integer(card, 3 + ncoord, 'g2')
        grid_xzplane = integer(card, 4 + ncoord, 'g3')
        cardi = (1, 'C', cid), (grid_origin, grid_zaxis, grid_xzplane), (ifile, iline), comment
        self.cards1.append(cardi)
        self.n += 1
        return self.n - 1

    def add_cord1s_bdf(self, card: BDFCard, icard: int,
                       ifile: int, comment: str='', iline: int=-1) -> int:
        """
        Creates the CORD1S card, which defines a rectangular coordinate
        system using 3 GRIDs.
        """
        ncoord = icard * 5
        cid = integer(card, 1 + ncoord, 'cid')
        grid_origin = integer(card, 2 + ncoord, 'g1')
        grid_zaxis = integer(card, 3 + ncoord, 'g2')
        grid_xzplane = integer(card, 4 + ncoord, 'g3')
        cardi = (1, 'S', cid), (grid_origin, grid_zaxis, grid_xzplane), (ifile, iline), comment
        self.cards1.append(cardi)
        self.n += 1
        return self.n - 1

    def add_cord2r(self, cid: int,
                   origin: np.ndarray | list[float],
                   zaxis: np.ndarray | list[float],
                   xzplane: np.ndarray | list[float],
                   rid: int=0, setup: bool=True,
                   ifile: int=0, comment: str='') -> int:
        """
        Creates the CORD2R card, which defines a rectangular coordinate
        system using 3 vectors.

        Parameters
        ----------
        cid : int
            coordinate system id
        rid : int; default=0
            the referenced coordinate system that defines the system the
            vectors
        origin : list[float, float, float]
            the origin of the coordinate system
        zaxis : list[float, float, float]
            the z-axis of the coordinate system
        xzplane : list[float, float, float]
            a point on the xz plane
        comment : str; default=''
            a comment for the card

        """
        origin, zaxis, xzplane = _default_cord2_axes(origin, zaxis, xzplane)
        cardi = (2, 'R', cid), (rid, origin, zaxis, xzplane), ifile, comment
        self.cards2.append(cardi)
        self.n += 1
        return self.n - 1

    def add_cord2c(self, cid: int,
                   origin: np.ndarray | list[float],
                   zaxis: np.ndarray | list[float],
                   xzplane: np.ndarray | list[float],
                   rid: int=0, setup: bool=True,
                   ifile: int=0, comment: str='') -> int:
        """
        Creates the CORD2C card, which defines a rectangular coordinate
        system using 3 vectors.

        Parameters
        ----------
        cid : int
            coordinate system id
        rid : int; default=0
            the referenced coordinate system that defines the system the
            vectors
        origin : list[float, float, float]
            the origin of the coordinate system
        zaxis : list[float, float, float]
            the z-axis of the coordinate system
        xzplane : list[float, float, float]
            a point on the xz plane
        comment : str; default=''
            a comment for the card

        """
        origin, zaxis, xzplane = _default_cord2_axes(origin, zaxis, xzplane)
        cardi = (2, 'C', cid), (rid, origin, zaxis, xzplane), ifile, comment
        self.cards2.append(cardi)
        self.n += 1
        return self.n - 1

    def add_cord2s(self, cid: int,
                   origin: np.ndarray | list[float],
                   zaxis: np.ndarray | list[float],
                   xzplane: np.ndarray | list[float],
                   rid: int=0, setup: bool=True,
                   ifile: int=0, comment: str='') -> int:
        """
        Creates the CORD2S card, which defines a rectangular coordinate
        system using 3 vectors.

        Parameters
        ----------
        cid : int
            coordinate system id
        rid : int; default=0
            the referenced coordinate system that defines the system the
            vectors
        origin : list[float, float, float]
            the origin of the coordinate system
        zaxis : list[float, float, float]
            the z-axis of the coordinate system
        xzplane : list[float, float, float]
            a point on the xz plane
        comment : str; default=''
            a comment for the card

        """
        origin, zaxis, xzplane = _default_cord2_axes(origin, zaxis, xzplane)
        cardi = (2, 'S', cid), (rid, origin, zaxis, xzplane), ifile, comment
        self.cards2.append(cardi)
        self.n += 1
        return self.n - 1

    def add_cord2r_bdf(self, card: BDFCard, ifile: int, comment: str='', iline: int=-1) -> int:
        cid, rid, origin, zaxis, xzplane = _parse_cord2x(self.model, card, 'CORD2R')
        cardi = (2, 'R', cid), (rid, origin, zaxis, xzplane), (ifile, iline), comment
        self.cards2.append(cardi)
        self.n += 1
        return self.n - 1

    def add_cord2c_bdf(self, card: BDFCard, ifile: int, comment: str='', iline: int=-1) -> int:
        cid, rid, origin, zaxis, xzplane = _parse_cord2x(self.model, card, 'CORD2C')
        cardi = (2, 'C', cid), (rid, origin, zaxis, xzplane), (ifile, iline), comment
        self.cards2.append(cardi)
        self.n += 1
        return self.n - 1

    def add_cord2s_bdf(self, card: BDFCard, ifile: int, comment: str='', iline: int=-1) -> int:
        cid, rid, origin, zaxis, xzplane = _parse_cord2x(self.model, card, 'CORD2S')
        cardi = (2, 'S', cid), (rid, origin, zaxis, xzplane), (ifile, iline), comment
        self.cards2.append(cardi)
        self.n += 1
        return self.n - 1

    def _flush_pending_cards(self) -> None:
        """flushes pending cards1/cards2 into arrays without running setup()"""
        fdtype = self.model.fdtype
        ncoords1 = len(self.cards1)
        ncoords2 = len(self.cards2)
        ncoords = ncoords1 + ncoords2
        if ncoords == 0:
            return
        i0 = len(self.icoord)
        idtype = self.model.idtype
        self.coord_type = np.hstack([self.coord_type, np.zeros(ncoords, dtype='|U1')])
        self.ifile_iline = np.vstack([self.ifile_iline, make_ifile_iline(ncoords)])
        self.icoord = np.hstack([self.icoord, np.zeros(ncoords, dtype='int8')])
        self.nodes = np.vstack([self.nodes, np.full((ncoords, 3), -1, dtype=idtype)])
        self.coord_id = np.hstack([self.coord_id, np.full(ncoords, -1, dtype=idtype)])
        self.ref_coord_id = np.hstack([self.ref_coord_id, np.full(ncoords, -1, dtype=idtype)])
        null = np.full((ncoords, 3), np.nan, dtype=fdtype)
        self.e1 = np.vstack([self.e1, null])
        self.e2 = np.vstack([self.e2, null])
        self.e3 = np.vstack([self.e3, null])
        self.origin = np.vstack([self.origin, null])
        self.z_axis = np.vstack([self.z_axis, null])
        self.xz_plane = np.vstack([self.xz_plane, null])
        self.is_resolved = np.hstack([self.is_resolved, np.zeros(ncoords, dtype='bool')])
        self.i = np.vstack([self.i, null])
        self.j = np.vstack([self.j, null])
        self.k = np.vstack([self.k, null])
        self.T = np.vstack([self.T, np.full((ncoords, 3, 3), np.nan, dtype=fdtype)])

        icard = i0
        for card in self.cards1:
            (icoord, coord_type, cid), (g1, g2, g3), ifilei, comment = card
            self.ifile_iline[icard, :] = ifilei if isinstance(ifilei, tuple) else (ifilei, -1)
            self.coord_id[icard] = cid
            self.icoord[icard] = icoord
            self.coord_type[icard] = coord_type
            self.nodes[icard, :] = [g1, g2, g3]
            self.xyz_to_global_transform[cid] = np.full((3, 3), np.nan, dtype=fdtype)
            icard += 1
        for card in self.cards2:
            (icoord, coord_type, cid), (rid, origin, zaxis, xzplane), ifilei, comment = card
            self.ifile_iline[icard, :] = ifilei if isinstance(ifilei, tuple) else (ifilei, -1)
            self.coord_id[icard] = cid
            self.icoord[icard] = icoord
            self.coord_type[icard] = coord_type
            self.ref_coord_id[icard] = rid
            self.e1[icard, :] = origin
            self.e2[icard, :] = zaxis
            self.e3[icard, :] = xzplane
            self.xyz_to_global_transform[cid] = np.full((3, 3), np.nan, dtype=fdtype)
            icard += 1
        self.cards1 = []
        self.cards2 = []
        self.n = len(self.coord_id)

    def _save_cord1(self, coord_id: np.ndarray, coord_type: str,
                    nodes: np.ndarray) -> None:
        """vectorized CORD1x loader (e.g., from OP2)"""
        fdtype = self.model.fdtype
        ncoords = len(coord_id)
        if ncoords == 0:
            return
        if self.cards1 or self.cards2:
            self._flush_pending_cards()
        idtype = self.model.idtype
        coord_id = np.asarray(coord_id, dtype=idtype)
        nodes = np.asarray(nodes, dtype=idtype).reshape(ncoords, 3)
        null = np.full((ncoords, 3), np.nan, dtype=fdtype)
        self.coord_type = np.hstack([self.coord_type, np.full(ncoords, coord_type, dtype='|U1')])
        self.ifile_iline = np.vstack([self.ifile_iline, make_ifile_iline(ncoords)])
        self.icoord = np.hstack([self.icoord, np.ones(ncoords, dtype='int8')])
        self.nodes = np.vstack([self.nodes, nodes])
        self.coord_id = np.hstack([self.coord_id, coord_id])
        self.ref_coord_id = np.hstack([self.ref_coord_id, np.full(ncoords, -1, dtype=idtype)])
        self.e1 = np.vstack([self.e1, null])
        self.e2 = np.vstack([self.e2, null])
        self.e3 = np.vstack([self.e3, null])
        self.origin = np.vstack([self.origin, null])
        self.z_axis = np.vstack([self.z_axis, null])
        self.xz_plane = np.vstack([self.xz_plane, null])
        self.is_resolved = np.hstack([self.is_resolved, np.zeros(ncoords, dtype='bool')])
        self.i = np.vstack([self.i, null])
        self.j = np.vstack([self.j, null])
        self.k = np.vstack([self.k, null])
        self.T = np.vstack([self.T, np.full((ncoords, 3, 3), np.nan, dtype=fdtype)])
        for cid in coord_id.tolist():
            self.xyz_to_global_transform[cid] = np.full((3, 3), np.nan, dtype=fdtype)
        self.n = len(self.coord_id) + len(self.cards1) + len(self.cards2)

    def _save_cord2(self, coord_id: np.ndarray, coord_type: str,
                    ref_coord_id: np.ndarray,
                    e1: np.ndarray, e2: np.ndarray, e3: np.ndarray) -> None:
        """vectorized CORD2x loader (e.g., from OP2)"""
        fdtype = self.model.fdtype
        ncoords = len(coord_id)
        if ncoords == 0:
            return
        if self.cards1 or self.cards2:
            self._flush_pending_cards()
        idtype = self.model.idtype
        coord_id = np.asarray(coord_id, dtype=idtype)
        ref_coord_id = np.asarray(ref_coord_id, dtype=idtype)
        e1 = np.asarray(e1, dtype=fdtype).reshape(ncoords, 3)
        e2 = np.asarray(e2, dtype=fdtype).reshape(ncoords, 3)
        e3 = np.asarray(e3, dtype=fdtype).reshape(ncoords, 3)
        null = np.full((ncoords, 3), np.nan, dtype=fdtype)
        self.coord_type = np.hstack([self.coord_type, np.full(ncoords, coord_type, dtype='|U1')])
        self.ifile_iline = np.vstack([self.ifile_iline, make_ifile_iline(ncoords)])
        self.icoord = np.hstack([self.icoord, np.full(ncoords, 2, dtype='int8')])
        self.nodes = np.vstack([self.nodes, np.full((ncoords, 3), -1, dtype=idtype)])
        self.coord_id = np.hstack([self.coord_id, coord_id])
        self.ref_coord_id = np.hstack([self.ref_coord_id, ref_coord_id])
        self.e1 = np.vstack([self.e1, e1])
        self.e2 = np.vstack([self.e2, e2])
        self.e3 = np.vstack([self.e3, e3])
        self.origin = np.vstack([self.origin, null])
        self.z_axis = np.vstack([self.z_axis, null])
        self.xz_plane = np.vstack([self.xz_plane, null])
        self.is_resolved = np.hstack([self.is_resolved, np.zeros(ncoords, dtype='bool')])
        self.i = np.vstack([self.i, null])
        self.j = np.vstack([self.j, null])
        self.k = np.vstack([self.k, null])
        self.T = np.vstack([self.T, np.full((ncoords, 3, 3), np.nan, dtype=fdtype)])
        for cid in coord_id.tolist():
            self.xyz_to_global_transform[cid] = np.full((3, 3), np.nan, dtype=fdtype)
        self.n = len(self.coord_id) + len(self.cards1) + len(self.cards2)

    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        if self.n == 0:
            return
        ncoords1 = len(self.cards1)
        ncoords2 = len(self.cards2)
        ncoords = ncoords1 + ncoords2
        if ncoords == 0:
            if np.all(self.is_resolved):
                return
            self.sort()
            ucoords = np.unique(self.coord_id)
            if len(self.coord_id) != len(ucoords):
                is_last = np.append(self.coord_id[1:] != self.coord_id[:-1], True)
                i = np.flatnonzero(is_last)
                self.__apply_slice__(self, i)
            self.setup()
            return
        assert ncoords > 0, ncoords

        dn = self.n - ncoords
        i0 = len(self.icoord)
        idtype = self.model.idtype
        if dn:
            self.ifile_iline = np.vstack([self.ifile_iline, make_ifile_iline(ncoords)])
            self.coord_type = np.hstack([self.coord_type, np.zeros(ncoords, dtype='|U1')])
            self.icoord = np.hstack([self.icoord, np.zeros(ncoords, dtype='int8')])

            #self.coord_id1 = np.hstack([self.coord_id, np.zeros(ncoords1, dtype='int32')])
            self.nodes = np.vstack([self.nodes, np.full((ncoords, 3), -1, dtype=idtype)])

            self.coord_id = np.hstack([self.coord_id, np.full(ncoords, -1, dtype=idtype)])
            self.ref_coord_id = np.hstack([self.ref_coord_id, np.full(ncoords, -1, dtype=idtype)])

            null = np.full((ncoords, 3), np.nan, dtype=fdtype)
            self.e1 = np.vstack([self.e1, null])
            self.e2 = np.vstack([self.e2, null])
            self.e3 = np.vstack([self.e3, null])

            self.origin   = np.vstack([self.origin, null])
            self.z_axis   = np.vstack([self.z_axis, null])
            self.xz_plane = np.vstack([self.xz_plane, null])

            #TT = np.array([ones], dtype='float64')
            self.is_resolved = np.hstack([self.is_resolved, np.full(ncoords, False, dtype='bool')])
            self.i = np.vstack([self.i, null])
            self.j = np.vstack([self.j, null])
            self.k = np.vstack([self.k, null])
            self.T = np.vstack([self.T, np.full((ncoords, 3, 3), np.nan, dtype=fdtype)])
            #self.is_resolved[0] = True
            ncoords_actual = len(self.coord_id)
            assert self.T.shape == (ncoords_actual, 3, 3), self.T.shape
            del ncoords_actual
        else:
            self.ifile_iline = make_ifile_iline(ncoords)
            self.coord_type = np.zeros(ncoords, dtype='|U1')
            self.icoord = np.zeros(ncoords, dtype='int8')

            self.nodes = np.full((ncoords, 3), -1, dtype=idtype)
            self.coord_id = np.full(ncoords, -1, dtype=idtype)
            self.ref_coord_id = np.full(ncoords, -1, dtype=idtype)

            self.e1 = np.full((ncoords, 3), np.nan, dtype=fdtype)
            self.e2 = np.full((ncoords, 3), np.nan, dtype=fdtype)
            self.e3 = np.full((ncoords, 3), np.nan, dtype=fdtype)

            self.origin = np.full((ncoords, 3), np.nan, dtype=fdtype)
            #self.z_axis = np.full((ncoords, 3), np.nan, dtype='float64')
            #self.xz_plane = np.full((ncoords, 3), np.nan, dtype='float64')
            self.is_resolved = np.full(ncoords, False, dtype='bool')
            self.i = np.full((ncoords, 3), np.nan, dtype=fdtype)
            self.j = np.full((ncoords, 3), np.nan, dtype=fdtype)
            self.k = np.full((ncoords, 3), np.nan, dtype=fdtype)
        assert self.nodes.shape[0] == len(self.is_resolved)
        assert self.nodes.shape[0] == len(self.i)
        assert self.nodes.shape[0] == len(self.e1)
        assert self.nodes.shape[0] == self.n

        icard = i0
        for card in self.cards1:
            (icoord, coord_type, cid), cardi, ifilei, comment = card
            #print((icoord, coord_type, cid))
            (grid_origin, grid_zaxis, grid_xzplane) = cardi
            assert icoord == 1, icoord

            self.ifile_iline[icard, :] = ifilei if isinstance(ifilei, tuple) else (ifilei, -1)
            self.coord_id[icard] = cid
            self.icoord[icard] = icoord
            self.coord_type[icard] = coord_type

            self.nodes[icard, :] = [grid_origin, grid_zaxis, grid_xzplane]
            self.xyz_to_global_transform[cid] = np.full((3, 3), np.nan, dtype=fdtype)
            if comment:
                self.comment[cid] = comment
            icard += 1

        icard = i0 + len(self.cards1)
        for card in self.cards2:
            (icoord, coord_type, cid), cardi, ifilei, comment = card
            #print((icoord, coord_type, cid))

            assert icoord == 2, icoord
            rid, origin, zaxis, xzplane = cardi

            self.ifile_iline[icard, :] = ifilei if isinstance(ifilei, tuple) else (ifilei, -1)
            self.coord_id[icard] = cid
            self.icoord[icard] = icoord
            self.coord_type[icard] = coord_type

            #self.icoord[icard] = icoord
            self.ref_coord_id[icard] = rid
            #self.origin[icard, :] = origin
            #self.z_axis[icard, :] = zaxis
            #self.xz_plane[icard, :] = xzplane
            self.e1[icard, :] = origin
            self.e2[icard, :] = zaxis
            self.e3[icard, :] = xzplane

            self.xyz_to_global_transform[cid] = np.full((3, 3), np.nan, dtype=fdtype)
            if comment:
                self.comment[cid] = comment
            icard += 1

        assert self.coord_id.min() >= 0, self.coord_id
        assert self.icoord.min() >= 1 and self.icoord.max() <= 3, (self.icoord.min(), self.icoord.max())
        #assert len(np.unique(self.coord_id)) == len(self.coord_id), self.coord_id


        #assert self.nodes.shape[0] == len(self.is_resolved)
        #assert self.nodes.shape[0] == len(self.i)
        #assert self.nodes.shape[0] == len(self.e1)
        #assert self.nodes.shape[0] == self.n
        self.sort()
        ucoords = np.unique(self.coord_id)
        if len(self.coord_id) != len(ucoords):
            # keep the last definition of a duplicate coord, like the
            # non-vectorized reader: an OP2's CSTM table adds normalized
            # coords before GEOM1 adds the input CORD2x cards
            #print('slicing for unique coords')
            is_last = np.append(self.coord_id[1:] != self.coord_id[:-1], True)
            i = np.flatnonzero(is_last)
            #self.slice_card_by_id(ucoords)
            self.__apply_slice__(self, i)

        np.searchsorted(self.coord_id, self.coord_id)

        #print('self.coord_id', self.coord_id)
        assert self.nodes.shape[0] == len(self.is_resolved)
        assert self.nodes.shape[0] == len(self.i)
        assert self.nodes.shape[0] == len(self.e1)
        assert self.nodes.shape[0] == self.n

        self.cards1 = []
        self.cards2 = []
        self.setup()

    #def sort(self):
        #isort = np.argsort(self.coord_id)
        #self.coord_id = self.coord_id[isort]
        #self.ref_coord_id = self.ref_coord_id[isort]
        #self.is_resolved = self.is_resolved[isort]
        #self.origin = self.origin[isort, :]
        #self.z_axis = self.z_axis[isort, :]
        #self.xz_plane = self.xz_plane[isort, :]

    def setup(self):
        model = self.model
        log = model.log
        assert len(np.unique(self.coord_id)) == len(self.coord_id)
        self.xyz_to_global_transform = {
            0: np.eye(3, dtype=self.model.fdtype)
        }
        self.is_resolved[:] = False
        self._set_global_coord()

        grid = model.grid
        nresolved = self.is_resolved.sum()
        ncoords = len(self.is_resolved)

        resolved = set()
        if self.coord_id[0] == 0:
            # cid=0 definition
            self.i[0, :] = [1., 0., 0.]
            self.j[0, :] = [0., 1., 0.]
            self.k[0, :] = [0., 0., 1.]
            resolved.add(0)
        self.resolve0(resolved, nresolved, ncoords)

        ## unresolved coords
        unresolved_cids = set(self.coord_id.tolist())
        if 0 in unresolved_cids:
            unresolved_cids.remove(0)

        rid_to_i_icoord_coordtype = {cid: (i, icoord, str(coord_type)) for i, cid, icoord, coord_type in
                                     zip(count(), self.coord_id, self.icoord, self.coord_type)}

        grid = self.model.grid
        if grid.n:
            unids = np.unique(grid.node_id)
            if len(grid.node_id) != len(unids) or not np.array_equal(grid.node_id, unids):
                # model.log.warning(f'node_id = {grid.node_id}')
                grid.sort()
        assert len(np.unique(self.coord_id)) == len(self.coord_id)

        debug = False
        if debug:  # pragma: no cover
            print(f'nresolved = {nresolved}')
        while nresolved < ncoords:
            i1 = np.where(self.icoord == 1)[0]
            i2 = np.where(self.icoord == 2)[0]
            coord2_resolvable_rids = {rid for rid in self.ref_coord_id[i2]
                                      if rid in resolved}
            coord2_cids_to_resolve = [cid for cid, rid in zip(self.coord_id[i2], self.ref_coord_id[i2])
                                      if rid in coord2_resolvable_rids and cid not in resolved]

            coord1_cids_to_resolve = self._find_cord1s_to_resolve(
                grid, i1, resolved)

            assert len(np.unique(self.coord_id)) == len(self.coord_id)
            coords_to_resolve = coord1_cids_to_resolve + coord2_cids_to_resolve
            if len(coords_to_resolve) == 0:
                raise RuntimeError(f'cannot resolve any coordinate systems...unresolved_cids={unresolved_cids}')

            if debug:  # pragma: no cover
                print('-----------------------')
                n_to_resolve = len(coord1_cids_to_resolve) + len(coord2_cids_to_resolve)
                log.debug(f'n={n_to_resolve} resolve this cycle: coord1={np.array(coord1_cids_to_resolve)}; '
                          f'coord2={np.array(coord2_cids_to_resolve)}')
            nresolved1 = nresolved
            nresolved, cord1s_resolved = self._resolve_cord1(
                coord1_cids_to_resolve, nresolved, resolved, grid,
                unresolved_cids)
            if debug:  # pragma: no cover
                if nresolved > nresolved1:
                    log.debug(f'n={len(coord1_cids_to_resolve)}; resolved CORD1x={cord1s_resolved} -> {coord1_cids_to_resolve}')
                    log.debug(f'n={len(unresolved_cids)}; unresolved_cids = {unresolved_cids}')

            nresolved2 = nresolved
            nresolved, cord2s_resolved = self._resolve_cord2(
                coord2_cids_to_resolve, resolved, nresolved, unresolved_cids,
                rid_to_i_icoord_coordtype)

            if debug:  # pragma: no cover
                if nresolved > nresolved2:
                    log.debug(f'n={len(coord2_cids_to_resolve)}; resolved CORD2x={cord2s_resolved} -> {coord2_cids_to_resolve}')
                if unresolved_cids:
                    log.debug(f'n={len(unresolved_cids)}; unresolved_cids = {unresolved_cids}')

        if 0 in resolved:
            # just limiting log messages
            resolved.remove(0)
        if debug and resolved:  # pragma: no cover
            log.info(f'n={len(resolved)}; resolved={np.array(list(resolved))}')
        if unresolved_cids:
            #print(f'unresolved_cids = {unresolved_cids}\n{self.write()}')
            raise RuntimeError(f'unresolved_cids = {unresolved_cids}\n{self.write()}')
        assert np.all(np.isfinite(self.origin)), self.origin
        assert np.all(np.isfinite(self.e1)), self.e1
        assert np.all(np.isfinite(self.T)), self.T
        #self.model.log.warning(f'finished setting up coords; resolved={resolved}')
        return

    def resolve0(self, resolved: list[int], nresolved: int, ncoords: int) -> int:
        if nresolved != ncoords and 0:
            ## find the coords that reference cid=0
            ## make sure to drop cid=0
            izero = np.where(self.ref_coord_id[1:] == 0)[0]

            ## resolve the coordinate systems that reference cid=0
            nrid_zero = len(izero)
            if nrid_zero:
                # correct for dropping cid=0
                izero += 1

                k = self.z_axis[izero, :] - self.origin[izero, :]
                knorm = np.linalg.norm(k, axis=1)
                #assert len(knorm) == nrid_zero
                k /= knorm[:, np.newaxis]

                ik = self.xz_plane[izero, :] - self.origin[izero, :]
                j = np.cross(k, ik, axis=1)
                jnorm = np.linalg.norm(j, axis=1)
                j /= jnorm[:, np.newaxis]
                #assert len(jnorm) == nrid_zero

                #assert j.shape[0] == nrid_zero
                i = np.cross(k, j, axis=1)
                self.i[izero, :] = i
                self.j[izero, :] = j
                self.k[izero, :] = k
                self.is_resolved[izero] = True
                nresolved += nrid_zero
                resolved += self.coord_id[izero].tolist()
        return nresolved

    def _find_cord1s_to_resolve(self, grid: GRID, i1: np.ndarray,
                                resolved: set[int]) -> list[int]:
        coord1_cids_to_resolve = []
        for cid, nodes in zip(self.coord_id[i1], self.nodes[i1, :]):
            if cid in resolved:
                continue
            inid = grid.index(nodes)
            cps_for_nodes = grid.cp[inid]
            is_resolved = [cpi in resolved for cpi in cps_for_nodes]
            if all(is_resolved):
                coord1_cids_to_resolve.append(cid)
        return coord1_cids_to_resolve

    def _resolve_cord1(self, coord1_cids_to_resolve: list[int],
                       nresolved: int, resolved: set[int], grid: GRID,
                       unresolved_cids: set[int]) -> tuple[int, set[int]]:
        """resolve CORD1R, CORD1S, CORD1C"""
        resolved1 = set()
        if not coord1_cids_to_resolve:
            return nresolved, resolved1
        coord1_cids_to_resolve.sort()
        inids = np.searchsorted(self.coord_id, coord1_cids_to_resolve)
        for cidi, i in zip(coord1_cids_to_resolve, inids):
            cid = self.coord_id[i]
            assert cid == cidi
            #rid = self.ref_coord_id[i]
            coord_type = self.coord_type[i]
            icoord = self.icoord[i]
            node_id = self.nodes[i, :]
            assert coord_type in {'R', 'C', 'S'}, coord_type
            assert icoord == 1, icoord

            assert node_id.min() > 0, node_id
            gridi = grid.slice_card_by_node_id(node_id, sort_ids=True)
            grid_xyz_cid0 = gridi.xyz_cid0()
            grid_node_id = gridi.node_id
            inid = np.searchsorted(grid_node_id, node_id)
            #assert np.array_equal(grid_node_id, node_id)
            grid_xyz_cid0 = grid_xyz_cid0[inid, :]
            del inid, grid_node_id

            #these all should be in the global frame
            origin = grid_xyz_cid0[0, :]
            zaxis = grid_xyz_cid0[1, :]
            xzplane = grid_xyz_cid0[2, :]

            self.e1[i, :] = origin
            self.e2[i, :] = zaxis
            self.e3[i, :] = xzplane

            self.origin[i, :] = origin
            self.z_axis[i, :] = zaxis
            self.xz_plane[i, :] = xzplane

            msg = f'CORD1{coord_type} cid={cid}; nodes={node_id}\n'
            iaxis, jaxis, kaxis = axes_to_coord_vectors(origin, zaxis, xzplane, msg=msg)
            self.i[i, :] = iaxis
            self.j[i, :] = jaxis
            self.k[i, :] = kaxis
            beta = np.vstack([iaxis, jaxis, kaxis])
            #self.model.log.info(f'saving T{i} for cid={cid}\n  beta={beta}')
            self.T[i, :, :] = beta
            self.xyz_to_global_transform[cid] = beta
            self.is_resolved[i] = True
            resolved.add(cid)
            resolved1.add(cid)
            if cid in unresolved_cids:
                unresolved_cids.remove(cid)
            nresolved += 1
        return nresolved, resolved1

    def _resolve_cord2(self, coord2_cids_to_resolve: list[int],
                       resolved: set[int], nresolved: int,
                       unresolved_cids: set[int],
                       rid_to_i_icoord_coordtype: dict[int, Any]) -> tuple[int, set[int]]:
        """resolve CORD2R, CORD2S, CORD2C"""
        #log = self.model.log
        icid = np.searchsorted(self.coord_id, coord2_cids_to_resolve)
        resolved2 = set()
        if len(icid) == 0:
            return nresolved, resolved2

        for i in icid:
            cid = self.coord_id[i]
            if cid in resolved:
                continue
            rid = self.ref_coord_id[i]
            coord_type = self.coord_type[i]
            icoord = self.icoord[i]
            assert coord_type in {'R', 'C', 'S'}, coord_type
            assert icoord == 2, icoord

            # get info about the reference's reference coord:
            #  - CORD2R -> CORD2R
            #  - CORD2R -> CORD1R
            irid, ricoord, rcoord_type = rid_to_i_icoord_coordtype[rid]

            assert rcoord_type in {'R', 'C', 'S'}, rcoord_type
            assert ricoord in {1, 2}, ricoord

            # these will be used by the transformation
            #ri = self.i[irid, :]
            #rj = self.j[irid, :]
            #rk = self.k[irid, :]
            #beta = np.vstack([ri, rj, rk])
            #transform_local_xyz_to_global(beta, rid)
            #betar = self.xyz_to_global_transform[rid]
            #originr = self.origin[irid]

            origin0 = self.e1[i, :]
            zaxis0 = self.e2[i, :]
            xzplane0 = self.e3[i, :]
            msg = (
                f'\norigin0: {origin0}\n'
                f'zaxis0: {zaxis0}\n'
                f'xzplane0: {xzplane0}'
            )
            if 1:
                origin = self._transform_local_xyz_to_global(origin0, rid, irid)[0, :]
                zaxis = self._transform_local_xyz_to_global(zaxis0, rid, irid)[0, :]
                xzplane = self._transform_local_xyz_to_global(xzplane0, rid, irid)[0, :]
            else:
                #if coord_type == 'R':
                    #xyz_cidr = xyz_cid
                #elif coord_type == 'C':
                    #xyz_cidr = cylindrical_to_rectangular(xyz_cid)
                #elif coord_type == 'S':
                    #xyz_cidr = spherical_to_rectangular(xyz_cid)
                #else:
                    #raise NotImplementedError(coord_type)

                #xyz_cid0 = xyz_cid.copy()
                #for i, xyzi in enumerate(xyz_cidr):
                    #xyz_cid0[i, :] = xyzi @ betar + origin

                #msg = f'CORD2{coord_type} cid={cid}; rid={rid}'
                #origin = transform_local_xyz_to_global(self.e1)
                #e1i = origin
                #e2i = self.transform_local_xyz_to_global(self.e2)
                #e3i = self.transform_local_xyz_to_global(self.e3)

                if rcoord_type == 'R':
                    origin = origin0
                    zaxis = zaxis0
                    xzplane = xzplane0
                elif rcoord_type == 'C':
                    origin = transform_cylindrical_to_rectangular(origin0)
                    zaxis = transform_cylindrical_to_rectangular(zaxis0)
                    xzplane = transform_cylindrical_to_rectangular(xzplane0)
                    msg += (
                        f'\norigin0: {origin0}\n'
                        f'zaxis0: {zaxis0}\n'
                        f'xzplane0: {xzplane0}'
                    )
                elif rcoord_type == 'S':
                    origin = transform_spherical_to_rectangular(origin0)
                    zaxis = transform_spherical_to_rectangular(zaxis0)
                    xzplane = transform_spherical_to_rectangular(xzplane0)
                    msg += (
                        f'\norigin0: {origin0}\n'
                        f'zaxis0: {zaxis0}\n'
                        f'xzplane0: {xzplane0}'
                    )
                else:
                    raise RuntimeError(rcoord_type)
            #msg = (
                #f'cid={cid} rid={rid} rcoord_type={rcoord_type}\n'
                #f'  origin0: {origin0}\n'
                #f'  zaxis0: {zaxis0}\n'
                #f'  xzplane0: {xzplane0}\n\n'

                #f'  origin: {origin}\n'
                #f'  zaxis: {zaxis}\n'
                #f'  xzplane: {xzplane}'
            #)
            #self.model.log.info(msg)

            self.origin[i, :] = origin
            self.z_axis[i, :] = zaxis
            self.xz_plane[i, :] = xzplane
            iaxis, jaxis, kaxis = axes_to_coord_vectors(origin, zaxis, xzplane, msg=msg)
            self.i[i, :] = iaxis
            self.j[i, :] = jaxis
            self.k[i, :] = kaxis
            beta = np.vstack([iaxis, jaxis, kaxis])
            #self.model.log.info(f'saving T{i} for cid={cid}\n  beta={beta}')
            self.T[i, :, :] = beta

            self.xyz_to_global_transform[cid] = beta
            self.is_resolved[i] = True
            nresolved += 1

            #log.debug(f'resolved cid={cid}')
            resolved.add(cid)
            resolved2.add(cid)
            unresolved_cids.remove(cid)
        return nresolved, resolved2

    #@property
    #def cards(self) -> list[Any]:
        #return self.cards1 + self.cards2

    @property
    def max_id(self) -> int:
        return max(self.coord_id.max(), self.nodes.max(), self.ref_coord_id.max())

    def write_h5(self, h5file, coord_group):
        ncoord = len(self.coord_id) - 1
        if ncoord == 0:
            return

        transform_group = h5file.create_group(coord_group, 'TRANSFORMATION')
        from tables import Int64Col, Float64Col
        xform_data_dict = {'DATA': Float64Col()}
        h5_dict = {
            'CID': Int64Col(pos=0),  # Signed 64-bit integer
            'RID': Int64Col(pos=1),  # Signed 64-bit integer
            'A1': Float64Col(pos=2),  # double (double-precision)
            'A2': Float64Col(pos=3),
            'A3': Float64Col(pos=4),
            'B1': Float64Col(pos=5),
            'B2': Float64Col(pos=6),
            'B3': Float64Col(pos=7),
            'C1': Float64Col(pos=8),
            'C2': Float64Col(pos=9),
            'C3': Float64Col(pos=10),
            'DOMAIN_ID': Int64Col(pos=11),
        }
        h5_cord1_dict = {
            'CID': Int64Col(pos=0),
            'G1': Int64Col(pos=1),
            'G2': Int64Col(pos=2),
            'G3': Int64Col(pos=3),
            'DOMAIN_ID': Int64Col(pos=4),
        }
        coords_by_type = defaultdict(list)
        rdata_list = []
        for i, icoord, coord_type, cid, e1 in zip(count(), self.icoord, self.coord_type,
                                                  self.coord_id, self.e1):
            if cid == 0:
                continue
            class_name = f'CORD{icoord}{coord_type}'
            coords_by_type[class_name].append(i)
            xform = self.T[i, :, :].ravel()
            rdata_list.append(e1)
            rdata_list.append(xform)
        rdata = np.hstack(rdata_list, dtype='float64')
        assert len(rdata) > 0
        table_rdata = h5file.create_table(transform_group, 'RDATA', xform_data_dict)
        arr_rdata = np.empty(len(rdata), dtype=table_rdata.dtype)
        arr_rdata['DATA'] = rdata
        table_rdata.append(arr_rdata)

        xform_identity_dict = {
            'CID': Int64Col(pos=0),  # Signed 64-bit integer
            'TYPE': Int64Col(pos=1),
            'INDEX': Int64Col(pos=2),
            'RINDEX': Int64Col(pos=3),
            'DOMAIN_ID': Int64Col(pos=4),
        }
        table_identity = h5file.create_table(transform_group, 'INDENTITY', xform_identity_dict)
        arr_identity = np.empty(ncoord, dtype=table_identity.dtype)
        arr_identity['CID'] = self.coord_id[1:]
        arr_identity['TYPE'] = self.coord_type_int[1:]
        arr_identity['INDEX'] = self.coord_id[1:] * 0
        arr_identity['RINDEX'] = np.arange(ncoord) * 12 + 1
        arr_identity['DOMAIN_ID'] = np.ones(ncoord)
        table_identity.append(arr_identity)

        for coord_type, icoords in coords_by_type.items():
            ncoord = len(icoords)
            if coord_type.startswith('CORD1'):
                table = h5file.create_table(coord_group, coord_type, h5_cord1_dict)
                arr = np.empty(ncoord, dtype=table.dtype)
                arr["CID"] = self.coord_id[icoords]
                arr["G1"] = self.nodes[icoords, 0]
                arr["G2"] = self.nodes[icoords, 1]
                arr["G3"] = self.nodes[icoords, 2]
                arr["DOMAIN_ID"] = np.ones(ncoord)
                table.append(arr)
                continue
            table = h5file.create_table(coord_group, coord_type, h5_dict)
            arr = np.empty(ncoord, dtype=table.dtype)
            arr["CID"] = self.coord_id[icoords]
            arr["RID"] = self.ref_coord_id[icoords]
            arr["A1"] = self.e1[icoords, 0]
            arr["A2"] = self.e1[icoords, 1]
            arr["A3"] = self.e1[icoords, 2]
            arr["B1"] = self.e2[icoords, 0]
            arr["B2"] = self.e2[icoords, 1]
            arr["B3"] = self.e2[icoords, 2]
            arr["C1"] = self.e3[icoords, 0]
            arr["C2"] = self.e3[icoords, 1]
            arr["C3"] = self.e3[icoords, 2]
            arr["DOMAIN_ID"] = np.ones(ncoord)
            table.append(arr)

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        if size == 8 and not is_double:
            self.write_file_8(bdf_file, write_card_header=write_card_header)
            return

        if size == 16:
            non_zero = (self.coord_id != 0)
            mask2 = (self.icoord == 2) & non_zero
            mask1 = (self.icoord == 1) & non_zero
            has_nan = (
                bool(np.any(mask2)) and bool(np.any(
                    np.isnan(self.e1[mask2]) | np.isnan(self.e2[mask2]) | np.isnan(self.e3[mask2])
                ))
            )
            if not has_nan:
                chunk = 65_536
                if np.any(mask2):
                    idx2 = np.flatnonzero(mask2)
                    assert not np.any(self.ref_coord_id[idx2] == -1)
                    n2 = len(idx2)
                    # Line 1 (0..72): 'CORD2x* '(8) + cid + rid + a1 + a2 (4*16) + '\n'(1) = 73
                    # Line 2 (73..145): '*       '(8) + a3 + b1 + b2 + b3 (4*16) + '\n'(1) = 73
                    # Line 3 (146..202): '*       '(8) + c1 + c2 + c3 (3*16) + '\n'(1) = 57
                    # Line 4 (203..204): '*\n' = 2 -> total 205
                    line_buf = np.full((min(n2, chunk), 205), 32, dtype=np.uint8)
                    line_buf[:, 0:5] = np.frombuffer(b'CORD2', dtype=np.uint8)
                    line_buf[:, 6] = 42
                    line_buf[:, 72] = 10
                    line_buf[:, 73] = 42
                    line_buf[:, 145] = 10
                    line_buf[:, 146] = 42
                    line_buf[:, 202] = 10
                    line_buf[:, 203] = 42
                    line_buf[:, 204] = 10
                    for i0 in range(0, n2, chunk):
                        i1 = min(i0 + chunk, n2)
                        sl = idx2[i0:i1]
                        m = i1 - i0
                        lb = line_buf[:m]
                        lb[:, 5] = self.coord_type[sl].astype('S1').view(np.uint8)
                        lb[:, 8:24] = array_int_16_ascii(self.coord_id[sl])
                        lb[:, 24:40] = array_int_16_ascii(self.ref_coord_id[sl], default=0)
                        e1_a = array_float_16_ascii(self.e1[sl], is_double=is_double)
                        e2_a = array_float_16_ascii(self.e2[sl], is_double=is_double)
                        e3_a = array_float_16_ascii(self.e3[sl], is_double=is_double)
                        lb[:, 40:56] = e1_a[:, 0, :]
                        lb[:, 56:72] = e1_a[:, 1, :]
                        lb[:, 81:97] = e1_a[:, 2, :]
                        lb[:, 97:145] = e2_a.reshape(m, 48)
                        lb[:, 154:202] = e3_a.reshape(m, 48)
                        bdf_file.write(lb.tobytes().decode('ascii'))

                if np.any(mask1):
                    idx1 = np.flatnonzero(mask1)
                    n1 = len(idx1)
                    # Line 1 (0..72): 'CORD1x* '(8) + cid + g1 + g2 + g3 (4*16) + '\n'(1) = 73
                    # Line 2 (73..74): '*\n' = 2 -> total 75
                    line_buf = np.full((min(n1, chunk), 75), 32, dtype=np.uint8)
                    line_buf[:, 0:5] = np.frombuffer(b'CORD1', dtype=np.uint8)
                    line_buf[:, 6] = 42
                    line_buf[:, 72] = 10
                    line_buf[:, 73] = 42
                    line_buf[:, 74] = 10
                    for i0 in range(0, n1, chunk):
                        i1 = min(i0 + chunk, n1)
                        sl = idx1[i0:i1]
                        m = i1 - i0
                        lb = line_buf[:m]
                        lb[:, 5] = self.coord_type[sl].astype('S1').view(np.uint8)
                        lb[:, 8:24] = array_int_16_ascii(self.coord_id[sl])
                        nodes_sub = self.nodes[sl]
                        lb[:, 24:40] = array_int_16_ascii(nodes_sub[:, 0])
                        lb[:, 40:56] = array_int_16_ascii(nodes_sub[:, 1])
                        lb[:, 56:72] = array_int_16_ascii(nodes_sub[:, 2])
                        bdf_file.write(lb.tobytes().decode('ascii'))
                return

        # class_name = self.type
        nodes = array_str(self.nodes, size=size)
        ref_coord_ids = array_default_int(self.ref_coord_id, default=0, size=size)
        #array_str
        e1s = array_float(self.e1, size=size, is_double=is_double)
        e2s = array_float(self.e2, size=size, is_double=is_double)
        e3s = array_float(self.e3, size=size, is_double=is_double)
        lines = []
        if size == 8:
            for icoord, coord_type, cid, rid, nodesi, origin, zaxis, xzplane in zip(
                    self.icoord, self.coord_type,
                    self.coord_id, ref_coord_ids, nodes,
                    e1s, e2s, e3s):
                if cid == 0:
                    continue
                if icoord == 1:
                    class_name = 'CORD1%s' % coord_type
                    msg = '%-8s%8d%8s%8s%8s\n' % (
                        class_name, cid, nodesi[0], nodesi[1], nodesi[2], )
                else:
                    class_name = 'CORD2%s' % coord_type
                    msg = '%-8s%8d%8s%8s%8s%8s%8s%8s%s\n        %8s%8s%8s\n' % (
                        class_name, cid, rid,
                        origin[0], origin[1], origin[2],
                        zaxis[0], zaxis[1], zaxis[2],
                        xzplane[0], xzplane[1], xzplane[2],
                    )
                    assert rid != '-1'
                lines.append(msg)
        else:
            for icoord, coord_type, cid, rid, nodesi, origin, zaxis, xzplane in zip(
                    self.icoord, self.coord_type,
                    self.coord_id, ref_coord_ids, nodes,
                    e1s, e2s, e3s):
                if cid == 0:
                    continue
                if icoord == 1:
                    class_name = 'CORD1%s' % coord_type
                    fields = [class_name, cid, nodesi[0], nodesi[1], nodesi[2]]
                else:
                    class_name = 'CORD2%s' % coord_type
                    fields = [class_name, cid, rid,
                              origin[0], origin[1], origin[2],
                              zaxis[0], zaxis[1], zaxis[2],
                              xzplane[0], xzplane[1], xzplane[2],
                              ]
                    assert rid != '-1'
                lines.append(print_card(fields))
        bdf_file.writelines(lines)
        return

    @parse_check
    def write_file_8(self, bdf_file: TextIOLike,
                     write_card_header: bool=False) -> None:
        if self.max_id >= 100_000_000:
            self.write_file(bdf_file, size=16, write_card_header=write_card_header)
            return

        is_cord2 = (self.icoord == 2)
        is_cord1 = (self.icoord == 1)
        non_zero = (self.coord_id != 0)

        # batch CORD2x cards
        chunk = 65_536
        mask2 = is_cord2 & non_zero
        if np.any(mask2):
            idx2 = np.flatnonzero(mask2)
            assert not np.any(self.ref_coord_id[idx2] == -1)
            n2 = len(idx2)
            # Line 1 (0..72): 'CORD2x  '(8) + cid + rid + a1..a3 + b1..b3 (8*8) + '\n'(1) = 73
            # Line 2 (73..105): '        '(8) + c1..c3 (3*8) + '\n'(1) = 33 -> total 106
            line_buf = np.full((min(n2, chunk), 106), 32, dtype=np.uint8)
            line_buf[:, 0:5] = np.frombuffer(b'CORD2', dtype=np.uint8)
            line_buf[:, 72] = 10
            line_buf[:, 105] = 10
            for i0 in range(0, n2, chunk):
                i1 = min(i0 + chunk, n2)
                sl = idx2[i0:i1]
                m = i1 - i0
                lb = line_buf[:m]
                lb[:, 5] = self.coord_type[sl].astype('S1').view(np.uint8)
                lb[:, 8:16] = array_int_8_ascii(self.coord_id[sl])
                lb[:, 16:24] = array_int_8_ascii(self.ref_coord_id[sl], default=0)
                lb[:, 24:48] = array_float_8_ascii(self.e1[sl]).reshape(m, 24)
                lb[:, 48:72] = array_float_8_ascii(self.e2[sl]).reshape(m, 24)
                lb[:, 81:105] = array_float_8_ascii(self.e3[sl]).reshape(m, 24)
                bdf_file.write(lb.tobytes().decode('ascii'))

        # batch CORD1x cards
        mask1 = is_cord1 & non_zero
        if np.any(mask1):
            idx1 = np.flatnonzero(mask1)
            n1 = len(idx1)
            # 'CORD1x  '(8) + cid(8) + g1(8) + g2(8) + g3(8) + '\n'(1) = 41
            line_buf = np.full((min(n1, chunk), 41), 32, dtype=np.uint8)
            line_buf[:, 0:5] = np.frombuffer(b'CORD1', dtype=np.uint8)
            line_buf[:, 40] = 10
            for i0 in range(0, n1, chunk):
                i1 = min(i0 + chunk, n1)
                sl = idx1[i0:i1]
                m = i1 - i0
                lb = line_buf[:m]
                lb[:, 5] = self.coord_type[sl].astype('S1').view(np.uint8)
                lb[:, 8:16] = array_int_8_ascii(self.coord_id[sl])
                nodes_sub = self.nodes[sl]
                lb[:, 16:24] = array_int_8_ascii(nodes_sub[:, 0])
                lb[:, 24:32] = array_int_8_ascii(nodes_sub[:, 1])
                lb[:, 32:40] = array_int_8_ascii(nodes_sub[:, 2])
                bdf_file.write(lb.tobytes().decode('ascii'))

    def transform_force_local_to_global(self, force: np.ndarray, local_coord_id: int=0) -> np.ndarray:
        force2 = np.full(force.shape, np.nan, dtype=force.dtype)
        T = self.xyz_to_global_transform[local_coord_id]

        icid = self.index(local_coord_id).squeeze()
        coord_type = self.coord_type[icid]
        assert coord_type == 'R', coord_type
        #self.model.log.warning(f'force.shape={force.shape}')
        #self.model.log.warning(f'T.shape={T.shape}')
        for i, forcei in enumerate(force):
            force2[i, :] = forcei @ T # reversed?
        return force2

    def check_missing_ids(self, coord_id: np.ndarray):
        missing_coords = np.setdiff1d(coord_id, self.coord_id)
        if len(missing_coords):
            raise RuntimeError(f'coords={missing_coords} not found in {self.coord_id}')

    def transform_local_xyz_to_global_coords(self, xyz: np.ndarray, coord_id: np.ndarray) -> np.ndarray:
        """takes a consistent set of xyz and cd values and transforms them"""
        self.check_missing_ids(coord_id)
        xyz2 = np.zeros(xyz.shape, dtype=xyz.dtype)
        for i, xyzi, cid in zip(count(), xyz, coord_id):
            xyz2[i, :] = self.transform_local_xyz_to_global(xyzi, cid)
        return xyz2

    def transform_xyz_to_global_assuming_rectangular(self, xyz: np.ndarray) -> np.ndarray:
        assert len(xyz) == len(self.coord_id)
        xform = self.T
        xyz2 = np.einsum('ni,nij->nj', xyz, xform)
        assert xyz.shape == xyz2.shape, (xyz.shape, xyz2.shape)
        return xyz2

    def transform_cd_vector_to_global(self, vector: np.ndarray,
                                      coord_id: np.ndarray,
                                      xyz_cid0: np.ndarray) -> np.ndarray:
        """
        Transforms vectors defined in displacement (CD) frames at points
        to the basic frame.  This is used by CBAR/CBEAM/CBUSH/CGAP
        orientation vectors (x) and CBAR/CBEAM offsets (wa/wb).

        Parameters
        ----------
        vector : (n, 3) float ndarray
            the vector components in the CD frame at each point
        coord_id : (n, ) int ndarray
            the CD frame of each point
        xyz_cid0 : (n, 3) float ndarray
            the points (e.g., GA) in the basic frame

        Returns
        -------
        vector : (n, 3) float ndarray
            the vectors in the basic frame

        Notes
        -----
        For a cylindrical/spherical frame, the components are along the
        local (r, theta, z) / (r, theta, phi) unit vectors at the point,
        not the frame's fixed xyz axes (verified with NX Nastran 2412
        for CBAR/CBEAM x/wa/wb and CBUSH x, including frames nested
        2 levels deep).  A point on the cylindrical axis (or spherical
        origin) uses theta=0 (and phi=0).
        """
        self.check_missing_ids(coord_id)
        vector = np.asarray(vector, dtype=self.model.fdtype)
        icoord = np.searchsorted(self.coord_id, coord_id)
        T = self.T[icoord, :, :]  # rows are i, j, k
        coord_type = self.coord_type[icoord]

        # vector in the coord's local rectangular axes
        vector_local = vector.copy()
        is_cyl = (coord_type == 'C')
        is_sph = (coord_type == 'S')
        if np.any(is_cyl | is_sph):
            dxyz = xyz_cid0 - self.origin[icoord, :]
            xyz_local = np.einsum('nij,nj->ni', T, dxyz)
            x, y, z = xyz_local[:, 0], xyz_local[:, 1], xyz_local[:, 2]
            phi_xy = np.arctan2(y, x)
            if np.any(is_cyl):
                xform = cylindrical_rotation_matrix(phi_xy[is_cyl])
                vector_local[is_cyl, :] = np.einsum('nij,nj->ni', xform, vector[is_cyl, :])
            if np.any(is_sph):
                r = np.linalg.norm(xyz_local[is_sph, :], axis=1)
                ratio = np.divide(z[is_sph], r, out=np.ones(len(r)), where=(r > 0.))
                theta = np.arccos(np.clip(ratio, -1., 1.))
                xform = spherical_rotation_matrix(theta, phi_xy[is_sph])
                vector_local[is_sph, :] = np.einsum('nij,nj->ni', xform, vector[is_sph, :])
        vector_global = np.einsum('ni,nij->nj', vector_local, T)
        return vector_global

    def transform_node_to_local_xyz(self, node_id: np.ndarray, cid: int) -> np.ndarray:
        xyz_cid0 = self.transform_node_to_global_xyz(node_id)
        #beta = self.xyz_to_global_transform[cid]
        xyz_cid = self.model.coord.transform_global_xyz_to_local_coord_id(xyz_cid0, cid)
        return xyz_cid

    def transform_node_to_global_xyz(self, node_id: np.ndarray) -> np.ndarray:
        grid = self.model.grid
        grid2 = grid.slice_card_by_node_id(node_id, sort_ids=False)
        xyz_cid0 = grid2.xyz_cid0()
        return xyz_cid0

    def transform_offset_xyz_to_global_xyz(self, xyz: np.ndarray, coord_id: np.ndarray) -> np.ndarray:
        self.check_missing_ids(coord_id)

        icoord = np.searchsorted(self.coord_id, coord_id)
        origin = self.origin[icoord, :]

        T = self.T[icoord, :, :]
        xyz2 = np.einsum('ni,nij->nj', xyz, T)
        assert xyz2.shape == xyz.shape

        xyz2 += origin
        assert xyz2.shape == xyz.shape
        #xyz2 = xyz @ T + origin
        return xyz2

    def transform_node_to_local_coord_id(self, node_id: np.ndarray,
                                         local_coord_id: int) -> np.ndarray:
        # transform_node_to_local_xyz
        # transform_node_to_local_coord_id
        ## TODO: this is redundant
        grid2 = self.model.grid.slice_card_by_node_id(node_id, sort_ids=False)
        xyz_cid0 = grid2.xyz_cid0()
        xyz_cid = self.transform_global_xyz_to_local_coord_id(xyz_cid0, local_coord_id)
        return xyz_cid

    def transform_local_xyz_to_global(self,
                                      xyz_cid: np.ndarray,
                                      local_coord_id: int) -> np.ndarray:
        """transforms a series of xyz values from cid=local to cid=0"""
        xyz_cid = np.atleast_2d(xyz_cid)
        assert isinstance(local_coord_id, integer_types), local_coord_id
        if local_coord_id == 0:
            return xyz_cid.copy()

        if local_coord_id not in self.coord_id:
            raise KeyError(f'local_coord_id={local_coord_id} cannot be found')
        icid = self.index(local_coord_id).squeeze()
        if not self.coord_id[icid] == local_coord_id:
            raise KeyError(f'icid={icid} local_coord_id={local_coord_id} actual={self.coord_id[icid]}\n'
                           f'coords={self.coord_id}')
        xyz_cid0 = self._transform_local_xyz_to_global(xyz_cid, local_coord_id, icid)
        return xyz_cid0

    def _transform_local_xyz_to_global(self,
                                       xyz_cid: np.ndarray,
                                       rid: int,
                                       ilocal_coord_id: int) -> np.ndarray:
        """transforms a series of xyz values in local_coord_id"""
        xyz_cid = np.atleast_2d(xyz_cid)
        origin = self.origin[ilocal_coord_id, :]
        beta = self.T[ilocal_coord_id, :, :]
        assert np.all(np.isfinite(origin)), origin
        assert np.all(np.isfinite(beta)), beta
        coord_type = self.coord_type[ilocal_coord_id]
        if coord_type == 'R':
            xyz_cidr = xyz_cid
        elif coord_type == 'C':
            xyz_cidr = cylindrical_to_rectangular(xyz_cid)
        elif coord_type == 'S':
            xyz_cidr = spherical_to_rectangular(xyz_cid)
        else:
            raise NotImplementedError(coord_type)

        xyz_cid0 = xyz_cidr @ beta + origin
        return xyz_cid0

    def transform_global_xyz_to_local_and_rect_coord_id(
            self, xyz_cid0: np.ndarray, local_coord_id: int,
    ) -> tuple[np.ndarray, np.ndarray, str, str]:
        """
        Transforms basic (cid=0) xyz coordinates to ``local_coord_id``.

        Returns
        -------
        xyz_cid : (n, 3) float ndarray
            Native components in ``local_coord_id``:
            - R: (x, y, z)
            - C: (R, theta_deg, z)
            - S: (rho, theta_deg, phi_deg)
        xyz_rect : (n, 3) float ndarray
            Rectangular (x, y, z) relative to the coord origin along its axes.
        card_type : str
            e.g. 'CORD2R', 'CORD2C', 'CORD1S'
        coord_type : str
            'R', 'C', or 'S'
        """
        xyz_cid0 = np.atleast_2d(np.asarray(xyz_cid0, dtype=self.model.fdtype))
        if local_coord_id not in self.xyz_to_global_transform:
            raise KeyError(f'coord={local_coord_id} not found; coords={self.coord_id.tolist()}')
        Ti = self.xyz_to_global_transform[local_coord_id]
        assert Ti.shape == (3, 3), Ti.shape
        T = Ti.T

        icid = int(np.asarray(self.index(local_coord_id)).squeeze())
        assert self.coord_id[icid] == local_coord_id
        origin = self.origin[icid, :]

        xyz_local = xyz_cid0 - origin
        assert xyz_local.shape == xyz_cid0.shape
        xyz_rect = xyz_local @ T

        coord_type = str(self.coord_type[icid])
        card_type = f'CORD{int(self.icoord[icid])}{coord_type}'
        if coord_type == 'R':
            xyz_cid = xyz_rect
        elif coord_type == 'C':
            xyz_cid = xyz_to_rtz_array(xyz_rect)
        elif coord_type == 'S':
            xyz_cid = xyz_to_rtp_array(xyz_rect)
        else:
            raise NotImplementedError(coord_type)
        return xyz_cid, xyz_rect, card_type, coord_type

    def transform_global_xyz_to_local_coord_id(self, xyz_cid0: np.ndarray, local_coord_id: int) -> np.ndarray:
        xyz_cid, _xyz_rect, _card_type, _coord_type = (
            self.transform_global_xyz_to_local_and_rect_coord_id(xyz_cid0, local_coord_id))
        return xyz_cid

    def equivalence_nodes(self, nid_old_to_new: dict[int, int]) -> None:
        """helper for bdf_equivalence_nodes"""
        nodes = self.nodes.ravel()
        for i, nid1 in enumerate(nodes):
            nid2 = nid_old_to_new.get(nid1, nid1)
            nodes[i] = nid2

def axes_to_coord_vectors(origin, zaxis, xzplane, msg: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    kaxis = zaxis - origin
    ik = xzplane - origin

    knorm = np.linalg.norm(kaxis)
    if knorm == 0.:
        msg2 = (
            f'Cannot normalize k axis; {msg}\n'
            f'origin={origin}\n'
            f'zaxis={zaxis}\n'
            f'kaxis={kaxis}\n'
        )
        raise RuntimeError(msg2)
    kaxis /= knorm

     #j = k x i
    jaxis = np.cross(kaxis, ik)
    jnorm = np.linalg.norm(jaxis)
    if jnorm == 0.:
        msg2 = (
            f'Cannot normalize j axis; {msg}\n'
            f'origin={origin}\n'
            f'zaxis={zaxis}\n'
            f'kaxis={kaxis}\n'
            f'jaxis={jaxis}\n'
        )
        raise RuntimeError(msg2)
    assert jnorm > 0., jnorm
    jaxis /= jnorm

    iaxis = np.cross(jaxis, kaxis)
    return iaxis, jaxis, kaxis

#def _parse_cord1x(card: BDFCard) -> tuple[int, int, int, int]:
    #cid = integer(card, 1, 'cid')
    #return cid, grid_origin, grid_zaxis, grid_xzplane

def _parse_cord2x(model: BDF,
                  card: BDFCard,
                  card_type: str) -> tuple[int, int,
                                           np.ndarray, np.ndarray, np.ndarray]:
    fdouble_or_blank = double_or_blank if model.is_strict_card_parser else force_double_or_blank

    cid = integer(card, 1, 'cid')

    #: reference coordinate system ID
    rid = integer_or_blank(card, 2, 'rid', default=0)

    #: origin in a point relative to the rid coordinate system
    origin = np.array([fdouble_or_blank(card, 3, 'e1x', default=0.0),
                       fdouble_or_blank(card, 4, 'e1y', default=0.0),
                       fdouble_or_blank(card, 5, 'e1z', default=0.0)],
                      dtype='float64')
    #: z-axis in a point relative to the rid coordinate system
    zaxis = np.array([fdouble_or_blank(card, 6, 'e2x', default=0.0),
                      fdouble_or_blank(card, 7, 'e2y', default=0.0),
                      fdouble_or_blank(card, 8, 'e2z', default=0.0)],
                     dtype='float64')
    #: a point on the xz-plane relative to the rid coordinate system
    xzplane = np.array([fdouble_or_blank(card, 9, 'e3x', default=0.0),
                        fdouble_or_blank(card, 10, 'e3y', default=0.0),
                        fdouble_or_blank(card, 11, 'e3z', default=0.0)],
                       dtype='float64')
    assert len(card) <= 12, f'len({card_type} card) = {len(card):d}\ncard={card}'
    return cid, rid, origin, zaxis, xzplane

def _default_cord2_axes(origin: np.ndarray | list[float],
                        zaxis: np.ndarray | list[float],
                        xzplane: np.ndarray | list[float]) -> tuple[np.ndarray | list[float],
                                                                    np.ndarray | list[float],
                                                                    np.ndarray | list[float]]:
    if origin is None:
        origin = np.array([0., 0., 0.], dtype='float64')
    if zaxis is None:
        zaxis = np.array([0., 0., 1.], dtype='float64')
    if xzplane is None:
        xzplane = np.array([1., 0., 0.], dtype='float64')
    return origin, zaxis, xzplane


class MATCID(VectorizedBaseCard):
    """
    Material Coordinate System for Solid Elements

    Format (alternative 1):
        +--------+-------+--------+-------+-------+------+------+------+------+
        |   1    |   2   |    3   |  4    |  5    |  6   |  7   |   8  |  9   |
        +========+=======+========+=======+=======+======+======+======+======+
        | MATCID |  CID  | EID1   | EID2  | EID3  | EID4 | EID5 | EID6 | EID7 |
        +--------+-------+--------+-------+-------+------+------+------+------+
        |        | EID8  | EID9   | -etc- |       |      |      |      |      |
        +--------+-------+--------+-------+-------+------+------+------+------+

    Format (alternative 2):
        +--------+-------+--------+--------+------+------+------+------+------+
        | MATCID |  CID  | EID1   | "THRU" | EID2 |      |      |      |      |
        +--------+-------+--------+--------+------+------+------+------+------+

    Format (alternative 3):
        +--------+-------+--------+--------+-------+------+------+------+------+
        | MATCID |  CID  | EID1   | "THRU" | EID2  | "BY" |  N   |      |      |
        +--------+-------+--------+--------+-------+------+------+------+------+

    Format (alternative 4):
        +--------+-------+--------+-------+-------+------+------+------+------+
        | MATCID |  CID  | "ALL"  |       |       |      |      |      |      |
        +--------+-------+--------+-------+-------+------+------+------+------+
    """
    _id_name = 'coord_id'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.coord_id = np.array([], dtype='int32')
        self.start = np.array([], dtype='int32')
        self.end = np.array([], dtype='int32')
        self.by = np.array([], dtype='int32')
        self.is_all = np.array([], dtype='bool')
        self.nelement = np.array([], dtype='int32')
        self.element_id = np.array([], dtype='int32')

    def add(self, cid: int,
            eids=None,
            start: int | None=None,
            end: int | None=None,
            by: int | None=1,
            ifile: int=0, comment: str='') -> int:
        """Creates a MATCID card"""
        is_all = False
        if eids is not None:
            eids_list = [int(eid) for eid in eids]
            start_i = -1
            end_i = -1
            by_i = 1
        else:
            eids_list = []
            if start == 1 and end == -1 and (by is None or by == 1):
                is_all = True
                start_i = 1
                end_i = -1
                by_i = 1
            else:
                assert isinstance(start, integer_types) and isinstance(end, integer_types), (
                    f'MATCID cid={cid}: start={start}, end={end}, by={by}')
                start_i = int(start)
                end_i = int(end)
                by_i = 1 if by is None else int(by)
        self.cards.append((cid, eids_list, start_i, end_i, by_i, is_all, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """Adds a MATCID card from ``BDF.add_card(...)``"""
        cid = integer(card, 1, 'cid')
        field2 = integer_or_string(card, 2, 'ALL/eid1')
        if field2 == 'ALL':
            self.cards.append((cid, [], 1, -1, 1, True, ifile, comment))
            self.n += 1
            return self.n - 1

        assert isinstance(field2, integer_types) and field2 > 0, f'MATCID field2={field2!r}'
        n_fields = len(card)
        if n_fields == 3:
            self.cards.append((cid, [int(field2)], -1, -1, 1, False, ifile, comment))
            self.n += 1
            return self.n - 1

        thru_eid2 = integer_or_string(card, 3, 'THRU/eid2')
        if isinstance(thru_eid2, str):
            assert thru_eid2 == 'THRU', f'MATCID thru_eid2={thru_eid2!r}'
            start = integer(card, 2, 'start')
            end = integer(card, 4, 'end')
            assert end >= start, f'MATCID start={start}, end={end}'
            by = 1
            if n_fields > 5:
                by_str = integer_or_string(card, 5, 'BY')
                assert by_str == 'BY', f'MATCID field5={by_str!r}'
                by = integer_or_blank(card, 6, 'by', default=1)
                assert by > 0, f'MATCID by={by}'
            self.cards.append((cid, [], start, end, by, False, ifile, comment))
        else:
            eids = [integer(card, i, f'eid{i - 1}') for i in range(2, n_fields)
                    if card.field(i) is not None]
            self.cards.append((cid, eids, -1, -1, 1, False, ifile, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        coord_id = np.zeros(ncards, dtype=idtype)
        start = np.full(ncards, -1, dtype=idtype)
        end = np.full(ncards, -1, dtype=idtype)
        by = np.ones(ncards, dtype=idtype)
        is_all = np.zeros(ncards, dtype='bool')
        nelement = np.zeros(ncards, dtype='int32')
        eids_list: list[int] = []
        comment = {}

        for icard, card in enumerate(self.cards):
            (cid, eidsi, starti, endi, byi, is_alli, ifilei, commenti) = card
            ifile[icard] = ifilei
            coord_id[icard] = cid
            start[icard] = starti
            end[icard] = endi
            by[icard] = byi
            is_all[icard] = is_alli
            nelement[icard] = len(eidsi)
            eids_list.extend(eidsi)
            if commenti:
                comment[icard] = commenti

        element_id = np.array(eids_list, dtype=idtype)
        self._save(coord_id, start, end, by, is_all, nelement, element_id,
                   ifile=ifile, comment=comment)
        self.cards = []

    def _save(self, coord_id: np.ndarray,
              start: np.ndarray, end: np.ndarray, by: np.ndarray,
              is_all: np.ndarray,
              nelement: np.ndarray, element_id: np.ndarray,
              ifile=None, comment=None) -> None:
        ncards = len(coord_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.coord_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            coord_id = np.hstack([self.coord_id, coord_id])
            start = np.hstack([self.start, start])
            end = np.hstack([self.end, end])
            by = np.hstack([self.by, by])
            is_all = np.hstack([self.is_all, is_all])
            nelement = np.hstack([self.nelement, nelement])
            element_id = np.hstack([self.element_id, element_id])
        save_ifile_comment(self, ifile, comment)
        self.coord_id = coord_id
        self.start = start
        self.end = end
        self.by = by
        self.is_all = is_all
        self.nelement = nelement
        self.element_id = element_id
        self.n = len(coord_id)

    @property
    def ielement(self) -> np.ndarray:
        return make_idim(self.n, self.nelement)

    def __apply_slice__(self, card: MATCID, i: np.ndarray) -> None:
        self._slice_comment(card, i)
        card.n = len(i)
        card.ifile = self.ifile[i]
        card.coord_id = self.coord_id[i]
        card.start = self.start[i]
        card.end = self.end[i]
        card.by = self.by[i]
        card.is_all = self.is_all[i]
        card.nelement = self.nelement[i]
        card.element_id = hslice_by_idim(i, self.ielement, self.element_id)

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['coord_id'].append(self.coord_id)
        if len(self.element_id):
            used_dict['element_id'].append(self.element_id)

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        cids = self.model.coord.coord_id
        geom_check(self, missing, coord=(cids, self.coord_id))

    @property
    def max_id(self) -> int:
        vals = [self.coord_id.max(), self.start.max(), self.end.max(), self.by.max()]
        if len(self.element_id):
            vals.append(self.element_id.max())
        return max(vals)

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for cid, start, end, by, is_all, (ie0, ie1) in zip(
                self.coord_id, self.start, self.end, self.by, self.is_all, self.ielement):
            if is_all:
                list_fields = ['MATCID', int(cid), 'ALL']
            elif ie1 > ie0:
                list_fields = ['MATCID', int(cid)] + self.element_id[ie0:ie1].tolist()
            else:
                list_fields = ['MATCID', int(cid), int(start), 'THRU', int(end)]
                if by != 1:
                    list_fields.extend(['BY', int(by)])
            bdf_file.write(print_card(list_fields))
        return
