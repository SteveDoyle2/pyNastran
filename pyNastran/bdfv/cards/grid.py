from __future__ import annotations
from io import StringIO
from itertools import zip_longest
from collections import Counter, defaultdict
from typing import Callable, Optional, Any, TYPE_CHECKING
import numpy as np
from pyNastran.bdf.field_writer_8 import (
    set_blank_if_default, print_card_8, array_float_8_ascii)
from pyNastran.bdf.field_writer_16 import print_scientific_16
from pyNastran.bdf.field_writer_double import print_scientific_double
from pyNastran.bdf.cards.nodes import compress_xpoints
from pyNastran.utils.numpy_utils import integer_types
from pyNastran.bdf.cards.base_card import BaseCard, expand_thru, _format_comment
from pyNastran.bdf.bdf_interface.assign_type import (
    integer, integer_or_blank, double_or_blank, doubles_or_blank, components_or_blank,
    integers_or_strings, blank)
from pyNastran.bdf.bdf_interface.assign_type_force import (
    lax_double_or_blank) # force_double_or_blank,

#from pyNastran.bdfv.bdf_interface.geom_check import geom_check
from pyNastran.bdfv.cards.write_utils import (
    array_str, array_float, array_default_int, array_int_8_ascii,
    array_int_16_ascii, array_float_16_ascii)
from pyNastran.bdfv.cards.base_card import (
    VectorizedBaseCard, parse_check, sort_duplicates, save_ifile_comment)
from pyNastran.bdfv.cards.write_utils import get_print_card_size, update_field_size
from pyNastran.bdfv.bdf_interface.geom_check import geom_check

from pyNastran.femutils.coord_transforms import (
    xyz_to_rtz_array,
    xyz_to_rtp_array, # xyz to xxx transforms
    rtz_to_xyz_array as cylindrical_to_rectangular,
    rtp_to_xyz_array as spherical_to_rectangular, # xxx to xyz transforms
    #rtz_to_rtp_array, rtp_to_rtz_array, # rtp/rtz and rtz/rtp transforms
)

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdfv.bdf import BDF
    from pyNastran.bdfv.types import TextIOLike
    from pyNastran.bdf.bdf_interface.bdf_card import BDFCard


class XPOINT(VectorizedBaseCard):
    """
    +--------+-----+------+-----+-----+-----+-----+-----+-----+
    |   1    |  2  |  3   |  4  |  5  |  6  |  7  |  8  |  9  |
    +========+=====+======+=====+=====+=====+=====+=====+=====+
    | SPOINT | ID1 | THRU | ID2 |     |     |     |     |     |
    +--------+-----+------+-----+-----+-----+-----+-----+-----+
    | SPOINT | ID1 | ID1  | ID3 | ID4 | ID5 | ID6 | ID7 | ID8 |
    +--------+-----+------+-----+-----+-----+-----+-----+-----+
    |        | ID8 | etc. |     |     |     |     |     |     |
    +--------+-----+------+-----+-----+-----+-----+-----+-----+

    """
    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.ids = np.array([], dtype=self.model.idtype)

    def add(self, ids: np.ndarray, comment: str='') -> int:
        if isinstance(ids, integer_types):
            ids = [ids]
        self.cards.append((ids, comment))
        self.n += len(ids)
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        if self.debug:
            self.model.log.debug(f'adding card {card}')

        ids = integers_or_strings(card, 1, len(card), 'ID%d')
        self.cards.append((ids, comment))
        self.n += len(ids)
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        idtype = self.model.idtype
        if self.debug:
            self.model.log.debug(f'parse {self.type}')

        ids = []
        for icard, (idsi, comment) in enumerate(self.cards):
            idsi2 = expand_thru(idsi)
            assert min(idsi2) > 0, idsi
            ids.extend(idsi2)
            self.comment[icard] = comment

        try:
            self.ids = np.array(ids, dtype=idtype)
        except OverflowError:
            self.ids = np.array(ids, dtype='int64')
        self._sort()
        self.cards = []

    def _sort(self) -> None:
        iarg = np.argsort(self.ids)
        uarg = np.unique(iarg)
        #nvalues = len(self.node_id)
        if not np.array_equal(uarg, iarg):
            self.ids = self.ids[iarg]

    def __apply_slice__(self, xpoint: XPOINT, i: np.ndarray) -> None:
        xpoint.ids = self.ids[i]
        xpoint.n = len(i)

    def geom_check(self, missing: dict[str, np.ndarray]):
        bad_ids = self.ids[self.ids <= 0]
        assert self.ids.min() > 0, bad_ids

    @property
    def max_id(self) -> int:
        return self.ids.max()

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        assert self.ids.min() > 0, self.ids[self.ids <= 0]
        print_card, size = get_print_card_size(size, self.max_id)

        #node_id = array_str(self.node_id, size=8)
        lists_fields = compress_xpoints(self.type, self.ids)
        for fields in lists_fields:
            msg = print_card(fields)
            bdf_file.write(msg)
        return

class SPOINT(XPOINT):
    _id_name = 'spoint_id'
    @property
    def spoint_id(self):
        return self.ids
    @spoint_id.setter
    def spoint_id(self, spoint_id: np.ndarray):
        self.ids = spoint_id

    #def slice_card(self, i: np.ndarray) -> SPOINT:
        #"""uses a node_index to extract SPOINTs"""
        #assert len(self.ids) > 0, self.ids
        #i = np.atleast_1d(np.asarray(i, dtype=self.ids.dtype))
        #i.sort()
        #spoint = SPOINT(self.model)
        #spoint.n = len(i)
        #spoint.ids = self.ids[i]
        #return spoint

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        pass
    def remove_unused(self, used_dict: [dict[str, np.ndarray]]) -> int:
        spoint_id = used_dict['spoint_id']
        return 0


class EPOINT(XPOINT):
    _id_name = 'epoint_id'
    @property
    def epoint_id(self) -> np.ndarray:
        return self.ids
    @epoint_id.setter
    def epoint_id(self, epoint_id: np.ndarray):
        self.ids = epoint_id

    #def slice_card(self, i: np.ndarray) -> EPOINT:
        #"""uses a node_index to extract SPOINTs"""
        #assert len(self.ids) > 0, self.ids
        #i = np.atleast_1d(np.asarray(i, dtype=self.ids.dtype))
        #i.sort()
        #epoint = EPOINT(self.model)
        #epoint.n = len(i)
        #epoint.ids = self.ids[i]
        #return epoint

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        """no references"""
        pass


class GRDSET(BaseCard):
    """
    Defines default options for fields 3, 7, 8, and 9 of all GRID entries.

    +--------+-----+----+----+----+----+----+----+------+
    |    1   |  2  | 3  | 4  | 5  | 6  |  7 | 8  |  9   |
    +========+=====+====+====+====+====+====+====+======+
    | GRDSET |     | CP |    |    |    | CD | PS | SEID |
    +--------+-----+----+----+----+----+----+----+------+

    """
    type = 'GRDSET'

    #: allows the get_field method and update_field methods to be used
    _field_map = {2:'cp', 6:'cd', 7:'ps', 8:'seid'}

    @classmethod
    def _init_from_empty(cls):
        cp = 0
        cd = 1
        ps = 0
        seid = 0
        return GRDSET(cp, cd, ps, seid, comment='')

    def __init__(self, cp: int=0, cd: int=0, ps: int=0, seid: int=0,
                 ifile: int=0, comment: str=''):
        """
        Creates the GRDSET card

        Parameters
        ----------
        cp : int; default=0
            the xyz coordinate frame
        cd : int; default=0
            the analysis coordinate frame
        ps : int; default=0
            Additional SPCs in the analysis coordinate frame (e.g. 123).
            This corresponds to DOF set ``SG``.
        seid : int; default=0
            superelement id
            TODO: how is this used by Nastran???
        comment : str; default=''
            a comment for the card

        """
        if comment:
            self.comment = comment
        self.ifile = ifile

        #: Output Coordinate System
        self.cp = cp

        #: Analysis coordinate system
        self.cd = cd

        #: Default SPC constraint on undefined nodes
        self.ps = ps

        #: Superelement ID
        self.seid = seid

    @classmethod
    def add_card(cls, card: BDFCard, ifile: int=0, comment: str=''):
        """
        Adds a GRDSET card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        #: Grid point coordinate system
        blank(card, 1, 'blank')

        cp = integer_or_blank(card, 2, 'cp', default=0)
        blank(card, 3, 'blank')
        blank(card, 4, 'blank')
        blank(card, 5, 'blank')
        cd = integer_or_blank(card, 6, 'cd', default=0)

        ps = integer_or_blank(card, 7, 'ps', default=0)
        seid = integer_or_blank(card, 8, 'seid', default=0)
        assert len(card) <= 9, f'len(GRDSET card) = {len(card):d}\ncard={card}'
        return GRDSET(cp, cd, ps, seid, ifile=ifile, comment=comment)

    def _verify(self, xref):
        """
        Verifies all methods for this object work

        Parameters
        ----------
        xref: bool
            has this model been cross referenced

        """
        assert isinstance(self.cp, integer_types), 'cp=%r' % self.cp
        assert isinstance(self.cd, integer_types), 'cd=%r' % self.cd
        assert isinstance(self.ps, integer_types), 'ps=%r' % self.ps
        assert isinstance(self.seid, integer_types), 'seid=%r' % self.seid

    def raw_fields(self) -> list[Any]:
        list_fields = ['GRDSET', None, self.cp, None, None, None,
                       self.cd, self.ps, self.seid]
        return list_fields

    def write(self, size: int=8):
        cp = set_blank_if_default(self.cp, 0)
        cd = set_blank_if_default(self.cd, 0)
        ps = set_blank_if_default(self.ps, 0)
        seid = set_blank_if_default(self.SEid(), 0)
        list_fields = ['GRDSET', None, cp, None, None, None, cd, ps, seid]
        return self.comment + print_card_8(list_fields)


class GRID(VectorizedBaseCard):
    _id_name = 'node_id'
    _show_attributes = ['node_id', 'xyz', 'cp', 'cd', 'ps', 'seid']
    #_remove_attributes = ['_xyz_cid0']
    def __init__(self, model: BDF):
        super().__init__(model)
        self._is_sorted = False
        self.clear()

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        idtype = self.model.idtype
        fdtype = self.model.fdtype
        self.node_id = np.array([], dtype=idtype)
        self.cp = np.array([], dtype=idtype)
        self.cd = np.array([], dtype=idtype)
        self.ps = np.array([], dtype=idtype)
        self.seid = np.array([], dtype=idtype)
        self.xyz = np.zeros((0, 3), dtype=fdtype)
        self._xyz_cid0 = np.zeros((0, 3), dtype=fdtype)

    def write_h5(self, h5file, node_group,
                 write_ifile: bool=False, write_comments: bool=False):
        ngrid = len(self)
        if ngrid == 0:
            return
        from tables import Int64Col, Float64Col
        from pyNastran.bdfv.bdf_interface.h5_pytables.utils import (
            add_optional_h5_columns, fill_optional_h5_columns)
        h5_dict = {
            'ID': Int64Col(pos=0),  # Signed 64-bit integer
            'CP': Int64Col(pos=1),  # Signed 64-bit integer
            'X': Float64Col(shape=(3,), pos=2),  # double (double-precision)
            'CD': Int64Col(pos=3),  # Signed 64-bit integer
            'PS': Int64Col(pos=4),  # Signed 64-bit integer
            'SEID': Int64Col(pos=5),  # Signed 64-bit integer
            'DOMAIN_ID': Int64Col(pos=6),
        }
        ifile_arr, comments_bytes = add_optional_h5_columns(
            h5_dict, self, self.node_id,
            write_ifile=write_ifile, write_comments=write_comments,
        )
        table = h5file.create_table(node_group, 'GRID', h5_dict)
        arr = np.empty(ngrid, dtype=table.dtype)
        arr["ID"] = self.node_id
        arr["CP"] = self.cp
        arr["X"] = self.xyz
        arr["CD"] = self.cd
        arr["PS"] = self.ps
        arr["SEID"] = self.seid
        arr["DOMAIN_ID"] = np.ones(ngrid, dtype='int32')
        fill_optional_h5_columns(arr, ifile_arr, comments_bytes)
        table.append(arr)
        # table.flush()

    def add(self, nid: int, xyz: np.ndarray,
            cp: int=0, cd: int=0,
            ps: int=0, seid: int=0,
            ifile: int=0, comment: str='') -> int:
        ps = 0 if ps == '' else ps
        assert isinstance(ps, int), ps
        self.cards.append((nid, xyz, cp, cd, ps, seid, ifile, comment))
        if comment:
            self.comment[nid] = _format_comment(comment)
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        if self.debug:
            self.model.log.debug(f'adding card {card}')
        nfields = len(card)
        #: Node ID
        nid = integer(card, 1, 'nid')

        GRID_CP_DEFAULT = GRID_CD_DEFAULT = GRID_PS_DEFAULT = GRID_SEID_DEFAULT = -100
        GRID_PS_DEFAULT_STR = str(GRID_PS_DEFAULT)

        #: Grid point coordinate system
        cp = integer_or_blank(card, 2, 'cp', default=GRID_CP_DEFAULT)

        #: node location in local frame
        if self.model.is_strict_card_parser:
            xyz = doubles_or_blank(card, 3, 6, 'x%d', default=0.)
        else:
            xyz = [
                lax_double_or_blank(card, 3, 'x1', default=0.),
                lax_double_or_blank(card, 4, 'x2', default=0.),
                lax_double_or_blank(card, 5, 'x3', default=0.),
            ]

        if nfields > 6:
            #: Analysis coordinate system
            cd = integer_or_blank(card, 6, 'cd', default=GRID_CD_DEFAULT)

            #: SPC constraint
            ps_str = components_or_blank(card, 7, 'ps', default=GRID_PS_DEFAULT_STR)
            ps = int(ps_str)
            #u(integer_or_blank(card, 7, 'ps', ''))

            #: Superelement ID
            seid = integer_or_blank(card, 8, 'seid', default=GRID_SEID_DEFAULT)
            assert len(card) <= 9, f'len(GRID card) = {len(card):d}\ncard={card}'
        else:
            cd = GRID_CD_DEFAULT
            ps = GRID_PS_DEFAULT
            seid = GRID_SEID_DEFAULT
            assert len(card) >= 2, f'len(GRID card) = {len(card):d}\ncard={card}'
        self.cards.append((nid, xyz, cp, cd, ps, seid, ifile, comment))
        if comment:
            self.comment[nid] = comment
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        if self.debug:
            self.model.log.debug('parse GRID')

        idtype = self.model.idtype
        fdtype = self.model.fdtype
        try:
            node_id, cp, cd, xyz, ps, seid, ifile, comment = self._setup(
                ncards, self.cards, idtype, fdtype)
        except OverflowError:
            node_id, cp, cd, xyz, ps, seid, ifile, comment = self._setup(
                ncards, self.cards, 'int64', fdtype)

        self._save(node_id, cp, cd, xyz, ps, seid,
                   ifile=ifile, comment=comment)

        grdset = self.model.grdset
        if grdset is not None:
            cp_ = grdset.cp
            cd_ = grdset.cd
            ps_ = grdset.ps
            seid_ = grdset.seid
        else:
            cp_ = 0
            cd_ = 0
            ps_ = 0
            seid_ = 0

        GRID_CP_DEFAULT = GRID_CD_DEFAULT = GRID_PS_DEFAULT = GRID_SEID_DEFAULT = -100
        data_temp_default = [
            (self.cp, GRID_CP_DEFAULT, cp_),
            (self.cd, GRID_CD_DEFAULT, cd_),
            (self.ps, GRID_PS_DEFAULT, ps_),
            (self.seid, GRID_SEID_DEFAULT, seid_),
        ]
        for data, temp_value, default_value in data_temp_default:
            ibad = np.where(data == temp_value)[0]
            if len(ibad):
                data[ibad] = default_value

        assert self.cp.min() >= 0, self.cp.min()

        # -1 is for fluid
        # -3 is for ADAPT/PVAL/PINTS/SINT/GMBNDS
        assert self.cd.min() >= -3, self.cd.min()
        self.sort()
        icp0 = np.where(self.cp == 0)[0]
        self._xyz_cid0[icp0, :] = self.xyz[icp0, :]
        assert self.xyz.shape == self._xyz_cid0.shape
        self.cards = []

    def _setup(self, ncards: int, cards: list[Any],
               idtype: str, fdtype: str):
        ifile = np.zeros(ncards, dtype='int32')
        node_id = np.zeros(ncards, dtype=idtype)
        cp = np.zeros(ncards, dtype=idtype)
        cd = np.zeros(ncards, dtype=idtype)
        xyz = np.zeros((ncards, 3), dtype=fdtype)
        ps = np.zeros(ncards, dtype=idtype)
        seid = np.zeros(ncards, dtype=idtype)

        comment = {}
        for icard, card in enumerate(cards):
            (nidi, xyzi, cpi, cdi, psi, seidi, ifilei, commenti) = card
            ifile[icard] = ifilei
            node_id[icard] = nidi
            cp[icard] = cpi
            cd[icard] = cdi
            xyz[icard, :] = xyzi
            ps[icard] = psi
            seid[icard] = seidi
            if commenti:
                #comment[i] = commenti
                comment[nidi] = commenti
        return node_id, cp, cd, xyz, ps, seid, ifile, comment

    def _save(self,
              node_id: np.ndarray, cp: np.ndarray, cd: np.ndarray,
              xyz: np.ndarray, ps: np.ndarray, seid: np.ndarray,
              ifile=None, comment: Optional[dict[int, str]]=None) -> None:
        ncards = len(node_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        ncards_existing = len(self.node_id)

        _xyz_cid0 = np.full((ncards, 3), np.nan, dtype=xyz.dtype)
        if ncards_existing != 0:
            ifile = np.hstack([self.ifile, ifile])
            node_id = np.hstack([self.node_id, node_id])
            cp = np.hstack([self.cp, cp])
            cd = np.hstack([self.cd, cd])
            xyz = np.vstack([self.xyz, xyz])
            ps = np.hstack([self.ps, ps])
            seid = np.hstack([self.seid, seid])
            _xyz_cid0 = np.vstack([self._xyz_cid0, _xyz_cid0])

        save_ifile_comment(self, ifile, comment)
        self.node_id = node_id
        self.cp = cp
        self.cd = cd
        self.xyz = xyz
        self.ps = ps
        self.seid = seid
        self._xyz_cid0 = _xyz_cid0
        self.n = len(node_id)
        #self.sort()
        #self.cards = []

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        #used_dict['node_id'].append(self.node_id)
        used_dict['coord_id'].append(self.cp)
        # CD=-1 is a fluid (acoustic) grid, not a coordinate system
        used_dict['coord_id'].append(self.cd[self.cd != -1])

    def remove_unused(self, used_dict: dict[str, np.ndarray]) -> int:
        assert isinstance(used_dict['node_id'], np.ndarray), used_dict['node_id']
        assert isinstance(self.node_id, np.ndarray), self.node_id
        # used ids may include SPOINTs/EPOINTs and missing nodes
        node_id = np.intersect1d(used_dict['node_id'], self.node_id)
        ncards_removed = len(self.node_id) - len(node_id)
        nnew = self.n - ncards_removed
        if nnew == 0:
            self.clear()
            assert self.n == 0, self.n
        elif ncards_removed:
            self.slice_card_by_id_inplace(node_id)
        return ncards_removed

    def convert(self, xyz_scale: float=1., **kwargs):
        self._xyz_cid0 *= xyz_scale
        if self.cp.max() == 0:
            self.xyz *= xyz_scale
            return
        coords = self.model.coord.slice_card_by_id(self.cp)
        is_xyz = (coords.icoord == 2) & (coords.coord_type == 'R')
        is_rtz = (coords.icoord == 2) & (coords.coord_type == 'C')
        is_rtp = (coords.icoord == 2) & (coords.coord_type == 'S')
        self.xyz[is_xyz, :] *= xyz_scale # xyz
        self.xyz[is_rtz, 0] *= xyz_scale # R
        self.xyz[is_rtz, 2] *= xyz_scale # z
        self.xyz[is_rtp, 0] *= xyz_scale # rho

    def has_ps(self) -> bool:
        return self.n > 0 and self.ps.max() > 0

    def slice_card_by_node_id(self, node_id: np.ndarray, sort_ids: bool=False) -> GRID:
        """uses a node_ids to extract GRIDs"""
        inid = self.index(node_id)
        #assert len(self.node_id) > 0, self.node_id
        #i = np.searchsorted(self.node_id, node_id)
        grid = self.slice_card_by_index(inid, sort_index=sort_ids)
        return grid

    def slice_card_by_index(self, i: np.ndarray, sort_index: bool=False) -> GRID:
        """uses a node_index to extract GRIDs"""
        assert self.xyz.shape == self._xyz_cid0.shape
        assert len(self.node_id) > 0, self.node_id
        i = np.atleast_1d(np.asarray(i, dtype=self.node_id.dtype))
        if sort_index:
            i.sort()
        grid = GRID(self.model)
        self.__apply_slice__(grid, i)
        return grid

    def __apply_slice__(self, grid: GRID, i: np.ndarray) -> None:
        assert len(i), f'{self.type}.n={self.n}; i={i}'
        assert self.n > i.max(), f'{self.type}.n>i.max(); n={self.n}; i={i}'
        self._slice_comment(grid, i)
        grid.ifile = self.ifile[i]

        grid.n = len(i)
        grid._is_sorted = self._is_sorted
        grid.node_id = self.node_id[i]
        grid.cp = self.cp[i]
        grid.cd = self.cd[i]
        grid.ps = self.ps[i]
        grid.seid = self.seid[i]

        grid.xyz = self.xyz[i, :]
        grid._xyz_cid0 = self._xyz_cid0[i, :]
        assert grid.xyz.shape == grid._xyz_cid0.shape

    def get_cp_transform(self) -> dict[int, list[int]]:
        nid_cp_transform = defaultdict(list)
        icp = np.where(self.cp != 0)[0]
        for nid, cp in zip(self.node_id[icp], self.cp[icp]):
            nid_cp_transform[cp].append(nid)
        return dict(nid_cp_transform)

    def get_cd_transform(self) -> dict[int, list[int]]:
        nid_cd_transform = defaultdict(list)
        icd = np.where(self.cd != 0)[0]
        for nid, cd in zip(self.node_id[icd], self.cd[icd]):
            nid_cd_transform[cd].append(nid)
        return dict(nid_cd_transform)

    def get_nid_cp_cd_xyz_transforms(self):
        nnodes = len(self.node_id)
        nid_cp_cd = np.zeros((nnodes, 3), dtype=self.node_id.dtype)
        nid_cp_cd[:, 0] = self.node_id
        nid_cp_cd[:, 1] = self.cp
        nid_cp_cd[:, 2] = self.cd

        #for nid, node in sorted(model.nodes.items()):
            #cd = node.Cd()
            #cp = node.Cp()
            #nids_cp_transform[cp].append(nid)
            #nids_cd_transform[cd].append(nid)
            #nid_cp_cd[i, :] = [nid, cp, cd]
            #xyz_cp[i, :] = node.xyz
            #i += 1
        nids_cp_transform = self.get_cp_transform()
        nids_cd_transform = self.get_cd_transform()
        return nids_cp_transform, nids_cd_transform, nid_cp_cd, self.xyz

    @property
    def _coord_basic(self):
        coord_basic = self.cp.max() == 0 and self.cp.min() == 0 and self.cd.max() == 0 and self.cd.min() == 0
        return coord_basic

    @parse_check
    def write(self, size: int=8, is_double: bool=False,
              write_card_header: bool=False) -> str:
        stringio = StringIO()
        self.write_file(stringio, size=size, is_double=is_double, write_card_header=write_card_header)
        msg = stringio.getvalue()
        return msg

    @property
    def max_id(self) -> int:
        max_int = max(
            self.node_id.max(),
            self.cp.max(),
            self.cd.max(), )
        return max_int

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        size = update_field_size(self.max_id, size)
        if size == 8:
            self.write_file_8(bdf_file, write_card_header=write_card_header)
        elif is_double:
            self.write_file_double(bdf_file, write_card_header=write_card_header)
        else:
            self.write_file_16(bdf_file, write_card_header=write_card_header)
        return

    @parse_check
    def write_file_8(self, bdf_file: TextIOLike,
                     write_card_header: bool=False) -> None:
        coord_basic, extra_basic, is_basic = self._write_flags()
        has_comments = bool(self.comment)
        n = len(self.node_id)
        if n == 0:
            return
        if np.any(np.isnan(self.xyz)):
            raise RuntimeError('nans found')

        if not has_comments or self._is_writing_comments:
            chunk = 65_536
            width = 49 if is_basic else (57 if extra_basic else 73)
            line_buf = np.full((min(n, chunk), width), 32, dtype=np.uint8)
            line_buf[:, 0:4] = np.frombuffer(b'GRID', dtype=np.uint8)
            line_buf[:, width - 1] = 10  # '\n'
            for i0 in range(0, n, chunk):
                i1 = min(i0 + chunk, n)
                m = i1 - i0
                lb = line_buf[:m]
                lb[:, 8:16] = array_int_8_ascii(self.node_id[i0:i1])
                lb[:, 24:48] = array_float_8_ascii(self.xyz[i0:i1]).reshape(m, 24)
                if not is_basic:
                    lb[:, 16:24] = array_int_8_ascii(self.cp[i0:i1], default=0)
                    lb[:, 48:56] = array_int_8_ascii(self.cd[i0:i1], default=0)
                    if not extra_basic:
                        lb[:, 56:64] = array_int_8_ascii(self.ps[i0:i1], default=0)
                        lb[:, 64:72] = array_int_8_ascii(self.seid[i0:i1], default=0)
                bdf_file.write(lb.tobytes().decode('ascii'))
            return

        node_id_str = np.char.rjust(array_str(self.node_id, size=8), 8)
        xyzs = array_float(self.xyz, size=8, nan_check=False)

        if is_basic:
            nid_list = node_id_str.tolist()
            x_list = xyzs[:, 0].tolist()
            y_list = xyzs[:, 1].tolist()
            z_list = xyzs[:, 2].tolist()
            lines = []
            for nid, x, y, z in zip(nid_list, x_list, y_list, z_list):
                comment = self.comment.get(nid, '')
                if comment:
                    lines.append(comment)
                lines.append(f'GRID    {nid}        {x}{y}{z}\n')
            bdf_file.writelines(lines)
        elif extra_basic:  # cp=cd != 0, but seid=ps=0
            cps = np.char.rjust(array_default_int(self.cp, size=8, default=0), 8)
            cds = np.char.rjust(array_default_int(self.cd, size=8, default=0), 8)
            nid_list = node_id_str.tolist()
            cp_list = cps.tolist()
            cd_list = cds.tolist()
            x_list = xyzs[:, 0].tolist()
            y_list = xyzs[:, 1].tolist()
            z_list = xyzs[:, 2].tolist()
            lines = []
            for nid, cp, cd, x, y, z in zip(nid_list, cp_list, cd_list, x_list, y_list, z_list):
                comment = self.comment.get(nid, '')
                if comment:
                    lines.append(comment)
                lines.append(f'GRID    {nid}{cp}{x}{y}{z}{cd}\n')
            bdf_file.writelines(lines)
        else:
            # ps=seid != 0
            cps = np.char.rjust(array_default_int(self.cp, size=8, default=0), 8)
            cds = np.char.rjust(array_default_int(self.cd, size=8, default=0), 8)
            pss = np.char.rjust(array_default_int(self.ps, size=8, default=0), 8)
            seids = np.char.rjust(array_default_int(self.seid, size=8, default=0), 8)
            nid_list = node_id_str.tolist()
            cp_list = cps.tolist()
            cd_list = cds.tolist()
            ps_list = pss.tolist()
            seid_list = seids.tolist()
            x_list = xyzs[:, 0].tolist()
            y_list = xyzs[:, 1].tolist()
            z_list = xyzs[:, 2].tolist()
            lines = []
            for nid, cp, cd, x, y, z, ps, seid in zip(
                    nid_list, cp_list, cd_list, x_list, y_list, z_list, ps_list, seid_list):
                comment = self.comment.get(nid, '')
                if comment:
                    lines.append(comment)
                lines.append(f'GRID    {nid}{cp}{x}{y}{z}{cd}{ps}{seid}\n')
            bdf_file.writelines(lines)
        return

    def _write_flags(self):
        coord_basic = self._coord_basic
        extra_basic = self.ps.max() == 0 and self.ps.min() == 0 and self.seid.max() == self.seid.min()
        is_basic = coord_basic and extra_basic
        return coord_basic, extra_basic, is_basic

    @parse_check
    def write_file_16(self, bdf_file: TextIOLike,
                      write_card_header: bool=False) -> None:
        return _write_grid_large(self, bdf_file, print_scientific_16,
                                 is_double=False, write_card_header=write_card_header)

    @parse_check
    def write_file_double(self, bdf_file: TextIOLike,
                          write_card_header: bool=False) -> None:
        return _write_grid_large(self, bdf_file, print_scientific_double,
                                 is_double=True, write_card_header=write_card_header)

    def sort2(self) -> None:  #  pragma: no cover
        r"""
        test_bdfv C:\MSC.Software\msc_nastran_docs_2020\tpl6\avl\ship_hull103.dat --skip_mass --skip_nominal

        large problem, but it's tricky...
        """
        # get the sort index
        ids = self.node_id

        isort = np.argsort(ids)
        #iarg_array = np.arange(len(iarg), dtype='int32')

        counter_counts = np.array(list(Counter(ids).values()))
        idup = np.where(counter_counts > 1)[0]

        ids_sorted = ids[isort]
        uids_sorted, iinv, counts = np.unique(ids, return_inverse=True, return_counts=True)

        if len(ids) == len(uids_sorted):
            # no duplicate nodes
            self.__apply_slice__(self, isort)
        else:
            # duplicate nodes
            iunique = np.where(counts==1)[0]
            iduplicate = np.where(counts>1)[0]

            dnode = ids_sorted[1:] - ids_sorted[:-1]
            np.ma.count()
        self._is_sorted = True

    def sort(self) -> None:
        """sorts the card by node_id"""
        sort_duplicates(self)
        self._is_sorted = True

    #def get_global_position_by_node_id(self, nids: np.ndarray) -> np.ndarray:
        #xyz_cid0 = self.xyz_cid0()
        #inid = np.searchsorted(self.node_id, nids)
        #return xyz_cid0[inid, :]

    def get_position_by_node_id(self, node_id: np.ndarray) -> np.ndarray:
        """returns the global position of the node"""
        xyz_cid0 = self._xyz_cid0
        inid = self.index(node_id)
        return xyz_cid0[inid, :]

    #def index(self, node_id: np.ndarray, safe: bool=False) -> np.ndarray:
        #assert len(self.node_id) > 0, self.node_id
        #node_id = np.atleast_1d(np.asarray(node_id, dtype=self.node_id.dtype))
        #inid = np.searchsorted(self.node_id, node_id)
        #if safe:
            #ibad = inid >= len(self.node_id)
            #if sum(ibad):
                ##self.model.log.error(f'bad nids; node_id={node_id[ibad]}')
                #raise RuntimeError(f'bad nids; node_id={node_id[ibad]}')
            #inids_leftover = inid[~ibad]
            #if len(inids_leftover):
                #actual_nids = self.node_id[inids_leftover]
                #assert np.array_equal(actual_nids, node_id)
        #return inid

    def transform_node_to_local_coord_id(self, node_id: np.ndarray,
                                         local_coord_id: int) -> np.ndarray:
        xyz_cid = self.model.coord.transform_node_to_local_coord_id(
            node_id, local_coord_id)
        return xyz_cid

    def xyz_cid0(self) -> np.ndarray:
        """not validated"""
        if not self._is_sorted:
            self.sort()
        xyz_cid0 = self._xyz_cid0

        xyz = self.xyz
        assert xyz.shape == xyz_cid0.shape, f'xyz.shape={xyz.shape} xyz_cid0.shape={xyz_cid0.shape}'

        nonzero = self.cp != 0
        if np.any(nonzero):
            cp_nz = self.cp[nonzero]
            xyz_nz = xyz[nonzero].copy()
            coord = self.model.coord
            coord_ids = coord.coord_id
            ncoord = len(coord_ids)
            parent = getattr(self.model, '_parent_model', None)

            if ncoord > 0:
                icid = np.searchsorted(coord_ids, cp_nz)
                invalid = (icid >= ncoord) | (coord_ids[np.minimum(icid, ncoord - 1)] != cp_nz)
            else:
                icid = np.zeros(len(cp_nz), dtype='int32')
                invalid = np.ones(len(cp_nz), dtype=bool)

            if np.any(invalid) and parent is not None and len(parent.coord.coord_id) > 0:
                pcoord = parent.coord
                pcoord_ids = pcoord.coord_id
                npcoord = len(pcoord_ids)
                cp_inv = cp_nz[invalid]
                picid = np.searchsorted(pcoord_ids, cp_inv)
                pinvalid = (picid >= npcoord) | (pcoord_ids[np.minimum(picid, npcoord - 1)] != cp_inv)
                if np.any(pinvalid):
                    bad_cp = cp_inv[pinvalid][0]
                    raise AssertionError(f'Coord={bad_cp} not found; referenced by CP field of GRID')
                xyz_out = np.empty_like(xyz_nz)
                local_mask = ~invalid
                if np.any(local_mask):
                    xyz_out[local_mask] = _transform_xyz_by_coord(xyz_nz[local_mask], coord, icid[local_mask])
                xyz_out[invalid] = _transform_xyz_by_coord(xyz_nz[invalid], pcoord, picid)
                xyz_cid0[nonzero] = xyz_out
            else:
                if ncoord == 0 or np.any(invalid):
                    bad_cp = cp_nz[invalid][0] if np.any(invalid) else cp_nz[0]
                    raise AssertionError(f'Coord={bad_cp} not found; referenced by CP field of GRID')
                xyz_cid0[nonzero] = _transform_xyz_by_coord(xyz_nz, coord, icid)
        assert not np.any(np.isnan(xyz_cid0))
        return xyz_cid0


def _transform_xyz_by_coord(xyz_nz: np.ndarray, coord, icid: np.ndarray) -> np.ndarray:
    """Transforms local coordinates to CID=0 using vectorized COORD arrays."""
    types_nz = coord.coord_type[icid]
    xyz_work = xyz_nz.copy()
    is_r = types_nz == 'R'
    if not np.all(is_r):
        is_c = types_nz == 'C'
        if np.any(is_c):
            xyz_work[is_c] = cylindrical_to_rectangular(xyz_work[is_c])
        is_s = types_nz == 'S'
        if np.any(is_s):
            xyz_work[is_s] = spherical_to_rectangular(xyz_work[is_s])
        valid_type = is_r | is_c | is_s
        if not np.all(valid_type):
            bad_type = types_nz[~valid_type][0]
            raise AssertionError(bad_type)
    return np.einsum('ni,nij->nj', xyz_work, coord.T[icid]) + coord.origin[icid]


class POINT(VectorizedBaseCard):
    """
    +-------+-----+----+----+----+----+
    |   1   |  2  | 3  | 4  | 5  | 6  |
    +=======+=====+====+====+====+====+
    | POINT | NID | CP | X1 | X2 | X3 |
    +-------+-----+----+----+----+----+

    """
    _id_name = 'point_id'
    def clear(self) -> None:
        idtype = self.model.idtype
        fdtype = self.model.fdtype
        self._is_sorted = False
        self.n = 0
        self.point_id = np.array([], dtype=idtype)
        self.cp = np.array([], dtype=idtype)
        self.xyz = np.zeros((0, 3), dtype=fdtype)
        self._xyz_cid0 = np.zeros((0, 3), dtype=fdtype)

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['point_id'].append(self.point_id)
        used_dict['coord_id'].append(self.cp)

    def convert(self, xyz_scale: float=1., **kwargs):
        self._xyz_cid0 *= xyz_scale
        if self.cp.max() == 0:
            self.xyz *= xyz_scale
            return
        coords = self.model.coord.slice_card_by_id(self.cp)
        is_xyz = (coords.icoord == 2) & (coords.coord_type == 'R')
        is_rtz = (coords.icoord == 2) & (coords.coord_type == 'C')
        is_rtp = (coords.icoord == 2) & (coords.coord_type == 'S')
        self.xyz[is_xyz, :] *= xyz_scale # xyz
        self.xyz[is_rtz, 0] *= xyz_scale # R
        self.xyz[is_rtz, 2] *= xyz_scale # z
        self.xyz[is_rtp, 0] *= xyz_scale # rho

    def add(self, nid: int, xyz: np.ndarray,
            cp: int=0, comment: str='') -> int:
        self.cards.append((nid, xyz, cp, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        if self.debug:
            self.model.log.debug(f'adding card {card}')
        """
        Adds a POINT card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        nid = integer(card, 1, 'nid')
        cp = integer_or_blank(card, 2, 'cp', default=0)

        xyz = doubles_or_blank(card, 3, 6, ('x1', 'x2', 'x3'), default=0.0)

        assert len(card) <= 9, f'len(POINT card) = {len(card):d}\ncard={card}'
        self.cards.append((nid, xyz, cp, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        if self.debug:
            self.model.log.debug('parse POINT')

        idtype = self.model.idtype
        fdtype = self.model.fdtype
        point_id = np.zeros(ncards, dtype=idtype)
        cp = np.zeros(ncards, dtype=idtype)
        xyz = np.zeros((ncards, 3), dtype=fdtype)
        _xyz_cid0 = np.full((ncards, 3), np.nan, dtype=fdtype)
        comment = {}
        for icard, card in enumerate(self.cards):
            (nid, xyzi, cpi, commenti) = card
            point_id[icard] = nid
            cp[icard] = cpi
            xyz[icard, :] = xyzi
            if commenti:
                comment[nid] = commenti

        self._save(point_id, cp, xyz, _xyz_cid0, comment=comment)
        self.sort()
        icp0 = np.where(self.cp == 0)[0]
        self._xyz_cid0[icp0, :] = self.xyz[icp0, :]
        assert self.xyz.shape == self._xyz_cid0.shape
        self.cards = []

    def _save(self, point_id, cp, xyz, _xyz_cid0,
              ifile=None, comment=None) -> None:
        ncards = len(point_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.point_id) > 0:
            ifile = np.hstack([self.ifile, ifile])
            point_id = np.hstack([self.point_id, point_id])
            cp = np.hstack([self.cp, cp])
            xyz = np.vstack([self.xyz, xyz])
            _xyz_cid0 = np.vstack([self._xyz_cid0, _xyz_cid0])
        save_ifile_comment(self, ifile, comment)
        self.point_id = point_id
        self.cp = cp
        self.xyz = xyz
        self._xyz_cid0 = _xyz_cid0
        self.n = len(ifile)

    #def slice_by_node_id(self, node_id: np.ndarray) -> GRID:
        #inid = self._node_index(node_id)
        #return self.slice_card(inid)

    def slice_card_by_point_id(self, node_id: np.ndarray) -> POINT:
        """uses a node_ids to extract POINTs"""
        inid = self.index(node_id)
        #assert len(self.node_id) > 0, self.node_id
        #i = np.searchsorted(self.node_id, node_id)
        point = self.slice_card_by_index(inid)
        return point

    def __apply_slice__(self, point: POINT, i: np.ndarray) -> None:
        point.point_id = self.point_id[i]
        point.cp = self.cp[i]
        point.xyz = self.xyz[i, :]
        point._xyz_cid0 = self._xyz_cid0[i, :]
        point.n = len(i)

    def geom_check(self, missing: dict[str, np.ndarray]):
        #nid = self.model.grid.node_id
        cids = self.model.coord.coord_id
        geom_check(self,
                   missing,
                   property_id=(cids, self.cp))

    @property
    def max_id(self) -> int:
        return self.point_id.max()

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)

        point_ids = array_str(self.point_id, size=size)
        cps = array_default_int(self.cp, default=0, size=size)
        xyzs = array_float(self.xyz, size=size, is_double=False).tolist()
        for point_id, cp, xyz in zip(point_ids, cps, xyzs):
            list_fields = ['POINT', point_id, cp] + xyz
            bdf_file.write(print_card(list_fields))
        return

    #def sort(self) -> None:
        #i = np.argsort(self.point_id)
        #self.__apply_slice__(self, i)

    #def index(self, node_id: np.ndarray) -> np.ndarray:
        #assert len(self.node_id) > 0, self.node_id
        #node_id = np.atleast_1d(np.asarray(node_id, dtype=self.node_id.dtype))
        #inid = np.searchsorted(self.node_id, node_id)
        #return inid


def _write_grid_large(grid: GRID, bdf_file: TextIOLike,
                      print_scientific: Callable[float],
                      is_double: bool=False,
                      write_card_header: bool=False) -> None:
    coord_basic, extra_basic, is_basic = grid._write_flags()
    n = len(grid.node_id)
    if n == 0:
        return
    if np.any(np.isnan(grid.xyz)):
        raise RuntimeError('nans found')

    # Vectorized ASCII buffer path (comments are handled by _write_file_with_comments)
    chunk = 65_536
    # Line 1: 'GRID*   '(8) + nid(16) + cp(16) + x(16) + y(16) + '\n'(1) = 73
    # Line 2: '*       '(8) + z(16) + [cd(16) [+ ps(16) + seid(16)]] + '\n'(1)
    width = 98 if is_basic else (114 if extra_basic else 146)
    line_buf = np.full((min(n, chunk), width), 32, dtype=np.uint8)
    line_buf[:, 0:5] = np.frombuffer(b'GRID*', dtype=np.uint8)
    line_buf[:, 72] = 10  # '\n'
    line_buf[:, 73] = 42  # '*'
    line_buf[:, width - 1] = 10  # '\n'

    for i0 in range(0, n, chunk):
        i1 = min(i0 + chunk, n)
        m = i1 - i0
        lb = line_buf[:m]
        lb[:, 8:24] = array_int_16_ascii(grid.node_id[i0:i1])
        xyz_ascii = array_float_16_ascii(grid.xyz[i0:i1], is_double=is_double, nan_check=False)
        lb[:, 40:56] = xyz_ascii[:, 0, :]
        lb[:, 56:72] = xyz_ascii[:, 1, :]
        lb[:, 81:97] = xyz_ascii[:, 2, :]
        if not is_basic:
            lb[:, 24:40] = array_int_16_ascii(grid.cp[i0:i1], default=0)
            lb[:, 97:113] = array_int_16_ascii(grid.cd[i0:i1], default=0)
            if not extra_basic:
                lb[:, 113:129] = array_int_16_ascii(grid.ps[i0:i1], default=0)
                lb[:, 129:145] = array_int_16_ascii(grid.seid[i0:i1], default=0)
        bdf_file.write(lb.tobytes().decode('ascii'))
    return
