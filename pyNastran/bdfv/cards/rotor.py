from __future__ import annotations
from itertools import zip_longest, count
from collections import defaultdict
from typing import Any, TYPE_CHECKING
import numpy as np
#from pyNastran.bdf.field_writer_8 import print_card_8
from pyNastran.utils.numpy_utils import integer_types
from pyNastran.bdf.cards.base_card import read_ids_thru, expand_thru, _format_comment
from pyNastran.bdf.cards.collpase_card import collapse_thru, collapse_thru_packs
from pyNastran.bdf.bdf_interface.assign_type import (
    integer, double, string,
    integer_or_blank, double_or_blank, string_or_blank,
    integer_double_or_blank, integer_double_string_or_blank,
)

from pyNastran.bdfv.cards.base_card import (
    VectorizedBaseCard, Element, Property, parse_check,
    hslice_by_idim, make_idim, save_ifile_comment,
    remove_unused_duplicate)
from pyNastran.bdfv.utils import hstack_msg
from pyNastran.bdfv.cards.write_utils import (
    get_print_card_size, array_str, array_default_int)
from pyNastran.bdfv.bdf_interface.geom_check import geom_check, get_tabled_ids

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdfv.bdf import BDF
    from pyNastran.bdfv.types import TextIOLike
    from pyNastran.bdf.bdf_interface.bdf_card import BDFCard


class ROTORG(VectorizedBaseCard):
    """
    Rotor Line Model Grids

    Specifies grids that compose the rotor line model.

    +--------+-----------+-----+------+------+-----+-----+-----+-----+
    |    1   |     2     |  3  |   4  |  5   |  6  |  7  |  8  |  9  |
    +========+===========+=====+======+======+=====+=====+=====+=====+
    | ROTORG |  ROTOR_ID | ID1 |  ID2 | ID3  | ID4 | ID5 | ID6 | ID7 |
    +--------+-----------+-----+------+------+-----+-----+-----+-----+
    | ROTORG |    ID8    | ID9 |      |      |     |     |     |     |
    +--------+-----------+-----+------+------+-----+-----+-----+-----+
    """
    _id_name = 'rotor_id'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.rotor_id = np.array([], dtype='int32')
        self.node_id = np.array([], dtype='int32')

    def add(self, rotor_id: int, nids: list[int], comment: str='') -> int:
        """Creates a ROTORG card"""
        nids = expand_thru(nids, set_fields=True, sort_fields=False)
        nnodes = len(nids)
        self.cards.append((rotor_id, nids, comment))
        #if comment:
            #self.comment[nid] = _format_comment(comment)
        self.n += nnodes
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        if self.debug:
            self.model.log.debug(f'adding card {card}')

        rotor_id = integer(card, 1, 'rotor_id')
        ids = read_ids_thru(card, 2, base_str='node_id%d')
        nids = expand_thru(ids)

        self.cards.append((rotor_id, nids, comment))
        self.n += len(ids)
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        idtype = self.model.idtype
        ncards = len(self.cards)
        if self.debug:
            self.model.log.debug(f'parse {self.type}')

        rotor_id = np.zeros(ncards, dtype='int32')
        nnode = np.zeros(ncards, dtype='int32')
        node_id_list = []
        #comment = {}
        for icard, card in enumerate(self.cards):
            (rotor_idi, nidi, commenti) = card
            assert isinstance(nidi, list), nidi
            rotor_id[icard] = rotor_idi
            nnodei = len(nidi)
            assert nnodei > 0, (rotor_idi, nidi)
            nnode[icard] = nnodei
            node_id_list.extend(nidi)
            #if commenti:
                #comment[i] = commenti
                #comment[nidi] = commenti

        node_id = np.array(node_id_list, dtype=idtype)
        self._save(rotor_id, node_id, nnode)
        self.sort()
        self.cards = []

    def _save(self,
              rotor_id: np.ndarray,
              node_id: np.ndarray,
              nnode: np.ndarray,
              ifile = None,
              comment: dict[int, str]=None) -> None:
        ncards = len(node_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        ncards_existing = len(self.node_id)

        if ncards_existing != 0:
            ifile = np.hstack([self.ifile, ifile])
            rotor_id = np.hstack([self.rotor_id, rotor_id])
            nnode = np.hstack([self.nnode, nnode])
            node_id = np.hstack([self.node_id, node_id])

        save_ifile_comment(self, ifile, comment)
        assert len(rotor_id) == len(nnode)
        assert nnode.min() > 0, nnode
        self.rotor_id = rotor_id
        self.nnode = nnode
        self.node_id = node_id
        self.n = len(rotor_id)
        #self.cards = []

    def equivalence_nodes(self, nid_old_to_new: dict[int, int]) -> None:
        """helper for bdf_equivalence_nodes"""
        nodes = self.node_id
        for i, nid1 in enumerate(nodes):
            nid2 = nid_old_to_new.get(nid1, nid1)
            nodes[i] = nid2

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['node_id'].append(self.node_id)

    def remove_unused(self, used_dict: dict[str, np.ndarray]) -> int:
        pass

    @property
    def inode(self) -> np.ndarray:
        return make_idim(self.n, self.nnode)

    def __apply_slice__(self, rotor: ROTORG, i: np.ndarray) -> None:
        self._slice_comment(rotor, i)
        rotor.n = len(i)
        rotor.ifile = self.ifile[i]
        rotor.rotor_id = self.rotor_id[i]

        inode = self.inode
        rotor.node_id = hslice_by_idim(i, inode, self.node_id)
        rotor.nnode = self.nnode[i]

    def geom_check(self, missing: dict[str, np.ndarray]):
        nid = self.model.grid.node_id
        geom_check(self,
                   missing,
                   node=(nid, self.node_id),)

    @property
    def max_id(self) -> int:
        return max(self.rotor_id.max(), self.node_id.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)

        rotor_to_nids = defaultdict(list)
        for rotor_idi, (inode0, inode1) in zip_longest(self.rotor_id, self.inode):
            nids = self.node_id[inode0:inode1].tolist()
            rotor_to_nids[rotor_idi].extend(nids)

        for rotor_idi, nids_list in rotor_to_nids.items():
            # TODO: collapse
            list_fields = [self.type, rotor_idi] + nids_list
            bdf_file.write(print_card(list_fields))
        return


class ROTORB(ROTORG):
    """
    Rotor Bearing Grids (NX Nastran)

    Specifies bearing/stationary grids for a rotor model.

    +--------+----------+-----+-----+-----+-----+-----+-----+-----+
    |    1   |     2    |  3  |  4  |  5  |  6  |  7  |  8  |  9  |
    +========+==========+=====+=====+=====+=====+=====+=====+=====+
    | ROTORB | ROTOR_ID | ID1 | ID2 | ID3 | ID4 | ID5 | ID6 | ID7 |
    +--------+----------+-----+-----+-----+-----+-----+-----+-----+
    |        |   ID8    | ID9 |     |     |     |     |     |     |
    +--------+----------+-----+-----+-----+-----+-----+-----+-----+
    """
    pass


class CBEAR(Element):
    """
    Rotor Bearing Element Connection (NX Nastran)

    +-------+-----+-----+----+----+
    |   1   |  2  |  3  |  4 |  5 |
    +=======+=====+=====+====+====+
    | CBEAR | EID | PID | GA | GB |
    +-------+-----+-----+----+----+
    """
    _skip_equal_check = ['allowed_properties', 'all_properties']

    @Element.clear_check
    def clear(self) -> None:
        self.element_id = np.array([], dtype='int32')
        self.property_id = np.array([], dtype='int32')
        self.nodes = np.zeros((0, 2), dtype='int32')

    def add(self, eid: int, pid: int, nids: list[int],
            ifile: int=0, comment: str='') -> int:
        """Creates a CBEAR card"""
        pidi = eid if pid is None else int(pid)
        self.cards.append((eid, pidi, nids, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """Adds a CBEAR card from ``BDF.add_card(...)``"""
        eid = integer(card, 1, 'eid')
        pid = integer_or_blank(card, 2, 'pid', default=eid)
        ga = integer(card, 3, 'ga')
        gb = integer(card, 4, 'gb')
        assert len(card) <= 5, f'len(CBEAR card) = {len(card):d}\ncard={card}'
        self.cards.append((eid, pid, [ga, gb], ifile, comment))
        self.n += 1
        return self.n - 1

    @Element.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        element_id = np.zeros(ncards, dtype=idtype)
        property_id = np.zeros(ncards, dtype=idtype)
        nodes = np.zeros((ncards, 2), dtype=idtype)
        comment = {}

        for icard, card in enumerate(self.cards):
            (eid, pid, nids, ifilei, commenti) = card
            ifile[icard] = ifilei
            element_id[icard] = eid
            property_id[icard] = pid
            nodes[icard, :] = nids
            if commenti:
                comment[eid] = commenti

        self._save(element_id, property_id, nodes, ifile=ifile, comment=comment)
        self.sort()
        self.cards = []

    def _save(self, element_id: np.ndarray, property_id: np.ndarray,
              nodes: np.ndarray,
              ifile=None, comment=None) -> None:
        ncards = len(element_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.element_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            element_id = np.hstack([self.element_id, element_id])
            property_id = np.hstack([self.property_id, property_id])
            nodes = np.vstack([self.nodes, nodes])
        save_ifile_comment(self, ifile, comment)
        self.element_id = element_id
        self.property_id = property_id
        self.nodes = nodes
        self.n = len(ifile)

    def __apply_slice__(self, elem: CBEAR, i: np.ndarray) -> None:
        self._slice_comment(elem, i)
        elem.n = len(i)
        elem.ifile = self.ifile[i]
        elem.element_id = self.element_id[i]
        elem.property_id = self.property_id[i]
        elem.nodes = self.nodes[i, :]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['property_id'].append(self.property_id)
        used_dict['node_id'].append(self.nodes.ravel())

    @property
    def all_properties(self) -> list[Any]:
        return [self.model.pbear]

    @property
    def allowed_properties(self) -> list[Any]:
        all_props = self.all_properties
        props = [prop for prop in all_props if prop.n > 0]
        assert len(props) > 0, f'{self.type}: all_props={all_props}'
        return props

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        nid = self.model.grid.node_id
        pids = hstack_msg([prop.property_id for prop in self.allowed_properties],
                          msg=f'no bearing properties for {self.type}')
        pids.sort()
        geom_check(self, missing,
                   node=(nid, self.nodes),
                   property_id=(pids, self.property_id))

    @property
    def max_id(self) -> int:
        return max(self.element_id.max(), self.property_id.max(), self.nodes.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        eids = array_str(self.element_id, size=size)
        pids = array_str(self.property_id, size=size)
        nodes = array_str(self.nodes, size=size)
        for eid, pid, (ga, gb) in zip(eids, pids, nodes):
            list_fields = ['CBEAR', eid, pid, ga, gb]
            bdf_file.write(print_card(list_fields))
        return


PBEAR_ALLOWED_FLAGS = {
    'K', 'KZ', 'KR',
    'B', 'BZ', 'BR',
    'M', 'MZ', 'MR',
    'KD', 'KDZ', 'KDR',
    'BD', 'BDZ', 'BDR',
    'MD', 'MDZ', 'MDR',
    'KF', 'KFZ', 'KFR',
    'BF', 'BFZ', 'BFR',
    'MF', 'MFZ', 'MFR',
    'COM', 'COMZ', 'COMR',
}


class PBEAR(Property):
    """
    Rotor Bearing Property (NX Nastran)

    +-------+-----+------+------+------+------+------+------+-------+
    |   1   |  2  |  3   |  4   |  5   |  6   |  7   |  8   |   9   |
    +=======+=====+======+======+======+======+======+======+=======+
    | PBEAR | PID | FLAG | V1   | V2   | V3   | V4   | V5   | V6    |
    +-------+-----+------+------+------+------+------+------+-------+
    |       |     | FLAG | V1   | V2   | V3   | V4   | V5   | V6    |
    +-------+-----+------+------+------+------+------+------+-------+
    """
    @Property.clear_check
    def clear(self) -> None:
        self.property_id = np.array([], dtype='int32')
        self.nrow = np.array([], dtype='int32')
        self.flags = np.array([], dtype='|U4')
        self.values = np.zeros((0, 6), dtype=self.model.fdtype)
        self.tables = np.zeros((0, 6), dtype='int32')

    def add(self, pid: int, rows: list[tuple[str, list[float | int | None]]],
            ifile: int=0, comment: str='') -> int:
        """
        Creates a PBEAR card.

        Parameters
        ----------
        pid : int
            Property ID
        rows : list[(flag, [v1, v2, v3, v4, v5, v6])]
            Each row has a flag (e.g. 'K', 'KZ', 'B', 'M', 'KD', 'KF', 'COM', ...)
            and up to 6 entries (float, int table ID, or None).
        """
        norm_rows = []
        for flag, vals in rows:
            assert flag in PBEAR_ALLOWED_FLAGS, f'PBEAR pid={pid}: unsupported flag={flag!r}'
            padded = list(vals) + [None] * (6 - len(vals))
            norm_rows.append((flag, padded[:6]))
        self.cards.append((pid, norm_rows, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """Adds a PBEAR card from ``BDF.add_card(...)``"""
        pid = integer(card, 1, 'pid')
        nfields = len(card)
        rows = []
        istart = 2
        while istart < nfields:
            if card.field(istart) is None:
                istart += 8
                continue
            flag = string(card, istart, 'flag')
            assert flag in PBEAR_ALLOWED_FLAGS, (
                f'PBEAR pid={pid}: unsupported flag={flag!r}\ncard={card}')
            vals = [
                integer_double_or_blank(card, istart + j, f'{flag}_v{j}')
                for j in range(1, 7)
            ]
            rows.append((flag, vals))
            istart += 8
        assert len(rows) > 0, f'PBEAR pid={pid} has no property rows\ncard={card}'
        self.cards.append((pid, rows, ifile, comment))
        self.n += 1
        return self.n - 1

    @Property.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        property_id = np.zeros(ncards, dtype=idtype)
        nrow = np.zeros(ncards, dtype='int32')
        flags_list: list[str] = []
        values_list: list[list[float]] = []
        tables_list: list[list[int]] = []
        comment = {}

        for icard, card in enumerate(self.cards):
            (pid, rows, ifilei, commenti) = card
            ifile[icard] = ifilei
            property_id[icard] = pid
            nrow[icard] = len(rows)
            for flag, vals in rows:
                flags_list.append(flag)
                vrow = [np.nan] * 6
                trow = [0] * 6
                for j, val in enumerate(vals):
                    if val is None:
                        continue
                    elif isinstance(val, integer_types):
                        trow[j] = int(val)
                    else:
                        vrow[j] = float(val)
                values_list.append(vrow)
                tables_list.append(trow)
            if commenti:
                comment[pid] = commenti

        flags = np.array(flags_list, dtype='|U4')
        values = np.array(values_list, dtype=self.model.fdtype).reshape(-1, 6)
        tables = np.array(tables_list, dtype=idtype).reshape(-1, 6)
        self._save(property_id, nrow, flags, values, tables, ifile=ifile, comment=comment)
        self.sort()
        self.cards = []

    def _save(self, property_id: np.ndarray, nrow: np.ndarray,
              flags: np.ndarray, values: np.ndarray, tables: np.ndarray,
              ifile=None, comment=None) -> None:
        ncards = len(property_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.property_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            property_id = np.hstack([self.property_id, property_id])
            nrow = np.hstack([self.nrow, nrow])
            flags = np.hstack([self.flags, flags])
            values = np.vstack([self.values, values])
            tables = np.vstack([self.tables, tables])
        save_ifile_comment(self, ifile, comment)
        self.property_id = property_id
        self.nrow = nrow
        self.flags = flags
        self.values = values
        self.tables = tables
        self.n = len(ifile)

    @property
    def irow(self) -> np.ndarray:
        return make_idim(self.n, self.nrow)

    def __apply_slice__(self, prop: PBEAR, i: np.ndarray) -> None:
        self._slice_comment(prop, i)
        prop.n = len(i)
        prop.ifile = self.ifile[i]
        prop.property_id = self.property_id[i]
        prop.nrow = self.nrow[i]
        irow = self.irow
        prop.flags = hslice_by_idim(i, irow, self.flags)
        if len(i):
            prop.values = np.vstack([self.values[i0:i1] for i0, i1 in irow[i]])
            prop.tables = np.vstack([self.tables[i0:i1] for i0, i1 in irow[i]])
        else:
            prop.values = np.zeros((0, 6), dtype=self.model.fdtype)
            prop.tables = np.zeros((0, 6), dtype=self.tables.dtype)

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        tids = self.tables[self.tables > 0]
        if len(tids):
            used_dict['table_id'].append(np.unique(tids))

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        pass

    @property
    def max_id(self) -> int:
        vals = [self.property_id.max()]
        if len(self.tables):
            vals.append(self.tables.max())
        return max(vals)

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        pids = array_str(self.property_id, size=size)
        for pid, (ir0, ir1) in zip(pids, self.irow):
            list_fields: list[Any] = ['PBEAR', pid]
            for idx in range(ir0, ir1):
                if idx > ir0:
                    # pad previous row to full 8-field line, then blank field 1
                    rem = (len(list_fields) - 1) % 8
                    if rem:
                        list_fields.extend([None] * (8 - rem))
                    list_fields.append(None)
                list_fields.append(str(self.flags[idx]))
                row_fields = []
                for j in range(6):
                    tid = int(self.tables[idx, j])
                    val = self.values[idx, j]
                    if tid > 0:
                        row_fields.append(tid)
                    elif not np.isnan(val):
                        row_fields.append(float(val))
                    else:
                        row_fields.append(None)
                list_fields.extend(row_fields)
            bdf_file.write(print_card(list_fields))
        return


class ROTORD(VectorizedBaseCard):
    """
    Define Rotor Dynamics Solution Options (NX / Simcenter Nastran)

    +--------+--------+--------+----------+---------+--------+--------+----------+----------+
    |   1    |   2    |    3   |     4    |    5    |    6   |    7   |     8    |    9     |
    +========+========+========+==========+=========+========+========+==========+==========+
    | ROTORD |  SID   | RSTART |  RSTEP   | NUMSTEP | REFSYS | CMOUT  | RUNIT    | FUNIT    |
    +--------+--------+--------+----------+---------+--------+--------+----------+----------+
    |        | ZSTEIN | ORBEPS | ROTPRT   |  SYNC   | ETYPE  | EORDER | THRSHOLD | MAXITER  |
    +--------+--------+--------+----------+---------+--------+--------+----------+----------+
    |        | RID1   | RSET1  | RSPEED1  | RCORD1  | W3_1   | W4_1   | RFORCE1  | BRGSET1  |
    +--------+--------+--------+----------+---------+--------+--------+----------+----------+
    """
    _id_name = 'sid'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.sid = np.array([], dtype='int32')
        self.rstart = np.array([], dtype=fdtype)
        self.rstep = np.array([], dtype=fdtype)
        self.numstep = np.array([], dtype='int32')
        self.refsys = np.array([], dtype='|U4')
        self.cmout = np.array([], dtype=fdtype)
        self.runit = np.array([], dtype='|U4')
        self.funit = np.array([], dtype='|U4')
        self.zstein = np.array([], dtype='|U4')
        self.orbeps = np.array([], dtype=fdtype)
        self.rotprt = np.array([], dtype='int32')
        self.sync = np.array([], dtype='int32')
        self.etype = np.array([], dtype='int32')
        self.eorder = np.array([], dtype=fdtype)
        self.threshold = np.array([], dtype=fdtype)
        self.maxiter = np.array([], dtype='int32')
        self.nrotor = np.array([], dtype='int32')
        self.rid = np.array([], dtype='int32')
        self.rset = np.array([], dtype='int32')
        self.rspeed = np.array([], dtype=fdtype)
        self.rspeed_table = np.array([], dtype='int32')
        self.rcord = np.array([], dtype='int32')
        self.w3 = np.array([], dtype=fdtype)
        self.w4 = np.array([], dtype=fdtype)
        self.rforce = np.array([], dtype='int32')
        self.brgset = np.array([], dtype='int32')

    def add(self, sid: int, rstart: float, rstep: float, numstep: int,
            rids: list[int], rsets: list[int | None],
            rspeeds: list[float | int] | None=None,
            rcords: list[int] | None=None,
            w3s: list[float] | None=None,
            w4s: list[float] | None=None,
            rforces: list[int] | None=None,
            brgsets: list[int | None] | None=None,
            refsys: str='ROT', cmout: float=0.0,
            runit: str='RPM', funit: str='RPM',
            zstein: str='NO', orbeps: float=1.0e-6,
            rotprt: int=0, sync: int=1, etype: int=1,
            eorder: float=1.0, threshold: float=0.02, maxiter: int=10,
            ifile: int=0, comment: str='') -> int:
        """Creates a ROTORD card"""
        nr = len(rids)
        assert nr > 0, f'ROTORD sid={sid} must have at least one rotor row'
        if rspeeds is None:
            rspeeds = [1.0] * nr
        if rcords is None:
            rcords = [0] * nr
        if w3s is None:
            w3s = [0.0] * nr
        if w4s is None:
            w4s = [0.0] * nr
        if rforces is None:
            rforces = [0] * nr
        if brgsets is None:
            brgsets = [0] * nr
        rows = []
        for i in range(nr):
            rseti = 0 if rsets[i] is None else int(rsets[i])
            brgseti = 0 if brgsets[i] is None else int(brgsets[i])
            rows.append((int(rids[i]), rseti, rspeeds[i], int(rcords[i]),
                         float(w3s[i]), float(w4s[i]), int(rforces[i]), brgseti))
        self.cards.append((
            sid, rstart, rstep, numstep, refsys, cmout, runit, funit,
            zstein, orbeps, rotprt, sync, etype, eorder, threshold, maxiter,
            rows, ifile, comment,
        ))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """Adds a ROTORD card from ``BDF.add_card(...)``"""
        sid = integer(card, 1, 'sid')
        rstart = double_or_blank(card, 2, 'rstart', default=0.0)
        rstep = double_or_blank(card, 3, 'rstep', default=0.0)
        numstep = integer_or_blank(card, 4, 'numstep', default=0)
        refsys = string_or_blank(card, 5, 'refsys', default='ROT')
        cmout = double_or_blank(card, 6, 'cmout', default=0.0)
        runit = string_or_blank(card, 7, 'runit', default='RPM')
        funit = string_or_blank(card, 8, 'funit', default='RPM')

        zstein = string_or_blank(card, 9, 'zstein', default='NO')
        orbeps = double_or_blank(card, 10, 'orbeps', default=1.0e-6)
        rotprt = integer_or_blank(card, 11, 'rotprt', default=0)
        sync = integer_or_blank(card, 12, 'sync', default=1)
        etype = integer_or_blank(card, 13, 'etype', default=1)
        eorder = double_or_blank(card, 14, 'eorder', default=1.0)
        threshold = double_or_blank(card, 15, 'threshold', default=0.02)
        maxiter = integer_or_blank(card, 16, 'maxiter', default=10)

        nfields = len(card) - 17
        nrows = (nfields + 7) // 8 if nfields > 0 else 0
        rows = []
        for irow in range(nrows):
            j = irow * 8 + 17
            rid = integer_or_blank(card, j, f'rid_{irow + 1}', default=irow + 1)
            rset = integer_or_blank(card, j + 1, f'rset_{irow + 1}', default=0)
            rspeed = integer_double_or_blank(card, j + 2, f'rspeed_{irow + 1}', default=1.0)
            rcord = integer_or_blank(card, j + 3, f'rcord_{irow + 1}', default=0)
            w3 = double_or_blank(card, j + 4, f'w3_{irow + 1}', default=0.0)
            w4 = double_or_blank(card, j + 5, f'w4_{irow + 1}', default=0.0)
            rforce = integer_or_blank(card, j + 6, f'rforce_{irow + 1}', default=0)
            brgset = integer_or_blank(card, j + 7, f'brgset_{irow + 1}', default=0)
            rows.append((rid, rset, rspeed, rcord, w3, w4, rforce, brgset))

        self.cards.append((
            sid, rstart, rstep, numstep, refsys, cmout, runit, funit,
            zstein, orbeps, rotprt, sync, etype, eorder, threshold, maxiter,
            rows, ifile, comment,
        ))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        sid = np.zeros(ncards, dtype=idtype)
        rstart = np.zeros(ncards, dtype=fdtype)
        rstep = np.zeros(ncards, dtype=fdtype)
        numstep = np.zeros(ncards, dtype='int32')
        refsys = np.zeros(ncards, dtype='|U4')
        cmout = np.zeros(ncards, dtype=fdtype)
        runit = np.zeros(ncards, dtype='|U4')
        funit = np.zeros(ncards, dtype='|U4')
        zstein = np.zeros(ncards, dtype='|U4')
        orbeps = np.zeros(ncards, dtype=fdtype)
        rotprt = np.zeros(ncards, dtype='int32')
        sync = np.zeros(ncards, dtype='int32')
        etype = np.zeros(ncards, dtype='int32')
        eorder = np.zeros(ncards, dtype=fdtype)
        threshold = np.zeros(ncards, dtype=fdtype)
        maxiter = np.zeros(ncards, dtype='int32')
        nrotor = np.zeros(ncards, dtype='int32')

        rid_list: list[int] = []
        rset_list: list[int] = []
        rspeed_list: list[float] = []
        rspeed_table_list: list[int] = []
        rcord_list: list[int] = []
        w3_list: list[float] = []
        w4_list: list[float] = []
        rforce_list: list[int] = []
        brgset_list: list[int] = []
        comment = {}

        for icard, card in enumerate(self.cards):
            (sidi, rstarti, rstepi, numstepi, refsysi, cmouti, runiti, funiti,
             zsteini, orbepsi, rotprti, synci, etypei, eorderi, thresholdi, maxiteri,
             rows, ifilei, commenti) = card
            ifile[icard] = ifilei
            sid[icard] = sidi
            rstart[icard] = rstarti
            rstep[icard] = rstepi
            numstep[icard] = numstepi
            refsys[icard] = refsysi
            cmout[icard] = cmouti
            runit[icard] = runiti
            funit[icard] = funiti
            zstein[icard] = zsteini
            orbeps[icard] = orbepsi
            rotprt[icard] = rotprti
            sync[icard] = synci
            etype[icard] = etypei
            eorder[icard] = eorderi
            threshold[icard] = thresholdi
            maxiter[icard] = maxiteri
            nrotor[icard] = len(rows)
            for ridi, rseti, rspeedi, rcordi, w3i, w4i, rforcei, brgseti in rows:
                rid_list.append(ridi)
                rset_list.append(rseti)
                if isinstance(rspeedi, integer_types):
                    rspeed_list.append(np.nan)
                    rspeed_table_list.append(int(rspeedi))
                else:
                    rspeed_list.append(float(rspeedi))
                    rspeed_table_list.append(0)
                rcord_list.append(rcordi)
                w3_list.append(w3i)
                w4_list.append(w4i)
                rforce_list.append(rforcei)
                brgset_list.append(brgseti)
            if commenti:
                comment[sidi] = commenti

        self._save(
            sid, rstart, rstep, numstep, refsys, cmout, runit, funit,
            zstein, orbeps, rotprt, sync, etype, eorder, threshold, maxiter,
            nrotor,
            np.array(rid_list, dtype='int32'),
            np.array(rset_list, dtype=idtype),
            np.array(rspeed_list, dtype=fdtype),
            np.array(rspeed_table_list, dtype=idtype),
            np.array(rcord_list, dtype=idtype),
            np.array(w3_list, dtype=fdtype),
            np.array(w4_list, dtype=fdtype),
            np.array(rforce_list, dtype=idtype),
            np.array(brgset_list, dtype=idtype),
            ifile=ifile, comment=comment,
        )
        self.sort()
        self.cards = []

    def _save(self, sid, rstart, rstep, numstep, refsys, cmout, runit, funit,
              zstein, orbeps, rotprt, sync, etype, eorder, threshold, maxiter,
              nrotor, rid, rset, rspeed, rspeed_table, rcord, w3, w4, rforce, brgset,
              ifile=None, comment=None) -> None:
        ncards = len(sid)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.sid) != 0:
            ifile = np.hstack([self.ifile, ifile])
            sid = np.hstack([self.sid, sid])
            rstart = np.hstack([self.rstart, rstart])
            rstep = np.hstack([self.rstep, rstep])
            numstep = np.hstack([self.numstep, numstep])
            refsys = np.hstack([self.refsys, refsys])
            cmout = np.hstack([self.cmout, cmout])
            runit = np.hstack([self.runit, runit])
            funit = np.hstack([self.funit, funit])
            zstein = np.hstack([self.zstein, zstein])
            orbeps = np.hstack([self.orbeps, orbeps])
            rotprt = np.hstack([self.rotprt, rotprt])
            sync = np.hstack([self.sync, sync])
            etype = np.hstack([self.etype, etype])
            eorder = np.hstack([self.eorder, eorder])
            threshold = np.hstack([self.threshold, threshold])
            maxiter = np.hstack([self.maxiter, maxiter])
            nrotor = np.hstack([self.nrotor, nrotor])
            rid = np.hstack([self.rid, rid])
            rset = np.hstack([self.rset, rset])
            rspeed = np.hstack([self.rspeed, rspeed])
            rspeed_table = np.hstack([self.rspeed_table, rspeed_table])
            rcord = np.hstack([self.rcord, rcord])
            w3 = np.hstack([self.w3, w3])
            w4 = np.hstack([self.w4, w4])
            rforce = np.hstack([self.rforce, rforce])
            brgset = np.hstack([self.brgset, brgset])
        save_ifile_comment(self, ifile, comment)
        self.sid = sid
        self.rstart = rstart
        self.rstep = rstep
        self.numstep = numstep
        self.refsys = refsys
        self.cmout = cmout
        self.runit = runit
        self.funit = funit
        self.zstein = zstein
        self.orbeps = orbeps
        self.rotprt = rotprt
        self.sync = sync
        self.etype = etype
        self.eorder = eorder
        self.threshold = threshold
        self.maxiter = maxiter
        self.nrotor = nrotor
        self.rid = rid
        self.rset = rset
        self.rspeed = rspeed
        self.rspeed_table = rspeed_table
        self.rcord = rcord
        self.w3 = w3
        self.w4 = w4
        self.rforce = rforce
        self.brgset = brgset
        self.n = len(ifile)

    @property
    def irotor(self) -> np.ndarray:
        return make_idim(self.n, self.nrotor)

    def __apply_slice__(self, card: ROTORD, i: np.ndarray) -> None:
        self._slice_comment(card, i)
        card.n = len(i)
        card.ifile = self.ifile[i]
        card.sid = self.sid[i]
        card.rstart = self.rstart[i]
        card.rstep = self.rstep[i]
        card.numstep = self.numstep[i]
        card.refsys = self.refsys[i]
        card.cmout = self.cmout[i]
        card.runit = self.runit[i]
        card.funit = self.funit[i]
        card.zstein = self.zstein[i]
        card.orbeps = self.orbeps[i]
        card.rotprt = self.rotprt[i]
        card.sync = self.sync[i]
        card.etype = self.etype[i]
        card.eorder = self.eorder[i]
        card.threshold = self.threshold[i]
        card.maxiter = self.maxiter[i]
        card.nrotor = self.nrotor[i]
        irotor = self.irotor
        card.rid = hslice_by_idim(i, irotor, self.rid)
        card.rset = hslice_by_idim(i, irotor, self.rset)
        card.rspeed = hslice_by_idim(i, irotor, self.rspeed)
        card.rspeed_table = hslice_by_idim(i, irotor, self.rspeed_table)
        card.rcord = hslice_by_idim(i, irotor, self.rcord)
        card.w3 = hslice_by_idim(i, irotor, self.w3)
        card.w4 = hslice_by_idim(i, irotor, self.w4)
        card.rforce = hslice_by_idim(i, irotor, self.rforce)
        card.brgset = hslice_by_idim(i, irotor, self.brgset)

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        tids = self.rspeed_table[self.rspeed_table > 0]
        if len(tids):
            used_dict['table_id'].append(np.unique(tids))
        cids = self.rcord[self.rcord > 0]
        if len(cids):
            used_dict['coord_id'].append(np.unique(cids))

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        tids = get_tabled_ids(self.model)
        used_tids = self.rspeed_table[self.rspeed_table > 0]
        used_cids = self.rcord[self.rcord > 0]
        geom_check(self,
                   missing,
                   coord=(self.model.coord.coord_id, used_cids) if len(used_cids) else None,
                   tabled_id=(tids, used_tids) if len(used_tids) else None)

    @property
    def max_id(self) -> int:
        vals = [self.sid.max()]
        for arr in (self.rset, self.rspeed_table, self.rcord, self.rforce, self.brgset):
            if len(arr):
                vals.append(arr.max())
        return max(vals)

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for idx, (ir0, ir1) in enumerate(self.irotor):
            list_fields: list[Any] = [
                'ROTORD',
                int(self.sid[idx]), float(self.rstart[idx]), float(self.rstep[idx]), int(self.numstep[idx]),
                str(self.refsys[idx]), float(self.cmout[idx]), str(self.runit[idx]), str(self.funit[idx]),
                str(self.zstein[idx]), float(self.orbeps[idx]), int(self.rotprt[idx]), int(self.sync[idx]),
                int(self.etype[idx]), float(self.eorder[idx]), float(self.threshold[idx]), int(self.maxiter[idx]),
            ]
            for j in range(ir0, ir1):
                rsetj = int(self.rset[j])
                rset_field = rsetj if rsetj > 0 else None
                tid = int(self.rspeed_table[j])
                rspeed_field: Any = tid if tid > 0 else float(self.rspeed[j])
                rforcej = int(self.rforce[j])
                rforce_field = rforcej if rforcej > 0 else None
                brgsetj = int(self.brgset[j])
                brgset_field = brgsetj if brgsetj > 0 else None
                list_fields.extend([
                    int(self.rid[j]), rset_field, rspeed_field, int(self.rcord[j]),
                    float(self.w3[j]), float(self.w4[j]), rforce_field, brgset_field,
                ])
            bdf_file.write(print_card(list_fields))
        return


def _pack_param_value(val: int | float | str) -> tuple[str, str, int, float]:
    """Classify a keyword-pair value into (value_type, str_val, int_val, float_val)."""
    if isinstance(val, integer_types):
        return 'i', '', int(val), np.nan
    elif isinstance(val, (float, np.floating)):
        return 'f', '', 0, float(val)
    return 's', str(val), 0, np.nan


def _unpack_param_value(vtype: str, sval: str, ival: int, fval: float) -> int | float | str:
    if vtype == 'i':
        return int(ival)
    elif vtype == 'f':
        return float(fval)
    return str(sval)


class ROTPARM(VectorizedBaseCard):
    """
    Rotor Dynamics Parameters (NX / Simcenter Nastran)

    +---------+--------+--------+------+--------+------+--------+------+---+
    |    1    |   2    |   3    |  4   |   5    |  6   |   7    |  8   | 9 |
    +=========+========+========+======+========+======+========+======+===+
    | ROTPARM |  SID   | PARAM1 | VAL1 | PARAM2 | VAL2 | PARAM3 | VAL3 |   |
    +---------+--------+--------+------+--------+------+--------+------+---+
    |         | PARAM4 |  VAL4  | ...  |        |      |        |      |   |
    +---------+--------+--------+------+--------+------+--------+------+---+
    """
    _id_name = 'sid'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.sid = np.array([], dtype='int32')
        self.nparam = np.array([], dtype='int32')
        self.param_names = np.array([], dtype='|U8')
        self.value_types = np.array([], dtype='|U1')
        self.str_values = np.array([], dtype='|U8')
        self.int_values = np.array([], dtype='int32')
        self.float_values = np.array([], dtype=self.model.fdtype)

    def add(self, sid: int, params: dict[str, int | float | str] | list[tuple[str, int | float | str]],
            ifile: int=0, comment: str='') -> int:
        """Creates a ROTPARM card"""
        pairs = list(params.items()) if isinstance(params, dict) else list(params)
        assert len(pairs) > 0, f'ROTPARM sid={sid} has no parameters'
        self.cards.append((sid, pairs, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """Adds a ROTPARM card from ``BDF.add_card(...)``"""
        sid = integer(card, 1, 'sid')
        nfields = len(card)
        pairs: list[tuple[str, int | float | str]] = []
        # First line: up to 3 pairs in fields (2,3), (4,5), (6,7); field 8 is blank
        for idx in (2, 4, 6):
            if idx < nfields and card.field(idx) is not None:
                pname = string(card, idx, f'param_{idx}')
                pval = integer_double_string_or_blank(card, idx + 1, f'val_{pname}')
                assert pval is not None, f'ROTPARM sid={sid}: missing value for {pname}\ncard={card}'
                pairs.append((pname, pval))
        # Continuation lines: up to 4 pairs per 8-field line starting at field 9
        istart = 9
        while istart < nfields:
            for offset in (0, 2, 4, 6):
                idx = istart + offset
                if idx < nfields and card.field(idx) is not None:
                    pname = string(card, idx, f'param_{idx}')
                    pval = integer_double_string_or_blank(card, idx + 1, f'val_{pname}')
                    assert pval is not None, f'ROTPARM sid={sid}: missing value for {pname}\ncard={card}'
                    pairs.append((pname, pval))
            istart += 8
        assert len(pairs) > 0, f'ROTPARM sid={sid} has no parameters\ncard={card}'
        self.cards.append((sid, pairs, ifile, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        sid = np.zeros(ncards, dtype=idtype)
        nparam = np.zeros(ncards, dtype='int32')
        names: list[str] = []
        vtypes: list[str] = []
        svals: list[str] = []
        ivals: list[int] = []
        fvals: list[float] = []
        comment = {}

        for icard, card in enumerate(self.cards):
            (sidi, pairs, ifilei, commenti) = card
            ifile[icard] = ifilei
            sid[icard] = sidi
            nparam[icard] = len(pairs)
            for pname, pval in pairs:
                vt, sv, iv, fv = _pack_param_value(pval)
                names.append(pname)
                vtypes.append(vt)
                svals.append(sv)
                ivals.append(iv)
                fvals.append(fv)
            if commenti:
                comment[sidi] = commenti

        self._save(
            sid, nparam,
            np.array(names, dtype='|U8'),
            np.array(vtypes, dtype='|U1'),
            np.array(svals, dtype='|U8'),
            np.array(ivals, dtype=idtype),
            np.array(fvals, dtype=self.model.fdtype),
            ifile=ifile, comment=comment,
        )
        self.sort()
        self.cards = []

    def _save(self, sid, nparam, param_names, value_types, str_values, int_values, float_values,
              ifile=None, comment=None) -> None:
        ncards = len(sid)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.sid) != 0:
            ifile = np.hstack([self.ifile, ifile])
            sid = np.hstack([self.sid, sid])
            nparam = np.hstack([self.nparam, nparam])
            param_names = np.hstack([self.param_names, param_names])
            value_types = np.hstack([self.value_types, value_types])
            str_values = np.hstack([self.str_values, str_values])
            int_values = np.hstack([self.int_values, int_values])
            float_values = np.hstack([self.float_values, float_values])
        save_ifile_comment(self, ifile, comment)
        self.sid = sid
        self.nparam = nparam
        self.param_names = param_names
        self.value_types = value_types
        self.str_values = str_values
        self.int_values = int_values
        self.float_values = float_values
        self.n = len(ifile)

    @property
    def iparam(self) -> np.ndarray:
        return make_idim(self.n, self.nparam)

    def __apply_slice__(self, card: ROTPARM, i: np.ndarray) -> None:
        self._slice_comment(card, i)
        card.n = len(i)
        card.ifile = self.ifile[i]
        card.sid = self.sid[i]
        card.nparam = self.nparam[i]
        iparam = self.iparam
        card.param_names = hslice_by_idim(i, iparam, self.param_names)
        card.value_types = hslice_by_idim(i, iparam, self.value_types)
        card.str_values = hslice_by_idim(i, iparam, self.str_values)
        card.int_values = hslice_by_idim(i, iparam, self.int_values)
        card.float_values = hslice_by_idim(i, iparam, self.float_values)

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        pass

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        pass

    @property
    def max_id(self) -> int:
        return int(self.sid.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for idx, (ip0, ip1) in enumerate(self.iparam):
            pairs = [
                (str(self.param_names[j]),
                 _unpack_param_value(str(self.value_types[j]), str(self.str_values[j]),
                                     int(self.int_values[j]), float(self.float_values[j])))
                for j in range(ip0, ip1)
            ]
            list_fields: list[Any] = ['ROTPARM', int(self.sid[idx])]
            for k, (pname, pval) in enumerate(pairs[:3]):
                list_fields.extend([pname, pval])
            if len(pairs) > 3:
                # pad first line to 8 fields (blank field 8)
                while len(list_fields) < 9:
                    list_fields.append(None)
                for pname, pval in pairs[3:]:
                    list_fields.extend([pname, pval])
            bdf_file.write(print_card(list_fields))
        return


class CBEAR2(Element):
    """
    SOL 414 Rotor Bearing Element Connection (NX / Simcenter Nastran)

    +--------+-----+-----+----+----+-----+
    |   1    |  2  |  3  |  4 |  5 |  6  |
    +========+=====+=====+====+====+=====+
    | CBEAR2 | EID | PID | GA | GB | CID |
    +--------+-----+-----+----+----+-----+
    """
    _skip_equal_check = ['allowed_properties', 'all_properties']

    @Element.clear_check
    def clear(self) -> None:
        self.element_id = np.array([], dtype='int32')
        self.property_id = np.array([], dtype='int32')
        self.nodes = np.zeros((0, 2), dtype='int32')
        self.coord_id = np.array([], dtype='int32')

    def add(self, eid: int, pid: int, nids: list[int], cid: int=0,
            ifile: int=0, comment: str='') -> int:
        """Creates a CBEAR2 card"""
        pidi = eid if pid is None else int(pid)
        self.cards.append((eid, pidi, nids, cid, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """Adds a CBEAR2 card from ``BDF.add_card(...)``"""
        eid = integer(card, 1, 'eid')
        pid = integer_or_blank(card, 2, 'pid', default=eid)
        ga = integer(card, 3, 'ga')
        gb = integer(card, 4, 'gb')
        cid = integer_or_blank(card, 5, 'cid', default=0)
        assert len(card) <= 6, f'len(CBEAR2 card) = {len(card):d}\ncard={card}'
        self.cards.append((eid, pid, [ga, gb], cid, ifile, comment))
        self.n += 1
        return self.n - 1

    @Element.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        element_id = np.zeros(ncards, dtype=idtype)
        property_id = np.zeros(ncards, dtype=idtype)
        nodes = np.zeros((ncards, 2), dtype=idtype)
        coord_id = np.zeros(ncards, dtype=idtype)
        comment = {}

        for icard, card in enumerate(self.cards):
            (eid, pid, nids, cid, ifilei, commenti) = card
            ifile[icard] = ifilei
            element_id[icard] = eid
            property_id[icard] = pid
            nodes[icard, :] = nids
            coord_id[icard] = cid
            if commenti:
                comment[eid] = commenti

        self._save(element_id, property_id, nodes, coord_id, ifile=ifile, comment=comment)
        self.sort()
        self.cards = []

    def _save(self, element_id: np.ndarray, property_id: np.ndarray,
              nodes: np.ndarray, coord_id: np.ndarray,
              ifile=None, comment=None) -> None:
        ncards = len(element_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.element_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            element_id = np.hstack([self.element_id, element_id])
            property_id = np.hstack([self.property_id, property_id])
            nodes = np.vstack([self.nodes, nodes])
            coord_id = np.hstack([self.coord_id, coord_id])
        save_ifile_comment(self, ifile, comment)
        self.element_id = element_id
        self.property_id = property_id
        self.nodes = nodes
        self.coord_id = coord_id
        self.n = len(ifile)

    def __apply_slice__(self, elem: CBEAR2, i: np.ndarray) -> None:
        self._slice_comment(elem, i)
        elem.n = len(i)
        elem.ifile = self.ifile[i]
        elem.element_id = self.element_id[i]
        elem.property_id = self.property_id[i]
        elem.nodes = self.nodes[i, :]
        elem.coord_id = self.coord_id[i]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['property_id'].append(self.property_id)
        used_dict['node_id'].append(self.nodes.ravel())
        cids = self.coord_id[self.coord_id > 0]
        if len(cids):
            used_dict['coord_id'].append(cids)

    @property
    def all_properties(self) -> list[Any]:
        return [self.model.pbear2]

    @property
    def allowed_properties(self) -> list[Any]:
        all_props = self.all_properties
        props = [prop for prop in all_props if prop.n > 0]
        assert len(props) > 0, f'{self.type}: all_props={all_props}'
        return props

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        nid = self.model.grid.node_id
        cid = self.model.coord.coord_id
        pids = hstack_msg([prop.property_id for prop in self.allowed_properties],
                          msg=f'no bearing properties for {self.type}')
        pids.sort()
        geom_check(self, missing,
                   node=(nid, self.nodes),
                   property_id=(pids, self.property_id),
                   coord=(cid, self.coord_id))

    @property
    def max_id(self) -> int:
        return max(self.element_id.max(), self.property_id.max(),
                   self.nodes.max(), self.coord_id.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        eids = array_str(self.element_id, size=size)
        pids = array_str(self.property_id, size=size)
        nodes = array_str(self.nodes, size=size)
        cids = array_default_int(self.coord_id, default=0, size=size)
        for eid, pid, (ga, gb), cid in zip(eids, pids, nodes, cids):
            list_fields = ['CBEAR2', eid, pid, ga, gb, cid]
            bdf_file.write(print_card(list_fields))
        return


class PBEAR2(Property):
    """
    SOL 414 Rotor Bearing Property (NX / Simcenter Nastran)

    +--------+--------+--------+--------+--------+--------+--------+--------+--------+
    |   1    |   2    |   3    |   4    |   5    |   6    |   7    |   8    |   9    |
    +========+========+========+========+========+========+========+========+========+
    | PBEAR2 |  PID   |  TYPE  |        |        |        |        |        |        |
    +--------+--------+--------+--------+--------+--------+--------+--------+--------+
    |        | PARAM1 | VALUE1 | PARAM2 | VALUE2 | PARAM3 | VALUE3 | PARAM4 | VALUE4 |
    +--------+--------+--------+--------+--------+--------+--------+--------+--------+
    """
    @Property.clear_check
    def clear(self) -> None:
        self.property_id = np.array([], dtype='int32')
        self.bear_type = np.array([], dtype='|U8')
        self.nparam = np.array([], dtype='int32')
        self.param_names = np.array([], dtype='|U8')
        self.value_types = np.array([], dtype='|U1')
        self.str_values = np.array([], dtype='|U8')
        self.int_values = np.array([], dtype='int32')
        self.float_values = np.array([], dtype=self.model.fdtype)

    def add(self, pid: int, bear_type: str,
            params: dict[str, int | float | str] | list[tuple[str, int | float | str]],
            ifile: int=0, comment: str='') -> int:
        """Creates a PBEAR2 card"""
        pairs = list(params.items()) if isinstance(params, dict) else list(params)
        self.cards.append((pid, bear_type, pairs, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """Adds a PBEAR2 card from ``BDF.add_card(...)``"""
        pid = integer(card, 1, 'pid')
        bear_type = string_or_blank(card, 2, 'type', default='BEAR')
        nfields = len(card)
        pairs: list[tuple[str, int | float | str]] = []
        istart = 9
        while istart < nfields:
            for offset in (0, 2, 4, 6):
                idx = istart + offset
                if idx < nfields and card.field(idx) is not None:
                    pname = string(card, idx, f'param_{idx}')
                    pval = integer_double_string_or_blank(card, idx + 1, f'val_{pname}')
                    assert pval is not None, f'PBEAR2 pid={pid}: missing value for {pname}\ncard={card}'
                    pairs.append((pname, pval))
            istart += 8
        self.cards.append((pid, bear_type, pairs, ifile, comment))
        self.n += 1
        return self.n - 1

    @Property.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        property_id = np.zeros(ncards, dtype=idtype)
        bear_type = np.zeros(ncards, dtype='|U8')
        nparam = np.zeros(ncards, dtype='int32')
        names: list[str] = []
        vtypes: list[str] = []
        svals: list[str] = []
        ivals: list[int] = []
        fvals: list[float] = []
        comment = {}

        for icard, card in enumerate(self.cards):
            (pid, btype, pairs, ifilei, commenti) = card
            ifile[icard] = ifilei
            property_id[icard] = pid
            bear_type[icard] = btype
            nparam[icard] = len(pairs)
            for pname, pval in pairs:
                vt, sv, iv, fv = _pack_param_value(pval)
                names.append(pname)
                vtypes.append(vt)
                svals.append(sv)
                ivals.append(iv)
                fvals.append(fv)
            if commenti:
                comment[pid] = commenti

        self._save(
            property_id, bear_type, nparam,
            np.array(names, dtype='|U8'),
            np.array(vtypes, dtype='|U1'),
            np.array(svals, dtype='|U8'),
            np.array(ivals, dtype=idtype),
            np.array(fvals, dtype=self.model.fdtype),
            ifile=ifile, comment=comment,
        )
        self.sort()
        self.cards = []

    def _save(self, property_id, bear_type, nparam,
              param_names, value_types, str_values, int_values, float_values,
              ifile=None, comment=None) -> None:
        ncards = len(property_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.property_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            property_id = np.hstack([self.property_id, property_id])
            bear_type = np.hstack([self.bear_type, bear_type])
            nparam = np.hstack([self.nparam, nparam])
            param_names = np.hstack([self.param_names, param_names])
            value_types = np.hstack([self.value_types, value_types])
            str_values = np.hstack([self.str_values, str_values])
            int_values = np.hstack([self.int_values, int_values])
            float_values = np.hstack([self.float_values, float_values])
        save_ifile_comment(self, ifile, comment)
        self.property_id = property_id
        self.bear_type = bear_type
        self.nparam = nparam
        self.param_names = param_names
        self.value_types = value_types
        self.str_values = str_values
        self.int_values = int_values
        self.float_values = float_values
        self.n = len(ifile)

    @property
    def iparam(self) -> np.ndarray:
        return make_idim(self.n, self.nparam)

    def __apply_slice__(self, prop: PBEAR2, i: np.ndarray) -> None:
        self._slice_comment(prop, i)
        prop.n = len(i)
        prop.ifile = self.ifile[i]
        prop.property_id = self.property_id[i]
        prop.bear_type = self.bear_type[i]
        prop.nparam = self.nparam[i]
        iparam = self.iparam
        prop.param_names = hslice_by_idim(i, iparam, self.param_names)
        prop.value_types = hslice_by_idim(i, iparam, self.value_types)
        prop.str_values = hslice_by_idim(i, iparam, self.str_values)
        prop.int_values = hslice_by_idim(i, iparam, self.int_values)
        prop.float_values = hslice_by_idim(i, iparam, self.float_values)

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        pass

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        pass

    @property
    def max_id(self) -> int:
        return int(self.property_id.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for idx, (ip0, ip1) in enumerate(self.iparam):
            list_fields: list[Any] = [
                'PBEAR2', int(self.property_id[idx]), str(self.bear_type[idx]),
            ]
            if ip1 > ip0:
                list_fields.extend([None] * 6)
                for j in range(ip0, ip1):
                    pname = str(self.param_names[j])
                    pval = _unpack_param_value(
                        str(self.value_types[j]), str(self.str_values[j]),
                        int(self.int_values[j]), float(self.float_values[j]),
                    )
                    list_fields.extend([pname, pval])
            bdf_file.write(print_card(list_fields))
        return


class OMEGA1(VectorizedBaseCard):
    """
    SOL 414 Rotor Rotation Speed Range (NX / Simcenter Nastran)

    +--------+-----+--------+--------+---------+
    |   1    |  2  |   3    |   4    |    5    |
    +========+=====+========+========+=========+
    | OMEGA1 | SID | OMEGA1 | DOMEGA | NDOMEGA |
    +--------+-----+--------+--------+---------+
    """
    _id_name = 'sid'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.sid = np.array([], dtype='int32')
        self.omega1 = np.array([], dtype=fdtype)
        self.domega = np.array([], dtype=fdtype)
        self.ndomega = np.array([], dtype='int32')

    def add(self, sid: int, omega1: float, domega: float, ndomega: int=1,
            ifile: int=0, comment: str='') -> int:
        """Creates an OMEGA1 card"""
        self.cards.append((sid, omega1, domega, ndomega, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """Adds an OMEGA1 card from ``BDF.add_card(...)``"""
        sid = integer(card, 1, 'sid')
        omega1 = double(card, 2, 'omega1')
        domega = double(card, 3, 'domega')
        ndomega = integer_or_blank(card, 4, 'ndomega', default=1)
        assert len(card) <= 5, f'len(OMEGA1 card) = {len(card):d}\ncard={card}'
        self.cards.append((sid, omega1, domega, ndomega, ifile, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        sid = np.zeros(ncards, dtype=idtype)
        omega1 = np.zeros(ncards, dtype=fdtype)
        domega = np.zeros(ncards, dtype=fdtype)
        ndomega = np.zeros(ncards, dtype='int32')
        comment = {}

        for icard, card in enumerate(self.cards):
            (sidi, o1, do, ndo, ifilei, commenti) = card
            ifile[icard] = ifilei
            sid[icard] = sidi
            omega1[icard] = o1
            domega[icard] = do
            ndomega[icard] = ndo
            if commenti:
                comment[sidi] = commenti

        self._save(sid, omega1, domega, ndomega, ifile=ifile, comment=comment)
        self.sort()
        self.cards = []

    def _save(self, sid: np.ndarray, omega1: np.ndarray,
              domega: np.ndarray, ndomega: np.ndarray,
              ifile=None, comment=None) -> None:
        ncards = len(sid)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.sid) != 0:
            ifile = np.hstack([self.ifile, ifile])
            sid = np.hstack([self.sid, sid])
            omega1 = np.hstack([self.omega1, omega1])
            domega = np.hstack([self.domega, domega])
            ndomega = np.hstack([self.ndomega, ndomega])
        save_ifile_comment(self, ifile, comment)
        self.sid = sid
        self.omega1 = omega1
        self.domega = domega
        self.ndomega = ndomega
        self.n = len(ifile)

    def __apply_slice__(self, card: OMEGA1, i: np.ndarray) -> None:
        self._slice_comment(card, i)
        card.n = len(i)
        card.ifile = self.ifile[i]
        card.sid = self.sid[i]
        card.omega1 = self.omega1[i]
        card.domega = self.domega[i]
        card.ndomega = self.ndomega[i]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        pass

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        pass

    @property
    def max_id(self) -> int:
        return int(self.sid.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for sid, o1, do, ndo in zip(self.sid, self.omega1, self.domega, self.ndomega):
            list_fields = ['OMEGA1', int(sid), float(o1), float(do), int(ndo)]
            bdf_file.write(print_card(list_fields))
        return
