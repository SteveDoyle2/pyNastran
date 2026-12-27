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
    integer, string,
    integer_or_blank, integer_double_or_blank,
)

from pyNastran.bdfv.cards.base_card import (
    VectorizedBaseCard, Element, Property, parse_check,
    hslice_by_idim, make_idim, save_ifile_comment,
    remove_unused_duplicate)
from pyNastran.bdfv.utils import hstack_msg
from pyNastran.bdfv.cards.write_utils import (
    get_print_card_size, array_str, array_default_int)
from pyNastran.bdfv.bdf_interface.geom_check import geom_check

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
        self.values = np.zeros((0, 6), dtype='float64')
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
        values = np.array(values_list, dtype='float64').reshape(-1, 6)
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
            prop.values = np.zeros((0, 6), dtype='float64')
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
