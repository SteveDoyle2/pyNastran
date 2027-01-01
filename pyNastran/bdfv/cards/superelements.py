from __future__ import annotations
from typing import Any, Optional, TYPE_CHECKING
import numpy as np

from pyNastran.bdf.cards.base_card import expand_thru, expand_thru_by
from pyNastran.bdf.field_writer_8 import print_card_8
from pyNastran.bdf.field_writer_16 import print_card_16
from pyNastran.bdf.bdf_interface.assign_type import (
    integer, double, string,
    integer_or_blank, double_or_blank, string_or_blank,
    integer_string_or_blank, integer_double_or_blank,
)
from pyNastran.utils.numpy_utils import integer_types

from pyNastran.bdfv.bdf_interface.geom_check import geom_check, stack_ids, stack_node_ids
from pyNastran.bdfv.cards.base_card import (
    VectorizedBaseCard, hslice_by_idim, make_idim,
    parse_check, save_ifile_comment,
)
from pyNastran.bdfv.cards.write_utils import (
    array_str, array_default_int, array_float, get_print_card_size,
)

if TYPE_CHECKING:
    from pyNastran.bdf.bdf_interface.bdf_card import BDFCard
    from pyNastran.bdfv.bdf import BDF
    from pyNastran.bdfv.types import TextIOLike


def _all_superelement_node_ids(model: BDF) -> np.ndarray:
    """Gets sorted, unique node IDs from model and all its superelement sub-models."""
    nids = stack_node_ids(model)
    if not model.superelement_models:
        return nids
    parts = [nids] if len(nids) else []
    for se in model.superelement_models.values():
        se_nids = stack_node_ids(se)
        if len(se_nids):
            parts.append(se_nids)
    if not parts:
        return np.array([], dtype='int32')
    return np.unique(np.hstack(parts))


def _all_superelement_element_ids(model: BDF) -> np.ndarray:
    """Gets sorted, unique element IDs from model and all its superelement sub-models."""
    eids = stack_ids(model.element_cards, 'element_id')
    if not model.superelement_models:
        return eids
    parts = [eids] if len(eids) else []
    for se in model.superelement_models.values():
        se_eids = stack_ids(se.element_cards, 'element_id')
        if len(se_eids):
            parts.append(se_eids)
    if not parts:
        return np.array([], dtype='int32')
    return np.unique(np.hstack(parts))


class SETREE(VectorizedBaseCard):
    """
    Superelement Tree Definition

    +--------+------+-------+-------+-------+-------+-------+-------+-------+
    |   1    |   2  |   3   |   4   |   5   |   6   |   7   |   8   |   9   |
    +========+======+=======+=======+=======+=======+=======+=======+=======+
    | SETREE | SEID | SEUP1 | SEUP2 | SEUP3 | SEUP4 | SEUP5 | SEUP6 | SEUP7 |
    +--------+------+-------+-------+-------+-------+-------+-------+-------+
    """
    _id_name = 'seid'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.seid = np.array([], dtype='int32')
        self.nsuperelements = np.array([], dtype='int32')
        self.superelements = np.array([], dtype='int32')

    def add(self, seid: int, superelements: list[int],
            comment: str='') -> int:
        if isinstance(superelements, integer_types):
            superelements = [superelements]
        superelements = expand_thru(superelements, set_fields=False, sort_fields=False)
        self.cards.append((seid, superelements, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        seid = integer(card, 1, 'seid')
        superelements_raw = []
        nfields = len(card)
        for i in range(2, nfields):
            val = integer_string_or_blank(card, i, f'seup{i-1}')
            if val is not None:
                superelements_raw.append(val)
        assert len(superelements_raw) >= 1, f'SETREE card={card}'
        superelements = expand_thru(superelements_raw, set_fields=False, sort_fields=False)
        self.cards.append((seid, superelements, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        seid = np.zeros(ncards, dtype='int32')
        nsuperelements = np.zeros(ncards, dtype='int32')
        all_superelements = []
        for icard, card in enumerate(self.cards):
            (seidi, superelementsi, comment) = card
            seid[icard] = seidi
            nsuperelements[icard] = len(superelementsi)
            all_superelements.extend(superelementsi)
        superelements = np.array(all_superelements, dtype='int32')
        self._save(seid, nsuperelements, superelements)
        self.cards = []

    def _save(self, seid, nsuperelements, superelements):
        if len(self.seid) != 0:
            seid = np.hstack([self.seid, seid])
            nsuperelements = np.hstack([self.nsuperelements, nsuperelements])
            superelements = np.hstack([self.superelements, superelements])
        self.seid = seid
        self.nsuperelements = nsuperelements
        self.superelements = superelements
        self.n = len(seid)

    def __apply_slice__(self, card: SETREE, i: np.ndarray) -> None:
        card.n = len(i)
        card.seid = self.seid[i]
        idim = self.idim
        card.superelements = hslice_by_idim(i, idim, self.superelements)
        card.nsuperelements = self.nsuperelements[i]

    @property
    def idim(self) -> np.ndarray:
        return make_idim(self.n, self.nsuperelements)

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        pass

    def geom_check(self, missing: dict[str, np.ndarray]):
        pass

    @property
    def max_id(self) -> int:
        return max(self.seid.max(), self.superelements.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for seid, (idim0, idim1) in zip(self.seid, self.idim):
            superelements = self.superelements[idim0:idim1].tolist()
            list_fields = ['SETREE', seid] + superelements
            bdf_file.write(print_card(list_fields))


class SENQSET(VectorizedBaseCard):
    """
    Superelement Number of Internally Generated Scalar Points

    +---------+------+---+
    |    1    |   2  | 3 |
    +=========+======+===+
    | SENQSET | SEID | N |
    +---------+------+---+
    """
    _id_name = 'set_id'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.set_id = np.array([], dtype='int32')
        self.n_val = np.array([], dtype='int32')

    def add(self, set_id: int, n: int=0, comment: str='') -> int:
        self.cards.append((set_id, n, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        set_id = integer(card, 1, 'set_id')
        n = integer_or_blank(card, 2, 'n', default=0)
        assert len(card) <= 3, f'len(SENQSET card) = {len(card):d}\ncard={card}'
        self.cards.append((set_id, n, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        set_id = np.zeros(ncards, dtype='int32')
        n_val = np.zeros(ncards, dtype='int32')
        for icard, card in enumerate(self.cards):
            (set_idi, ni, comment) = card
            set_id[icard] = set_idi
            n_val[icard] = ni
        self._save(set_id, n_val)
        self.cards = []

    def _save(self, set_id, n_val):
        if len(self.set_id) != 0:
            set_id = np.hstack([self.set_id, set_id])
            n_val = np.hstack([self.n_val, n_val])
        self.set_id = set_id
        self.n_val = n_val
        self.n = len(set_id)

    def __apply_slice__(self, card: SENQSET, i: np.ndarray) -> None:
        card.n = len(i)
        card.set_id = self.set_id[i]
        card.n_val = self.n_val[i]

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        pass

    def geom_check(self, missing: dict[str, np.ndarray]):
        pass

    @property
    def max_id(self) -> int:
        return self.set_id.max()

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for set_id, n in zip(self.set_id, self.n_val):
            list_fields = ['SENQSET', set_id, n]
            bdf_file.write(print_card(list_fields))


class SEBULK(VectorizedBaseCard):
    """
    Superelement Bulk Data Definition

    +--------+------+--------+-------+--------+------+------+--------+
    |   1    |   2  |   3    |   4   |   5    |  6   |   7  |   8    |
    +========+======+========+=======+========+======+======+========+
    | SEBULK | SEID |  TYPE  | RSEID | METHOD | TOL  | LOC  | UNITNO |
    +--------+------+--------+-------+--------+------+------+--------+
    """
    _id_name = 'seid'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.seid = np.array([], dtype='int32')
        self.superelement_type = np.array([], dtype='|U8')
        self.rseid = np.array([], dtype='int32')
        self.method = np.array([], dtype='|U8')
        self.tol = np.array([], dtype=self.model.fdtype)
        self.loc = np.array([], dtype='|U4')
        self.unitno = np.array([], dtype='int32')

    def add(self, seid: int, superelement_type: str, rseid: int=0,
            method: str='AUTO', tol: float=1e-5, loc: str='YES',
            unitno: int=0, comment: str='') -> int:
        self.cards.append((seid, superelement_type, rseid, method, tol, loc, unitno, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        seid = integer(card, 1, 'seid')
        superelement_type = string(card, 2, 'superelement_type')
        rseid = integer_or_blank(card, 3, 'rseid', default=0)
        method = string_or_blank(card, 4, 'method', default='AUTO')
        tol = double_or_blank(card, 5, 'tol', default=1e-5)
        loc = string_or_blank(card, 6, 'loc', default='YES')
        unitno = integer_or_blank(card, 7, 'unitno', default=0)
        assert len(card) <= 8, f'len(SEBULK card) = {len(card):d}\ncard={card}'
        self.cards.append((seid, superelement_type, rseid, method, tol, loc, unitno, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        seid = np.zeros(ncards, dtype='int32')
        superelement_type = np.full(ncards, '', dtype='|U8')
        rseid = np.zeros(ncards, dtype='int32')
        method = np.full(ncards, '', dtype='|U8')
        tol = np.zeros(ncards, dtype=self.model.fdtype)
        loc = np.full(ncards, '', dtype='|U4')
        unitno = np.zeros(ncards, dtype='int32')
        for icard, card in enumerate(self.cards):
            (seidi, se_typei, rseidi, methodi, toli, loci, unitnoi, comment) = card
            seid[icard] = seidi
            superelement_type[icard] = se_typei
            rseid[icard] = rseidi
            method[icard] = methodi
            tol[icard] = toli
            loc[icard] = loci
            unitno[icard] = unitnoi if unitnoi is not None else 0
        self._save(seid, superelement_type, rseid, method, tol, loc, unitno)
        self.cards = []

    def _save(self, seid, superelement_type, rseid, method, tol, loc, unitno):
        if len(self.seid) != 0:
            seid = np.hstack([self.seid, seid])
            superelement_type = np.hstack([self.superelement_type, superelement_type])
            rseid = np.hstack([self.rseid, rseid])
            method = np.hstack([self.method, method])
            tol = np.hstack([self.tol, tol])
            loc = np.hstack([self.loc, loc])
            unitno = np.hstack([self.unitno, unitno])
        self.seid = seid
        self.superelement_type = superelement_type
        self.rseid = rseid
        self.method = method
        self.tol = tol
        self.loc = loc
        self.unitno = unitno
        self.n = len(seid)

    def __apply_slice__(self, card: SEBULK, i: np.ndarray) -> None:
        card.n = len(i)
        card.seid = self.seid[i]
        card.superelement_type = self.superelement_type[i]
        card.rseid = self.rseid[i]
        card.method = self.method[i]
        card.tol = self.tol[i]
        card.loc = self.loc[i]
        card.unitno = self.unitno[i]

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        pass

    def geom_check(self, missing: dict[str, np.ndarray]):
        pass

    @property
    def max_id(self) -> int:
        return max(self.seid.max(), self.rseid.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for seid, se_type, rseid, method, tol, loc, unitno in zip(
                self.seid, self.superelement_type, self.rseid,
                self.method, self.tol, self.loc, self.unitno):
            unitno_val = unitno if unitno != 0 else None
            list_fields = ['SEBULK', seid, se_type, rseid, method, tol, loc, unitno_val]
            bdf_file.write(print_card(list_fields))


class SEBNDRY(VectorizedBaseCard):
    """
    Superelement Boundary Grid Point Definition

    +---------+-------+-------+-------+-------+-------+-------+-------+-------+
    |    1    |   2   |   3   |   4   |   5   |   6   |   7   |   8   |   9   |
    +=========+=======+=======+=======+=======+=======+=======+=======+=======+
    | SEBNDRY | SEIDA | SEIDB | GIDA1 | GIDA2 | GIDA3 | GIDA4 | GIDA5 | GIDA6 |
    +---------+-------+-------+-------+-------+-------+-------+-------+-------+
    """
    _id_name = 'seid_a'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.seid_a = np.array([], dtype='int32')
        self.seid_b = np.array([], dtype='int32')
        self.nids = np.array([], dtype='int32')
        self.nnodes = np.array([], dtype='int32')

    def add(self, seid_a: int, seid_b: int, ids: list[int],
            comment: str='') -> int:
        if isinstance(ids, integer_types):
            ids = [ids]
        ids = expand_thru(ids, set_fields=False, sort_fields=False)
        self.cards.append((seid_a, seid_b, ids, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        seid_a = integer(card, 1, 'seid_a')
        seid_b_raw = integer_string_or_blank(card, 2, 'seid_b')
        if seid_b_raw is None or seid_b_raw == 'ALL':
            seid_b = -1  # encode 'ALL' as -1
        else:
            seid_b = seid_b_raw
        nfields = len(card)
        ids_raw = []
        for i in range(3, nfields):
            val = integer_string_or_blank(card, i, f'gida{i-2}')
            if val is not None:
                ids_raw.append(val)
        assert len(ids_raw) >= 1, f'SEBNDRY card={card}'
        ids = expand_thru(ids_raw, set_fields=False, sort_fields=False)
        self.cards.append((seid_a, seid_b, ids, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        seid_a = np.zeros(ncards, dtype='int32')
        seid_b = np.zeros(ncards, dtype='int32')
        nnodes = np.zeros(ncards, dtype='int32')
        all_nids = []
        for icard, card in enumerate(self.cards):
            (seid_ai, seid_bi, idsi, comment) = card
            seid_a[icard] = seid_ai
            seid_b[icard] = seid_bi
            nnodes[icard] = len(idsi)
            all_nids.extend(idsi)
        nids = np.array(all_nids, dtype=idtype)
        self._save(seid_a, seid_b, nids, nnodes)
        self.cards = []

    def _save(self, seid_a, seid_b, nids, nnodes):
        if len(self.seid_a) != 0:
            seid_a = np.hstack([self.seid_a, seid_a])
            seid_b = np.hstack([self.seid_b, seid_b])
            nids = np.hstack([self.nids, nids])
            nnodes = np.hstack([self.nnodes, nnodes])
        self.seid_a = seid_a
        self.seid_b = seid_b
        self.nids = nids
        self.nnodes = nnodes
        self.n = len(seid_a)

    def __apply_slice__(self, card: SEBNDRY, i: np.ndarray) -> None:
        card.n = len(i)
        card.seid_a = self.seid_a[i]
        card.seid_b = self.seid_b[i]
        idim = self.idim
        card.nids = hslice_by_idim(i, idim, self.nids)
        card.nnodes = self.nnodes[i]

    @property
    def idim(self) -> np.ndarray:
        return make_idim(self.n, self.nnodes)

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        used_dict['node_id'].append(self.nids)

    def geom_check(self, missing: dict[str, np.ndarray]):
        nid = _all_superelement_node_ids(self.model)
        geom_check(self, missing, node=(nid, self.nids))

    @property
    def max_id(self) -> int:
        return max(self.seid_a.max(), self.nids.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for seid_a, seid_b, (idim0, idim1) in zip(
                self.seid_a, self.seid_b, self.idim):
            nids = self.nids[idim0:idim1].tolist()
            seid_b_val = 'ALL' if seid_b == -1 else seid_b
            list_fields = ['SEBNDRY', seid_a, seid_b_val] + nids
            bdf_file.write(print_card(list_fields))


class SECONCT(VectorizedBaseCard):
    """
    Superelement Boundary Connection

    +---------+-------+-------+------+------+------+------+------+------+
    |    1    |   2   |   3   |  4   |   5  |  6   |  7   |  8   |  9   |
    +=========+=======+=======+======+======+======+======+======+======+
    | SECONCT | SEIDA | SEIDB | TOL  | LOC  |      |      |      |      |
    +---------+-------+-------+------+------+------+------+------+------+
    |         | GIDA1 | GIDB1 | GIDA2| GIDB2| GIDA3| GIDB3|      |      |
    +---------+-------+-------+------+------+------+------+------+------+
    """
    _id_name = 'seid_a'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.seid_a = np.array([], dtype='int32')
        self.seid_b = np.array([], dtype='int32')
        self.tol = np.array([], dtype=self.model.fdtype)
        self.loc = np.array([], dtype='|U4')
        self.nodes_a = np.array([], dtype='int32')
        self.nodes_b = np.array([], dtype='int32')
        self.nnodes = np.array([], dtype='int32')

    def add(self, seid_a: int, seid_b: int, tol: float=1e-5,
            loc: str='YES', nodes_a: list[int]=None,
            nodes_b: list[int]=None, comment: str='') -> int:
        if nodes_a is None:
            nodes_a = []
        if nodes_b is None:
            nodes_b = []
        self.cards.append((seid_a, seid_b, tol, loc, nodes_a, nodes_b, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        seid_a = integer(card, 1, 'seid_a')
        seid_b = integer(card, 2, 'seid_b')
        tol = double_or_blank(card, 3, 'tol', default=1e-5)
        loc = string_or_blank(card, 4, 'loc', default='YES')
        # fields 5-8 are blank
        nfields = len(card)
        nodes_a = []
        nodes_b = []
        i = 9
        while i < nfields:
            nid_a = integer_or_blank(card, i, f'gida{len(nodes_a)+1}')
            nid_b = integer_or_blank(card, i + 1, f'gidb{len(nodes_b)+1}')
            if nid_a is not None and nid_b is not None:
                nodes_a.append(nid_a)
                nodes_b.append(nid_b)
            i += 2
        self.cards.append((seid_a, seid_b, tol, loc, nodes_a, nodes_b, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        seid_a = np.zeros(ncards, dtype='int32')
        seid_b = np.zeros(ncards, dtype='int32')
        tol = np.zeros(ncards, dtype=self.model.fdtype)
        loc = np.full(ncards, '', dtype='|U4')
        nnodes = np.zeros(ncards, dtype='int32')
        all_nodes_a = []
        all_nodes_b = []
        for icard, card in enumerate(self.cards):
            (seid_ai, seid_bi, toli, loci, nodes_ai, nodes_bi, comment) = card
            seid_a[icard] = seid_ai
            seid_b[icard] = seid_bi
            tol[icard] = toli
            loc[icard] = loci
            nnodes[icard] = len(nodes_ai)
            all_nodes_a.extend(nodes_ai)
            all_nodes_b.extend(nodes_bi)
        nodes_a = np.array(all_nodes_a, dtype=idtype)
        nodes_b = np.array(all_nodes_b, dtype=idtype)
        self._save(seid_a, seid_b, tol, loc, nodes_a, nodes_b, nnodes)
        self.cards = []

    def _save(self, seid_a, seid_b, tol, loc, nodes_a, nodes_b, nnodes):
        if len(self.seid_a) != 0:
            seid_a = np.hstack([self.seid_a, seid_a])
            seid_b = np.hstack([self.seid_b, seid_b])
            tol = np.hstack([self.tol, tol])
            loc = np.hstack([self.loc, loc])
            nodes_a = np.hstack([self.nodes_a, nodes_a])
            nodes_b = np.hstack([self.nodes_b, nodes_b])
            nnodes = np.hstack([self.nnodes, nnodes])
        self.seid_a = seid_a
        self.seid_b = seid_b
        self.tol = tol
        self.loc = loc
        self.nodes_a = nodes_a
        self.nodes_b = nodes_b
        self.nnodes = nnodes
        self.n = len(seid_a)

    def __apply_slice__(self, card: SECONCT, i: np.ndarray) -> None:
        card.n = len(i)
        card.seid_a = self.seid_a[i]
        card.seid_b = self.seid_b[i]
        card.tol = self.tol[i]
        card.loc = self.loc[i]
        idim = self.idim
        card.nodes_a = hslice_by_idim(i, idim, self.nodes_a)
        card.nodes_b = hslice_by_idim(i, idim, self.nodes_b)
        card.nnodes = self.nnodes[i]

    @property
    def idim(self) -> np.ndarray:
        return make_idim(self.n, self.nnodes)

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        used_dict['node_id'].append(self.nodes_a)
        used_dict['node_id'].append(self.nodes_b)

    def geom_check(self, missing: dict[str, np.ndarray]):
        nid = _all_superelement_node_ids(self.model)
        all_nodes = np.hstack([self.nodes_a, self.nodes_b])
        geom_check(self, missing, node=(nid, all_nodes))

    @property
    def max_id(self) -> int:
        max_val = self.seid_a.max()
        if len(self.nodes_a) > 0:
            max_val = max(max_val, self.nodes_a.max(), self.nodes_b.max())
        return max_val

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for seid_a, seid_b, tol, loc, (idim0, idim1) in zip(
                self.seid_a, self.seid_b, self.tol, self.loc, self.idim):
            nodes_a = self.nodes_a[idim0:idim1]
            nodes_b = self.nodes_b[idim0:idim1]
            list_fields = ['SECONCT', seid_a, seid_b, tol, loc,
                           None, None, None, None]
            for nid_a, nid_b in zip(nodes_a, nodes_b):
                list_fields += [nid_a, nid_b]
            bdf_file.write(print_card(list_fields))


class SEELT(VectorizedBaseCard):
    """
    Superelement Element Connection

    +-------+------+------+------+------+------+------+------+------+
    |   1   |   2  |   3  |   4  |   5  |   6  |   7  |   8  |   9  |
    +=======+======+======+======+======+======+======+======+======+
    | SEELT | SEID | EID1 | EID2 | EID3 | EID4 | EID5 | EID6 | EID7 |
    +-------+------+------+------+------+------+------+------+------+
    """
    _id_name = 'seid'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.seid = np.array([], dtype='int32')
        self.element_ids = np.array([], dtype='int32')
        self.neids = np.array([], dtype='int32')

    def add(self, seid: int, eids: list[int], comment: str='') -> int:
        if isinstance(eids, integer_types):
            eids = [eids]
        eids = expand_thru(eids, set_fields=False, sort_fields=False)
        self.cards.append((seid, eids, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        seid = integer(card, 1, 'seid')
        nfields = len(card)
        eids_raw = []
        for i in range(2, nfields):
            val = integer_string_or_blank(card, i, f'eid{i-1}')
            if val is not None:
                eids_raw.append(val)
        eids = expand_thru(eids_raw, set_fields=False, sort_fields=False)
        self.cards.append((seid, eids, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        seid = np.zeros(ncards, dtype='int32')
        neids = np.zeros(ncards, dtype='int32')
        all_eids = []
        for icard, card in enumerate(self.cards):
            (seidi, eidsi, comment) = card
            seid[icard] = seidi
            neids[icard] = len(eidsi)
            all_eids.extend(eidsi)
        element_ids = np.array(all_eids, dtype=idtype)
        self._save(seid, element_ids, neids)
        self.cards = []

    def _save(self, seid, element_ids, neids):
        if len(self.seid) != 0:
            seid = np.hstack([self.seid, seid])
            element_ids = np.hstack([self.element_ids, element_ids])
            neids = np.hstack([self.neids, neids])
        self.seid = seid
        self.element_ids = element_ids
        self.neids = neids
        self.n = len(seid)

    def __apply_slice__(self, card: SEELT, i: np.ndarray) -> None:
        card.n = len(i)
        card.seid = self.seid[i]
        idim = self.idim
        card.element_ids = hslice_by_idim(i, idim, self.element_ids)
        card.neids = self.neids[i]

    @property
    def idim(self) -> np.ndarray:
        return make_idim(self.n, self.neids)

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        used_dict['element_id'].append(self.element_ids)

    def geom_check(self, missing: dict[str, np.ndarray]):
        all_eids = _all_superelement_element_ids(self.model)
        geom_check(self,
                   missing,
                   element_id=(all_eids, self.element_ids))

    @property
    def max_id(self) -> int:
        return max(self.seid.max(), self.element_ids.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for seid, (idim0, idim1) in zip(self.seid, self.idim):
            eids = self.element_ids[idim0:idim1].tolist()
            list_fields = ['SEELT', seid] + eids
            bdf_file.write(print_card(list_fields))


class SELOC(VectorizedBaseCard):
    """
    Superelement Location

    +-------+------+-----+-----+-----+-----+-----+-----+
    |   1   |   2  |  3  |  4  |  5  |  6  |  7  |  8  |
    +=======+======+=====+=====+=====+=====+=====+=====+
    | SELOC | SEID | PA1 | PA2 | PA3 | PB1 | PB2 | PB3 |
    +-------+------+-----+-----+-----+-----+-----+-----+
    """
    _id_name = 'seid'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.seid = np.array([], dtype='int32')
        self.nodes_seid = np.zeros((0, 3), dtype='int32')
        self.nodes_0 = np.zeros((0, 3), dtype='int32')

    def add(self, seid: int, nodes_seid: list[int], nodes_0: list[int],
            comment: str='') -> int:
        self.cards.append((seid, nodes_seid, nodes_0, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        seid = integer(card, 1, 'seid')
        nodes_seid = [integer(card, 2, 'PA1'),
                      integer(card, 3, 'PA2'),
                      integer(card, 4, 'PA3')]
        nodes_0 = [integer(card, 5, 'PB1'),
                   integer(card, 6, 'PB2'),
                   integer(card, 7, 'PB3')]
        assert len(card) <= 8, f'len(SELOC card) = {len(card):d}\ncard={card}'
        self.cards.append((seid, nodes_seid, nodes_0, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        seid = np.zeros(ncards, dtype='int32')
        nodes_seid = np.zeros((ncards, 3), dtype=idtype)
        nodes_0 = np.zeros((ncards, 3), dtype=idtype)
        for icard, card in enumerate(self.cards):
            (seidi, nodes_seidi, nodes_0i, comment) = card
            seid[icard] = seidi
            nodes_seid[icard, :] = nodes_seidi
            nodes_0[icard, :] = nodes_0i
        self._save(seid, nodes_seid, nodes_0)
        self.cards = []

    def _save(self, seid, nodes_seid, nodes_0):
        if len(self.seid) != 0:
            seid = np.hstack([self.seid, seid])
            nodes_seid = np.vstack([self.nodes_seid, nodes_seid])
            nodes_0 = np.vstack([self.nodes_0, nodes_0])
        self.seid = seid
        self.nodes_seid = nodes_seid
        self.nodes_0 = nodes_0
        self.n = len(seid)

    def __apply_slice__(self, card: SELOC, i: np.ndarray) -> None:
        card.n = len(i)
        card.seid = self.seid[i]
        card.nodes_seid = self.nodes_seid[i, :]
        card.nodes_0 = self.nodes_0[i, :]

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        used_dict['node_id'].append(self.nodes_seid.ravel())
        used_dict['node_id'].append(self.nodes_0.ravel())

    def geom_check(self, missing: dict[str, np.ndarray]):
        nid = _all_superelement_node_ids(self.model)
        all_nodes = np.hstack([self.nodes_seid.ravel(), self.nodes_0.ravel()])
        geom_check(self, missing, node=(nid, all_nodes))

    @property
    def max_id(self) -> int:
        return max(self.seid.max(), self.nodes_seid.max(), self.nodes_0.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for seid, nodes_s, nodes0 in zip(self.seid, self.nodes_seid, self.nodes_0):
            list_fields = ['SELOC', seid] + nodes_s.tolist() + nodes0.tolist()
            bdf_file.write(print_card(list_fields))


class SEMPLN(VectorizedBaseCard):
    """
    Superelement Mirror Plane

    +--------+------+-------+----+----+----+
    |   1    |   2  |   3   |  4 |  5 |  6 |
    +========+======+=======+====+====+====+
    | SEMPLN | SEID | PLANE | P1 | P2 | P3 |
    +--------+------+-------+----+----+----+
    """
    _id_name = 'seid'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.seid = np.array([], dtype='int32')
        self.nodes = np.zeros((0, 3), dtype='int32')

    def add(self, seid: int, nodes: list[int], comment: str='') -> int:
        self.cards.append((seid, nodes, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        seid = integer(card, 1, 'seid')
        plane = string(card, 2, 'plane')
        assert plane == 'PLANE', f'SEMPLN plane={plane!r}'
        p1 = integer(card, 3, 'p1')
        p2 = integer(card, 4, 'p2')
        p3 = integer(card, 5, 'p3')
        assert len(card) <= 6, f'len(SEMPLN card) = {len(card):d}\ncard={card}'
        self.cards.append((seid, [p1, p2, p3], comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        seid = np.zeros(ncards, dtype='int32')
        nodes = np.zeros((ncards, 3), dtype=idtype)
        for icard, card in enumerate(self.cards):
            (seidi, nodesi, comment) = card
            seid[icard] = seidi
            nodes[icard, :] = nodesi
        self._save(seid, nodes)
        self.cards = []

    def _save(self, seid, nodes):
        if len(self.seid) != 0:
            seid = np.hstack([self.seid, seid])
            nodes = np.vstack([self.nodes, nodes])
        self.seid = seid
        self.nodes = nodes
        self.n = len(seid)

    def __apply_slice__(self, card: SEMPLN, i: np.ndarray) -> None:
        card.n = len(i)
        card.seid = self.seid[i]
        card.nodes = self.nodes[i, :]

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        used_dict['node_id'].append(self.nodes.ravel())

    def geom_check(self, missing: dict[str, np.ndarray]):
        nid = self.model.grid.node_id
        geom_check(self, missing, node=(nid, self.nodes.ravel()))

    @property
    def max_id(self) -> int:
        return max(self.seid.max(), self.nodes.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for seid, nodes in zip(self.seid, self.nodes):
            list_fields = ['SEMPLN', seid, 'PLANE'] + nodes.tolist()
            bdf_file.write(print_card(list_fields))


class SELABEL(VectorizedBaseCard):
    """
    Superelement Label

    +---------+------+-------------------------------+
    |    1    |   2  |  3-9                          |
    +=========+======+===============================+
    | SELABEL | SEID | LABEL                         |
    +---------+------+-------------------------------+
    """
    _id_name = 'seid'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.seid = np.array([], dtype='int32')
        self.label = np.array([], dtype='|U56')

    def add(self, seid: int, label: str, comment: str='') -> int:
        self.cards.append((seid, label, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        seid = integer(card, 1, 'seid')
        # label spans remaining fields
        nfields = len(card)
        label_parts = []
        for i in range(2, nfields):
            field = card.field(i)
            if field is None:
                label_parts.append(' ' * 8)
            else:
                label_parts.append(str(field))
        label = ''.join(label_parts).rstrip()
        self.cards.append((seid, label, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        seid = np.zeros(ncards, dtype='int32')
        label = np.full(ncards, '', dtype='|U56')
        for icard, card in enumerate(self.cards):
            (seidi, labeli, comment) = card
            seid[icard] = seidi
            label[icard] = labeli
        self._save(seid, label)
        self.cards = []

    def _save(self, seid, label):
        if len(self.seid) != 0:
            seid = np.hstack([self.seid, seid])
            label = np.hstack([self.label, label])
        self.seid = seid
        self.label = label
        self.n = len(seid)

    def __apply_slice__(self, card: SELABEL, i: np.ndarray) -> None:
        card.n = len(i)
        card.seid = self.seid[i]
        card.label = self.label[i]

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        pass

    def geom_check(self, missing: dict[str, np.ndarray]):
        pass

    @property
    def max_id(self) -> int:
        return self.seid.max()

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        for seid, label in zip(self.seid, self.label):
            bdf_file.write(f'SELABEL {seid:<8s}{label}\n' if isinstance(seid, str)
                           else f'SELABEL {seid:<8d}{label}\n')


class SEEXCLD(VectorizedBaseCard):
    """
    Superelement Exclusion

    +---------+-------+-------+-------+-------+-------+-------+-------+-------+
    |    1    |   2   |   3   |   4   |   5   |   6   |   7   |   8   |   9   |
    +=========+=======+=======+=======+=======+=======+=======+=======+=======+
    | SEEXCLD | SEIDA | SEIDB | GIDA1 | GIDA2 | GIDA3 | GIDA4 | GIDA5 | GIDA6 |
    +---------+-------+-------+-------+-------+-------+-------+-------+-------+
    """
    _id_name = 'seid_a'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.seid_a = np.array([], dtype='int32')
        self.seid_b = np.array([], dtype='int32')
        self.nodes = np.array([], dtype='int32')
        self.nnodes = np.array([], dtype='int32')

    def add(self, seid_a: int, seid_b: int, nodes: list[int],
            comment: str='') -> int:
        if isinstance(nodes, integer_types):
            nodes = [nodes]
        nodes = expand_thru(nodes, set_fields=False, sort_fields=False)
        self.cards.append((seid_a, seid_b, nodes, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        seid_a = integer(card, 1, 'seid_a')
        seid_b_raw = integer_string_or_blank(card, 2, 'seid_b')
        if seid_b_raw is None or seid_b_raw == 'ALL':
            seid_b = -1
        else:
            seid_b = seid_b_raw
        nfields = len(card)
        nodes_raw = []
        for i in range(3, nfields):
            val = integer_string_or_blank(card, i, f'gida{i-2}')
            if val is not None:
                nodes_raw.append(val)
        assert len(nodes_raw) >= 1, f'SEEXCLD card={card}'
        nodes = expand_thru(nodes_raw, set_fields=False, sort_fields=False)
        self.cards.append((seid_a, seid_b, nodes, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        seid_a = np.zeros(ncards, dtype='int32')
        seid_b = np.zeros(ncards, dtype='int32')
        nnodes = np.zeros(ncards, dtype='int32')
        all_nodes = []
        for icard, card in enumerate(self.cards):
            (seid_ai, seid_bi, nodesi, comment) = card
            seid_a[icard] = seid_ai
            seid_b[icard] = seid_bi
            nnodes[icard] = len(nodesi)
            all_nodes.extend(nodesi)
        nodes = np.array(all_nodes, dtype=idtype)
        self._save(seid_a, seid_b, nodes, nnodes)
        self.cards = []

    def _save(self, seid_a, seid_b, nodes, nnodes):
        if len(self.seid_a) != 0:
            seid_a = np.hstack([self.seid_a, seid_a])
            seid_b = np.hstack([self.seid_b, seid_b])
            nodes = np.hstack([self.nodes, nodes])
            nnodes = np.hstack([self.nnodes, nnodes])
        self.seid_a = seid_a
        self.seid_b = seid_b
        self.nodes = nodes
        self.nnodes = nnodes
        self.n = len(seid_a)

    def __apply_slice__(self, card: SEEXCLD, i: np.ndarray) -> None:
        card.n = len(i)
        card.seid_a = self.seid_a[i]
        card.seid_b = self.seid_b[i]
        idim = self.idim
        card.nodes = hslice_by_idim(i, idim, self.nodes)
        card.nnodes = self.nnodes[i]

    @property
    def idim(self) -> np.ndarray:
        return make_idim(self.n, self.nnodes)

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        used_dict['node_id'].append(self.nodes)

    def geom_check(self, missing: dict[str, np.ndarray]):
        nid = _all_superelement_node_ids(self.model)
        geom_check(self, missing, node=(nid, self.nodes))

    @property
    def max_id(self) -> int:
        max_val = self.seid_a.max()
        if len(self.nodes) > 0:
            max_val = max(max_val, self.nodes.max())
        return max_val

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for seid_a, seid_b, (idim0, idim1) in zip(
                self.seid_a, self.seid_b, self.idim):
            nodes = self.nodes[idim0:idim1].tolist()
            seid_b_val = 'ALL' if seid_b == -1 else seid_b
            list_fields = ['SEEXCLD', seid_a, seid_b_val] + nodes
            bdf_file.write(print_card(list_fields))


class CSUPER(VectorizedBaseCard):
    """
    Secondary Superelement Connection

    +--------+------+------+-----+-----+-----+-----+-----+-----+
    |   1    |   2  |   3  |  4  |  5  |  6  |  7  |  8  |  9  |
    +========+======+======+=====+=====+=====+=====+=====+=====+
    | CSUPER | SSID | PSID | GP1 | GP2 | GP3 | GP4 | GP5 | GP6 |
    +--------+------+------+-----+-----+-----+-----+-----+-----+
    """
    _id_name = 'seid'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.seid = np.array([], dtype='int32')
        self.psid = np.array([], dtype='int32')
        self.nodes = np.array([], dtype='int32')
        self.nnodes = np.array([], dtype='int32')

    def add(self, seid: int, psid: int, nodes: list[int],
            comment: str='') -> int:
        if isinstance(nodes, integer_types):
            nodes = [nodes]
        nodes = expand_thru(nodes, set_fields=False, sort_fields=False)
        self.cards.append((seid, psid, nodes, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        seid = integer(card, 1, 'seid')
        psid = integer_or_blank(card, 2, 'psid', default=0)
        nfields = len(card)
        nodes_raw = []
        for i in range(3, nfields):
            val = integer_string_or_blank(card, i, f'gp{i-2}')
            if val is not None:
                nodes_raw.append(val)
        nodes = expand_thru(nodes_raw, set_fields=False, sort_fields=False)
        self.cards.append((seid, psid, nodes, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        seid = np.zeros(ncards, dtype='int32')
        psid = np.zeros(ncards, dtype='int32')
        nnodes = np.zeros(ncards, dtype='int32')
        all_nodes = []
        for icard, card in enumerate(self.cards):
            (seidi, psidi, nodesi, comment) = card
            seid[icard] = seidi
            psid[icard] = psidi
            nnodes[icard] = len(nodesi)
            all_nodes.extend(nodesi)
        nodes = np.array(all_nodes, dtype=idtype)
        self._save(seid, psid, nodes, nnodes)
        self.cards = []

    def _save(self, seid, psid, nodes, nnodes):
        if len(self.seid) != 0:
            seid = np.hstack([self.seid, seid])
            psid = np.hstack([self.psid, psid])
            nodes = np.hstack([self.nodes, nodes])
            nnodes = np.hstack([self.nnodes, nnodes])
        self.seid = seid
        self.psid = psid
        self.nodes = nodes
        self.nnodes = nnodes
        self.n = len(seid)

    def __apply_slice__(self, card: CSUPER, i: np.ndarray) -> None:
        card.n = len(i)
        card.seid = self.seid[i]
        card.psid = self.psid[i]
        idim = self.idim
        card.nodes = hslice_by_idim(i, idim, self.nodes)
        card.nnodes = self.nnodes[i]

    @property
    def idim(self) -> np.ndarray:
        return make_idim(self.n, self.nnodes)

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        used_dict['node_id'].append(self.nodes)

    def geom_check(self, missing: dict[str, np.ndarray]):
        nid = _all_superelement_node_ids(self.model)
        geom_check(self, missing, node=(nid, self.nodes))

    @property
    def max_id(self) -> int:
        max_val = self.seid.max()
        if len(self.nodes) > 0:
            max_val = max(max_val, self.nodes.max())
        return max_val

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for seid, psid, (idim0, idim1) in zip(self.seid, self.psid, self.idim):
            nodes = self.nodes[idim0:idim1].tolist()
            list_fields = ['CSUPER', seid, psid] + nodes
            bdf_file.write(print_card(list_fields))


class CSUPEXT(VectorizedBaseCard):
    """
    Superelement Exterior Point Definition

    +---------+------+-----+-----+-----+-----+-----+-----+-----+
    |    1    |   2  |  3  |  4  |  5  |  6  |  7  |  8  |  9  |
    +=========+======+=====+=====+=====+=====+=====+=====+=====+
    | CSUPEXT | SEID | GP1 | GP2 | GP3 | GP4 | GP5 | GP6 | GP7 |
    +---------+------+-----+-----+-----+-----+-----+-----+-----+
    """
    _id_name = 'seid'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.seid = np.array([], dtype='int32')
        self.nodes = np.array([], dtype='int32')
        self.nnodes = np.array([], dtype='int32')

    def add(self, seid: int, nodes: list[int], comment: str='') -> int:
        if isinstance(nodes, integer_types):
            nodes = [nodes]
        nodes = expand_thru(nodes, set_fields=False, sort_fields=False)
        self.cards.append((seid, nodes, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        seid = integer(card, 1, 'seid')
        nfields = len(card)
        nodes_raw = []
        for i in range(2, nfields):
            val = integer_string_or_blank(card, i, f'gp{i-1}')
            if val is not None:
                nodes_raw.append(val)
        nodes = expand_thru(nodes_raw, set_fields=False, sort_fields=False)
        self.cards.append((seid, nodes, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        seid = np.zeros(ncards, dtype='int32')
        nnodes = np.zeros(ncards, dtype='int32')
        all_nodes = []
        for icard, card in enumerate(self.cards):
            (seidi, nodesi, comment) = card
            seid[icard] = seidi
            nnodes[icard] = len(nodesi)
            all_nodes.extend(nodesi)
        nodes = np.array(all_nodes, dtype=idtype)
        self._save(seid, nodes, nnodes)
        self.cards = []

    def _save(self, seid, nodes, nnodes):
        if len(self.seid) != 0:
            seid = np.hstack([self.seid, seid])
            nodes = np.hstack([self.nodes, nodes])
            nnodes = np.hstack([self.nnodes, nnodes])
        self.seid = seid
        self.nodes = nodes
        self.nnodes = nnodes
        self.n = len(seid)

    def __apply_slice__(self, card: CSUPEXT, i: np.ndarray) -> None:
        card.n = len(i)
        card.seid = self.seid[i]
        idim = self.idim
        card.nodes = hslice_by_idim(i, idim, self.nodes)
        card.nnodes = self.nnodes[i]

    @property
    def idim(self) -> np.ndarray:
        return make_idim(self.n, self.nnodes)

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        used_dict['node_id'].append(self.nodes)

    def geom_check(self, missing: dict[str, np.ndarray]):
        nid = _all_superelement_node_ids(self.model)
        geom_check(self, missing, node=(nid, self.nodes))

    @property
    def max_id(self) -> int:
        max_val = self.seid.max()
        if len(self.nodes) > 0:
            max_val = max(max_val, self.nodes.max())
        return max_val

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for seid, (idim0, idim1) in zip(self.seid, self.idim):
            nodes = self.nodes[idim0:idim1].tolist()
            list_fields = ['CSUPEXT', seid] + nodes
            bdf_file.write(print_card(list_fields))


class SELOAD(VectorizedBaseCard):
    """
    Superelement Load Transfer

    +--------+-------+------+-------+
    |    1   |   2   |   3  |   4   |
    +========+=======+======+=======+
    | SELOAD | LID_S0| SEID | LID_SE|
    +--------+-------+------+-------+
    """
    _id_name = 'lid_s0'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.lid_s0 = np.array([], dtype='int32')
        self.seid = np.array([], dtype='int32')
        self.lid_se = np.array([], dtype='int32')

    def add(self, lid_s0: int, seid: int, lid_se: int,
            comment: str='') -> int:
        self.cards.append((lid_s0, seid, lid_se, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        lid_s0 = integer(card, 1, 'lid_s0')
        seid = integer(card, 2, 'seid')
        lid_se = integer(card, 3, 'lid_se')
        assert len(card) <= 4, f'len(SELOAD card) = {len(card):d}\ncard={card}'
        self.cards.append((lid_s0, seid, lid_se, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        lid_s0 = np.zeros(ncards, dtype='int32')
        seid = np.zeros(ncards, dtype='int32')
        lid_se = np.zeros(ncards, dtype='int32')
        for icard, card in enumerate(self.cards):
            (lid_s0i, seidi, lid_sei, comment) = card
            lid_s0[icard] = lid_s0i
            seid[icard] = seidi
            lid_se[icard] = lid_sei
        self._save(lid_s0, seid, lid_se)
        self.cards = []

    def _save(self, lid_s0, seid, lid_se):
        if len(self.lid_s0) != 0:
            lid_s0 = np.hstack([self.lid_s0, lid_s0])
            seid = np.hstack([self.seid, seid])
            lid_se = np.hstack([self.lid_se, lid_se])
        self.lid_s0 = lid_s0
        self.seid = seid
        self.lid_se = lid_se
        self.n = len(lid_s0)

    def __apply_slice__(self, card: SELOAD, i: np.ndarray) -> None:
        card.n = len(i)
        card.lid_s0 = self.lid_s0[i]
        card.seid = self.seid[i]
        card.lid_se = self.lid_se[i]

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        pass

    def geom_check(self, missing: dict[str, np.ndarray]):
        pass

    @property
    def max_id(self) -> int:
        return max(self.lid_s0.max(), self.seid.max(), self.lid_se.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for lid_s0, seid, lid_se in zip(self.lid_s0, self.seid, self.lid_se):
            list_fields = ['SELOAD', lid_s0, seid, lid_se]
            bdf_file.write(print_card(list_fields))


class DYNRED(VectorizedBaseCard):
    """
    Dynamic Reduction Data

    Defines data needed to perform Generalized Dynamic Reduction (GDR).

    +--------+-----+------+------+-----+------+-------+---+------+
    |   1    |  2  |  3   |  4   |  5  |  6   |   7   | 8 |  9   |
    +========+=====+======+======+=====+======+=======+===+======+
    | DYNRED | SID | FMAX | NIRV | NIT | IDIR | NQDES |   | AUTO |
    +--------+-----+------+------+-----+------+-------+---+------+
    """
    _id_name = 'sid'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.sid = np.array([], dtype='int32')
        self.fmax = np.array([], dtype=self.model.fdtype)
        self.nirv = np.array([], dtype='int32')
        self.nit = np.array([], dtype='int32')
        self.idir = np.array([], dtype='int32')
        self.nqdes = np.array([], dtype='int32')
        self.auto = np.array([], dtype='|U3')

    def add(self, sid: int, fmax: float,
            nirv: int=6, nit: int=10, idir: int=0, nqdes: int=0,
            auto: str='',
            ifile: int=0, comment: str='') -> int:
        """Creates a DYNRED card"""
        auto_str = '' if auto is None else str(auto).strip().upper()
        assert auto_str in ('', 'YES', 'NO'), f'DYNRED sid={sid}: auto={auto!r}'
        self.cards.append((
            sid, float(fmax),
            6 if nirv is None else int(nirv),
            10 if nit is None else int(nit),
            0 if idir is None else int(idir),
            0 if nqdes is None else int(nqdes),
            auto_str, ifile, comment,
        ))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """Adds a DYNRED card from ``BDF.add_card(...)``"""
        sid = integer(card, 1, 'sid')
        fmax = double(card, 2, 'fmax')
        nirv = integer_or_blank(card, 3, 'nirv', default=6)
        nit = integer_or_blank(card, 4, 'nit', default=10)
        idir = integer_or_blank(card, 5, 'idir', default=0)
        nqdes = integer_or_blank(card, 6, 'nqdes', default=0)
        # field 7 blank
        auto = string_or_blank(card, 8, 'auto', default='')
        assert auto in ('', 'YES', 'NO'), f'DYNRED sid={sid}: auto={auto!r}\ncard={card}'
        assert len(card) <= 9, f'len(DYNRED card) = {len(card):d}\ncard={card}'
        self.cards.append((sid, fmax, nirv, nit, idir, nqdes, auto, ifile, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        sid = np.zeros(ncards, dtype=idtype)
        fmax = np.zeros(ncards, dtype=self.model.fdtype)
        nirv = np.zeros(ncards, dtype='int32')
        nit = np.zeros(ncards, dtype='int32')
        idir = np.zeros(ncards, dtype='int32')
        nqdes = np.zeros(ncards, dtype='int32')
        auto = np.zeros(ncards, dtype='|U3')
        comment = {}

        for icard, card in enumerate(self.cards):
            (sidi, fmaxi, nirvi, niti, idiri, nqdesi, autoi, ifilei, commenti) = card
            ifile[icard] = ifilei
            sid[icard] = sidi
            fmax[icard] = fmaxi
            nirv[icard] = nirvi
            nit[icard] = niti
            idir[icard] = idiri
            nqdes[icard] = nqdesi
            auto[icard] = autoi
            if commenti:
                comment[sidi] = commenti

        self._save(sid, fmax, nirv, nit, idir, nqdes, auto, ifile=ifile, comment=comment)
        self.sort()
        self.cards = []

    def _save(self, sid: np.ndarray, fmax: np.ndarray,
              nirv: np.ndarray, nit: np.ndarray,
              idir: np.ndarray, nqdes: np.ndarray,
              auto: np.ndarray,
              ifile=None, comment=None) -> None:
        ncards = len(sid)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.sid) != 0:
            ifile = np.hstack([self.ifile, ifile])
            sid = np.hstack([self.sid, sid])
            fmax = np.hstack([self.fmax, fmax])
            nirv = np.hstack([self.nirv, nirv])
            nit = np.hstack([self.nit, nit])
            idir = np.hstack([self.idir, idir])
            nqdes = np.hstack([self.nqdes, nqdes])
            auto = np.hstack([self.auto, auto])
        save_ifile_comment(self, ifile, comment)
        self.sid = sid
        self.fmax = fmax
        self.nirv = nirv
        self.nit = nit
        self.idir = idir
        self.nqdes = nqdes
        self.auto = auto
        self.n = len(ifile)

    def __apply_slice__(self, card: DYNRED, i: np.ndarray) -> None:
        self._slice_comment(card, i)
        card.n = len(i)
        card.ifile = self.ifile[i]
        card.sid = self.sid[i]
        card.fmax = self.fmax[i]
        card.nirv = self.nirv[i]
        card.nit = self.nit[i]
        card.idir = self.idir[i]
        card.nqdes = self.nqdes[i]
        card.auto = self.auto[i]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        pass

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        pass

    @property
    def max_id(self) -> int:
        return self.sid.max()

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        sids = array_str(self.sid, size=size)
        fmaxs = array_float(self.fmax, size=size, is_double=is_double)
        nirvs = array_default_int(self.nirv, default=6, size=size)
        nits = array_default_int(self.nit, default=10, size=size)
        idirs = array_default_int(self.idir, default=0, size=size)
        nqdess = array_default_int(self.nqdes, default=0, size=size)
        for sid, fmax, nirv, nit, idir, nqdes, auto in zip(
                sids, fmaxs, nirvs, nits, idirs, nqdess, self.auto):
            auto_out = str(auto) if auto else None
            list_fields = ['DYNRED', sid, fmax, nirv, nit, idir, nqdes, None, auto_out]
            bdf_file.write(print_card(list_fields))
        return


class EXTRN(VectorizedBaseCard):
    """
    Partitioned External Superelement Connection
    Defines a boundary connection for an external superelement.

    +-------+------+--------+------+--------+------+------+------+----+
    |   1   |  2   |   3    |  4   |   5    |  6   |  7   |  8   | 9  |
    +=======+======+========+======+========+======+======+======+====+
    | EXTRN | GID1 |   C1   | GID2 |   C2   | GID3 |  C3  | GID4 | C4 |
    |       | -etc-|        | GID6 | "THRU" | GID7 |  C6  | -etc-|    |
    +-------+------+--------+------+--------+------+------+------+----+
    """
    _id_name = 'node_id'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.node_id = np.array([], dtype='int32')
        self.component = np.array([], dtype='int32')

    def add(self, node_ids: list[int], components: list[int | str],
            ifile: int=0, comment: str='') -> int:
        if isinstance(node_ids, integer_types):
            node_ids = [node_ids]
        if isinstance(components, (integer_types, str)) or components is None:
            components = [components] * len(node_ids)
        comps = [int(c) if c not in (None, '') else 0 for c in components]
        assert len(node_ids) == len(comps), f'len(node_ids)={len(node_ids)} != len(components)={len(comps)}'
        for nid, comp in zip(node_ids, comps):
            self.cards.append((nid, comp, ifile, comment))
            comment = ''
            self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        nfields = len(card)
        i = 1
        first = True
        while i < nfields:
            gid = integer_or_blank(card, i, f'gid{i}')
            if gid is None:
                i += 2
                continue
            val = integer_string_or_blank(card, i + 1, f'c{i}', default=0)
            if isinstance(val, str) and val.upper() == 'THRU':
                gid_end = integer(card, i + 2, f'gid_end{i}')
                comp = integer_or_blank(card, i + 3, f'c_thru{i}', default=0)
                for nid in range(gid, gid_end + 1):
                    self.cards.append((nid, comp, ifile, comment if first else ''))
                    first = False
                    self.n += 1
                i += 4
            else:
                comp = 0 if val is None else int(val)
                self.cards.append((gid, comp, ifile, comment if first else ''))
                first = False
                self.n += 1
                i += 2
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        node_id = np.zeros(ncards, dtype=idtype)
        component = np.zeros(ncards, dtype='int32')
        comment = {}
        for icard, card in enumerate(self.cards):
            (nidi, compi, ifilei, commenti) = card
            ifile[icard] = ifilei
            node_id[icard] = nidi
            component[icard] = compi
            if commenti:
                comment[nidi] = commenti
        self._save(node_id, component, ifile=ifile, comment=comment)
        self.cards = []

    def _save(self, node_id: np.ndarray, component: np.ndarray,
              ifile=None, comment=None) -> None:
        ncards = len(node_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.node_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            node_id = np.hstack([self.node_id, node_id])
            component = np.hstack([self.component, component])
        save_ifile_comment(self, ifile, comment)
        self.node_id = node_id
        self.component = component
        self.n = len(node_id)

    def __apply_slice__(self, card: EXTRN, i: np.ndarray) -> None:
        self._slice_comment(card, i)
        card.n = len(i)
        card.ifile = self.ifile[i]
        card.node_id = self.node_id[i]
        card.component = self.component[i]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['node_id'].append(self.node_id)

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        nid = stack_node_ids(self.model)
        geom_check(self,
                   missing,
                   node=(nid, self.node_id))

    @property
    def max_id(self) -> int:
        return self.node_id.max()

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        list_fields: list[int | str | None] = ['EXTRN']
        for nid, comp in zip(self.node_id, self.component):
            list_fields.append(nid)
            list_fields.append(comp if comp != 0 else None)
        bdf_file.write(print_card(list_fields))
        return


class SESUP(VectorizedBaseCard):
    """
    Fictitious Support for a Superelement.

    +-------+------+-----+----+-----+----+-----+----+
    |   1   |  2   |  3  | 4  |  5  | 6  |  7  | 8  |
    +=======+======+=====+====+=====+====+=====+====+
    | SESUP | SEID | ID1 | C1 | ID2 | C2 | ID3 | C3 |
    +-------+------+-----+----+-----+----+-----+----+
    """
    _id_name = 'seid'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.seid = np.array([], dtype='int32')
        self.nnode = np.array([], dtype='int32')
        self.node_id = np.array([], dtype='int32')
        self.component = np.array([], dtype='int32')

    def add(self, seid: int, node_ids: list[int], components: list[int | str],
            ifile: int=0, comment: str='') -> int:
        if isinstance(node_ids, integer_types):
            node_ids = [node_ids]
        if isinstance(components, (integer_types, str)) or components is None:
            components = [components] * len(node_ids)
        comps = [int(c) if c not in (None, '') else 0 for c in components]
        assert len(node_ids) == len(comps), f'len(node_ids)={len(node_ids)} != len(components)={len(comps)}'
        self.cards.append((seid, list(node_ids), comps, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        seid = integer(card, 1, 'seid')
        nids: list[int] = []
        comps: list[int] = []
        i = 2
        nfields = len(card)
        while i < nfields:
            nid = integer_or_blank(card, i, f'id{i}')
            if nid is not None:
                comp = integer_or_blank(card, i + 1, f'c{i}', default=0)
                nids.append(nid)
                comps.append(comp)
            i += 2
        self.cards.append((seid, nids, comps, ifile, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        seid = np.zeros(ncards, dtype=idtype)
        nnode = np.zeros(ncards, dtype='int32')
        all_nids: list[int] = []
        all_comps: list[int] = []
        comment = {}
        for icard, (seidi, nidsi, compsi, ifilei, commenti) in enumerate(self.cards):
            ifile[icard] = ifilei
            seid[icard] = seidi
            nnode[icard] = len(nidsi)
            all_nids.extend(nidsi)
            all_comps.extend(compsi)
            if commenti:
                comment[seidi] = commenti
        self._save(seid, nnode,
                   np.array(all_nids, dtype=idtype),
                   np.array(all_comps, dtype='int32'),
                   ifile=ifile, comment=comment)
        self.cards = []

    def _save(self, seid: np.ndarray, nnode: np.ndarray,
              node_id: np.ndarray, component: np.ndarray,
              ifile=None, comment=None) -> None:
        ncards = len(seid)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.seid) != 0:
            ifile = np.hstack([self.ifile, ifile])
            seid = np.hstack([self.seid, seid])
            nnode = np.hstack([self.nnode, nnode])
            node_id = np.hstack([self.node_id, node_id])
            component = np.hstack([self.component, component])
        save_ifile_comment(self, ifile, comment)
        self.seid = seid
        self.nnode = nnode
        self.node_id = node_id
        self.component = component
        self.n = len(seid)

    def __apply_slice__(self, card: SESUP, i: np.ndarray) -> None:
        self._slice_comment(card, i)
        card.n = len(i)
        card.ifile = self.ifile[i]
        card.seid = self.seid[i]
        inode = self.inode
        card.node_id = hslice_by_idim(i, inode, self.node_id)
        card.component = hslice_by_idim(i, inode, self.component)
        card.nnode = self.nnode[i]

    @property
    def inode(self) -> np.ndarray:
        return make_idim(self.n, self.nnode)

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['node_id'].append(self.node_id)

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        nid = stack_node_ids(self.model)
        geom_check(self,
                   missing,
                   node=(nid, self.node_id))

    @property
    def max_id(self) -> int:
        max_nid = int(self.node_id.max()) if len(self.node_id) else 0
        return max(int(self.seid.max()), max_nid)

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for seid, (i0, i1) in zip(self.seid, self.inode):
            list_fields: list[Any] = ['SESUP', seid]
            for nid, comp in zip(self.node_id[i0:i1], self.component[i0:i1]):
                list_fields.append(nid)
                list_fields.append(comp if comp != 0 else None)
            bdf_file.write(print_card(list_fields))
        return


class ROTSE(VectorizedBaseCard):
    """
    Supplemental Rotor Superelement Definition (SOLs 107, 108, 109).

    +-------+--------+------+------+----+----+----+----+----+
    |   1   |   2    |  3   |  4   | 5  | 6  | 7  | 8  | 9  |
    +=======+========+======+======+====+====+====+====+====+
    | ROTSE | RSETID | TYPE | EVID |    |    |    |    |    |
    |       |   G1   |  G2  |  G3  | G4 | G5 | G6 | G7 | G8 |
    +-------+--------+------+------+----+----+----+----+----+
    """
    _id_name = 'rsetid'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.rsetid = np.array([], dtype='int32')
        self.reduction_type = np.array([], dtype='|U2')
        self.evid = np.array([], dtype='int32')
        self.nnode = np.array([], dtype='int32')
        self.node_id = np.array([], dtype='int32')

    def add(self, rsetid: int, reduction_type: str, evid: int,
            node_ids: Optional[list[int]]=None,
            ifile: int=0, comment: str='') -> int:
        if node_ids is None:
            nids = []
        elif any(isinstance(x, str) and x.upper() == 'THRU' for x in node_ids):
            nids = expand_thru_by(list(node_ids), set_fields=True, sort_fields=True)
        else:
            nids = list(node_ids)
        self.cards.append((rsetid, reduction_type.upper(), evid,
                           list(nids), ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        rsetid = integer(card, 1, 'rsetid')
        reduction_type = string(card, 2, 'type').upper()
        evid = integer(card, 3, 'evid')
        nids: list[int] = []
        nfields = len(card)
        row = 9
        while row < nfields:
            raw: list[Any] = []
            for j in range(row, min(row + 8, nfields)):
                val = integer_string_or_blank(card, j, f'g{j}')
                if val is not None:
                    raw.append(val.upper() if isinstance(val, str) else val)
            if raw:
                if 'THRU' in raw:
                    nids.extend(expand_thru_by(raw, set_fields=True, sort_fields=True))
                else:
                    nids.extend(raw)
            row += 8
        self.cards.append((rsetid, reduction_type, evid, nids, ifile, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        rsetid = np.zeros(ncards, dtype=idtype)
        reduction_type = np.full(ncards, '', dtype='|U2')
        evid = np.zeros(ncards, dtype=idtype)
        nnode = np.zeros(ncards, dtype='int32')
        all_nids: list[int] = []
        comment = {}
        for icard, (rsetidi, rtypei, evidi, nidsi, ifilei, commenti) in enumerate(self.cards):
            ifile[icard] = ifilei
            rsetid[icard] = rsetidi
            reduction_type[icard] = rtypei
            evid[icard] = evidi
            nnode[icard] = len(nidsi)
            all_nids.extend(nidsi)
            if commenti:
                comment[rsetidi] = commenti
        self._save(rsetid, reduction_type, evid, nnode,
                   np.array(all_nids, dtype=idtype),
                   ifile=ifile, comment=comment)
        self.cards = []

    def _save(self, rsetid: np.ndarray, reduction_type: np.ndarray,
              evid: np.ndarray, nnode: np.ndarray, node_id: np.ndarray,
              ifile=None, comment=None) -> None:
        ncards = len(rsetid)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.rsetid) != 0:
            ifile = np.hstack([self.ifile, ifile])
            rsetid = np.hstack([self.rsetid, rsetid])
            reduction_type = np.hstack([self.reduction_type, reduction_type])
            evid = np.hstack([self.evid, evid])
            nnode = np.hstack([self.nnode, nnode])
            node_id = np.hstack([self.node_id, node_id])
        save_ifile_comment(self, ifile, comment)
        self.rsetid = rsetid
        self.reduction_type = reduction_type
        self.evid = evid
        self.nnode = nnode
        self.node_id = node_id
        self.n = len(rsetid)

    def __apply_slice__(self, card: ROTSE, i: np.ndarray) -> None:
        self._slice_comment(card, i)
        card.n = len(i)
        card.ifile = self.ifile[i]
        card.rsetid = self.rsetid[i]
        card.reduction_type = self.reduction_type[i]
        card.evid = self.evid[i]
        inode = self.inode
        card.node_id = hslice_by_idim(i, inode, self.node_id)
        card.nnode = self.nnode[i]

    @property
    def inode(self) -> np.ndarray:
        return make_idim(self.n, self.nnode)

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['node_id'].append(self.node_id)

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        nid = stack_node_ids(self.model)
        geom_check(self,
                   missing,
                   node=(nid, self.node_id))

    @property
    def max_id(self) -> int:
        max_nid = int(self.node_id.max()) if len(self.node_id) else 0
        return max(int(self.rsetid.max()), int(self.evid.max()), max_nid)

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for rsetid, rtype, evid, (i0, i1) in zip(
                self.rsetid, self.reduction_type, self.evid, self.inode):
            list_fields: list[Any] = ['ROTSE', rsetid, rtype, evid]
            if i1 > i0:
                list_fields.extend([None, None, None, None, None])
                list_fields.extend(self.node_id[i0:i1].tolist())
            bdf_file.write(print_card(list_fields))
        return


class SEDAMP(VectorizedBaseCard):
    """
    Superelement Damping (SOL 414,103).

    +--------+------+--------+--------+----+
    |   1    |  2   |   3    |   4    | 5  |
    +========+======+========+========+====+
    | SEDAMP | SEID | ALPHA2 | ALPHA1 | GE |
    +--------+------+--------+--------+----+
    """
    _id_name = 'seid'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.seid = np.array([], dtype='int32')
        self.alpha2 = np.empty(0, dtype=object)
        self.alpha1 = np.array([], dtype=fdtype)
        self.ge = np.array([], dtype=fdtype)

    def add(self, seid: int, alpha2: float | int=0.0, alpha1: float=0.0, ge: float=0.0,
            ifile: int=0, comment: str='') -> int:
        self.cards.append((seid, alpha2, alpha1, ge, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        seid = integer(card, 1, 'seid')
        alpha2 = integer_double_or_blank(card, 2, 'alpha2', default=0.0)
        alpha1 = double_or_blank(card, 3, 'alpha1', default=0.0)
        ge = double_or_blank(card, 4, 'ge', default=0.0)
        assert len(card) <= 5, f'len(SEDAMP card) = {len(card):d}\ncard={card}'
        self.cards.append((seid, alpha2, alpha1, ge, ifile, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        seid = np.zeros(ncards, dtype=idtype)
        alpha2 = np.empty(ncards, dtype=object)
        alpha1 = np.zeros(ncards, dtype=fdtype)
        ge = np.zeros(ncards, dtype=fdtype)
        comment = {}
        for icard, (seidi, a2i, a1i, gei, ifilei, commenti) in enumerate(self.cards):
            ifile[icard] = ifilei
            seid[icard] = seidi
            alpha2[icard] = a2i
            alpha1[icard] = a1i
            ge[icard] = gei
            if commenti:
                comment[seidi] = commenti
        self._save(seid, alpha2, alpha1, ge, ifile=ifile, comment=comment)
        self.cards = []

    def _save(self, seid: np.ndarray, alpha2: np.ndarray,
              alpha1: np.ndarray, ge: np.ndarray,
              ifile=None, comment=None) -> None:
        ncards = len(seid)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.seid) != 0:
            ifile = np.hstack([self.ifile, ifile])
            seid = np.hstack([self.seid, seid])
            alpha2 = np.concatenate([self.alpha2, alpha2])
            alpha1 = np.hstack([self.alpha1, alpha1])
            ge = np.hstack([self.ge, ge])
        save_ifile_comment(self, ifile, comment)
        self.seid = seid
        self.alpha2 = alpha2
        self.alpha1 = alpha1
        self.ge = ge
        self.n = len(seid)

    def __apply_slice__(self, card: SEDAMP, i: np.ndarray) -> None:
        self._slice_comment(card, i)
        card.n = len(i)
        card.ifile = self.ifile[i]
        card.seid = self.seid[i]
        card.alpha2 = self.alpha2[i]
        card.alpha1 = self.alpha1[i]
        card.ge = self.ge[i]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        pass

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        pass

    @property
    def max_id(self) -> int:
        return int(self.seid.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for seid, a2, a1, ge in zip(self.seid, self.alpha2, self.alpha1, self.ge):
            list_fields = [
                'SEDAMP', seid,
                a2 if a2 != 0.0 else None,
                a1 if a1 != 0.0 else None,
                ge if ge != 0.0 else None,
            ]
            bdf_file.write(print_card(list_fields))
        return


class SENAME(VectorizedBaseCard):
    """
    Superelement Description (references a DESC bulk entry).

    +--------+------+-----+
    |   1    |  2   |  3  |
    +========+======+=====+
    | SENAME | SEID | DID |
    +--------+------+-----+
    """
    _id_name = 'seid'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.seid = np.array([], dtype='int32')
        self.did = np.array([], dtype='int32')

    def add(self, seid: int, did: int, ifile: int=0, comment: str='') -> int:
        self.cards.append((seid, did, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        seid = integer(card, 1, 'seid')
        did = integer(card, 2, 'did')
        assert len(card) <= 3, f'len(SENAME card) = {len(card):d}\ncard={card}'
        self.cards.append((seid, did, ifile, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        seid = np.zeros(ncards, dtype=idtype)
        did = np.zeros(ncards, dtype=idtype)
        comment = {}
        for icard, (seidi, didi, ifilei, commenti) in enumerate(self.cards):
            ifile[icard] = ifilei
            seid[icard] = seidi
            did[icard] = didi
            if commenti:
                comment[seidi] = commenti
        self._save(seid, did, ifile=ifile, comment=comment)
        self.cards = []

    def _save(self, seid: np.ndarray, did: np.ndarray,
              ifile=None, comment=None) -> None:
        ncards = len(seid)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.seid) != 0:
            ifile = np.hstack([self.ifile, ifile])
            seid = np.hstack([self.seid, seid])
            did = np.hstack([self.did, did])
        save_ifile_comment(self, ifile, comment)
        self.seid = seid
        self.did = did
        self.n = len(seid)

    def __apply_slice__(self, card: SENAME, i: np.ndarray) -> None:
        self._slice_comment(card, i)
        card.n = len(i)
        card.ifile = self.ifile[i]
        card.seid = self.seid[i]
        card.did = self.did[i]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        pass

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        pass

    @property
    def max_id(self) -> int:
        return max(int(self.seid.max()), int(self.did.max()))

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for seid, did in zip(self.seid, self.did):
            bdf_file.write(print_card(['SENAME', seid, did]))
        return
