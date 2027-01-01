from __future__ import annotations
from typing import Optional, TYPE_CHECKING
import numpy as np

#from pyNastran.bdf.field_writer_8 import set_blank_if_default, set_string8_blank_if_default
from pyNastran.bdf.cards.base_card import expand_thru, expand_thru_by  # BaseCard, expand_thru_by #  _node_ids,
#from pyNastran.bdf.field_writer_8 import print_card_8 # , print_float_8, print_field_8
#from pyNastran.bdf.field_writer_16 import print_card_16, print_scientific_16, print_field_16
#from pyNastran.bdf.field_writer_double import print_scientific_double
from pyNastran.bdf.cards.collpase_card import collapse_thru_by
from pyNastran.bdf.bdf_interface.assign_type import (
    integer, double, string,
    integer_or_blank, double_or_blank, string_or_blank,
    integer_or_string, fields,
    #integer_types,
    float_types)
from pyNastran.bdf.cards.utils import wipe_empty_fields

from pyNastran.bdfv.bdf_interface.geom_check import geom_check, stack_ids
from pyNastran.bdfv.cards.base_card import (
    VectorizedBaseCard, hslice_by_idim, make_idim,
    parse_check)
from pyNastran.bdfv.cards.write_utils import (
    array_str, array_float, array_default_int, get_print_card_size)
from .static_loads import Load

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.bdf_interface.bdf_card import BDFCard
    from pyNastran.bdfv.bdf import BDF
    from pyNastran.bdfv.types import TextIOLike


def _thermal_node_ids(model: BDF) -> np.ndarray:
    nid = model.grid.node_id
    if model.spoint.n:
        nid = np.union1d(nid, model.spoint.spoint_id)
    return nid


def _chbdy_element_ids(model: BDF) -> np.ndarray:
    eids = []
    if model.chbdye.n:
        eids.append(model.chbdye.element_id[:, 0])
    if model.chbdyg.n:
        eids.append(model.chbdyg.element_id)
    if model.chbdyp.n:
        eids.append(model.chbdyp.element_id)
    if not eids:
        return np.array([], dtype='int32')
    return np.unique(np.hstack(eids))


class QHBDY(Load):
    """Defines a uniform heat flux into a set of grid points."""
    flag_to_nnodes = {
        'POINT': (1, 1),
        'LINE': (2, 2),
        'REV': (2, 2),
        'AREA3': (3, 3),
        'AREA4': (4, 4),
        'AREA6': (4, 6),  # 4-6
        'AREA8': (5, 8),  # 5-8
    }
    _id_name = 'load_id'

    def clear(self) -> None:
        self.n = 0
        self.load_id = np.array([], dtype='int32')

    #def slice_card_by_index(self, i: np.ndarray) -> PLOAD1:
        #load = PLOAD1(self.model)
        #load.n = len(i)
        #load.load_id = self.load_id[i]
        #load.element_id = self.element_id[i]
        #load.scale = self.scale[i]
        #load.x = self.x[i, :]
        #load.pressure = self.pressure[i, :]
        #return load

    def add(self, sid: int, flag: str, q0: float, grids: list[int],
            area_factor: Optional[float]=None,
            ifile: int=0, comment: str='') -> int:
        """
        Creates a QHBDY card

        Parameters
        ----------
        sid : int
            load id
        flag : str
            valid_flags = {POINT, LINE, REV, AREA3, AREA4, AREA6, AREA8}
        q0 : float
            Magnitude of thermal flux into face. Q0 is positive for heat
            into the surface
        area_factor : float; default=None
            Area factor depends on type
        grids : list[int]
            Grid point identification of connected grid points
        comment : str; default=''
            a comment for the card

        """
        self.cards.append((sid, flag, q0, area_factor, grids, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """
        Adds a QHBDY card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        sid = integer(card, 1, 'eid')
        flag = string(card, 2, 'flag')

        q0 = double(card, 3, 'q0')
        af = double_or_blank(card, 4, 'af')
        nnodes_required, nnodes_max = self.flag_to_nnodes[flag]

        grids = []
        if nnodes_required == nnodes_max:
            for i in range(nnodes_required):
                grid = integer(card, 5 + i, 'grid%i' % (i + 1))
                grids.append(grid)
        else:
            int_node_count = 0
            for i in range(nnodes_max):
                grid = integer_or_blank(card, 5 + i, 'grid%i' % (i + 1))
                if grid is not None:
                    int_node_count += 1
                grids.append(grid)
            if int_node_count < nnodes_required:
                msg = 'int_node_count=%s nnodes_required=%s' % (int_node_count, nnodes_required)
                raise RuntimeError(msg)

        self.cards.append((sid, flag, q0, af, grids, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        #: Load set identification number. (Integer > 0)
        load_id = np.zeros(ncards, dtype='int32')

        #: Magnitude of thermal flux into face. Q0 is positive for heat
        #: into the surface. (Real)
        q0 = np.zeros(ncards, dtype=fdtype)

        #: Area factor depends on type. (Real > 0.0 or blank)
        area_factor = np.zeros(ncards, dtype=fdtype)

        #: Grid point identification of connected grid points.
        #: (Integer > 0 or blank)
        ngrid = np.zeros(ncards, dtype='int32')
        all_grids = []

        #assert flag in ['POINT', 'LINE', 'REV', 'AREA3', 'AREA4', 'AREA6', 'AREA8'], str(self)
        flag = np.zeros(ncards, dtype='|U5')

        assert ncards > 0, ncards

        for icard, card in enumerate(self.cards):
            (sid, flagi, q0i, af, gridsi, comment) = card
            load_id[icard] = sid
            q0[icard] = q0i
            flag[icard] = flagi
            area_factor[icard] = af
            ngrid[icard] = len(gridsi)
            all_grids.extend(gridsi)

        grids = np.array(all_grids, dtype='int32')
        self._save(load_id, q0, flag, area_factor, grids, ngrid)
        self.cards = []

    def _save(self, load_id, q0, flag, area_factor, grids, ngrid):
        assert len(self.load_id) == 0, self.load_id
        nloads = len(load_id)
        self.load_id = load_id
        self.q0 = q0
        self.flag = flag
        self.area_factor = area_factor
        self.grids = grids
        self.ngrid = ngrid
        self.n = nloads

    #def slice_card_by_index(self, i: np.ndarray) -> QHBDY:
        #load = QHBDY(self.model)
        #self.__apply_slice__(load, i)
        #return load

    def __apply_slice__(self, load: QHBDY, i: np.ndarray) -> None:
        load.load_id = self.load_id[i]
        load.q0 = self.q0[i]
        load.area_factor = self.area_factor[i]
        load.grids = hslice_by_idim(i, self.inode, self.grids)
        load.ngrid = self.ngrid[i]
        load.n = len(i)

    def geom_check(self, missing: dict[str, np.ndarray]):
        nid = _thermal_node_ids(self.model)
        geom_check(self,
                   missing,
                   node=(nid, self.grids), filter_node0=True,
                   )

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        grids = self.grids[self.grids > 0]
        used_dict['node_id'].append(grids)

    def equivalence_nodes(self, nid_old_to_new: dict[int, int]) -> None:
        """helper for bdf_equivalence_nodes"""
        nodes = self.grids
        for i, nid1 in enumerate(nodes):
            nid2 = nid_old_to_new.get(nid1, nid1)
            nodes[i] = nid2

    @property
    def inode(self) -> np.ndarray:
        return make_idim(self.n, self.ngrid)

    @property
    def max_id(self) -> int:
        return max(self.load_id.max(), self.grids.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)

        load_ids = array_str(self.load_id, size=size)
        for sid, flag, q0, af, inid in zip(load_ids, self.flag, self.q0, self.area_factor, self.inode):
            inid0, inid1 = inid
            grids = self.grids[inid0:inid1].tolist()
            #assert len(grids) > 0, grids
            #eids.sort()
            list_fields = ['QHBDY', sid, flag, q0, af] + grids
            bdf_file.write(print_card(list_fields))
        return


class QBDY1(VectorizedBaseCard):
    """
    Defines a uniform heat flux into CHBDYj elements.

    """
    _id_name = 'load_id'

    def clear(self) -> None:
        self.n = 0
        self.load_id = np.array([], dtype='int32')

    def add(self, sid: int, qflux: float, eids: list[int],
            ifile: int=0, comment: str='') -> int:
        """Creates a QBDY1 card"""
        self.cards.append((sid, qflux, eids, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """
        Adds a QBDY1 card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        sid = integer(card, 1, 'sid')
        qflux = double(card, 2, 'qflux')
        eids = []
        j = 1
        for i in range(3, len(card)):
            eid = integer_or_string(card, i, 'eid%d' % j)
            eids.append(eid)
            j += 1
        self.cards.append((sid, qflux, eids, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        #: Load set identification number. (Integer > 0)
        load_id = np.zeros(ncards, dtype='int32')

        qflux = np.zeros(ncards, dtype=self.model.fdtype)
        nelement = np.zeros(ncards, dtype='int32')

        assert ncards > 0, ncards
        elements = []
        all_elements = []
        for icard, card in enumerate(self.cards):
            (sid, qfluxi, elementsii, comment) = card

            load_id[icard] = sid
            qflux[icard] = qfluxi
            elementsi = expand_thru(elementsii)
            nelement[icard] = len(elementsi)
            all_elements.extend(elementsi)

        #: CHBDYj element identification numbers
        elements = np.array(all_elements, dtype='int32')
        self._save(load_id, qflux, elements, nelement)
        self.cards = []

    def _save(self, load_id, qflux, elements, nelement):
        assert len(self.load_id) == 0, self.load_id
        nloads = len(load_id)
        self.load_id = load_id
        self.qflux = qflux
        self.elements = elements
        self.nelement = nelement
        self.n = nloads

    #def slice_card_by_index(self, i: np.ndarray) -> QBDY1:
        #load = QBDY1(self.model)
        #self.__apply_slice__(load, i)
        #self.n = len(o)
        #return load

    def __apply_slice__(self, load: QBDY1, i: np.ndarray) -> None:
        load.load_id = self.load_id[i]
        load.qflux = self.qflux[i]
        load.elements = hslice_by_idim(i, self.ielement, self.elements)
        load.nelement = self.nelement[i]
        load.n = len(i)

    def geom_check(self, missing: dict[str, np.ndarray]):
        element_id = _chbdy_element_ids(self.model)
        geom_check(self,
                   missing,
                   element_id=(element_id, self.elements),
                   )

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        used_dict['element_id'].append(self.elements)

    @property
    def ielement(self) -> np.ndarray:
        #print('ielement =', self.nelement, self.elements)
        return make_idim(self.n, self.nelement)

    @property
    def max_id(self) -> int:
        return max(self.load_id.max(), self.elements.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)

        load_ids = array_str(self.load_id, size=size)
        for sid, qflux, ieid in zip(load_ids, self.qflux, self.ielement):
            ieid0, ieid1 = ieid
            eids = self.elements[ieid0:ieid1].tolist()
            assert len(eids) > 0, eids
            #eids.sort()
            list_fields = ['QBDY1', sid, qflux] + eids
            bdf_file.write(print_card(list_fields))
        return


class QBDY2(VectorizedBaseCard):
    """
    Defines a uniform heat flux load for a boundary surface.

    """
    _id_name = 'load_id'

    def clear(self) -> None:
        self.n = 0
        self.load_id = np.array([], dtype='int32')

    def add(self, sid: int, eid: int, qfluxs: list[float],
            ifile: int=0, comment: str='') -> int:
        """Creates a QBDY1 card"""
        if isinstance(qfluxs, float_types):
            qfluxs = [qfluxs]
        self.cards.append((sid, eid, qfluxs, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """
        Adds a QBDY2 card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        sid = integer(card, 1, 'sid')
        eid = integer(card, 2, 'eid')

        qfluxs = []
        j = 1
        for i in range(3, len(card)):
            q = double_or_blank(card, i, 'qFlux%d' % j)
            qfluxs.append(q)
            j += 1

        assert len(qfluxs) > 0, qfluxs
        qfluxs = wipe_empty_fields(qfluxs)
        self.cards.append((sid, eid, qfluxs, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        #: Load set identification number. (Integer > 0)
        load_id = np.zeros(ncards, dtype='int32')

        all_qfluxs = []
        nflux = np.zeros(ncards, dtype='int32')
        element_id = np.zeros(ncards, dtype='int32')
        assert ncards > 0, ncards

        for icard, card in enumerate(self.cards):
            (sid, eid, qfluxs, comment) = card
            load_id[icard] = sid
            element_id[icard] = eid
            all_qfluxs.extend(qfluxs)
            nflux[icard] = len(qfluxs)
        qflux = np.array(all_qfluxs, dtype=self.model.fdtype)
        self._save(load_id, element_id, qflux, nflux)
        self.cards = []

    def _save(self, load_id, element_id, qflux, nflux):
        assert len(self.load_id) == 0, self.load_id
        nloads = len(load_id)
        self.load_id = load_id
        self.element_id = element_id
        self.qflux = qflux
        self.nflux = nflux
        self.n = nloads

    def slice_card_by_index(self, i: np.ndarray) -> QBDY2:
        load = QBDY2(self.model)
        self.__apply_slice__(load, i)
        return load

    def __apply_slice__(self, load: QBDY2, i: np.ndarray) -> None:
        load.load_id = self.load_id[i]
        load.element_id = self.element_id[i]
        load.qflux = hslice_by_idim(i, self.iflux, self.qflux)
        load.nflux = self.nflux[i]
        load.n = len(i)

    def geom_check(self, missing: dict[str, np.ndarray]):
        element_id = _chbdy_element_ids(self.model)
        geom_check(self,
                   missing,
                   element_id=(element_id, self.element_id), filter_node0=False,
                   )

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        used_dict['element_id'].append(self.element_id)

    @property
    def iflux(self) -> np.ndarray:
        return make_idim(self.n, self.nflux)

    @property
    def max_id(self) -> int:
        return max(self.load_id.max(), self.element_id.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)

        load_ids = array_str(self.load_id, size=size)
        element_ids = array_str(self.element_id, size=size)
        for sid, eid, (iflux0, iflux1) in zip(load_ids, element_ids, self.iflux):
            qflux = self.qflux[iflux0:iflux1].tolist()
            assert len(qflux) > 0, qflux
            #eids.sort()
            list_fields = ['QBDY2', sid, eid, ] + qflux
            bdf_file.write(print_card(list_fields))
        return


class QBDY3(Load):
    """
    Defines a uniform heat flux load for a boundary surface.

    """
    _id_name = 'load_id'

    def clear(self) -> None:
        self.n = 0
        self.load_id = np.array([], dtype='int32')
        self.q0 = np.array([], dtype=self.model.fdtype)
        self.control_node = np.array([], dtype='int32')
        self.elements = np.array([], dtype='int32')
        self.nelement = np.array([], dtype='int32')

    #def slice_card_by_index(self, i: np.ndarray) -> PLOAD1:
        #load = PLOAD1(self.model)
        #load.n = len(i)
        #load.load_id = self.load_id[i]
        #load.element_id = self.element_id[i]
        #load.scale = self.scale[i]
        #load.x = self.x[i, :]
        #load.pressure = self.pressure[i, :]
        #return load

    def add(self, sid: int, q0, eids: list[int], control_node: int=0,
            ifile: int=0, comment: str='') -> int:
        """
        Creates a QBDY3 card

        Parameters
        ----------
        sid : int
            Load set identification number. (Integer > 0)
        q0 : float; default=None
            Magnitude of thermal flux vector into face
        control_node : int; default=0
            Control point
        eids : list[int] or THRU
            Element identification number of a CHBDYE, CHBDYG, or
            CHBDYP entry
        comment : str; default=''
            a comment for the card

        """
        self.cards.append((sid, q0, control_node, eids, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        sid = integer(card, 1, 'sid')
        q0 = double(card, 2, 'q0')
        control_node = integer_or_blank(card, 3, 'control_node', default=0)

        nfields = card.nfields
        eids = fields(integer_or_string, card, 'eid', i=4, j=nfields)
        eids = expand_thru_by(eids)

        self.cards.append((sid, q0, control_node, eids, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        #: Load set identification number. (Integer > 0)
        load_id = np.zeros(ncards, dtype='int32')

        #: Heat flux into element
        q0 = np.zeros(ncards, dtype=self.model.fdtype)

        #: Control point for thermal flux load. (Integer > 0; Default = 0)
        control_node = np.zeros(ncards, dtype='int32')

        nelement = np.zeros(ncards, dtype='int32')
        assert ncards > 0, ncards
        elements_list = []
        for icard, card in enumerate(self.cards):
            (sid, q0i, control_nodei, eids, comment) = card
            nelementi = len(eids)

            load_id[icard] = sid
            q0[icard] = q0i
            control_node[icard] = control_nodei
            nelement[icard] = nelementi
            elements_list.extend(eids)

        #: CHBDYj element identification numbers
        elements = np.array(elements_list, dtype='int32')
        self._save(load_id, q0, control_node, elements, nelement)
        self.cards = []

    def _save(self, load_id, q0, control_node, elements, nelement):
        assert len(self.load_id) == 0, self.load_id
        nloads = len(load_id)
        self.load_id = load_id
        self.q0 = q0
        self.control_node = control_node
        self.elements = elements
        self.nelement = nelement
        self.n = nloads

    #def slice_card_by_index(self, i: np.ndarray) -> QBDY3:
        #load = QBDY3(self.model)
        #self.__apply_slice__(load, i)
        #return load

    def __apply_slice__(self, load: QBDY3, i: np.ndarray) -> None:
        load.load_id = self.load_id[i]
        load.q0 = self.q0[i]
        load.control_node = self.control_node[i]
        load.elements = hslice_by_idim(i, self.ielement, self.elements)
        load.nelement = self.nelement[i]
        load.n = len(i)

    def geom_check(self, missing: dict[str, np.ndarray]):
        nid = _thermal_node_ids(self.model)
        element_id = _chbdy_element_ids(self.model)
        geom_check(self,
                   missing,
                   node=(nid, self.control_node), filter_node0=True,
                   element_id=(element_id, self.elements),
                   )

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        used_dict['node_id'].append(self.control_node)
        used_dict['element_id'].append(self.elements)

    def equivalence_nodes(self, nid_old_to_new: dict[int, int]) -> None:
        """helper for bdf_equivalence_nodes"""
        nodes = self.control_node
        for i, nid1 in enumerate(nodes):
            nid2 = nid_old_to_new.get(nid1, nid1)
            nodes[i] = nid2

    @property
    def ielement(self) -> np.ndarray:
        return make_idim(self.n, self.nelement)

    @property
    def max_id(self) -> int:
        return max(self.load_id.max(), self.control_node.max(), self.elements.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)

        load_ids = array_str(self.load_id, size=size)
        control_nodes = array_default_int(self.control_node, default=0, size=size)
        for sid, q0, control_node, ieid in zip(load_ids, self.q0, control_nodes, self.ielement):
            ieid0, ieid1 = ieid
            eids = self.elements[ieid0:ieid1]
            assert len(eids) > 0, eids
            eids.sort()
            list_fields = ['QBDY3', sid, q0, control_node] + collapse_thru_by(eids)
            bdf_file.write(print_card(list_fields))
        return


class QVOL(Load):
    """
    Defines a rate of volumetric heat addition in a conduction element.

    +------+------+------+---------+------+------+------+------+------+
    |  1   |   2  |   3  |    4    |   5  |   6  |   7  |   8  |   9  |
    +======+======+======+=========+======+======+======+======+======+
    | QVOL | SID  | QVOL | CNTRLND | EID1 | EID2 | EID3 | EID4 | EID5 |
    +------+------+------+---------+------+------+------+------+------+
    |      | EID6 | etc. |         |      |      |      |      |      |
    +------+------+------+---------+------+------+------+------+------+

    """
    _id_name = 'load_id'

    def clear(self) -> None:
        self.n = 0
        self.load_id = np.array([], dtype='int32')
        self.qvol = np.array([], dtype=self.model.fdtype)
        self.control_node = np.array([], dtype='int32')
        self.elements = np.array([], dtype='int32')
        self.nelement = np.array([], dtype='int32')

    #def slice_card_by_index(self, i: np.ndarray) -> PLOAD1:
        #load = PLOAD1(self.model)
        #load.n = len(i)
        #load.load_id = self.load_id[i]
        #load.element_id = self.element_id[i]
        #load.scale = self.scale[i]
        #load.x = self.x[i, :]
        #load.pressure = self.pressure[i, :]
        #return load

    def add(self, sid: int, qvol: float,
            control_point: int, elements: list[int],
            ifile: int=0, comment: str='') -> int:
        """Creates a QVOL card"""
        self.cards.append((sid, qvol, control_point, elements, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        sid = integer(card, 1, 'sid')
        qvol = double(card, 2, 'qvol')
        control_point = integer_or_blank(card, 3, 'control_node', default=0)

        i = 1
        eids = []
        for ifield in range(4, len(card)):
            eid = integer_or_string(card, ifield, 'eid_%d' % i)
            eids.append(eid)
            i += 1
        elements = expand_thru_by(eids)
        self.cards.append((sid, qvol, control_point, elements, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        #: Load set identification number. (Integer > 0)
        load_id = np.zeros(ncards, dtype='int32')

        #: volumetric heat load
        qvol = np.zeros(ncards, dtype=self.model.fdtype)

        #: Control point for thermal flux load. (Integer > 0; Default = 0)
        control_node = np.zeros(ncards, dtype='int32')

        nelement = np.zeros(ncards, dtype='int32')
        #self.ielement = np.zeros((ncards, 2), dtype='int32')

        elements = []

        assert ncards > 0, ncards
        all_elements = []
        for icard, card in enumerate(self.cards):
            (sid, qvoli, control_nodei, elements, comment) = card
            nelementi = len(elements)

            load_id[icard] = sid
            qvol[icard] = qvoli
            control_node[icard] = control_nodei
            nelement[icard] = nelementi
            all_elements.extend(elements)

        #: CHBDYj element identification numbers
        elements = np.array(all_elements, dtype='int32')
        self._save(load_id, qvol, control_node, elements, nelement)
        self.cards = []

    def _save(self, load_id, qvol, control_node, elements, nelement):
        nloads = len(load_id)
        self.load_id = load_id
        self.qvol = qvol
        self.control_node = control_node
        self.elements = elements
        assert elements is not None
        self.nelement = nelement
        assert nelement.dtype.name in {'int32', 'int64'}, nelement.dtype.name
        self.n = nloads

    #def slice_card_by_index(self, i: np.ndarray) -> QVOL:
        #load = QVOL(self.model)
        #self.__apply_slice__(load, i)
        #return load

    def __apply_slice__(self, load: QVOL, i: np.ndarray) -> None:
        load.load_id = self.load_id[i]
        load.qvol = self.qvol[i]
        load.control_node = self.control_node[i]
        load.elements = hslice_by_idim(i, self.ielement, self.elements)
        load.nelement = self.nelement[i]
        load.n = len(i)

    def geom_check(self, missing: dict[str, np.ndarray]):
        model = self.model
        nid = _thermal_node_ids(model)
        element_id = stack_ids(model.element_cards, 'element_id')
        geom_check(self,
                   missing,
                   node=(nid, self.control_node), filter_node0=True,
                   element_id=(element_id, self.elements),
                   )

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        used_dict['node_id'].append(self.control_node)
        used_dict['element_id'].append(self.elements)

    def equivalence_nodes(self, nid_old_to_new: dict[int, int]) -> None:
        """helper for bdf_equivalence_nodes"""
        nodes = self.control_node
        for i, nid1 in enumerate(nodes):
            nid2 = nid_old_to_new.get(nid1, nid1)
            nodes[i] = nid2

    @property
    def ielement(self) -> np.ndarray:
        return make_idim(self.n, self.nelement)

    @property
    def max_id(self) -> int:
        return max(self.load_id.max(), self.control_node.max(), self.elements.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)

        load_ids = array_str(self.load_id, size=size)
        control_nodes = array_default_int(self.control_node, default=0, size=size)
        #elements = array_str(self.elements, size=size)
        for sid, qvol, control_node, ieid in zip(load_ids, self.qvol, control_nodes, self.ielement):
            ieid0, ieid1 = ieid
            eids = self.elements[ieid0:ieid1].tolist()
            assert len(eids) > 0, eids
            eids.sort()
            list_fields = ['QVOL', sid, qvol, control_node] + collapse_thru_by(eids)
            bdf_file.write(print_card(list_fields))
        return


class TEMPBC(VectorizedBaseCard):
    _id_name = 'spc_id'
    def clear(self) -> None:
        self.n = 0
        self.spc_id = np.array([], dtype='int32')
        self.bc_type = np.array([], dtype='|U4')
        #self.control_node = np.array([], dtype='int32')
        self.temperature = np.array([], dtype=self.model.fdtype)
        self.nodes = np.array([], dtype='int32')
        self.nnode = np.array([], dtype='int32')

    #def slice_card_by_index(self, i: np.ndarray) -> TEMPBC:
        #load = TEMPBC(self.model)
        #load.n = len(i)
        #load.load_id = self.load_id[i]
        #load.element_id = self.element_id[i]
        #load.scale = self.scale[i]
        #load.x = self.x[i, :]
        #load.pressure = self.pressure[i, :]
        #return load

    def add(self, sid: int, bc_type: str,
            nodes: list[int], temps: list[float],
            ifile: int=0, comment: str='') -> int:
        self.cards.append((sid, bc_type, temps, nodes, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> None:
        sid = integer(card, 1, 'sid')
        bc_type = string_or_blank(card, 2, 'Type', default='STAT')
        nfields_left = len(card) - 3
        assert nfields_left > 0, card
        assert nfields_left % 2 == 0, card

        temps = []
        nodes = []
        for i in range(nfields_left // 2):
            ifield = 3 + i * 2
            temp = double(card, ifield, 'temp_%d' % (i+1))
            nid = integer(card, ifield+1, 'node_%d' % (i+1))
            temps.append(temp)
            nodes.append(nid)
        self.cards.append((sid, bc_type, temps, nodes, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        spc_id = np.zeros(ncards, dtype=idtype)
        bc_type = np.zeros(ncards, dtype='|U4')
        #control_node = np.zeros(ncards, dtype='int32')
        nnode = np.zeros(ncards, dtype='int32')

        assert ncards > 0, ncards

        all_temps = []
        all_nodes = []
        for icard, card in enumerate(self.cards):
            (sid, bc_typei, temps, nodes, comment) = card
            spc_id[icard] = sid
            bc_type[icard] = bc_typei
            #control_node[icard] = control_point
            nnode[icard] = len(nodes)
            all_nodes.extend(nodes)
            all_temps.extend(temps)

        nodes = np.array(all_nodes, dtype=idtype)
        temperature = np.array(all_temps, dtype=self.model.fdtype)
        self._save(spc_id, bc_type, nnode, nodes, temperature)
        self.cards = []

    def _save(self, spc_id, bc_type, nnode, nodes, temperature) -> None:
        if len(self.spc_id) != 0:
            spc_id = np.hstack([self.spc_id, spc_id])
            bc_type = np.hstack([self.bc_type, bc_type])
            nnode = np.hstack([self.nnode, nnode])
            nodes = np.hstack([self.nodes, nodes])
            temperature = np.hstack([self.temperature, temperature])
        self.spc_id = spc_id
        self.bc_type = bc_type
        self.nnode = nnode
        self.nodes = nodes
        self.temperature = temperature
        self.n = len(spc_id)

    #def slice_card_by_index(self, i: np.ndarray) -> TEMPBC:
        #load = TEMPBC(self.model)
        #self.__apply_slice__(load, i)
        #return load

    def __apply_slice__(self, load: TEMPBC, i: np.ndarray) -> None:
        load.spc_id = self.spc_id[i]
        load.bc_type = self.bc_type[i]
        #load.control_node = self.control_node[i]
        load.temperature = hslice_by_idim(i, self.inode, self.temperature)
        load.nodes = hslice_by_idim(i, self.inode, self.nodes)
        load.nnode = self.nnode[i]
        load.n = len(i)

    def geom_check(self, missing: dict[str, np.ndarray]):
        nid = _thermal_node_ids(self.model)
        geom_check(self,
                   missing,
                   node=(nid, self.nodes), filter_node0=False,
                   )

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        used_dict['node_id'].append(self.nodes)

    def equivalence_nodes(self, nid_old_to_new: dict[int, int]) -> None:
        """helper for bdf_equivalence_nodes"""
        nodes = self.nodes
        for i, nid1 in enumerate(nodes):
            nid2 = nid_old_to_new.get(nid1, nid1)
            nodes[i] = nid2

    @property
    def inode(self) -> np.ndarray:
        return make_idim(self.n, self.nnode)

    @property
    def max_id(self) -> int:
        return max(self.spc_id.max(), self.nodes.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)

        spc_ids = array_str(self.spc_id, size=size)
        nodes_ = array_str(self.nodes, size=size)
        for sid, bc_type, inode in zip(spc_ids, self.bc_type, self.inode):
            inode0, inode1 = inode
            nodes = nodes_[inode0:inode1]
            temps = self.temperature[inode0:inode1]

            list_fields = ['TEMPBC', sid, bc_type]
            for temp, node in zip(temps, nodes):
                list_fields.extend([temp, node])
            bdf_file.write(print_card(list_fields))
        return


class TEMPB3(Load):
    """
    Defines a temperature field for CBEAM3 elements.

    +--------+--------+--------+--------+-------+-------+--------+--------+--------+
    |   1    |    2   |    3   |    4   |   5   |   6   |    7   |    8   |   9    |
    +========+========+========+========+=======+=======+========+========+========+
    | TEMPB3 |   SID  |   EID  |  T(A)  |  T(B) |  T(C) | TPY(A) | TPZ(A) | TPY(B) |
    +--------+--------+--------+--------+-------+-------+--------+--------+--------+
    |        | TPZ(B) | TPY(C) | TPZ(C) | TC(A) | TD(A) |  TE(A) |  TF(A) |  TC(B) |
    +--------+--------+--------+--------+-------+-------+--------+--------+--------+
    |        |  TD(B) |  TE(B) |  TF(B) | TC(C) | TD(C) |  TE(C) |  TF(C) |        |
    +--------+--------+--------+--------+-------+-------+--------+--------+--------+
    |        | Element ID List                                                     |
    +--------+--------+--------+--------+-------+-------+--------+--------+--------+

    Notes
    -----
    - Each card stores EID plus an optional list of other elements
      (THRU/BY allowed) that share the same temperature field.
    - Each (n, 3) array is the value at ends A, B and C.

    """
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.n = 0
        self.load_id = np.array([], dtype='int32')
        self.element_id = np.array([], dtype='int32')
        self.temperature = np.zeros((0, 3), dtype=fdtype)
        self.tpy = np.zeros((0, 3), dtype=fdtype)
        self.tpz = np.zeros((0, 3), dtype=fdtype)
        self.tc = np.zeros((0, 3), dtype=fdtype)
        self.td = np.zeros((0, 3), dtype=fdtype)
        self.te = np.zeros((0, 3), dtype=fdtype)
        self.tf = np.zeros((0, 3), dtype=fdtype)
        self.nelement = np.array([], dtype='int32')
        self.elements = np.array([], dtype='int32')

    def add(self, sid: int, eid: int, t: list[float],
            tpy: list[float], tpz: list[float],
            tc: list[float], td: list[float], te: list[float], tf: list[float],
            eids: list[int], ifile: int=0, comment: str='') -> int:
        """
        Creates a TEMPB3 card

        Parameters
        ----------
        sid : int
            temperature load set id
        eid : int
            CBEAM3 element id
        t, tpy, tpz, tc, td, te, tf : list[float]
            values at ends A, B, C
        eids : list[int]
            other elements that share the temperature field
        """
        self.cards.append((sid, eid, t, tpy, tpz, tc, td, te, tf, list(eids), ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        sid = integer(card, 1, 'sid')
        eid = integer(card, 2, 'eid')
        t = [double_or_blank(card, 3 + i, f'T({end})', default=0.0)
             for i, end in enumerate('ABC')]
        tpy = []
        tpz = []
        ifield = 6
        for end in 'ABC':
            tpy.append(double_or_blank(card, ifield, f'TPY({end})', default=0.0))
            tpz.append(double_or_blank(card, ifield + 1, f'TPZ({end})', default=0.0))
            ifield += 2
        tc = []
        td = []
        te = []
        tf = []
        for end in 'ABC':
            tc.append(double_or_blank(card, ifield, f'TC({end})', default=0.0))
            td.append(double_or_blank(card, ifield + 1, f'TD({end})', default=0.0))
            te.append(double_or_blank(card, ifield + 2, f'TE({end})', default=0.0))
            tf.append(double_or_blank(card, ifield + 3, f'TF({end})', default=0.0))
            ifield += 4
        ifield += 1  # skip the blank field 9 of the third line
        eids = []
        if len(card) > ifield:
            eid_fields = [field for field in card[ifield:] if field is not None]
            if eid_fields:
                eids = expand_thru_by(eid_fields, set_fields=True, sort_fields=True,
                                      require_int=True, allow_blanks=False)
        self.cards.append((sid, eid, t, tpy, tpz, tc, td, te, tf, eids, ifile, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        idtype = self.model.idtype
        load_id = np.zeros(ncards, dtype=idtype)
        element_id = np.zeros(ncards, dtype=idtype)
        temperature = np.zeros((ncards, 3), dtype=fdtype)
        tpy = np.zeros((ncards, 3), dtype=fdtype)
        tpz = np.zeros((ncards, 3), dtype=fdtype)
        tc = np.zeros((ncards, 3), dtype=fdtype)
        td = np.zeros((ncards, 3), dtype=fdtype)
        te = np.zeros((ncards, 3), dtype=fdtype)
        tf = np.zeros((ncards, 3), dtype=fdtype)
        nelement = np.zeros(ncards, dtype='int32')
        all_elements = []
        for icard, card in enumerate(self.cards):
            (sid, eid, ti, tpyi, tpzi, tci, tdi, tei, tfi, eids, ifilei, comment) = card
            load_id[icard] = sid
            element_id[icard] = eid
            temperature[icard, :] = ti
            tpy[icard, :] = tpyi
            tpz[icard, :] = tpzi
            tc[icard, :] = tci
            td[icard, :] = tdi
            te[icard, :] = tei
            tf[icard, :] = tfi
            nelement[icard] = len(eids)
            all_elements.extend(eids)
        elements = np.array(all_elements, dtype=idtype)
        self._save(load_id, element_id, temperature, tpy, tpz,
                   tc, td, te, tf, nelement, elements)
        self.cards = []

    def _save(self, load_id, element_id, temperature, tpy, tpz,
              tc, td, te, tf, nelement, elements) -> None:
        if len(self.load_id) != 0:
            load_id = np.hstack([self.load_id, load_id])
            element_id = np.hstack([self.element_id, element_id])
            temperature = np.vstack([self.temperature, temperature])
            tpy = np.vstack([self.tpy, tpy])
            tpz = np.vstack([self.tpz, tpz])
            tc = np.vstack([self.tc, tc])
            td = np.vstack([self.td, td])
            te = np.vstack([self.te, te])
            tf = np.vstack([self.tf, tf])
            nelement = np.hstack([self.nelement, nelement])
            elements = np.hstack([self.elements, elements])
        self.load_id = load_id
        self.element_id = element_id
        self.temperature = temperature
        self.tpy = tpy
        self.tpz = tpz
        self.tc = tc
        self.td = td
        self.te = te
        self.tf = tf
        self.nelement = nelement
        self.elements = elements
        self.n = len(load_id)

    def __apply_slice__(self, load: TEMPB3, i: np.ndarray) -> None:
        load.n = len(i)
        load.load_id = self.load_id[i]
        load.element_id = self.element_id[i]
        load.temperature = self.temperature[i, :]
        load.tpy = self.tpy[i, :]
        load.tpz = self.tpz[i, :]
        load.tc = self.tc[i, :]
        load.td = self.td[i, :]
        load.te = self.te[i, :]
        load.tf = self.tf[i, :]
        load.elements = hslice_by_idim(i, self.ielement, self.elements)
        load.nelement = self.nelement[i]

    @property
    def ielement(self) -> np.ndarray:
        return make_idim(self.n, self.nelement)

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        used_dict['element_id'].append(self.element_id)
        used_dict['element_id'].append(self.elements)

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        all_eids = stack_ids(self.model.element_cards, 'element_id')
        used_eids = np.hstack([self.element_id, self.elements]) if len(self.elements) else self.element_id
        geom_check(self,
                   missing,
                   element_id=(all_eids, used_eids))

    @property
    def max_id(self) -> int:
        max_id = max(self.load_id.max(), self.element_id.max())
        if len(self.elements):
            max_id = max(max_id, self.elements.max())
        return max_id

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        load_ids = array_str(self.load_id, size=size)
        element_ids = array_str(self.element_id, size=size)
        for sid, eid, t, tpy, tpz, tc, td, te, tf, (ieid0, ieid1) in zip(
                load_ids, element_ids, self.temperature, self.tpy, self.tpz,
                self.tc, self.td, self.te, self.tf, self.ielement):
            list_fields = ['TEMPB3', sid, eid] + t.tolist()
            for tpyi, tpzi in zip(tpy, tpz):
                list_fields.extend([tpyi, tpzi])
            for tci, tdi, tei, tfi in zip(tc, td, te, tf):
                list_fields.extend([tci, tdi, tei, tfi])
            eids = self.elements[ieid0:ieid1].tolist()
            if eids:
                list_fields.append(None)
                list_fields.extend(collapse_thru_by(eids))
            bdf_file.write(print_card(list_fields))
        return


class RADM(VectorizedBaseCard):
    """
    Defines the radiation properties of a boundary element for heat transfer
    analysis

    """
    _id_name = 'rad_mid'

    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.n = 0
        self.rad_mid = np.array([], dtype='int32')
        self.absorptivity = np.array([], dtype=fdtype)
        self.nemissivity = np.array([], dtype='int32')
        self.emissivity = np.array([], dtype=fdtype)

    def add(self, radmid: int, absorb: float, emissivity: list[float],
            ifile: int=0, comment: str='') -> int:
        if isinstance(emissivity, float_types):
            emissivity = [emissivity]
        self.cards.append((radmid, absorb, emissivity, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """
        Adds a RADM card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        nfields = card.nfields
        radmid = integer(card, 1, 'radmid')
        absorb = double_or_blank(card, 2, 'absorb')
        emissivity = fields(double, card, 'emissivity', i=3, j=nfields)
        assert isinstance(emissivity, list), emissivity
        self.cards.append((radmid, absorb, emissivity, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        rad_mid = np.zeros(ncards, dtype='int32')
        absorptivity = np.zeros(ncards, dtype=fdtype)
        nemissivity = np.zeros(ncards, dtype='int32')

        assert ncards > 0, ncards

        all_emissivity = []
        for icard, card in enumerate(self.cards):
            (radmid, absorb, emissivity, comment) = card
            rad_mid[icard] = radmid
            absorptivity[icard] = absorb
            nemissivity[icard] = len(emissivity)
            all_emissivity.extend(emissivity)
        emissivity = np.array(all_emissivity, dtype=fdtype)
        self._save(rad_mid, absorptivity, nemissivity, emissivity)
        self.cards = []

    def _save(self, rad_mid, absorptivity, nemissivity, emissivity):
        self.rad_mid = rad_mid
        self.absorptivity = absorptivity
        self.nemissivity = nemissivity
        self.emissivity = emissivity

    def __apply_slice__(self, load: QHBDY, i: np.ndarray) -> None:
        load.rad_mid = self.rad_mid[i]
        load.absorptivity = self.absorptivity[i]
        load.emissivity = hslice_by_idim(i, self.iemissivity, self.emissivity)
        load.nemissivity = self.nemissivity[i]
        load.n = len(i)

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        pass

    @property
    def iemissivity(self) -> np.ndarray:
        return make_idim(self.n, self.nemissivity)

    @property
    def max_id(self) -> int:
        return self.rad_mid.max()

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)

        rad_mids = array_str(self.rad_mid, size=size)
        for rad_mid, absorb, (iemissivity0, iemissivity1) in zip(
            rad_mids, self.absorptivity, self.iemissivity):
            emissivity = self.emissivity[iemissivity0:iemissivity1].tolist()
            list_fields = ['RADM', rad_mid, absorb] + emissivity
            bdf_file.write(print_card(list_fields))
        return

    def geom_check(self, missing: dict[str, np.ndarray]):
        pass


class RADBC(VectorizedBaseCard):
    """
    Specifies an CHBDYi element face for application of radiation boundary
    conditions

    """
    _id_name = 'node_id'

    def clear(self) -> None:
        self.n = 0
        self.node_id = np.array([], dtype='int32')
        self.factor_ambient = np.array([], dtype=self.model.fdtype)
        self.control_node = np.array([], dtype='int32')
        self.elements = np.array([], dtype='int32')
        self.nelement = np.array([], dtype='int32')

    # def slice_card_by_index(self, i: np.ndarray) -> RADBC:
    #     load = RADBC(self.model)
    #     load.n = len(i)
    #     load.load_id = self.load_id[i]
    #     load.element_id = self.element_id[i]
    #     load.scale = self.scale[i]
    #     load.x = self.x[i, :]
    #     load.pressure = self.pressure[i, :]
    #     return load

    def add(self, node_amb, famb, control_node, eids,
            ifile: int=0, comment: str='') -> int:
        assert len(eids) > 0, eids
        self.cards.append((node_amb, famb, control_node, eids, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        node_amb = integer(card, 1, 'nodamb')
        famb = double(card, 2, 'famb')
        control_node = integer_or_blank(card, 3, 'control_node', default=0)
        nfields = card.nfields
        eids = fields(integer_or_string, card, 'eid', i=4, j=nfields)
        eids_expand = expand_thru_by(eids)
        self.cards.append((node_amb, famb, control_node, eids_expand, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        if self.debug:
            self.model.log.debug(f'parse {self.type}')
        node_id = np.zeros(ncards, dtype='int32')
        factor_ambient = np.zeros(ncards, dtype=self.model.fdtype)
        control_node = np.zeros(ncards, dtype='int32')
        nelement = np.zeros(ncards, dtype='int32')

        assert ncards > 0, ncards

        all_elements = []
        for icard, card in enumerate(self.cards):
            (node_amb, famb, control_nodei, eids, comment) = card
            node_id[icard] = node_amb
            factor_ambient[icard] = famb
            control_node[icard] = control_nodei
            nelement[icard] = len(eids)
            all_elements.extend(eids)

        elements = np.array(all_elements, dtype='int32')
        self._save(node_id, factor_ambient, control_node, nelement, elements)
        self.cards = []

    def _save(self, node_id, factor_ambient, control_node, nelement, elements):
        self.node_id = node_id
        self.factor_ambient = factor_ambient
        self.control_node = control_node
        self.nelement = nelement
        self.elements = elements

    def slice_card_by_index(self, i: np.ndarray) -> RADBC:
        load = RADBC(self.model)
        self.__apply_slice__(load, i)
        return load

    def __apply_slice__(self, load: RADBC, i: np.ndarray) -> None:
        load.node_id = self.node_id[i]
        load.factor_ambient = self.factor_ambient[i]
        load.control_node = self.control_node[i]
        load.elements = hslice_by_idim(i, self.ielement, self.elements)
        load.nelement = self.nelement[i]
        load.n = len(i)

    def geom_check(self, missing: dict[str, np.ndarray]):
        model = self.model
        nid = _thermal_node_ids(model)
        element_id = _chbdy_element_ids(model)
        card_nodes = np.hstack([self.node_id, self.control_node])
        geom_check(self,
                   missing,
                   node=(nid, card_nodes), filter_node0=True,
                   element_id=(element_id, self.elements),
                   )

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        used_dict['node_id'].append(self.node_id)
        used_dict['node_id'].append(self.control_node)
        used_dict['element_id'].append(self.elements)

    def equivalence_nodes(self, nid_old_to_new: dict[int, int]) -> None:
        """helper for bdf_equivalence_nodes"""
        nodes = self.control_node
        for i, nid1 in enumerate(nodes):
            nid2 = nid_old_to_new.get(nid1, nid1)
            nodes[i] = nid2

    @property
    def ielement(self) -> np.ndarray:
        return make_idim(self.n, self.nelement)

    @property
    def max_id(self) -> int:
        return max(self.node_id.max(), self.control_node.max(), self.elements.max())

    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        if len(self.node_id) == 0:
            return ''
        print_card, size = get_print_card_size(size, self.max_id)
        node_ids = array_str(self.node_id, size=size)
        control_nodes = array_default_int(self.control_node, default=0, size=size)
        for nid, famb, (ielement0, ielement1), control_nodei in zip(node_ids, self.factor_ambient, self.ielement, control_nodes):
            eids = self.elements[ielement0:ielement1].tolist()
            eids2 = collapse_thru_by(eids)
            list_fields = ['RADBC', nid, famb, control_nodei] + eids2

            bdf_file.write(print_card(list_fields))
        return


class TEMPAX(Load):
    """
    Defines temperature sets for conical shell problems.

    +--------+-----+------+-------+-------+-----+-------+------+----+
    |    1   |  2  |   3  |   4   |   5   |  6  |   7   |  8   | 9  |
    +========+=====+======+=======+=======+=====+=======+======+====+
    | TEMPAX | SID | RID1 |  PHI1 |  T1   | SID | RID2  | PHI2 | T2 |
    +--------+-----+------+-------+-------+-----+-------+------+----+
    | TEMPAX |  4  |   7  |  30.0 | 105.3 |     |       |      |    |
    +--------+-----+------+-------+-------+-----+-------+------+----+
    """
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.n = 0
        self.load_id = np.array([], dtype='int32')
        self.ring = np.array([], dtype='int32')
        self.phi = np.array([], dtype=fdtype)
        self.temperature = np.array([], dtype=fdtype)

    def add(self, sid: int, ring: int, phi: float, temperature: float,
            ifile: int=0, comment: str='') -> int:
        """Creates a TEMPAX card"""
        self.cards.append((sid, ring, phi, temperature, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        assert len(card) <= 9, f'len(TEMPAX card) = {len(card):d}\ncard={card}'
        sid = integer(card, 1, 'sid')
        ring = integer(card, 2, 'ring0')
        phi = double(card, 3, 'phi0')
        temperature = double(card, 4, 'T0')
        self.cards.append((sid, ring, phi, temperature, ifile, comment))
        self.n += 1

        if card.field(5) is not None:
            sid2 = integer(card, 5, 'sid2')
            ring2 = integer(card, 6, 'ring1')
            phi2 = double(card, 7, 'phi1')
            temperature2 = double(card, 8, 'T1')
            self.cards.append((sid2, ring2, phi2, temperature2, ifile, ''))
            self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        idtype = self.model.idtype
        load_id = np.zeros(ncards, dtype=idtype)
        ring = np.zeros(ncards, dtype=idtype)
        phi = np.zeros(ncards, dtype=fdtype)
        temperature = np.zeros(ncards, dtype=fdtype)
        for icard, card in enumerate(self.cards):
            sidi, ringi, phii, tempi, ifile, comment = card
            load_id[icard] = sidi
            ring[icard] = ringi
            phi[icard] = phii
            temperature[icard] = tempi
        self._save(load_id, ring, phi, temperature)
        self.cards = []

    def _save(self, load_id: np.ndarray, ring: np.ndarray,
              phi: np.ndarray, temperature: np.ndarray) -> None:
        assert len(self.load_id) == 0
        self.load_id = load_id
        self.ring = ring
        self.phi = phi
        self.temperature = temperature
        self.n = len(load_id)

    def __apply_slice__(self, load: TEMPAX, i: np.ndarray) -> None:
        load.load_id = self.load_id[i]
        load.ring = self.ring[i]
        load.phi = self.phi[i]
        load.temperature = self.temperature[i]
        load.n = len(i)

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        pass

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['load_id'].append(self.load_id)

    def convert(self, temperature_scale: float=1.0, **kwargs) -> None:
        self.temperature *= temperature_scale

    @property
    def max_id(self) -> int:
        return max(self.load_id.max(), self.ring.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        load_ids = array_str(self.load_id, size=size)
        rings = array_str(self.ring, size=size)
        phis = array_float(self.phi, size=size, is_double=is_double)
        temperatures = array_float(self.temperature, size=size, is_double=is_double)
        for sid, ring, phi, temp in zip(load_ids, rings, phis, temperatures):
            list_fields = ['TEMPAX', sid, ring, phi, temp]
            bdf_file.write(print_card(list_fields))
        return
