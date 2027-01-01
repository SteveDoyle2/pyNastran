from __future__ import annotations
from typing import Any, Optional, TYPE_CHECKING
import numpy as np
#from pyNastran.bdf.cards.elements.bars import set_blank_if_default
#from pyNastran.bdf.cards.elements.solid import volume4
#from pyNastran.bdf.field_writer_8 import set_blank_if_default
from pyNastran.bdf.bdf_interface.assign_type_force import force_double_or_blank
from pyNastran.bdf.cards.base_card import _format_comment
from pyNastran.bdf.cards.elements.acoustic import (
    ACMODL as ACMODL_obj, AMLREG as AMLREG_obj, MICPNT as MICPNT_obj)
from pyNastran.bdf.bdf_interface.assign_type import (
    integer, double, string, integer_or_blank, double_or_blank,
    integer_string_or_blank, string_or_blank, integer_double_or_blank,
    integer_double_string_or_blank)

from pyNastran.bdfv.utils import hstack_msg, print_card_8
from pyNastran.bdfv.bdf_interface.geom_check import (
    geom_check, find_missing, stack_ids, stack_node_ids, get_tabled_ids,
)
from pyNastran.bdfv.cards.base_card import (
    VectorizedBaseCard, Element, Property, make_idim, hslice_by_idim, vslice_by_idim,
    parse_check, save_ifile_comment) # searchsorted_filter,
from pyNastran.bdfv.cards.write_utils import (
    array_str, array_default_str, array_default_int,
    array_float, array_float_nan, get_print_card_size)
from .utils import get_density_from_material, get_density_from_property, basic_mass_material_id

#from .solid_quality import chexa_quality, tetra_quality, penta_quality, pyram_quality, Quality
#from .solid_utils import chexa_centroid
#from .solid_volume import volume_ctetra, volume_cpenta, volume_cpyram, volume_chexa
from .solid import SolidElement, chexa_quality, chexa_centroid, volume_chexa

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.bdf_interface.bdf_card import BDFCard
    #from pyNastran.bdfv.bdf import BDF
    from pyNastran.bdfv.types import TextIOLike


class CHACBR(SolidElement):
    def clear(self):
        self.n = 0
        self.nodes = np.zeros((0, 20), dtype='int32')
        self.nnode_base = 8
        self.nnode = 20

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        eid = integer(card, 1, 'eid')
        pid = integer(card, 2, 'pid')
        nids = [
            integer(card, 3, 'nid1'), integer(card, 4, 'nid2'),
            integer(card, 5, 'nid3'), integer(card, 6, 'nid4'),
            integer(card, 7, 'nid5'), integer(card, 8, 'nid6'),
            integer(card, 9, 'nid7'), integer(card, 10, 'nid8'),
            integer_or_blank(card, 11, 'nid9', default=0),
            integer_or_blank(card, 12, 'nid10', default=0),
            integer_or_blank(card, 13, 'nid11', default=0),
            integer_or_blank(card, 14, 'nid12', default=0),
            0, # integer_or_blank(card, 15, 'nid13', default=0),
            0, # integer_or_blank(card, 16, 'nid14', default=0),
            0, # integer_or_blank(card, 17, 'nid15', default=0),
            0, # integer_or_blank(card, 18, 'nid16', default=0),
            integer_or_blank(card, 19, 'nid17', default=0),
            integer_or_blank(card, 20, 'nid18', default=0),
            integer_or_blank(card, 21, 'nid19', default=0),
            integer_or_blank(card, 22, 'nid20', default=0),
        ]
        assert len(card) <= 23, f'len(CHACAB card) = {len(card):d}\ncard={card}'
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
        nodes = np.zeros((ncards, 20), dtype=idtype)
        comment = {}
        for icard, card in enumerate(self.cards):
            (eid, pid, nids, ifilei, commenti) = card
            ifile[icard] = ifilei
            if commenti:
                comment[eid] = commenti
            element_id[icard] = eid
            property_id[icard] = pid
            nodes[icard, :] = nids
        self._save(element_id, property_id, nodes)

    @property
    def base_nodes(self) -> np.ndarray:
        base_nodes = self.nodes[:, :8]
        return base_nodes

    @property
    def midside_nodes(self) -> np.ndarray:
        midside_nodes = self.nodes[:, 8:]
        if midside_nodes.shape[1] == 0:
            return midside_nodes
        assert midside_nodes.shape[1] == 12, midside_nodes.shape
        return midside_nodes

    @property
    def allowed_properties(self) -> list[Any]:
        model = self.model
        allowed_properties = [model.pacbar]
        return [prop for prop in allowed_properties if prop.n > 0]

    @property
    def max_id(self) -> int:
        return max(self.element_id.max(), self.property_id.max(), self.nodes.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)

        base_nodes = self.base_nodes
        midside_nodes = self.midside_nodes
        assert base_nodes.min() > 0, (base_nodes.min(), base_nodes.max())

        if midside_nodes.shape[1] == 0:
            for eid, pid, nodes in zip(self.element_id, self.property_id, base_nodes):
                msg = print_card(['CHACBR', eid, pid] + nodes.tolist())
                bdf_file.write(msg)
        else:
            for eid, pid, nodes in zip(self.element_id, self.property_id, self.nodes):
                msg = print_card(['CHACBR', eid, pid] + nodes.tolist())
                bdf_file.write(msg)
        return

    def centroid(self) -> np.ndarray:
        centroid = chexa_centroid(self)
        return centroid

    def center_of_mass(self) -> np.ndarray:
        return self.centroid()

    def volume(self) -> np.ndarray:
        xyz = self.model.grid.xyz_cid0()
        nid = self.model.grid.node_id
        nodes = self.base_nodes

        inode = np.searchsorted(nid, nodes)
        n1 = xyz[inode[:, 0], :]
        n2 = xyz[inode[:, 1], :]
        n3 = xyz[inode[:, 2], :]
        n4 = xyz[inode[:, 3], :]
        n5 = xyz[inode[:, 4], :]
        n6 = xyz[inode[:, 5], :]
        n7 = xyz[inode[:, 6], :]
        n8 = xyz[inode[:, 7], :]
        volume = volume_chexa(n1, n2, n3, n4, n5, n6, n7, n8)
        return volume

    def mass(self) -> np.ndarray:
        #material_id = get_material_from_property(self.property_id, self.allowed_properties)
        #rho = get_density_from_property(self.property_id, self.allowed_properties)
        #if rho.max() == 0. and rho.min() == 0.:
        #return np.zeros(len(rho), rho.dtype)
        #mass = rho * self.volume()
        mass = np.zeros(len(self.element_id), dtype=self.model.fdtype)
        return mass

    def mass_material_id(self) -> np.ndarray:
        """massless; the property has no material (-1)"""
        return np.full(len(self.element_id), -1, dtype=self.element_id.dtype)

    def quality(self):
        out = chexa_quality(self)
        return out


class CHACAB(SolidElement):
    def clear(self):
        self.n = 0
        self.nodes = np.zeros((0, 20), dtype='int32')
        self.nnode_base = 8
        self.nnode = 20

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        eid = integer(card, 1, 'eid')
        pid = integer(card, 2, 'pid')
        nids = [
            integer(card, 3, 'nid1'), integer(card, 4, 'nid2'),
            integer(card, 5, 'nid3'), integer(card, 6, 'nid4'),
            integer(card, 7, 'nid5'), integer(card, 8, 'nid6'),
            integer(card, 9, 'nid7'), integer(card, 10, 'nid8'),
            integer_or_blank(card, 11, 'nid9', default=0),
            integer_or_blank(card, 12, 'nid10', default=0),
            integer_or_blank(card, 13, 'nid11', default=0),
            integer_or_blank(card, 14, 'nid12', default=0),
            0, # integer_or_blank(card, 15, 'nid13', default=0),
            0, # integer_or_blank(card, 16, 'nid14', default=0),
            0, # integer_or_blank(card, 17, 'nid15', default=0),
            0, # integer_or_blank(card, 18, 'nid16', default=0),
            integer_or_blank(card, 19, 'nid17', default=0),
            integer_or_blank(card, 20, 'nid18', default=0),
            integer_or_blank(card, 21, 'nid19', default=0),
            integer_or_blank(card, 22, 'nid20', default=0),
        ]
        assert len(card) <= 23, f'len(CHACAB card) = {len(card):d}\ncard={card}'
        self.cards.append((eid, pid, nids, ifile, comment))
        self.n += 1
        return self.n - 1

    @property
    def allowed_properties(self) -> list[Any]:
        model = self.model
        allowed_properties = [model.pacabs]
        return [prop for prop in allowed_properties if prop.n > 0]

    @Element.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        element_id = np.zeros(ncards, dtype=idtype)
        property_id = np.zeros(ncards, dtype=idtype)
        nodes = np.zeros((ncards, 20), dtype=idtype)
        for icard, card in enumerate(self.cards):
            (eid, pid, nids, ifilei, comment) = card
            element_id[icard] = eid
            property_id[icard] = pid
            nodes[icard, :] = nids
        self._save(element_id, property_id, nodes)

    @property
    def base_nodes(self) -> np.ndarray:
        base_nodes = self.nodes[:, :8]
        return base_nodes

    @property
    def midside_nodes(self) -> np.ndarray:
        midside_nodes = self.nodes[:, 8:]
        if midside_nodes.shape[1] == 0:
            return midside_nodes
        assert midside_nodes.shape[1] == 12, midside_nodes.shape
        return midside_nodes

    @property
    def max_id(self) -> int:
        return max(self.element_id.max(), self.property_id.max(), self.nodes.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)

        base_nodes = self.base_nodes
        midside_nodes = self.midside_nodes
        assert base_nodes.min() > 0, (base_nodes.min(), base_nodes.max())

        if midside_nodes.shape[1] == 0:
            for eid, pid, nodes in zip(self.element_id, self.property_id, base_nodes):
                msg = print_card(['CHACAB', eid, pid] + nodes.tolist())
                bdf_file.write(msg)
        else:
            for eid, pid, nodes in zip(self.element_id, self.property_id, self.nodes):
                msg = print_card(['CHACAB', eid, pid] + nodes.tolist())
                bdf_file.write(msg)
        return

    def centroid(self) -> np.ndarray:
        centroid = chexa_centroid(self)
        return centroid

    def center_of_mass(self) -> np.ndarray:
        return self.centroid()

    def volume(self) -> np.ndarray:
        xyz = self.model.grid.xyz_cid0()
        nid = self.model.grid.node_id
        nodes = self.base_nodes

        inode = np.searchsorted(nid, nodes)
        n1 = xyz[inode[:, 0], :]
        n2 = xyz[inode[:, 1], :]
        n3 = xyz[inode[:, 2], :]
        n4 = xyz[inode[:, 3], :]
        n5 = xyz[inode[:, 4], :]
        n6 = xyz[inode[:, 5], :]
        n7 = xyz[inode[:, 6], :]
        n8 = xyz[inode[:, 7], :]
        volume = volume_chexa(n1, n2, n3, n4, n5, n6, n7, n8)
        return volume

    def mass(self) -> np.ndarray:
        #material_id = get_material_from_property(self.property_id, self.allowed_properties)
        #rho = get_density_from_property(self.property_id, self.allowed_properties)
        #if rho.max() == 0. and rho.min() == 0.:
        #return np.zeros(len(rho), rho.dtype)
        #mass = rho * self.volume()
        mass = np.zeros(len(self.element_id), dtype=self.model.fdtype)
        return mass

    def mass_material_id(self) -> np.ndarray:
        """massless; the property has no material (-1)"""
        return np.full(len(self.element_id), -1, dtype=self.element_id.dtype)

    def quality(self):
        out = chexa_quality(self)
        return out

class PACBAR(Property):
    """
    +--------+-----+-------+--------+--------+--------+---------+------+
    |    1   |  2  |   3   |   4    |    5   |    6   |    7    |   8  |
    +========+=====+=======+========+========+========+=========+======+
    | PACBAR | PID | MBACK | MSEPTM | FRESON | KRESON |         |      |
    +--------+-----+-------+--------+--------+--------+---------+------+
    | PACBAR |  12 |  1.0  |  0.01  |  400.0 |        |         |      |
    +--------+-----+-------+--------+--------+--------+---------+------+

    PID Property identification number. (Integer > 0)
    MBACK Mass per unit area of the backing material. (Real > 0.0)
    MSEPTM Mass per unit area of the septum material. (Real > 0.0)
    FRESON Resonant frequency of the sandwich construction in hertz. (Real > 0.0 or blank)
    KRESON Resonant stiffness of the sandwich construction. (Real > 0.0 or blank)
    """
    _show_attributes = ['property_id', 'mass_backing', 'mass_septum',
                        'freq_resonant', 'k_resonant']
    @Property.clear_check
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.property_id = np.array([], dtype='int32')
        self.mass_backing = np.array([], dtype=fdtype)
        self.mass_septum = np.array([], dtype=fdtype)

        self.freq_resonant = np.array([], dtype=fdtype)
        self.k_resonant = np.array([], dtype=fdtype)

    def __apply_slice__(self, prop: PACBAR, i: np.ndarray) -> None:  # ignore[override]
        prop.property_id = self.property_id[i]
        prop.mass_backing = self.mass_backing[i]
        prop.mass_septum = self.mass_septum[i]
        prop.freq_resonant = self.freq_resonant[i]
        prop.k_resonant = self.k_resonant[i]
        prop.n = len(i)

    def add(self, pid: int, mass_backing: float, mass_septum: float,
            freq_resonant: float, k_resonant: float,
            ifile: int=0, comment: str='') -> int:
        self.cards.append((pid, mass_backing, mass_septum, freq_resonant, k_resonant, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        pid = integer(card, 1, 'pid')
        mass_backing = double(card, 2, 'mass_backing')
        mass_septum = double(card, 3, 'mass_septum')
        freq_resonant = double_or_blank(card, 4, 'freq_resonant', default=np.nan)
        k_resonant = double_or_blank(card, 5, 'k_resonant', default=np.nan)
        assert len(card) <= 6, f'len(PACBAR card) = {len(card):d}\ncard={card}'

        self.cards.append((pid, mass_backing, mass_septum, freq_resonant, k_resonant, ifile, comment))
        self.n += 1
        return self.n - 1

    @Property.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)

        property_id = np.zeros(ncards, dtype='int32')
        mass_backing = np.zeros(ncards, dtype=fdtype)
        mass_septum = np.zeros(ncards, dtype=fdtype)
        freq_resonant = np.zeros(ncards, dtype=fdtype)
        k_resonant = np.zeros(ncards, dtype=fdtype)

        for icard, card in enumerate(self.cards):
            (pid, mass_backingi, mass_septumi, freq_resonanti, k_resonanti,
             ifilei, comment) = card

            property_id[icard] = pid
            mass_backing[icard] = mass_backingi
            mass_septum[icard] = mass_septumi

            freq_resonant[icard] = freq_resonanti
            k_resonant[icard] = k_resonanti
        self._save(property_id, mass_backing, mass_septum, freq_resonant, k_resonant)
        self.sort()
        self.cards = []

    def _save(self, property_id, mass_backing, mass_septum, freq_resonant, k_resonant):
        if len(self.property_id) != 0:
            property_id = np.hstack([self.property_id, property_id])
            mass_backing = np.hstack([self.mass_backing, mass_backing])
            mass_septum = np.hstack([self.mass_septum, mass_septum])
            freq_resonant = np.hstack([self.freq_resonant, freq_resonant])
            k_resonant = np.hstack([self.k_resonant, k_resonant])

        nproperties = len(property_id)
        self.property_id = property_id
        self.mass_backing = mass_backing
        self.mass_septum = mass_septum

        self.freq_resonant = freq_resonant
        self.k_resonant = k_resonant
        self.n = nproperties

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        """PACBAR has no material or table references"""
        pass

    def geom_check(self, missing: dict[str, np.ndarray]):
        """PACBAR has no material or table references"""
        pass

    #def geom_check(self, missing: dict[str, np.ndarray]):
        #model = self.model
        #cid = model.coord.coord_id
        #mids = hstack_msg([mat.material_id for mat in self.allowed_materials],
                          #msg=f'no solid materials for {self.type}')
        #ucoord_id = np.unique(self.coord_id)
        #ucoord_id = np.setdiff1d(ucoord_id, [-1])
        #mids.sort()
        #geom_check(self,
                   #missing,
                   #coord=(cid, ucoord_id),
                   #material_id=(mids, self.material_id))

    @property
    def max_id(self) -> int:
        return self.property_id.max()

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)

        property_id = array_str(self.property_id, size=size)
        mass_backings = array_float(self.mass_backing, size=size, is_double=False)
        mass_septums = array_float(self.mass_septum, size=size, is_double=False)
        freq_resonants = array_float(self.freq_resonant, size=size, is_double=False)
        k_resonants = array_float_nan(self.k_resonant, size=size, is_double=False)
        for pid, mass_backing, mass_septum, freq_resonant, k_resonant in zip(
            property_id, mass_backings, mass_septums, freq_resonants, k_resonants):
            fields = ['PACBAR', pid, mass_backing, mass_septum, freq_resonant, k_resonant]
            bdf_file.write(print_card(fields))
        return

    #@property
    #def allowed_materials(self) -> list[Any]:
        #"""TODO: what about SOL 200 or undefined case control decks?"""
        ##MAT1, MAT3, MAT4, MAT5, MAT9, MAT10,
        ##MAT10C, MATF10C, MAT11, or MATPOR
        #model = self.model
        #if model.is_thermal:
            #all_materials = [model.mat4, model.mat5]
        #else:
            #all_materials = [model.mat1, model.mat9, model.mat10, model.mat11]
        #materials = [mat for mat in all_materials if mat.n > 0]
        #assert len(materials) > 0, f'{self.type}: all_allowed_materials={all_materials}\nall_materials={self.model.material_cards}'
        #return materials

    #def rho(self) -> np.ndarray:
        #rho = get_density_from_material(self.material_id, self.allowed_materials)
        #return rho


class PACABS(Property):
    """
    Acoustic absorber property for a CHACAB

    +--------+-----+-------+------+------+------+-------+-----+
    |    1   |  2  |   3   |   4  |   5  |   6  |   7   |  8  |
    +========+=====+=======+======+======+======+=======+=====+
    | PACABS | PID | SYNTH | TID1 | TID2 | TID3 | CUTFR |  B  |
    +--------+-----+-------+------+------+------+-------+-----+
    |        |  K  |   M   |      |      |      |       |     |
    +--------+-----+-------+------+------+------+-------+-----+

    Notes
    -----
    TID1/TID2/TID3 (resistance, reactance, weighting) are TABLEDi ids; a
    blank id is stored as 0.  A blank B/K/M is stored as nan and written
    back blank.
    """
    _show_attributes = ['property_id', 'synth',
                        'table_resistance', 'table_reactance', 'table_weight',
                        'cutoff_freq', 'b', 'k', 'm']

    @Property.clear_check
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.property_id = np.array([], dtype='int32')
        self.synth = np.array([], dtype='bool')
        self.table_resistance = np.array([], dtype='int32')
        self.table_reactance = np.array([], dtype='int32')
        self.table_weight = np.array([], dtype='int32')
        self.cutoff_freq = np.array([], dtype=fdtype)
        self.b = np.array([], dtype=fdtype)
        self.k = np.array([], dtype=fdtype)
        self.m = np.array([], dtype=fdtype)

    def add(self, pid: int, cutfr: float,
            b: float=np.nan, k: float=np.nan, m: float=np.nan,
            synth: bool=True,
            tid_resistance: int=0, tid_reactance: int=0, tid_weight: int=0,
            ifile: int=0, comment: str='') -> int:
        """
        Creates a PACABS card

        Parameters
        ----------
        pid : int
            property id
        cutfr : float
            cutoff frequency for the TIDi tables (Real > 0.0)
        b, k, m : float; default=nan (blank)
            equivalent damping, stiffness and mass per unit area
        synth : bool; default=True
            calculate B, K and M from the TIDi tables
        tid_resistance, tid_reactance, tid_weight : int; default=0
            TABLEDi ids of the resistance, reactance and weighting function
        ifile : int; default=0
            the file index
        comment : str; default=''
            a comment for the card
        """
        b, k, m = (np.nan if value is None else value for value in (b, k, m))
        tids = [0 if tid is None else tid for tid in (tid_resistance, tid_reactance, tid_weight)]
        self.cards.append((pid, synth, *tids, cutfr, b, k, m, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        pid = integer(card, 1, 'pid')
        synth = string_or_blank(card, 2, 'synth', default='YES')
        assert synth in {'YES', 'NO'}, f'synth={synth!r}\ncard={card}'
        tid_resistance = integer_or_blank(card, 3, 'tid_resistance', default=0)
        tid_reactance = integer_or_blank(card, 4, 'tid_reactance', default=0)
        tid_weight = integer_or_blank(card, 5, 'tid_weight', default=0)
        cutfr = double(card, 7, 'cutfr')
        b = double_or_blank(card, 8, 'b', default=np.nan)
        k = double_or_blank(card, 9, 'k', default=np.nan)
        m = double_or_blank(card, 10, 'm', default=np.nan)
        assert len(card) <= 11, f'len(PACABS card) = {len(card):d}\ncard={card}'
        self.cards.append((pid, synth == 'YES', tid_resistance, tid_reactance, tid_weight,
                           cutfr, b, k, m, ifile, comment))
        self.n += 1
        return self.n - 1

    @Property.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        ifile = np.zeros(ncards, dtype='int32')
        property_id = np.zeros(ncards, dtype='int32')
        synth = np.zeros(ncards, dtype='bool')
        tables = np.zeros((ncards, 3), dtype='int32')
        values = np.zeros((ncards, 4), dtype=self.model.fdtype)
        comment = {}
        for icard, card in enumerate(self.cards):
            (pid, synthi, tid1, tid2, tid3, cutfr, b, k, m, ifilei, commenti) = card
            ifile[icard] = ifilei
            if commenti:
                comment[pid] = commenti
            property_id[icard] = pid
            synth[icard] = synthi
            tables[icard, :] = [tid1, tid2, tid3]
            values[icard, :] = [cutfr, b, k, m]
        self._save(property_id, synth, tables[:, 0], tables[:, 1], tables[:, 2],
                   values[:, 0], values[:, 1], values[:, 2], values[:, 3],
                   ifile=ifile, comment=comment)
        self.sort()
        self.cards = []

    def _save(self, property_id, synth,
              table_resistance, table_reactance, table_weight,
              cutoff_freq, b, k, m,
              ifile=None, comment: dict[int, str] | None=None) -> None:
        if ifile is None:
            ifile = np.zeros(len(property_id), dtype='int32')
        if len(self.property_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            property_id = np.hstack([self.property_id, property_id])
            synth = np.hstack([self.synth, synth])
            table_resistance = np.hstack([self.table_resistance, table_resistance])
            table_reactance = np.hstack([self.table_reactance, table_reactance])
            table_weight = np.hstack([self.table_weight, table_weight])
            cutoff_freq = np.hstack([self.cutoff_freq, cutoff_freq])
            b = np.hstack([self.b, b])
            k = np.hstack([self.k, k])
            m = np.hstack([self.m, m])
        save_ifile_comment(self, ifile, comment)
        self.property_id = property_id
        self.synth = synth
        self.table_resistance = table_resistance
        self.table_reactance = table_reactance
        self.table_weight = table_weight
        self.cutoff_freq = cutoff_freq
        self.b = b
        self.k = k
        self.m = m
        self.n = len(property_id)

    def __apply_slice__(self, prop: PACABS, i: np.ndarray) -> None:  # ignore[override]
        prop.n = len(i)
        self._slice_comment(prop, i)
        prop.ifile = self.ifile[i]
        prop.property_id = self.property_id[i]
        prop.synth = self.synth[i]
        prop.table_resistance = self.table_resistance[i]
        prop.table_reactance = self.table_reactance[i]
        prop.table_weight = self.table_weight[i]
        prop.cutoff_freq = self.cutoff_freq[i]
        prop.b = self.b[i]
        prop.k = self.k[i]
        prop.m = self.m[i]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        tables = np.unique(np.hstack([
            self.table_resistance, self.table_reactance, self.table_weight]))
        used_dict['tabled_id'].append(tables[tables > 0])

    def geom_check(self, missing: dict[str, np.ndarray]):
        tids = get_tabled_ids(self.model)
        used_tids = np.hstack([self.table_resistance, self.table_reactance, self.table_weight])
        used_tids = used_tids[used_tids > 0]
        if len(used_tids):
            geom_check(self, missing, tabled_id=(tids, used_tids))

    @property
    def max_id(self) -> int:
        return max(self.property_id.max(), self.table_resistance.max(),
                   self.table_reactance.max(), self.table_weight.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        property_ids = array_str(self.property_id, size=size)
        tid1s = array_default_int(self.table_resistance, default=0, size=size)
        tid2s = array_default_int(self.table_reactance, default=0, size=size)
        tid3s = array_default_int(self.table_weight, default=0, size=size)
        cutfrs = array_float(self.cutoff_freq, size=size, is_double=is_double)
        bs = array_float_nan(self.b, size=size, is_double=is_double)
        ks = array_float_nan(self.k, size=size, is_double=is_double)
        ms = array_float_nan(self.m, size=size, is_double=is_double)
        for pid, synth, tid1, tid2, tid3, cutfr, b, k, m in zip(
                property_ids, self.synth, tid1s, tid2s, tid3s, cutfrs, bs, ks, ms):
            synth_str = 'YES' if synth else 'NO'
            list_fields = ['PACABS', pid, synth_str, tid1, tid2, tid3, None, cutfr, b,
                           k, m]
            bdf_file.write(print_card(list_fields))
        return


class PMIC(Property):
    """
    Microphone property (massless)

    +------+-----+
    |   1  |  2  |
    +======+=====+
    | PMIC | PID |
    +------+-----+

    Notes
    -----
    May be used by CROD, CTRIA3, CQUAD4, CHEXA, CPENTA, CTETRA and CPYRAM.
    The element has no stiffness or mass, so the thickness, area, nsm and
    density are all 0.
    """
    _show_attributes = ['property_id']

    @Property.clear_check
    def clear(self) -> None:
        self.property_id = np.array([], dtype='int32')

    def add(self, pid: int, ifile: int=0, comment: str='') -> int:
        """Creates a PMIC card"""
        self.cards.append((pid, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        pid = integer(card, 1, 'pid')
        assert len(card) <= 2, f'len(PMIC card) = {len(card):d}\ncard={card}'
        self.cards.append((pid, ifile, comment))
        self.n += 1
        return self.n - 1

    @Property.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        ifile = np.zeros(ncards, dtype='int32')
        property_id = np.zeros(ncards, dtype='int32')
        comment = {}
        for icard, (pid, ifilei, commenti) in enumerate(self.cards):
            ifile[icard] = ifilei
            if commenti:
                comment[pid] = commenti
            property_id[icard] = pid
        self._save(property_id, ifile=ifile, comment=comment)
        self.sort()
        self.cards = []

    def _save(self, property_id, ifile=None,
              comment: dict[int, str] | None=None) -> None:
        if ifile is None:
            ifile = np.zeros(len(property_id), dtype='int32')
        if len(self.property_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            property_id = np.hstack([self.property_id, property_id])
        save_ifile_comment(self, ifile, comment)
        self.property_id = property_id
        self.n = len(property_id)

    def __apply_slice__(self, prop: PMIC, i: np.ndarray) -> None:  # ignore[override]
        prop.n = len(i)
        self._slice_comment(prop, i)
        prop.ifile = self.ifile[i]
        prop.property_id = self.property_id[i]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        pass

    def geom_check(self, missing: dict[str, np.ndarray]):
        pass

    def _zeros(self) -> np.ndarray:
        return np.zeros(len(self.property_id), dtype=self.model.fdtype)

    @property
    def nsm(self) -> np.ndarray:
        return self._zeros()

    @property
    def material_id(self) -> np.ndarray:
        """PMIC has no material; -1 (like a blank PSHELL MID) for every property"""
        return np.full(len(self.property_id), -1, dtype=self.property_id.dtype)

    def mass_material_id(self) -> np.ndarray:
        return self.material_id

    def expanded_mass_material_id(self) -> tuple[np.ndarray, np.ndarray]:
        return self.property_id, self.material_id

    def total_thickness(self) -> np.ndarray:
        return self._zeros()

    def mass_per_area(self) -> np.ndarray:
        return self._zeros()

    def area(self) -> np.ndarray:
        return self._zeros()

    def mass_per_length(self) -> np.ndarray:
        return self._zeros()

    def rho(self) -> np.ndarray:
        return self._zeros()

    @property
    def max_id(self) -> int:
        return self.property_id.max()

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for pid in array_str(self.property_id, size=size):
            bdf_file.write(print_card(['PMIC', pid]))
        return


class PAABSF1(Property):
    """
    Frequency-dependent acoustic impedance/admittance property for a CAABSF (NX)

    +---------+-----+-------+------+-------+-------+
    |    1    |  2  |   3   |   4  |   5   |   6   |
    +=========+=====+=======+======+=======+=======+
    | PAABSF1 | PID | PTYPE | FORM | ZR/ZM | ZI/ZP |
    +---------+-----+-------+------+-------+-------+

    Notes
    -----
    ZR/ZI are a float (constant) or an int (TABLEDi id).  Each is stored as
    a float value plus a table id; a table id > 0 means the field is a
    table id and the float is ignored.
    """
    _show_attributes = ['property_id', 'ptype', 'form',
                        'zr', 'zi', 'zr_table', 'zi_table']

    @Property.clear_check
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.property_id = np.array([], dtype='int32')
        self.ptype = np.array([], dtype='|U3')
        self.form = np.array([], dtype='|U5')
        self.zr = np.array([], dtype=fdtype)
        self.zi = np.array([], dtype=fdtype)
        self.zr_table = np.array([], dtype='int32')
        self.zi_table = np.array([], dtype='int32')

    def add(self, pid: int, ptype: str='IMP', form: str='REAL',
            zr: int | float=0.0, zi: int | float=0.0,
            ifile: int=0, comment: str='') -> int:
        """
        Creates a PAABSF1 card

        Parameters
        ----------
        pid : int
            property id; matches a CAABSF pid
        ptype : str; default='IMP'
            IMP (impedance) or ADM (admittance)
        form : str; default='REAL'
            REAL: (ZR, ZI); PHASE: (ZM, ZP in degrees)
        zr, zi : int | float; default=0.0
            float: constant value; int: TABLEDi id
        ifile : int; default=0
            the file index
        comment : str; default=''
            a comment for the card
        """
        assert ptype in {'IMP', 'ADM'}, f'ptype={ptype!r}'
        assert form in {'REAL', 'PHASE'}, f'form={form!r}'
        self.cards.append((pid, ptype, form, zr, zi, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        pid = integer(card, 1, 'pid')
        ptype = string_or_blank(card, 2, 'ptype', default='IMP')
        form = string_or_blank(card, 3, 'form', default='REAL')
        zr = integer_double_or_blank(card, 4, 'zr/zm', default=0.0)
        zi = integer_double_or_blank(card, 5, 'zi/zp', default=0.0)
        assert len(card) <= 6, f'len(PAABSF1 card) = {len(card):d}\ncard={card}'
        assert ptype in {'IMP', 'ADM'}, f'ptype={ptype!r}\ncard={card}'
        assert form in {'REAL', 'PHASE'}, f'form={form!r}\ncard={card}'
        self.cards.append((pid, ptype, form, zr, zi, ifile, comment))
        self.n += 1
        return self.n - 1

    @Property.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        ifile = np.zeros(ncards, dtype='int32')
        property_id = np.zeros(ncards, dtype='int32')
        ptype = np.zeros(ncards, dtype='|U3')
        form = np.zeros(ncards, dtype='|U5')
        zr = np.zeros(ncards, dtype=fdtype)
        zi = np.zeros(ncards, dtype=fdtype)
        zr_table = np.zeros(ncards, dtype='int32')
        zi_table = np.zeros(ncards, dtype='int32')
        comment = {}
        for icard, card in enumerate(self.cards):
            (pid, ptypei, formi, zri, zii, ifilei, commenti) = card
            ifile[icard] = ifilei
            if commenti:
                comment[pid] = commenti
            property_id[icard] = pid
            ptype[icard] = ptypei
            form[icard] = formi
            zr[icard], zr_table[icard] = _split_value_table(zri)
            zi[icard], zi_table[icard] = _split_value_table(zii)
        self._save(property_id, ptype, form, zr, zi, zr_table, zi_table,
                   ifile=ifile, comment=comment)
        self.sort()
        self.cards = []

    def _save(self, property_id, ptype, form, zr, zi, zr_table, zi_table,
              ifile=None, comment: dict[int, str] | None=None) -> None:
        if ifile is None:
            ifile = np.zeros(len(property_id), dtype='int32')
        if len(self.property_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            property_id = np.hstack([self.property_id, property_id])
            ptype = np.hstack([self.ptype, ptype])
            form = np.hstack([self.form, form])
            zr = np.hstack([self.zr, zr])
            zi = np.hstack([self.zi, zi])
            zr_table = np.hstack([self.zr_table, zr_table])
            zi_table = np.hstack([self.zi_table, zi_table])
        save_ifile_comment(self, ifile, comment)
        self.property_id = property_id
        self.ptype = ptype
        self.form = form
        self.zr = zr
        self.zi = zi
        self.zr_table = zr_table
        self.zi_table = zi_table
        self.n = len(property_id)

    def __apply_slice__(self, prop: PAABSF1, i: np.ndarray) -> None:  # ignore[override]
        prop.n = len(i)
        self._slice_comment(prop, i)
        prop.ifile = self.ifile[i]
        prop.property_id = self.property_id[i]
        prop.ptype = self.ptype[i]
        prop.form = self.form[i]
        prop.zr = self.zr[i]
        prop.zi = self.zi[i]
        prop.zr_table = self.zr_table[i]
        prop.zi_table = self.zi_table[i]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        tables = np.unique(np.hstack([self.zr_table, self.zi_table]))
        used_dict['tabled_id'].append(tables[tables > 0])

    def geom_check(self, missing: dict[str, np.ndarray]):
        tids = get_tabled_ids(self.model)
        used_tids = np.hstack([self.zr_table, self.zi_table])
        used_tids = used_tids[used_tids > 0]
        if len(used_tids):
            geom_check(self, missing, tabled_id=(tids, used_tids))

    @property
    def max_id(self) -> int:
        return max(self.property_id.max(), self.zr_table.max(), self.zi_table.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        property_ids = array_str(self.property_id, size=size)
        for pid, ptype, form, zr, zi, zr_table, zi_table in zip(
                property_ids, self.ptype, self.form, self.zr, self.zi,
                self.zr_table, self.zi_table):
            zr_field = int(zr_table) if zr_table > 0 else float(zr)
            zi_field = int(zi_table) if zi_table > 0 else float(zi)
            list_fields = ['PAABSF1', pid, ptype, form, zr_field, zi_field]
            bdf_file.write(print_card(list_fields))
        return


def _split_value_table(value: int | float) -> tuple[float, int]:
    """
    Splits an int-or-float field into (value, table_id)

    An int is a TABLEDi id -> (nan, table_id); a float is a constant -> (value, 0).
    """
    if isinstance(value, (int, np.integer)):
        return np.nan, int(value)
    return float(value), 0


class ACMODL(VectorizedBaseCard):
    """
    Fluid-structure interface (coupling) parameters

    NX 2019.2

    +--------+-------+---------+----------+------+--------+--------+---------+----------+
    |    1   |   2   |    3    |     4    |   5  |    6   |    7   |    8    |     9    |
    +========+=======+=========+==========+======+========+========+=========+==========+
    | ACMODL |       |  INFOR  |   FSET   | SSET | NORMAL |        | OVLPANG | SRCHUNIT |
    +--------+-------+---------+----------+------+--------+--------+---------+----------+
    |        | INTOL | AREAOP  |          |      | CTYPE  |        |         |          |
    +--------+-------+---------+----------+------+--------+--------+---------+----------+

    MSC 2016.1

    +--------+-------+---------+----------+------+--------+--------+---------+----------+
    | ACMODL | INTER |  INFOR  |   FSET   | SSET | NORMAL | METHOD | SKNEPSG | DSKNEPS  |
    +--------+-------+---------+----------+------+--------+--------+---------+----------+
    |        | INTOL | ALLSSET | SRCHUNIT |      |        |        |         |          |
    +--------+-------+---------+----------+------+--------+--------+---------+----------+

    Notes
    -----
    - Only one ACMODL is allowed.
    - The card has no id, so ``acmodl_id`` is a 1-based row counter.  It
      keys the comments, which this class writes itself (the generic comment
      writer keys on an integer field 1, which ACMODL doesn't have).
    - ``version`` ('nx'/'msc') picks the layout that is written; the layout
      is detected from the field contents when reading (see
      ``pyNastran.bdf.cards.elements.acoustic._acmodl_layout``).
    - A blank FSET/SSET (all fluid/structural elements) is stored as 0.
    - The fields of the other layout keep their defaults and aren't written.
    """
    _id_name = 'acmodl_id'
    _writes_own_comments = True

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.acmodl_id = np.array([], dtype='int32')
        self.version = np.array([], dtype='|U3')
        self.inter = np.array([], dtype='|U8')
        self.infor = np.array([], dtype='|U8')
        self.fset = np.array([], dtype='int32')
        self.sset = np.array([], dtype='int32')
        self.normal = np.array([], dtype=fdtype)
        self.method = np.array([], dtype='|U8')
        self.sk_neps = np.array([], dtype=fdtype)
        self.dsk_neps = np.array([], dtype=fdtype)
        self.intol = np.array([], dtype=fdtype)
        self.all_set = np.array([], dtype='|U8')
        self.search_unit = np.array([], dtype='|U8')
        self.olvpang = np.array([], dtype=fdtype)
        self.area_op = np.array([], dtype='int32')
        self.ctype = np.array([], dtype='|U8')

    def add(self, infor: str, fset: int | None, sset: int | None,
            normal: float=0.5, olvpang: float=60., search_unit: str='REL',
            intol: float=0.2, area_op: int=0, ctype: str='STRONG',
            method: str='BW',
            sk_neps: float=0.5, dsk_neps: float=0.75, all_set: str='NO',
            inter: str='DIFF',
            nastran_version: str='nx', ifile: int=0, comment: str='') -> int:
        """
        Creates an ACMODL card

        Parameters
        ----------
        infor : str
            meaning of FSET/SSET {ELEMENTS, PID, SET3}
        fset / sset : int | None
            SET1/SET3 id of the fluid/structural elements on the interface;
            negative = exclude; None/0 = all
        normal : float; default=0.5
            outward normal search distance
        olvpang : float; default=60.0
            NX: fluid/structure face overlap angle (degrees)
        search_unit : str; default='REL'
            REL/ABS units of NORMAL/INTOL
        intol : float; default=0.2
            inward normal search distance
        area_op : int; default=0
            NX: 0=recommended method, 1=RBE3 method
        ctype : str; default='STRONG'
            NX: STRONG (two-way) / WEAK (one-way) coupling
        method : str; default='BW'
            MSC: BW/CP
        sk_neps / dsk_neps : float; default=0.5/0.75
            MSC: fluid skin growth tolerances
        all_set : str; default='NO'
            MSC: YES/NO couple all of SSET
        inter : str; default='DIFF'
            MSC: DIFF/IDENT mesh type
        nastran_version : str; default='nx'
            nx/msc layout to write

        See ``pyNastran.bdf.cards.elements.acoustic.ACMODL``.
        """
        fset = 0 if fset is None else fset
        sset = 0 if sset is None else sset
        self.cards.append((nastran_version, inter, infor, fset, sset, normal,
                           method, sk_neps, dsk_neps, intol, all_set, search_unit,
                           olvpang, area_op, ctype, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """parses the NX or MSC layout with ``pyNastran.bdf`` (see ``_acmodl_layout``)"""
        acmodl = ACMODL_obj.add_card(card, self.model._nastran_format)
        return self.add(
            acmodl.infor, acmodl.fset, acmodl.sset,
            normal=acmodl.normal, olvpang=acmodl.olvpang,
            search_unit=acmodl.search_unit, intol=acmodl.intol,
            area_op=acmodl.area_op, ctype=acmodl.ctype, method=acmodl.method,
            sk_neps=acmodl.sk_neps, dsk_neps=acmodl.dsk_neps,
            all_set=acmodl.all_set, inter=acmodl.inter,
            nastran_version=acmodl.nastran_version, ifile=ifile, comment=comment)

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        nold = len(self.acmodl_id)
        # NX/MSC: only one ACMODL is allowed
        assert nold + ncards == 1, f'only one ACMODL is allowed; n={nold + ncards}'
        (version, inter, infor, fset, sset, normal, method, sk_neps, dsk_neps,
         intol, all_set, search_unit, olvpang, area_op, ctype,
         ifile, comments) = zip(*self.cards)
        acmodl_id = np.arange(nold + 1, nold + ncards + 1, dtype='int32')
        comment = {int(idi): commenti for idi, commenti in zip(acmodl_id, comments)
                   if commenti}
        self._save(acmodl_id, np.array(version, dtype='|U3'),
                   np.array(inter, dtype='|U8'), np.array(infor, dtype='|U8'),
                   np.array(fset, dtype='int32'), np.array(sset, dtype='int32'),
                   np.array(normal, dtype=fdtype), np.array(method, dtype='|U8'),
                   np.array(sk_neps, dtype=fdtype), np.array(dsk_neps, dtype=fdtype),
                   np.array(intol, dtype=fdtype), np.array(all_set, dtype='|U8'),
                   np.array(search_unit, dtype='|U8'), np.array(olvpang, dtype=fdtype),
                   np.array(area_op, dtype='int32'), np.array(ctype, dtype='|U8'),
                   ifile=np.array(ifile, dtype='int32'), comment=comment)
        self.cards = []

    def _save(self, acmodl_id, version, inter, infor, fset, sset, normal,
              method, sk_neps, dsk_neps, intol, all_set, search_unit,
              olvpang, area_op, ctype, ifile=None, comment=None) -> None:
        if ifile is None:
            ifile = np.zeros(len(acmodl_id), dtype='int32')
        if len(self.acmodl_id):
            ifile = np.hstack([self.ifile, ifile])
            acmodl_id = np.hstack([self.acmodl_id, acmodl_id])
            version = np.hstack([self.version, version])
            inter = np.hstack([self.inter, inter])
            infor = np.hstack([self.infor, infor])
            fset = np.hstack([self.fset, fset])
            sset = np.hstack([self.sset, sset])
            normal = np.hstack([self.normal, normal])
            method = np.hstack([self.method, method])
            sk_neps = np.hstack([self.sk_neps, sk_neps])
            dsk_neps = np.hstack([self.dsk_neps, dsk_neps])
            intol = np.hstack([self.intol, intol])
            all_set = np.hstack([self.all_set, all_set])
            search_unit = np.hstack([self.search_unit, search_unit])
            olvpang = np.hstack([self.olvpang, olvpang])
            area_op = np.hstack([self.area_op, area_op])
            ctype = np.hstack([self.ctype, ctype])
        save_ifile_comment(self, ifile, comment)
        self.acmodl_id = acmodl_id
        self.version = version
        self.inter = inter
        self.infor = infor
        self.fset = fset
        self.sset = sset
        self.normal = normal
        self.method = method
        self.sk_neps = sk_neps
        self.dsk_neps = dsk_neps
        self.intol = intol
        self.all_set = all_set
        self.search_unit = search_unit
        self.olvpang = olvpang
        self.area_op = area_op
        self.ctype = ctype
        self.n = len(acmodl_id)

    def __apply_slice__(self, acmodl: ACMODL, i: np.ndarray) -> None:
        acmodl.n = len(i)
        self._slice_comment(acmodl, i)
        acmodl.ifile = self.ifile[i]
        acmodl.acmodl_id = self.acmodl_id[i]
        acmodl.version = self.version[i]
        acmodl.inter = self.inter[i]
        acmodl.infor = self.infor[i]
        acmodl.fset = self.fset[i]
        acmodl.sset = self.sset[i]
        acmodl.normal = self.normal[i]
        acmodl.method = self.method[i]
        acmodl.sk_neps = self.sk_neps[i]
        acmodl.dsk_neps = self.dsk_neps[i]
        acmodl.intol = self.intol[i]
        acmodl.all_set = self.all_set[i]
        acmodl.search_unit = self.search_unit[i]
        acmodl.olvpang = self.olvpang[i]
        acmodl.area_op = self.area_op[i]
        acmodl.ctype = self.ctype[i]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        pass

    def remove_unused(self, used_dict: dict[str, np.ndarray]) -> int:
        """nothing references an ACMODL; it's never removed"""
        return 0

    def equivalence_nodes(self, nid_old_to_new: dict[int, int]) -> None:
        """ACMODL has no nodes"""
        pass

    def convert(self, xyz_scale: float=1.0, **kwargs) -> None:
        """scales NORMAL/INTOL when they're distances (SRCHUNIT=ABS)"""
        iabs = (self.search_unit == 'ABS')
        self.normal[iabs] *= xyz_scale
        self.intol[iabs] *= xyz_scale

    def geom_check(self, missing: dict[str, np.ndarray]):
        pass

    @property
    def max_id(self) -> int:
        return max(np.abs(self.fset).max(), np.abs(self.sset).max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        # the comment is written here; ACMODL has no integer field 1 to key it on
        for i, acmodl_id in enumerate(self.acmodl_id):
            if acmodl_id in self.comment:
                bdf_file.write(_format_comment(self.comment[acmodl_id]))
            fset = int(self.fset[i]) if self.fset[i] != 0 else None
            sset = int(self.sset[i]) if self.sset[i] != 0 else None
            infor = str(self.infor[i])
            if self.version[i] == 'msc':
                list_fields = [
                    'ACMODL', self.inter[i], infor, fset, sset,
                    self.normal[i], self.method[i], self.sk_neps[i], self.dsk_neps[i],
                    self.intol[i], self.all_set[i], self.search_unit[i]]
            else:
                if infor == 'NONE':  # NX: blank (ELEMENTS/PID/SET3 only); 'NONE' is the read default
                    infor = None
                list_fields = [
                    'ACMODL', None, infor, fset, sset, self.normal[i], None,
                    self.olvpang[i], self.search_unit[i],
                    self.intol[i], int(self.area_op[i]), None, None, self.ctype[i]]
            bdf_file.write(print_card_8(list_fields))
        return


class AMLREG(VectorizedBaseCard):
    """
    Automatically Matched Layer (AML) region

    +--------+---------+---------+--------------------------+
    |    1   |    2    |    3    |          4 - 9           |
    +========+=========+=========+==========================+
    | AMLREG |   RID   |   SID   | Name/Descriptor          |
    +--------+---------+---------+--------+--------+--------+
    |        | NLAYERS | RADSURF | INFID1 | INFID2 | INFID3 |
    +--------+---------+---------+--------+--------+--------+

    Notes
    -----
    - SID is a BSURFS id (``contact_id`` in remove_unused).
    - A blank INFID is stored as 0; there are always 3.
    - The 48-character name spans fields 4-9, so the card is always written
      in small field format (like ``pyNastran.bdf``).
    """
    _id_name = 'region_id'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.region_id = np.array([], dtype='int32')
        self.surface_id = np.array([], dtype='int32')
        self.name = np.array([], dtype='|U48')
        self.nlayers = np.array([], dtype='int32')
        self.radsurf = np.array([], dtype='|U8')
        self.infid = np.zeros((0, 3), dtype='int32')

    def add(self, rid: int, sid: int, name: str,
            infid: list[int], nlayers: int=5, radsurf: str='AML',
            ifile: int=0, comment: str='') -> int:
        """
        Creates an AMLREG card

        Parameters
        ----------
        rid : int
            AML region id
        sid : int
            BSURFS surface id
        name : str
            name/descriptor (up to 48 characters)
        infid : list[int]
            up to 3 IPLANE ids; padded with 0
        nlayers : int; default=5
            number of layers of extrusion formed by the solver
        radsurf : str; default='AML'
            AML/PHYB/NONE radiation surface type

        See ``pyNastran.bdf.cards.elements.acoustic.AMLREG``.
        """
        assert len(infid) <= 3, f'AMLREG: at most 3 INFIDs; infid={infid}'
        assert len(name) <= 48, name
        infid = list(infid) + [0] * (3 - len(infid))
        self.cards.append((rid, sid, name, nlayers, radsurf, infid, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """parses the card with ``pyNastran.bdf`` (the name spans fields 4-9)"""
        amlreg = AMLREG_obj.add_card(card)
        return self.add(amlreg.rid, amlreg.sid, amlreg.name, amlreg.infid,
                        nlayers=amlreg.nlayers, radsurf=amlreg.radsurf,
                        ifile=ifile, comment=comment)

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        (rid, sid, name, nlayers, radsurf, infid, ifile, comments) = zip(*self.cards)
        comment = {ridi: commenti for ridi, commenti in zip(rid, comments) if commenti}
        self._save(np.array(rid, dtype='int32'), np.array(sid, dtype='int32'),
                   np.array(name, dtype='|U48'), np.array(nlayers, dtype='int32'),
                   np.array(radsurf, dtype='|U8'), np.array(infid, dtype='int32'),
                   ifile=np.array(ifile, dtype='int32'), comment=comment)
        self.sort()
        self.cards = []

    def _save(self, region_id, surface_id, name, nlayers, radsurf, infid,
              ifile=None, comment=None) -> None:
        if ifile is None:
            ifile = np.zeros(len(region_id), dtype='int32')
        if len(self.region_id):
            ifile = np.hstack([self.ifile, ifile])
            region_id = np.hstack([self.region_id, region_id])
            surface_id = np.hstack([self.surface_id, surface_id])
            name = np.hstack([self.name, name])
            nlayers = np.hstack([self.nlayers, nlayers])
            radsurf = np.hstack([self.radsurf, radsurf])
            infid = np.vstack([self.infid, infid])
        save_ifile_comment(self, ifile, comment)
        self.region_id = region_id
        self.surface_id = surface_id
        self.name = name
        self.nlayers = nlayers
        self.radsurf = radsurf
        self.infid = infid
        self.n = len(region_id)

    def __apply_slice__(self, amlreg: AMLREG, i: np.ndarray) -> None:
        amlreg.n = len(i)
        self._slice_comment(amlreg, i)
        amlreg.ifile = self.ifile[i]
        amlreg.region_id = self.region_id[i]
        amlreg.surface_id = self.surface_id[i]
        amlreg.name = self.name[i]
        amlreg.nlayers = self.nlayers[i]
        amlreg.radsurf = self.radsurf[i]
        amlreg.infid = self.infid[i, :]

    def sort(self) -> None:
        """sorts by region_id; duplicate ids are not allowed"""
        uid, count = np.unique(self.region_id, return_counts=True)
        assert count.max() == 1, f'duplicate AMLREG ids: {uid[count > 1]}'
        super().sort()

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['contact_id'].append(self.surface_id)

    def remove_unused(self, used_dict: dict[str, np.ndarray]) -> int:
        """nothing references an AMLREG; it's never removed"""
        return 0

    def equivalence_nodes(self, nid_old_to_new: dict[int, int]) -> None:
        """AMLREG has no nodes"""
        pass

    def geom_check(self, missing: dict[str, np.ndarray]):
        pass

    @property
    def max_id(self) -> int:
        return max(self.region_id.max(), self.surface_id.max(), self.infid.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        # same format as pyNastran.bdf: the name fills fields 4-9
        for rid, sid, name, nlayers, radsurf, infid in zip(
                self.region_id, self.surface_id, self.name,
                self.nlayers, self.radsurf, self.infid):
            bdf_file.write(
                f'AMLREG  {rid:<8d}{sid:<8d}{name:>s}\n'
                f'        {nlayers:<8d}{radsurf:8s}{infid[0]:8d}{infid[1]:8d}{infid[2]:8d}\n')
        return


class MICPNT(VectorizedBaseCard):
    """
    Microphone point

    +--------+-----+-----+--------------------------+
    |    1   |  2  |  3  |          4 - 9           |
    +========+=====+=====+==========================+
    | MICPNT | EID | NID | Name/Descriptor          |
    +--------+-----+-----+--------------------------+

    Notes
    -----
    The 48-character name spans fields 4-9, so the card is always written
    in small field format (like ``pyNastran.bdf``).
    """
    _id_name = 'element_id'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.element_id = np.array([], dtype='int32')
        self.node_id = np.array([], dtype='int32')
        self.name = np.array([], dtype='|U48')

    def add(self, eid: int, node_id: int, name: str,
            ifile: int=0, comment: str='') -> int:
        """
        Creates a MICPNT (microphone point) card

        Parameters
        ----------
        eid : int
            element id
        node_id : int
            fluid GRID id
        name : str
            name/descriptor (up to 48 characters)
        """
        assert len(name) <= 48, name
        self.cards.append((eid, node_id, name, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """parses the card with ``pyNastran.bdf`` (the name spans fields 4-9)"""
        micpnt = MICPNT_obj.add_card(card)
        return self.add(micpnt.eid, micpnt.nid, micpnt.name,
                        ifile=ifile, comment=comment)

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        (eid, nid, name, ifile, comments) = zip(*self.cards)
        comment = {eidi: commenti for eidi, commenti in zip(eid, comments) if commenti}
        self._save(np.array(eid, dtype='int32'), np.array(nid, dtype='int32'),
                   np.array(name, dtype='|U48'),
                   ifile=np.array(ifile, dtype='int32'), comment=comment)
        self.sort()
        self.cards = []

    def _save(self, element_id, node_id, name,
              ifile=None, comment=None) -> None:
        if ifile is None:
            ifile = np.zeros(len(element_id), dtype='int32')
        if len(self.element_id):
            ifile = np.hstack([self.ifile, ifile])
            element_id = np.hstack([self.element_id, element_id])
            node_id = np.hstack([self.node_id, node_id])
            name = np.hstack([self.name, name])
        save_ifile_comment(self, ifile, comment)
        self.element_id = element_id
        self.node_id = node_id
        self.name = name
        self.n = len(element_id)

    def __apply_slice__(self, micpnt: MICPNT, i: np.ndarray) -> None:
        micpnt.n = len(i)
        self._slice_comment(micpnt, i)
        micpnt.ifile = self.ifile[i]
        micpnt.element_id = self.element_id[i]
        micpnt.node_id = self.node_id[i]
        micpnt.name = self.name[i]

    def sort(self) -> None:
        """sorts by element_id; duplicate ids are not allowed"""
        uid, count = np.unique(self.element_id, return_counts=True)
        assert count.max() == 1, f'duplicate MICPNT ids: {uid[count > 1]}'
        super().sort()

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['node_id'].append(self.node_id)

    def remove_unused(self, used_dict: dict[str, np.ndarray]) -> int:
        """nothing references a MICPNT; it's never removed"""
        return 0

    def equivalence_nodes(self, nid_old_to_new: dict[int, int]) -> None:
        """helper for bdf_equivalence_nodes"""
        nodes = self.node_id
        for i, nid1 in enumerate(nodes):
            nodes[i] = nid_old_to_new.get(nid1, nid1)

    def geom_check(self, missing: dict[str, np.ndarray]):
        nid = self.model.grid.node_id
        geom_check(self, missing, node=(nid, self.node_id))

    @property
    def max_id(self) -> int:
        return max(self.element_id.max(), self.node_id.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        # same format as pyNastran.bdf: the name fills fields 4-9
        for eid, nid, name in zip(self.element_id, self.node_id, self.name):
            bdf_file.write(f'MICPNT  {eid:<8d}{nid:<8d}{name:>s}\n')
        return


class ACADAPT(VectorizedBaseCard):
    """Order Adaptation Rule for Acoustics FEMAO Method."""
    _id_name = 'rule'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.rule = np.array([], dtype='|U8')

    def add(self, rule: str='STANDARD', ifile: int=0, comment: str='') -> int:
        self.cards.append((rule.upper(), ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        rule = string_or_blank(card, 1, 'rule', default='STANDARD').upper()
        assert len(card) <= 2, f'len(ACADAPT card) = {len(card):d}\ncard={card}'
        self.cards.append((rule, ifile, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        ifile = np.zeros(ncards, dtype='int32')
        rule = np.full(ncards, '', dtype='|U8')
        comment = {}
        for icard, (rulei, ifilei, commenti) in enumerate(self.cards):
            ifile[icard] = ifilei
            rule[icard] = rulei
            if commenti:
                comment[icard] = commenti
        self._save(rule, ifile=ifile, comment=comment)
        self.cards = []

    def _save(self, rule: np.ndarray, ifile=None, comment=None) -> None:
        ncards = len(rule)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.rule) != 0:
            ifile = np.hstack([self.ifile, ifile])
            rule = np.hstack([self.rule, rule])
        save_ifile_comment(self, ifile, comment)
        self.rule = rule
        self.n = len(rule)

    def __apply_slice__(self, card: ACADAPT, i: np.ndarray) -> None:
        card.n = len(i)
        card.ifile = self.ifile[i]
        card.rule = self.rule[i]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        pass

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        pass

    @property
    def max_id(self) -> int:
        return 1

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for rule in self.rule:
            bdf_file.write(print_card(['ACADAPT', rule]))
        return


class ACORDER(VectorizedBaseCard):
    """Order for Acoustics FEM Adaptive Order (FEMAO) Method."""
    _id_name = 'order'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.order = np.array([], dtype='|U8')
        self.number = np.array([], dtype='int32')

    def add(self, order: str, number: Optional[int]=None,
            ifile: int=0, comment: str='') -> int:
        order_u = order.upper()
        if number is None:
            number = 2 if order_u == 'MINIMUM' else 10
        self.cards.append((order_u, number, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        order = string(card, 1, 'order').upper()
        default_num = 2 if order == 'MINIMUM' else 10
        number = integer_or_blank(card, 2, 'number', default=default_num)
        assert len(card) <= 3, f'len(ACORDER card) = {len(card):d}\ncard={card}'
        self.cards.append((order, number, ifile, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        ifile = np.zeros(ncards, dtype='int32')
        order = np.full(ncards, '', dtype='|U8')
        number = np.zeros(ncards, dtype='int32')
        comment = {}
        for icard, (orderi, numi, ifilei, commenti) in enumerate(self.cards):
            ifile[icard] = ifilei
            order[icard] = orderi
            number[icard] = numi
            if commenti:
                comment[icard] = commenti
        self._save(order, number, ifile=ifile, comment=comment)
        self.cards = []

    def _save(self, order: np.ndarray, number: np.ndarray,
              ifile=None, comment=None) -> None:
        ncards = len(order)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.order) != 0:
            ifile = np.hstack([self.ifile, ifile])
            order = np.hstack([self.order, order])
            number = np.hstack([self.number, number])
        save_ifile_comment(self, ifile, comment)
        self.order = order
        self.number = number
        self.n = len(order)

    def __apply_slice__(self, card: ACORDER, i: np.ndarray) -> None:
        card.n = len(i)
        card.ifile = self.ifile[i]
        card.order = self.order[i]
        card.number = self.number[i]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        pass

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        pass

    @property
    def max_id(self) -> int:
        return int(self.number.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for order, num in zip(self.order, self.number):
            bdf_file.write(print_card(['ACORDER', order, num]))
        return


class ACDUCT(VectorizedBaseCard):
    """Duct Mode Definition for frequency response analysis."""
    _id_name = 'sid'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.sid = np.array([], dtype='int32')
        self.property_id = np.array([], dtype='int32')
        self.wtype = np.array([], dtype='|U8')
        self.mtype = np.array([], dtype='|U8')
        self.form = np.array([], dtype='|U8')
        self.nmode = np.array([], dtype='int32')
        self.modes = np.zeros((0, 2), dtype='int32')
        self.xy = np.empty((0, 2), dtype=object)

    def add(self, sid: int, pid: int, modes: list[list[int]], xy: list[list[Any]],
            wtype: str='SPECIFIC', mtype: str='PRESS', form: str='REAL',
            ifile: int=0, comment: str='') -> int:
        modes_arr = np.asarray(modes, dtype='int32').reshape(-1, 2)
        assert len(modes_arr) == len(xy)
        self.cards.append((sid, pid, wtype.upper(), mtype.upper(), form.upper(),
                           modes_arr, xy, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        sid = integer(card, 1, 'sid')
        pid = integer(card, 2, 'pid')
        wtype = string_or_blank(card, 3, 'wtype', default='SPECIFIC').upper()
        mtype = string_or_blank(card, 4, 'mtype', default='PRESS').upper()
        form = string_or_blank(card, 5, 'form', default='REAL').upper()
        modes_list: list[list[int]] = []
        xy_list: list[list[Any]] = []
        nfields = len(card)
        row = 9
        while row < nfields:
            mx = integer_or_blank(card, row, f'modx_{row}')
            my = integer_or_blank(card, row + 1, f'mody_{row}')
            if mx is not None or my is not None:
                x = integer_double_or_blank(card, row + 2, f'x_{row}', default=0.0)
                y = integer_double_or_blank(card, row + 3, f'y_{row}', default=0.0)
                modes_list.append([0 if mx is None else mx, 0 if my is None else my])
                xy_list.append([x, y])
            row += 8
        modes_arr = np.array(modes_list, dtype='int32').reshape(-1, 2)
        self.cards.append((sid, pid, wtype, mtype, form, modes_arr, xy_list, ifile, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        sid = np.zeros(ncards, dtype=idtype)
        property_id = np.zeros(ncards, dtype=idtype)
        wtype = np.full(ncards, '', dtype='|U8')
        mtype = np.full(ncards, '', dtype='|U8')
        form = np.full(ncards, '', dtype='|U8')
        nmode = np.zeros(ncards, dtype='int32')
        all_modes: list[np.ndarray] = []
        all_xy: list[list[Any]] = []
        comment = {}
        for icard, (sidi, pidi, wtypei, mtypei, formi, modesi, xyi, ifilei, commenti) in enumerate(self.cards):
            ifile[icard] = ifilei
            sid[icard] = sidi
            property_id[icard] = pidi
            wtype[icard] = wtypei
            mtype[icard] = mtypei
            form[icard] = formi
            nmode[icard] = len(modesi)
            if len(modesi):
                all_modes.append(modesi)
                all_xy.extend(xyi)
            if commenti:
                comment[sidi] = commenti
        modes = np.vstack(all_modes) if all_modes else np.zeros((0, 2), dtype='int32')
        xy = np.empty((len(all_xy), 2), dtype=object)
        for idx, pair in enumerate(all_xy):
            xy[idx, 0] = pair[0]
            xy[idx, 1] = pair[1]
        self._save(sid, property_id, wtype, mtype, form, nmode, modes, xy,
                   ifile=ifile, comment=comment)
        self.cards = []

    def _save(self, sid, property_id, wtype, mtype, form, nmode, modes, xy,
              ifile=None, comment=None) -> None:
        ncards = len(sid)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.sid) != 0:
            ifile = np.hstack([self.ifile, ifile])
            sid = np.hstack([self.sid, sid])
            property_id = np.hstack([self.property_id, property_id])
            wtype = np.hstack([self.wtype, wtype])
            mtype = np.hstack([self.mtype, mtype])
            form = np.hstack([self.form, form])
            nmode = np.hstack([self.nmode, nmode])
            modes = np.vstack([self.modes, modes])
            xy = np.vstack([self.xy, xy])
        save_ifile_comment(self, ifile, comment)
        self.sid = sid
        self.property_id = property_id
        self.wtype = wtype
        self.mtype = mtype
        self.form = form
        self.nmode = nmode
        self.modes = modes
        self.xy = xy
        self.n = len(sid)

    def __apply_slice__(self, card: ACDUCT, i: np.ndarray) -> None:
        self._slice_comment(card, i)
        card.n = len(i)
        card.ifile = self.ifile[i]
        card.sid = self.sid[i]
        card.property_id = self.property_id[i]
        card.wtype = self.wtype[i]
        card.mtype = self.mtype[i]
        card.form = self.form[i]
        imode = self.imode
        card.modes = vslice_by_idim(i, imode, self.modes)
        card.xy = vslice_by_idim(i, imode, self.xy)
        card.nmode = self.nmode[i]

    @property
    def imode(self) -> np.ndarray:
        return make_idim(self.n, self.nmode)

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        pass

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        pass

    @property
    def max_id(self) -> int:
        return max(int(self.sid.max()), int(self.property_id.max()))

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for sid, pid, wtype, mtype, form, (i0, i1) in zip(
                self.sid, self.property_id, self.wtype, self.mtype, self.form, self.imode):
            list_fields: list[Any] = [
                'ACDUCT', sid, pid,
                wtype if wtype != 'SPECIFIC' else None,
                mtype if mtype != 'PRESS' else None,
                form if form != 'REAL' else None,
                None, None, None,
            ]
            for (mx, my), (x, y) in zip(self.modes[i0:i1], self.xy[i0:i1]):
                list_fields.extend([mx, my, x, y, None, None, None, None])
            bdf_file.write(print_card(list_fields))
        return


class ACNDUCT(VectorizedBaseCard):
    """Anechoic End Duct Definition."""
    _id_name = 'sid'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.sid = np.array([], dtype='int32')
        self.property_id = np.array([], dtype='int32')

    def add(self, sid: int, pid: int, ifile: int=0, comment: str='') -> int:
        self.cards.append((sid, pid, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        sid = integer(card, 1, 'sid')
        pid = integer(card, 2, 'pid')
        assert len(card) <= 3, f'len(ACNDUCT card) = {len(card):d}\ncard={card}'
        self.cards.append((sid, pid, ifile, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        sid = np.zeros(ncards, dtype=idtype)
        property_id = np.zeros(ncards, dtype=idtype)
        comment = {}
        for icard, (sidi, pidi, ifilei, commenti) in enumerate(self.cards):
            ifile[icard] = ifilei
            sid[icard] = sidi
            property_id[icard] = pidi
            if commenti:
                comment[sidi] = commenti
        self._save(sid, property_id, ifile=ifile, comment=comment)
        self.cards = []

    def _save(self, sid, property_id, ifile=None, comment=None) -> None:
        ncards = len(sid)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.sid) != 0:
            ifile = np.hstack([self.ifile, ifile])
            sid = np.hstack([self.sid, sid])
            property_id = np.hstack([self.property_id, property_id])
        save_ifile_comment(self, ifile, comment)
        self.sid = sid
        self.property_id = property_id
        self.n = len(sid)

    def __apply_slice__(self, card: ACNDUCT, i: np.ndarray) -> None:
        self._slice_comment(card, i)
        card.n = len(i)
        card.ifile = self.ifile[i]
        card.sid = self.sid[i]
        card.property_id = self.property_id[i]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        pass

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        pass

    @property
    def max_id(self) -> int:
        return max(int(self.sid.max()), int(self.property_id.max()))

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for sid, pid in zip(self.sid, self.property_id):
            bdf_file.write(print_card(['ACNDUCT', sid, pid]))
        return


class PACDUCT(VectorizedBaseCard):
    """Properties of a Duct Section."""
    _id_name = 'property_id'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.property_id = np.array([], dtype='int32')
        self.bid = np.array([], dtype='int32')
        self.offset = np.array([], dtype=fdtype)
        self.gtype = np.array([], dtype='|U8')
        self.dim = np.zeros((0, 2), dtype=fdtype)
        self.did = np.array([], dtype='int32')
        self.coord_id = np.array([], dtype='int32')
        self.loc = np.zeros((0, 3), dtype=fdtype)
        self.vec = np.zeros((0, 3), dtype=fdtype)

    def add(self, pid: int, bid: int, dim1: float, dim2: float=0.0,
            offset: float=0.0, gtype: str='CIRCULAR', did: int=0, coord_id: int=0,
            loc: Optional[list[float]]=None, vec: Optional[list[float]]=None,
            ifile: int=0, comment: str='') -> int:
        loc_v = [0.0, 0.0, 0.0] if loc is None else list(loc)
        vec_v = [0.0, 0.0, 0.0] if vec is None else list(vec)
        self.cards.append((pid, bid, offset, gtype.upper(), [dim1, dim2],
                           did, coord_id, loc_v, vec_v, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        pid = integer(card, 1, 'pid')
        bid = integer(card, 2, 'bid')
        offset = double_or_blank(card, 3, 'offset', default=0.0)
        gtype = string_or_blank(card, 4, 'gtype', default='CIRCULAR').upper()
        dim1 = double_or_blank(card, 5, 'dim1', default=0.0)
        dim2 = double_or_blank(card, 6, 'dim2', default=0.0)
        did = integer_or_blank(card, 7, 'did', default=0)
        cid = integer_or_blank(card, 8, 'cid', default=0)
        loc = [
            double_or_blank(card, 9, 'xloc', default=0.0),
            double_or_blank(card, 10, 'yloc', default=0.0),
            double_or_blank(card, 11, 'zloc', default=0.0),
        ]
        vec = [
            double_or_blank(card, 12, 'xvec', default=0.0),
            double_or_blank(card, 13, 'yvec', default=0.0),
            double_or_blank(card, 14, 'zvec', default=0.0),
        ]
        self.cards.append((pid, bid, offset, gtype, [dim1, dim2], did, cid, loc, vec, ifile, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        property_id = np.zeros(ncards, dtype=idtype)
        bid = np.zeros(ncards, dtype=idtype)
        offset = np.zeros(ncards, dtype=fdtype)
        gtype = np.full(ncards, '', dtype='|U8')
        dim = np.zeros((ncards, 2), dtype=fdtype)
        did = np.zeros(ncards, dtype='int32')
        coord_id = np.zeros(ncards, dtype='int32')
        loc = np.zeros((ncards, 3), dtype=fdtype)
        vec = np.zeros((ncards, 3), dtype=fdtype)
        comment = {}
        for icard, (pidi, bidi, offseti, gtypei, dimi, didi, cidi, loci, veci, ifilei, commenti) in enumerate(self.cards):
            ifile[icard] = ifilei
            property_id[icard] = pidi
            bid[icard] = bidi
            offset[icard] = offseti
            gtype[icard] = gtypei
            dim[icard, :] = dimi
            did[icard] = didi
            coord_id[icard] = cidi
            loc[icard, :] = loci
            vec[icard, :] = veci
            if commenti:
                comment[pidi] = commenti
        self._save(property_id, bid, offset, gtype, dim, did, coord_id, loc, vec,
                   ifile=ifile, comment=comment)
        self.cards = []

    def _save(self, property_id, bid, offset, gtype, dim, did, coord_id, loc, vec,
              ifile=None, comment=None) -> None:
        ncards = len(property_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.property_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            property_id = np.hstack([self.property_id, property_id])
            bid = np.hstack([self.bid, bid])
            offset = np.hstack([self.offset, offset])
            gtype = np.hstack([self.gtype, gtype])
            dim = np.vstack([self.dim, dim])
            did = np.hstack([self.did, did])
            coord_id = np.hstack([self.coord_id, coord_id])
            loc = np.vstack([self.loc, loc])
            vec = np.vstack([self.vec, vec])
        save_ifile_comment(self, ifile, comment)
        self.property_id = property_id
        self.bid = bid
        self.offset = offset
        self.gtype = gtype
        self.dim = dim
        self.did = did
        self.coord_id = coord_id
        self.loc = loc
        self.vec = vec
        self.n = len(property_id)

    def __apply_slice__(self, card: PACDUCT, i: np.ndarray) -> None:
        self._slice_comment(card, i)
        card.n = len(i)
        card.ifile = self.ifile[i]
        card.property_id = self.property_id[i]
        card.bid = self.bid[i]
        card.offset = self.offset[i]
        card.gtype = self.gtype[i]
        card.dim = self.dim[i, :]
        card.did = self.did[i]
        card.coord_id = self.coord_id[i]
        card.loc = self.loc[i, :]
        card.vec = self.vec[i, :]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['coord_id'].append(self.coord_id)

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        geom_check(self,
                   missing,
                   coord=(self.model.coord.coord_id, self.coord_id))

    @property
    def max_id(self) -> int:
        return max(int(self.property_id.max()), int(self.bid.max()),
                   int(self.did.max()), int(self.coord_id.max()))

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for pid, bid, offset, gtype, (d1, d2), did, cid, loc, vec in zip(
                self.property_id, self.bid, self.offset, self.gtype, self.dim,
                self.did, self.coord_id, self.loc, self.vec):
            list_fields: list[Any] = [
                'PACDUCT', pid, bid,
                offset if offset != 0.0 else None,
                gtype, d1, d2 if d2 != 0.0 else None,
                did if did != 0 else None,
                cid if cid != 0 else None,
            ]
            if np.any(loc != 0.0) or np.any(vec != 0.0):
                list_fields.extend(list(loc) + list(vec))
            bdf_file.write(print_card(list_fields))
        return


class ACFAN(VectorizedBaseCard):
    """Fan Noise Definition."""
    _id_name = 'sid'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.sid = np.array([], dtype='int32')
        self.property_id = np.array([], dtype='int32')
        self.lunf = np.array([], dtype='int32')
        self.ldid = np.array([], dtype='int32')
        self.lcid = np.array([], dtype='int32')
        self.window = np.array([], dtype='|U8')
        self.coord_id = np.array([], dtype='int32')
        self.rotation = np.empty(0, dtype=object)

    def add(self, sid: int, pid: int, lunf: int, ldid: int, lcid: int,
            window: str='', coord_id: int=0, rotation: Any=None,
            ifile: int=0, comment: str='') -> int:
        self.cards.append((sid, pid, lunf, ldid, lcid, window.upper(), coord_id, rotation, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        sid = integer(card, 1, 'sid')
        pid = integer(card, 2, 'pid')
        lunf = integer(card, 3, 'lunf')
        ldid = integer(card, 4, 'ldid')
        lcid = integer(card, 5, 'lcid')
        window = string_or_blank(card, 6, 'window', default='').upper()
        cid = integer_or_blank(card, 7, 'cid', default=0)
        rotation = integer_double_string_or_blank(card, 8, 'rotation', default=None)
        assert len(card) <= 9, f'len(ACFAN card) = {len(card):d}\ncard={card}'
        self.cards.append((sid, pid, lunf, ldid, lcid, window, cid, rotation, ifile, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        sid = np.zeros(ncards, dtype=idtype)
        property_id = np.zeros(ncards, dtype=idtype)
        lunf = np.zeros(ncards, dtype='int32')
        ldid = np.zeros(ncards, dtype='int32')
        lcid = np.zeros(ncards, dtype='int32')
        window = np.full(ncards, '', dtype='|U8')
        coord_id = np.zeros(ncards, dtype='int32')
        rotation = np.empty(ncards, dtype=object)
        comment = {}
        for icard, (sidi, pidi, lunfi, ldidi, lcidi, windowi, cidi, roti, ifilei, commenti) in enumerate(self.cards):
            ifile[icard] = ifilei
            sid[icard] = sidi
            property_id[icard] = pidi
            lunf[icard] = lunfi
            ldid[icard] = ldidi
            lcid[icard] = lcidi
            window[icard] = windowi
            coord_id[icard] = cidi
            rotation[icard] = roti
            if commenti:
                comment[sidi] = commenti
        self._save(sid, property_id, lunf, ldid, lcid, window, coord_id, rotation,
                   ifile=ifile, comment=comment)
        self.cards = []

    def _save(self, sid, property_id, lunf, ldid, lcid, window, coord_id, rotation,
              ifile=None, comment=None) -> None:
        ncards = len(sid)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.sid) != 0:
            ifile = np.hstack([self.ifile, ifile])
            sid = np.hstack([self.sid, sid])
            property_id = np.hstack([self.property_id, property_id])
            lunf = np.hstack([self.lunf, lunf])
            ldid = np.hstack([self.ldid, ldid])
            lcid = np.hstack([self.lcid, lcid])
            window = np.hstack([self.window, window])
            coord_id = np.hstack([self.coord_id, coord_id])
            rotation = np.concatenate([self.rotation, rotation])
        save_ifile_comment(self, ifile, comment)
        self.sid = sid
        self.property_id = property_id
        self.lunf = lunf
        self.ldid = ldid
        self.lcid = lcid
        self.window = window
        self.coord_id = coord_id
        self.rotation = rotation
        self.n = len(sid)

    def __apply_slice__(self, card: ACFAN, i: np.ndarray) -> None:
        self._slice_comment(card, i)
        card.n = len(i)
        card.ifile = self.ifile[i]
        card.sid = self.sid[i]
        card.property_id = self.property_id[i]
        card.lunf = self.lunf[i]
        card.ldid = self.ldid[i]
        card.lcid = self.lcid[i]
        card.window = self.window[i]
        card.coord_id = self.coord_id[i]
        card.rotation = self.rotation[i]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['coord_id'].append(self.coord_id)

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        geom_check(self,
                   missing,
                   coord=(self.model.coord.coord_id, self.coord_id))

    @property
    def max_id(self) -> int:
        return max(int(self.sid.max()), int(self.property_id.max()), int(self.coord_id.max()))

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for sid, pid, lunf, ldid, lcid, window, cid, rot in zip(
                self.sid, self.property_id, self.lunf, self.ldid, self.lcid,
                self.window, self.coord_id, self.rotation):
            list_fields = [
                'ACFAN', sid, pid, lunf, ldid, lcid,
                window if window else None,
                cid if cid != 0 else None,
                rot,
            ]
            bdf_file.write(print_card(list_fields))
        return


class PACFAN(VectorizedBaseCard):
    """Properties of Fan Noise."""
    _id_name = 'property_id'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.property_id = np.array([], dtype='int32')
        self.fan_type = np.array([], dtype='|U8')
        self.rpm = np.array([], dtype=self.model.fdtype)
        self.nblades = np.array([], dtype='int32')

    def add(self, pid: int, fan_type: str='TONAL', rpm: float=0.0, nblades: int=1,
            ifile: int=0, comment: str='') -> int:
        self.cards.append((pid, fan_type.upper(), rpm, nblades, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        pid = integer(card, 1, 'pid')
        fan_type = string_or_blank(card, 2, 'type', default='TONAL').upper()
        rpm_val = integer_double_or_blank(card, 3, 'rpm', default=0.0)
        rpm = float(rpm_val)
        nblades = integer_or_blank(card, 4, 'nblades', default=1)
        assert len(card) <= 5, f'len(PACFAN card) = {len(card):d}\ncard={card}'
        self.cards.append((pid, fan_type, rpm, nblades, ifile, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        property_id = np.zeros(ncards, dtype=idtype)
        fan_type = np.full(ncards, '', dtype='|U8')
        rpm = np.zeros(ncards, dtype=self.model.fdtype)
        nblades = np.zeros(ncards, dtype='int32')
        comment = {}
        for icard, (pidi, ftypei, rpmi, nbi, ifilei, commenti) in enumerate(self.cards):
            ifile[icard] = ifilei
            property_id[icard] = pidi
            fan_type[icard] = ftypei
            rpm[icard] = rpmi
            nblades[icard] = nbi
            if commenti:
                comment[pidi] = commenti
        self._save(property_id, fan_type, rpm, nblades, ifile=ifile, comment=comment)
        self.cards = []

    def _save(self, property_id, fan_type, rpm, nblades, ifile=None, comment=None) -> None:
        ncards = len(property_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.property_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            property_id = np.hstack([self.property_id, property_id])
            fan_type = np.hstack([self.fan_type, fan_type])
            rpm = np.hstack([self.rpm, rpm])
            nblades = np.hstack([self.nblades, nblades])
        save_ifile_comment(self, ifile, comment)
        self.property_id = property_id
        self.fan_type = fan_type
        self.rpm = rpm
        self.nblades = nblades
        self.n = len(property_id)

    def __apply_slice__(self, card: PACFAN, i: np.ndarray) -> None:
        self._slice_comment(card, i)
        card.n = len(i)
        card.ifile = self.ifile[i]
        card.property_id = self.property_id[i]
        card.fan_type = self.fan_type[i]
        card.rpm = self.rpm[i]
        card.nblades = self.nblades[i]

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
        for pid, ftype, rpm, nb in zip(self.property_id, self.fan_type, self.rpm, self.nblades):
            bdf_file.write(print_card(['PACFAN', pid, ftype, rpm, nb]))
        return


class ACRADS(VectorizedBaseCard):
    """Acoustic Radiating Surface Load."""
    _id_name = 'sid'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.sid = np.array([], dtype='int32')
        self.rads_type = np.array([], dtype='|U8')
        self.unitno = np.array([], dtype='int32')
        self.ftype = np.array([], dtype='int32')
        self.lcid = np.array([], dtype='int32')
        self.ldidp = np.array([], dtype='int32')
        self.ldidv = np.array([], dtype='int32')
        self.ldidd = np.array([], dtype='int32')
        self.coord_id = np.array([], dtype='int32')

    def add(self, sid: int, rads_type: str | int, unitno: int, ftype: int=0,
            lcid: int=0, ldidp: int=0, ldidv: int=0, ldidd: int=0, coord_id: int=0,
            ifile: int=0, comment: str='') -> int:
        self.cards.append((sid, str(rads_type).upper(), unitno, ftype,
                           lcid, ldidp, ldidv, ldidd, coord_id, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        sid = integer(card, 1, 'id')
        rtype_val = integer_string_or_blank(card, 2, 'type', default='POTEN')
        rads_type = str(rtype_val).upper()
        unitno = integer(card, 3, 'unitno')
        ftype = integer_or_blank(card, 4, 'ftype', default=0)
        lcid = integer_or_blank(card, 5, 'lcid', default=0)
        ldidp = integer_or_blank(card, 6, 'ldidp', default=0)
        ldidv = integer_or_blank(card, 7, 'ldidv', default=0)
        ldidd = integer_or_blank(card, 8, 'ldidd', default=0)
        cid = integer_or_blank(card, 9, 'cid', default=0)
        self.cards.append((sid, rads_type, unitno, ftype, lcid, ldidp, ldidv, ldidd, cid, ifile, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        sid = np.zeros(ncards, dtype=idtype)
        rads_type = np.full(ncards, '', dtype='|U8')
        unitno = np.zeros(ncards, dtype='int32')
        ftype = np.zeros(ncards, dtype='int32')
        lcid = np.zeros(ncards, dtype='int32')
        ldidp = np.zeros(ncards, dtype='int32')
        ldidv = np.zeros(ncards, dtype='int32')
        ldidd = np.zeros(ncards, dtype='int32')
        coord_id = np.zeros(ncards, dtype='int32')
        comment = {}
        for icard, (sidi, rti, uni, fti, lci, lpi, lvi, ldi, cidi, ifilei, commenti) in enumerate(self.cards):
            ifile[icard] = ifilei
            sid[icard] = sidi
            rads_type[icard] = rti
            unitno[icard] = uni
            ftype[icard] = fti
            lcid[icard] = lci
            ldidp[icard] = lpi
            ldidv[icard] = lvi
            ldidd[icard] = ldi
            coord_id[icard] = cidi
            if commenti:
                comment[sidi] = commenti
        self._save(sid, rads_type, unitno, ftype, lcid, ldidp, ldidv, ldidd, coord_id,
                   ifile=ifile, comment=comment)
        self.cards = []

    def _save(self, sid, rads_type, unitno, ftype, lcid, ldidp, ldidv, ldidd, coord_id,
              ifile=None, comment=None) -> None:
        ncards = len(sid)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.sid) != 0:
            ifile = np.hstack([self.ifile, ifile])
            sid = np.hstack([self.sid, sid])
            rads_type = np.hstack([self.rads_type, rads_type])
            unitno = np.hstack([self.unitno, unitno])
            ftype = np.hstack([self.ftype, ftype])
            lcid = np.hstack([self.lcid, lcid])
            ldidp = np.hstack([self.ldidp, ldidp])
            ldidv = np.hstack([self.ldidv, ldidv])
            ldidd = np.hstack([self.ldidd, ldidd])
            coord_id = np.hstack([self.coord_id, coord_id])
        save_ifile_comment(self, ifile, comment)
        self.sid = sid
        self.rads_type = rads_type
        self.unitno = unitno
        self.ftype = ftype
        self.lcid = lcid
        self.ldidp = ldidp
        self.ldidv = ldidv
        self.ldidd = ldidd
        self.coord_id = coord_id
        self.n = len(sid)

    def __apply_slice__(self, card: ACRADS, i: np.ndarray) -> None:
        self._slice_comment(card, i)
        card.n = len(i)
        card.ifile = self.ifile[i]
        card.sid = self.sid[i]
        card.rads_type = self.rads_type[i]
        card.unitno = self.unitno[i]
        card.ftype = self.ftype[i]
        card.lcid = self.lcid[i]
        card.ldidp = self.ldidp[i]
        card.ldidv = self.ldidv[i]
        card.ldidd = self.ldidd[i]
        card.coord_id = self.coord_id[i]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['coord_id'].append(self.coord_id)

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        geom_check(self,
                   missing,
                   coord=(self.model.coord.coord_id, self.coord_id))

    @property
    def max_id(self) -> int:
        return max(int(self.sid.max()), int(self.coord_id.max()))

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for sid, rt, un, ft, lc, lp, lv, ld, cid in zip(
                self.sid, self.rads_type, self.unitno, self.ftype,
                self.lcid, self.ldidp, self.ldidv, self.ldidd, self.coord_id):
            list_fields: list[Any] = [
                'ACRADS', sid, rt, un, ft,
                lc if lc != 0 else None,
                lp if lp != 0 else None,
                lv if lv != 0 else None,
                ld if ld != 0 else None,
            ]
            if cid != 0:
                list_fields.append(cid)
            bdf_file.write(print_card(list_fields))
        return


class ACSPO2(VectorizedBaseCard):
    """Surface Dipole Load."""
    _id_name = 'sid'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.sid = np.array([], dtype='int32')
        self.property_id = np.array([], dtype='int32')
        self.set1_id = np.array([], dtype='int32')
        self.lunf = np.array([], dtype='int32')
        self.ldid = np.array([], dtype='int32')
        self.lcid = np.array([], dtype='int32')

    def add(self, sid: int, pid: int, set1_id: int, lunf: int, ldid: int, lcid: int,
            ifile: int=0, comment: str='') -> int:
        self.cards.append((sid, pid, set1_id, lunf, ldid, lcid, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        sid = integer(card, 1, 'sid')
        pid = integer(card, 2, 'pid')
        set1_id = integer(card, 3, 'set1id')
        lunf = integer(card, 4, 'lunf')
        ldid = integer(card, 5, 'ldid')
        lcid = integer(card, 6, 'lcid')
        assert len(card) <= 7, f'len(ACSPO2 card) = {len(card):d}\ncard={card}'
        self.cards.append((sid, pid, set1_id, lunf, ldid, lcid, ifile, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        sid = np.zeros(ncards, dtype=idtype)
        property_id = np.zeros(ncards, dtype=idtype)
        set1_id = np.zeros(ncards, dtype=idtype)
        lunf = np.zeros(ncards, dtype='int32')
        ldid = np.zeros(ncards, dtype='int32')
        lcid = np.zeros(ncards, dtype='int32')
        comment = {}
        for icard, (sidi, pidi, s1i, lunfi, ldidi, lcidi, ifilei, commenti) in enumerate(self.cards):
            ifile[icard] = ifilei
            sid[icard] = sidi
            property_id[icard] = pidi
            set1_id[icard] = s1i
            lunf[icard] = lunfi
            ldid[icard] = ldidi
            lcid[icard] = lcidi
            if commenti:
                comment[sidi] = commenti
        self._save(sid, property_id, set1_id, lunf, ldid, lcid, ifile=ifile, comment=comment)
        self.cards = []

    def _save(self, sid, property_id, set1_id, lunf, ldid, lcid, ifile=None, comment=None) -> None:
        ncards = len(sid)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.sid) != 0:
            ifile = np.hstack([self.ifile, ifile])
            sid = np.hstack([self.sid, sid])
            property_id = np.hstack([self.property_id, property_id])
            set1_id = np.hstack([self.set1_id, set1_id])
            lunf = np.hstack([self.lunf, lunf])
            ldid = np.hstack([self.ldid, ldid])
            lcid = np.hstack([self.lcid, lcid])
        save_ifile_comment(self, ifile, comment)
        self.sid = sid
        self.property_id = property_id
        self.set1_id = set1_id
        self.lunf = lunf
        self.ldid = ldid
        self.lcid = lcid
        self.n = len(sid)

    def __apply_slice__(self, card: ACSPO2, i: np.ndarray) -> None:
        self._slice_comment(card, i)
        card.n = len(i)
        card.ifile = self.ifile[i]
        card.sid = self.sid[i]
        card.property_id = self.property_id[i]
        card.set1_id = self.set1_id[i]
        card.lunf = self.lunf[i]
        card.ldid = self.ldid[i]
        card.lcid = self.lcid[i]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        pass

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        geom_check(self,
                   missing,
                   property_id=(self.model.pacspo2.property_id, self.property_id),
                   set1=(self.model.set1.set_id, self.set1_id))

    @property
    def max_id(self) -> int:
        return max(int(self.sid.max()), int(self.property_id.max()), int(self.set1_id.max()))

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for sid, pid, s1, lunf, ldid, lcid in zip(
                self.sid, self.property_id, self.set1_id, self.lunf, self.ldid, self.lcid):
            bdf_file.write(print_card(['ACSPO2', sid, pid, s1, lunf, ldid, lcid]))
        return


class PACSPO2(VectorizedBaseCard):
    """Surface Dipole Property."""
    _id_name = 'property_id'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.property_id = np.array([], dtype='int32')
        self.flow_type = np.array([], dtype='|U8')
        self.edge = np.array([], dtype='|U4')

    def add(self, pid: int, flow_type: str='INCOMP', edge: str='NO',
            ifile: int=0, comment: str='') -> int:
        self.cards.append((pid, flow_type.upper(), edge.upper(), ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        pid = integer(card, 1, 'pid')
        flow_type = string_or_blank(card, 3, 'type', default='INCOMP').upper()
        edge = string_or_blank(card, 4, 'edge', default='NO').upper()
        assert len(card) <= 5, f'len(PACSPO2 card) = {len(card):d}\ncard={card}'
        self.cards.append((pid, flow_type, edge, ifile, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        property_id = np.zeros(ncards, dtype=idtype)
        flow_type = np.full(ncards, '', dtype='|U8')
        edge = np.full(ncards, '', dtype='|U4')
        comment = {}
        for icard, (pidi, fti, edgei, ifilei, commenti) in enumerate(self.cards):
            ifile[icard] = ifilei
            property_id[icard] = pidi
            flow_type[icard] = fti
            edge[icard] = edgei
            if commenti:
                comment[pidi] = commenti
        self._save(property_id, flow_type, edge, ifile=ifile, comment=comment)
        self.cards = []

    def _save(self, property_id, flow_type, edge, ifile=None, comment=None) -> None:
        ncards = len(property_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.property_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            property_id = np.hstack([self.property_id, property_id])
            flow_type = np.hstack([self.flow_type, flow_type])
            edge = np.hstack([self.edge, edge])
        save_ifile_comment(self, ifile, comment)
        self.property_id = property_id
        self.flow_type = flow_type
        self.edge = edge
        self.n = len(property_id)

    def __apply_slice__(self, card: PACSPO2, i: np.ndarray) -> None:
        self._slice_comment(card, i)
        card.n = len(i)
        card.ifile = self.ifile[i]
        card.property_id = self.property_id[i]
        card.flow_type = self.flow_type[i]
        card.edge = self.edge[i]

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
        for pid, ft, edge in zip(self.property_id, self.flow_type, self.edge):
            bdf_file.write(print_card(['PACSPO2', pid, None, ft,
                                       edge if edge != 'NO' else None]))
        return


class ACTEMP(VectorizedBaseCard):
    """Spatially Varying Acoustic Fluid Properties (from SCH5 file)."""
    _id_name = 'actemp_id'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.actemp_id = np.array([], dtype='int32')
        self.R = np.array([], dtype=fdtype)
        self.gamma = np.array([], dtype=fdtype)
        self.pressure = np.array([], dtype=fdtype)
        self.unit = np.array([], dtype='int32')
        self.datacode = np.array([], dtype='|U8')
        self.tid1 = np.array([], dtype='int32')
        self.tid2 = np.array([], dtype='int32')

    def add(self, actemp_id: int, R: float, gamma: float, unit: int, datacode: str,
            pressure: float=0.0, tid1: int=0, tid2: int=0,
            ifile: int=0, comment: str='') -> int:
        self.cards.append((actemp_id, R, gamma, pressure,
                           unit, datacode.upper(), tid1, tid2, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        actemp_id = integer(card, 1, 'id')
        R = double(card, 2, 'R')
        gamma = double(card, 3, 'gamma')
        pressure = double_or_blank(card, 4, 'pressure', default=0.0)
        unit = integer(card, 5, 'unit')
        datacode = string(card, 6, 'datacode').upper()
        tid1 = integer_or_blank(card, 7, 'tid1', default=0)
        tid2 = integer_or_blank(card, 8, 'tid2', default=0)
        assert len(card) <= 9, f'len(ACTEMP card) = {len(card):d}\ncard={card}'
        self.cards.append((actemp_id, R, gamma, pressure, unit, datacode, tid1, tid2, ifile, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        actemp_id = np.zeros(ncards, dtype=idtype)
        R = np.zeros(ncards, dtype=fdtype)
        gamma = np.zeros(ncards, dtype=fdtype)
        pressure = np.zeros(ncards, dtype=fdtype)
        unit = np.zeros(ncards, dtype='int32')
        datacode = np.full(ncards, '', dtype='|U8')
        tid1 = np.zeros(ncards, dtype='int32')
        tid2 = np.zeros(ncards, dtype='int32')
        comment = {}
        for icard, (idi, Ri, gi, pi, ui, dci, t1i, t2i, ifilei, commenti) in enumerate(self.cards):
            ifile[icard] = ifilei
            actemp_id[icard] = idi
            R[icard] = Ri
            gamma[icard] = gi
            pressure[icard] = pi
            unit[icard] = ui
            datacode[icard] = dci
            tid1[icard] = t1i
            tid2[icard] = t2i
            if commenti:
                comment[idi] = commenti
        self._save(actemp_id, R, gamma, pressure, unit, datacode, tid1, tid2,
                   ifile=ifile, comment=comment)
        self.cards = []

    def _save(self, actemp_id, R, gamma, pressure, unit, datacode, tid1, tid2,
              ifile=None, comment=None) -> None:
        ncards = len(actemp_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.actemp_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            actemp_id = np.hstack([self.actemp_id, actemp_id])
            R = np.hstack([self.R, R])
            gamma = np.hstack([self.gamma, gamma])
            pressure = np.hstack([self.pressure, pressure])
            unit = np.hstack([self.unit, unit])
            datacode = np.hstack([self.datacode, datacode])
            tid1 = np.hstack([self.tid1, tid1])
            tid2 = np.hstack([self.tid2, tid2])
        save_ifile_comment(self, ifile, comment)
        self.actemp_id = actemp_id
        self.R = R
        self.gamma = gamma
        self.pressure = pressure
        self.unit = unit
        self.datacode = datacode
        self.tid1 = tid1
        self.tid2 = tid2
        self.n = len(actemp_id)

    def __apply_slice__(self, card: ACTEMP, i: np.ndarray) -> None:
        self._slice_comment(card, i)
        card.n = len(i)
        card.ifile = self.ifile[i]
        card.actemp_id = self.actemp_id[i]
        card.R = self.R[i]
        card.gamma = self.gamma[i]
        card.pressure = self.pressure[i]
        card.unit = self.unit[i]
        card.datacode = self.datacode[i]
        card.tid1 = self.tid1[i]
        card.tid2 = self.tid2[i]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        pass

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        pass

    @property
    def max_id(self) -> int:
        return max(int(self.actemp_id.max()), int(self.tid1.max()), int(self.tid2.max()))

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for idi, R, g, p, u, dc, t1, t2 in zip(
                self.actemp_id, self.R, self.gamma, self.pressure,
                self.unit, self.datacode, self.tid1, self.tid2):
            list_fields = [
                'ACTEMP', idi, R, g,
                p if p != 0.0 else None,
                u, dc,
                t1 if t1 != 0 else None,
                t2 if t2 != 0 else None,
            ]
            bdf_file.write(print_card(list_fields))
        return


class ACTRAD(VectorizedBaseCard):
    """Acoustic Transfer Admittance."""
    _id_name = 'sid'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.sid = np.array([], dtype='int32')
        self.property_id = np.array([], dtype='int32')
        self.bids = np.array([], dtype='int32')
        self.bidt = np.array([], dtype='int32')
        self.area = np.array([], dtype=fdtype)
        self.sdist = np.array([], dtype=fdtype)
        self.angle = np.array([], dtype=fdtype)

    def add(self, sid: int, pid: int=0, bids: int=0, bidt: int=0,
            area: float=0.0, sdist: float=0.0, angle: float=0.0,
            ifile: int=0, comment: str='') -> int:
        self.cards.append((sid, pid, bids, bidt, area, sdist, angle, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        sid = integer(card, 1, 'sid')
        pid = integer_or_blank(card, 2, 'pid', default=0)
        bids = integer_or_blank(card, 3, 'bids', default=0)
        bidt = integer_or_blank(card, 4, 'bidt', default=0)
        area = double_or_blank(card, 5, 'area', default=0.0)
        sdist = double_or_blank(card, 6, 'sdist', default=0.0)
        angle = double_or_blank(card, 7, 'angle', default=0.0)
        assert len(card) <= 8, f'len(ACTRAD card) = {len(card):d}\ncard={card}'
        self.cards.append((sid, pid, bids, bidt, area, sdist, angle, ifile, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        sid = np.zeros(ncards, dtype=idtype)
        property_id = np.zeros(ncards, dtype=idtype)
        bids = np.zeros(ncards, dtype=idtype)
        bidt = np.zeros(ncards, dtype=idtype)
        area = np.zeros(ncards, dtype=fdtype)
        sdist = np.zeros(ncards, dtype=fdtype)
        angle = np.zeros(ncards, dtype=fdtype)
        comment = {}
        for icard, (sidi, pidi, bsi, bti, areai, sdi, angi, ifilei, commenti) in enumerate(self.cards):
            ifile[icard] = ifilei
            sid[icard] = sidi
            property_id[icard] = pidi
            bids[icard] = bsi
            bidt[icard] = bti
            area[icard] = areai
            sdist[icard] = sdi
            angle[icard] = angi
            if commenti:
                comment[sidi] = commenti
        self._save(sid, property_id, bids, bidt, area, sdist, angle, ifile=ifile, comment=comment)
        self.cards = []

    def _save(self, sid, property_id, bids, bidt, area, sdist, angle, ifile=None, comment=None) -> None:
        ncards = len(sid)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.sid) != 0:
            ifile = np.hstack([self.ifile, ifile])
            sid = np.hstack([self.sid, sid])
            property_id = np.hstack([self.property_id, property_id])
            bids = np.hstack([self.bids, bids])
            bidt = np.hstack([self.bidt, bidt])
            area = np.hstack([self.area, area])
            sdist = np.hstack([self.sdist, sdist])
            angle = np.hstack([self.angle, angle])
        save_ifile_comment(self, ifile, comment)
        self.sid = sid
        self.property_id = property_id
        self.bids = bids
        self.bidt = bidt
        self.area = area
        self.sdist = sdist
        self.angle = angle
        self.n = len(sid)

    def __apply_slice__(self, card: ACTRAD, i: np.ndarray) -> None:
        self._slice_comment(card, i)
        card.n = len(i)
        card.ifile = self.ifile[i]
        card.sid = self.sid[i]
        card.property_id = self.property_id[i]
        card.bids = self.bids[i]
        card.bidt = self.bidt[i]
        card.area = self.area[i]
        card.sdist = self.sdist[i]
        card.angle = self.angle[i]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        pass

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        geom_check(self,
                   missing,
                   property_id=(self.model.pactrad.property_id, self.property_id))

    @property
    def max_id(self) -> int:
        return max(int(self.sid.max()), int(self.property_id.max()),
                   int(self.bids.max()), int(self.bidt.max()))

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for sid, pid, bs, bt, area, sd, ang in zip(
                self.sid, self.property_id, self.bids, self.bidt,
                self.area, self.sdist, self.angle):
            list_fields = [
                'ACTRAD', sid,
                pid if pid != 0 else None,
                bs if bs != 0 else None,
                bt if bt != 0 else None,
                area if area != 0.0 else None,
                sd if sd != 0.0 else None,
                ang if ang != 0.0 else None,
            ]
            bdf_file.write(print_card(list_fields))
        return


class PACTRAD(VectorizedBaseCard):
    """Property of Acoustic Transfer Admittance."""
    _id_name = 'property_id'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.property_id = np.array([], dtype='int32')
        self.coeffs = np.empty((0, 12), dtype=object)

    def add(self, pid: int, coeffs: list[Any], ifile: int=0, comment: str='') -> int:
        c = list(coeffs) + [0.0] * (12 - len(coeffs))
        self.cards.append((pid, c[:12], ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        pid = integer(card, 1, 'pid')
        c = [integer_double_or_blank(card, i, f'a{i}', default=0.0) for i in range(3, 15)]
        self.cards.append((pid, c, ifile, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        property_id = np.zeros(ncards, dtype=idtype)
        coeffs = np.empty((ncards, 12), dtype=object)
        comment = {}
        for icard, (pidi, ci, ifilei, commenti) in enumerate(self.cards):
            ifile[icard] = ifilei
            property_id[icard] = pidi
            coeffs[icard, :] = ci
            if commenti:
                comment[pidi] = commenti
        self._save(property_id, coeffs, ifile=ifile, comment=comment)
        self.cards = []

    def _save(self, property_id, coeffs, ifile=None, comment=None) -> None:
        ncards = len(property_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.property_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            property_id = np.hstack([self.property_id, property_id])
            coeffs = np.vstack([self.coeffs, coeffs])
        save_ifile_comment(self, ifile, comment)
        self.property_id = property_id
        self.coeffs = coeffs
        self.n = len(property_id)

    def __apply_slice__(self, card: PACTRAD, i: np.ndarray) -> None:
        self._slice_comment(card, i)
        card.n = len(i)
        card.ifile = self.ifile[i]
        card.property_id = self.property_id[i]
        card.coeffs = self.coeffs[i, :]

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
        for pid, c in zip(self.property_id, self.coeffs):
            c_list = list(c)
            has_cont = any(v != 0.0 for v in c_list[6:])
            list_fields: list[Any] = ['PACTRAD', pid, None] + c_list[:6]
            if has_cont:
                list_fields.extend(c_list[6:])
            bdf_file.write(print_card(list_fields))
        return


class ACTRTM(VectorizedBaseCard):
    """Vibro-Acoustic Transfer Admittance."""
    _id_name = 'sid'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.sid = np.array([], dtype='int32')
        self.property_id = np.array([], dtype='int32')
        self.acid = np.array([], dtype='int32')
        self.ssid = np.array([], dtype='int32')

    def add(self, sid: int, pid: int, acid: int, ssid: int,
            ifile: int=0, comment: str='') -> int:
        self.cards.append((sid, pid, acid, ssid, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        sid = integer(card, 1, 'sid')
        pid = integer(card, 2, 'pid')
        acid = integer(card, 3, 'acid')
        ssid = integer(card, 4, 'ssid')
        assert len(card) <= 5, f'len(ACTRTM card) = {len(card):d}\ncard={card}'
        self.cards.append((sid, pid, acid, ssid, ifile, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        sid = np.zeros(ncards, dtype=idtype)
        property_id = np.zeros(ncards, dtype=idtype)
        acid = np.zeros(ncards, dtype=idtype)
        ssid = np.zeros(ncards, dtype=idtype)
        comment = {}
        for icard, (sidi, pidi, acidi, ssidi, ifilei, commenti) in enumerate(self.cards):
            ifile[icard] = ifilei
            sid[icard] = sidi
            property_id[icard] = pidi
            acid[icard] = acidi
            ssid[icard] = ssidi
            if commenti:
                comment[sidi] = commenti
        self._save(sid, property_id, acid, ssid, ifile=ifile, comment=comment)
        self.cards = []

    def _save(self, sid, property_id, acid, ssid, ifile=None, comment=None) -> None:
        ncards = len(sid)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.sid) != 0:
            ifile = np.hstack([self.ifile, ifile])
            sid = np.hstack([self.sid, sid])
            property_id = np.hstack([self.property_id, property_id])
            acid = np.hstack([self.acid, acid])
            ssid = np.hstack([self.ssid, ssid])
        save_ifile_comment(self, ifile, comment)
        self.sid = sid
        self.property_id = property_id
        self.acid = acid
        self.ssid = ssid
        self.n = len(sid)

    def __apply_slice__(self, card: ACTRTM, i: np.ndarray) -> None:
        self._slice_comment(card, i)
        card.n = len(i)
        card.ifile = self.ifile[i]
        card.sid = self.sid[i]
        card.property_id = self.property_id[i]
        card.acid = self.acid[i]
        card.ssid = self.ssid[i]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        pass

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        geom_check(self,
                   missing,
                   property_id=(self.model.pactrtm.property_id, self.property_id))

    @property
    def max_id(self) -> int:
        return max(int(self.sid.max()), int(self.property_id.max()),
                   int(self.acid.max()), int(self.ssid.max()))

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for sid, pid, acid, ssid in zip(self.sid, self.property_id, self.acid, self.ssid):
            bdf_file.write(print_card(['ACTRTM', sid, pid, acid, ssid]))
        return


class PACTRTM(VectorizedBaseCard):
    """Vibro-Acoustic Transfer Admittance Property."""
    _id_name = 'property_id'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.property_id = np.array([], dtype='int32')
        self.form = np.array([], dtype='int32')
        self.coeffs = np.empty((0, 8), dtype=object)

    def add(self, pid: int, coeffs: list[Any], form: int=0,
            ifile: int=0, comment: str='') -> int:
        c = list(coeffs) + [0.0] * (8 - len(coeffs))
        self.cards.append((pid, form, c[:8], ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        pid = integer(card, 1, 'pid')
        form = integer_or_blank(card, 2, 'form', default=0)
        c = [integer_double_or_blank(card, i, f'a{i}', default=0.0) for i in range(3, 11)]
        self.cards.append((pid, form, c, ifile, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        property_id = np.zeros(ncards, dtype=idtype)
        form = np.zeros(ncards, dtype='int32')
        coeffs = np.empty((ncards, 8), dtype=object)
        comment = {}
        for icard, (pidi, formi, ci, ifilei, commenti) in enumerate(self.cards):
            ifile[icard] = ifilei
            property_id[icard] = pidi
            form[icard] = formi
            coeffs[icard, :] = ci
            if commenti:
                comment[pidi] = commenti
        self._save(property_id, form, coeffs, ifile=ifile, comment=comment)
        self.cards = []

    def _save(self, property_id, form, coeffs, ifile=None, comment=None) -> None:
        ncards = len(property_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.property_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            property_id = np.hstack([self.property_id, property_id])
            form = np.hstack([self.form, form])
            coeffs = np.vstack([self.coeffs, coeffs])
        save_ifile_comment(self, ifile, comment)
        self.property_id = property_id
        self.form = form
        self.coeffs = coeffs
        self.n = len(property_id)

    def __apply_slice__(self, card: PACTRTM, i: np.ndarray) -> None:
        self._slice_comment(card, i)
        card.n = len(i)
        card.ifile = self.ifile[i]
        card.property_id = self.property_id[i]
        card.form = self.form[i]
        card.coeffs = self.coeffs[i, :]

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
        for pid, form, c in zip(self.property_id, self.form, self.coeffs):
            c_list = list(c)
            has_cont = any(v != 0.0 for v in c_list[6:])
            list_fields: list[Any] = [
                'PACTRTM', pid, form if form != 0 else None,
            ] + c_list[:6]
            if has_cont:
                list_fields.extend(c_list[6:])
            bdf_file.write(print_card(list_fields))
        return


class ACUPOLE(VectorizedBaseCard):
    """Unit Acoustic Monopole Source."""
    _id_name = 'sid'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.sid = np.array([], dtype='int32')
        self.source_type = np.array([], dtype='|U8')
        self.node_id = np.array([], dtype='int32')

    def add(self, sid: int, node_id: int, source_type: str='AMP',
            ifile: int=0, comment: str='') -> int:
        self.cards.append((sid, source_type.upper(), node_id, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        sid = integer(card, 1, 'sid')
        source_type = string_or_blank(card, 2, 'type', default='AMP').upper()
        node_id = integer(card, 3, 'gid')
        assert len(card) <= 4, f'len(ACUPOLE card) = {len(card):d}\ncard={card}'
        self.cards.append((sid, source_type, node_id, ifile, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        sid = np.zeros(ncards, dtype=idtype)
        source_type = np.full(ncards, '', dtype='|U8')
        node_id = np.zeros(ncards, dtype=idtype)
        comment = {}
        for icard, (sidi, sti, nidi, ifilei, commenti) in enumerate(self.cards):
            ifile[icard] = ifilei
            sid[icard] = sidi
            source_type[icard] = sti
            node_id[icard] = nidi
            if commenti:
                comment[sidi] = commenti
        self._save(sid, source_type, node_id, ifile=ifile, comment=comment)
        self.cards = []

    def _save(self, sid, source_type, node_id, ifile=None, comment=None) -> None:
        ncards = len(sid)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.sid) != 0:
            ifile = np.hstack([self.ifile, ifile])
            sid = np.hstack([self.sid, sid])
            source_type = np.hstack([self.source_type, source_type])
            node_id = np.hstack([self.node_id, node_id])
        save_ifile_comment(self, ifile, comment)
        self.sid = sid
        self.source_type = source_type
        self.node_id = node_id
        self.n = len(sid)

    def __apply_slice__(self, card: ACUPOLE, i: np.ndarray) -> None:
        self._slice_comment(card, i)
        card.n = len(i)
        card.ifile = self.ifile[i]
        card.sid = self.sid[i]
        card.source_type = self.source_type[i]
        card.node_id = self.node_id[i]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['node_id'].append(self.node_id)

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        nid = stack_node_ids(self.model)
        geom_check(self,
                   missing,
                   node=(nid, self.node_id))

    @property
    def max_id(self) -> int:
        return max(int(self.sid.max()), int(self.node_id.max()))

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for sid, st, nid in zip(self.sid, self.source_type, self.node_id):
            bdf_file.write(print_card(['ACUPOLE', sid, st, nid]))
        return


class ACVPO4(VectorizedBaseCard):
    """Volume Quadrupole Load (from CGNS file)."""
    _id_name = 'sid'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.sid = np.array([], dtype='int32')
        self.property_id = np.array([], dtype='int32')
        self.set1_id = np.array([], dtype='int32')
        self.samp = np.array([], dtype='|U4')
        self.smin = np.array([], dtype='int32')
        self.smax = np.array([], dtype='int32')
        self.trunc = np.array([], dtype=self.model.fdtype)

    def add(self, sid: int, pid: int, set1_id: int, samp: str='NO',
            smin: int=1, smax: int=1000, trunc: float=0.0,
            ifile: int=0, comment: str='') -> int:
        self.cards.append((sid, pid, set1_id, samp.upper(), smin, smax, trunc, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        sid = integer(card, 1, 'sid')
        pid = integer(card, 2, 'pid')
        set1_id = integer(card, 3, 'set1id')
        samp = string_or_blank(card, 4, 'samp', default='NO').upper()
        smin = integer_or_blank(card, 5, 'smin', default=1)
        smax = integer_or_blank(card, 6, 'smax', default=1000)
        trunc = double_or_blank(card, 7, 'trunc', default=0.0)
        assert len(card) <= 8, f'len(ACVPO4 card) = {len(card):d}\ncard={card}'
        self.cards.append((sid, pid, set1_id, samp, smin, smax, trunc, ifile, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        sid = np.zeros(ncards, dtype=idtype)
        property_id = np.zeros(ncards, dtype=idtype)
        set1_id = np.zeros(ncards, dtype=idtype)
        samp = np.full(ncards, '', dtype='|U4')
        smin = np.zeros(ncards, dtype='int32')
        smax = np.zeros(ncards, dtype='int32')
        trunc = np.zeros(ncards, dtype=self.model.fdtype)
        comment = {}
        for icard, (sidi, pidi, s1i, sampi, smini, smaxi, trunci, ifilei, commenti) in enumerate(self.cards):
            ifile[icard] = ifilei
            sid[icard] = sidi
            property_id[icard] = pidi
            set1_id[icard] = s1i
            samp[icard] = sampi
            smin[icard] = smini
            smax[icard] = smaxi
            trunc[icard] = trunci
            if commenti:
                comment[sidi] = commenti
        self._save(sid, property_id, set1_id, samp, smin, smax, trunc, ifile=ifile, comment=comment)
        self.cards = []

    def _save(self, sid, property_id, set1_id, samp, smin, smax, trunc, ifile=None, comment=None) -> None:
        ncards = len(sid)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.sid) != 0:
            ifile = np.hstack([self.ifile, ifile])
            sid = np.hstack([self.sid, sid])
            property_id = np.hstack([self.property_id, property_id])
            set1_id = np.hstack([self.set1_id, set1_id])
            samp = np.hstack([self.samp, samp])
            smin = np.hstack([self.smin, smin])
            smax = np.hstack([self.smax, smax])
            trunc = np.hstack([self.trunc, trunc])
        save_ifile_comment(self, ifile, comment)
        self.sid = sid
        self.property_id = property_id
        self.set1_id = set1_id
        self.samp = samp
        self.smin = smin
        self.smax = smax
        self.trunc = trunc
        self.n = len(sid)

    def __apply_slice__(self, card: ACVPO4, i: np.ndarray) -> None:
        self._slice_comment(card, i)
        card.n = len(i)
        card.ifile = self.ifile[i]
        card.sid = self.sid[i]
        card.property_id = self.property_id[i]
        card.set1_id = self.set1_id[i]
        card.samp = self.samp[i]
        card.smin = self.smin[i]
        card.smax = self.smax[i]
        card.trunc = self.trunc[i]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        pass

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        geom_check(self,
                   missing,
                   property_id=(self.model.pacvpo4.property_id, self.property_id),
                   set1=(self.model.set1.set_id, self.set1_id))

    @property
    def max_id(self) -> int:
        return max(int(self.sid.max()), int(self.property_id.max()), int(self.set1_id.max()))

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for sid, pid, s1, samp, smin, smax, trunc in zip(
                self.sid, self.property_id, self.set1_id, self.samp,
                self.smin, self.smax, self.trunc):
            list_fields = [
                'ACVPO4', sid, pid, s1, samp,
                smin, smax, trunc if trunc != 0.0 else None,
            ]
            bdf_file.write(print_card(list_fields))
        return


class PACVPO4(VectorizedBaseCard):
    """Volume Quadrupole Properties."""
    _id_name = 'property_id'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.property_id = np.array([], dtype='int32')
        self.lunf = np.array([], dtype='int32')
        self.sep = np.array([], dtype='int32')
        self.length = np.array([], dtype='|U8')
        self.time = np.array([], dtype='|U8')
        self.window = np.array([], dtype='|U8')
        self.did = np.array([], dtype='int32')

    def add(self, pid: int, lunf: int, sep: int, length: str='M', time: str='S',
            window: str='HANNING', did: int=0, ifile: int=0, comment: str='') -> int:
        self.cards.append((pid, lunf, sep, length.upper(), time.upper(), window.upper(), did, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        pid = integer(card, 1, 'pid')
        lunf = integer(card, 2, 'lunf')
        sep = integer(card, 3, 'sep')
        length = string_or_blank(card, 4, 'length', default='M').upper()
        time = string_or_blank(card, 5, 'time', default='S').upper()
        window = string_or_blank(card, 6, 'window', default='HANNING').upper()
        did = integer_or_blank(card, 7, 'did', default=0)
        assert len(card) <= 8, f'len(PACVPO4 card) = {len(card):d}\ncard={card}'
        self.cards.append((pid, lunf, sep, length, time, window, did, ifile, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        property_id = np.zeros(ncards, dtype=idtype)
        lunf = np.zeros(ncards, dtype='int32')
        sep = np.zeros(ncards, dtype='int32')
        length = np.full(ncards, '', dtype='|U8')
        time = np.full(ncards, '', dtype='|U8')
        window = np.full(ncards, '', dtype='|U8')
        did = np.zeros(ncards, dtype='int32')
        comment = {}
        for icard, (pidi, lunfi, sepi, leni, timei, wini, didi, ifilei, commenti) in enumerate(self.cards):
            ifile[icard] = ifilei
            property_id[icard] = pidi
            lunf[icard] = lunfi
            sep[icard] = sepi
            length[icard] = leni
            time[icard] = timei
            window[icard] = wini
            did[icard] = didi
            if commenti:
                comment[pidi] = commenti
        self._save(property_id, lunf, sep, length, time, window, did, ifile=ifile, comment=comment)
        self.cards = []

    def _save(self, property_id, lunf, sep, length, time, window, did, ifile=None, comment=None) -> None:
        ncards = len(property_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.property_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            property_id = np.hstack([self.property_id, property_id])
            lunf = np.hstack([self.lunf, lunf])
            sep = np.hstack([self.sep, sep])
            length = np.hstack([self.length, length])
            time = np.hstack([self.time, time])
            window = np.hstack([self.window, window])
            did = np.hstack([self.did, did])
        save_ifile_comment(self, ifile, comment)
        self.property_id = property_id
        self.lunf = lunf
        self.sep = sep
        self.length = length
        self.time = time
        self.window = window
        self.did = did
        self.n = len(property_id)

    def __apply_slice__(self, card: PACVPO4, i: np.ndarray) -> None:
        self._slice_comment(card, i)
        card.n = len(i)
        card.ifile = self.ifile[i]
        card.property_id = self.property_id[i]
        card.lunf = self.lunf[i]
        card.sep = self.sep[i]
        card.length = self.length[i]
        card.time = self.time[i]
        card.window = self.window[i]
        card.did = self.did[i]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        pass

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        pass

    @property
    def max_id(self) -> int:
        return max(int(self.property_id.max()), int(self.did.max()))

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for pid, lunf, sep, length, time, win, did in zip(
                self.property_id, self.lunf, self.sep, self.length,
                self.time, self.window, self.did):
            list_fields = [
                'PACVPO4', pid, lunf, sep,
                length, time, win,
                did if did != 0 else None,
            ]
            bdf_file.write(print_card(list_fields))
        return


class ACVSTT(VectorizedBaseCard):
    """Visco-Thermal Treatment for acoustics and vibro-acoustics."""
    _id_name = 'sid'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.sid = np.array([], dtype='int32')
        self.material_id = np.array([], dtype='int32')
        self.method = np.array([], dtype='|U4')
        self.set_id = np.array([], dtype='int32')
        self.section = np.array([], dtype='|U8')
        self.dim = np.zeros((0, 2), dtype=fdtype)
        self.maxfreq = np.array([], dtype=fdtype)

    def add(self, sid: int, mid: int, set_id: int, method: str='LRF',
            section: str='SLIT', dim1: float=0.0, dim2: float=0.0, maxfreq: float=0.0,
            ifile: int=0, comment: str='') -> int:
        self.cards.append((sid, mid, method.upper(), set_id, section.upper(),
                           [dim1, dim2], maxfreq, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        sid = integer(card, 1, 'sid')
        mid = integer(card, 2, 'mid')
        method = string_or_blank(card, 3, 'method', default='LRF').upper()
        set_id = integer(card, 4, 'setid')
        section = string_or_blank(card, 5, 'section', default='SLIT').upper()
        dim1 = double_or_blank(card, 6, 'dim1', default=0.0)
        dim2 = double_or_blank(card, 7, 'dim2', default=0.0)
        maxfreq = double_or_blank(card, 8, 'maxfreq', default=0.0)
        assert len(card) <= 9, f'len(ACVSTT card) = {len(card):d}\ncard={card}'
        self.cards.append((sid, mid, method, set_id, section, [dim1, dim2], maxfreq, ifile, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        sid = np.zeros(ncards, dtype=idtype)
        material_id = np.zeros(ncards, dtype=idtype)
        method = np.full(ncards, '', dtype='|U4')
        set_id = np.zeros(ncards, dtype=idtype)
        section = np.full(ncards, '', dtype='|U8')
        dim = np.zeros((ncards, 2), dtype=fdtype)
        maxfreq = np.zeros(ncards, dtype=fdtype)
        comment = {}
        for icard, (sidi, midi, methi, seti, seci, dimi, mfi, ifilei, commenti) in enumerate(self.cards):
            ifile[icard] = ifilei
            sid[icard] = sidi
            material_id[icard] = midi
            method[icard] = methi
            set_id[icard] = seti
            section[icard] = seci
            dim[icard, :] = dimi
            maxfreq[icard] = mfi
            if commenti:
                comment[sidi] = commenti
        self._save(sid, material_id, method, set_id, section, dim, maxfreq, ifile=ifile, comment=comment)
        self.cards = []

    def _save(self, sid, material_id, method, set_id, section, dim, maxfreq, ifile=None, comment=None) -> None:
        ncards = len(sid)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.sid) != 0:
            ifile = np.hstack([self.ifile, ifile])
            sid = np.hstack([self.sid, sid])
            material_id = np.hstack([self.material_id, material_id])
            method = np.hstack([self.method, method])
            set_id = np.hstack([self.set_id, set_id])
            section = np.hstack([self.section, section])
            dim = np.vstack([self.dim, dim])
            maxfreq = np.hstack([self.maxfreq, maxfreq])
        save_ifile_comment(self, ifile, comment)
        self.sid = sid
        self.material_id = material_id
        self.method = method
        self.set_id = set_id
        self.section = section
        self.dim = dim
        self.maxfreq = maxfreq
        self.n = len(sid)

    def __apply_slice__(self, card: ACVSTT, i: np.ndarray) -> None:
        self._slice_comment(card, i)
        card.n = len(i)
        card.ifile = self.ifile[i]
        card.sid = self.sid[i]
        card.material_id = self.material_id[i]
        card.method = self.method[i]
        card.set_id = self.set_id[i]
        card.section = self.section[i]
        card.dim = self.dim[i, :]
        card.maxfreq = self.maxfreq[i]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['material_id'].append(self.material_id)

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        mids = stack_ids(self.model.material_cards, 'material_id')
        geom_check(self,
                   missing,
                   material_id=(mids, self.material_id),
                   set1=(self.model.set1.set_id, self.set_id))

    @property
    def max_id(self) -> int:
        return max(int(self.sid.max()), int(self.material_id.max()), int(self.set_id.max()))

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for sid, mid, meth, seti, sec, (d1, d2), mf in zip(
                self.sid, self.material_id, self.method, self.set_id,
                self.section, self.dim, self.maxfreq):
            list_fields = [
                'ACVSTT', sid, mid, meth, seti, sec,
                d1 if d1 != 0.0 else None,
                d2 if d2 != 0.0 else None,
                mf if mf != 0.0 else None,
            ]
            bdf_file.write(print_card(list_fields))
        return


class ATVBULK(VectorizedBaseCard):
    """Selects ATV results for an ATV system run."""
    _id_name = 'unitno'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.unitno = np.array([], dtype='int32')
        self.eoffset = np.array([], dtype='int32')
        self.goffset = np.array([], dtype='int32')
        self.poffset = np.array([], dtype='int32')

    def add(self, unitno: int, eoffset: int=0, goffset: int=0, poffset: int=0,
            ifile: int=0, comment: str='') -> int:
        self.cards.append((unitno, eoffset, goffset, poffset, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        unitno = integer(card, 2, 'unitno')
        eoffset = integer_or_blank(card, 3, 'eoffset', default=0)
        goffset = integer_or_blank(card, 4, 'goffset', default=0)
        poffset = integer_or_blank(card, 5, 'poffset', default=0)
        assert len(card) <= 6, f'len(ATVBULK card) = {len(card):d}\ncard={card}'
        self.cards.append((unitno, eoffset, goffset, poffset, ifile, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        ifile = np.zeros(ncards, dtype='int32')
        unitno = np.zeros(ncards, dtype='int32')
        eoffset = np.zeros(ncards, dtype='int32')
        goffset = np.zeros(ncards, dtype='int32')
        poffset = np.zeros(ncards, dtype='int32')
        comment = {}
        for icard, (uni, eoi, goi, poi, ifilei, commenti) in enumerate(self.cards):
            ifile[icard] = ifilei
            unitno[icard] = uni
            eoffset[icard] = eoi
            goffset[icard] = goi
            poffset[icard] = poi
            if commenti:
                comment[uni] = commenti
        self._save(unitno, eoffset, goffset, poffset, ifile=ifile, comment=comment)
        self.cards = []

    def _save(self, unitno, eoffset, goffset, poffset, ifile=None, comment=None) -> None:
        ncards = len(unitno)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.unitno) != 0:
            ifile = np.hstack([self.ifile, ifile])
            unitno = np.hstack([self.unitno, unitno])
            eoffset = np.hstack([self.eoffset, eoffset])
            goffset = np.hstack([self.goffset, goffset])
            poffset = np.hstack([self.poffset, poffset])
        save_ifile_comment(self, ifile, comment)
        self.unitno = unitno
        self.eoffset = eoffset
        self.goffset = goffset
        self.poffset = poffset
        self.n = len(unitno)

    def __apply_slice__(self, card: ATVBULK, i: np.ndarray) -> None:
        self._slice_comment(card, i)
        card.n = len(i)
        card.ifile = self.ifile[i]
        card.unitno = self.unitno[i]
        card.eoffset = self.eoffset[i]
        card.goffset = self.goffset[i]
        card.poffset = self.poffset[i]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        pass

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        pass

    @property
    def max_id(self) -> int:
        return max(int(self.unitno.max()), int(self.eoffset.max()),
                   int(self.goffset.max()), int(self.poffset.max()))

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for un, eo, go, po in zip(self.unitno, self.eoffset, self.goffset, self.poffset):
            list_fields = [
                'ATVBULK', None, un,
                eo if eo != 0 else None,
                go if go != 0 else None,
                po if po != 0 else None,
            ]
            bdf_file.write(print_card(list_fields))
        return


class ATVFS(VectorizedBaseCard):
    """Coupling interface definition for an ATV."""
    _id_name = 'sid'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.sid = np.array([], dtype='int32')
        self.n_ids = np.array([], dtype='int32')
        self.ids = np.array([], dtype='int32')

    def add(self, sid: int, ids: list[int], ifile: int=0, comment: str='') -> int:
        self.cards.append((sid, list(ids), ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        sid = integer(card, 1, 'sid')
        ids: list[int] = []
        for i in range(3, len(card)):
            val = integer_or_blank(card, i, f'id{i}')
            if val is not None:
                ids.append(val)
        self.cards.append((sid, ids, ifile, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        sid = np.zeros(ncards, dtype=idtype)
        n_ids = np.zeros(ncards, dtype='int32')
        all_ids: list[int] = []
        comment = {}
        for icard, (sidi, idsi, ifilei, commenti) in enumerate(self.cards):
            ifile[icard] = ifilei
            sid[icard] = sidi
            n_ids[icard] = len(idsi)
            all_ids.extend(idsi)
            if commenti:
                comment[sidi] = commenti
        self._save(sid, n_ids, np.array(all_ids, dtype=idtype), ifile=ifile, comment=comment)
        self.cards = []

    def _save(self, sid, n_ids, ids, ifile=None, comment=None) -> None:
        ncards = len(sid)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.sid) != 0:
            ifile = np.hstack([self.ifile, ifile])
            sid = np.hstack([self.sid, sid])
            n_ids = np.hstack([self.n_ids, n_ids])
            ids = np.hstack([self.ids, ids])
        save_ifile_comment(self, ifile, comment)
        self.sid = sid
        self.n_ids = n_ids
        self.ids = ids
        self.n = len(sid)

    def __apply_slice__(self, card: ATVFS, i: np.ndarray) -> None:
        self._slice_comment(card, i)
        card.n = len(i)
        card.ifile = self.ifile[i]
        card.sid = self.sid[i]
        i_id = self.i_id
        card.ids = hslice_by_idim(i, i_id, self.ids)
        card.n_ids = self.n_ids[i]

    @property
    def i_id(self) -> np.ndarray:
        return make_idim(self.n, self.n_ids)

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        pass

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        pass

    @property
    def max_id(self) -> int:
        max_i = int(self.ids.max()) if len(self.ids) else 0
        return max(int(self.sid.max()), max_i)

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for sid, (i0, i1) in zip(self.sid, self.i_id):
            list_fields: list[Any] = ['ATVFS', sid, None] + self.ids[i0:i1].tolist()
            bdf_file.write(print_card(list_fields))
        return


class VATVBK(VectorizedBaseCard):
    """VATV response analysis specification."""
    _id_name = 'unitno'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.unitno = np.array([], dtype='int32')

    def add(self, unitno: int, ifile: int=0, comment: str='') -> int:
        self.cards.append((unitno, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        unitno = integer(card, 2, 'unitno')
        assert len(card) <= 3, f'len(VATVBK card) = {len(card):d}\ncard={card}'
        self.cards.append((unitno, ifile, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        ifile = np.zeros(ncards, dtype='int32')
        unitno = np.zeros(ncards, dtype='int32')
        comment = {}
        for icard, (uni, ifilei, commenti) in enumerate(self.cards):
            ifile[icard] = ifilei
            unitno[icard] = uni
            if commenti:
                comment[uni] = commenti
        self._save(unitno, ifile=ifile, comment=comment)
        self.cards = []

    def _save(self, unitno, ifile=None, comment=None) -> None:
        ncards = len(unitno)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.unitno) != 0:
            ifile = np.hstack([self.ifile, ifile])
            unitno = np.hstack([self.unitno, unitno])
        save_ifile_comment(self, ifile, comment)
        self.unitno = unitno
        self.n = len(unitno)

    def __apply_slice__(self, card: VATVBK, i: np.ndarray) -> None:
        self._slice_comment(card, i)
        card.n = len(i)
        card.ifile = self.ifile[i]
        card.unitno = self.unitno[i]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        pass

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        pass

    @property
    def max_id(self) -> int:
        return int(self.unitno.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for un in self.unitno:
            bdf_file.write(print_card(['VATVBK', None, un]))
        return


class VATVFS(VectorizedBaseCard):
    """Structural surface definition for VATV calculation."""
    _id_name = 'sid'

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.sid = np.array([], dtype='int32')
        self.sid1 = np.array([], dtype='int32')
        self.sid2 = np.array([], dtype='int32')

    def add(self, sid: int, sid1: int=0, sid2: int=0,
            ifile: int=0, comment: str='') -> int:
        self.cards.append((sid, sid1, sid2, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        sid = integer(card, 1, 'id')
        sid1 = integer_or_blank(card, 3, 'sid1', default=0)
        sid2 = integer_or_blank(card, 4, 'sid2', default=0)
        assert len(card) <= 5, f'len(VATVFS card) = {len(card):d}\ncard={card}'
        self.cards.append((sid, sid1, sid2, ifile, comment))
        self.n += 1
        return self.n - 1

    @VectorizedBaseCard.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        sid = np.zeros(ncards, dtype=idtype)
        sid1 = np.zeros(ncards, dtype=idtype)
        sid2 = np.zeros(ncards, dtype=idtype)
        comment = {}
        for icard, (sidi, s1i, s2i, ifilei, commenti) in enumerate(self.cards):
            ifile[icard] = ifilei
            sid[icard] = sidi
            sid1[icard] = s1i
            sid2[icard] = s2i
            if commenti:
                comment[sidi] = commenti
        self._save(sid, sid1, sid2, ifile=ifile, comment=comment)
        self.cards = []

    def _save(self, sid, sid1, sid2, ifile=None, comment=None) -> None:
        ncards = len(sid)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.sid) != 0:
            ifile = np.hstack([self.ifile, ifile])
            sid = np.hstack([self.sid, sid])
            sid1 = np.hstack([self.sid1, sid1])
            sid2 = np.hstack([self.sid2, sid2])
        save_ifile_comment(self, ifile, comment)
        self.sid = sid
        self.sid1 = sid1
        self.sid2 = sid2
        self.n = len(sid)

    def __apply_slice__(self, card: VATVFS, i: np.ndarray) -> None:
        self._slice_comment(card, i)
        card.n = len(i)
        card.ifile = self.ifile[i]
        card.sid = self.sid[i]
        card.sid1 = self.sid1[i]
        card.sid2 = self.sid2[i]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        pass

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        pass

    @property
    def max_id(self) -> int:
        return max(int(self.sid.max()), int(self.sid1.max()), int(self.sid2.max()))

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for sid, s1, s2 in zip(self.sid, self.sid1, self.sid2):
            list_fields = [
                'VATVFS', sid, None,
                s1 if s1 != 0 else None,
                s2 if s2 != 0 else None,
            ]
            bdf_file.write(print_card(list_fields))
        return
