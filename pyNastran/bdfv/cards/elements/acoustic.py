from __future__ import annotations
from typing import Any, TYPE_CHECKING # Optional,
import numpy as np
#from pyNastran.bdf.cards.elements.bars import set_blank_if_default
#from pyNastran.bdf.cards.elements.solid import volume4
#from pyNastran.bdf.field_writer_8 import set_blank_if_default
from pyNastran.bdf.bdf_interface.assign_type_force import force_double_or_blank
from pyNastran.bdf.cards.base_card import _format_comment
from pyNastran.bdf.cards.elements.acoustic import (
    ACMODL as ACMODL_obj, AMLREG as AMLREG_obj, MICPNT as MICPNT_obj)
from pyNastran.bdf.bdf_interface.assign_type import (
    integer, double, integer_or_blank, double_or_blank,
    integer_string_or_blank, string_or_blank, integer_double_or_blank)

from pyNastran.bdfv.utils import hstack_msg, print_card_8
from pyNastran.bdfv.bdf_interface.geom_check import geom_check, find_missing
from pyNastran.bdfv.cards.base_card import (
    VectorizedBaseCard, Element, Property, make_idim, hslice_by_idim,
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
        mass = np.zeros(len(self.element_id), dtype='float64')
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
        mass = np.zeros(len(self.element_id), dtype='float64')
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
        self.property_id = np.array([], dtype='int32')
        self.mass_backing = np.array([], dtype='float64')
        self.mass_septum = np.array([], dtype='float64')

        self.freq_resonant = np.array([], dtype='float64')
        self.k_resonant = np.array([], dtype='float64')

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
        ncards = len(self.cards)

        property_id = np.zeros(ncards, dtype='int32')
        mass_backing = np.zeros(ncards, dtype='float64')
        mass_septum = np.zeros(ncards, dtype='float64')
        freq_resonant = np.zeros(ncards, dtype='float64')
        k_resonant = np.zeros(ncards, dtype='float64')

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
        self.property_id = np.array([], dtype='int32')
        self.synth = np.array([], dtype='bool')
        self.table_resistance = np.array([], dtype='int32')
        self.table_reactance = np.array([], dtype='int32')
        self.table_weight = np.array([], dtype='int32')
        self.cutoff_freq = np.array([], dtype='float64')
        self.b = np.array([], dtype='float64')
        self.k = np.array([], dtype='float64')
        self.m = np.array([], dtype='float64')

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
        values = np.zeros((ncards, 4), dtype='float64')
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
        """PACABS has no material; it only references TABLEDi ids"""
        pass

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
        return np.zeros(len(self.property_id), dtype='float64')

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
        self.property_id = np.array([], dtype='int32')
        self.ptype = np.array([], dtype='|U3')
        self.form = np.array([], dtype='|U5')
        self.zr = np.array([], dtype='float64')
        self.zi = np.array([], dtype='float64')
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
        ncards = len(self.cards)
        ifile = np.zeros(ncards, dtype='int32')
        property_id = np.zeros(ncards, dtype='int32')
        ptype = np.zeros(ncards, dtype='|U3')
        form = np.zeros(ncards, dtype='|U5')
        zr = np.zeros(ncards, dtype='float64')
        zi = np.zeros(ncards, dtype='float64')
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
        """PAABSF1 has no material; it only references TABLEDi ids"""
        pass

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

    @VectorizedBaseCard.clear_check
    def clear(self) -> None:
        self.acmodl_id = np.array([], dtype='int32')
        self.version = np.array([], dtype='|U3')
        self.inter = np.array([], dtype='|U8')
        self.infor = np.array([], dtype='|U8')
        self.fset = np.array([], dtype='int32')
        self.sset = np.array([], dtype='int32')
        self.normal = np.array([], dtype='float64')
        self.method = np.array([], dtype='|U8')
        self.sk_neps = np.array([], dtype='float64')
        self.dsk_neps = np.array([], dtype='float64')
        self.intol = np.array([], dtype='float64')
        self.all_set = np.array([], dtype='|U8')
        self.search_unit = np.array([], dtype='|U8')
        self.olvpang = np.array([], dtype='float64')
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
                   np.array(normal, dtype='float64'), np.array(method, dtype='|U8'),
                   np.array(sk_neps, dtype='float64'), np.array(dsk_neps, dtype='float64'),
                   np.array(intol, dtype='float64'), np.array(all_set, dtype='|U8'),
                   np.array(search_unit, dtype='|U8'), np.array(olvpang, dtype='float64'),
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
