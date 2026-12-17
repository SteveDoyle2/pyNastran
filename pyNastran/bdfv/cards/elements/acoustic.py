from __future__ import annotations
from typing import Any, TYPE_CHECKING # Optional,
import numpy as np
#from pyNastran.bdf.cards.elements.bars import set_blank_if_default
#from pyNastran.bdf.cards.elements.solid import volume4
#from pyNastran.bdf.field_writer_8 import set_blank_if_default
from pyNastran.bdf.bdf_interface.assign_type_force import force_double_or_blank
from pyNastran.bdf.bdf_interface.assign_type import (
    integer, double, integer_or_blank, double_or_blank,
    integer_string_or_blank, string_or_blank, integer_double_or_blank)

from pyNastran.bdfv.utils import hstack_msg
from pyNastran.bdfv.bdf_interface.geom_check import geom_check, find_missing
from pyNastran.bdfv.cards.base_card import (
    Element, Property, make_idim, hslice_by_idim,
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
