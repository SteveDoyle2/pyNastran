from __future__ import annotations
from itertools import zip_longest
from typing import Optional, TYPE_CHECKING
import numpy as np
#from pyNastran.bdf.field_writer_8 import print_card_8
#from pyNastran.bdf.field_writer_16 import print_card_16, print_scientific_16, print_field_16
#from pyNastran.bdf.field_writer_double import print_scientific_double
from pyNastran.bdf.bdf_interface.assign_type import (
    integer, # double,
    integer_or_blank, double_or_blank, doubles_or_blank,
)
from pyNastran.bdf.bdf_interface.assign_type_force import force_double_or_blank
from pyNastran.bdfv.bdf_interface.geom_check import geom_check
from pyNastran.bdfv.cards.loads.static_loads import Combination
from pyNastran.bdfv.cards.base_card import (
    Element, parse_check, save_ifile_comment)
from pyNastran.bdfv.cards.write_utils import (
    array_str, array_float, array_default_int,
    array_int_8_ascii, array_int_16_ascii,
    array_float_8_ascii, array_float_16_ascii,
    get_print_card_size)
#from pyNastran.bdfv.bdf_interface.geom_check import geom_check
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.bdf_interface.bdf_card import BDFCard
    from pyNastran.bdfv.bdf import BDF
    from pyNastran.bdfv.types import TextIOLike


class MASSSET(Combination):
    """
    +---------+-----+------+------+----+-----+----+----+----+
    |    1    |  2  |  3   |  4   | 5  |  6  | 7  | 8  | 9  |
    +=========+=====+======+======+====+=====+====+====+====+
    | MASSSET | SID |  S   |  S1  | L1 | S2  | L2 | S3 | L3 |
    +---------+-----+------+------+----+-----+----+----+----+
    |         | S4  |  L4  | etc. |    |     |    |    |    |
    +---------+-----+------+------+----+-----+----+----+----+
    | MASSSET | 101 | -0.5 | 1.0  | 3  | 6.2 | 4  |    |    |
    +---------+-----+------+------+----+-----+----+----+----+

    """
    _id_name = 'masset_id'
    @property
    def masset_id(self) -> np.ndarray:
        return self._idi
    @property
    def nmassets(self) -> np.ndarray:
        return self._n_ids
    @property
    def element_ids(self) -> np.ndarray:
        return self._ids_data

    @masset_id.setter
    def masset_id(self, masset_id: np.ndarray) -> None:
        self._idi = masset_id
    @nmassets.setter
    def nmassets(self, nmassets: np.ndarray) -> None:
        self._n_ids = nmassets
    @element_ids.setter
    def element_ids(self, element_ids: np.ndarray) -> None:
        self._ids_data = element_ids
    @property
    def imassset(self) -> np.ndarray:
        return self._iids
    #def clear(self) -> None:
        #self.n = 0
        #self.load_id = np.array([], dtype='int32')
        #self.nloads = np.array([], dtype='int32')
        #self.load_ids = np.array([], dtype='int32')
        #self.scale_factors = np.array([], dtype='float64')

    def add(self, sid: int, scale: float,
            scale_factors: list[float], element_ids: list[int],
            ifile: int=0, comment: str='') -> int:
        """
        Creates a MASSSET card

        Parameters
        ----------
        sid : int
            Load set identification number. See Remarks 1. and 4. (Integer > 0)
        scale : float
            Scale factor. See Remarks 2. and 8. (Real)
        Si : list[float]
            Scale factors. See Remarks 2., 7. and 8. (Real)
        element_ids : list[int]
            Load set identification numbers of masses.
        comment : str; default=''
            a comment for the card

        """
        return super().add(
            sid, scale, scale_factors, element_ids, ifile, comment=comment)

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        used_dict['element_id'].append(self.element_ids)

    #def get_loads_by_load_id(self) -> dict[int, Loads]:
        #model = self.model
        #""""""
        ##uload_ids = np.unique(self.load_ids)
        #loads_by_load_id = defaultdict(list)

        #for load in model.dynamic_load_cards:
            #if load.type in {'DLOAD'}:
                #continue
            ##print(load)
            #uload_idsi = np.unique(load.load_id)
            #for uload_id in uload_idsi:
                #i = np.where(uload_id == load.load_id)[0]
                #if len(i) == 0:
                    #continue
                #loadi = load.slice_card_by_index(i)

                #loads_by_load_id[uload_id].append(loadi)
        #return dict(loads_by_load_id)

    #def get_reduced_loads(self,
                          #remove_missing_loads: bool=False,
                          #filter_zero_scale_factors: bool=False,
                          #stop_on_failure: bool=True) -> dict[int, Loads]:
        #"""
        #Parameters
        #----------
        #resolve_load_card : bool; default=False
            #???
        #remove_missing_loads: bool; default=False
            #LOAD cards can reference loads (e.g., GRAV) that don't exist
            #Nastran sometimes ignores these loads leading to potentially incorrect results
        #filter_zero_scale_factors: bool; default=False
            #remove loads that are 0.0
        #"""
        #reduced_loads = {}
        #if self.n == 0:
            #return reduced_loads

        #stop_on_failure = True
        #loads_by_load_id = self.get_loads_by_load_id()
        #log = self.model.log
        #for sid, global_scale, iload in zip(self.load_id, self.scale_factors, self.iload):
            #reduced_loadsi = []
            ##print(self.load_id, self.scale_factors, self.iload, iload)
            #iload0, iload1 = iload
            #if global_scale == 0. and filter_zero_scale_factors:
                #continue
            #scale_factors = global_scale * self.scale_factors[iload0:iload1]
            #load_ids = self.load_ids[iload0:iload1]
            #for (scale_factor, load_id) in zip_longest(scale_factors, load_ids):
                #if scale_factor == 0. and filter_zero_scale_factors:
                    #continue
                #loads_found = loads_by_load_id[load_id]
                #if len(loads_found) == 0:
                    #msg = f'No referenced loads found for load_id={load_id} on DLOAD load_id={sid}'
                    #log.error(msg)
                    #if stop_on_failure:
                        #raise RuntimeError(msg)
                #reduced_loadsi.append((scale_factor, loads_found))
            #reduced_loads[sid] = reduced_loadsi
        #return reduced_loads

    def geom_check(self, missing: dict[str, np.ndarray]):
        # TODO: check referenced mass set ids
        pass


class CONM1(Element):
    """
    Concentrated Mass Element Connection, General Form
    Defines a 6 x 6 symmetric mass matrix at a geometric grid point

    +--------+-----+-----+-----+-----+-----+-----+-----+-----+
    |    1   |  2  |  3  |  4  |  5  |  6  |  7  |  8  |  9  |
    +========+=====+=====+=====+=====+=====+=====+=====+=====+
    |  CONM1 | EID |  G  | CID | M11 | M21 | M22 | M31 | M32 |
    +--------+-----+-----+-----+-----+-----+-----+-----+-----+
    |        | M33 | M41 | M42 | M43 | M44 | M51 | M52 | M53 |
    +--------+-----+-----+-----+-----+-----+-----+-----+-----+
    |        | M54 | M55 | M61 | M62 | M63 | M64 | M65 | M66 |
    +--------+-----+-----+-----+-----+-----+-----+-----+-----+

    """
    @Element.clear_check
    def clear(self) -> None:
        self.element_id = np.array([], dtype='int32')
        self.node_id = np.array([], dtype='int32')
        self.coord_id = np.array([], dtype='int32')
        self._mass = np.zeros((0, 6, 6), dtype=self.model.fdtype)

    def add(self, eid: int, nid: int, mass_matrix: np.ndarray,
            cid: int=0,
            ifile: int=0, comment: str='') -> int:
        """
        Creates a CONM1 card

        Parameters
        ----------
        eid : int
            element id
        nid : int
            the node to put the mass matrix
        mass_matrix : (6, 6) float ndarray
            the 6x6 mass matrix, M
        cid : int; default=0
            the coordinate system for the mass matrix
        comment : str; default=''
            a comment for the card

        ::

          [M] = [M11 M21 M31 M41 M51 M61]
                [    M22 M32 M42 M52 M62]
                [        M33 M43 M53 M63]
                [            M44 M54 M64]
                [    Sym         M55 M65]
                [                    M66]

        """
        self.cards.append((eid, nid, cid, mass_matrix, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        fdouble_or_blank = double_or_blank if self.model.is_strict_card_parser else force_double_or_blank
        m = np.zeros((6, 6), dtype=self.model.fdtype)
        eid = integer(card, 1, 'eid')
        nid = integer(card, 2, 'nid')
        cid = integer_or_blank(card, 3, 'cid', default=0)

        m[0, 0] = fdouble_or_blank(card, 4, 'M11', default=0.)
        m[1, 0] = fdouble_or_blank(card, 5, 'M21', default=0.)
        m[1, 1] = fdouble_or_blank(card, 6, 'M22', default=0.)
        m[2, 0] = fdouble_or_blank(card, 7, 'M31', default=0.)
        m[2, 1] = fdouble_or_blank(card, 8, 'M32', default=0.)
        m[2, 2] = fdouble_or_blank(card, 9, 'M33', default=0.)
        m[3, 0] = fdouble_or_blank(card, 10, 'M41', default=0.)
        m[3, 1] = fdouble_or_blank(card, 11, 'M42', default=0.)
        m[3, 2] = fdouble_or_blank(card, 12, 'M43', default=0.)
        m[3, 3] = fdouble_or_blank(card, 13, 'M44', default=0.)
        m[4, 0] = fdouble_or_blank(card, 14, 'M51', default=0.)
        m[4, 1] = fdouble_or_blank(card, 15, 'M52', default=0.)
        m[4, 2] = fdouble_or_blank(card, 16, 'M53', default=0.)
        m[4, 3] = fdouble_or_blank(card, 17, 'M54', default=0.)
        m[4, 4] = fdouble_or_blank(card, 18, 'M55', default=0.)
        m[5, 0] = fdouble_or_blank(card, 19, 'M61', default=0.)
        m[5, 1] = fdouble_or_blank(card, 20, 'M62', default=0.)
        m[5, 2] = fdouble_or_blank(card, 21, 'M63', default=0.)
        m[5, 3] = fdouble_or_blank(card, 22, 'M64', default=0.)
        m[5, 4] = fdouble_or_blank(card, 23, 'M65', default=0.)
        m[5, 5] = fdouble_or_blank(card, 24, 'M66', default=0.)
        self.cards.append((eid, nid, cid, m, ifile, comment))
        self.n += 1
        return self.n - 1

    @Element.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        element_id = np.zeros(ncards, dtype=idtype)
        _mass = np.zeros((ncards, 6, 6), dtype=self.model.fdtype)
        coord_id = np.zeros(ncards, dtype=idtype)
        node_id = np.zeros(ncards, dtype=idtype)
        for icard, card in enumerate(self.cards):
            eid, nid, cid, m, ifilei, comment = card
            ifile[icard] = ifilei
            element_id[icard] = eid
            node_id[icard] = nid
            coord_id[icard] = cid
            _mass[icard, :, :] = m
        self._save(element_id, node_id, coord_id, _mass, ifile)
        self.cards = []

    def _save(self, element_id: np.ndarray,
              node_id: np.ndarray,
              coord_id: np.ndarray,
              mass: np.ndarray,
              ifile: np.ndarray=None) -> None:
        ifile = ifile if ifile is not None else np.zeros(len(element_id), dtype='int32')
        self.ifile = ifile
        self.element_id = element_id
        self.node_id = node_id
        self.coord_id = coord_id
        self._mass = mass
        self.n = len(element_id)

    def __apply_slice__(self, elem: CONM1, i: np.ndarray):
        elem.ifile = self.ifile[i]
        elem.element_id = self.element_id[i]
        elem.node_id = self.node_id[i]
        elem.coord_id = self.coord_id[i]
        elem._mass = self._mass[i]
        elem.n = len(i)

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        used_dict['node_id'].append(self.node_id)
        used_dict['coord_id'].append(self.coord_id)

    def equivalence_nodes(self, nid_old_to_new: dict[int, int]) -> None:
        """helper for bdf_equivalence_nodes"""
        nodes = self.node_id
        for i, nid1 in enumerate(nodes):
            nid2 = nid_old_to_new.get(nid1, nid1)
            nodes[i] = nid2

    def convert(self, mass_scale: float=1.0, **kwargs):
        self._mass *= mass_scale

    def mass_matrix(self) -> np.ndarray:
        return self._mass

    def centroid(self) -> np.ndarray:
        nid = self.model.grid.node_id
        xyz = self.model.grid.xyz_cid0()
        inode = np.searchsorted(nid, self.node_id)
        assert np.array_equal(nid[inode], self.node_id)
        centroid = xyz[inode, :] + self.xyz_offset
        return centroid

    def center_of_mass(self) -> np.ndarray:
        imatrix = self._mass[:, 3:, :][:, :, 3:]
        i21 = imatrix[:, 0, 1] # i2 * i1
        i31 = imatrix[:, 0, 2] # i3 * i1
        i32 = imatrix[:, 1, 2] # i3 * i2
        zero = np.zeros(len(self.element_id), dtype=self.model.fdtype)
        is_same = (
            np.array_equal(i21, zero) and
            np.array_equal(i31, zero) and
            np.array_equal(i32, zero))
        if is_same:
            center_of_mass = self.centroid()
        else:
            #i1_i2 = i31 / i32
            center_of_mass = self.centroid() + dxyz
        assert center_of_mass.shape == (self.n, 3), center_of_mass.shape
        return center_of_mass

    @property
    def max_id(self) -> int:
        return max(self.element_id.max(), self.node_id.max(),
                   self.coord_id.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        n = len(self.element_id)
        if n == 0:
            return

        if not np.any(np.isnan(self._mass)):
            chunk = 65_536
            tril_r, tril_c = np.tril_indices(6)
            if size == 8:
                # Line 1 (73): 'CONM1   '(8) + eid(8) + nid(8) + cid(8) + m[0..4](40) + '\n'(1)
                # Line 2 (73): '        '(8) + m[5..12](64) + '\n'(1)
                # Line 3 (73): '        '(8) + m[13..20](64) + '\n'(1)
                line_buf = np.full((min(n, chunk), 219), 32, dtype=np.uint8)
                line_buf[:, 0:5] = np.frombuffer(b'CONM1', dtype=np.uint8)
                line_buf[:, 72] = 10
                line_buf[:, 145] = 10
                line_buf[:, 218] = 10
                for i0 in range(0, n, chunk):
                    i1 = min(i0 + chunk, n)
                    m = i1 - i0
                    lb = line_buf[:m]
                    lb[:, 8:16] = array_int_8_ascii(self.element_id[i0:i1])
                    lb[:, 16:24] = array_int_8_ascii(self.node_id[i0:i1])
                    lb[:, 24:32] = array_int_8_ascii(self.coord_id[i0:i1], default=0)
                    m21 = self._mass[i0:i1, tril_r, tril_c]
                    m_ascii = array_float_8_ascii(m21)  # (m, 21, 8)
                    lb[:, 32:72] = m_ascii[:, 0:5, :].reshape(m, 40)
                    lb[:, 81:145] = m_ascii[:, 5:13, :].reshape(m, 64)
                    lb[:, 154:218] = m_ascii[:, 13:21, :].reshape(m, 64)
                    bdf_file.write(lb.tobytes().decode('ascii'))
                return
            else:
                # 6 lines of 73 bytes = 438 bytes (even number of lines)
                line_buf = np.full((min(n, chunk), 438), 32, dtype=np.uint8)
                line_buf[:, 0:6] = np.frombuffer(b'CONM1*', dtype=np.uint8)
                line_buf[:, 72] = 10
                for ln in range(1, 6):
                    line_buf[:, ln * 73] = 42
                    line_buf[:, (ln + 1) * 73 - 1] = 10
                for i0 in range(0, n, chunk):
                    i1 = min(i0 + chunk, n)
                    m = i1 - i0
                    lb = line_buf[:m]
                    lb[:, 8:24] = array_int_16_ascii(self.element_id[i0:i1])
                    lb[:, 24:40] = array_int_16_ascii(self.node_id[i0:i1])
                    lb[:, 40:56] = array_int_16_ascii(self.coord_id[i0:i1], default=0)
                    m21 = self._mass[i0:i1, tril_r, tril_c]
                    m_ascii = array_float_16_ascii(m21, is_double=is_double)  # (m, 21, 16)
                    lb[:, 56:72] = m_ascii[:, 0, :]
                    lb[:, 81:145] = m_ascii[:, 1:5, :].reshape(m, 64)
                    lb[:, 154:218] = m_ascii[:, 5:9, :].reshape(m, 64)
                    lb[:, 227:291] = m_ascii[:, 9:13, :].reshape(m, 64)
                    lb[:, 300:364] = m_ascii[:, 13:17, :].reshape(m, 64)
                    lb[:, 373:437] = m_ascii[:, 17:21, :].reshape(m, 64)
                    bdf_file.write(lb.tobytes().decode('ascii'))
                return

        element_ids = array_str(self.element_id, size=size)
        node_ids = array_str(self.node_id, size=size)
        coord_ids = array_default_int(self.coord_id, default=0, size=size)
        for eid, nid, cid, m in zip_longest(element_ids, node_ids, coord_ids, self._mass):
            list_fields = [
                'CONM1', eid, nid, cid, m[0, 0], m[1, 0], m[1, 1],
                m[2, 0], m[2, 1], m[2, 2], m[3, 0], m[3, 1], m[3, 2],
                m[3, 3], m[4, 0], m[4, 1], m[4, 2], m[4, 3], m[4, 4],
                m[5, 0], m[5, 1], m[5, 2], m[5, 3], m[5, 4], m[5, 5],
            ]
            bdf_file.write(print_card(list_fields))
        return

    def geom_check(self, missing: dict[str, np.ndarray]):
        nid = self.model.grid.node_id
        cid = self.model.coord.coord_id
        geom_check(self,
                   missing,
                   node=(nid, self.node_id),
                   coord=(cid, self.coord_id))

    def mass(self) -> np.ndarray:
        mass = (self._mass[:, 0, 0] + self._mass[:, 1, 1] + self._mass[:, 2, 2]) / 3.
        return mass

    def centroid(self) -> np.ndarray:
        nid = self.model.grid.node_id
        xyz = self.model.grid.xyz_cid0()
        inode = np.searchsorted(nid, self.node_id)
        centroid = xyz[inode, :]
        return centroid
        #assert np.array_equal(nid[inode], self.node_id)
        #xyz = xyz[inode, :] + self.xyz_offset
        #return xyz


class CONM2(Element):
    """
    +-------+--------+-------+-------+---------+------+------+------+
    |   1   |    2   |    3  |   4   |    5    |  6   |  7   |   8  |
    +=======+========+=======+=======+=========+======+======+======+
    | CONM2 |   EID  |  NID  |  CID  |  MASS   |  X1  |  X2  |  X3  |
    +-------+--------+-------+-------+---------+------+------+------+
    |       |   I11  |  I21  |  I22  |   I31   |  I32 |  I33 |      |
    +-------+--------+-------+-------+---------+------+------+------+
    | CONM2 | 501274 | 11064 |       | 132.274 |      |      |      |
    +-------+--------+-------+-------+---------+------+------+------+

    """
    @Element.clear_check
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.element_id = np.array([], dtype='int32')
        self._mass = np.array([], dtype=fdtype)
        self.coord_id = np.array([], dtype=fdtype)
        self.node_id = np.array([], dtype='int32')
        self.xyz_offset = np.zeros((0, 3), dtype=fdtype)
        self.inertia = np.zeros((0, 6), dtype=fdtype)

    def add(self, eid: int, nid: int, mass: float, cid: int=0,
            X: Optional[list[float]]=None, I: Optional[list[float]]=None,
            ifile: int=0, comment: str='') -> int:
        """
        Creates a CONM2 card

        Parameters
        ----------
        eid : int
           element id
        nid : int
           node id
        mass : float
           the mass of the CONM2
        cid : int; default=0
           coordinate frame of the offset (-1=absolute coordinates)
        X : (3, ) list[float]; default=None -> [0., 0., 0.]
            xyz offset vector relative to nid
        I : (6, ) list[float]; default=None -> [0., 0., 0., 0., 0., 0.]
            mass moment of inertia matrix about the CG
            I11, I21, I22, I31, I32, I33 = I
        comment : str; default=''
            a comment for the card

        """
        self.cards.append((eid, nid, cid, mass, X, I, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        nfields = len(card)
        eid = integer(card, 1, 'eid')
        nid = integer(card, 2, 'nid')
        cid = integer_or_blank(card, 3, 'cid', default=0)
        if self.model.is_strict_card_parser:
            mass = double_or_blank(card, 4, 'mass', default=0.)
            X = doubles_or_blank(card, 5, 8, 'x%d', default=0.0) if nfields > 5 else None
            if nfields > 9:
                I = doubles_or_blank(
                    card, 9, 15, ('I11', 'I21', 'I22', 'I31', 'I32', 'I33'), default=0.0)
                assert nfields <= 15, f'len(CONM2 card) = {nfields:d}\ncard={card}'
            else:
                I = None
        else:
            mass = force_double_or_blank(card, 4, 'mass', default=0.)
            X = [
                force_double_or_blank(card, 5, 'x1', default=0.0),
                force_double_or_blank(card, 6, 'x2', default=0.0),
                force_double_or_blank(card, 7, 'x3', default=0.0),
            ] if nfields > 5 else None
            if nfields > 9:
                I = [
                    force_double_or_blank(card, 9, 'I11', default=0.0),
                    force_double_or_blank(card, 10, 'I21', default=0.0),
                    force_double_or_blank(card, 11, 'I22', default=0.0),
                    force_double_or_blank(card, 12, 'I31', default=0.0),
                    force_double_or_blank(card, 13, 'I32', default=0.0),
                    force_double_or_blank(card, 14, 'I33', default=0.0),
                ]
                assert nfields <= 15, f'len(CONM2 card) = {nfields:d}\ncard={card}'
            else:
                I = None
        self.cards.append((eid, nid, cid, mass, X, I, ifile, comment))
        self.n += 1
        return self.n - 1

    @Element.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        element_id = np.zeros(ncards, dtype=idtype)
        mass = np.zeros(ncards, dtype=fdtype)
        coord_id = np.zeros(ncards, dtype=idtype)
        node_id = np.zeros(ncards, dtype=idtype)
        xyz_offset = np.zeros((ncards, 3), dtype=fdtype)
        #I11, I21, I22, I31, I32, I33 = I
        inertia = np.zeros((ncards, 6), dtype=fdtype)
        for icard, card in enumerate(self.cards):
            (eid, nid, cid, massi, X, I, ifilei, comment) = card
            ifile[icard] = ifilei
            element_id[icard] = eid
            node_id[icard] = nid
            coord_id[icard] = cid
            mass[icard] = massi
            if X is not None:
                xyz_offset[icard, :] = X
            if I is not None:
                inertia[icard, :] = I
        self._save(element_id, mass, coord_id, node_id, xyz_offset, inertia, ifile)
        self.sort()
        self.cards = []

    def _save(self, element_id, mass, coord_id, node_id,
              xyz_offset, inertia,
              ifile=None, comment=None):
        ifile = ifile if ifile is not None else np.zeros(len(element_id), dtype='int32')
        if len(self.element_id):
            ifile = np.hstack([self.ifile, ifile])
            element_id = np.hstack([self.element_id, element_id])
            mass = np.hstack([self._mass, mass])
            coord_id = np.hstack([self.coord_id, coord_id])
            node_id = np.hstack([self.node_id, node_id])
            xyz_offset = np.vstack([self.xyz_offset, xyz_offset])
            inertia = np.vstack([self.inertia, inertia])
        save_ifile_comment(self, ifile, comment)
        self.element_id = element_id
        self._mass = mass
        self.coord_id = coord_id
        self.node_id = node_id
        self.xyz_offset = xyz_offset
        #I11, I21, I22, I31, I32, I33 = I
        self.inertia = inertia
        self.n = len(element_id)

    def __apply_slice__(self, elem: CONM2, i: np.ndarray) -> None:
        elem.ifile = self.ifile[i]
        elem.element_id = self.element_id[i]
        elem._mass = self._mass[i]
        elem.coord_id = self.coord_id[i]
        elem.node_id = self.node_id[i]
        elem.xyz_offset = self.xyz_offset[i, :]
        elem.inertia = self.inertia[i, :]
        elem.n = len(i)

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        used_dict['node_id'].append(self.node_id)
        used_dict['coord_id'].append(self.coord_id)

    def equivalence_nodes(self, nid_old_to_new: dict[int, int]) -> None:
        """helper for bdf_equivalence_nodes"""
        nodes = self.node_id
        for i, nid1 in enumerate(nodes):
            nid2 = nid_old_to_new.get(nid1, nid1)
            nodes[i] = nid2

    def convert(self, xyz_scale: float=1.0,
                mass_scale: float=1.0,
                mass_inertia_scale: float=1.0, **kwargs):
        self.xyz_offset *= xyz_scale
        self._mass *= mass_scale
        self.inertia *= mass_inertia_scale

    @property
    def max_id(self) -> int:
        return max(self.element_id.max(), self.node_id.max(),
                   self.coord_id.max())

    @parse_check
    def write_file_8(self, bdf_file: TextIOLike,
                     write_card_header: bool=False) -> None:
        self.write_file(bdf_file, size=8, write_card_header=write_card_header)

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        n = len(self.element_id)
        if n == 0:
            return

        is_xyz = bool(self.xyz_offset.max() != 0. or self.xyz_offset.min() != 0.)
        is_inertia = bool(self.inertia.max() != 0. or self.inertia.min() != 0.)
        has_nan = bool(
            np.any(np.isnan(self._mass)) or
            (is_xyz and np.any(np.isnan(self.xyz_offset))) or
            (is_inertia and np.any(np.isnan(self.inertia)))
        )

        if not has_nan:
            chunk = 65_536
            if size == 8:
                if is_inertia:
                    # Line 1 (65): 'CONM2   '(8) + eid(8) + nid(8) + cid(8) + mass(8) + x1..x3(24) + '\n'(1)
                    # Line 2 (57): '        '(8) + I11..I33(48) + '\n'(1) -> total 122
                    line_buf = np.full((min(n, chunk), 122), 32, dtype=np.uint8)
                    line_buf[:, 0:5] = np.frombuffer(b'CONM2', dtype=np.uint8)
                    line_buf[:, 64] = 10
                    line_buf[:, 121] = 10
                    for i0 in range(0, n, chunk):
                        i1 = min(i0 + chunk, n)
                        m = i1 - i0
                        lb = line_buf[:m]
                        lb[:, 8:16] = array_int_8_ascii(self.element_id[i0:i1])
                        lb[:, 16:24] = array_int_8_ascii(self.node_id[i0:i1])
                        lb[:, 24:32] = array_int_8_ascii(self.coord_id[i0:i1])
                        lb[:, 32:40] = array_float_8_ascii(self._mass[i0:i1])
                        lb[:, 40:64] = array_float_8_ascii(self.xyz_offset[i0:i1]).reshape(m, 24)
                        lb[:, 73:121] = array_float_8_ascii(self.inertia[i0:i1]).reshape(m, 48)
                        bdf_file.write(lb.tobytes().decode('ascii'))
                    return
                elif is_xyz:
                    # Line 1 (65): 'CONM2   '(8) + eid(8) + nid(8) + cid(8) + mass(8) + x1..x3(24) + '\n'(1)
                    line_buf = np.full((min(n, chunk), 65), 32, dtype=np.uint8)
                    line_buf[:, 0:5] = np.frombuffer(b'CONM2', dtype=np.uint8)
                    line_buf[:, 64] = 10
                    for i0 in range(0, n, chunk):
                        i1 = min(i0 + chunk, n)
                        m = i1 - i0
                        lb = line_buf[:m]
                        lb[:, 8:16] = array_int_8_ascii(self.element_id[i0:i1])
                        lb[:, 16:24] = array_int_8_ascii(self.node_id[i0:i1])
                        lb[:, 24:32] = array_int_8_ascii(self.coord_id[i0:i1])
                        lb[:, 32:40] = array_float_8_ascii(self._mass[i0:i1])
                        lb[:, 40:64] = array_float_8_ascii(self.xyz_offset[i0:i1]).reshape(m, 24)
                        bdf_file.write(lb.tobytes().decode('ascii'))
                    return
                else:
                    # Line 1 (41): 'CONM2   '(8) + eid(8) + nid(8) + cid(8) + mass(8) + '\n'(1)
                    line_buf = np.full((min(n, chunk), 41), 32, dtype=np.uint8)
                    line_buf[:, 0:5] = np.frombuffer(b'CONM2', dtype=np.uint8)
                    line_buf[:, 40] = 10
                    for i0 in range(0, n, chunk):
                        i1 = min(i0 + chunk, n)
                        m = i1 - i0
                        lb = line_buf[:m]
                        lb[:, 8:16] = array_int_8_ascii(self.element_id[i0:i1])
                        lb[:, 16:24] = array_int_8_ascii(self.node_id[i0:i1])
                        lb[:, 24:32] = array_int_8_ascii(self.coord_id[i0:i1])
                        lb[:, 32:40] = array_float_8_ascii(self._mass[i0:i1])
                        bdf_file.write(lb.tobytes().decode('ascii'))
                    return
            else:
                if is_inertia:
                    # Line 1 (73): 'CONM2*  '(8) + eid(16) + nid(16) + cid(16) + mass(16) + '\n'(1)
                    # Line 2 (57): '*       '(8) + x1(16) + x2(16) + x3(16) + '\n'(1)
                    # Line 3 (73): '*       '(8) + I11(16) + I21(16) + I22(16) + I31(16) + '\n'(1)
                    # Line 4 (41): '*       '(8) + I32(16) + I33(16) + '\n'(1) -> total 244
                    line_buf = np.full((min(n, chunk), 244), 32, dtype=np.uint8)
                    line_buf[:, 0:6] = np.frombuffer(b'CONM2*', dtype=np.uint8)
                    line_buf[:, 72] = 10
                    line_buf[:, 73] = 42
                    line_buf[:, 129] = 10
                    line_buf[:, 130] = 42
                    line_buf[:, 202] = 10
                    line_buf[:, 203] = 42
                    line_buf[:, 243] = 10
                    for i0 in range(0, n, chunk):
                        i1 = min(i0 + chunk, n)
                        m = i1 - i0
                        lb = line_buf[:m]
                        lb[:, 8:24] = array_int_16_ascii(self.element_id[i0:i1])
                        lb[:, 24:40] = array_int_16_ascii(self.node_id[i0:i1])
                        lb[:, 40:56] = array_int_16_ascii(self.coord_id[i0:i1])
                        lb[:, 56:72] = array_float_16_ascii(self._mass[i0:i1], is_double=is_double)
                        lb[:, 81:129] = array_float_16_ascii(
                            self.xyz_offset[i0:i1], is_double=is_double).reshape(m, 48)
                        I_ascii = array_float_16_ascii(
                            self.inertia[i0:i1], is_double=is_double)  # (m, 6, 16)
                        lb[:, 138:202] = I_ascii[:, 0:4, :].reshape(m, 64)
                        lb[:, 211:243] = I_ascii[:, 4:6, :].reshape(m, 32)
                        bdf_file.write(lb.tobytes().decode('ascii'))
                    return
                elif is_xyz:
                    # Line 1 (73) + Line 2 (57) = 130 bytes
                    line_buf = np.full((min(n, chunk), 130), 32, dtype=np.uint8)
                    line_buf[:, 0:6] = np.frombuffer(b'CONM2*', dtype=np.uint8)
                    line_buf[:, 72] = 10
                    line_buf[:, 73] = 42
                    line_buf[:, 129] = 10
                    for i0 in range(0, n, chunk):
                        i1 = min(i0 + chunk, n)
                        m = i1 - i0
                        lb = line_buf[:m]
                        lb[:, 8:24] = array_int_16_ascii(self.element_id[i0:i1])
                        lb[:, 24:40] = array_int_16_ascii(self.node_id[i0:i1])
                        lb[:, 40:56] = array_int_16_ascii(self.coord_id[i0:i1])
                        lb[:, 56:72] = array_float_16_ascii(self._mass[i0:i1], is_double=is_double)
                        lb[:, 81:129] = array_float_16_ascii(
                            self.xyz_offset[i0:i1], is_double=is_double).reshape(m, 48)
                        bdf_file.write(lb.tobytes().decode('ascii'))
                    return
                else:
                    # Line 1 (73) + Line 2 ('*\n', 2) = 75 bytes
                    line_buf = np.full((min(n, chunk), 75), 32, dtype=np.uint8)
                    line_buf[:, 0:6] = np.frombuffer(b'CONM2*', dtype=np.uint8)
                    line_buf[:, 72] = 10
                    line_buf[:, 73] = 42
                    line_buf[:, 74] = 10
                    for i0 in range(0, n, chunk):
                        i1 = min(i0 + chunk, n)
                        m = i1 - i0
                        lb = line_buf[:m]
                        lb[:, 8:24] = array_int_16_ascii(self.element_id[i0:i1])
                        lb[:, 24:40] = array_int_16_ascii(self.node_id[i0:i1])
                        lb[:, 40:56] = array_int_16_ascii(self.coord_id[i0:i1])
                        lb[:, 56:72] = array_float_16_ascii(self._mass[i0:i1], is_double=is_double)
                        bdf_file.write(lb.tobytes().decode('ascii'))
                    return

        element_str = array_str(self.element_id, size=size)
        node_str = array_str(self.node_id, size=size)
        coord_str = array_str(self.coord_id, size=size)
        masses = array_float(self._mass, size=size, is_double=is_double)
        xyzs = array_float(self.xyz_offset, size=size, is_double=is_double)
        if is_inertia:
            for eid, nid, cid, mass, xyz_offset, I in zip_longest(element_str, node_str, coord_str,
                                                                  masses, xyzs, self.inertia):
                list_fields = (['CONM2', eid, nid, cid, mass] +
                               list(xyz_offset) + [''] + list(I))
                bdf_file.write(print_card(list_fields))
        elif is_xyz:
            for eid, nid, cid, mass, xyz_offset in zip_longest(element_str, node_str, coord_str,
                                                               masses, xyzs):
                list_fields = ['CONM2', eid, nid, cid, mass] + list(xyz_offset)
                bdf_file.write(print_card(list_fields))
        else:
            for eid, nid, cid, mass in zip_longest(element_str, node_str, coord_str, masses):
                list_fields = ['CONM2', eid, nid, cid, mass]
                bdf_file.write(print_card(list_fields))
        return

    def geom_check(self, missing: dict[str, np.ndarray]):
        nid = self.model.grid.node_id
        cid = self.model.coord.coord_id
        ucid = np.unique(self.coord_id)
        if ucid[0] == -1:
            ucid = ucid[1:]
            geom_check(self,
                       missing,
                       node=(nid, self.node_id),
                       coord=(cid, ucid))

    def mass(self) -> np.ndarray:
        return self._mass

    def centroid(self) -> np.ndarray:
        nid = self.model.grid.node_id
        xyz = self.model.grid.xyz_cid0()
        inode = np.searchsorted(nid, self.node_id)
        try:
            assert np.array_equal(nid[inode], self.node_id)
        except IndexError: # pragma: no cover
            msg = (
                'Invalid index in nid[inode]:\n'
                f'nid={nid}; dtype={nid.dtype.name}\n'
                f'self.node_id={self.node_id}; dtype={self.node_id.dtype.name}\n'
                f'inode={inode}; dtype={inode.dtype.name}'
            )
            raise IndexError(msg)
        offset = self.xyz_offset.copy()
        ucids = np.unique(self.coord_id)
        for cid in ucids:
            if cid <= 0:
                continue
            mask = (self.coord_id == cid)
            R = self.model.coord.xyz_to_global_transform[int(cid)]  # (3, 3): v_basic = v_local @ R
            offset[mask] = offset[mask] @ R

        centroid = xyz[inode, :] + offset

        # handle cid=-1 (X1-X3 are cg location in basic)
        icoord = np.where(self.coord_id == -1)[0]
        if len(icoord):
            centroid[icoord, :] = self.xyz_offset[icoord, :]
        return centroid

    def center_of_mass(self) -> np.ndarray:
        return self.centroid()

    def self_inertia(self) -> np.ndarray:
        """
        Returns the CONM2 inertia about its own center of mass in the basic
        frame as ``[Ixx, Iyy, Izz, Ixy, Ixz, Iyz]`` with ``Ixy = +int(x*y*dm)``.
        """
        # self.inertia is [I11, I21, I22, I31, I32, I33] with I21 = +int(x1*x2*dm)
        inertia = self.inertia.copy()
        ucids = np.unique(self.coord_id)
        for cid in ucids:
            if cid <= 0:
                continue
            mask = (self.coord_id == cid)
            R = self.model.coord.xyz_to_global_transform[int(cid)]  # (3, 3): v_basic = v_local @ R
            im = inertia[mask]
            n_masked = im.shape[0]
            I_mat = np.zeros((n_masked, 3, 3), dtype=self.model.fdtype)
            I_mat[:, 0, 0] = im[:, 0]
            I_mat[:, 1, 1] = im[:, 2]
            I_mat[:, 2, 2] = im[:, 5]
            I_mat[:, 0, 1] = I_mat[:, 1, 0] = -im[:, 1]
            I_mat[:, 0, 2] = I_mat[:, 2, 0] = -im[:, 3]
            I_mat[:, 1, 2] = I_mat[:, 2, 1] = -im[:, 4]
            I_rot = np.einsum('ji,njk,kl->nil', R, I_mat, R)
            inertia[mask, 0] = I_rot[:, 0, 0]
            inertia[mask, 1] = -I_rot[:, 0, 1]
            inertia[mask, 2] = I_rot[:, 1, 1]
            inertia[mask, 3] = -I_rot[:, 0, 2]
            inertia[mask, 4] = -I_rot[:, 1, 2]
            inertia[mask, 5] = I_rot[:, 2, 2]

        # Reorder [I11, I21, I22, I31, I32, I33] -> [Ixx, Iyy, Izz, Ixy, Ixz, Iyz]
        return inertia[:, [0, 2, 5, 1, 3, 4]]
