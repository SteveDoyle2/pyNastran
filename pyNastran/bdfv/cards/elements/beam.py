from __future__ import annotations
from itertools import count, zip_longest
from typing import Optional, Any, TYPE_CHECKING
import numpy as np

from pyNastran.utils.numpy_utils import zip_strict, integer_types, float_types
from pyNastran.bdf.field_writer_8 import print_card_8
from pyNastran.bdf.field_writer_16 import print_card_16
#from pyNastran.bdf.field_writer_double import print_scientific_double
from pyNastran.bdfv.cards.elements.utils import basic_mass_material_id

from pyNastran.bdf.cards.base_card import BaseCard
from pyNastran.bdf.bdf_interface.assign_type import (
    integer, double, string, blank,
    integer_or_double,
    integer_or_blank, double_or_blank, doubles_or_blank, string_or_blank,
    integer_double_or_blank, integer_string_or_blank, double_string_or_blank)
from pyNastran.bdf.cards.elements.bars import init_x_g0_cbeam3, set_blank_if_default # init_x_g0,
from pyNastran.bdf.cards.properties.bars import _bar_areaL # PBARL as pbarl, A_I1_I2_I12
from pyNastran.utils.mathematics import integrate_positive_unit_line # integrate_unit_line,

from pyNastran.bdfv.cards.base_card import (
    Element, Property, make_idim, hslice_by_idim, searchsorted_filter, # vslice_by_idim,
    parse_check, save_ifile_comment, slice_element_by_property_id,
)
from .rod import line_pid_mass_per_length, line_length, line_vector_length, line_centroid, e_g_nu_from_property_id
from .bar import (apply_bar_default, init_x_g0, get_bar_vector, split_offt_vector,
                  _fast_node_index, _row_norm,
                  inertia_from_property_id, k_from_property_id,
                  e_g_nu_from_isotropic_material, check_offt, get_offset_end_points)
from .utils import get_density_from_material
from pyNastran.bdfv.cards.write_utils import (
    array_str, array_float, array_default_int, array_default_float, array_default_str,
    array_default_float_nan, get_print_card_size,
    array_int_8_ascii, array_int_16_ascii,
    array_float_8_ascii, array_float_16_ascii)
from pyNastran.bdfv.bdf_interface.geom_check import geom_check
from pyNastran.bdfv.utils import hstack_msg
from pyNastran.bdf.bdf_interface.bdf_card import BDFCard


if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdfv.types import TextIOLike
    #from pyNastran.bdfv.bdf import BDF
    from ..coord import COORD
    from ..materials import MAT1


class BEAMOR(BaseCard):
    """
    +--------+-----+---+---+---+-------+-----+-------+------+
    |    1   |  2  | 3 | 4 | 5 |   6   |  7  |   8   |  9   |
    +========+=====+===+===+===+=======+=====+=======+======+
    | BEAMOR | PID |   |   |   | G0/X1 |  X2 |  X3   | OFFT |
    +--------+-----+---+---+---+-------+-----+-------+------+
    | BEAMOR | 39  |   |   |   |  0.6  | 2.9 | -5.87 | GOG  |
    +--------+-----+---+---+---+-------+-----+-------+------+

    """
    type = 'BEAMOR'
    def __init__(self, pid: int, g0: Optional[int],
                 x: Optional[list[float]],
                 offt: str='GGG', ifile: int=0,
                 comment: str=''):
        BaseCard.__init__(self)
        if comment:
            self.comment = comment
        self.pid = pid
        self.g0 = g0
        self.x = x
        self.offt = offt
        self.ifile = ifile

    def __deepcopy__(self, memo_dict):
        raw_fields = self.raw_fields()
        card = BDFCard(raw_fields)
        return self.add_card(card, self.ifile, comment=self.comment)

    #@classmethod
    #def _init_from_empty(cls):
        #pid = 1
        #is_g0 = True
        #g0 = 1
        #x = None
        #return BEAMOR(pid, is_g0, g0, x, offt='GGG', comment='')

    @classmethod
    def add_card(cls, card: BDFCard, ifile: int, comment: str=''):
        PROPERTY_ID_DEFAULT = 0
        GO_X_DEFAULT = 0
        OFFT_DEFAULT = ''
        pid = integer_or_blank(card, 2, 'pid', default=PROPERTY_ID_DEFAULT)

        # x / g0
        field5 = integer_double_or_blank(card, 5, 'g0_x1', default=0.0)
        if isinstance(field5, integer_types):
            #is_g0 = True
            g0 = field5
            x = [np.nan, np.nan, np.nan]
            blank(card, 6, 'x2')
            blank(card, 7, 'x3')
        elif isinstance(field5, float):
            #is_g0 = False
            g0 = GO_X_DEFAULT
            x = np.array([field5,
                          double_or_blank(card, 6, 'x2', default=0.0),
                          double_or_blank(card, 7, 'x3', default=0.0)],
                         dtype='float64')
        else:
            raise NotImplementedError('BEAMOR field5 = %r' % field5)
        offt = integer_string_or_blank(card, 8, 'offt', OFFT_DEFAULT)
        assert len(card) <= 9, f'len(BEAMOR card) = {len(card):d}\ncard={card}'
        return BEAMOR(pid, g0, x, offt=offt, comment=comment)

    def raw_fields(self):
        return ['BEAMOR', None, self.pid, None, None] + list(self.x) + [self.offt]

    def write_card(self, size: int=8, is_double: bool=False) -> str:
        card = self.repr_fields()
        if size == 8:
            return self.comment + print_card_8(card)
        return self.comment + print_card_16(card)


class CBEAM(Element):
    """
    +-------+-----+-----+-----+-----+-----+-----+-----+----------+
    |   1   |  2  |  3  |  4  |  5  |  6  |  7  |  8  |    9     |
    +=======+=====+=====+=====+=====+=====+=====+=====+==========+
    | CBEAM | EID | PID | GA  | GB  | X1  | X2  | X3  | OFFT/BIT |
    +-------+-----+-----+-----+-----+-----+-----+-----+----------+
    |       | PA  | PB  | W1A | W2A | W3A | W1B | W2B | W3B      |
    +-------+-----+-----+-----+-----+-----+-----+-----+----------+
    |       | SA  | SB  |     |     |     |     |     |          |
    +-------+-----+-----+-----+-----+-----+-----+-----+----------+

    or

    +-------+-----+-----+-----+-----+-----+-----+-----+----------+
    |   1   |  2  |  3  |  4  |  5  |  6  |  7  |  8  |    9     |
    +=======+=====+=====+=====+=====+=====+=====+=====+==========+
    | CBEAM | EID | PID | GA  | GB  | G0  |     |     | OFFT/BIT |
    +-------+-----+-----+-----+-----+-----+-----+-----+----------+
    |       | PA  | PB  | W1A | W2A | W3A | W1B | W2B | W3B      |
    +-------+-----+-----+-----+-----+-----+-----+-----+----------+
    |       | SA  | SB  |     |     |     |     |     |          |
    +-------+-----+-----+-----+-----+-----+-----+-----+----------+

    bit is an MSC specific field
    NX 2020 added offt
    """
    _skip_equal_check = ['allowed_properties', 'all_properties']

    @Element.clear_check
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.element_id: np.ndarray = np.array([], dtype='int32')
        self.property_id: np.ndarray = np.array([], dtype='int32')
        self.nodes: np.ndarray = np.zeros((0, 2), dtype='int32')
        self.offt: np.ndarray = np.array([], dtype='|U3')
        self.bit: np.ndarray = np.array([], dtype='int32')
        self.g0: np.ndarray = np.array([], dtype='int32')
        self.x: np.ndarray = np.zeros((0, 3), dtype=fdtype)

        # pin flags
        self.pa: np.ndarray = np.array([], dtype='int32')
        self.pb: np.ndarray = np.array([], dtype='int32')

        # offset vectors at A/B
        self.wa: np.ndarray = np.zeros((0, 3), dtype=fdtype)
        self.wb: np.ndarray = np.zeros((0, 3), dtype=fdtype)

        # scalar points at end A/B for warping
        self.sa: np.ndarray = np.zeros([], dtype='int32')
        self.sb: np.ndarray = np.zeros([], dtype='int32')

    def add(self, eid: int, pid: int, nids: list[int],
            x: Optional[list[float]], g0: Optional[int],
            offt: str='GGG', bit=None,
            pa: int=0, pb: int=0,
            wa=None, wb=None,
            sa: int=0, sb: int=0,
            ifile: int=0, comment: str='') -> int:
        if wa is None:
            wa = [0., 0., 0.]
        if wb is None:
            wb = [0., 0., 0.]
        if bit:
            assert isinstance(bit, integer_types), f'offt/bit={bit!r} and should be an integer'
            self.cards.append((eid, pid, nids, g0, x, bit, [pa, pb], wa, wb, sa, sb, ifile, comment))
        else:
            self.cards.append((eid, pid, nids, g0, x, offt, [pa, pb], wa, wb, sa, sb, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        PROPERTY_ID_DEFAULT = 0
        OFFT_DEFAULT = ''
        nfields = len(card)
        eid = integer(card, 1, 'eid')

        pid = integer_or_blank(card, 2, 'pid', default=PROPERTY_ID_DEFAULT)
        ga = integer(card, 3, 'ga')
        gb = integer(card, 4, 'gb')
        x, g0 = init_x_g0(card, eid)
        # doesn't exist in NX nastran
        if nfields > 8:
            offt = integer_string_or_blank(card, 8, 'offt', default=OFFT_DEFAULT)
        else:
            offt = OFFT_DEFAULT

        if nfields > 9:
            pa = integer_or_blank(card, 9, 'pa', default=0)
            pb = integer_or_blank(card, 10, 'pb', default=0)
            wa = doubles_or_blank(card, 11, 14, 'w%da', default=0.0) if nfields > 11 else None
            wb = doubles_or_blank(card, 14, 17, 'w%db', default=0.0) if nfields > 14 else None
            sa = integer_or_blank(card, 17, 'sa', default=0) if nfields > 17 else 0
            sb = integer_or_blank(card, 18, 'sb', default=0) if nfields > 18 else 0
            assert nfields <= 19, f'len(CBEAM card) = {nfields:d}\ncard={card}'
        else:
            pa = 0
            pb = 0
            wa = None
            wb = None
            sa = 0
            sb = 0
        self.cards.append((eid, pid, [ga, gb], g0, x, offt, [pa, pb], wa, wb, sa, sb,
                           ifile, comment))
        self.n += 1
        return self.n - 1

    @Element.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        cards = self.cards
        ncards = len(cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        element_id = np.zeros(ncards, dtype=idtype)
        property_id = np.zeros(ncards, dtype=idtype)
        nodes = np.array([c[2] for c in cards], dtype=idtype)
        offt = np.full(ncards, '', dtype='|U3')
        bit = np.full(ncards, -1, dtype='int32')
        g0 = np.zeros(ncards, dtype=idtype)
        x = np.full((ncards, 3), np.nan, dtype=fdtype)

        pa = np.zeros(ncards, dtype='int32')
        pb = np.zeros(ncards, dtype='int32')
        wa = np.zeros((ncards, 3), dtype=fdtype)
        wb = np.zeros((ncards, 3), dtype=fdtype)
        sa = np.zeros(ncards, dtype='int32')
        sb = np.zeros(ncards, dtype='int32')
        comment = {}
        for icard, card in enumerate(cards):
            (eid, pid, _nids, g0i, xi, offti, [pai, pbi],
             wai, wbi, sai, sbi, ifilei, commenti) = card
            if ifilei:
                ifile[icard] = ifilei
            if commenti:
                comment[eid] = commenti
            element_id[icard] = eid
            property_id[icard] = pid
            if g0i is None or g0i == 0 or g0i == -1:
                if xi is not None:
                    x[icard, :] = xi
            else:
                assert g0i > 0, card
                g0[icard] = g0i
            if type(offti) is str:
                if offti:
                    offt[icard] = offti
            else:
                assert isinstance(offti, integer_types), f'offt/bit={offti!r} and should be an integer'
                bit[icard] = offti
            if pai:
                pa[icard] = pai
            if pbi:
                pb[icard] = pbi
            if wai is not None:
                wa[icard, :] = wai
            if wbi is not None:
                wb[icard, :] = wbi
            if sai:
                sa[icard] = sai
            if sbi:
                sb[icard] = sbi

        self._save(element_id, property_id, nodes,
                   offt, bit,
                   g0, x,
                   pa, pb, wa, wb, sa, sb)
        beamor = self.model.beamor
        apply_bar_default(self, beamor)

        # Integer OFFT/BIT leaves offt='' when BEAMOR also specifies an integer;
        # NX Nastran treats integer OFFT as 'GGG' for orientation and offsets.
        blank_offt = (self.offt == '') & (self.bit != -1)
        if np.any(blank_offt):
            self.offt[blank_offt] = 'GGG'
        check_offt(self.type, self.element_id, self.offt)
        self.cards = []

    def _save(self, element_id, property_id, nodes,
              offt, bit,
              g0, x,
              pa, pb, wa, wb, sa, sb,
              ifile=None, comment=None) -> None:
        ncards = len(element_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.element_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            element_id = np.hstack([self.element_id, element_id])
            property_id = np.hstack([self.property_id, property_id])
            nodes = np.vstack([self.nodes, nodes])
            offt = np.hstack([self.offt, offt])
            bit = np.hstack([self.bit, bit])
            g0 = np.hstack([self.g0, g0])
            x = np.vstack([self.x, x])
            pa = np.hstack([self.pa, pa])
            pb = np.hstack([self.pb, pb])
            wa = np.vstack([self.wa, wa])
            wb = np.vstack([self.wb, wb])
            sa = np.hstack([self.sa, sa])
            sb = np.hstack([self.sb, sb])
        save_ifile_comment(self, ifile, comment)
        self.element_id = element_id
        self.property_id = property_id
        self.nodes = nodes
        self.offt = offt
        self.bit = bit
        self.g0 = g0
        self.x = x

        self.pa = pa
        self.pb = pb
        self.wa = wa
        self.wb = wb
        self.sa = sa
        self.sb = sb
        self.n = len(property_id)

    def slice_card_by_property_id(self, property_id: np.ndarray):
        return slice_element_by_property_id(self, property_id)

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['element_id'].append(self.element_id)
        used_dict['property_id'].append(self.property_id)
        used_dict['node_id'].append(self.nodes.ravel())
        g0 = self.g0[self.is_g0]
        if len(g0):
            used_dict['node_id'].append(g0)

        sa = self.sa[self.sa != 0]
        sb = self.sb[self.sb != 0]
        if len(sa):
            used_dict['spoint_id'].append(sa)
        if len(sb):
            used_dict['spoint_id'].append(sb)

    def convert(self, xyz_scale: float=1.0,
                mass_scale: float=1.0, **kwargs):
        # easy
        self.wa *= xyz_scale
        self.wb *= xyz_scale

        ## TODO: probably wrong for CD=1
        self.x *= xyz_scale

    def __apply_slice__(self, elem: CBEAM, i: np.ndarray) -> None:
        elem.ifile = self.ifile[i]
        elem.element_id = self.element_id[i]
        elem.property_id = self.property_id[i]
        elem.nodes = self.nodes[i, :]
        elem.offt = self.offt[i]
        elem.bit = self.bit[i]
        elem.g0 = self.g0[i]
        elem.x = self.x[i, :]
        elem.pa = self.pa[i]
        elem.pb = self.pb[i]
        elem.sa = self.sa[i]
        elem.sb = self.sb[i]
        elem.wa = self.wa[i, :]
        elem.wb = self.wb[i, :]
        elem.n = len(i)

    def geom_check(self, missing: dict[str, np.ndarray]):
        nid = self.model.grid.node_id
        pids = hstack_msg([prop.property_id for prop in self.allowed_properties],
                          msg=f'no beam properties for {self.type}')
        pids.sort()
        geom_check(self,
                   missing,
                   node=(nid, self.nodes),
                   property_id=(pids, self.property_id))

    @property
    def max_id(self) -> int:
        return max(self.element_id.max(), self.property_id.max(),
                   self.nodes.max(), self.g0.max())

    def stiffness_info(self) -> np.ndarray:
        """
        [L, rho, A, i1, i2, i12, j, k1, k2, s1, s2, E, G]
        """
        fdtype = self.model.fdtype
        pid = self.property_id
        npid = len(pid)

        area = np.full(npid, np.nan, dtype=fdtype)
        I = np.full((npid, 3), np.nan, dtype=fdtype)
        J = np.full(npid, np.nan, dtype=fdtype)

        k1 = np.full(npid, np.nan, dtype=fdtype)
        k2 = np.full(npid, np.nan, dtype=fdtype)
        s1 = np.full(npid, np.nan, dtype=fdtype)
        s2 = np.full(npid, np.nan, dtype=fdtype)

        E = np.full(npid, np.nan, dtype=fdtype)
        G = np.full(npid, np.nan, dtype=fdtype)
        for prop in self.allowed_properties:
            i_lookup, i_all = searchsorted_filter(prop.property_id, pid, msg='')
            if len(i_lookup) == 0:
                continue
            # we're at least using some properties
            # [area, I, J, k1, k2, s1, s2]
            breakdowni = prop.prop_stiffness_info()
            area[i_lookup] = breakdowni[i_all, 0]
            #print(prop.type, i_lookup, i_all, breakdowni.shape)
            I[i_lookup, :] = breakdowni[i_all, :][:, [1, 2, 3]]
            J[i_lookup] = breakdowni[i_all, 4]

            k1[i_lookup] = breakdowni[i_all, 5]
            k2[i_lookup] = breakdowni[i_all, 6]
            s1[i_lookup] = breakdowni[i_all, 7]
            s2[i_lookup] = breakdowni[i_all, 8]

            mat1 = self.model.mat1.slice_card_by_material_id(prop.material_id)
            E[i_lookup] = mat1.E
            G[i_lookup] = mat1.G
        length = self.length()
        breakdown = np.column_stack([length, area, I, J, k1, k2, s1, s2,
                                     E, G])
        return breakdown

    def write_h5(self, h5file, element_group):
        neid, nnode = self.nodes.shape
        if neid == 0:
            return
        from tables import Int64Col, Float64Col
        h5_dict = {
            'EID': Int64Col(pos=0),  # Signed 64-bit integer
            'PID': Int64Col(pos=1),
            'GA': Int64Col(pos=2),
            'GB': Int64Col(pos=3),
            'SA': Int64Col(pos=4),
            'SB': Int64Col(pos=5),
            'X': Float64Col(shape=(3,), pos=6),
            'G0': Int64Col(pos=7),
            'F': Int64Col(pos=8),
            'PA': Int64Col(pos=9),
            'PB': Int64Col(pos=10),
            'WA': Float64Col(shape=(3,), pos=11),
            'WB': Float64Col(shape=(3,), pos=12),
            'DOMAIN_ID': Int64Col(pos=13),
        }
        table = h5file.create_table(element_group, self.type, h5_dict)
        arr = np.empty(neid, dtype=table.dtype)
        arr["EID"] = self.element_id
        arr["PID"] = self.property_id
        arr["GA"] = self.nodes[:, 0]
        arr["GB"] = self.nodes[:, 1]
        arr["F"] = np.ones(neid)
        arr["SA"] = self.sa
        arr["SB"] = self.sb
        arr["X"] = self.x
        arr["G0"] = self.g0
        arr["PA"] = self.pa
        arr["PB"] = self.pb
        arr["WA"] = self.wa
        arr["WB"] = self.wb
        arr["DOMAIN_ID"] = np.ones(neid, dtype='int64')
        table.append(arr)

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        n = len(self.element_id)
        if n == 0:
            return
        print_card, size = get_print_card_size(size, self.max_id)
        no_sa_sb = bool(np.all(self.sa == 0) and np.all(self.sb == 0))
        if size == 8 and no_sa_sb:
            self.write_file_8(bdf_file, write_card_header=write_card_header)
            return

        if size == 16 and no_sa_sb:
            chunk = 65_536
            no_pa_pb = bool(np.all(self.pa == 0) and np.all(self.pb == 0))
            no_wa_wb = bool(np.all(self.wa == 0.) and np.all(self.wb == 0.))
            no_line2 = no_pa_pb and no_wa_wb
            no_bit = bool(np.all(self.bit == -1))
            all_offt_ggg = bool(np.all(self.offt == 'GGG')) and no_bit
            cbeam_prefix = np.frombuffer(b'CBEAM*', dtype=np.uint8)

            # Line 1: 'CBEAM*  '(8)+eid(16)+pid(16)+ga(16)+gb(16)+'\n'(1) = 73
            # Line 2: '*       '(8)+x1/g0(16)+x2(16)+x3(16)+offt/bit(16)+'\n'(1) = 73 -> 146
            for i0 in range(0, n, chunk):
                i1 = min(i0 + chunk, n)
                m = i1 - i0
                l12 = np.full((m, 146), 32, dtype=np.uint8)
                l12[:, 0:6] = cbeam_prefix
                l12[:, 72] = 10
                l12[:, 73] = 42
                l12[:, 145] = 10
                l12[:, 8:24] = array_int_16_ascii(self.element_id[i0:i1])
                l12[:, 24:40] = array_int_16_ascii(self.property_id[i0:i1])
                l12[:, 40:72] = array_int_16_ascii(self.nodes[i0:i1].ravel()).reshape(m, 32)
                g0_c = self.g0[i0:i1]
                pos_g0 = g0_c > 0
                use_x = ~pos_g0
                if np.any(pos_g0):
                    l12[pos_g0, 81:97] = array_int_16_ascii(g0_c[pos_g0])
                if np.any(use_x):
                    xc = self.x[i0:i1][use_x]
                    fin = ~np.isnan(xc)
                    if np.all(fin):
                        l12[use_x, 81:129] = array_float_16_ascii(xc, is_double=is_double).reshape(-1, 48)
                    elif np.any(fin):
                        nx = int(np.count_nonzero(use_x))
                        xb = np.full((nx, 3, 16), 32, dtype=np.uint8)
                        xb[fin] = array_float_16_ascii(xc[fin], is_double=is_double)
                        l12[use_x, 81:129] = xb.reshape(nx, 48)
                if not all_offt_ggg:
                    offt_c = self.offt[i0:i1]
                    offt_nd = offt_c != 'GGG'
                    if np.any(offt_nd):
                        ot = np.char.rjust(offt_c[offt_nd], 16).astype('S16').view(np.uint8).reshape(-1, 16)
                        l12[offt_nd, 129:145] = np.where(ot == 0, 32, ot)
                    if not no_bit:
                        bit_c = self.bit[i0:i1]
                        ibit = bit_c != -1
                        if np.any(ibit):
                            l12[ibit, 129:145] = array_int_16_ascii(bit_c[ibit])

                if no_line2:
                    bdf_file.write(l12.tobytes().decode('ascii'))
                    continue

                pa_c = self.pa[i0:i1]
                pb_c = self.pb[i0:i1]
                wa_c = self.wa[i0:i1]
                wb_c = self.wb[i0:i1]
                has_l2 = (pa_c != 0) | (pb_c != 0) | np.any(wa_c != 0., axis=1) | np.any(wb_c != 0., axis=1)
                n_l2 = int(np.count_nonzero(has_l2))
                if n_l2 == 0:
                    bdf_file.write(l12.tobytes().decode('ascii'))
                    continue

                l34 = np.full((n_l2, 146), 32, dtype=np.uint8)
                l34[:, 0] = 42
                l34[:, 72] = 10
                l34[:, 73] = 42
                l34[:, 145] = 10
                l34[:, 8:24] = array_int_16_ascii(pa_c[has_l2], default=0)
                l34[:, 24:40] = array_int_16_ascii(pb_c[has_l2], default=0)
                wa_sub = wa_c[has_l2]
                wb_sub = wb_c[has_l2]
                wa_nz = wa_sub != 0.0
                if np.any(wa_nz):
                    wa_buf = np.full((n_l2, 3, 16), 32, dtype=np.uint8)
                    wa_buf[wa_nz] = array_float_16_ascii(wa_sub[wa_nz], is_double=is_double)
                    l34[:, 40:72] = wa_buf[:, 0:2, :].reshape(n_l2, 32)
                    l34[:, 81:97] = wa_buf[:, 2, :]
                wb_nz = wb_sub != 0.0
                if np.any(wb_nz):
                    wb_buf = np.full((n_l2, 3, 16), 32, dtype=np.uint8)
                    wb_buf[wb_nz] = array_float_16_ascii(wb_sub[wb_nz], is_double=is_double)
                    l34[:, 97:145] = wb_buf.reshape(n_l2, 48)

                if n_l2 == m:
                    buf4 = np.empty((m, 292), dtype=np.uint8)
                    buf4[:, :146] = l12
                    buf4[:, 146:] = l34
                    bdf_file.write(buf4.tobytes().decode('ascii'))
                else:
                    splits = np.flatnonzero(has_l2[1:] != has_l2[:-1]) + 1
                    starts = np.concatenate(([0], splits))
                    ends = np.concatenate((splits, [m]))
                    parts = []
                    l2_pos = 0
                    for s_i, e_i in zip(starts.tolist(), ends.tolist()):
                        if has_l2[s_i]:
                            k = e_i - s_i
                            pair = np.empty((k, 292), dtype=np.uint8)
                            pair[:, :146] = l12[s_i:e_i]
                            pair[:, 146:] = l34[l2_pos:l2_pos + k]
                            parts.append(pair.tobytes())
                            l2_pos += k
                        else:
                            parts.append(l12[s_i:e_i].tobytes())
                    bdf_file.write(b''.join(parts).decode('ascii'))
            return

        element_ids = array_str(self.element_id, size=size)
        property_ids = array_str(self.property_id, size=size)
        nodes_ = array_str(self.nodes, size=size)
        offts = array_default_str(self.offt, default='GGG', size=size)
        bits = array_str(self.bit, size=size)
        ibit = (self.bit != -1)
        offts[ibit] = bits[ibit]
        pas = array_default_int(self.pa, default=0, size=size)
        pbs = array_default_int(self.pb, default=0, size=size)
        was = array_default_float(self.wa, default=0, size=size, is_double=False)
        wbs = array_default_float(self.wb, default=0, size=size, is_double=False)
        sas = array_default_int(self.sa, default=0, size=size)
        sbs = array_default_int(self.sb, default=0, size=size)
        for eid, pid, nodes, g0, x, is_g0, offt, pa, pb, wa, wb, sa, sb in zip_longest(
            element_ids, property_ids, nodes_,
            self.g0, self.x, self.is_g0, offts,
            pas, pbs, was, wbs, sas, sbs):

            n1, n2 = nodes
            w1a, w2a, w3a = wa
            w1b, w2b, w3b = wb
            if is_g0:
                x1 = g0
                x2 = ''
                x3 = ''
            else:
                x1, x2, x3 = x # self.get_x_g0_defaults()

            # offt doesn't exist in NX nastran
            #offt = set_blank_if_default(offt, 'GGG')

            list_fields = ['CBEAM', eid, pid, n1, n2,
                           x1, x2, x3, offt, pa, pb, w1a, w2a, w3a, w1b, w2b, w3b,
                           sa, sb]
            bdf_file.write(print_card(list_fields))
        return

    @parse_check
    def write_file_8(self, bdf_file: TextIOLike,
                     write_card_header: bool=False) -> None:
        n = len(self.element_id)
        if n == 0:
            return
        if self.max_id >= 100_000_000:
            self.write_file(bdf_file, size=16, write_card_header=write_card_header)
            return

        no_sa_sb = bool(np.all(self.sa == 0) and np.all(self.sb == 0))
        if not no_sa_sb:
            self.write_file(bdf_file, size=8, write_card_header=write_card_header)
            return

        no_pa_pb = bool(np.all(self.pa == 0) and np.all(self.pb == 0))
        no_wa_wb = bool(np.all(self.wa == 0.) and np.all(self.wb == 0.))
        no_line2 = no_pa_pb and no_wa_wb
        all_g0 = bool(np.all(self.g0 > 0))
        no_bit = bool(np.all(self.bit == -1))
        all_offt_ggg = bool(np.all(self.offt == 'GGG')) and no_bit
        chunk = 65_536
        cbeam_prefix = np.frombuffer(b'CBEAM', dtype=np.uint8)

        if no_line2:
            if not all_offt_ggg:
                width = 73
            elif all_g0:
                width = 49
            else:
                width = 65
            line_buf = np.full((min(n, chunk), width), 32, dtype=np.uint8)
            line_buf[:, 0:5] = cbeam_prefix
            line_buf[:, width - 1] = 10
            for i0 in range(0, n, chunk):
                i1 = min(i0 + chunk, n)
                m = i1 - i0
                lb = line_buf[:m]
                lb[:, 8:16] = array_int_8_ascii(self.element_id[i0:i1])
                lb[:, 16:24] = array_int_8_ascii(self.property_id[i0:i1])
                lb[:, 24:40] = array_int_8_ascii(self.nodes[i0:i1].ravel()).reshape(m, 16)
                g0_c = self.g0[i0:i1]
                if all_g0:
                    lb[:, 40:48] = array_int_8_ascii(g0_c)
                else:
                    lb[:, 40:64] = 32
                    pos_g0 = g0_c > 0
                    use_x = ~pos_g0
                    if np.any(pos_g0):
                        lb[pos_g0, 40:48] = array_int_8_ascii(g0_c[pos_g0])
                    if np.any(use_x):
                        xc = self.x[i0:i1][use_x]
                        fin = ~np.isnan(xc)
                        if np.all(fin):
                            lb[use_x, 40:64] = array_float_8_ascii(xc).reshape(-1, 24)
                        elif np.any(fin):
                            nx = int(np.count_nonzero(use_x))
                            xb = np.full((nx, 3, 8), 32, dtype=np.uint8)
                            xb[fin] = array_float_8_ascii(xc[fin])
                            lb[use_x, 40:64] = xb.reshape(nx, 24)
                if not all_offt_ggg:
                    lb[:, 64:72] = 32
                    offt_c = self.offt[i0:i1]
                    offt_nd = offt_c != 'GGG'
                    if np.any(offt_nd):
                        ot = np.char.rjust(offt_c[offt_nd], 8).astype('S8').view(np.uint8).reshape(-1, 8)
                        lb[offt_nd, 64:72] = np.where(ot == 0, 32, ot)
                    if not no_bit:
                        bit_c = self.bit[i0:i1]
                        ibit = bit_c != -1
                        if np.any(ibit):
                            lb[ibit, 64:72] = array_int_8_ascii(bit_c[ibit])
                bdf_file.write(lb.tobytes().decode('ascii'))
            return

        # Multiline-capable path (some elements have pa, pb, wa, or wb)
        for i0 in range(0, n, chunk):
            i1 = min(i0 + chunk, n)
            m = i1 - i0
            line1 = np.full((m, 73), 32, dtype=np.uint8)
            line1[:, 0:5] = cbeam_prefix
            line1[:, 8:16] = array_int_8_ascii(self.element_id[i0:i1])
            line1[:, 16:24] = array_int_8_ascii(self.property_id[i0:i1])
            line1[:, 24:40] = array_int_8_ascii(self.nodes[i0:i1].ravel()).reshape(m, 16)
            g0_c = self.g0[i0:i1]
            if all_g0:
                line1[:, 40:48] = array_int_8_ascii(g0_c)
            else:
                pos_g0 = g0_c > 0
                use_x = ~pos_g0
                if np.any(pos_g0):
                    line1[pos_g0, 40:48] = array_int_8_ascii(g0_c[pos_g0])
                if np.any(use_x):
                    xc = self.x[i0:i1][use_x]
                    fin = ~np.isnan(xc)
                    if np.all(fin):
                        line1[use_x, 40:64] = array_float_8_ascii(xc).reshape(-1, 24)
                    elif np.any(fin):
                        nx = int(np.count_nonzero(use_x))
                        xb = np.full((nx, 3, 8), 32, dtype=np.uint8)
                        xb[fin] = array_float_8_ascii(xc[fin])
                        line1[use_x, 40:64] = xb.reshape(nx, 24)
            if not all_offt_ggg:
                offt_c = self.offt[i0:i1]
                offt_nd = offt_c != 'GGG'
                if np.any(offt_nd):
                    ot = np.char.rjust(offt_c[offt_nd], 8).astype('S8').view(np.uint8).reshape(-1, 8)
                    line1[offt_nd, 64:72] = np.where(ot == 0, 32, ot)
                if not no_bit:
                    bit_c = self.bit[i0:i1]
                    ibit = bit_c != -1
                    if np.any(ibit):
                        line1[ibit, 64:72] = array_int_8_ascii(bit_c[ibit])
            line1[:, 72] = 10

            pa_c = self.pa[i0:i1]
            pb_c = self.pb[i0:i1]
            wa_c = self.wa[i0:i1]
            wb_c = self.wb[i0:i1]
            has_l2 = (pa_c != 0) | (pb_c != 0) | np.any(wa_c != 0., axis=1) | np.any(wb_c != 0., axis=1)
            n_l2 = int(np.count_nonzero(has_l2))
            if n_l2 == 0:
                bdf_file.write(line1.tobytes().decode('ascii'))
                continue

            line2 = np.full((n_l2, 73), 32, dtype=np.uint8)
            line2[:, 8:16] = array_int_8_ascii(pa_c[has_l2], default=0)
            line2[:, 16:24] = array_int_8_ascii(pb_c[has_l2], default=0)
            wa_sub = wa_c[has_l2]
            wb_sub = wb_c[has_l2]
            wa_nz = wa_sub != 0.0
            if np.any(wa_nz):
                wa_buf = np.full((n_l2, 3, 8), 32, dtype=np.uint8)
                wa_buf[wa_nz] = array_float_8_ascii(wa_sub[wa_nz])
                line2[:, 24:48] = wa_buf.reshape(n_l2, 24)
            wb_nz = wb_sub != 0.0
            if np.any(wb_nz):
                wb_buf = np.full((n_l2, 3, 8), 32, dtype=np.uint8)
                wb_buf[wb_nz] = array_float_8_ascii(wb_sub[wb_nz])
                line2[:, 48:72] = wb_buf.reshape(n_l2, 24)
            line2[:, 72] = 10

            if n_l2 == m:
                buf2 = np.empty((m, 146), dtype=np.uint8)
                buf2[:, :73] = line1
                buf2[:, 73:] = line2
                bdf_file.write(buf2.tobytes().decode('ascii'))
            else:
                splits = np.flatnonzero(has_l2[1:] != has_l2[:-1]) + 1
                starts = np.concatenate(([0], splits))
                ends = np.concatenate((splits, [m]))
                parts = []
                l2_pos = 0
                for s_i, e_i in zip(starts.tolist(), ends.tolist()):
                    if has_l2[s_i]:
                        k = e_i - s_i
                        pair = np.empty((k, 146), dtype=np.uint8)
                        pair[:, :73] = line1[s_i:e_i]
                        pair[:, 73:] = line2[l2_pos:l2_pos + k]
                        parts.append(pair.tobytes())
                        l2_pos += k
                    else:
                        parts.append(line1[s_i:e_i].tobytes())
                bdf_file.write(b''.join(parts).decode('ascii'))

    @property
    def is_x(self) -> np.ndarray:
        return self.g0 == 0

    @property
    def is_g0(self) -> np.ndarray:
        return ~self.is_x

    @property
    def all_properties(self) -> list[PBEAM | PBEAML | PBCOMP]:
        model = self.model
        return [model.pbeam, model.pbeaml, model.pbcomp]

    @property
    def allowed_properties(self) -> list[PBEAM | PBEAML | PBCOMP]:
        all_properties = self.all_properties
        props = [prop for prop in all_properties if prop.n > 0]
        assert len(props) > 0, f'{self.type}: all_props={all_properties}'
        return props

    def mass_material_id(self) -> np.ndarray:
        material_id = basic_mass_material_id(
            self.property_id, self.allowed_properties, 'CBEAM')
        return material_id

    def mass(self) -> np.ndarray:
        #pid = self.property_id
        mass_per_length = line_pid_mass_per_length(self.property_id, self.allowed_properties)
        length = self.offset_length()
        mass = mass_per_length * length
        return mass

    def offset_length(self) -> np.ndarray:
        """Length between the offset ends (GA + WA, GB + WB), as Nastran uses it."""
        p1, p2 = get_offset_end_points(self)
        return np.linalg.norm(p2 - p1, axis=1)

    def line_vector_length(self) -> tuple[np.ndarray, np.ndarray]:
        line_vector, length = line_vector_length(self.model, self.nodes)
        return line_vector, length

    def length(self) -> np.ndarray:
        nid = self.model.grid.node_id
        n = len(nid)
        if not (n > 0 and nid[0] == 1 and nid[-1] == n and
                self.nodes.size > 0 and self.nodes.min() >= 1 and self.nodes.max() <= n):
            idx = np.searchsorted(nid, self.nodes)
            missing_mask = (idx >= n) | (nid[np.minimum(idx, max(n - 1, 0))] != self.nodes)
            if np.any(missing_mask):
                raise RuntimeError(np.unique(self.nodes[missing_mask]))
        length = line_length(self.model, self.nodes)
        inan = np.isnan(length)
        if np.any(inan):
            msg = 'CBEAM has nan length\n'
            msg += f'eids={self.element_id[inan]}\n'
            msg += f'nid1={self.nodes[inan,0]}\n'
            msg += f'nid2={self.nodes[inan,1]}\n'
            raise RuntimeError(msg)
        return length

    def centroid(self) -> np.ndarray:
        centroid = line_centroid(self.model, self.nodes)
        return centroid

    def e_g_nu(self) -> np.ndarray:
        e_g_nu = e_g_nu_from_property_id(self.property_id, self.allowed_properties)
        return e_g_nu

    def inertia(self) -> np.ndarray:
        inertia = inertia_from_property_id(self.property_id,
                                           self.allowed_properties)
        return inertia

    def k(self) -> np.ndarray:
        k1_k2 = k_from_property_id(self.property_id,
                                   self.allowed_properties)
        return k1_k2

    def get_bar_vector(self, xyz1: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        offt_vector = split_offt_vector(self.offt)[0]
        v, cd = get_bar_vector(self, xyz1, is_rotate_x=(offt_vector == 'G'))
        return v, cd

    def get_xyz(self) -> tuple[np.ndarray, np.ndarray]:
        grid = self.model.grid
        xyz = grid.xyz_cid0()
        inode = _fast_node_index(grid.node_id, self.nodes)
        xyz1 = xyz[inode[:, 0], :]
        xyz2 = xyz[inode[:, 1], :]
        return xyz1, xyz2

    def get_axes(self, xyz1: np.ndarray, xyz2: np.ndarray,
                 ) -> tuple[np.ndarray, np.ndarray, np.ndarray,
                            np.ndarray, np.ndarray, np.ndarray]:
        log = self.model.log
        coords = self.model.coord

        neids = xyz1.shape[0]
        i = xyz2 - xyz1
        ihat_norm = _row_norm(i)
        assert len(ihat_norm) == neids
        if neids > 0 and ihat_norm.min() == 0.:
            msg = 'xyz1=%s xyz2=%s\n%s' % (xyz1, xyz2, self)
            log.error(msg)
            raise ValueError(msg)
        ihat = i / ihat_norm[:, np.newaxis]

        offt_vector, offt_end_a, offt_end_b = split_offt_vector(self.offt)
        is_rotate_v_g = (offt_vector == 'G')
        is_rotate_wa_g = (offt_end_a == 'G')
        is_rotate_wb_g = (offt_end_b == 'G')
        is_rotate_wa_o = (offt_end_a == 'O')
        is_rotate_wb_o = (offt_end_b == 'O')

        msg = ''
        for idx, offt_vectori in enumerate(np.unique(offt_vector)):
            if offt_vectori not in 'GB':
                msg += f'OFFT field[0]={offt_vectori} and must be G/B; offt={self.offt[idx]}\n'
        for idx, offt_end_ai in enumerate(np.unique(offt_end_a)):
            if offt_end_ai not in 'GBO':
                msg += f'OFFT field[1]={offt_end_ai} and must be G/B/O; offt={self.offt[idx]}\n'
        for idx, offt_end_bi in enumerate(np.unique(offt_end_b)):
            if offt_end_bi not in 'GBO':
                msg += f'OFFT field[2]={offt_end_bi} and must be G/B/O; offt={self.offt[idx]}\n'
        if msg:
            log.error(msg)
            raise ValueError(msg)

        # v is rotated from the GA CD frame (OFFT[0]='G') in get_bar_vector
        v, cd = get_bar_vector(self, xyz1, is_rotate_x=is_rotate_v_g)
        cd1 = cd[:, 0]
        cd2 = cd[:, 1]

        if np.isnan(v).any():
            raise RuntimeError(f'v = {v}')

        vnorm = _row_norm(v)
        vhat = v / vnorm[:, np.newaxis]
        z = np.cross(ihat, vhat)  # k
        norm_z = _row_norm(z)
        zhat = z / norm_z[:, np.newaxis]
        yhat = np.cross(zhat, ihat)  # j

        if np.isnan(yhat).any():
            norm_yhat = _row_norm(yhat)
            self.model.log.error(f'norm_yhat = {norm_yhat}')

        has_wa_o = bool(np.any(is_rotate_wa_o))
        has_wb_o = bool(np.any(is_rotate_wb_o))
        xform_offset = np.dstack([ihat, yhat, zhat]) if (has_wa_o or has_wb_o) else None

        # rotate wa (offset at end A)
        wa = self.wa.copy()
        if np.any(is_rotate_wa_g):
            icd1_vector = is_rotate_wa_g & (cd1 != 0)
            if np.any(icd1_vector):
                wa[icd1_vector, :] = coords.transform_cd_vector_to_global(
                    wa[icd1_vector, :], cd1[icd1_vector], xyz1[icd1_vector, :])
        if has_wa_o:
            wa[is_rotate_wa_o, :] = np.einsum(
                'ni,nij->nj', wa[is_rotate_wa_o, :], xform_offset[is_rotate_wa_o, :, :])
        assert not np.isnan(wa).any(), wa

        # rotate wb (offset at end B)
        wb = self.wb.copy()
        if np.any(is_rotate_wb_g):
            icd2_vector = is_rotate_wb_g & (cd2 != 0)
            if np.any(icd2_vector):
                wb[icd2_vector, :] = coords.transform_cd_vector_to_global(
                    wb[icd2_vector, :], cd2[icd2_vector], xyz2[icd2_vector, :])
        if has_wb_o:
            wb[is_rotate_wb_o, :] = np.einsum(
                'ni,nij->nj', wb[is_rotate_wb_o, :], xform_offset[is_rotate_wb_o, :, :])
        assert not np.isnan(wb).any(), wb

        return v, ihat, yhat, zhat, wa, wb

    #def check_missing_ids(self, property_id: np.ndarray):
        #missing_coords = np.setdiff1d(coord_id, self.coord_id)
        #if len(missing_coords):
            #raise RuntimeError(f'coords={missing_coords} not found in {self.coord_id}')

    def center_of_mass(self) -> np.ndarray:
        #self.check_missing(self.property_id)
        fdtype = self.model.fdtype
        log = self.model.log

        xyz1, xyz2 = self.get_xyz()
        neids = xyz1.shape[0]
        centroid = (xyz1 + xyz2) / 2.
        assert centroid.shape[0] == self.nodes.shape[0]
        assert not np.isnan(np.max(xyz1)), xyz1
        assert not np.isnan(np.max(xyz2)), xyz2

        v, ihat, jhat, khat, wa, wb = self.get_axes(xyz1, xyz2)

        # we finally have the nodal coordaintes!!!! :)
        p1 = xyz1 + wa
        p2 = xyz2 + wb
        # the structural mass is between the offset ends, not the grids
        centroid = (p1 + p2) / 2.
        # ----------------------------------
        # now some mass properties :(
        mass_per_length = np.full(neids, np.nan, dtype=fdtype)
        nsm_per_length = np.full(neids, np.nan, dtype=fdtype)
        nsm_centroid = np.full((neids, 3), np.nan, dtype=fdtype)

        #log.debug(f'property_id = {self.property_id}')
        for prop in self.allowed_properties:
            pids_common = np.intersect1d(prop.property_id, self.property_id)
            #ind = prop.property_id[ipid]
            if len(pids_common) == 0:
                log.debug(f'  skipping {prop.type}; pids={prop.property_id}')
                continue

            if 0:
                ipid = np.searchsorted(prop.property_id, self.property_id)
                ipid = ipid[ipid < len(prop.property_id)]
                if len(ipid) == 0:
                    log.warning(f'skipping {prop.type}; pids={prop.property_id}')
                    continue
                is_valid = (prop.property_id[ipid] == self.property_id)
                ipid = ipid[is_valid]
            else:
                ipid = np.array([i for i, pid  in enumerate(self.property_id)
                                 if pid in prop.property_id])
                if len(ipid) == 0:
                    log.warning(f'skipping {prop.type}; pids={prop.property_id}')
                    continue

            prop2 = prop.slice_card_by_property_id(pids_common)
            log.info(f'running...{prop.type}: pids={prop.property_id}')
            if prop.type == 'PBEAM':
                #ipid = prop.index(self.property_id)
                #ipid = np.array([pid for pid in self.property_id
                                 #if pid in pids_common])
                #ipid = prop.index(pids_common, assume_sorted=True,
                                  #inverse=False)
                #ipidrev = prop.index(pids_common, assume_sorted=True,
                                     #inverse=True)
                #prop2 = prop.slice_card_by_id(ipid)
                m1a = prop2.m1a
                m1b = prop2.m1b
                m2a = prop2.m2a
                m2b = prop2.m2b
                #rho = prop2.rho()

                # we don't call the MassPerLength method so we can put the NSM centroid
                # on a different axis (the PBEAM is weird)
                mass_per_lengths_, nsm_per_lengths_ = prop2.rhoarea_nsm()

                #ipidrev2 = np.zeros(neids, )
                for jpid, pid, mpl, nsmpl in zip(count(), pids_common,
                                                 mass_per_lengths_, nsm_per_lengths_):
                    iipid = np.where(self.property_id == pid)[0]
                    if len(iipid) == 0:
                        log.warning(f'  skipping {prop.type}; pid={pid}')
                        continue
                    #ipidrev2.append(_pid)
                    #log.debug(f'iipid = {iipid}')

                    nsm_n1 = (p1[iipid, :] + jhat[iipid, :] * m1a[jpid] + khat[iipid, :] * m2a[jpid])
                    nsm_n2 = (p2[iipid, :] + jhat[iipid, :] * m1b[jpid] + khat[iipid, :] * m2b[jpid])

                    #log.debug(f'  jhat={jhat}')
                    #log.debug(f'  khat={khat}')
                    #log.debug(f'  m1a={m1a}')
                    #log.debug(f'  m2a={m2a}')
                    #log.debug(f'  m1b={m1b}')
                    #log.debug(f'  m2b={m2b}')

                    #print("nsm_per_length=%s" % nsm_per_length)
                    #log.debug('  nsm_n1=%s' % nsm_n1)
                    #log.debug('  nsm_n2=%s' % nsm_n2)
                    nsm_centroid[iipid] = (nsm_n1 + nsm_n2) / 2.
                    mass_per_length[iipid] = mpl
                    nsm_per_length[iipid] = nsmpl
                    #nsm_centroid[iipid] = 0.

                #if nsm != 0.:
                    #p1_nsm = p1 + prop.ma
                    #p2_nsm = p2 + prop.mb
            elif prop.type == 'PBEAML':
                prop2 = prop.slice_card_by_property_id(pids_common)
                mass_per_lengths_ = prop2.mass_per_length()
                for jpid, pid, mpl in zip(count(), pids_common, mass_per_lengths_):
                    iipid = np.where(self.property_id == pid)[0]
                    if len(iipid) == 0:
                        log.warning(f'  skipping {prop.type}; pid={pid}')
                        continue
                    mass_per_length[iipid] = mpl

                    #mass_per_length = prop.MassPerLength() # includes simplified nsm
                    nsm_centroid[iipid, :] = (p1[iipid, :] + p2[iipid, :]) / 2.

                    # mass_per_length already includes nsm
                    nsm_per_length[iipid] = 0.

                #print('mass_per_lengths=%s nsm_per_lengths=%s' % (
                    #mass_per_lengths, nsm_per_lengths))
                #print('mass_per_length=%s nsm_per_length=%s' % (
                    #mass_per_length, nsm_per_length))
            elif prop.type == 'PBCOMP':
                prop2 = prop.slice_card_by_property_id(pids_common)
                mass_per_lengths_ = prop2.mass_per_length()
                m1s = prop2.m1
                m2s = prop2.m2
                for jpid, pid, mpl, m1, m2 in zip(count(), pids_common,
                                                  mass_per_lengths_, m1s, m2s):
                    iipid = np.where(self.property_id == pid)[0]
                    if len(iipid) == 0:
                        log.warning(f'  skipping {prop.type}; pid={pid}')
                        continue
                    mass_per_length[iipid] = mpl

                    # already accounted for in mass_per_length
                    nsm_per_length[iipid] = 0.0

                    nsm_n1 = (p1[iipid, :] + jhat[iipid, :] * m1 + khat[jpid, :] * m2)
                    nsm_n2 = (p2[iipid, :] + jhat[iipid, :] * m1 + khat[jpid, :] * m2)
                    nsm_centroid[iipid, :] = (nsm_n1 + nsm_n2) / 2.
            #elif prop.type == 'PBMSECT':
                #continue
                #mass_per_length = prop.MassPerLength()
                #m = mass_per_length * length
                #nsm = prop.nsm
            elif prop.type == 'PBMSECT':
                raise RuntimeError(prop)
                #mass_per_length = 0.  ## TODO: fix me
                #nsm_per_length = prop.nsm
                #nsm_centroid = (p1 + p2) / 2.
            else:
                raise NotImplementedError(prop.type)

            assert isinstance(mass_per_length, np.ndarray), mass_per_length
            assert isinstance(nsm_per_length, np.ndarray), nsm_per_length
            assert nsm_centroid.shape == (self.n, 3), nsm_centroid.shape

        if np.isnan(nsm_centroid.max()):
            inan = np.isnan(nsm_centroid.max(axis=1))
            assert len(inan) == len(self.element_id)
            #eid = self.element_id[inan]
            pid = self.property_id[inan]
            upid = np.unique(pid)
            #eid_pid = np.column_stack([eid, pid])
            #'[eid,pid]={eid_pid}\n'
            raise RuntimeError(f'nan nsm_centroids for upids={upid}')

        assert not np.isnan(mass_per_length.max()), mass_per_length
        assert not np.isnan(nsm_per_length.max()), nsm_per_length
        total_mass = mass_per_length + nsm_per_length

        assert centroid.shape == (self.n, 3), centroid.shape
        if np.abs(total_mass).sum() == 0.0:
            return centroid

        inotfinite = ~np.isfinite(total_mass)
        if inotfinite.sum():
            bad_eids = element_id[inotfinite]
            bad_mass = total_mass[inotfinite]
            self.model.log.debug(f'bad mass: eids={bad_eids}; total_mass={bad_mass}')
        center_of_mass = (centroid * mass_per_length[:, np.newaxis] + nsm_centroid * nsm_per_length[:, np.newaxis]) / total_mass[:, np.newaxis]
        assert not np.isnan(center_of_mass.max()), center_of_mass
        assert mass_per_length.shape == (self.n, ), mass_per_length.shape
        assert nsm_per_length.shape == (self.n, ), nsm_per_length.shape
        assert total_mass.shape == (self.n, ), total_mass.shape
        assert nsm_centroid.shape == (self.n, 3), nsm_centroid.shape
        assert center_of_mass.shape == (self.n, 3), center_of_mass.shape
        return center_of_mass
        #return self.centroid()

    def area(self) -> np.ndarray:
        pid = self.property_id
        area = np.full(len(pid), np.nan, dtype=self.model.fdtype)
        log = self.model.log
        for prop in self.allowed_properties:
            i_lookup, i_all = searchsorted_filter(prop.property_id, pid, msg='')
            if len(i_lookup) == 0:
                continue
            # we're at least using some properties
            areai = prop.area()
            area_all = areai[i_all]
            inan = np.isnan(area_all)
            if np.any(inan):
                msg = f'{prop.type} has nan area for property_ids={prop.property_id[inan]}\n'
                log.warning(msg)

            area[i_lookup] = areai[i_all]

        inan = np.isnan(area)
        if np.any(inan):
            msg = 'CBEAM has nan area\n'
            msg += f'eids={self.element_id[inan]}\n'
            msg += f'pid={self.property_id[inan]}\n'
            msg += f'all_properties={self.all_properties}'
            #msg += f'As={self.nodes[inan]}\n'
            self.model.log.error(msg)
            if not self.model.allow_nan_area:
                raise RuntimeError(msg)
        return area

    def volume(self) -> np.ndarray:
        A = self.area()
        L = self.length()
        return A * L

    @property
    def is_offt(self) -> np.ndarray:
        is_offt = (self.bit == -1)
        return is_offt

    @property
    def is_bit(self) -> np.ndarray:
        return not self.is_offt


class PBEAM(Property):
    """
    Defines the properties of a beam element (CBEAM entry). This element may be
    used to model tapered beams.


    +-------+-------+-------+-------+-------+-------+--------+-------+--------+
    | PBEAM |  PID  |  MID  | A(A)  | I1(A) | I2(A) | I12(A) | J(A)  | NSM(A) |
    +-------+-------+-------+-------+-------+-------+--------+-------+--------+
    |       | C1(A) | C2(A) | D1(A) | D2(A) | E1(A) | E2(A)  | F1(A) | F2(A)  |
    +-------+-------+-------+-------+-------+-------+--------+-------+--------+

    The next two continuations are repeated for each intermediate station as
    described in Remark 5. and SO and X/XB must be specified.

    +----+------+----+----+----+-----+----+-----+
    | SO | X/XB | A  | I1 | I2 | I12 | J  | NSM |
    +----+------+----+----+----+-----+----+-----+
    | C1 |  C2  | D1 | D2 | E1 | E2  | F1 | F2  |
    +----+------+----+----+----+-----+----+-----+

    The last two continuations are:
    +-------+-------+-------+-------+--------+--------+-------+-------+
    |   K1  |   K2  |   S1  |   S2  | NSI(A) | NSI(B) | CW(A) | CW(B) |
    +-------+-------+-------+-------+--------+--------+-------+-------+
    | M1(A) | M2(A) | M1(B) | M2(B) | N1(A)  | N2(A)  | N1(B) | N2(B) |
    +-------+-------+-------+-------+--------+--------+-------+-------+
    """
    _show_attributes = [
        'property_id', 'material_id', 'nstation',
        's1', 's2', 'k1', 'k2', 'nsia', 'nsib', 'cwa', 'cwb',
        'm1a', 'm2a', 'm1b', 'm2b', 'n1a', 'n2a', 'n1b', 'n2b',
        'xxb', 'so', 'A', 'J', 'I1', 'I2', 'I12', 'nsm',
    ]
    _skip_equal_check = ['allowed_materials']
    @Property.clear_check
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.property_id: np.ndarray = np.array([], dtype='int32')
        self.material_id: np.ndarray = np.array([], dtype='int32')
        self.nstation = np.array([], dtype='int32')

        self.s1 = np.array([], dtype=fdtype)
        self.s2 = np.array([], dtype=fdtype)
        self.k1 = np.array([], dtype=fdtype)
        self.k2 = np.array([], dtype=fdtype)

        self.nsia = np.array([], dtype=fdtype)
        self.nsib = np.array([], dtype=fdtype)
        self.cwa = np.array([], dtype=fdtype)
        self.cwb = np.array([], dtype=fdtype)

        self.m1a = np.array([], dtype=fdtype)
        self.m2a = np.array([], dtype=fdtype)
        self.m1b = np.array([], dtype=fdtype)
        self.m2b = np.array([], dtype=fdtype)
        self.n1a = np.array([], dtype=fdtype)
        self.n2a = np.array([], dtype=fdtype)
        self.n1b = np.array([], dtype=fdtype)
        self.n2b = np.array([], dtype=fdtype)

        self.xxb = np.array([], dtype=fdtype)
        self.so = np.array([], dtype='|U4')
        self.A = np.array([], dtype=fdtype)
        self.J = np.array([], dtype=fdtype)
        self.I1 = np.array([], dtype=fdtype)
        self.I2 = np.array([], dtype=fdtype)
        self.I12 = np.array([], dtype=fdtype)
        self.nsm = np.array([], dtype=fdtype)

        self.c1 = np.array([], dtype=fdtype)
        self.c2 = np.array([], dtype=fdtype)
        self.d1 = np.array([], dtype=fdtype)
        self.d2 = np.array([], dtype=fdtype)
        self.e1 = np.array([], dtype=fdtype)
        self.e2 = np.array([], dtype=fdtype)
        self.f1 = np.array([], dtype=fdtype)
        self.f2 = np.array([], dtype=fdtype)

    def add(self, pid, mid, xxb, so, area, i1, i2, i12, j, nsm=None,
            c1=None, c2=None, d1=None, d2=None,
            e1=None, e2=None, f1=None, f2=None,
            k1=1., k2=1., s1=0., s2=0.,
            nsia=0., nsib=None, cwa=0., cwb=None,
            m1a=0., m2a=0., m1b=None, m2b=None,
            n1a=0., n2a=0., n1b=None, n2b=None,
            ifile: int=0, comment: str='') -> int:
        self.cards.append((pid, mid,
                           xxb, so, area, j, i1, i2, i12, nsm,
                           c1, c2, d1, d2, e1, e2, f1, f2,
                           s1, s2, k1, k2,
                           nsia, nsib, cwa, cwb,
                           m1a, m2a, m1b, m2b, n1a, n2a, n1b, n2b,
                           ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        pid = integer(card, 1, 'property_id')
        mid = integer(card, 2, 'material_id')

        area0 = double(card, 3, 'Area')
        i1a  = double_or_blank(card, 4, 'I1',  default=0.0)
        i2a  = double_or_blank(card, 5, 'I2',  default=0.0)
        i12a = double_or_blank(card, 6, 'I12', default=0.0)
        ja   = double_or_blank(card, 7, 'J',   default=0.0)
        nsma = double_or_blank(card, 8, 'nsm', default=0.0)
        area = [area0]
        i1 = [i1a]
        i2 = [i2a]
        i12 = [i12a]
        j = [ja]
        nsm = [nsma]

        assert area[0] >= 0., 'PBEAM pid=%s area=%s' % (pid, area)
        assert i1[0] >= 0., 'PBEAM pid=%s i1=%s' % (pid, i1)
        assert i2[0] >= 0., 'PBEAM pid=%s i2=%s' % (pid, i2)

        # we'll do a check for warping later; cwa/cwb -> j > 0.0
        assert j[0] >= 0., 'PBEAM pid=%s j=%s' % (pid, j)

        if i1a * i2a - i12a ** 2 <= 0.:
            msg = 'I1 * I2 - I12^2=0 and must be greater than 0.0 at End A\n'
            msg += 'i1=%s i2=%s i12=%s i1*i2-i12^2=%s'  % (i1a, i2a, i12a, i1a*i2a-i12a**2)
            raise ValueError(msg)

        # TODO: can you have a single lined PBEAM...I think so...
        # the second line is blank, so all values would be None (End A)
        # the NO xxb would be implicitly defined as 1.0
        # the End B values would try to use End A values, but because they're not set,
        # the defaults would get applied
        # the final 2 lines will default
        # finally, there would be no output at End A, but there would be output at End A.
        ifield = 9
        field9 = double_string_or_blank(card, 9, 'field9', default=0.0)
        if isinstance(field9, float):
            # C/D/E/F
            c1a = double_or_blank(card, 9,  'c1', default=0.0)
            c2a = double_or_blank(card, 10, 'c2', default=0.0)
            d1a = double_or_blank(card, 11, 'd1', default=0.0)
            d2a = double_or_blank(card, 12, 'd2', default=0.0)
            e1a = double_or_blank(card, 13, 'e1', default=0.0)
            e2a = double_or_blank(card, 14, 'e2', default=0.0)
            f1a = double_or_blank(card, 15, 'f1', default=0.0)
            f2a = double_or_blank(card, 16, 'f2', default=0.0)
            c1 = [c1a]
            c2 = [c2a]
            d1 = [d1a]
            d2 = [d2a]
            e1 = [e1a]
            e2 = [e2a]
            f1 = [f1a]
            f2 = [f2a]
            so = ['YES']
            ifield += 8 # 9 + 8 = 17
        else:
            c1a = c2a = d1a = d2a = e1a = e2a = f1a = f2a = 0.0
            c1 = [None]
            c2 = [None]
            d1 = [None]
            d2 = [None]
            e1 = [None]
            e2 = [None]
            f1 = [None]
            f2 = [None]
            so = ['NO']
            if field9 not in ['YES', 'YESA', 'NO']:
                msg = ('field9=%r on the PBEAM pid=%s must be [YES, YESA, NO] '
                       'because C/D/E/F at A is not specified' % field9)
                raise ValueError(field9)
        xxb = [0.]

        # --------------------------------------------------------
        irow = 0
        nrows_max = 10
        for irow in range(nrows_max):
            nrepeated = irow + 1
            SOi_k1 = double_string_or_blank(card, ifield, 'SO_%d/K1' % nrepeated)
            if isinstance(SOi_k1, float) or SOi_k1 is None:
                # we found K1
                break
            else:
                soi = string(card, ifield, 'SO%i' % nrepeated)
                xxbi = double(card, ifield + 1, 'x/xb%i' % nrepeated)
                if xxbi == 1.0:
                    # these have already been checked such that they're greater than 0
                    # so when we interpolate, our values will be correct
                    areai = double_or_blank(card, ifield + 2, 'Area%d' % nrepeated, default=area0)
                    i1i   = double_or_blank(card, ifield + 3, 'I1 %d'  % nrepeated, default=i1a)
                    i2i   = double_or_blank(card, ifield + 4, 'I2 %d'  % nrepeated, default=i2a)
                    i12i  = double_or_blank(card, ifield + 5, 'I12 %d' % nrepeated, default=i12a)
                    ji    = double_or_blank(card, ifield + 6, 'J%i' % nrepeated, ja)
                    nsmi  = double_or_blank(card, ifield + 7, 'nsm%i' % nrepeated, nsma)

                    assert areai >= 0., areai
                    assert i1i >= 0., i1i
                    assert i2i >= 0., i2i
                    assert ji >= 0., ji

                    # we'll do a check for warping later; cwa/cwb -> j > 0.0
                    #assert j[-1] >= 0., j
                    if i1i * i2i - i12i ** 2 <= 0.:
                        msg = 'I1 * I2 - I12^2=0 and must be greater than 0.0 at End B\n'
                        msg += 'xxb=1.0 i1=%s i2=%s i12=%s'  % (i1i, i2i, i12i)
                        raise ValueError(msg)
                else:
                    ## 0.0 < x/xb < 1.0
                    # we'll go through and do linear interpolation afterwards
                    areai = double_or_blank(card, ifield + 2, 'Area%d' % nrepeated, default=np.nan)
                    i1i   = double_or_blank(card, ifield + 3, 'I1 %d'  % nrepeated, default=np.nan)
                    i2i   = double_or_blank(card, ifield + 4, 'I2 %d'  % nrepeated, default=np.nan)
                    i12i  = double_or_blank(card, ifield + 5, 'I12 %d' % nrepeated, default=np.nan)
                    ji    = double_or_blank(card, ifield + 6, 'J%d'    % nrepeated, default=np.nan)
                    nsmi  = double_or_blank(card, ifield + 7, 'nsm%d'  % nrepeated, default=np.nan)
                    #assert areai >= 0., areai
                    #assert i1i >= 0., i1i
                    #assert i2i >= 0., i2i

                so.append(soi)
                xxb.append(xxbi)
                area.append(areai)
                i1.append(i1i)
                i2.append(i2i)
                i12.append(i12i)
                j.append(ji)
                nsm.append(nsmi)

                if soi == 'YES':
                    c1i = double_or_blank(card, ifield + 8,  'c1 %d' % nrepeated, default=np.nan)
                    c2i = double_or_blank(card, ifield + 9,  'c2 %d' % nrepeated, default=np.nan)
                    d1i = double_or_blank(card, ifield + 10, 'd1 %d' % nrepeated, default=np.nan)
                    d2i = double_or_blank(card, ifield + 11, 'd2 %d' % nrepeated, default=np.nan)
                    e1i = double_or_blank(card, ifield + 12, 'e1 %d' % nrepeated, default=np.nan)
                    e2i = double_or_blank(card, ifield + 13, 'e2 %d' % nrepeated, default=np.nan)
                    f1i = double_or_blank(card, ifield + 14, 'f1 %d' % nrepeated, default=np.nan)
                    f2i = double_or_blank(card, ifield + 15, 'f2 %d' % nrepeated, default=np.nan)
                    ifield += 16
                elif soi == 'YESA':
                    c1i = c1a
                    c2i = c2a
                    d1i = d1a
                    d2i = d2a
                    e1i = e1a
                    e2i = e2a
                    f1i = f1a
                    f2i = f2a
                    ifield += 8
                elif soi == 'NO':
                    c1i = None
                    c2i = None
                    d1i = None
                    d2i = None
                    e1i = None
                    e2i = None
                    f1i = None
                    f2i = None
                    ifield += 8
                else:
                    raise RuntimeError(f'PBEAM: pid={pid} so={soi!r} and not [YES, YESA, NO]')
                c1.append(c1i)
                c2.append(c2i)
                d1.append(d1i)
                d2.append(d2i)
                e1.append(e1i)
                e2.append(e2i)
                f1.append(f1i)
                f2.append(f2i)
        if irow != 0:
            assert min(xxb) == 0.0, 'pid=%s x/xb=%s' % (pid, xxb)
            assert max(xxb) == 1.0, 'pid=%s x/xb=%s' % (pid, xxb)
            assert len(xxb) == len(np.unique(xxb)), xxb

        # calculate:
        #    k1, k2, s1, s2
        #    m1a, m2a, n1a, n2a, etc.

        # footer fields
        #: Shear stiffness factor K in K*A*G for plane 1.
        k1 = double_or_blank(card, ifield, 'k1', default=1.0)
        #: Shear stiffness factor K in K*A*G for plane 2.
        k2 = double_or_blank(card, ifield + 1, 'k2', default=1.0)

        #: Shear relief coefficient due to taper for plane 1.
        s1 = double_or_blank(card, ifield + 2, 's1', default=0.0)
        #: Shear relief coefficient due to taper for plane 2.
        s2 = double_or_blank(card, ifield + 3, 's2', default=0.0)

        #: non structural mass moment of inertia per unit length
        #: about nsm center of gravity at Point A.
        nsia = double_or_blank(card, ifield + 4, 'nsia', default=0.0)
        #: non structural mass moment of inertia per unit length
        #: about nsm center of gravity at Point B.
        nsib = double_or_blank(card, ifield + 5, 'nsib', default=nsia)

        #: warping coefficient for end A.
        cwa = double_or_blank(card, ifield + 6, 'cwa', default=0.0)
        #: warping coefficient for end B.
        cwb = double_or_blank(card, ifield + 7, 'cwb', default=cwa)

        #: y coordinate of center of gravity of
        #: nonstructural mass for end A.
        m1a = double_or_blank(card, ifield + 8, 'm1a', default=0.0)
        #: z coordinate of center of gravity of
        #: nonstructural mass for end A.
        m2a = double_or_blank(card, ifield + 9, 'm2a', default=0.0)

        #: y coordinate of center of gravity of
        #: nonstructural mass for end B.
        m1b = double_or_blank(card, ifield + 10, 'm1b', default=m1a)
        #: z coordinate of center of gravity of
        #: nonstructural mass for end B.
        m2b = double_or_blank(card, ifield + 11, 'm2b', default=m2a)

        #: y coordinate of neutral axis for end A.
        n1a = double_or_blank(card, ifield + 12, 'n1a', default=0.0)
        #: z coordinate of neutral axis for end A.
        n2a = double_or_blank(card, ifield + 13, 'n2a', default=0.0)


        #: y coordinate of neutral axis for end B.
        n1b = double_or_blank(card, ifield + 14, 'n1a', default=n1a)
        #: z coordinate of neutral axis for end B.
        n2b = double_or_blank(card, ifield + 15, 'n2b', default=n2a)


        ifield += 16
        if len(card) > ifield:
            msg = 'len(card)=%s is too long; max=%s\n' % (len(card), ifield)
            msg += 'You probably have a empty line after the YESA/NO line.\n'
            msg += 'The next line must have K1.\n'
            msg += 'pid = %s\n' % pid
            msg += 'mid = %s\n' % mid
            msg += 's0 = %s\n' % so
            msg += 'xxb = %s\n' % xxb

            msg += 'A = %s\n' % area
            msg += 'i1 = %s\n' % i1
            msg += 'i2 = %s\n' % i2
            msg += 'i12 = %s\n' % i12
            msg += 'j = %s\n' % j
            msg += 'nsm = %s\n\n' % nsm

            msg += 'c1 = %s\n' % c1
            msg += 'c2 = %s\n' % c2
            msg += 'd1 = %s\n' % d1
            msg += 'd2 = %s\n' % d2
            msg += 'e1 = %s\n' % e1
            msg += 'e2 = %s\n' % e2
            msg += 'f1 = %s\n' % f1
            msg += 'f2 = %s\n\n' % f2

            msg += 'k1 = %s\n' % k1
            msg += 'k2 = %s\n' % k2
            msg += 's1 = %s\n' % s1
            msg += 's2 = %s\n' % s2
            msg += 'nsia = %s\n' % nsia
            msg += 'nsib = %s\n\n' % nsib

            msg += 'cwa = %s\n' % cwa
            msg += 'cwb = %s\n' % cwb
            msg += 'm1a = %s\n' % m1a
            msg += 'm2a = %s\n' % m2a
            msg += 'mb1 = %s\n' % m1b
            msg += 'm2b = %s\n' % m2b
            msg += 'n1a = %s\n' % n1a
            msg += 'n2a = %s\n' % n2a
            msg += 'n1b = %s\n' % n1b
            msg += 'n2b = %s\n' % n2b
            raise RuntimeError(msg)


        # ------------------------------
        # we now need to sort the xxb values
        out = _sort_pbeam(
            pid, xxb, so, area, i1, i2, i12, j, nsm,
            c1, c2, d1, d2, e1, e2, f1, f2)
        xxb, so, area, i1, i2, i12, j, nsm, c1, c2, d1, d2, e1, e2, f1, f2 = out

        # fill in any values of 0.0 on area, i1, ..., with the linearly interpolated value
        out = _interpolate_pbeam_sections(
            pid, xxb, so, area, i1, i2, i12, j, nsm,
            c1, c2, d1, d2, e1, e2, f1, f2,)
        xxb, so, area, i1, i2, i12, j, nsm, c1, c2, d1, d2, e1, e2, f1, f2 = out

        if cwa or cwb:  # if either is non-zero
            for i, xxbi, ji in zip(count(), xxb, j):
                if ji < 0.:
                    msg = 'Warping Check Error; j[%i] must be greater than 0.0' % i
                    msg += '  cwa=%s cwb=%s\n' % (cwa, cwb)
                    msg += '  i=%s xxb=%s j=%s; j[%i]=%s\n' % (i, xxbi, j, i, ji)
                    raise ValueError(msg)

        assert nsm is not None, nsm
        self.cards.append((pid, mid,
                           xxb, so, area, j, i1, i2, i12, nsm,
                           c1, c2, d1, d2, e1, e2, f1, f2,
                           s1, s2, k1, k2,
                           nsia, nsib, cwa, cwb,
                           m1a, m2a, m1b, m2b, n1a, n2a, n1b, n2b,
                           ifile, comment))
        self.n += 1
        return self.n - 1

    @Property.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        property_id = np.zeros(ncards, dtype=idtype)
        material_id = np.zeros(ncards, dtype=idtype)
        xxb_list = []
        so_list = []
        A_list = []
        J_list = []
        I1_list = []
        I2_list = []
        I12_list = []
        nsm_list = []
        c1_list = []
        c2_list = []
        d1_list = []
        d2_list = []
        e1_list = []
        e2_list = []
        f1_list = []
        f2_list = []
        nstation = np.zeros(ncards, dtype='int32')

        s1 = np.zeros(ncards, dtype=fdtype)
        s2 = np.zeros(ncards, dtype=fdtype)
        k1 = np.zeros(ncards, dtype=fdtype)
        k2 = np.zeros(ncards, dtype=fdtype)

        nsia = np.zeros(ncards, dtype=fdtype)
        nsib = np.zeros(ncards, dtype=fdtype)
        cwa = np.zeros(ncards, dtype=fdtype)
        cwb = np.zeros(ncards, dtype=fdtype)

        m1a = np.zeros(ncards, dtype=fdtype)
        m2a = np.zeros(ncards, dtype=fdtype)
        m1b = np.zeros(ncards, dtype=fdtype)
        m2b = np.zeros(ncards, dtype=fdtype)
        n1a = np.zeros(ncards, dtype=fdtype)
        n2a = np.zeros(ncards, dtype=fdtype)
        n1b = np.zeros(ncards, dtype=fdtype)
        n2b = np.zeros(ncards, dtype=fdtype)
        comment = {}
        for icard, card in enumerate(self.cards):
            (pid, mid,
             xxbi, soi, areai, ji, i1i, i2i, i12i, nsmi,
             c1i, c2i, d1i, d2i, e1i, e2i, f1i, f2i,
             s1i, s2i, k1i, k2i,
             nsiai, nsibi, cwai, cwbi,
             m1ai, m2ai, m1bi, m2bi,
             n1ai, n2ai, n1bi, n2bi,
             ifilei, commenti) = card
            # nstations = len(xxbi)
            nstations = len(areai)
            # print(f'nstations = {nstations}')
            # if areai is None:
            #     areai = np.zeros(nstations)
            nstationi = len(xxbi)
            if soi is None:
                soi = np.full(nstations, 'YES')
            elif isinstance(soi, str):
                soi = np.full(nstations, soi)
            elif isinstance(soi, (list, tuple, np.ndarray)):
                soi = np.asarray(soi)
            else:  # pragma: no cover
                raise TypeError(f'soi={soi} type={type(soi)}')
            ji = listify(ji, nstations)
            i1i = listify(i1i, nstations)
            i2i = listify(i2i, nstations)
            i12i = listify(i12i, nstations)
            nsmi = listify(nsmi, nstations)
            c1i = listify(c1i, nstations)
            c2i = listify(c2i, nstations)
            d1i = listify(d1i, nstations)
            d2i = listify(d2i, nstations)
            e1i = listify(e1i, nstations)
            e2i = listify(e2i, nstations)
            f1i = listify(f1i, nstations)
            f2i = listify(f2i, nstations)
            d2i = listify(d2i, nstations)

            if m1ai is None:
                m1ai = 0.0
            if m2ai is None:
                m2ai = 0.0

            if m1bi is None:
                m1bi = m1ai
            if m2bi is None:
                m2bi = m2ai

            if n1ai is None:
                n1ai = 0.0
            if n2ai is None:
                n2ai = 0.0

            if n1bi is None:
                n1bi = n1ai
            if n2bi is None:
                n2bi = n2ai

            ifile[icard] = ifilei
            if commenti:
                comment[pid] = commenti
            property_id[icard] = pid
            material_id[icard] = mid
            nstation[icard] = nstationi

            s1[icard] = s1i
            s2[icard] = s2i
            k1[icard] = k1i
            k2[icard] = k2i

            # print(xxbi, soi, areai)
            xxb_list.extend(xxbi)
            so_list.extend(soi)
            A_list.extend(areai)
            J_list.extend(ji)
            I1_list.extend(i1i)
            I2_list.extend(i2i)
            I12_list.extend(i12i)
            nsm_list.extend(nsmi)

            c1_list.extend(c1i)
            c2_list.extend(c2i)
            d1_list.extend(d1i)
            d2_list.extend(d2i)
            e1_list.extend(e1i)
            e2_list.extend(e2i)
            f1_list.extend(f1i)
            f2_list.extend(f2i)

            nsia[icard] = nsiai
            nsib[icard] = nsibi
            cwa[icard] = cwai
            cwb[icard] = cwbi

            m1a[icard] = m1ai
            m2a[icard] = m2ai
            m1b[icard] = m1bi
            m2b[icard] = m2bi
            n1a[icard] = n1ai
            n2a[icard] = n2ai
            n1b[icard] = n1bi
            n2b[icard] = n2bi

            #self.area[istation0:istation1] = area
            #return PBEAM(
                #pid, mid, xxb, so, area, i1, i2, i12, j, nsm,
                #c1, c2, d1, d2, e1, e2, f1, f2,
                #k1, k2, s1, s2,
                #nsia, nsib, cwa, cwb, m1a,
                #m2a, m1b, m2b, n1a, n2a, n1b, n2b,
                #comment=comment)
        xxb = np.array(xxb_list, dtype=fdtype)
        so = np.array(so_list, dtype='|U4')
        A = np.array(A_list, dtype=fdtype)
        J = np.array(J_list, dtype=fdtype)
        I1 = np.array(I1_list, dtype=fdtype)
        I2 = np.array(I2_list, dtype=fdtype)
        I12 = np.array(I12_list, dtype=fdtype)
        nsm = np.array(nsm_list, dtype=fdtype)

        c1 = np.array(c1_list, dtype=fdtype)
        c2 = np.array(c2_list, dtype=fdtype)
        d1 = np.array(d1_list, dtype=fdtype)
        d2 = np.array(d2_list, dtype=fdtype)
        e1 = np.array(e1_list, dtype=fdtype)
        e2 = np.array(e2_list, dtype=fdtype)
        f1 = np.array(f1_list, dtype=fdtype)
        f2 = np.array(f2_list, dtype=fdtype)
        self._save(property_id, material_id,
                   nstation, xxb, so,
                   A, J, I1, I2, I12, nsm,
                   c1, c2, d1, d2, e1, e2, f1, f2,
                   s1, s2, k1, k2,
                   nsia, nsib, cwa, cwb,
                   m1a, m2a, m1b, m2b,
                   n1a, n2a, n1b, n2b, ifile=ifile)
        self.sort()

    def _save(self, property_id, material_id,
              nstation, xxb, so,
              A, J, I1, I2, I12, nsm,
              c1, c2, d1, d2, e1, e2, f1, f2,
              s1, s2, k1, k2,
              nsia, nsib, cwa, cwb,
              m1a, m2a, m1b, m2b,
              n1a, n2a, n1b, n2b, ifile=None, comment=None) -> None:
        ncards = len(property_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        save_ifile_comment(self, ifile, comment)

        if len(self.property_id) == 0:
            property_id = np.hstack([self.property_id, property_id])
            material_id = np.hstack([self.material_id, material_id])
            nstation = np.hstack([self.nstation, nstation])
            xxb = np.hstack([self.xxb, xxb])
            so = np.hstack([self.so, so])
            A = np.hstack([self.A, A])
            J = np.hstack([self.J, J])
            I1 = np.hstack([self.I1, I1])
            I2 = np.hstack([self.I2, I2])
            I12 = np.hstack([self.I12, I12])

            nsm = np.hstack([self.nsm, nsm])
            c1 = np.hstack([self.c1, c1])
            c2 = np.hstack([self.c2, c2])
            d1 = np.hstack([self.c1, d1])
            d2 = np.hstack([self.c2, d2])
            e1 = np.hstack([self.c1, e1])
            e2 = np.hstack([self.c2, e2])
            f1 = np.hstack([self.c1, f1])
            f2 = np.hstack([self.c2, f2])

            k1 = np.hstack([self.k1, k1])
            k2 = np.hstack([self.k2, k2])

            s1 = np.hstack([self.s1, s1])
            s2 = np.hstack([self.s2, s2])

            nsia = np.hstack([self.nsia, nsia])
            nsib = np.hstack([self.nsib, nsib])

            cwa = np.hstack([self.cwa, cwa])
            cwb = np.hstack([self.cwb, cwb])
            m1a = np.hstack([self.m1a, m1a])
            m2a = np.hstack([self.m2a, m2a])
            m1b = np.hstack([self.m1b, m1b])
            m2b = np.hstack([self.m2b, m2b])
            n1a = np.hstack([self.n1a, n1a])
            n2a = np.hstack([self.n2a, n2a])
            n1b = np.hstack([self.n1b, n1b])
            n2b = np.hstack([self.n2b, n2b])

        self.property_id = property_id
        self.material_id = material_id

        self.nstation = nstation
        self.xxb = xxb
        self.so = so
        self.A = A
        self.J = J
        self.I1 = I1
        self.I2 = I2
        self.I12 = I12
        self._nsm = nsm

        self.c1 = c1
        self.c2 = c2
        self.d1 = d1
        self.d2 = d2
        self.e1 = e1
        self.e2 = e2
        self.f1 = f1
        self.f2 = f2

        self.s1 = s1
        self.s2 = s2
        self.k1 = k1
        self.k2 = k2

        self.nsia = nsia
        self.nsib = nsib
        self.cwa = cwa
        self.cwb = cwb
        self.m1a = m1a
        self.m2a = m2a
        self.m1b = m1b
        self.m2b = m2b
        self.n1a = n1a
        self.n2a = n2a
        self.n1b = n1b
        self.n2b = n2b
        self.n = len(property_id)

    def cdef(self) -> np.ndarray:
        cdef = np.column_stack([
            self.c1, self.c2, self.d1, self.d2,
            self.e1, self.e2, self.f1, self.f2])
        return cdef

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['material_id'].append(self.material_id)

    def convert(self, xyz_scale: float=1.0,
                area_scale: float=1.0,
                area_inertia_scale:float=1.0,
                nsm_per_length_scale: float=1.0, **kwargs):
        # easy
        #self.xxb # percent of length
        self.A *= area_scale
        self.J *= area_inertia_scale
        self.I1 *= area_inertia_scale
        self.I2 *= area_inertia_scale
        self.I12 *= area_inertia_scale

        self.c1 *= xyz_scale
        self.c2 *= xyz_scale
        self.d1 *= xyz_scale
        self.d2 *= xyz_scale
        self.e1 *= xyz_scale
        self.e2 *= xyz_scale
        self.f1 *= xyz_scale
        self.f2 *= xyz_scale
        self._nsm *= nsm_per_length_scale

        # ???
        self.m1a *= xyz_scale
        self.m1b *= xyz_scale
        self.n2a *= xyz_scale
        self.n2b *= xyz_scale

        #self.k1 = k1
        #self.k2 = k2

        #self.nsia = nsia
        #self.nsib = nsib
        #self.cwa = cwa
        #self.cwb = cwb

    def __apply_slice__(self, prop: PBEAM, i: np.ndarray) -> None:
        prop.ifile = self.ifile[i]
        prop.property_id = self.property_id[i]
        prop.material_id = self.material_id[i]

        prop.s1 = self.s1[i]
        prop.s2 = self.s2[i]
        prop.k1 = self.k1[i]
        prop.k2 = self.k2[i]

        prop.nsia = self.nsia[i]
        prop.nsib = self.nsib[i]
        prop.cwa = self.cwa[i]
        prop.cwb = self.cwb[i]
        prop.m1a = self.m1a[i]
        prop.m2a = self.m2a[i]
        prop.m1b = self.m1b[i]
        prop.m2b = self.m2b[i]
        prop.n1a = self.n1a[i]
        prop.n2a = self.n2a[i]
        prop.n1b = self.n1b[i]
        prop.n2b = self.n2b[i]

        istation = self.istation
        prop.xxb = hslice_by_idim(i, istation, self.xxb)
        prop.so = hslice_by_idim(i, istation, self.so)
        prop.A = hslice_by_idim(i, istation, self.A)
        prop.J = hslice_by_idim(i, istation, self.J)
        prop.I1 = hslice_by_idim(i, istation, self.I1)
        prop.I2 = hslice_by_idim(i, istation, self.I2)
        prop.I12 = hslice_by_idim(i, istation, self.I12)
        prop._nsm = hslice_by_idim(i, istation, self._nsm)

        prop.c1 = hslice_by_idim(i, istation, self.c1)
        prop.c2 = hslice_by_idim(i, istation, self.c2)
        prop.d1 = hslice_by_idim(i, istation, self.d1)
        prop.d2 = hslice_by_idim(i, istation, self.d2)
        prop.e1 = hslice_by_idim(i, istation, self.e1)
        prop.e2 = hslice_by_idim(i, istation, self.e2)
        prop.f1 = hslice_by_idim(i, istation, self.f1)
        prop.f2 = hslice_by_idim(i, istation, self.f2)

        prop.k1 = self.k1[i]
        prop.k2 = self.k2[i]
        prop.s1 = self.s1[i]
        prop.s2 = self.s2[i]

        prop.nsia = self.nsia[i]
        prop.nsib = self.nsib[i]
        prop.cwa = self.cwa[i]
        prop.cwb = self.cwb[i]
        prop.m1a = self.m1a[i]
        prop.m2a = self.m2a[i]
        prop.m1b = self.m1b[i]
        prop.m2b = self.m2b[i]
        prop.n1a = self.n1a[i]
        prop.n2a = self.n2a[i]
        prop.n1b = self.n1b[i]
        prop.n2b = self.n2b[i]

        prop.nstation = self.nstation[i]
        prop.n = len(i)

    def geom_check(self, missing: dict[str, np.ndarray]):
        materials = self.allowed_materials
        mids = hstack_msg([prop.material_id for prop in materials],
                          msg=f'no materials for {self.type}; {self.all_materials}')
        mids = np.unique(mids)
        geom_check(self,
                   missing,
                   material_id=(mids, self.material_id))

    @property
    def all_materials(self) -> list[MAT1]:
        if self.model.is_thermal:
            materials = [self.model.mat4, self.model.mat5]
        else:
            materials = [self.model.mat1]
        return materials

    @property
    def allowed_materials(self) -> list[MAT1]:
        all_materials = self.all_materials
        materials = [mat for mat in all_materials if mat.n > 0]
        assert len(materials) > 0, f'{self.type}: all_allowed_materials={all_materials}\nall_materials={self.model.material_cards}'
        return materials

    def rho(self) -> np.ndarray:
        rho = get_density_from_material(self.material_id, self.allowed_materials)
        return rho

    def mass_per_length(self) -> np.ndarray:
        nproperties = len(self.property_id)
        rho = self.rho()
        mass_per_length = np.zeros(nproperties, dtype=self.model.fdtype)
        if rho.max() == 0. and rho.min() == 0. and self._nsm.max() == 0. and self._nsm.min() == 0.:
            return mass_per_length

        for i, rhoi, istation in zip(count(), rho, self.istation):
            istation0, istation1 = istation
            assert istation1 > istation0
            xxb = self.xxb[istation0:istation1]
            area = self.A[istation0:istation1]
            nsm = self._nsm[istation0:istation1]
            mass_per_lengths = rhoi * area + nsm
            mass_per_lengthi = integrate_positive_unit_line(xxb, mass_per_lengths)
            mass_per_length[i] = mass_per_lengthi

        assert len(mass_per_length) == nproperties
        return mass_per_length

    def rhoarea_nsm(self) -> tuple[np.ndarray, np.ndarray]:
        fdtype = self.model.fdtype
        nproperties = len(self.property_id)
        rho = self.rho()

        nsm_per_length = np.zeros(nproperties, dtype=fdtype)
        rho_area = np.zeros(nproperties, dtype=fdtype)
        if rho.max() == 0. and rho.min() == 0. and self._nsm.max() == 0. and self._nsm.min() == 0.:
            return rho_area, nsm_per_length

        #assert len(rho) == len(self.A)
        assert len(rho) == len(nsm_per_length)
        for i, istation in zip(count(), self.istation):
            istation0, istation1 = istation
            assert istation1 > istation0
            areai = self.A[istation0:istation1]
            xxbi = self.xxb[istation0:istation1]
            nsmi = self._nsm[istation0:istation1]
            nsm_per_length[i] = integrate_positive_unit_line(xxbi, nsmi)

            rho_areas = rho[i] * areai # + nsmi
            #mass_per_lengths = rho[i] * areai + nsmi
            rho_area[i] = integrate_positive_unit_line(xxbi, rho_areas)
            #mass_per_length[i] = integrate_positive_unit_line(xxbi, mass_per_lengths)
            #rho_area[i] = mass_per_lengthi

        assert len(nsm_per_length) == nproperties
        return rho_area, nsm_per_length

    @property
    def max_id(self) -> int:
        return max(self.property_id.max(),
                   self.material_id.max(),
                   self.s1.max(), self.s2.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        n = len(self.property_id)
        if n == 0:
            return
        print_card, size = get_print_card_size(size, self.max_id)

        # Fast vectorized path for uniform 2-station PBEAM cards
        if not self.write_default_fields and bool(np.all(self.nstation == 2)):
            xxb2 = self.xxb.reshape(n, 2)
            station_arrs = (
                self.A, self.J, self.I1, self.I2, self.I12, self._nsm,
                self.c1, self.c2, self.d1, self.d2, self.e1, self.e2, self.f1, self.f2,
            )
            all_uniform = (
                bool(np.all(xxb2[:, 0] == 0.0)) and
                bool(np.all(xxb2[:, 1] == 1.0)) and
                all(bool(np.all(a.reshape(n, 2)[:, 0] == a.reshape(n, 2)[:, 1])) for a in station_arrs)
            )
            if all_uniform:
                A0 = self.A.reshape(n, 2)[:, 0]
                I10 = self.I1.reshape(n, 2)[:, 0]
                I20 = self.I2.reshape(n, 2)[:, 0]
                I120 = self.I12.reshape(n, 2)[:, 0]
                J0 = self.J.reshape(n, 2)[:, 0]
                nsm0 = self._nsm.reshape(n, 2)[:, 0]
                cdef0 = np.column_stack([
                    self.c1.reshape(n, 2)[:, 0], self.c2.reshape(n, 2)[:, 0],
                    self.d1.reshape(n, 2)[:, 0], self.d2.reshape(n, 2)[:, 0],
                    self.e1.reshape(n, 2)[:, 0], self.e2.reshape(n, 2)[:, 0],
                    self.f1.reshape(n, 2)[:, 0], self.f2.reshape(n, 2)[:, 0],
                ])
                no_cdef = bool(np.all(cdef0 == 0.0))
                no_footer1 = (
                    bool(np.all(self.k1 == 1.0)) and bool(np.all(self.k2 == 1.0)) and
                    bool(np.all(self.s1 == 0.0)) and bool(np.all(self.s2 == 0.0)) and
                    bool(np.all(self.nsia == 0.0)) and bool(np.all(self.nsib == self.nsia)) and
                    bool(np.all(self.cwa == 0.0)) and bool(np.all(self.cwb == self.cwa))
                )
                no_footer2 = (
                    bool(np.all(self.m1a == 0.0)) and bool(np.all(self.m2a == 0.0)) and
                    bool(np.all(self.m1b == self.m1a)) and bool(np.all(self.m2b == self.m2a)) and
                    bool(np.all(self.n1a == 0.0)) and bool(np.all(self.n2a == 0.0)) and
                    bool(np.all(self.n1b == self.n1a)) and bool(np.all(self.n2b == self.n2a))
                )
                chunk = 65_536
                if size == 8:
                    nlines = 1 if (no_cdef and no_footer1 and no_footer2) else (
                        2 if (no_footer1 and no_footer2) else (3 if no_footer2 else 4))
                    width = 73 * nlines
                    line_buf = np.full((min(n, chunk), width), 32, dtype=np.uint8)
                    line_buf[:, 0:5] = np.frombuffer(b'PBEAM', dtype=np.uint8)
                    for li in range(nlines):
                        line_buf[:, 73 * li + 72] = 10
                    for i0 in range(0, n, chunk):
                        i1 = min(i0 + chunk, n)
                        m = i1 - i0
                        lb = line_buf[:m]
                        lb[:, 8:16] = array_int_8_ascii(self.property_id[i0:i1])
                        lb[:, 16:24] = array_int_8_ascii(self.material_id[i0:i1])
                        lb[:, 24:32] = array_float_8_ascii(A0[i0:i1])
                        lb[:, 32:72] = 32
                        for col, arr in ((32, I10[i0:i1]), (40, I20[i0:i1]),
                                         (48, I120[i0:i1]), (56, J0[i0:i1]),
                                         (64, nsm0[i0:i1])):
                            nz = arr != 0.0
                            if np.any(nz):
                                lb[nz, col:col + 8] = array_float_8_ascii(arr[nz])
                        if nlines >= 2:
                            lb[:, 81:145] = 32
                            if not no_cdef:
                                cc = cdef0[i0:i1]
                                nz = cc != 0.0
                                if np.any(nz):
                                    buf = np.full((m, 8, 8), 32, dtype=np.uint8)
                                    buf[nz] = array_float_8_ascii(cc[nz])
                                    lb[:, 81:145] = buf.reshape(m, 64)
                        if nlines >= 3:
                            lb[:, 154:218] = 32
                            if not no_footer1:
                                for col, arr, ref in (
                                    (154, self.k1[i0:i1], 1.0), (162, self.k2[i0:i1], 1.0),
                                    (170, self.s1[i0:i1], 0.0), (178, self.s2[i0:i1], 0.0),
                                    (186, self.nsia[i0:i1], 0.0), (194, self.nsib[i0:i1], self.nsia[i0:i1]),
                                    (202, self.cwa[i0:i1], 0.0), (210, self.cwb[i0:i1], self.cwa[i0:i1]),
                                ):
                                    nz = arr != ref
                                    if np.any(nz):
                                        lb[nz, col:col + 8] = array_float_8_ascii(arr[nz])
                        if nlines >= 4:
                            lb[:, 227:291] = 32
                            for col, arr, ref in (
                                (227, self.m1a[i0:i1], 0.0), (235, self.m2a[i0:i1], 0.0),
                                (243, self.m1b[i0:i1], self.m1a[i0:i1]), (251, self.m2b[i0:i1], self.m2a[i0:i1]),
                                (259, self.n1a[i0:i1], 0.0), (267, self.n2a[i0:i1], 0.0),
                                (275, self.n1b[i0:i1], self.n1a[i0:i1]), (283, self.n2b[i0:i1], self.n2a[i0:i1]),
                            ):
                                nz = arr != ref
                                if np.any(nz):
                                    lb[nz, col:col + 8] = array_float_8_ascii(arr[nz])
                        bdf_file.write(lb.tobytes().decode('ascii'))
                else:
                    is_double_flag = (is_double is True)
                    npairs = 1 if (no_cdef and no_footer1 and no_footer2) else (
                        2 if (no_footer1 and no_footer2) else (3 if no_footer2 else 4))
                    only_k_footer1 = (
                        npairs == 3 and
                        bool(np.all(self.s1 == 0.0)) and bool(np.all(self.s2 == 0.0)) and
                        bool(np.all(self.nsia == 0.0)) and bool(np.all(self.nsib == self.nsia)) and
                        bool(np.all(self.cwa == 0.0)) and bool(np.all(self.cwb == self.cwa))
                    )
                    if only_k_footer1:
                        # 4 full lines (292) + '*       '+k1+k2+'\n' (41) + '*\n' (2) = 335
                        width = 335
                        line_buf = np.full((min(n, chunk), width), 32, dtype=np.uint8)
                        line_buf[:, 0:6] = np.frombuffer(b'PBEAM*', dtype=np.uint8)
                        for li in range(4):
                            if li > 0:
                                line_buf[:, 73 * li] = 42
                            line_buf[:, 73 * li + 72] = 10
                        line_buf[:, 292] = 42
                        line_buf[:, 332] = 10
                        line_buf[:, 333] = 42
                        line_buf[:, 334] = 10
                    else:
                        nlines = 2 * npairs
                        width = 73 * nlines
                        line_buf = np.full((min(n, chunk), width), 32, dtype=np.uint8)
                        line_buf[:, 0:6] = np.frombuffer(b'PBEAM*', dtype=np.uint8)
                        for li in range(nlines):
                            if li > 0:
                                line_buf[:, 73 * li] = 42
                            line_buf[:, 73 * li + 72] = 10
                    for i0 in range(0, n, chunk):
                        i1 = min(i0 + chunk, n)
                        m = i1 - i0
                        lb = line_buf[:m]
                        lb[:, 8:24] = array_int_16_ascii(self.property_id[i0:i1])
                        lb[:, 24:40] = array_int_16_ascii(self.material_id[i0:i1])
                        lb[:, 40:56] = array_float_16_ascii(A0[i0:i1], is_double=is_double_flag)
                        lb[:, 56:72] = 32
                        lb[:, 81:145] = 32
                        for col, arr in ((56, I10[i0:i1]), (81, I20[i0:i1]),
                                         (97, I120[i0:i1]), (113, J0[i0:i1]),
                                         (129, nsm0[i0:i1])):
                            nz = arr != 0.0
                            if np.any(nz):
                                lb[nz, col:col + 16] = array_float_16_ascii(arr[nz], is_double=is_double_flag)
                        if npairs >= 2:
                            lb[:, 154:218] = 32
                            lb[:, 227:291] = 32
                            if not no_cdef:
                                cc = cdef0[i0:i1]
                                nz = cc != 0.0
                                if np.any(nz):
                                    buf = np.full((m, 8, 16), 32, dtype=np.uint8)
                                    buf[nz] = array_float_16_ascii(cc[nz], is_double=is_double_flag)
                                    lb[:, 154:218] = buf[:, 0:4, :].reshape(m, 64)
                                    lb[:, 227:291] = buf[:, 4:8, :].reshape(m, 64)
                        if only_k_footer1:
                            lb[:, 300:332] = 32
                            for col, arr, ref in ((300, self.k1[i0:i1], 1.0), (316, self.k2[i0:i1], 1.0)):
                                nz = arr != ref
                                if np.any(nz):
                                    lb[nz, col:col + 16] = array_float_16_ascii(arr[nz], is_double=is_double_flag)
                        elif npairs >= 3:
                            lb[:, 300:364] = 32
                            lb[:, 373:437] = 32
                            if not no_footer1:
                                for col, arr, ref in (
                                    (300, self.k1[i0:i1], 1.0), (316, self.k2[i0:i1], 1.0),
                                    (332, self.s1[i0:i1], 0.0), (348, self.s2[i0:i1], 0.0),
                                    (373, self.nsia[i0:i1], 0.0), (389, self.nsib[i0:i1], self.nsia[i0:i1]),
                                    (405, self.cwa[i0:i1], 0.0), (421, self.cwb[i0:i1], self.cwa[i0:i1]),
                                ):
                                    nz = arr != ref
                                    if np.any(nz):
                                        lb[nz, col:col + 16] = array_float_16_ascii(arr[nz], is_double=is_double_flag)
                        if npairs >= 4:
                            lb[:, 446:510] = 32
                            lb[:, 519:583] = 32
                            for col, arr, ref in (
                                (446, self.m1a[i0:i1], 0.0), (462, self.m2a[i0:i1], 0.0),
                                (478, self.m1b[i0:i1], self.m1a[i0:i1]), (494, self.m2b[i0:i1], self.m2a[i0:i1]),
                                (519, self.n1a[i0:i1], 0.0), (535, self.n2a[i0:i1], 0.0),
                                (551, self.n1b[i0:i1], self.n1a[i0:i1]), (567, self.n2b[i0:i1], self.n2a[i0:i1]),
                            ):
                                nz = arr != ref
                                if np.any(nz):
                                    lb[nz, col:col + 16] = array_float_16_ascii(arr[nz], is_double=is_double_flag)
                        bdf_file.write(lb.tobytes().decode('ascii'))
                return

        property_ids = array_str(self.property_id, size=size)
        material_ids = array_str(self.material_id, size=size)
        for pid, mid, (istation0, istation1), nstation, \
            s1, s2, k1, k2, \
            nsia, nsib, cwa, cwb, \
            m1a, m2a, m1b, m2b, \
            n1a, n2a, n1b, n2b in zip_longest(property_ids, material_ids,
                                      self.istation, self.nstation,
                                      self.s1, self.s2, self.k1, self.k2,
                                      self.nsia, self.nsib, self.cwa, self.cwb,
                                      self.m1a, self.m2a, self.m1b, self.m2b,
                                      self.n1a, self.n2a, self.n1b, self.n2b,):

            xxb_ = self.xxb[istation0:istation1]
            so_ = self.so[istation0:istation1].tolist()  # need to fix the type
            A_ = self.A[istation0:istation1]
            j_ = self.J[istation0:istation1]
            i1_ = self.I1[istation0:istation1]
            i2_ = self.I2[istation0:istation1]
            i12_ = self.I12[istation0:istation1]
            nsm_ = self._nsm[istation0:istation1]
            c1_ = self.c1[istation0:istation1]
            c2_ = self.c2[istation0:istation1]
            d1_ = self.d1[istation0:istation1]
            d2_ = self.d2[istation0:istation1]
            e1_ = self.e1[istation0:istation1]
            e2_ = self.e2[istation0:istation1]
            f1_ = self.f1[istation0:istation1]
            f2_ = self.f2[istation0:istation1]
            assert nstation > 0

            write_so = True
            if len(xxb_) == 2 and xxb_[0] == 0. and xxb_[1] == 1.0:
                is_same = all([value[0] == value[1] for value in (
                    A_, j_, i1_, i2_, i12_, nsm_,
                    c1_, c2_, d1_, d2_, e1_, e2_, f1_, f2_)])
                write_so = not is_same

            # still need to save these
            #nsia = nsib = 0.
            #cwa = cwb = 0.
            #k1 = k2 = 1.0
            #s1 = s2 = 0.0
            #m1a = m1b = 0.
            #m2a = m2b = 0.
            #n1a = n1b = 0.
            #n2a = n2b = 0.
            list_fields = ['PBEAM', pid, mid]

            i = 0
            for (so, xxb, A, i1, i2, i12, j, nsm, c1, c2, d1, d2, e1, e2, f1,
                 f2) in zip_longest(so_, xxb_, A_, i1_, i2_, i12_,
                            j_, nsm_, c1_, c2_, d1_, d2_,
                            e1_, e2_, f1_, f2_):
                if not self.write_default_fields:
                    i1 = set_blank_if_default(i1, 0.0)
                    i2 = set_blank_if_default(i2, 0.0)
                    i12 = set_blank_if_default(i12, 0.0)
                    j = set_blank_if_default(j, 0.0)

                    nsm = set_blank_if_default(nsm, 0.0)
                    c1 = set_blank_if_default(c1, 0.0)
                    d1 = set_blank_if_default(d1, 0.0)
                    e1 = set_blank_if_default(e1, 0.0)
                    f1 = set_blank_if_default(f1, 0.0)

                    c2 = set_blank_if_default(c2, 0.0)
                    d2 = set_blank_if_default(d2, 0.0)
                    e2 = set_blank_if_default(e2, 0.0)
                    f2 = set_blank_if_default(f2, 0.0)

                if i == 0:  # the first 2 fields aren't written
                    list_fields += [A, i1, i2, i12, j, nsm,
                                    c1, c2, d1, d2, e1, e2, f1, f2]
                else:
                    if so in ['YES']:
                        list_fields += ['YES', xxb, A, i1, i2, i12, j, nsm,
                                        c1, c2, d1, d2, e1, e2, f1, f2]
                    elif so in ['NO']:
                        list_fields += ['NO', xxb, A, i1, i2, i12, j, nsm]
                    elif so in ['YESA']:
                        list_fields += ['YESA', xxb, A, i1, i2, i12, j, nsm]
                    else:  # pragma: no cover
                        raise RuntimeError(f'so={so!r} type(so)={type(so)}')
                i += 1
                if not write_so:
                    break

            if not self.write_default_fields:
                k1 = set_blank_if_default(k1, 1.0)
                k2 = set_blank_if_default(k2, 1.0)

                s1 = set_blank_if_default(s1, 0.0)
                s2 = set_blank_if_default(s2, 0.0)
                #k1 = self.k1
                #k2 = self.k2
                #s1 = self.s1
                #s2 = self.s2
                nsib = set_blank_if_default(nsib, nsia)
                nsia = set_blank_if_default(nsia, 0.0)

                cwb = set_blank_if_default(cwb, cwa)
                cwa = set_blank_if_default(cwa, 0.0)

                #m1a = self.m1a
                #m2a = self.m2a
                #m1b = self.m1b
                #m2b = self.m2b
                # Point A/B
                # Directions 1/2
                m1b = set_blank_if_default(m1b, m1a)
                m2b = set_blank_if_default(m2b, m2a)
                m1a = set_blank_if_default(m1a, 0.0)
                m2a = set_blank_if_default(m2a, 0.0)

                n1b = set_blank_if_default(n1b, n1a)
                n2b = set_blank_if_default(n2b, n2a)
                n1a = set_blank_if_default(n1a, 0.0)
                n2a = set_blank_if_default(n2a, 0.0)

            footer = [k1, k2, s1, s2, nsia, nsib, cwa, cwb,
                      m1a, m2a, m1b, m2b, n1a, n2a, n1b, n2b]
            if footer != [None] * len(footer):
                list_fields += footer
            bdf_file.write(print_card(list_fields))
        return

    @property
    def istation(self) -> np.ndarray:
        return make_idim(self.n, self.nstation)

    @property
    def k(self) -> np.ndarray:
        return np.column_stack([self.k1, self.k2])

    def e_g_nu(self) -> np.ndarray:
        """calculates E, G, nu"""
        e_g_nu = e_g_nu_from_isotropic_material(self.material_id, self.allowed_materials)
        return e_g_nu

    def area(self) -> np.ndarray:
        nproperties = len(self.property_id)
        areas = np.zeros(nproperties, dtype=self.model.fdtype)
        for i, istation in zip(count(), self.istation):
            istation0, istation1 = istation
            assert istation1 > istation0
            xxb = self.xxb[istation0:istation1]
            area = self.A[istation0:istation1]
            areasi = integrate_positive_unit_line(xxb, area)
            areas[i] = areasi
        assert len(areas) == nproperties
        return areas

    def inertia(self) -> np.ndarray:
        """i1, i2, i12, j"""
        nproperties = len(self.property_id)
        inertias = np.zeros((nproperties, 4), dtype=self.model.fdtype)
        for i, istation in zip(count(), self.istation):
            istation0, istation1 = istation
            assert istation1 > istation0
            xxb = self.xxb[istation0:istation1]
            i1si = self.I1[istation0:istation1]
            i2si = self.I2[istation0:istation1]
            i12si = self.I12[istation0:istation1]
            jsi = self.J[istation0:istation1]

            i1i = integrate_positive_unit_line(xxb, i1si)
            i2i = integrate_positive_unit_line(xxb, i2si)
            i12i = integrate_positive_unit_line(xxb, i12si)
            ji = integrate_positive_unit_line(xxb, jsi)

            inertias[i, :] = [i1i, i2i, i12i, ji]
        assert len(inertias) == nproperties
        return inertias

    def prop_stiffness_info(self) -> np.ndarray:
        """[area, I1, I2, I12, J, k1, k2, s1, s2]"""
        area = self.area()
        inertia = self.inertia()
        breakdown = np.column_stack([
            area, inertia,
            self.k1, self.k2, self.s1, self.s2])
        return breakdown

    def to_old_card(self) -> list[Any]:
        from pyNastran.bdf.bdf import BDF
        model = BDF()
        card_name = self.type
        cards = []
        dicti = model.properties
        for icard in range(self.n):
            card_obj = self.slice_card_by_index(icard)
            card_lines = card_obj.write(size=16).split('\n')
            unused_bdf_card = model.add_card(
                card_lines, card_name, comment='',
                ifile=None, is_list=False, has_none=False)
            eid = self.property_id[icard]
            card = dicti[eid]
            cards.append(card)
        return cards


class PBEAML(Property):
    valid_types = {
        "ROD": 1,
        "TUBE": 2,
        "TUBE2": 2,
        "L": 4,
        "I": 6,
        "CHAN": 4,
        "T": 4,
        "BOX": 4,
        "BAR": 2,
        "CROSS": 4,
        "H": 4,
        "T1": 4,
        "I1": 4,
        "CHAN1": 4,
        "Z": 4,
        "CHAN2": 4,
        "T2": 4,
        "BOX1": 6,
        "HEXA": 3,
        "HAT": 4,
        "HAT1": 5,
        "DBOX": 10,  # TODO: was 12???
    }  # for GROUP="MSCBML0"

    _skip_equality_check = True  # assume unequal
    _show_attributes = [
        'property_id', 'material_id', 'Type', 'group',
        '_nsm', 'dims', 'ndim', 'nstation',
    ]
    _skip_equal_check = ['allowed_materials']
    @Property.clear_check
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.property_id = np.array([], dtype='int32')
        self.material_id = np.array([], dtype='int32')
        self.Type = np.array([], dtype='|U8')
        self.group = np.array([], dtype='|U8')
        self._nsm = np.array([], dtype=fdtype)
        self.dims = np.zeros([], dtype=fdtype)
        self.ndim = np.array([], dtype='int32')
        self.nstation = np.array([], dtype='int32')

    def slice_card_by_property_id(self, property_id: np.ndarray) -> PBEAML:
        """uses a node_ids to extract GRIDs"""
        iprop = self.index(property_id)
        #assert len(self.node_id) > 0, self.node_id
        #i = np.searchsorted(self.node_id, node_id)
        prop = self.slice_card_by_index(iprop)
        return prop

    def add(self, pid: int, mid: int, beam_type: str,
            xxb: list[float], dims: list[list[float]],
            so=None, nsm=None,
            group: str='MSCBML0',
            ifile: int=0, comment: str='') -> int:
        nxxb = len(xxb)
        self.model.log.info(f'pid={pid} so0={so} beam_type={beam_type!r} dims={dims} nsm0={nsm} xxb={xxb}')
        if so is None:
            so = ['YES'] * nxxb
        elif isinstance(so, str):
            so = [so] * nxxb

        if nsm is None:
            nsm = [0.] * nxxb
        elif isinstance(nsm, float_types):
            nsm = [nsm] * nxxb
        ndim = self.valid_types[beam_type]

        nstation = len(xxb)
        self.model.log.info(f'  nstation={nstation} ndim={ndim}')
        assert nstation == len(dims), f'pid={pid} nstation={nstation} dims={dims}'
        assert nstation == len(nsm), f'pid={pid} nstation={nstation} nsm={nsm}'
        self.cards.append((pid, mid, beam_type, group, xxb, so, nsm, ndim, dims, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        pid = integer(card, 1, 'pid')
        mid = integer(card, 2, 'mid')
        group = string_or_blank(card, 3, 'group', default='MSCBML0')
        beam_type = string(card, 4, 'Type')

        # determine the number of required dimensions on the PBEAM
        ndim = self.valid_types[beam_type]

        #: dimension list
        dims: list[list[float]] = []
        dim: list[float] = []

        #: Section position
        xxb: list[float] = [0.]

        #: Output flag
        so: list[str] = ['YES']  # station 0

        #: non-structural mass :math:`nsm`
        nsm: list[float] = []

        ioffset = 9
        n = 0

        #n_so = (len(card) - 9) // (ndim + 2) #- 1
        #n_extra = (len(card) - 9) % (ndim + 2)
        xxbi = 0.0
        while ioffset < len(card):
            if n > 0:
                soi = string_or_blank(card, ioffset, 'so_n=%d' % n, default='YES')
                xxbi = double_or_blank(card, ioffset + 1, 'xxb_n=%d' % n, default=1.0)
                so.append(soi)
                xxb.append(xxbi)
                ioffset += 2

            # PBARL
            # 9. For DBOX section, the default value for DIM5 to DIM10 are
            #    based on the following rules:
            #     a. DIM5, DIM6, DIM7 and DIM8 have a default value of
            #        DIM4if not provided.
            #     b. DIM9 and DIM10 have a default value of DIM6 if not
            #        provided.

            #If any of the fields NSM(B), DIMi(B) are blank on the
            #continuation entry for End B, the values are set to the
            #values given for end A. For the continuation entries that
            #have values of X(j)/XB between 0.0 and 1.0 and use the
            #default option (blank field), a linear interpolation between
            #the values at ends A and B is performed to obtain the
            #missing field.
            dim = []
            if beam_type == 'DBOX':
                for ii in range(ndim):
                    field_name = 'istation=%s; ndim=%s; dim%i' % (n, ndim, ii+1)
                    if ii in [4, 5, 6, 7]:
                        dim4 = dim[3]
                        dimi = double_or_blank(card, ioffset, field_name, default=dim4)
                    elif ii in [8, 9]:
                        dim6 = dim[5]
                        dimi = double_or_blank(card, ioffset, field_name, default=dim6)
                    else:
                        dimi = double(card, ioffset, field_name)
                    dim.append(dimi)
                    ioffset += 1
            else:
                for ii in range(ndim):
                    field_name = 'istation=%s; ndim=%s; dim%d' % (n, ndim, ii+1)
                    if xxbi == 0.0:
                        dimi = double(card, ioffset, field_name)
                    elif xxbi == 1.0:
                        dims0 = dims[0]
                        dimi = double_or_blank(card, ioffset, field_name, dims0[ii])
                    else:
                        ## TODO: use linear interpolation
                        dimi = double(card, ioffset, field_name)

                    dim.append(dimi)
                    ioffset += 1
            dims.append(dim)

            nsmi = double_or_blank(card, ioffset, 'nsm_n=%d' % n, 0.0)
            nsm.append(nsmi)
            n += 1
            ioffset += 1
        assert len(card) > 5, card

        nstationi = len(xxb)
        assert nstationi == len(nsm), f'pid={pid} nstation={nstationi} nsm={nsm}'
        self.cards.append((pid, mid, beam_type, group, xxb, so, nsm, ndim, dims, ifile, comment))
        self.n += 1
        return self.n - 1

    @Property.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        property_id = np.zeros(ncards, dtype=idtype)
        material_id = np.zeros(ncards, dtype=idtype)

        #idim = np.zeros((ncards, 2), dtype='int32')  # for all properties
        ndim = np.zeros(ncards, dtype='int32')

        #istation = np.zeros((ncards, 2), dtype='int32')  # for all properties
        nstation = np.zeros(ncards, dtype='int32')

        Type = np.full(ncards, '', dtype='|U8')
        group = np.full(ncards, '', dtype='|U8')
        #nsm = np.zeros(ncards, dtype='float64')

        all_xxb = []
        all_dims = []
        all_so = []
        all_nsm = []

        #idim0 = 0
        #istation0 = 0
        for icard, card in enumerate(self.cards):
            (pid, mid, beam_type, groupi, xxbi, soi, nsmi, ndimi, dims, ifilei, comment) = card

            nstationi = len(xxbi)
            all_xxb.extend(xxbi)
            for dim in dims:
                _bar_areaL('PBEAML', beam_type, dim, self)
                all_dims.extend(dim)
            all_so.extend(soi)
            all_nsm.extend(nsmi)
            #station.extend(xxbi)

            #idim1 = idim0 + ndimi * nstationi
            #istation1 = istation0 + nstationi
            nstation[icard] = nstationi
            ifile[icard] = ifilei
            property_id[icard] = pid
            material_id[icard] = mid
            group[icard] = groupi
            Type[icard] = beam_type
            ndim[icard] = ndimi
            #assert nstationi >= 2, f'pid={pid} mid={mid} beam_type={beam_type!r} xxb={xxbi} dims={dims}'
            #print(f'pid={pid} mid={mid} beam_type={beam_type!r} xxb={xxbi} dims={dims} nsm={nsmi}')
            assert nstationi == len(nsmi), f'pid={pid} nstation={nstationi} nsmi={nsmi}'
            #idim[icard, :] = [idim0, idim1]
            #istation[icard, :] = [istation0, istation1]

            #self.nsm[icard] = nsm
            #idim0 = idim1
            #istation0 = istation1

        xxb = np.array(all_xxb, dtype=fdtype)
        dims = np.array(all_dims, dtype=fdtype)
        so = np.array(all_so, dtype='|U4')
        nsm = np.array(all_nsm, dtype=fdtype)
        #ndim_total = self.ndim.sum()
        self._save(
            property_id, material_id,
            ndim,
            nstation,
            Type, group,
            xxb, dims, so, nsm, ifile=ifile)
        nstation_total = self.nstation.sum()
        self.sort()

        assert self.xxb.shape[0] == nstation_total
        #assert len(self.dims) == ndim_total
        assert len(self.so) == nstation_total
        assert len(self._nsm) == nstation_total, f'nsm={self._nsm}; nstations_total={nstation_total}'
        self.cards = []

    @property
    def istation(self) -> np.ndarray:
        nprops = len(self.property_id)
        istation = np.zeros((nprops, 2), dtype='int32')
        csum = np.cumsum(self.nstation)
        istation[:, 0] = np.hstack([0, csum[:-1]])
        istation[:, 1] = csum
        return istation

    @property
    def idim(self) -> np.ndarray:
        nprops = len(self.property_id)
        idim = np.zeros((nprops, 2), dtype='int32')
        csum = np.cumsum(self.ndim * self.nstation)
        idim[:, 0] = np.hstack([0, csum[:-1]])
        idim[:, 1] = csum
        return idim

    #@property
    #def idim(self) -> np.ndarray:
        #return make_idim(self.n, self.ndim)

    def _save(self, property_id: np.ndarray, material_id: np.ndarray,
              ndim: np.ndarray,
              nstation: np.ndarray,
              Type: np.ndarray,
              group: np.ndarray,
              xxb: np.ndarray, dims: np.ndarray,
              so: np.ndarray, nsm: np.ndarray,
              ifile=None, comment=None):
        ncards = len(property_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.property_id) != 0:
            asdf
        save_ifile_comment(self, ifile, comment)
        self.property_id = property_id
        self.material_id = material_id

        assert ndim.min() >= 1, ndim
        self.ndim = ndim

        #assert istation.ndim == 2, istation.shape
        #assert istation.min() == 0, istation
        #assert nstation.min() >= 2, nstation
        assert nstation.min() >= 1, nstation
        #self.istation = istation
        self.nstation = nstation

        self.Type = Type
        self.group = group

        self._nsm = nsm
        self.xxb = xxb
        self.dims = dims
        self.so = so
        self._nsm = nsm
        #ndims = ndim.sum()
        nstations = self.nstation.sum()
        assert nstations == len(self.xxb), (self.xxb, self.xxb)
        assert nstations == len(self.so), (self.xxb, self.so)
        assert nstations == len(self._nsm), (self.xxb, self._nsm)
        #assert nx == len(self.so), (self.xxb, self.so)
        self.n = len(ifile)


    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['material_id'].append(self.material_id)

    def convert(self, xyz_scale: float=1.0,
                nsm_per_length_scale: float=1.0, **kwargs):
        self.xxb *= xyz_scale
        self.dims *= xyz_scale
        self._nsm *= nsm_per_length_scale

    def __apply_slice__(self, prop: PBEAML, i: np.ndarray) -> None:
        prop.n = len(i)
        prop.ifile = self.ifile[i]
        prop.property_id = self.property_id[i]
        prop.material_id = self.material_id[i]

        #self.istation = hslice_by_idim(i, idim, elements)
        prop.Type = self.Type[i]
        prop.group = self.group[i]

        idim = self.idim
        istation = self.istation
        prop.dims = hslice_by_idim(i, idim, self.dims)
        prop.xxb = hslice_by_idim(i, istation, self.xxb)
        prop._nsm = hslice_by_idim(i, istation, self._nsm)

        #self.idim = np.zeros((ncards, 2), dtype='int32')  # for all properties
        #prop.idim = self.idim[i, :]
        prop.ndim = self.ndim[i]

        #self.istation = istation
        #prop.istation = self.istation[i, :]
        prop.nstation = self.nstation[i]

        prop.so = hslice_by_idim(i, istation, self.so)
        prop.n = len(i)

        nproperties = len(prop.property_id)
        nstations = prop.nstation.sum()
        assert len(prop.xxb) == nstations
        assert len(prop.group) == nproperties
        assert len(prop._nsm) == nstations

    def geom_check(self, missing: dict[str, np.ndarray]):
        mids = hstack_msg([prop.material_id for prop in self.allowed_materials],
                          msg=f'no materials for {self.type}; {self.all_materials}')
        mids = np.unique(mids)
        geom_check(self,
                   missing,
                   material_id=(mids, self.material_id))

    @property
    def max_id(self) -> int:
        return max(self.property_id.max(), self.material_id.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        n = len(self.property_id)
        if n == 0:
            return
        print_card, size = get_print_card_size(size, self.max_id)

        assert len(self.property_id) == len(self.material_id)
        assert len(self.property_id) == len(self.ndim)
        assert len(self.property_id) == len(self.idim)
        assert len(self.property_id) == len(self.nstation)
        assert len(self.property_id) == len(self.istation)
        assert len(self.property_id) == len(self.group)

        # Fast vectorized path for uniform 2-station PBEAML cards with shared ndim <= 7
        ndim0 = int(self.ndim[0])
        if ndim0 <= 7 and bool(np.all(self.nstation == 2)) and bool(np.all(self.ndim == ndim0)):
            dims_3d = self.dims.reshape(n, 2, ndim0)
            so2 = self.so.reshape(n, 2)
            nsm2 = self._nsm.reshape(n, 2)
            all_uniform = (
                bool(np.all(dims_3d[:, 0, :] == dims_3d[:, 1, :])) and
                bool(np.all(so2[:, 0] == so2[:, 1])) and
                bool(np.all(nsm2[:, 0] == nsm2[:, 1]))
            )
            if all_uniform:
                dims_2d = dims_3d[:, 0, :]
                nsm0 = nsm2[:, 0]
                all_def_group = bool(np.all(self.group == 'MSCBML0'))
                chunk = 65_536
                total_f2 = ndim0 + 1
                if size == 8:
                    # Line 1: 'PBEAML  '(8)+pid(8)+mid(8)+group(8)+type(8)+'\n'(1) = 41
                    # Line 2: '        '(8)+dims(8*ndim0)+nsm(8)+'\n'(1) = 8+8*total_f2+1
                    w2 = 8 + 8 * total_f2 + 1
                    width = 41 + w2
                    line_buf = np.full((min(n, chunk), width), 32, dtype=np.uint8)
                    line_buf[:, 0:6] = np.frombuffer(b'PBEAML', dtype=np.uint8)
                    line_buf[:, 40] = 10
                    line_buf[:, width - 1] = 10
                    for i0 in range(0, n, chunk):
                        i1 = min(i0 + chunk, n)
                        m = i1 - i0
                        lb = line_buf[:m]
                        lb[:, 8:16] = array_int_8_ascii(self.property_id[i0:i1])
                        lb[:, 16:24] = array_int_8_ascii(self.material_id[i0:i1])
                        if not all_def_group:
                            lb[:, 24:32] = 32
                            gc = self.group[i0:i1]
                            gnd = gc != 'MSCBML0'
                            if np.any(gnd):
                                gt = np.char.rjust(gc[gnd], 8).astype('S8').view(np.uint8).reshape(-1, 8)
                                lb[gnd, 24:32] = np.where(gt == 0, 32, gt)
                        bt = np.char.rjust(self.Type[i0:i1], 8).astype('S8').view(np.uint8).reshape(m, 8)
                        lb[:, 32:40] = np.where(bt == 0, 32, bt)
                        lb[:, 49:49 + 8 * ndim0] = array_float_8_ascii(dims_2d[i0:i1]).reshape(m, 8 * ndim0)
                        col = 49 + 8 * ndim0
                        lb[:, col:col + 8] = array_float_8_ascii(nsm0[i0:i1])
                        bdf_file.write(lb.tobytes().decode('ascii'))
                else:
                    # Line 1: 'PBEAML* '(8)+pid(16)+mid(16)+group(16)+type(16)+'\n'(1) = 73
                    # Line 2: '*\n' (2)
                    # Line 3 (+ Line 4): dims + nsm (4 lines total, even)
                    if total_f2 <= 4:
                        w3 = 8 + 16 * total_f2 + 1
                        width = 75 + w3 + 2
                        line_buf = np.full((min(n, chunk), width), 32, dtype=np.uint8)
                        line_buf[:, 0:7] = np.frombuffer(b'PBEAML*', dtype=np.uint8)
                        line_buf[:, 72] = 10
                        line_buf[:, 73] = 42
                        line_buf[:, 74] = 10
                        line_buf[:, 75] = 42
                        line_buf[:, 75 + w3 - 1] = 10
                        line_buf[:, width - 2] = 42
                        line_buf[:, width - 1] = 10
                    else:
                        rem = total_f2 - 4
                        w4 = 8 + 16 * rem + 1
                        width = 75 + 73 + w4
                        line_buf = np.full((min(n, chunk), width), 32, dtype=np.uint8)
                        line_buf[:, 0:7] = np.frombuffer(b'PBEAML*', dtype=np.uint8)
                        line_buf[:, 72] = 10
                        line_buf[:, 73] = 42
                        line_buf[:, 74] = 10
                        line_buf[:, 75] = 42
                        line_buf[:, 147] = 10
                        line_buf[:, 148] = 42
                        line_buf[:, width - 1] = 10
                    for i0 in range(0, n, chunk):
                        i1 = min(i0 + chunk, n)
                        m = i1 - i0
                        lb = line_buf[:m]
                        lb[:, 8:24] = array_int_16_ascii(self.property_id[i0:i1])
                        lb[:, 24:40] = array_int_16_ascii(self.material_id[i0:i1])
                        if not all_def_group:
                            lb[:, 40:56] = 32
                            gc = self.group[i0:i1]
                            gnd = gc != 'MSCBML0'
                            if np.any(gnd):
                                gt = np.char.rjust(gc[gnd], 16).astype('S16').view(np.uint8).reshape(-1, 16)
                                lb[gnd, 40:56] = np.where(gt == 0, 32, gt)
                        bt = np.char.rjust(self.Type[i0:i1], 16).astype('S16').view(np.uint8).reshape(m, 16)
                        lb[:, 56:72] = np.where(bt == 0, 32, bt)
                        f2_buf = np.full((m, total_f2, 16), 32, dtype=np.uint8)
                        f2_buf[:, :ndim0, :] = array_float_16_ascii(dims_2d[i0:i1], is_double=is_double)
                        f2_buf[:, ndim0, :] = array_float_16_ascii(nsm0[i0:i1], is_double=is_double)
                        if total_f2 <= 4:
                            lb[:, 83:83 + 16 * total_f2] = f2_buf.reshape(m, 16 * total_f2)
                        else:
                            lb[:, 83:147] = f2_buf[:, :4, :].reshape(m, 64)
                            rem = total_f2 - 4
                            lb[:, 156:156 + 16 * rem] = f2_buf[:, 4:, :].reshape(m, 16 * rem)
                        bdf_file.write(lb.tobytes().decode('ascii'))
                return
        for pid, mid, beam_type, ndim, idim, nstation, istation, group in zip_strict(
                self.property_id, self.material_id, self.Type,
                self.ndim, self.idim,
                self.nstation, self.istation,
                self.group):

            idim0, idim1 = idim
            istation0, istation1 = istation
            xxb = self.xxb[istation0:istation1]
            nsm = self._nsm[istation0:istation1]
            so = self.so[istation0:istation1]
            dims = self.dims[idim0 : idim1].reshape(nstation, ndim)

            group = set_blank_if_default(group, 'MSCBML0')
            ndim = self.valid_types[beam_type]
            assert len(dims[0, :]) == ndim, 'PBEAML ndim=%s len(dims)=%s' % (ndim, len(dims))

            list_fields = ['PBEAML', pid, mid, group, beam_type,
                           None, None, None, None]
            #print("xxb=%s so=%s dim=%s nsm=%s" % (
                #xxb, so, dims, nsm))

            dims_equal = True
            dim0 = dims[0, :]
            for dim in dims[1:, :]:
                if not np.array_equal(dim0, dim):
                    dims_equal = False
                    break

            if dims_equal and len(xxb) == 2 and so[0] == so[1] and len(nsm) == 2 and nsm[0] == nsm[1]:
                list_fields += dims[0].tolist() + [nsm[0]]
            else:
                for (i, xxbi, soi, dimi, nsmi) in zip(count(), xxb, so, dims, nsm):
                    if i == 0:
                        list_fields += dimi.tolist() + [nsmi]
                    else:
                        list_fields += [soi, xxbi] + dimi.tolist() + [nsmi]
            bdf_file.write(print_card(list_fields))
        return

    def area(self) -> np.ndarray:
        nproperties = len(self.property_id)
        area = np.zeros(nproperties, dtype=self.model.fdtype)
        for i, pid, beam_type, ndim, idim, nstation, istation in zip(count(), self.property_id, self.Type,
                                                                     self.ndim, self.idim,
                                                                     self.nstation, self.istation,):
            idim0, idim1 = idim
            istation0, istation1 = istation
            xxb = self.xxb[istation0:istation1]
            #nsm = self.nsm[istation0:istation1]
            #so = self.so[istation0:istation1]
            dims = self.dims[idim0 : idim1].reshape(nstation, ndim)
            #dims_str = str(dims).replace('\n', '')
            #self.model.log.info(f'pid={pid} beam_type={beam_type!r} dims={dims_str} idim0={idim0} idim1={idim1}')

            #prop = pbarl(self.property_id[i], self.material_id[i], beam_type, dim)
            #A, I1, I2, I12 = A_I1_I2_I12(prop, beam_type, dim)
            areasi = []
            for dim in dims:
                area_i1_i2_i12 = _bar_areaL('PBEAML', beam_type, dim, self)
                areasi.append(area_i1_i2_i12[0])
            if len(xxb) == 1:
                areaii = areasi[0]
                xxb = [0., 1.]
                areasi = [areaii, areaii]
            A = integrate_positive_unit_line(xxb, areasi)
            area[i] = A
        return area

    def rho(self) -> np.ndarray:
        rho = get_density_from_material(self.material_id, self.allowed_materials)
        return rho

    def nsm(self) -> np.ndarray:
        nproperties = len(self.property_id)
        nsm = np.zeros(nproperties, dtype=self.model.fdtype)
        for i, beam_type, ndim, idim, nstation, istation in zip(count(), self.Type,
                                                                self.ndim, self.idim,
                                                                self.nstation, self.istation,):
            #idim0, idim1 = idim
            istation0, istation1 = istation
            xxb = self.xxb[istation0:istation1]
            nsms = self._nsm[istation0:istation1]
            #so = self.so[istation0:istation1]
            #dims = self.dims[idim0 : idim1].reshape(nstation, ndim)

            #prop = pbarl(self.property_id[i], self.material_id[i], beam_type, dim)
            #A, I1, I2, I12 = A_I1_I2_I12(prop, beam_type, dim)
            #areasi = []
            #for dim in dims:
                #area_i1_i2_i12 = _bar_areaL('PBEAML', beam_type, dim, self)
                #areasi.append(area_i1_i2_i12[0])

            assert len(xxb) == len(nsms)
            if len(xxb) == 1:
                nsmi = nsms[0]
                xxb = [0., 1.]
                nsms = [nsmi, nsmi]
            nsmi = integrate_positive_unit_line(xxb, nsms)
            nsm[i] = nsmi
        return nsm

    def rho(self) -> np.ndarray:
        rho = get_density_from_material(self.material_id, self.allowed_materials)
        return rho

    @property
    def all_materials(self) -> list[MAT1]:
        if self.model.is_thermal:
            return [self.model.mat4, self.model.mat5]
        return [self.model.mat1]

    @property
    def allowed_materials(self) -> list[MAT1]:
        all_materials = self.all_materials
        materials = [mat for mat in all_materials if mat.n > 0]
        assert len(materials) > 0, f'{self.type}: all_allowed_materials={all_materials}\nall_materials={self.model.material_cards}'
        return materials

    def mass_per_length(self) -> np.ndarray:
        rho = get_density_from_material(self.material_id, self.allowed_materials)
        A = self.area()
        nsm = self.nsm()
        return rho * A + nsm


class PBCOMP(Property):
    """
    +--------+------+-----+-----+------+----+-----+--------+-----+
    |   1    |   2  |  3  |  4  |   5  |  6 |  7  |   8    |  9  |
    +========+======+=====+=====+======+====+=====+========+=====+
    | PBCOMP | PID  | MID | A   |  I1  | I2 | I12 |   J    | NSM |
    +--------+------+-----+-----+------+----+-----+--------+-----+
    |        |  K1  | K2  | M1  |  M2  | N1 | N2  | SYMOPT |     |
    +--------+------+-----+-----+------+----+-----+--------+-----+
    |        |  Y1  | Z1  | C1  | MID1 |    |     |        |     |
    +--------+------+-----+-----+------+----+-----+--------+-----+
    |        |  Y2  | Z2  | C2  | MID2 |    |     |        |     |
    +--------+------+-----+-----+------+----+-----+--------+-----+
    |        | ...  | ... | ... |      |    |     |        |     |
    +--------+------+-----+-----+------+----+-----+--------+-----+
    """
    _skip_equal_check = ['allowed_materials']
    @Property.clear_check
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.property_id = np.array([], dtype='int32')
        self.material_id = np.array([], dtype='int32')
        self._area = np.array([], dtype=fdtype)
        self.j = np.array([], dtype=fdtype)
        self.i1 = np.array([], dtype=fdtype)
        self.i2 = np.array([], dtype=fdtype)
        self.i12 = np.array([], dtype=fdtype)
        self.nsm = np.array([], dtype=fdtype)
        self.k = np.array([], dtype=fdtype)
        self.m1 = np.array([], dtype=fdtype)
        self.n1 = np.array([], dtype=fdtype)
        self.m2 = np.array([], dtype=fdtype)
        self.n2 = np.array([], dtype=fdtype)
        self.y = np.array([], dtype=fdtype)
        self.z = np.array([], dtype=fdtype)
        self.c = np.array([], dtype=fdtype)
        self.material_ids = np.array([], dtype='int32')

    def add(self, pid: int, mid: int, y: list[float], z: list[float],
            c: list[float], mids: list[int],
            area: float=0.0, i1: float=0.0, i2: float=0.0, i12: float=0.0,
            j: float=0.0, nsm: float=0.0,
            k1: float=1.0, k2: float=1.0,
            m1: float=0.0, m2: float=0.0,
            n1: float=0.0, n2: float=0.0,
            symopt: int=0, comment: str='') -> int:
        """
        Creates a PBCOMP card

        Parameters
        ----------
        pid : int
            Property ID
        mid : int
            Material ID
        mids : list[int]
            Material ID for the i-th integration point
        y / z : list[float]
            The (y,z) coordinates of the lumped areas in the element
            coordinate system
        c : list[float]; default=0.0
            Fraction of the total area for the i-th lumped area
            default not supported...
        area : float
            Area of beam cross section
        i1 / i2 : float; default=0.0
            Area moment of inertia about plane 1/2 about the neutral axis
        i12 : float; default=0.0
           area product of inertia
        j : float; default=0.0
            Torsional moment of interia
        nsm : float; default=0.0
            Nonstructural mass per unit length
        k1 / k2 : float; default=1.0
            Shear stiffness factor K in K*A*G for plane 1/2
        m1 / m2 : float; default=0.0
            The (y,z) coordinates of center of gravity of nonstructural mass
        n1 / n2 : float; default=0.0
            The (y,z) coordinates of neutral axis
        symopt : int; default=0
            Symmetry option to input lumped areas for the beam cross section
            0 < Integer < 5
        comment : str; default=''
            a comment for the card

        """
        self.cards.append((pid, mid, y, z, c, mids,
                           area, i1, i2, i12, j, nsm,
                           k1, k2, m1, m2, n1, n2,
                           symopt, y, z, c, mids, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        pid = integer(card, 1, 'pid')
        mid = integer(card, 2, 'mid')
        area = double_or_blank(card, 3, 'Area', default=0.0)
        i1 = double_or_blank(card, 4, 'I1', default=0.0)
        i2 = double_or_blank(card, 5, 'I2', default=0.0)
        i12 = double_or_blank(card, 6, 'I12', default=0.0)
        j = double_or_blank(card, 7, 'J', default=0.0)
        nsm = double_or_blank(card, 8, 'nsm', default=0.0)
        k1 = double_or_blank(card, 9, 'k1', default=1.0)
        k2 = double_or_blank(card, 10, 'k2', default=1.0)
        m1 = double_or_blank(card, 11, 'm1', default=0.0)
        m2 = double_or_blank(card, 12, 'm2', default=0.0)
        n1 = double_or_blank(card, 13, 'n1', default=0.0)
        n2 = double_or_blank(card, 14, 'n2', default=0.0)
        symopt = integer_or_blank(card, 15, 'symopt', default=0)
        y = []
        z = []
        c = []
        mids = []

        nfields = len(card) - 17
        nrows = nfields // 8
        if nfields % 8 > 0:
            nrows += 1

        for row in range(nrows):
            i = 8 * row + 17
            yi = double_or_blank(card, i, 'y' + str(row), default=0.0)
            zi = double_or_blank(card, i + 1, 'z' + str(row), default=0.0)
            ci = double_or_blank(card, i + 2, 'c' + str(row), default=0.0)
            mid = integer_or_blank(card, i + 3, 'mid' + str(row), mid)
            y.append(yi)
            z.append(zi)
            c.append(ci)
            mids.append(mid)
        if symopt != 0:
            assert len(y) > 0, f'y={y} symopt={symopt} card={card}'
        else:
            assert len(y) == 0, f'y={y} symopt={symopt} card={card}'

        self.cards.append((pid, mid, y, z, c, mids,
                           area, i1, i2, i12, j, nsm,
                           k1, k2, m1, m2, n1, n2,
                           symopt, y, z, c, mids, comment))
        self.n += 1
        return self.n - 1

    @Property.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        property_id = np.zeros(ncards, dtype='int32')
        material_id = np.zeros(ncards, dtype='int32')
        symopt = np.zeros(ncards, dtype='int32')
        area = np.zeros(ncards, dtype=fdtype)
        j = np.zeros(ncards, dtype=fdtype)
        inertia = np.zeros((ncards, 3), dtype=fdtype)
        #i1 = np.zeros(ncards, dtype='float64')
        #i2 = np.zeros(ncards, dtype='float64')
        #i12 = np.zeros(ncards, dtype='float64')
        nsm = np.zeros(ncards, dtype=fdtype)
        k = np.zeros((ncards, 2), dtype=fdtype)

        m1 = np.zeros(ncards, dtype=fdtype)
        m2 = np.zeros(ncards, dtype=fdtype)
        n1 = np.zeros(ncards, dtype=fdtype)
        n2 = np.zeros(ncards, dtype=fdtype)
        #y = np.array([], dtype='float64')
        #z = np.array([], dtype='float64')
        #c = np.array([], dtype='float64')
        #material_ids = np.array([], dtype='int32')

        nstation = np.zeros(ncards, dtype='int32')

        k1 = np.zeros(ncards, dtype=fdtype)
        k2 = np.zeros(ncards, dtype=fdtype)

        y_list = []
        z_list = []
        c_list = []
        mids_list = []
        for icard, card in enumerate(self.cards):
            (pid, mid, yi, zi, ci, mids,
             areai, i1, i2, i12, ji, nsmi,
             k1i, k2i, m1i, m2i, n1i, n2i,
             symopti, yi, zi, ci, mids2, comment) = card

            nstationi = len(mids)
            property_id[icard] = pid
            material_id[icard] = mid
            nstation[icard] = nstationi
            symopt[icard] = symopti

            #self.s1[icard] = s1i
            #self.s2[icard] = s2i
            area[icard] = areai
            inertia[icard, :] = [i1, i2, i12]
            j[icard] = ji
            nsm[icard] = nsmi
            k[icard, :] = [k1i, k2i]
            m1[icard] = m1i
            n1[icard] = n1i
            m2[icard] = m2i
            n2[icard] = n2i
            #assert len(y) > 0

            y_list.extend(yi)
            z_list.extend(zi)
            c_list.extend(ci)
            mids_list.extend(mids)

        y = np.array(y_list, dtype=fdtype)
        z = np.array(z_list, dtype=fdtype)
        c = np.array(c_list, dtype=fdtype)
        #assert len(y_list) > 0, y_list
        material_ids = np.array(mids_list, dtype='int32')
        #=====================================
        self._save(property_id, material_id, symopt, area, j, inertia,
            nsm, k, m1, m2, n1, n2, nstation, k1, k2, y, z, c, material_ids,
            ifile=None, comment=None)
        self.sort()
        self.cards = []

    def _save(self, property_id, material_id, symopt, area, j, inertia,
              nsm, k, m1, m2, n1, n2, nstation, k1, k2, y, z, c, material_ids,
              ifile=None, comment=None):
        ncards = len(property_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        save_ifile_comment(self, ifile, comment)
        self.property_id = property_id
        self.material_id = material_id
        self.symopt = symopt
        self._area = area
        self.j = j
        self.inertia = inertia
        #self.i1 = np.zeros(ncards, dtype='float64')
        #self.i2 = np.zeros(ncards, dtype='float64')
        #self.i12 = np.zeros(ncards, dtype='float64')
        self.nsm = nsm
        self.k = k

        self.m1 = m1
        self.m2 = m2
        self.n1 = n1
        self.n2 = n2
        #self.y = np.array([], dtype='float64')
        #self.z = np.array([], dtype='float64')
        #self.c = np.array([], dtype='float64')
        #self.material_ids = np.array([], dtype='int32')

        self.nstation = nstation

        self.k1 = k1
        self.k2 = k2
        self.y = y
        self.z = z
        self.c = c
        self.material_ids = material_ids
        self.n = len(material_id)

    def __apply_slice__(self, prop: PBCOMP, i: np.ndarray) -> None:
        prop.ifile = self.ifile[i]
        prop.property_id = self.property_id[i]
        prop.material_id = self.material_id[i]

        prop.k = self.k[i, :]
        prop.m1 = self.m1[i]
        prop.m2 = self.m2[i]
        prop.n1 = self.n1[i]
        prop.n2 = self.n2[i]
        prop.nsm = self.nsm[i]

        istation = self.istation
        prop.y = hslice_by_idim(i, istation, self.y)
        prop.z = hslice_by_idim(i, istation, self.z)
        prop.c = hslice_by_idim(i, istation, self.c)
        prop.material_ids = hslice_by_idim(i, istation, self.material_ids)
        prop.nstation = self.nstation[i]
        prop.n = len(i)

    def geom_check(self, missing: dict[str, np.ndarray]):
        materials = self.allowed_materials
        mids = hstack_msg([mat.material_id for mat in materials],
                          msg=f'no materials for {self.type}; {self.all_materials}')
        #mids2 = hstack_msg([prop.material_ids for mat in materials],
                           #msg=f'no materials for {self.type}; {self.all_materials}')
        #material_ids = np.hstack([mids, mids2])
        mids.sort()
        geom_check(self,
                   missing,
                   material_id=(mids, self.material_id))
        geom_check(self,
                   missing,
                   material_id=(mids, self.material_ids.ravel()))

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['material_id'].append(self.material_id)
        if len(self.material_ids):
            used_dict['material_id'].append(self.material_ids.ravel())

    @property
    def all_materials(self) -> list[MAT1]:
        if self.model.is_thermal:
            return [self.model.mat4, self.model.mat5]
        return [self.model.mat1]

    @property
    def allowed_materials(self) -> list[MAT1]:
        all_materials = self.all_materials
        materials = [mat for mat in all_materials if mat.n > 0]
        assert len(materials) > 0, f'{self.type}: all_allowed_materials={all_materials}\nall_materials={self.model.material_cards}'
        return materials

    def mass_per_length(self) -> np.ndarray:
        #return self.nsm
        nproperties = len(self.property_id)
        rho = get_density_from_material(self.material_id, self.allowed_materials)
        if rho.max() == 0. and rho.min() == 0. and self.nsm.max() == 0. and self.nsm.min() == 0.:
            return np.zeros(nproperties, dtype=rho.dtype)

        mass_per_length = rho * self._area + self.nsm
        self.model.log.debug(f'pids={self.property_id} mass/length={mass_per_length}')
        #for i, rhoi, istation in zip(count(), rho, self.istation):
            #istation0, istation1 = istation
            #assert istation1 > istation0
            #xxb = self.xxb[istation0:istation1]
            #area = self.A[istation0:istation1]
            #nsm = self.nsm[istation0:istation1]
            #mass_per_lengths = rhoi * area + nsm
            #mass_per_lengthi = integrate_positive_unit_line(xxb, mass_per_lengths)
            #mass_per_length[i] = mass_per_lengthi

        assert len(mass_per_length) == nproperties
        return mass_per_length


    @property
    def istation(self) -> np.ndarray:
        idim = make_idim(self.n, self.nstation)
        return idim

    @property
    def max_id(self) -> int:
        return max(self.property_id.max(), self.material_id.max(), )

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)

        property_ids = array_str(self.property_id, size=size)
        material_ids = array_str(self.material_id, size=size)
        for arg in [property_ids, material_ids, self._area,
                    self.i1, self.i2, self.i12, self.j, self.nsm,
                    self.k, self.m1, self.m2, self.n1, self.n2, self.symopt, self.istation]:
            assert not isinstance(arg, float), arg

        for pid, mid, A, i1, i2, i12, j, nsm, \
            (k1, k2), m1, m2, n1, n2, symopt, (istation0, istation1) in zip_longest(
            property_ids, material_ids, self._area, self.i1, self.i2, self.i12, self.j, self.nsm,
            self.k, self.m1, self.m2, self.n1, self.n2, self.symopt, self.istation):

            area = set_blank_if_default(A, default=0.0)
            j = set_blank_if_default(j, default=0.0)
            i1 = set_blank_if_default(i1, default=0.0)
            i2 = set_blank_if_default(i2, default=0.0)
            i12 = set_blank_if_default(i12, default=0.0)
            nsm = set_blank_if_default(nsm, default=0.0)

            k1 = set_blank_if_default(k1, default=1.0)
            k2 = set_blank_if_default(k2, default=1.0)

            m1 = set_blank_if_default(m1, default=0.0)
            m2 = set_blank_if_default(m2, default=0.0)

            n1 = set_blank_if_default(n1, default=0.0)
            n2 = set_blank_if_default(n2, default=0.0)
            symopt = set_blank_if_default(symopt, default=0)
            list_fields = ['PBCOMP', pid, mid, area, i1, i2, i12, j,
                           nsm, k1, k2, m1, m2, n1, n2, symopt, None]

            y = self.y[istation0:istation1]
            z = self.z[istation0:istation1]
            c = self.c[istation0:istation1]
            mids = self.material_ids[istation0:istation1]
            for (yi, zi, ci, midi) in zip_longest(y, z, c, mids):
                ci = set_blank_if_default(ci, default=0.0)
                list_fields += [yi, zi, ci, midi, None, None, None, None]
            #assert len(y) > 0, list_fields
            bdf_file.write(print_card(list_fields))
        return

    @property
    def istation(self) -> np.ndarray:
        return make_idim(self.n, self.nstation)

    def area(self) -> np.ndarray:
        return self._area


def _sort_pbeam(pid, xxb, so, area, i1, i2, i12, j, nsm,
                c1, c2, d1, d2, e1, e2, f1, f2, ensure_xxb_1_section=True):
    nxxb = len(xxb)
    # sort xxb
    ixxb = np.argsort(xxb)
    duplicate_xxb = (len(xxb) == 1)
    if duplicate_xxb and ensure_xxb_1_section:
        ixxb = np.array([0, 0])
    self_so = np.array(so, dtype='|U8')[ixxb]
    self_xxb = np.array(xxb, dtype='float64')[ixxb]
    #print('ixxb = %s' % ixxb)
    #print('i12 = %s' % i12)

    assert len(area) == nxxb, 'pid=%s len(xxb)=%s len(A =)=%s' % (pid, nxxb, len(area))
    assert len(i1) == nxxb, 'pid=%s len(xxb)=%s len(i1 )=%s' % (pid, nxxb, len(i1))
    assert len(i2) == nxxb, 'pid=%s len(xxb)=%s len(i2 )=%s' % (pid, nxxb, len(i2))
    assert len(i12) == nxxb, 'pid=%s len(xxb)=%s len(i12)=%s' % (pid, nxxb, len(i12))
    assert len(j) == nxxb, 'pid=%s len(xxb)=%s len(j =)=%s' % (pid, nxxb, len(j))
    assert len(nsm) == nxxb, 'pid=%s len(xxb)=%s len(nsm)=%s' % (pid, nxxb, len(nsm))

    self_A = np.array(area, dtype='float64')[ixxb]
    self_i1 = np.array(i1, dtype='float64')[ixxb]
    self_i2 = np.array(i2, dtype='float64')[ixxb]
    self_i12 = np.array(i12, dtype='float64')[ixxb]
    self_j = np.array(j, dtype='float64')[ixxb]
    self_nsm = np.array(nsm, dtype='float64')[ixxb]

    #assert len(area) == nxxb, 'pid=%s len(xxb)=%s len(area)=%s' % (nxxb, len(area))
    assert len(c1) == nxxb, 'pid=%s len(xxb)=%s len(c1)=%s' % (pid, nxxb, len(c1))
    assert len(c2) == nxxb, 'pid=%s len(xxb)=%s len(c2)=%s' % (pid, nxxb, len(c2))
    assert len(d1) == nxxb, 'pid=%s len(xxb)=%s len(d1)=%s' % (pid, nxxb, len(d1))
    assert len(d2) == nxxb, 'pid=%s len(xxb)=%s len(d2)=%s' % (pid, nxxb, len(d2))
    assert len(e1) == nxxb, 'pid=%s len(xxb)=%s len(e1)=%s' % (pid, nxxb, len(e1))
    assert len(e2) == nxxb, 'pid=%s len(xxb)=%s len(e2)=%s' % (pid, nxxb, len(e2))
    assert len(f1) == nxxb, 'pid=%s len(xxb)=%s len(f1)=%s' % (pid, nxxb, len(f1))
    assert len(f2) == nxxb, 'pid=%s len(xxb)=%s len(f2)=%s' % (pid, nxxb, len(f2))

    self_c1 = np.array(c1, dtype='float64')[ixxb]
    self_c2 = np.array(c2, dtype='float64')[ixxb]
    self_d1 = np.array(d1, dtype='float64')[ixxb]
    self_d2 = np.array(d2, dtype='float64')[ixxb]
    self_e1 = np.array(e1, dtype='float64')[ixxb]
    self_e2 = np.array(e2, dtype='float64')[ixxb]
    self_f1 = np.array(f1, dtype='float64')[ixxb]
    self_f2 = np.array(f2, dtype='float64')[ixxb]

    if duplicate_xxb:
        self_xxb = np.array([0., 1.], dtype='float64')

    out = (
        self_xxb, self_so, self_A, self_i1, self_i2, self_i12, self_j, self_nsm,
        self_c1, self_c2, self_d1, self_d2, self_e1, self_e2, self_f1, self_f2,
    )
    return out

def _interpolate_pbeam_sections(pid, xxb, so, area, i1, i2, i12, j, nsm,
                                c1, c2, d1, d2, e1, e2, f1, f2):
    """
    now we interpolate to fix up missing data
    from arrays that were potentially out of order
    (they're sorted now)

    we've also already checked xxb=0.0 and xxb=1.0 for I1, I2, I12, J

    If any fields 4 through 9 are blank on the continuation with the value of
    X/XB =1.0, then the values for A, I1, I2, I12, J and NSM are set to the values
    given for end A.

    For the continuations that have intermediate values of X/XB between 0.0
    and 1.0 and use the default option (any of the fields 4 through 9 are blank), a
    linear interpolation between the values at ends A and B is performed to obtain
    the missing section properties.
    """
    if len(xxb) == 2:
        out = (xxb, so, area, i1, i2, i12, j, nsm,
               c1, c2, d1, d2, e1, e2, f1, f2)
        return out
    assert len(xxb) > 2, xxb

    def _linear_interpolate2(xxb, area):
        isnan = np.isnan(area[1:-1])
        inan = np.arange(1, len(area) - 1)[isnan]
        m = (area[-1] - area[0]) / (xxb[-1] - xxb[0])
        area[inan] = area[0] + m * xxb[inan]
        return area
    area = _linear_interpolate2(xxb, area)
    i1 = _linear_interpolate2(xxb, i1)
    i2 = _linear_interpolate2(xxb, i2)
    i12 = _linear_interpolate2(xxb, i12)
    j = _linear_interpolate2(xxb, j)
    nsm = _linear_interpolate2(xxb, nsm)
    c1 = _linear_interpolate2(xxb, c1)
    c2 = _linear_interpolate2(xxb, c2)
    d1 = _linear_interpolate2(xxb, d1)
    d2 = _linear_interpolate2(xxb, d2)
    e1 = _linear_interpolate2(xxb, e1)
    e2 = _linear_interpolate2(xxb, e2)
    f1 = _linear_interpolate2(xxb, f1)
    f2 = _linear_interpolate2(xxb, f2)

    for i, xxbi in enumerate(xxb):
        #i, xxb, a, i1, i2, i12, j, nsm, c1, c2, d1, d2, e1, e2, f1, f2 = interp_data
        #if xxbi not in [0., 1.]:
        assert area[i] >= 0., area
        assert i1[i] >= 0., i1
        assert i2[i] >= 0., i2
        assert j[i] >= 0., j  # we check warping later
        if i1[i] * i2[i] - i12[i] ** 2 <= 0.:
            msg = 'I1 * I2 - I12^2=0 and must be greater than 0.0 at End B\n'
            msg += f'pid={pid} xxb={xxbi} i1={i1[i]} i2={i2[i]} i12={i12[i]}'
            raise ValueError(msg)

    out = (xxb, so, area, i1, i2, i12, j, nsm,
           c1, c2, d1, d2, e1, e2, f1, f2)
    return out

def _linearly_interpolate(i: int, x: np.ndarray, y: np.ndarray):
    """
    For the continuations that have intermediate values of X/XB between 0.0
    and 1.0 and use the default option (any of the fields 4 through 9 are blank), a
    linear interpolation between the values at ends A and B is performed to obtain
    the missing section properties.
    """
    inonzero = np.where(y != 0.)[0]
    if len(inonzero) == 0:
        return 0.
    idiff = (inonzero - i)
    ineg = (idiff < 0)
    ipos = (idiff > 0)
    ilow = i + idiff[ineg]
    ihigh = i + idiff[ipos]

    xlow = x[ilow]
    ylow = y[ilow]
    xhigh = x[ihigh]
    yhigh = y[ihigh]
    yi = y[ilow] + (yhigh - ylow) / (xhigh - xlow) * x[i]
    assert isinstance(yi[0], float), yi
    return yi


class CBEAM3(Element):
    """
    Defines a three-node beam element

    +--------+-----+-----+-----+-----+-----+-----+-----+-----+
    |    1   |  2  |  3  |  4  |  5  |  6  |  7  |  8  |  9  |
    +========+=====+=====+=====+=====+=====+=====+=====+=====+
    | CBEAM3 | EID | PID |  GA |  GB |  GC |  X1 |  X2 | X3  |
    +--------+-----+-----+-----+-----+-----+-----+-----+-----+
    |        | W1A | W2A | W3A | W1B | W2B | W3B | W1C | W2C |
    +--------+-----+-----+-----+-----+-----+-----+-----+-----+
    |        | W3C | TWA | TWB | TWC |  SA |  SB |  SC |     |
    +--------+-----+-----+-----+-----+-----+-----+-----+-----+

    """
    _skip_equal_check = ['allowed_properties', 'all_properties']
    @Element.clear_check
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.element_id: np.array = np.array([], dtype='int32')
        self.property_id: np.array = np.array([], dtype='int32')
        self.nodes: np.array = np.zeros((0, 2), dtype='int32')
        self.g0: np.array = np.array([], dtype='int32')
        self.x: np.array = np.zeros((0, 3), dtype=fdtype)

        # offset vectors at A/B/C
        self.wa: np.array = np.zeros((0, 3), dtype=fdtype)
        self.wb: np.array = np.zeros((0, 3), dtype=fdtype)
        self.wc: np.array = np.zeros((0, 3), dtype=fdtype)

        self.tw: np.array = np.zeros((0, 3), dtype=fdtype)

        # scalar points at A/B/C for warping
        self.wc: np.array = np.zeros((0, 3), dtype='int32')
        #self.sa: np.array = np.zeros([], dtype='int32')
        #self.sb: np.array = np.zeros([], dtype='int32')
        #self.sc: np.array = np.zeros([], dtype='int32')

    def add(self, eid: int, pid: int, nids: list[int],
            x: Optional[list[float]], g0: Optional[int],
            wa=None, wb=None, wc=None, tw=None,
            sa: int=0, sb: int=0, sc: int=0,
            ifile: int=0, comment: str='') -> int:
        if wa is None:
            wa = [0., 0., 0.]
        if wb is None:
            wb = [0., 0., 0.]
        if wc is None:
            wc = [0., 0., 0.]
        if tw is None:
            tw = [0., 0., 0.]
        assert isinstance(sa, integer_types), sa
        assert isinstance(sb, integer_types), sb
        assert isinstance(sc, integer_types), sc
        self.cards.append((eid, pid, nids, g0, x,
                           wa, wb, wc, tw,
                           [sa, sb, sc], ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        eid = integer(card, 1, 'eid')
        pid = integer_or_blank(card, 2, 'pid', default=eid)
        ga = integer(card, 3, 'ga')
        gb = integer(card, 4, 'gb')
        gc = integer_or_blank(card, 5, 'gc', default=0)

        # card, eid, x1_default, x2_default, x3_default
        x, g0 = init_x_g0_cbeam3(card, eid, 0., 0., 0.)
        wa = [
            double_or_blank(card, 9, 'w1a', default=0.0),
            double_or_blank(card, 10, 'w2a', default=0.0),
            double_or_blank(card, 11, 'w3a', default=0.0), ]

        wb = [
            double_or_blank(card, 12, 'w1b', default=0.0),
            double_or_blank(card, 13, 'w2b', default=0.0),
            double_or_blank(card, 14, 'w3b', default=0.0), ]

        wc = [
            double_or_blank(card, 15, 'w1c', default=0.0),
            double_or_blank(card, 16, 'w2c', default=0.0),
            double_or_blank(card, 17, 'w3c', default=0.0), ]

        tw = [
            double_or_blank(card, 18, 'twa', 0.),
            double_or_blank(card, 19, 'twb', 0.),
            double_or_blank(card, 20, 'twc', 0.),]

        # TODO: what are the defaults?
        s = [
            integer_or_blank(card, 21, 'sa', default=0),
            integer_or_blank(card, 22, 'sb', default=0),
            integer_or_blank(card, 23, 'sc', default=0), ]
        assert len(card) <= 24, f'len(CBEAM3 card) = {len(card):d}\ncard={card}'
        #return CBEAM3(eid, pid, [ga, gb, gc], x, g0,
                      #wa=wa, wb=wb, wc=wc, tw=tw, s=s, comment=comment)
        self.cards.append((eid, pid, [ga, gb, gc], g0, x,
                           wa, wb, wc, tw,
                           s, ifile, comment))
        self.n += 1
        return self.n - 1

    @Element.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        element_id = np.zeros(ncards, dtype=idtype)
        property_id = np.zeros(ncards, dtype=idtype)
        nodes = np.zeros((ncards, 3), dtype=idtype)
        g0 = np.zeros(ncards, dtype=idtype)
        x = np.full((ncards, 3), np.nan, dtype=fdtype)

        wa = np.zeros((ncards, 3), dtype=fdtype)
        wb = np.zeros((ncards, 3), dtype=fdtype)
        wc = np.zeros((ncards, 3), dtype=fdtype)
        tw = np.zeros((ncards, 3), dtype=fdtype)
        s = np.zeros((ncards, 3), dtype='int32')
        comment = {}
        for icard, card in enumerate(self.cards):
            (eid, pid, nids, g0i, xi,
             wai, wbi, wci, twi, si, ifilei, commenti) = card
            ifile[icard] = ifilei
            element_id[icard] = eid
            property_id[icard] = pid
            nodes[icard, :] = nids
            if g0i in {None, 0, -1}:
                assert xi is not None, xi
                x[icard, :] = xi
            else:
                assert g0i > 0, card
                g0[icard] = g0i

            wa[icard, :] = wai
            wb[icard, :] = wbi
            wc[icard, :] = wci
            tw[icard, :] = twi
            s[icard, :] = si # [sa, sb, sc]

        self._save(element_id, property_id, nodes,
                   g0, x,
                   wa, wb, wc, tw, s, ifile=ifile, comment=comment)
        #beamor = self.model.beamor
        #apply_bar_default(self, beamor)
        self.cards = []

    def _save(self, element_id, property_id, nodes,
              g0, x,
              wa, wb, wc, tw, s, ifile=None, comment=None) -> None:
        ncards = len(element_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.element_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            element_id = np.hstack([self.element_id, element_id])
            property_id = np.hstack([self.property_id, property_id])
            nodes = np.vstack([self.nodes, nodes])
            g0 = np.hstack([self.g0, g0])
            x = np.vstack([self.x, x])
            wa = np.vstack([self.wa, wa])
            wb = np.vstack([self.wb, wb])
            wc = np.vstack([self.wc, wc])
            tw = np.vstack([self.tw, tw])
            s = np.vstack([self.s, s])
        save_ifile_comment(self, ifile, comment)
        self.element_id = element_id
        self.property_id = property_id
        self.nodes = nodes
        self.g0 = g0
        self.x = x

        self.wa = wa
        self.wb = wb
        self.wc = wc
        self.tw = tw
        self.s = s
        self.n = len(property_id)

    def centroid(self) -> np.ndarray:
        centroid = line_centroid(self.model, self.nodes)
        return centroid

    def center_of_mass(self) -> np.ndarray:
        return self.centroid()

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['element_id'].append(self.element_id)
        used_dict['property_id'].append(self.property_id)
        used_dict['node_id'].append(self.nodes.ravel())
        g0 = self.g0[self.is_g0]
        if len(g0):
            used_dict['node_id'].append(g0)

        s = self.s[self.s != 0]
        if len(s):
            used_dict['spoint_id'].append(s)

    def convert(self, xyz_scale: float=1.0,
                mass_scale: float=1.0, **kwargs):
        # easy
        self.wa *= xyz_scale
        self.wb *= xyz_scale
        self.wc *= xyz_scale

        ## TODO: tw??

        ## TODO: probably wrong for CD=1
        self.x *= xyz_scale

    def __apply_slice__(self, elem: CBEAM, i: np.ndarray) -> None:
        elem.ifile = self.ifile[i]
        elem.element_id = self.element_id[i]
        elem.property_id = self.property_id[i]
        elem.nodes = self.nodes[i, :]
        elem.g0 = self.g0[i]
        elem.x = self.x[i, :]
        elem.wa = self.wa[i, :]
        elem.wb = self.wb[i, :]
        elem.wc = self.wc[i, :]
        elem.tw = self.tw[i, :]
        elem.s = self.s[i, :]
        elem.n = len(i)

    def geom_check(self, missing: dict[str, np.ndarray]):
        nid = self.model.grid.node_id
        pids = hstack_msg([prop.property_id for prop in self.allowed_properties],
                          msg=f'no beam properties for {self.type}')
        pids.sort()
        geom_check(self,
                   missing,
                   node=(nid, self.nodes),
                   property_id=(pids, self.property_id))

    @property
    def max_id(self) -> int:
        return max(self.element_id.max(), self.property_id.max(),
                   self.nodes.max(), self.g0.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)

        element_ids = array_str(self.element_id, size=size)
        property_ids = array_str(self.property_id, size=size)
        nodes_ = array_str(self.nodes, size=size)
        was = array_default_float(self.wa, default=0.0, size=size, is_double=False)
        wbs = array_default_float(self.wb, default=0.0, size=size, is_double=False)
        wcs = array_default_float(self.wc, default=0.0, size=size, is_double=False)
        tws = array_default_float(self.tw, default=0.0, size=size, is_double=False)
        ss = array_default_int(self.s, size=size)
        for eid, pid, nodes, g0, x, is_g0, wa, wb, wc, tw, s in zip_longest(
            element_ids, property_ids, nodes_,
            self.g0, self.x, self.is_g0, was, wbs, wcs, tws, ss):

            ga, gb, gc = nodes
            w1a, w2a, w3a = wa
            w1b, w2b, w3b = wb
            w1c, w2c, w3c = wc
            twa, twb, twc = tw
            sa, sb, sc = s
            if is_g0:
                x1 = g0
                x2 = ''
                x3 = ''
            else:
                x1, x2, x3 = x # self.get_x_g0_defaults()

            # offt doesn't exist in NX nastran
            #offt = set_blank_if_default(offt, 'GGG')
            list_fields = ['CBEAM3', eid, pid, ga, gb, gc, x1, x2, x3,
                           w1a, w2a, w3a, w1b, w2b, w3b, w1c, w2c, w3c,
                           twa, twb, twc, sa, sb, sc]
            bdf_file.write(print_card(list_fields))
        return

    @property
    def is_x(self) -> np.ndarray:
        return self.g0 == 0

    @property
    def is_g0(self) -> np.ndarray:
        return ~self.is_x

    @property
    def all_properties(self) -> list[PBEAM3]:
        model = self.model
        return [model.pbeam3]

    @property
    def allowed_properties(self):
        all_properties = self.all_properties
        props = [prop for prop in all_properties if prop.n > 0]
        assert len(props) > 0, f'{self.type}: all_props={all_properties}'
        return props

    def mass_material_id(self) -> np.ndarray:
        material_id = basic_mass_material_id(
            self.property_id, self.allowed_properties, 'CBEAM3')
        return material_id

    def mass(self) -> np.ndarray:
        #pid = self.property_id
        mass_per_length = line_pid_mass_per_length(self.property_id, self.allowed_properties)
        length = self.length()
        mass = mass_per_length * length
        return mass

    def line_vector_length(self) -> tuple[np.ndarray, np.ndarray]:
        line_vector, length = line_vector_length(self.model, self.nodes[:, [0, 1]])
        return line_vector, length

    @property
    def base_nodes(self) -> np.ndarray:
        return self.nodes[:, [0, 1]]

    @property
    def midside_nodes(self) -> np.ndarray:
        return self.nodes[:, 2]

    def geom_check(self, missing: dict[str, np.ndarray]):
        nid = self.model.grid.node_id
        pids = hstack_msg([prop.property_id for prop in self.allowed_properties],
                          msg=f'no shell properties for {self.type}')
        #for prop in self.allowed_properties:
            #print(prop.write(size=8))
        assert len(pids) > 0, self.allowed_properties
        pids.sort()

        base_nodes = self.base_nodes
        midside_nodes = self.midside_nodes
        assert base_nodes is not None
        #print(self.base_nodes)
        geom_check(self,
                   missing,
                   node=(nid, base_nodes), filter_node0=False,
                   property_id=(pids, self.property_id))
        if midside_nodes is not None:
            geom_check(self,
                       missing,
                       node=(nid, midside_nodes), filter_node0=True)

    def area(self) -> np.ndarray:
        model = self.model
        property_id = self.property_id
        allowed_properties = self.allowed_properties

        nelement = len(property_id)
        assert nelement > 0, property_id
        area = np.full(nelement, np.nan, dtype=self.model.fdtype)
        assert len(allowed_properties) > 0, allowed_properties

        for prop in allowed_properties:
            ilookup, iall = searchsorted_filter(prop.property_id, property_id)
            if len(iall) == 0:
                continue
            areai = prop.area()
            area[ilookup] = areai

        assert nelement > 0, nelement
        assert len(area) == nelement, area

        # if np.isnan(mass_per_area.max()):
        # inan = np.isnan(mass_per_area)
        # pid_nan = property_id[inan]
        # raise RuntimeError(f'property_id={pid_nan} has nan mass_per_area')
        return area

    def length(self) -> np.ndarray:
        node_ends = self.nodes[:, [0, 1]]
        missing = np.setdiff1d(node_ends.flatten(), self.model.grid.node_id)
        if len(missing):
            raise RuntimeError(missing)
        length = line_length(self.model, node_ends)
        inan = np.isnan(length)
        if np.any(inan):
            msg = 'CBEAM has nan length\n'
            msg += f'eids={self.element_id[inan]}\n'
            msg += f'nid1={node_ends[inan,0]}\n'
            msg += f'nid2={node_ends[inan,1]}\n'
            raise RuntimeError(msg)
        return length

    def centroid(self) -> np.ndarray:
        centroid = line_centroid(self.model, self.nodes[:, [0, 1]])
        return centroid

    def e_g_nu(self) -> np.ndarray:
        e_g_nu = e_g_nu_from_property_id(self.property_id, self.allowed_properties)
        return e_g_nu

    #def inertia(self) -> np.ndarray:
        #inertia = inertia_from_property_id(self.property_id,
                                           #self.allowed_properties)
        #return inertia

    #def k(self) -> np.ndarray:
        #k1_k2 = k_from_property_id(self.property_id,
                                   #self.allowed_properties)
        #return k1_k2

    #def get_bar_vector(self, xyz1: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        #v, cd = get_bar_vector(self, xyz1)
        #return v, cd

    def get_xyz(self) -> tuple[np.ndarray, np.ndarray]:
        #neids = len(self.element_id)
        grid = self.model.grid
        xyz = grid.xyz_cid0()
        nid = grid.node_id
        inode = np.searchsorted(nid, self.nodes)
        assert np.array_equal(nid[inode], self.nodes)
        in1 = inode[:, 0]
        in2 = inode[:, 1]
        xyz1 = xyz[in1, :]
        xyz2 = xyz[in2, :]
        return xyz1, xyz2

    #def get_axes(self, xyz1: np.ndarray, xyz2: np.ndarray,
                 #) -> tuple[np.ndarray, np.ndarray, np.ndarray,
                            #np.ndarray, np.ndarray, np.ndarray]:
        #log = self.model.log
        #coords = self.model.coord
        ##xyz1, xyz2 = self.get_xyz()

        #neids = xyz1.shape[0]
        #i = xyz2 - xyz1
        #ihat_norm = np.linalg.norm(i, axis=1)
        #assert len(ihat_norm) == neids
        #if min(ihat_norm) == 0.:
            #msg = 'xyz1=%s xyz2=%s\n%s' % (xyz1, xyz2, self)
            #log.error(msg)
            #raise ValueError(msg)
        #i_offset = i / ihat_norm[:, np.newaxis]

        ##log.info(f'x =\n{self.x}')
        ##log.info(f'g0   = {self.g0}')
        #v, cd = self.get_bar_vector(xyz1)
        #cd1 = cd[:, 0]
        #cd2 = cd[:, 1]

        #offt_vector, offt_end_a, offt_end_b = split_offt_vector(self.offt)
        #is_rotate_v_g = (offt_vector == 'G')
        #is_rotate_wa_g = (offt_end_a == 'G')
        #is_rotate_wb_g = (offt_end_b == 'G')

        ##is_rotate_v_b = (offt_vector == 'B')
        ##is_rotate_wa_b = (offt_end_a == 'B')
        ##is_rotate_wb_b = (offt_end_b == 'B')

        #is_rotate_wa_o = (offt_end_a == 'O')
        #is_rotate_wb_o = (offt_end_b == 'O')

        #uofft_vector = np.unique(offt_vector)
        #uofft_end_a = np.unique(offt_end_a)
        #uofft_end_b = np.unique(offt_end_b)

        #msg = ''
        #for i, offt_vectori in enumerate(uofft_vector):
            #if offt_vectori not in 'GB':
                #msg += f'OFFT field[0]={offt_vectori} and must be G/B; offt={self.offt[i]}\n'
        #for i, offt_end_ai in enumerate(uofft_end_a):
            #if offt_end_ai not in 'GBO':
                #msg += f'OFFT field[1]={offt_end_ai} and must be G/B/O; offt={self.offt[i]}\n'
        #for i, offt_end_bi in enumerate(uofft_end_b):
            #if offt_end_bi not in 'GBO':
                #msg += f'OFFT field[2]={offt_end_bi} and must be G/B/O; offt={self.offt[i]}\n'
        #if msg:
            #log.error(msg)
            #raise ValueError(msg)

        ##--------------------------------------------------------------------------
        ## rotate v
        ##log.info(f'offt = {self.offt}')
        ##log.info(f'v0 =\n{v}')
        ##log.info(f'cd =\n{cd}')

        #if np.any(is_rotate_v_g):
            ## end A
            ## global - cid != 0
            #icd1_v_vector = (is_rotate_v_g) & (cd1 != 0)
            #cd1_v_vector = cd1[icd1_v_vector]
            #if np.any(cd1_v_vector):
                ##v[icd1_vector, :] = np.nan
                #cd1_ref: COORD = coords.slice_card_by_id(cd1_v_vector)
                #v1v = v[icd1_v_vector, :]
                #v[icd1_v_vector, :] = cd1_ref.transform_xyz_to_global_assuming_rectangular(v1v)
                #del v1v
            #del icd1_v_vector, cd1_v_vector

        ##elif offt_vector == 'B':
            ## basic - cid = 0
            ##pass

        #if np.any(np.isnan(v.max(axis=1))):
            #raise RuntimeError(f'v = {v}')

        ##--------------------------------------------------------------------------
        ## determine the bar vectors
        ##log.info(f'v =\n{v}')
        ##log.info(f'ihat =\n{i_offset}')
        #ihat = i_offset

        #vnorm = np.linalg.norm(v, axis=1)

        ##if np.any(np.isnan(v.max(axis=1))):
        ##print(f'vnorm = {vnorm}')

        #vhat = v / vnorm[:, np.newaxis] # j
        #z = np.cross(ihat, vhat) # k
        #norm_z = np.linalg.norm(z, axis=1)
        #assert len(norm_z) == neids

        ##if np.any(np.isnan(zhat.max(axis=1))):
        ##print(f'norm_z = {norm_z}')

        #zhat = z / norm_z[:, np.newaxis]
        #yhat = np.cross(zhat, ihat) # j
        #norm_i = np.linalg.norm(ihat, axis=1)
        #norm_yhat = np.linalg.norm(yhat, axis=1)
        #xform_offset = np.dstack([ihat, yhat, zhat]) # 3x3 unit matrix
        ##del ihat, yhat, zhat, norm_z, norm_yhat

        #if np.any(np.isnan(yhat.max(axis=1))):
            #self.model.log.error(f'norm_yhat = {norm_yhat}')

        #del norm_i, norm_z, norm_yhat
        ##aaa
        ##--------------------------------------------------------------------------
        ## rotate wa
        ## wa defines the offset at end A
        #wa = self.wa.copy()  # we're going to be inplace hacking it, so copy :)

        #if np.any(is_rotate_wa_g):
            #icd1_vector = (is_rotate_wa_g) & (cd1 != 0)
            #cd1_vector = cd1[icd1_vector]
            #if np.any(icd1_vector):
                #cd1_ref = coords.slice_card_by_id(cd1_vector)
                #wai1 = wa[icd1_vector, :]
                #wai2 = cd1_ref.transform_xyz_to_global_assuming_rectangular(wai1)
                ##print('eids.shape =', self.element_id.shape)
                ##print('len(cd1_vector) =', len(cd1_vector))
                ##print('icd1_vector.shape =', icd1_vector.shape)
                ##print('is_rotate_wa.shape =', is_rotate_wa.shape)
                ##print('wai1.shape =', wai1.shape)
                ##print('wai2.shape =', wai2.shape)
                ##print('wa.shape =', wa.shape)
                #wa[icd1_vector, :] = wai2
            #del cd1_vector, icd1_vector
        ##elif offt_end_a == 'B':
            ##pass
        #if np.any(is_rotate_wa_o):
            ## rotate point wa from the local frame to the global frame
            ##wa = wa @ xform_offset
            #wao1 = wa[is_rotate_wa_o, :]
            #To = xform_offset[is_rotate_wa_o, :, :]
            #wao = np.einsum('ni,nij->nj', wao1, To)
            #wa[is_rotate_wa_o, :] = wao
            #del wao1, To, wao

        #assert not np.isnan(np.max(wa)), wa

        ##--------------------------------------------------------------------------
        ## rotate wb
        ## wb defines the offset at end B
        #wb = self.wb.copy()  # we're going to be inplace hacking it, so copy :)
        #if np.any(is_rotate_wb_g):
            #icd2_vector = (is_rotate_wb_g) & (cd2 != 0)
            #cd2_vector = cd2[icd2_vector]
            ##cd2_vector = cd2[is_rotate_wb]
            ##icd2_vector = (cd2_vector != 0)
            #if np.any(icd2_vector):
                ## MasterModelTaxi
                ##wb = cd2_ref.transform_node_to_global_assuming_rectangular(wb)
                #cd2_ref = coords.slice_card_by_id(cd2_vector)
                #wbi1 = wb[icd2_vector, :]
                #wbi2 = cd2_ref.transform_xyz_to_global_assuming_rectangular(wbi1)
                #wb[icd2_vector, :] = wbi2
            #del cd2_vector, icd2_vector
        ##elif offt_end_b == 'B':
            ##pass

        #if np.any(is_rotate_wb_o):
            ## rotate point wb from the local frame to the global frame

            #wbo1 = wb[is_rotate_wb_o, :]
            #To = xform_offset[is_rotate_wb_o, :, :]
            #wbo = np.einsum('ni,nij->nj', wbo1, To)
            #wb[is_rotate_wb_o, :] = wbo
            #del wbo1, To, wbo
            ##wb = wb @ xform_offset
            ##ib = n2 + wb

        #assert not np.isnan(np.max(wb)), wb

        ##ihat = xform[0, :]
        ##yhat = xform[1, :]
        ##zhat = xform[2, :]
        ##wa, wb, _ihat, jhat, khat = out

        ## we finally have the nodal coordaintes!!!! :)
        #return v, ihat, yhat, zhat, wa, wb

    #def check_missing_ids(self, property_id: np.ndarray):
        #missing_coords = np.setdiff1d(coord_id, self.coord_id)
        #if len(missing_coords):
            #raise RuntimeError(f'coords={missing_coords} not found in {self.coord_id}')

    #def center_of_mass(self) -> np.ndarray:
        ##self.check_missing(self.property_id)
        #log = self.model.log

        #xyz1, xyz2 = self.get_xyz()
        #neids = xyz1.shape[0]
        #centroid = (xyz1 + xyz2) / 2.
        #assert centroid.shape[0] == self.nodes.shape[0]
        #assert not np.isnan(np.max(xyz1)), xyz1
        #assert not np.isnan(np.max(xyz2)), xyz2

        #v, ihat, jhat, khat, wa, wb = self.get_axes(xyz1, xyz2)

        ## we finally have the nodal coordaintes!!!! :)
        #p1 = xyz1 + wa
        #p2 = xyz2 + wb
        ## ----------------------------------
        ## now some mass properties :(
        #mass_per_length = np.full(neids, np.nan, dtype='float64')
        #nsm_per_length = np.full(neids, np.nan, dtype='float64')
        #nsm_centroid = np.full((neids, 3), np.nan, dtype='float64')

        ##log.debug(f'property_id = {self.property_id}')
        #for prop in self.allowed_properties:
            #pids_common = np.intersect1d(prop.property_id, self.property_id)
            ##ind = prop.property_id[ipid]
            #if len(pids_common) == 0:
                #log.debug(f'  skipping {prop.type}; pids={prop.property_id}')
                #continue

            #if 0:
                #ipid = np.searchsorted(prop.property_id, self.property_id)
                #ipid = ipid[ipid < len(prop.property_id)]
                #if len(ipid) == 0:
                    #log.warning(f'skipping {prop.type}; pids={prop.property_id}')
                    #continue
                #is_valid = (prop.property_id[ipid] == self.property_id)
                #ipid = ipid[is_valid]
            #else:
                #ipid = np.array([i for i, pid  in enumerate(self.property_id)
                                 #if pid in prop.property_id])
                #if len(ipid) == 0:
                    #log.warning(f'skipping {prop.type}; pids={prop.property_id}')
                    #continue

            #prop2 = prop.slice_card_by_property_id(pids_common)
            #log.info(f'running...{prop.type}: pids={prop.property_id}')
            #if prop.type == 'PBEAM':
                ##ipid = prop.index(self.property_id)
                ##ipid = np.array([pid for pid in self.property_id
                                 ##if pid in pids_common])
                ##ipid = prop.index(pids_common, assume_sorted=True,
                                  ##inverse=False)
                ##ipidrev = prop.index(pids_common, assume_sorted=True,
                                     ##inverse=True)
                ##prop2 = prop.slice_card_by_id(ipid)
                #m1a = prop2.m1a
                #m1b = prop2.m1b
                #m2a = prop2.m2a
                #m2b = prop2.m2b
                ##rho = prop2.rho()

                ## we don't call the MassPerLength method so we can put the NSM centroid
                ## on a different axis (the PBEAM is weird)
                #mass_per_lengths_, nsm_per_lengths_ = prop2.rhoarea_nsm()

                ##ipidrev2 = np.zeros(neids, )
                #for jpid, pid, mpl, nsmpl in zip(count(), pids_common,
                                                 #mass_per_lengths_, nsm_per_lengths_):
                    #iipid = np.where(self.property_id == pid)[0]
                    #if len(iipid) == 0:
                        #log.warning(f'  skipping {prop.type}; pid={pid}')
                        #continue
                    ##ipidrev2.append(_pid)
                    ##log.debug(f'iipid = {iipid}')

                    #nsm_n1 = (p1[iipid, :] + jhat[iipid, :] * m1a[jpid] + khat[iipid, :] * m2a[jpid])
                    #nsm_n2 = (p2[iipid, :] + jhat[iipid, :] * m1b[jpid] + khat[iipid, :] * m2b[jpid])

                    ##log.debug(f'  jhat={jhat}')
                    ##log.debug(f'  khat={khat}')
                    ##log.debug(f'  m1a={m1a}')
                    ##log.debug(f'  m2a={m2a}')
                    ##log.debug(f'  m1b={m1b}')
                    ##log.debug(f'  m2b={m2b}')

                    ##print("nsm_per_length=%s" % nsm_per_length)
                    ##log.debug('  nsm_n1=%s' % nsm_n1)
                    ##log.debug('  nsm_n2=%s' % nsm_n2)
                    #nsm_centroid[iipid] = (nsm_n1 + nsm_n2) / 2.
                    #mass_per_length[iipid] = mpl
                    #nsm_per_length[iipid] = nsmpl
                    ##nsm_centroid[iipid] = 0.

                ##if nsm != 0.:
                    ##p1_nsm = p1 + prop.ma
                    ##p2_nsm = p2 + prop.mb
            #elif prop.type == 'PBEAML':
                #prop2 = prop.slice_card_by_property_id(pids_common)
                #mass_per_lengths_ = prop2.mass_per_length()
                #for jpid, pid, mpl in zip(count(), pids_common, mass_per_lengths_):
                    #iipid = np.where(self.property_id == pid)[0]
                    #if len(iipid) == 0:
                        #log.warning(f'  skipping {prop.type}; pid={pid}')
                        #continue
                    #mass_per_length[iipid] = mpl

                    ##mass_per_length = prop.MassPerLength() # includes simplified nsm
                    #nsm_centroid[iipid, :] = (p1[iipid, :] + p2[iipid, :]) / 2.

                    ## mass_per_length already includes nsm
                    #nsm_per_length[iipid] = 0.

                ##print('mass_per_lengths=%s nsm_per_lengths=%s' % (
                    ##mass_per_lengths, nsm_per_lengths))
                ##print('mass_per_length=%s nsm_per_length=%s' % (
                    ##mass_per_length, nsm_per_length))
            #elif prop.type == 'PBCOMP':
                #prop2 = prop.slice_card_by_property_id(pids_common)
                #mass_per_lengths_ = prop2.mass_per_length()
                #m1s = prop2.m1
                #m2s = prop2.m2
                #for jpid, pid, mpl, m1, m2 in zip(count(), pids_common,
                                                  #mass_per_lengths_, m1s, m2s):
                    #iipid = np.where(self.property_id == pid)[0]
                    #if len(iipid) == 0:
                        #log.warning(f'  skipping {prop.type}; pid={pid}')
                        #continue
                    #mass_per_length[iipid] = mpl

                    ## already accounted for in mass_per_length
                    #nsm_per_length[iipid] = 0.0

                    #nsm_n1 = (p1[iipid, :] + jhat[iipid, :] * m1 + khat[jpid, :] * m2)
                    #nsm_n2 = (p2[iipid, :] + jhat[iipid, :] * m1 + khat[jpid, :] * m2)
                    #nsm_centroid[iipid, :] = (nsm_n1 + nsm_n2) / 2.
            ##elif prop.type == 'PBMSECT':
                ##continue
                ##mass_per_length = prop.MassPerLength()
                ##m = mass_per_length * length
                ##nsm = prop.nsm
            #elif prop.type == 'PBMSECT':
                #raise RuntimeError(prop)
                ##mass_per_length = 0.  ## TODO: fix me
                ##nsm_per_length = prop.nsm
                ##nsm_centroid = (p1 + p2) / 2.
            #else:
                #raise NotImplementedError(prop.type)

            #assert isinstance(mass_per_length, np.ndarray), mass_per_length
            #assert isinstance(nsm_per_length, np.ndarray), nsm_per_length
            #assert nsm_centroid.shape == (self.n, 3), nsm_centroid.shape

        #if np.isnan(nsm_centroid.max()):
            #inan = np.isnan(nsm_centroid.max(axis=1))
            #assert len(inan) == len(self.element_id)
            ##eid = self.element_id[inan]
            #pid = self.property_id[inan]
            #upid = np.unique(pid)
            ##eid_pid = np.column_stack([eid, pid])
            ##'[eid,pid]={eid_pid}\n'
            #raise RuntimeError(f'nan nsm_centroids for upids={upid}')

        #assert not np.isnan(mass_per_length.max()), mass_per_length
        #assert not np.isnan(nsm_per_length.max()), nsm_per_length
        #total_mass = mass_per_length + nsm_per_length

        #assert centroid.shape == (self.n, 3), centroid.shape
        #if np.abs(total_mass).sum() == 0.0:
            #return centroid

        #center_of_mass = (centroid * mass_per_length[:, np.newaxis] + nsm_centroid * nsm_per_length[:, np.newaxis]) / total_mass[:, np.newaxis]
        #assert not np.isnan(center_of_mass.max()), center_of_mass
        #assert mass_per_length.shape == (self.n, ), mass_per_length.shape
        #assert nsm_per_length.shape == (self.n, ), nsm_per_length.shape
        #assert total_mass.shape == (self.n, ), total_mass.shape
        #assert nsm_centroid.shape == (self.n, 3), nsm_centroid.shape
        #assert center_of_mass.shape == (self.n, 3), center_of_mass.shape
        #return center_of_mass
        ##return self.centroid()

    #def area(self) -> np.ndarray:
        #pid = self.property_id
        #area = np.full(len(pid), np.nan, dtype='float64')
        #log = self.model.log
        #for prop in self.allowed_properties:
            #i_lookup, i_all = searchsorted_filter(prop.property_id, pid, msg='')
            #if len(i_lookup) == 0:
                #continue
            ## we're at least using some properties
            #areai = prop.area()
            #area_all = areai[i_all]
            #inan = np.isnan(area_all)
            #if np.any(inan):
                #msg = f'{prop.type} has nan area for property_ids={prop.property_id[inan]}\n'
                #log.warning(msg)

            #area[i_lookup] = areai[i_all]

        #inan = np.isnan(area)
        #if np.any(inan):
            #msg = 'CBEAM has nan area\n'
            #msg += f'eids={self.element_id[inan]}\n'
            #msg += f'pid={self.property_id[inan]}\n'
            #msg += f'all_properties={self.all_properties}'
            ##msg += f'As={self.nodes[inan]}\n'
            #self.model.log.error(msg)
            #if not self.model.allow_nan_area:
                #raise RuntimeError(msg)
        #return area

    def volume(self) -> np.ndarray:
        A = self.area()
        L = self.length()
        return A * L

    #@property
    #def is_offt(self) -> np.ndarray:
        #is_offt = (self.bit == -1)
        #return is_offt

    #@property
    #def is_bit(self) -> np.ndarray:
        #return not self.is_offt


class PBEAM3(Property):
    """
    MSC
    +--------+----------+---------+---------+----------+---------+---------+----------+----------+
    |    1   |     2    |    3    |    4    |     5    |    6    |    7    |     8    |     9    |
    +========+==========+=========+=========+==========+=========+=========+==========+==========+
    | PBEAM3 |    PID   |   MID   |   A(A)  |   IZ(A)  |  IY(A)  |  IYZ(A) |   J(A)   |  NSM(A)  |
    +--------+----------+---------+---------+----------+---------+---------+----------+----------+
    |        |   CY(A)  |  CZ(A)  |  DY(A)  |   DZ(A)  |  EY(A)  |  EZ(A)  |   FY(A)  |   FZ(A)  |
    +--------+----------+---------+---------+----------+---------+---------+----------+----------+
    |        |   SO(B)  |         |   A(B)  |   IZ(B)  |  IY(B)  |  IYZ(B) |   J(B)   |  NSM(B)  |
    +--------+----------+---------+---------+----------+---------+---------+----------+----------+
    |        |   CY(B)  |  CZ(B)  |  DY(B)  |   DZ(B)  |  EY(B)  |  EZ(B)  |   FY(B)  |   FZ(B)  |
    +--------+----------+---------+---------+----------+---------+---------+----------+----------+
    |        |   SO(C)  |         |   A(C)  |   IZ(C)  |  IY(C)  |  IYZ(C) |   J(C)   |  NSM(C)  |
    +--------+----------+---------+---------+----------+---------+---------+----------+----------+
    |        |   CY(C)  |  CZ(C)  |  DY(C)  |   DZ(C)  |  EY(C)  |  EZ(C)  |   FY(C)  |   FZ(C)  |
    +--------+----------+---------+---------+----------+---------+---------+----------+----------+
    |        |    KY    |   KZ    |  NY(A)  |   NZ(A)  |  NY(B)  |  NZ(B)  |   NY(C)  |   NZ(C)  |
    +--------+----------+---------+---------+----------+---------+---------+----------+----------+
    |        |  MY(A)   |  MZ(A)  |  MY(B)  |   MZ(B)  |  MY(C)  |  MZ(C)  |  NSIY(A) |  NSIZ(A) |
    +--------+----------+---------+---------+----------+---------+---------+----------+----------+
    |        | NSIYZ(A) | NSIY(B) | NSIZ(B) | NSIYZ(B) | NSIY(C) | NSIZ(C) | NSIYZ(C) |   CW(A)  |
    +--------+----------+---------+---------+----------+---------+---------+----------+----------+
    |        |   CW(B)  |  CW(C)  |  STRESS |          |         |         |          |          |
    +--------+----------+---------+---------+----------+---------+---------+----------+----------+
    |        |   WC(A)  |  WYC(A) |  WZC(A) |   WD(A)  |  WYD(A) |  WZD(A) |   WE(A)  |  WYE(A)  |
    +--------+----------+---------+---------+----------+---------+---------+----------+----------+
    |        |  WZE(A)  |  WF(A)  |  WYF(A) |  WZF(A)  |  WC(B)  |  WYC(B) |  WZC(B)  |   WD(B)  |
    +--------+----------+---------+---------+----------+---------+---------+----------+----------+
    |        |  WYD(B)  |  WZD(B) |  WE(B)  |  WYE(B)  |  WZE(B) |  WF(B)  |  WYF(B)  |  WZF(B)  |
    +--------+----------+---------+---------+----------+---------+---------+----------+----------+
    |        |   WC(C)  |  WYC(C) |  WZC(C) |   WD(C)  |  WYD(C) |  WZD(C) |  WE(C)   |  WYE(C)  |
    +--------+----------+---------+---------+----------+---------+---------+----------+----------+
    |        |  WZE(C)  |  WF(C)  |  WYF(C) |  WZF(C)  |         |         |          |          |
    +--------+----------+---------+---------+----------+---------+---------+----------+----------+

    """
    # _show_attributes = ['property_id', 'material_id', 't',
    #                     'twelveIt3', 'tst', 'nsm', 'z']
    _skip_equal_check = ['allowed_materials']
    @Property.clear_check
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.property_id = np.array([], dtype='int32')
        self.material_id = np.zeros((0, 4), dtype='int32')

        self.so = np.zeros((0, 3), dtype='|U4')
        self.cy = np.zeros(0, dtype=fdtype)
        self.cz = np.zeros(0, dtype=fdtype)

        self.cy = np.zeros(0, dtype=fdtype)
        self.cz = np.zeros(0, dtype=fdtype)

        self.area = np.zeros(0, dtype=fdtype)
        self.iy = np.zeros(0, dtype=fdtype)
        self.iz = np.zeros(0, dtype=fdtype)
        self.iyz = np.zeros(0, dtype=fdtype)
        self.nsm = np.zeros(0, dtype=fdtype)

        self.dy = np.zeros(0, dtype=fdtype)
        self.dz = np.zeros(0, dtype=fdtype)

        self.ey = np.zeros(0, dtype=fdtype)
        self.ez = np.zeros(0, dtype=fdtype)

        self.fy = np.zeros(0, dtype=fdtype)
        self.fz = np.zeros(0, dtype=fdtype)

        #spots = ('C', 'D', 'E', 'F')
        self.w = np.zeros((0, 4), dtype=fdtype)
        self.wy = np.zeros((0, 4), dtype=fdtype)
        self.wz = np.zeros((0, 4), dtype=fdtype)

    def add(self, pid: int, mid: int,
            area, iz, iy, iyz=None, j=None, nsm=None,
            so=None,
            cy=None, cz=None, dy=None, dz=None,
            ey=None, ez=None, fy=None, fz=None,
            cw=None,
            ky: float=1.0, kz: float=1.0,
            ny=None, nz=None,
            my=None, mz=None,
            w=None, wy=None, wz=None,
            nsiy=None, nsiz=None, nsiyz=None,
            stress: str='GRID',
            ifile: int=0, comment: str=''):
        """
        Creates a PBEAM3 card

        Parameters
        ----------
        pid : int
            property id
        mid : int
            defines material; MAT1
        nsm : float; default=0.0
            non-structural mass per unit area
        comment : str; default=''
            a comment for the card

        """
        fdtype = self.model.fdtype
        if so is None:
            so = np.array(['YES', 'YES', 'YES'], dtype='|U4')
        if cy is None:
            cy = np.zeros(3, dtype=fdtype)
        if cz is None:
            cz = np.zeros(3, dtype=fdtype)

        if cy is None:
            cy = np.zeros(3, dtype=fdtype)
        if cz is None:
            cz = np.zeros(3, dtype=fdtype)

        if iy is None:
            iy = np.zeros(3, dtype=fdtype)
        if iz is None:
            iz = np.zeros(3, dtype=fdtype)
        if iyz is None:
            iyz = np.zeros(3, dtype=fdtype)
        if nsm is None:
            nsm = np.zeros(3, dtype=fdtype)

        if dy is None:
            dy = np.zeros(3, dtype=fdtype)
        if dz is None:
            dz = np.zeros(3, dtype=fdtype)

        if ey is None:
            ey = np.zeros(3, dtype=fdtype)
        if ez is None:
            ez = np.zeros(3, dtype=fdtype)

        if fy is None:
            fy = np.zeros(3, dtype=fdtype)
        if fz is None:
            fz = np.zeros(3, dtype=fdtype)

        if cw is None:
            cw = np.zeros(3, dtype=fdtype)

        if ny is None:
            ny = np.zeros(3, dtype=fdtype)
        if nz is None:
            nz = np.zeros(3, dtype=fdtype)
        if my is None:
            my = np.zeros(3, dtype=fdtype)
        if mz is None:
            mz = np.zeros(3, dtype=fdtype)

        if nsiy is None:
            nsiy = np.zeros(3, dtype=fdtype)
        if nsiz is None:
            nsiz = np.zeros(3, dtype=fdtype)
        if nsiyz is None:
            nsiyz = np.zeros(3, dtype=fdtype)

        #spots = ('C', 'D', 'E', 'F')
        if w is None:
            w = np.zeros((3, 4), dtype=fdtype)
        if wy is None:
            wy = np.zeros((3, 4), dtype=fdtype)
        if wz is None:
            wz = np.zeros((3, 4), dtype=fdtype)

        # self.cards.append((pid, mid, A, iz, iy, iyz, j, nsm,
        #                    cy, cz, dy, dz, ey, ez, fy, fz,
        #                    ifile, comment))
        card = (
            pid, mid, area, iz, iy, iyz, j, nsm,
            so, cy, cz, dy, dz, ey, ez, fy, fz,
            ky, kz,
            ny, nz, my, mz,
            nsiy, nsiz, nsiyz,
            cw, stress,
            w, wy, wz,
            ifile, comment,
        )
        assert ky > 0.0, ky
        self.cards.append(card)
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int,
                 comment: str='') -> int:
        fdtype = self.model.fdtype
        if self.debug:
            self.model.log.debug(f'adding card {card}')
        """
        Adds a PBEAM3 card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        #PID MID A(A) IZ(A) IY(A) IYZ(A) J(A) NSM(A)
        pid = integer(card, 1, 'pid')
        mid = integer(card, 2, 'mid')

        area = [double(card, 3, 'A')]
        iz = [double(card, 4, 'Iz')]
        iy = [double(card, 5, 'Iy')]
        iyz = [double_or_blank(card, 6, 'Iyz', default=0.0)]
        j = [double_or_blank(card, 7, 'J', iy[0] + iz[0])]
        nsm = [double_or_blank(card, 8, 'nsm', default=0.0)]

        #CY(A) CZ(A) DY(A) DZ(A) EY(A) EZ(A) FY(A) FZ(A)
        cy = [double_or_blank(card, 9, 'cy', default=0.)]
        cz = [double_or_blank(card, 10, 'cz', default=0.)]

        dy = [double_or_blank(card, 11, 'dy', default=0.)]
        dz = [double_or_blank(card, 12, 'dz', default=0.)]

        ey = [double_or_blank(card, 13, 'ey', default=0.)]
        ez = [double_or_blank(card, 14, 'ez', default=0.)]

        fy = [double_or_blank(card, 15, 'fy', default=0.)]
        fz = [double_or_blank(card, 16, 'fz', default=0.)]

        #SO(B)        A(B) IZ(B) IY(B) IYZ(B)  J(B) NSM(B)
        #CY(B) CZ(B) DY(B) DZ(B) EY(B)  EZ(B) FY(B)  FZ(B)

        #SO(C)        A(C) IZ(C) IY(C) IYZ(C) J(C)  NSM(C)
        #CY(C) CZ(C) DY(C) DZ(C) EY(C)  EZ(C) FY(C)  FZ(C)

        so = ['YES']
        locations = ['B', 'C']
        for i, location in enumerate(locations):
            offset = 17 + i * 16
            so.append(string_or_blank(card, offset, 'SO_%s' % location, default='YESA'))

            area.append(double_or_blank(card, offset + 2, 'area_%s' % location, default=area[0]))
            iz.append(double_or_blank(card, offset + 3, 'Iz', default=iz[0]))
            iy.append(double_or_blank(card, offset + 4, 'Iy', default=iy[0]))
            iyz.append(double_or_blank(card, offset + 5, 'Iyz', default=iyz[0]))
            j.append(double_or_blank(card, offset + 6, 'J', default=j[0]))
            nsm.append(double_or_blank(card, offset + 7, 'nsm', default=nsm[0]))

            cy.append(double_or_blank(card, offset + 8, 'cy', default=0.))
            cz.append(double_or_blank(card, offset + 9, 'cz', default=0.))

            dy.append(double_or_blank(card, offset + 10, 'dy', default=0.))
            dz.append(double_or_blank(card, offset + 11, 'dz', default=0.))

            ey.append(double_or_blank(card, offset + 12, 'ey', default=0.))
            ez.append(double_or_blank(card, offset + 13, 'ez', default=0.))

            fy.append(double_or_blank(card, offset + 14, 'fy', default=0.))
            fz.append(double_or_blank(card, offset + 15, 'fz', default=0.))

        #KY       KZ      NY(A)   NZ(A)    NY(B)   NZ(B)   NY(C)    NZ(C)
        #MY(A)    MZ(A)   MY(B)   MZ(B)    MY(C)   MZ(C)   NSIY(A)  NSIZ(A)
        #NSIYZ(A) NSIY(B) NSIZ(B) NSIYZ(B) NSIY(C) NSIZ(C) NSIYZ(C) CW(A)
        #CW(B)    CW(C)   STRESS

        ifield = 49
        ky = double_or_blank(card, ifield, 'Ky', default=1.0)
        kz = double_or_blank(card, ifield + 1, 'Kz', default=1.0)
        ifield += 2
        assert ky > 0.0, ky

        locations = ['A', 'B', 'C']
        ny = []
        nz = []
        for i, location in enumerate(locations):
            if i == 0:
                nyi = double_or_blank(card, ifield, 'NY(%s)' % location, default=0.0)
                nzi = double_or_blank(card, ifield + 1, 'NZ(%s)' % location, default=0.0)
            else:
                nyi = double_or_blank(card, ifield, 'NY(%s)' % location, default=ny[0])
                nzi = double_or_blank(card, ifield + 1, 'NZ(%s)' % location, default=nz[0])
            ny.append(nyi)
            nz.append(nzi)
            ifield += 2

        my = []
        mz = []
        for i, location in enumerate(locations):
            if i == 0:
                myi = double_or_blank(card, ifield, 'MY(%s)' % location, default=0.0)
                mzi = double_or_blank(card, ifield + 1, 'MZ(%s)' % location, default=0.0)
            else:
                myi = double_or_blank(card, ifield, 'MY(%s)' % location, default=my[0])
                mzi = double_or_blank(card, ifield + 1, 'MZ(%s)' % location, default=mz[0])
            my.append(myi)
            mz.append(mzi)
            ifield += 2

        nsiy = []
        nsiz = []
        nsiyz = []
        for i, location in enumerate(locations):
            if i == 0:
                nsiyi = double_or_blank(card, ifield, 'NSIY(%s)' % location, default=0.0)
                nsizi = double_or_blank(card, ifield + 1, 'NSIZ(%s)' % location, default=0.0)
                nsiyzi = double_or_blank(card, ifield + 2, 'NSIYZ(%s)' % location, default=0.0)
            else:
                nsiyi = double_or_blank(card, ifield, 'NSIY(%s)' % location, default=nsiy[0])
                nsizi = double_or_blank(card, ifield + 1, 'NSIZ(%s)' % location, default=nsiz[0])
                nsiyzi = double_or_blank(card, ifield + 2, 'NSIYZ(%s)' % location, default=nsiyz[0])
            nsiy.append(nsiyi)
            nsiz.append(nsizi)
            nsiyz.append(nsiyzi)
            ifield += 3

        cw = []
        for location in locations:
            cwi = double_or_blank(card, ifield, 'CW(%s)' % location, default=0.0)
            cw.append(cwi)
            ifield += 1
        stress = string_or_blank(card, ifield, 'STRESS',
                                 default='GRID')
        ifield += 6

        # WC(A)  WYC(A) WZC(A) WD(A)  WYD(A) WZD(A) WE(A)  WYE(A)
        # WZE(A) WF(A)) WYF(A) WZF(A) WC(B)  WYC(B) WZC(B) WD(B)
        # WYD(B) WZD(B) WE(B)  WYE(B) WZE(B) WF(B)  WYF(B) WZF(B)
        # WC(C)  WYC(C) WZC(C) WD(C)  WYD(C) WZD(C) WE(C)  WYE(C)
        # WZE(C) WF(C)  WYF(C) WZF(C)

        spots = ('C', 'D', 'E', 'F')
        w = np.zeros((3, 4), dtype=fdtype)
        wy = np.zeros((3, 4), dtype=fdtype)
        wz = np.zeros((3, 4), dtype=fdtype)
        for iloc, location in enumerate(locations):
            for ispot, spot in enumerate(spots):
                wi = double_or_blank(card, ifield, 'W%s(%s)' % (spot, location), default=0.0)
                wyi = double_or_blank(card, ifield + 1, 'WY%s(%s)' % (spot, location), default=0.0)
                wzi = double_or_blank(card, ifield + 2, 'WZ%s(%s)' % (spot, location), default=0.0)
                w[iloc, ispot] = wi
                wy[iloc, ispot] = wyi
                wz[iloc, ispot] = wzi
                ifield += 3
        assert len(card) <= 76, f'len(PBEAM3 card) = {len(card):d}\ncard={card}'
        # return PBEAM3(pid, mid, area, iz, iy, iyz, j, nsm=nsm,
        #               so=so,
        #               cy=cy, cz=cz, dy=dy, dz=dz, ey=ey, ez=ez, fy=fy, fz=fz,
        #               ky=ky, kz=kz,
        #               ny=ny, nz=nz, my=my, mz=mz,
        #               nsiy=nsiy, nsiz=nsiz, nsiyz=nsiyz,
        #               cw=cw, stress=stress,
        #               w=w, wy=wy, wz=wz,
        #               comment=comment)
        assert ky > 0.0, ky
        card = (pid, mid, area, iz, iy, iyz, j, nsm,
                so, cy, cz, dy, dz, ey, ez, fy, fz,
                ky, kz,
                ny, nz, my, mz,
                nsiy, nsiz, nsiyz,
                cw, stress,
                w, wy, wz,
                ifile, comment)
        self.cards.append(card)
        self.n += 1
        return self.n - 1

    @Property.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        property_id = np.zeros(ncards, dtype=idtype)
        material_id = np.zeros(ncards, dtype=idtype)
        ky = np.zeros(ncards, dtype=fdtype)
        kz = np.zeros(ncards, dtype=fdtype)

        # area, iz, iy, iyz, j, nsm,
        # so, cy, cz, dy, dz, ey, ez, fy, fz,
        # ky, kz,
        # ny, nz, my, mz,
        area = np.zeros((ncards, 3), dtype=fdtype)
        iy = np.zeros((ncards, 3), dtype=fdtype)
        iz = np.zeros((ncards, 3), dtype=fdtype)
        iyz = np.zeros((ncards, 3), dtype=fdtype)
        j = np.zeros((ncards, 3), dtype=fdtype)
        nsm = np.zeros((ncards, 3), dtype=fdtype)

        cw = np.zeros((ncards, 3), dtype=fdtype)
        sout = np.zeros((ncards, 3), dtype='|U8')

        ny = np.zeros((ncards, 3), dtype=fdtype)
        nz = np.zeros((ncards, 3), dtype=fdtype)
        my = np.zeros((ncards, 3), dtype=fdtype)
        mz = np.zeros((ncards, 3), dtype=fdtype)

        stress = np.zeros(ncards, dtype='|U8')
        w = np.zeros((ncards, 12), dtype=fdtype)
        wy = np.zeros((ncards, 12), dtype=fdtype)
        wz = np.zeros((ncards, 12), dtype=fdtype)

        nsiy = np.zeros((ncards, 3), dtype=fdtype)
        nsiz = np.zeros((ncards, 3), dtype=fdtype)
        nsiyz = np.zeros((ncards, 3), dtype=fdtype)
        comment = {}
        for icard, card in enumerate(self.cards):
            (pid, mid, areai, izi, iyi, iyzi, ji, nsmi,
             soi, cyi, czi, dyi, dzi, eyi, ezi, fyi, fzi,
             kyi, kzi,
             nyi, nzi, myi, mzi,
             nsiy_i, nsiz_i, nsiyz_i,
             cwi, stressi,
             wi, wyi, wzi,
             ifilei, commenti) = card
            assert kyi > 0.0, kyi
            property_id[icard] = pid
            material_id[icard] = mid
            area[icard, :] = areai
            iy[icard, :] = iyi
            iz[icard, :] = izi
            iyz[icard, :] = iyzi
            j[icard, :] = ji
            nsm[icard, :] = nsmi

            ky[icard] = kyi
            kz[icard] = kzi
            my[icard] = myi
            mz[icard] = mzi
            ny[icard] = nyi
            nz[icard] = nzi

            sout[icard, :] = soi
            stress[icard] = stressi
            w[icard, :] = wi.ravel()
            wy[icard, :] = wyi.ravel()
            wz[icard, :] = wzi.ravel()
            nsiy[icard, :] = nsiy_i
            nsiz[icard, :] = nsiz_i
            nsiyz[icard, :] = nsiyz_i

            cw[icard, :] = cwi
            if commenti:
                comment[pid] = commenti
        self._save(property_id, material_id,
                   area, iy, iz, iyz, j, nsm,
                   ky, kz, sout,
                   ny, nz, my, nz,
                   nsiy, nsiz, nsiyz,
                   cw, stress, w, wy, wz,
                   ifile=ifile, comment=comment)
        self.sort()
        self.cards = []

    def _save(self, property_id, material_id,
              area, iy, iz, iyz, j, nsm,
              ky, kz, sout,
              ny, nz, my, mz,
              nsiy, nsiz, nsiyz,
              cw, stress,
              w, wy, wz,
              ifile=None, comment: Optional[dict[int, str]]=None) -> None:
        ncards = len(property_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.property_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            property_id = np.hstack([self.property_id, property_id])
            material_id = np.hstack([self.material_id, material_id])
            area = np.vstack([self._area, area])
            iy = np.vstack([self.iy, iy])
            iz = np.vstack([self.iz, iz])
            iyz = np.vstack([self.iyz, iyz])
            j = np.vstack([self.j, j])
            nsm = np.vstack([self._nsm, nsm])
            ky = np.hstack([self.ky, ky])
            kz = np.hstack([self.kz, kz])
            sout = np.vstack([self.sout, sout])
            ny = np.vstack([self.ny, ny])
            nz = np.vstack([self.nz, nz])
            my = np.vstack([self.my, my])
            mz = np.vstack([self.mz, mz])
            nsiy = np.vstack([self.nsiy, nsiy])
            nsiz = np.vstack([self.nsiz, nsiz])
            nsiyz = np.vstack([self.nsiyz, nsiyz])
            cw = np.vstack([self.cw, cw])
            stress = np.hstack([self.stress, stress])
            w = np.vstack([self.w, w])
            wy = np.vstack([self.wy, wy])
            wz = np.vstack([self.wz, wz])

        save_ifile_comment(self, ifile, comment)
        self.property_id = property_id
        self.material_id = material_id
        assert area.min() >= 0., area
        assert nsm.min() >= 0., nsm
        self._area = area
        self.iy = iy
        self.iz = iz
        self.iyz = iyz
        self.j = j
        self._nsm = nsm
        self.sout = sout
        assert np.all(np.isfinite(ky)), ky
        self.ky = ky
        self.kz = kz
        self.ny = ny
        self.nz = nz
        self.my = my
        self.mz = mz
        self.nsiy = nsiy
        self.nsiz = nsiz
        self.nsiyz = nsiyz

        self.cw = cw
        self.stress = stress
        self.w = w
        self.wy = wy
        self.wz = wz

        self.nsiy = nsiy
        self.nsiz = nsiz
        self.nsiyz = nsiyz
        self.n = ncards

    def set_used(self, used_dict: [str, list[np.ndarray]]) -> None:
        material_id = np.unique(self.material_id.flatten())
        material_id = material_id[material_id > 0]
        used_dict['material_id'].append(material_id)

    def convert(self, xyz_scale: float=1.0,
                area_scale: float=1.0,
                area_inertia_scale: float=1.0,
                nsm_per_area_scale: float=1.0, **kwargs):

        self._area *= area_scale
        self.iy *= area_inertia_scale
        self.iz *= area_inertia_scale
        self.iyz *= area_inertia_scale
        self.j *= area_inertia_scale
        self._nsm *= nsm_per_area_scale

    def __apply_slice__(self, prop: PBEAM3, i: np.ndarray) -> None:  # ignore[override]
        prop.n = len(i)
        self._slice_comment(prop, i)
        prop.ifile = self.ifile[i]
        prop.property_id = self.property_id[i]
        prop.material_id = self.material_id[i]

        prop._area = self._area[i, :]
        prop.iy = self.iy[i, :]
        prop.iz = self.iz[i, :]
        prop.iyz = self.iyz[i, :]
        prop.j = self.j[i, :]
        prop._nsm = self._nsm[i, :]
        prop.cw = self.cw[i, :]
        prop.w = self.w[i, :]
        prop.wy = self.wy[i, :]
        prop.wz = self.wz[i, :]

        prop.nsiy = self.nsiy[i, :]
        prop.nsiz = self.nsiz[i, :]
        prop.nsiyz = self.nsiyz[i, :]
        prop.cw = self.cw[i, :]

    def area(self) -> None:
        nprop = len(self.property_id)
        area = self._area.mean(axis=1)
        assert len(area) == nprop
        return area

    def mass_per_length(self) -> np.ndarray:
        nsm = self._nsm
        mid = self.material_id
        area = self._area

        rho = get_density_from_material(mid, self.allowed_materials)
        mass_per_length = nsm + rho[:, np.newaxis] * area
        mass_per_lengthi = mass_per_length.mean(axis=1)
        assert len(mass_per_lengthi) == len(mid)
        return mass_per_lengthi

    def geom_check(self, missing: dict[str, np.ndarray]):
        mids = hstack_msg([mat.material_id for mat in self.allowed_materials],
                          msg=f'no beam3 materials for {self.type}')
        mids = np.unique(mids)
        material_ids = np.unique(self.material_id.ravel())
        # if -1 == material_ids[0]:
        #     material_ids = material_ids[1:]
        geom_check(self,
                   missing,
                   material_id=(mids, material_ids))

    @property
    def max_id(self) -> int:
        return max(self.property_id.max(), self.material_id.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)

        property_ids = array_str(self.property_id, size=size)
        material_ids = array_str(self.material_id, size=size)
        souts = self.sout
        # tws = array_default_float(self.tw, default=0.0, size=size, is_double=False)
        # ps = array_default_float_nan(self.p, default=0., size=size, is_double=False)
        areas = array_default_float(self._area, default=0.0, size=size)
        js = array_default_float(self._area, default=0.0, size=size)
        iys = array_default_float(self.iy, default=0.0, size=size)
        izs = array_default_float(self.iz, default=0.0, size=size)
        iyzs = array_default_float(self.iyz, default=0.0, size=size)
        nsms = array_default_float(self._nsm, default=0.0, size=size)
        kys = array_default_float(self.ky, default=1.0, size=size)
        kzs = array_default_float(self.kz, default=1.0, size=size)
        nys = array_default_float(self.ny, default=0.0, size=size)
        nzs = array_default_float(self.nz, default=0.0, size=size)
        mys = array_default_float(self.my, default=0.0, size=size)
        mzs = array_default_float(self.mz, default=0.0, size=size)
        nsiys = array_default_float(self.nsiy, default=0.0, size=size)
        nsizs = array_default_float(self.nsiz, default=0.0, size=size)
        nsiyzs = array_default_float(self.nsiyz, default=0.0, size=size)
        cws = array_default_float(self.cw, default=0.0, size=size)
        stress = self.stress.tolist()
        for pid, mid, sout, a, iy, iz, iyz, j, nsm, \
            ky, kz, nyi, nzi, myi, mzi, nsiy, nsiz, nsiyz, \
                cw, stressi in zip_longest(
                property_ids, material_ids, souts, areas,
                iys, izs, iyzs, js, nsms, kys, kzs,
                nys, nzs, mys, mzs,
                nsiys, nsizs, nsiyzs, cws, stress):

            # PID MID A(A) IZ(A) IY(A) IYZ(A) J(A) NSM(A)
            # pid = integer(card, 1, 'pid')
            # mid = integer(card, 2, 'mid')

            # area = [double(card, 3, 'A')]
            # iz = [double(card, 4, 'Iz')]
            # iy = [double(card, 5, 'Iy')]
            # iyz = [double_or_blank(card, 6, 'Iyz', default=0.0)]
            # j = [double_or_blank(card, 7, 'J', iy[0] + iz[0])]
            # nsm = [double_or_blank(card, 8, 'nsm', default=0.0)]

            # # CY(A) CZ(A) DY(A) DZ(A) EY(A) EZ(A) FY(A) FZ(A)
            # cy = [double_or_blank(card, 9, 'cy', default=0.)]
            # cz = [double_or_blank(card, 10, 'cz', default=0.)]
            #
            # dy = [double_or_blank(card, 11, 'dy', default=0.)]
            # dz = [double_or_blank(card, 12, 'dz', default=0.)]
            #
            # ey = [double_or_blank(card, 13, 'ey', default=0.)]
            # ez = [double_or_blank(card, 14, 'ez', default=0.)]
            #
            # fy = [double_or_blank(card, 15, 'fy', default=0.)]
            # fz = [double_or_blank(card, 16, 'fz', default=0.)]
            list_fields = [
                'PBEAM3', pid, mid, a[0], iy[0], iz[0], iyz[0], j[0], nsm[0],
                # CY(A) CZ(A) DY(A) DZ(A) EY(A) EZ(A) FY(A) FZ(A)
            ]

            cy = cz = dy = dz = ey = ez = fy = fz = 0.
            assert len(a) == len(iy)
            assert len(a) == len(iz)
            assert len(a) == len(iyz)
            assert len(a) == len(j)
            assert len(a) == len(nsm)
            assert len(a) == len(sout)
            i = 0
            for ai, iyi, izi, iyzi, ji, nsmi, souti in zip_strict(
                    a, iy, iz, iyz, j, nsm, sout):
                assert souti in ['YES', 'NO', 'YESA'], (souti, sout)
                if i == 0:
                    # PID MID A(A) IZ(A) IY(A) IYZ(A) J(A) NSM(A)
                    list_fields = [
                            'PBEAM3', pid, mid,
                        ai, izi, iyi, iyzi, ji, nsmi,
                        cy, cz, dy, dz, ey, ez, fy, fz]
                else:
                    list_fields += [
                        souti, None,
                        ai, izi, iyi, iyzi, ji, nsmi,
                        cy, cz, dy, dz, ey, ez, fy, fz]
                i += 1

            # KY KZ NY(A) NZ(A) NY(B) NZ(B) NY(C) NZ(C)
            list_fields += [ky, kz]

            for ny, nz in zip_longest(nys, nzs):
                list_fields += ny.tolist() + nz.tolist()

            # MY(A) MZ(A) MY(B) MZ(B) MY(C) MZ(C) NSIY(A) NSIZ(A)
            for my, mz in zip_longest(mys, mzs):
                list_fields += my.tolist() + mz.tolist()

            # NSIYZ(A) NSIY(B) NSIZ(B) NSIYZ(B) NSIY(C) NSIZ(C) NSIYZ(C) CW(A)
            for nsiy_i, nsiz_i, nsiyz_i in zip_longest(nsiy, nsiz, nsiyz):
                list_fields += [nsiy_i, nsiz_i, nsiyz_i]

            # CW(B) CW(C) STRESS
            list_fields += cw.tolist() + [stressi]

            # list_fields += self.cw
            # list_fields += [self.stress, None, None, None, None, None]

            # WC(A) WYC(A) WZC(A) WD(A) WYD(A) WZD(A) WE(A) WYE(A)
            # WZE(A) WF(A)) WYF(A) WZF(A)
            # for w, wy, wz in zip(self.w, self.wy, self.wz):
            #     for wi, wyi, wzi in zip(w, wy, wz):
            #         list_fields += [wi, wyi, wzi]
            msg = print_card(list_fields)
            bdf_file.write(msg)
        return

    @property
    def allowed_materials(self) -> list[Any]:
        beam3_materials = [self.model.mat1]
        return [mat for mat in beam3_materials if mat.n]

    # def expanded_mass_material_id(self) -> tuple[np.ndarray, np.ndarray]:
    #     mid = self.mass_material_id()
    #     return self.property_id, mid

    def mass_material_id(self) -> np.ndarray:
        return self.material_id

    # def mass_per_area(self) -> np.ndarray:
    #     thickness = self.t
    #     nsm = self.nsm
    #     mid = self.mass_material_id()
    #     rho = get_density_from_material(mid, self.allowed_materials)
    #     mass_per_area = nsm + rho * thickness
    #     return mass_per_area

    # def nsm_rho_thickness(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    #     thickness = self.t
    #     nsm = self.nsm
    #     mid = self.mass_material_id()
    #     rho = get_density_from_material(mid, self.allowed_materials)
    #     return nsm, rho, thickness

    def density(self) -> np.ndarray:
        mid = self.mass_material_id()
        rho = get_density_from_material(mid, self.allowed_materials)
        return rho

    # def total_thickness(self) -> np.ndarray:
    #     return self.t


class CBEND(Element):
    """
    NX 2020.1

    Defines a curved beam, curved pipe, or elbow element.

    +-------+-----+-----+-----+-----+-----+-----+-----+----------+
    |   1   |  2  |  3  |  4  |  5  |  6  |  7  |  8  |    9     |
    +=======+=====+=====+=====+=====+=====+=====+=====+==========+
    | CBEND | EID | PID | GA  | GB  | X1  | X2  | X3  |   GEOM   |
    +-------+-----+-----+-----+-----+-----+-----+-----+----------+

    """
    _skip_equal_check = ['allowed_properties', 'all_properties']

    @Element.clear_check
    def clear(self) -> None:
        self.element_id: np.array = np.array([], dtype='int32')
        self.property_id: np.array = np.array([], dtype='int32')
        self.nodes: np.array = np.zeros((0, 2), dtype='int32')
        self.g0: np.array = np.array([], dtype='int32')
        self.x: np.array = np.zeros((0, 3), dtype=self.model.fdtype)
        self.geom_flag: np.array = np.array([], dtype='int32')

    def add(self, eid: int, pid: int, nids: list[int],
            g0: Optional[int], x: Optional[list[float]],
            geom: str='GGG',
            ifile: int=0, comment: str='') -> int:
        assert g0 is None or x is None, (g0, x)
        if g0 is None and not isinstance(x, (list, tuple, np.ndarray)):
            raise TypeError(f'PBEND eid={eid} x={x} and should be a list[float]')
        if x is None and not isinstance(g0, integer_types):
            raise TypeError(f'PBEND eid={eid} g0={g0} and should be an integer')

        self.cards.append((eid, pid, nids, g0, x, geom, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """
        Adds a CBEND card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        eid = integer(card, 1, 'eid')
        pid = integer_or_blank(card, 2, 'pid', eid)
        ga = integer(card, 3, 'ga')
        gb = integer(card, 4, 'gb')
        x1_g0 = integer_double_or_blank(card, 5, 'x1_g0', 0.0)
        if isinstance(x1_g0, integer_types):
            g0 = x1_g0
            x = None
        elif isinstance(x1_g0, float):
            g0 = None
            x = np.array([double_or_blank(card, 5, 'x1', 0.0),
                          double_or_blank(card, 6, 'x2', 0.0),
                          double_or_blank(card, 7, 'x3', 0.0)], dtype=self.model.fdtype)
            if np.linalg.norm(x) == 0.0:
                msg = 'G0 vector defining plane 1 is not defined.\n'
                msg += 'G0 = %s\n' % g0
                msg += 'X  = %s\n' % x
                raise RuntimeError(msg)
        else:
            raise ValueError('invalid x1/g0=%r on CBEND' % x1_g0)
        geom = integer(card, 8, 'geom')

        assert len(card) == 9, f'len(CBEND card) = {len(card):d}\ncard={card}'
        #return CBEND(eid, pid, [ga, gb], g0, x, geom, comment=comment)
        self.cards.append((eid, pid, [ga, gb], g0, x, geom, ifile, comment))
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
        g0 = np.zeros(ncards, dtype=idtype)
        x = np.full((ncards, 3), np.nan, dtype=self.model.fdtype)
        geom_flag = np.zeros(ncards, dtype='int32')
        comment = {}
        for icard, card in enumerate(self.cards):
            (eid, pid, nids, g0i, xi, geom_flagi,
             ifilei, commenti) = card
            ifile[icard] = ifilei
            element_id[icard] = eid
            property_id[icard] = pid
            nodes[icard, :] = nids
            if g0i in {None, 0, -1}:
                x[icard, :] = xi
            else:
                assert g0i > 0, card
                g0[icard] = g0i
            geom_flag[icard] = geom_flagi
        self._save(element_id, property_id, nodes,
                   g0, x, geom_flag, ifile=ifile, comment=comment)
        self.sort()
        self.cards = []

    def _save(self, element_id, property_id, nodes,
              g0, x, geom_flag, ifile=None, comment=None) -> None:
        ncards = len(element_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.element_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            element_id = np.hstack([self.element_id, element_id])
            property_id = np.hstack([self.property_id, property_id])
            nodes = np.vstack([self.nodes, nodes])
            g0 = np.hstack([self.g0, g0])
            x = np.vstack([self.x, x])
            geom_flag = np.hstack([self.geom_flag, geom_flag])
        save_ifile_comment(self, ifile, comment)
        self.element_id = element_id
        self.property_id = property_id
        self.nodes = nodes
        self.g0 = g0
        self.x = x

        self.geom_flag = geom_flag
        self.n = len(property_id)

    def mass_material_id(self) -> np.ndarray:
        material_id = basic_mass_material_id(self.property_id, self.allowed_properties, 'CBEND')
        return material_id

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['element_id'].append(self.element_id)
        used_dict['property_id'].append(self.property_id)
        used_dict['node_id'].append(self.nodes.ravel())
        g0 = self.g0[self.is_g0]
        if len(g0):
            used_dict['node_id'].append(g0)

    def convert(self, xyz_scale: float=1.0,
                mass_scale: float=1.0, **kwargs):
        ## TODO: probably wrong for CD=1
        self.x *= xyz_scale

    def __apply_slice__(self, elem: CBEND, i: np.ndarray) -> None:
        elem.ifile = self.ifile[i]
        elem.element_id = self.element_id[i]
        elem.property_id = self.property_id[i]
        elem.nodes = self.nodes[i, :]
        elem.g0 = self.g0[i]
        elem.x = self.x[i, :]
        elem.geom_flag = self.geom_flag[i]
        elem.n = len(i)

    def geom_check(self, missing: dict[str, np.ndarray]):
        nid = self.model.grid.node_id
        pids = hstack_msg([prop.property_id for prop in self.allowed_properties],
                          msg=f'no bend properties for {self.type}')
        pids.sort()
        geom_check(self,
                   missing,
                   node=(nid, self.nodes),
                   property_id=(pids, self.property_id))

    @property
    def max_id(self) -> int:
        return max(self.element_id.max(), self.property_id.max(),
                   self.nodes.max(), self.g0.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)

        element_ids = array_str(self.element_id, size=size)
        property_ids = array_str(self.property_id, size=size)
        nodes_ = array_str(self.nodes, size=size)
        geom_flag = array_str(self.geom_flag, size=size)
        for eid, pid, nodes, g0, x, is_g0, geom_flagi in zip_longest(
            element_ids, property_ids, nodes_,
            self.g0, self.x, self.is_g0, geom_flag):

            n1, n2 = nodes
            if is_g0:
                x1 = g0
                x2 = ''
                x3 = ''
            else:
                x1, x2, x3 = x # self.get_x_g0_defaults()

            list_fields = ['CBEND', eid, pid, n1, n2,
                           x1, x2, x3, geom_flagi]
            bdf_file.write(print_card(list_fields))
        return

    @property
    def is_x(self) -> np.ndarray:
        return self.g0 == 0

    @property
    def is_g0(self) -> np.ndarray:
        return ~self.is_x

    @property
    def all_properties(self) -> list[PBEND]:
        model = self.model
        return [model.pbend]

    @property
    def allowed_properties(self):
        all_properties = self.all_properties
        props = [prop for prop in all_properties if prop.n > 0]
        assert len(props) > 0, f'{self.type}: all_props={all_properties}'
        return props

    def _property_index(self) -> tuple[PBEND, np.ndarray]:
        """gets the PBEND and the index of each element's property"""
        pbend = self.model.pbend
        ipid = np.searchsorted(pbend.property_id, self.property_id)
        ipid = np.minimum(ipid, len(pbend.property_id) - 1)
        if not np.array_equal(pbend.property_id[ipid], self.property_id):
            missing = np.setdiff1d(self.property_id, pbend.property_id)
            raise RuntimeError(f'CBEND: missing PBEND property_id={missing}')
        return pbend, ipid

    def get_arc_geometry(self) -> tuple[np.ndarray, np.ndarray, np.ndarray,
                                        np.ndarray, np.ndarray, np.ndarray]:
        """
        Gets the circular arc of each element (all in the basic frame)

        Returns
        -------
        center : (n, 3) float np.ndarray
            center of curvature
        r_a : (n, 3) float np.ndarray
            unit R-direction at end A (from the center of curvature to GA)
        z_axis : (n, 3) float np.ndarray
            unit element Z (arc normal); the arc goes from end A
            (theta=0) to end B (theta=theta_b) about +Z
        radius : (n, ) float np.ndarray
            radius of the arc through GA and GB
        theta_b : (n, ) float np.ndarray
            arc angle (radians)
        radius_centroid : (n, ) float np.ndarray
            radius of the line of centroids = radius + RC

        Notes
        -----
        Same conventions as pyNastran.bdf CBEND.get_arc_geometry
        (verified against NX Nastran 2412 OGPWG):
         - Z = AB x v for GEOM=1 and v x AB for GEOM=2/3/4 (ZC is along +Z)
         - RC > 0 moves the centroid away from the center of curvature
         - RB (GEOM=3) is the radius of the line of centroids, so the
           arc through GA/GB has radius RB - RC
         - a GEOM=1 arc over 180 degrees (O on the far side of A) is
           NX UFM 5004, so it raises
         - GEOM=2 can exceed 180 degrees (tangent-chord angle = theta_b/2)
        """
        fdtype = self.model.fdtype
        nelement = self.n
        geom = self.geom_flag
        igeom_flag_no = ~np.isin(geom, [1, 2, 3, 4])
        if np.any(igeom_flag_no):
            i = np.where(igeom_flag_no)[0]
            cbends = self.slice_card_by_index(i).write()
            raise RuntimeError(f'Invalid geom flags (should be [1, 2, 3, 4])\n{cbends}')

        pbend, ipid = self._property_index()
        rc = np.nan_to_num(pbend.rc[ipid])
        rb = pbend.rb[ipid]
        theta_b_deg = pbend.theta_b[ipid]

        xyz1, xyz2 = self.get_xyz()
        # v in the basic frame (G0 or X in the CD frame of GA)
        v, unused_cd = get_bar_vector(self, xyz1)
        chord = xyz2 - xyz1
        chord_length = np.linalg.norm(chord, axis=1)
        if np.any(chord_length == 0.):
            eids = self.element_id[chord_length == 0.]
            raise RuntimeError(f'CBEND element_id={eids} have coincident GA/GB')
        i_chord = chord / chord_length[:, np.newaxis]

        center = np.full((nelement, 3), np.nan, dtype=fdtype)
        z_axis = np.full((nelement, 3), np.nan, dtype=fdtype)
        radius = np.full(nelement, np.nan, dtype=fdtype)
        theta_b = np.full(nelement, np.nan, dtype=fdtype)

        # GEOM=1: center of curvature lies on line AO (or its extension)
        i1 = (geom == 1)
        if np.any(i1):
            vi = v[i1, :]
            chordi = chord[i1, :]
            normal = np.cross(chordi, vi)
            z1 = normal / np.linalg.norm(normal, axis=1)[:, np.newaxis]
            vhat = vi / np.linalg.norm(vi, axis=1)[:, np.newaxis]
            vdot = (vhat * chordi).sum(axis=1)
            if np.any(vdot == 0.):
                eids = self.element_id[i1][vdot == 0.]
                raise RuntimeError(f'CBEND element_id={eids} GEOM=1: v is perpendicular to AB')
            s_dist = chord_length[i1] ** 2 / (2. * vdot)
            center1 = xyz1[i1, :] + s_dist[:, np.newaxis] * vhat
            radius1 = np.abs(s_dist)
            r_a1 = (xyz1[i1, :] - center1) / radius1[:, np.newaxis]
            r_b1 = (xyz2[i1, :] - center1) / radius1[:, np.newaxis]
            # the arc runs from A about +Z, so it can be the major arc
            theta1 = np.arctan2((np.cross(r_a1, r_b1) * z1).sum(axis=1),
                                (r_a1 * r_b1).sum(axis=1)) % (2 * np.pi)
            ibig = theta1 > np.pi
            if np.any(ibig):
                eids = self.element_id[i1][ibig]
                raise RuntimeError(
                    f'CBEND element_id={eids} GEOM=1 arc={np.degrees(theta1[ibig])} deg exceeds '
                    '180 deg (NX UFM 5004); O must lie on the center-of-curvature side of A')
            center[i1, :] = center1
            z_axis[i1, :] = z1
            radius[i1] = radius1
            theta_b[i1] = theta1

        i234 = ~i1
        if np.any(i234):
            normal = np.cross(v, chord)
            z234 = normal / np.linalg.norm(normal, axis=1)[:, np.newaxis]
            z_axis[i234, :] = z234[i234, :]

        # GEOM=2: tangent at A is parallel to v; tangent-chord angle = theta_b/2
        i2 = (geom == 2)
        if np.any(i2):
            tangent = v[i2, :] / np.linalg.norm(v[i2, :], axis=1)[:, np.newaxis]
            ichord2 = i_chord[i2, :]
            cos_alpha = np.clip((tangent * ichord2).sum(axis=1), -1., 1.)
            alpha = np.arccos(cos_alpha)
            radius2 = chord_length[i2] / (2. * np.sin(alpha))
            inward = ichord2 - cos_alpha[:, np.newaxis] * tangent
            inward /= np.linalg.norm(inward, axis=1)[:, np.newaxis]
            center[i2, :] = xyz1[i2, :] + radius2[:, np.newaxis] * inward
            radius[i2] = radius2
            theta_b[i2] = 2. * alpha

        # GEOM=3/4: O (or v) is on the opposite side of AB from the center
        i3 = (geom == 3)
        if np.any(i3):
            radius3 = rb[i3] - rc[i3]
            half_chord = chord_length[i3] / 2.
            inan = np.isnan(radius3)
            if np.any(inan):
                raise RuntimeError(f'CBEND element_id={self.element_id[i3][inan]} GEOM=3 requires RB on PBEND')
            ismall = radius3 < half_chord
            if np.any(ismall):
                raise RuntimeError(f'CBEND element_id={self.element_id[i3][ismall]} GEOM=3: '
                                   f'RB-RC={radius3[ismall]} < |AB|/2={half_chord[ismall]}')
            radius[i3] = radius3
            theta_b[i3] = 2. * np.arcsin(half_chord / radius3)
        i4 = (geom == 4)
        if np.any(i4):
            theta4 = np.radians(theta_b_deg[i4])
            inan = np.isnan(theta4)
            if np.any(inan):
                raise RuntimeError(f'CBEND element_id={self.element_id[i4][inan]} GEOM=4 requires THETAB on PBEND')
            radius[i4] = chord_length[i4] / 2. / np.sin(theta4 / 2.)
            theta_b[i4] = theta4
        i34 = i3 | i4
        if np.any(i34):
            vi = v[i34, :]
            ichord34 = i_chord[i34, :]
            vperp = vi - (vi * ichord34).sum(axis=1)[:, np.newaxis] * ichord34
            vperp /= np.linalg.norm(vperp, axis=1)[:, np.newaxis]
            height = radius[i34] * np.cos(theta_b[i34] / 2.)
            mid = (xyz1[i34, :] + xyz2[i34, :]) / 2.
            center[i34, :] = mid - height[:, np.newaxis] * vperp

        r_a = (xyz1 - center) / radius[:, np.newaxis]
        radius_centroid = radius + rc
        return center, r_a, z_axis, radius, theta_b, radius_centroid

    def centroid_mass_inertia(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """
        Gets the exact (continuum) mass properties of each curved element

        Returns
        -------
        center_of_mass : (n, 3) float np.ndarray
            center of mass in the basic frame
        mass : (n, ) float np.ndarray
            (rho*A + nsm) * Rc * theta_b
        inertia : (n, 3, 3) float np.ndarray
            inertia tensor about each center of mass in the basic frame
            (CONM2 sign convention: off-diagonals are -int(x*y*dm))

        Notes
        -----
        Same formulation as pyNastran.bdf CBEND.centroid_mass_inertia.
        A fiber at radial offset r from the centroid (radius Rc = R + RC,
        offset ZC along Z) has length (Rc + r)*dphi, so:
         - mass  = (rho*A + nsm)*Rc*theta_b               (int(r dA) = 0)
         - int(p dm) = [rho*(A*Rc^2 + I1) + nsm*Rc^2] * int(R dphi) + mass*ZC*Z
         - int(p p^T dm) uses int((Rc + r)^3 dA) = A*Rc^3 + 3*Rc*I1 and
           int((Rc + r)(z + ZC)^2 dA) = Rc*(I2 + A*ZC^2)
        Third-order section moments are neglected (QRG PBEND remark 6).
        This matches NX Nastran 2412 OGPWG (mass, cg and inertia).
        """
        fdtype = self.model.fdtype
        pbend, ipid = self._property_index()
        center, r_a, z_axis, unused_radius, theta_b, rc = self.get_arc_geometry()
        zc = np.nan_to_num(pbend.zc[ipid])
        rho = pbend.rho()[ipid]
        area = pbend.area()[ipid]
        nsm = pbend._nsm[ipid]
        i1_all, i2_all = pbend.area_inertia()
        i1 = i1_all[ipid]
        i2 = i2_all[ipid]
        mass = (rho * area + nsm) * rc * theta_b

        # local frame: e1 = bisector, e2 = in-plane, e3 = Z
        t_a = np.cross(z_axis, r_a)
        half = theta_b / 2.
        e1 = np.cos(half)[:, np.newaxis] * r_a + np.sin(half)[:, np.newaxis] * t_a
        e2 = np.cross(z_axis, e1)
        e3 = z_axis

        # arc integrals: int(R dphi) = 2*sin(half)*e1
        #                int(R R^T dphi) = diag((theta+sin)/2, (theta-sin)/2, 0)
        sin_t = np.sin(theta_b)
        int_r = 2. * np.sin(half)
        int_rr_1 = (theta_b + sin_t) / 2.
        int_rr_2 = (theta_b - sin_t) / 2.

        q_radial = (rho * (area * rc ** 2 + i1) + nsm * rc ** 2) * int_r
        xbar = np.zeros(self.n, dtype=fdtype)
        imass = (mass != 0.)
        xbar[imass] = q_radial[imass] / mass[imass]

        # second moments about the center of curvature: S = int(p p^T dm)
        c3 = rho * (area * rc ** 3 + 3. * rc * i1) + nsm * rc ** 3
        s_local = np.zeros((self.n, 3, 3), dtype=fdtype)
        s_local[:, 0, 0] = c3 * int_rr_1
        s_local[:, 1, 1] = c3 * int_rr_2
        s_local[:, 2, 2] = (rho * rc * (i2 + area * zc ** 2) + nsm * rc * zc ** 2) * theta_b
        s_local[:, 0, 2] = s_local[:, 2, 0] = zc * q_radial
        eye = np.eye(3)[np.newaxis, :, :]
        trace = np.trace(s_local, axis1=1, axis2=2)
        inertia_center = trace[:, np.newaxis, np.newaxis] * eye - s_local

        # parallel axis: center of curvature -> center of mass
        cg_local = np.column_stack([xbar, np.zeros(self.n), zc])
        cg2 = (cg_local ** 2).sum(axis=1)
        inertia_cg = inertia_center - mass[:, np.newaxis, np.newaxis] * (
            cg2[:, np.newaxis, np.newaxis] * eye - np.einsum('ni,nj->nij', cg_local, cg_local))

        transform = np.stack([e1, e2, e3], axis=2)  # local -> basic (columns)
        inertia = np.einsum('nij,njk,nlk->nil', transform, inertia_cg, transform)
        center_of_mass = center + xbar[:, np.newaxis] * e1 + zc[:, np.newaxis] * e3
        return center_of_mass, mass, inertia

    def mass(self) -> np.ndarray:
        """(rho*A + nsm) * (R + RC) * theta_b"""
        mass_per_length = line_pid_mass_per_length(self.property_id, self.allowed_properties)
        return mass_per_length * self.length()

    def self_inertia(self) -> np.ndarray:
        """
        Gets the inertia of each element about its own center of mass,
        packed as [Ixx, Iyy, Izz, Ixy, Ixz, Iyz] with +int(x*y*dm)
        (same packing as ``mass_properties``)
        """
        inertia = self.centroid_mass_inertia()[2]
        return np.column_stack([
            inertia[:, 0, 0], inertia[:, 1, 1], inertia[:, 2, 2],
            -inertia[:, 0, 1], -inertia[:, 0, 2], -inertia[:, 1, 2]])

    def line_vector_length(self) -> tuple[np.ndarray, np.ndarray]:
        line_vector, length = line_vector_length(self.model, self.nodes)
        return line_vector, length

    def length(self) -> np.ndarray:
        """Gets the arc length of the line of centroids, (R + RC) * theta_b"""
        theta_b, radius_centroid = self.get_arc_geometry()[-2:]
        return radius_centroid * theta_b

    def centroid(self) -> np.ndarray:
        """Gets the geometric centroid of the line of centroids (including RC/ZC)"""
        pbend, ipid = self._property_index()
        zc = np.nan_to_num(pbend.zc[ipid])
        center, r_a, z_axis, unused_radius, theta_b, radius_centroid = self.get_arc_geometry()
        half = theta_b / 2.
        bisector = (np.cos(half)[:, np.newaxis] * r_a +
                    np.sin(half)[:, np.newaxis] * np.cross(z_axis, r_a))
        xbar = radius_centroid.copy()
        inonzero = (half != 0.)
        xbar[inonzero] = radius_centroid[inonzero] * np.sin(half[inonzero]) / half[inonzero]
        return center + xbar[:, np.newaxis] * bisector + zc[:, np.newaxis] * z_axis

    def get_xyz(self) -> tuple[np.ndarray, np.ndarray]:
        grid = self.model.grid
        xyz = grid.xyz_cid0()
        nid = grid.node_id
        inode = np.searchsorted(nid, self.nodes)
        assert np.array_equal(nid[inode], self.nodes)
        in1 = inode[:, 0]
        in2 = inode[:, 1]
        xyz1 = xyz[in1, :]
        xyz2 = xyz[in2, :]
        return xyz1, xyz2

    def get_axes(self, xyz1: np.ndarray, xyz2: np.ndarray,
                 ) -> tuple[np.ndarray, np.ndarray, np.ndarray,
                            np.ndarray, np.ndarray, np.ndarray]:
        raise NotImplementedError('get_axes')

    def center_of_mass(self) -> np.ndarray:
        """
        Gets the center of mass; slightly outside ``centroid`` because
        the outer fibers of a curved section are longer
        """
        return self.centroid_mass_inertia()[0]

    def area(self) -> np.ndarray:
        pid = self.property_id
        area = np.full(len(pid), np.nan, dtype=self.model.fdtype)
        model = self.model
        log = model.log
        for prop in self.allowed_properties:
            i_lookup, i_all = searchsorted_filter(prop.property_id, pid, msg='')
            if len(i_lookup) == 0:
                continue
            # we're at least using some properties
            areai = prop.area()
            area_all = areai[i_all]
            inan = np.isnan(area_all)
            if np.any(inan):
                msg = f'{prop.type} has nan area for property_ids={prop.property_id[inan]}\n'
                log.warning(msg)

            area[i_lookup] = areai[i_all]

        inan = np.isnan(area)
        if np.any(inan):
            msg = 'CBEND has nan area\n'
            msg += f'eids={self.element_id[inan]}\n'
            msg += f'pid={self.property_id[inan]}\n'
            msg += f'all_properties={self.all_properties}'
            #msg += f'As={self.nodes[inan]}\n'
            log.error(msg)
            if not model.allow_nan_area:
                raise RuntimeError(msg)
        return area

    def volume(self) -> np.ndarray:
        A = self.area()
        L = self.length()
        return A * L


class PBEND(Property):
    """
    MSC/NX Option A

    +-------+------+-------+-----+----+----+--------+----+--------+
    |   1   |   2  |   3   |  4  |  5 |  6 |   7    |  7 |    8   |
    +=======+======+=======+=====+====+====+========+====+========+
    | PBEND | PID  |  MID  | A   | I1 | I2 |   J    | RB | THETAB |
    +-------+------+-------+-----+----+----+--------+----+--------+
    |       |  C1  |  C2   | D1  | D2 | E1 |   E2   | F1 |   F2   |
    +-------+------+-------+-----+----+----+--------+----+--------+
    |       |  K1  |  K2   | NSM | RC | ZC | DELTAN |    |        |
    +-------+------+-------+-----+----+----+--------+----+--------+

    MSC Option B

    +-------+------+-------+-----+----+----+--------+----+--------+
    |   1   |   2  |   3   |  4  |  5 |  6 |   7    |  7 |    8   |
    +=======+======+=======+=====+====+====+========+====+========+
    | PBEND | PID  |  MID  | FSI | RM | T  |   P    | RB | THETAB |
    +-------+------+-------+-----+----+----+--------+----+--------+
    |       |      |       | NSM | RC | ZC |        |    |        |
    +-------+------+-------+-----+----+----+--------+----+--------+

    NX Option B

    +-------+------+-------+-----+----+----+--------+----+--------+
    |   1   |   2  |   3   |  4  |  5 |  6 |   7    |  7 |    8   |
    +=======+======+=======+=====+====+====+========+====+========+
    | PBEND | PID  |  MID  | FSI | RM | T  |   P    | RB | THETAB |
    +-------+------+-------+-----+----+----+--------+----+--------+
    |       | SACL | ALPHA | NSM | RC | ZC | FLANGE |    |        |
    +-------+------+-------+-----+----+----+--------+----+--------+
    |       |  KX  |  KY   | KZ  |    | SY |   SZ   |    |        |
    +-------+------+-------+-----+----+----+--------+----+--------+
    """
    _skip_equal_check = ['allowed_materials']
    @Property.clear_check
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.property_id: np.array = np.array([], dtype='int32')
        self.material_id: np.array = np.array([], dtype='int32')
        self.beam_type: np.array = np.array([], dtype='int32')

        self._nsm = np.array([], dtype=fdtype)

        #: Bend radius of the line of centroids.
        self.rb = np.array([], dtype=fdtype)

        #------------------------------------------------------
        ## beam_type = 1

        #: Arc angle of element
        self.theta_b = np.array([], dtype=fdtype)

        #: Shear stiffness factor K in K*A*G for plane 1 and plane 2.
        self.k1 = np.array([], dtype=fdtype)
        self.k2 = np.array([], dtype=fdtype)

        self.A = np.array([], dtype=fdtype)
        self.J = np.array([], dtype=fdtype)
        self.I1 = np.array([], dtype=fdtype)
        self.I2 = np.array([], dtype=fdtype)

        #: The r,z locations from the geometric centroid for stress data recovery.
        self.c1 = np.array([], dtype=fdtype)
        self.c2 = np.array([], dtype=fdtype)
        self.d1 = np.array([], dtype=fdtype)
        self.d2 = np.array([], dtype=fdtype)
        self.e1 = np.array([], dtype=fdtype)
        self.e2 = np.array([], dtype=fdtype)
        self.f1 = np.array([], dtype=fdtype)
        self.f2 = np.array([], dtype=fdtype)

        #------------------------------------------------------
        ## beam_type = 2

        # Flag selecting the flexibility and stress intensification factors.
        # See "Flexibility and stress intensification factors" in the Simcenter
        # Nastran Element Library. (Integer = 1-6)
        self.fsi = np.array([], dtype='int32')

        #: Internal pressure.
        self.p = np.array([], dtype=fdtype)

        #: Wall thickness of the curved pipe.
        self.t = np.array([], dtype=fdtype)

        #: Mean cross-sectional radius of the curved pipe.
        self.rm = np.array([], dtype=fdtype)

        #: Miter spacing at center line (SACL), one-half miter angle,
        #: number of flanges (FSI=5; 0 = blank)
        self.centerline_spacing = np.array([], dtype=fdtype)
        self.alpha = np.array([], dtype=fdtype)
        self.flange = np.array([], dtype='int32')

        #: Radial/out-of-plane offsets of the geometric centroid
        self.rc = np.array([], dtype=fdtype)
        self.zc = np.array([], dtype=fdtype)

        #: Radial offset of the neutral axis (blank=nan -> NX default)
        self.delta_n = np.array([], dtype=fdtype)

        #: For FSI=6, the user defined flexibility factor for the:
        #  - X: torsional moment
        #  - Y: out-of-plane bending moment
        #  - Z: in-plane bending moment
        self.kx = np.array([], dtype=fdtype)
        self.ky = np.array([], dtype=fdtype)
        self.kz = np.array([], dtype=fdtype)

        #: For FSI=6, the user defined stress intensificatation factor for the:
        #  - Y: out-of-plane bending moment
        #  - Z: in-plane bending moment
        self.sy = np.array([], dtype=fdtype)
        self.sz = np.array([], dtype=fdtype)

    #def add(self, pid, mid, xxb, so, area, i1, i2, i12, j, nsm=None,
            #c1=None, c2=None, d1=None, d2=None,
            #e1=None, e2=None, f1=None, f2=None,
            #k1=1., k2=1., s1=0., s2=0.,
            #nsia=0., nsib=None, cwa=0., cwb=None,
            #m1a=0., m2a=0., m1b=None, m2b=None,
            #n1a=0., n2a=0., n1b=None, n2b=None,
            #ifile: int=0, comment: str='') -> int:
        #self.cards.append((pid, mid,
                           #xxb, so, area, j, i1, i2, i12, nsm,
                           #c1, c2, d1, d2, e1, e2, f1, f2,
                           #s1, s2, k1, k2,
                           #nsia, nsib, cwa, cwb,
                           #m1a, m2a, m1b, m2b, n1a, n2a, n1b, n2b,
                           #ifile, comment))
        #self.n += 1
        #return self.n - 1

    def add(self, pid: int, mid: int, beam_type: int, A, i1, i2, j,
            c1, c2, d1, d2, e1, e2, f1, f2, k1, k2,
            nsm, rc, zc, delta_n, fsi, rm, t, p, rb, theta_b,
            sacl: Optional[float]=None, alpha: Optional[float]=None,
            flange: Optional[int]=None,
            kx: Optional[float]=None, ky: Optional[float]=None,
            kz: Optional[float]=None,
            ifile: int=0, comment: str='') -> int:
        """
        Creates a PBEND card (see ``BDF.add_pbend``)

        The pipe form (``add_beam_type_2``) is used when ``fsi`` is 1-6;
        otherwise (fsi=0/None) the general section (``add_beam_type_1``)
        is used.  ``beam_type`` is unused (it's implied by ``fsi``).
        """
        if fsi is not None and fsi > 0:
            return self.add_beam_type_2(
                pid, mid, fsi, rm, t, p=p, rb=rb, theta_b=theta_b,
                nsm=nsm, rc=rc, zc=zc, sacl=sacl, alpha=alpha, flange=flange,
                kx=kx, ky=ky, kz=kz, ifile=ifile, comment=comment)
        return self.add_beam_type_1(
            pid, mid, A, i1, i2, j, rb=rb, theta_b=theta_b,
            c1=c1, c2=c2, d1=d1, d2=d2, e1=e1, e2=e2, f1=f1, f2=f2,
            k1=k1, k2=k2, nsm=nsm, rc=rc, zc=zc, delta_n=delta_n,
            ifile=ifile, comment=comment)

    def add_beam_type_1(self, pid, mid,
                        A, i1, i2, j,
                        rb=None, theta_b=None,
                        c1=0., c2=0., d1=0., d2=0., e1=0., e2=0., f1=0., f2=0.,
                        k1=None, k2=None,
                        nsm=0., rc=0., zc=0., delta_n=0.,
                        ifile: int=0, comment: str=''):
        """
        +-------+------+-------+-----+----+----+--------+----+--------+
        |   1   |   2  |   3   |  4  |  5 |  6 |   7    |  7 |    8   |
        +=======+======+=======+=====+====+====+========+====+========+
        | PBEND | PID  |  MID  | A   | I1 | I2 |   J    | RB | THETAB |
        +-------+------+-------+-----+----+----+--------+----+--------+
        |       |  C1  |  C2   | D1  | D2 | E1 |   E2   | F1 |   F2   |
        +-------+------+-------+-----+----+----+--------+----+--------+
        |       |  K1  |  K2   | NSM | RC | ZC | DELTAN |    |        |
        +-------+------+-------+-----+----+----+--------+----+--------+

        Parameters
        ----------
        A : float
            cross-sectional area
        i1, i2 : float
            area moments of inertia for plane 1/2
        j : float
            torsional stiffness
        rb : float; default=None
            bend radius of the line of centroids
        theta_b : float; default=None
            arc angle of element (degrees)
        c1, c2, d1, d2, e1, e2, f1, f2 : float; default=0.0
            the r/z locations from the geometric centroid for stress recovery
        k1, k2 : float; default=None
            Shear stiffness factor K in K*A*G for plane 1 and plane 2
        nsm : float; default=0.
            nonstructural mass per unit length???
        zc : float; default=None
            Offset of the geometric centroid in a direction perpendicular to
            the plane of points GA and GB and vector v.
        delta_n : float; default=None
            Radial offset of the neutral axis from the geometric centroid,
            positive is toward the center of curvature
        """
        beam_type = 1
        fsi = None
        rm = None
        t = None
        p = None
        centerline_spacing = None
        alpha = None
        flange = None
        kx = None
        ky = None
        kz = None
        sy = None
        sz = None
        #return PBEND(pid, mid, beam_type, A, i1, i2, j,
                     #c1, c2, d1, d2, e1, e2, f1, f2, k1, k2,
                     #nsm, rc, zc, delta_n, fsi, rm, t, p, rb, theta_b, comment=comment)

        self.cards.append((pid, mid, beam_type,
                           # type=1
                           A, i1, i2, j,
                           c1, c2, d1, d2, e1, e2, f1, f2, k1, k2,
                           nsm,
                           # common
                           rc, zc,
                           # beam_type=1
                           delta_n,
                           # beam_type=2
                           fsi, rm, t, p,
                           rb, theta_b,
                           centerline_spacing, alpha, flange, kx, ky, kz, sy, sz,
                           ifile, comment))
        self.n += 1
        return self.n - 1

    def add_beam_type_2(self, pid, mid,
                        fsi, rm, t, p=None, rb=None, theta_b=None,
                        nsm=0., rc=0., zc=0.,
                        sacl: Optional[float]=None, alpha: Optional[float]=None,
                        flange: Optional[int]=None,
                        kx: Optional[float]=None, ky: Optional[float]=None,
                        kz: Optional[float]=None,
                        sy: Optional[float]=None, sz: Optional[float]=None,
                        ifile: int=0, comment: str=''):
        """
        +-------+------+-------+-----+----+----+--------+----+--------+
        |   1   |   2  |   3   |  4  |  5 |  6 |   7    |  7 |    8   |
        +=======+======+=======+=====+====+====+========+====+========+
        | PBEND | PID  |  MID  | FSI | RM | T  |   P    | RB | THETAB |
        +-------+------+-------+-----+----+----+--------+----+--------+
        |       |      |       | NSM | RC | ZC |        |    |        |
        +-------+------+-------+-----+----+----+--------+----+--------+

        Parameters
        ----------
        fsi : int
            Flag selecting the flexibility and stress intensification
            factors. See Remark 3. (Integer = 1, 2, or 3)
        rm : float
            Mean cross-sectional radius of the curved pipe
        t : float
            Wall thickness of the curved pipe
        p : float; default=None
            Internal pressure
        rb : float; default=None
            bend radius of the line of centroids
        theta_b : float; default=None
            arc angle of element (degrees)
        nsm : float; default=0.
            nonstructural mass per unit length???
        rc : float; default=None
            Radial offset of the geometric centroid from points GA and GB.
        zc : float; default=None
            Offset of the geometric centroid in a direction perpendicular
            to the plane of points GA and GB and vector v
        sacl, alpha : float; default=None
            miter spacing at center line; one-half miter angle (deg)
        flange : int; default=None
            number of flanges attached (FSI=5)
        kx, ky, kz, sy, sz : float; default=None
            user flexibility / stress intensification factors (FSI=6)
        """
        beam_type = 2
        A = None
        i1 = None
        i2 = None
        j = None
        c1 = None
        c2 = None
        d1 = None
        d2 = None
        e1 = None
        e2 = None
        f1 = None
        f2 = None
        k1 = None
        k2 = None
        delta_n = None
        centerline_spacing = sacl

        #return PBEND(pid, mid, beam_type, A, i1, i2, j,
                     #c1, c2, d1, d2, e1, e2, f1, f2, k1, k2,
                     #nsm, rc, zc, delta_n, fsi, rm, t, p, rb, theta_b, comment=comment)
        self.cards.append((pid, mid, beam_type,
                           # type=1
                           A, i1, i2, j,
                           c1, c2, d1, d2, e1, e2, f1, f2, k1, k2,
                           nsm,
                           # common
                           rc, zc,
                           # beam_type=1
                           delta_n,
                           # beam_type=2
                           fsi, rm, t, p,
                           rb, theta_b,
                           centerline_spacing, alpha, flange, kx, ky, kz, sy, sz,
                           ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """
        Adds a PBEND card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card
        """
        pid = integer(card, 1, 'pid')
        mid = integer(card, 2, 'mid')

        value3 = integer_or_double(card, 3, 'Area/FSI')
        #print("PBEND: area/fsi=%s" % value3)

        # MSC/NX option A
        A = None
        i1 = None
        i2 = None
        j = None
        c1 = None
        c2 = None
        d1 = None
        d2 = None
        e1 = None
        e2 = None
        f1 = None
        f2 = None
        k1 = None
        k2 = None
        delta_n = None

        # MSC option B
        rm = None
        t = None
        p = None

        # NX option B
        centerline_spacing = None
        alpha = None
        flange = None
        kx = None
        ky = None
        kz = None
        sy = None
        sz = None
        if isinstance(value3, float):
            fsi = 0
            beam_type = 1
            #: Area of the beam cross section
            A = double(card, 3, 'A')

            #: Area moments of inertia in planes 1 and 2.
            i1 = double(card, 4, 'I1')
            i2 = double(card, 5, 'I2')

            #: Torsional stiffness :math:`J`
            j = double(card, 6, 'J')

            # line2
            #: The r,z locations from the geometric centroid for stress
            #: data recovery.
            c1 = double_or_blank(card, 9, 'c1', default=0.)
            c2 = double_or_blank(card, 10, 'c2', default=0.)
            d1 = double_or_blank(card, 11, 'd1', default=0.)
            d2 = double_or_blank(card, 12, 'd2', default=0.)
            e1 = double_or_blank(card, 13, 'e1', default=0.)
            e2 = double_or_blank(card, 14, 'e2', default=0.)
            f1 = double_or_blank(card, 15, 'f1', default=0.)
            f2 = double_or_blank(card, 16, 'f2', default=0.)

            # line 3
            #: Shear stiffness factor K in K*A*G for plane 1.
            k1 = double_or_blank(card, 17, 'k1')
            #: Shear stiffness factor K in K*A*G for plane 2.
            k2 = double_or_blank(card, 18, 'k2')

            #: Nonstructural mass per unit length.
            nsm = double_or_blank(card, 19, 'nsm', default=0.)

            #: Radial offset of the geometric centroid from points GA and GB.
            rc = double_or_blank(card, 20, 'rc', default=0.)

            #: Offset of the geometric centroid in a direction perpendicular
            #: to the plane of points GA and GB and vector v
            zc = double_or_blank(card, 21, 'zc', default=0.)

            #: Radial offset of the neutral axis from the geometric
            #: centroid, positive is toward the center of curvature
            # blank -> NX computes the default offset (QRG PBEND remark 4),
            # so blank must stay blank (nan) to round trip
            delta_n = double_or_blank(card, 22, 'delta_n')

        elif isinstance(value3, int):  # alternate form (curved pipe/elbow)
            beam_type = 2
            #: Flag selecting the flexibility and stress intensification
            #: factors (MSC: 1-3; NX: 1-6)
            fsi = integer(card, 3, 'fsi')
            assert fsi in [1, 2, 3, 4, 5, 6], 'pid=%s fsi=%s\ncard:%s' % (pid, fsi, card)

            #: Mean cross-sectional radius of the curved pipe
            rm = double(card, 4, 'rm')

            #: Wall thickness of the curved pipe (0.0 -> solid section of radius rm)
            t = double(card, 5, 't')

            #: Internal pressure
            p = double_or_blank(card, 6, 'p')

            # line 2; SACL, ALPHA and FLANGE are blank for MSC
            centerline_spacing = double_or_blank(card, 9, 'sacl')
            alpha = double_or_blank(card, 10, 'alpha')
            nsm = double_or_blank(card, 11, 'nsm', default=0.)
            rc = double_or_blank(card, 12, 'rc', default=0.)
            zc = double_or_blank(card, 13, 'zc', default=0.)
            flange = integer_or_blank(card, 14, 'flange')

            # line 3 (NX FSI=6)
            kx = double_or_blank(card, 17, 'kx')
            ky = double_or_blank(card, 18, 'ky')
            kz = double_or_blank(card, 19, 'kz')
            sy = double_or_blank(card, 21, 'sy')
            sz = double_or_blank(card, 22, 'sz')
        else:
            raise RuntimeError('Area/FSI on CBEND must be defined...')
        assert fsi in [0, 1, 2, 3, 4, 5, 6], 'pid=%s fsi=%s\ncard:%s' % (pid, fsi, card)

        #: Bend radius of the line of centroids
        rb = double_or_blank(card, 7, 'rb')

        #: Arc angle :math:`\theta_B` of element  (optional)
        theta_b = double_or_blank(card, 8, 'thetab')
        assert len(card) <= 23, f'len(PBEND card) = {len(card):d}\ncard={card}'
        #return PBEND(pid, mid, beam_type, A, i1, i2, j, c1, c2, d1, d2,
                     #e1, e2, f1, f2, k1, k2, nsm,
                     #rc, zc, delta_n, fsi, rm, t,
                     #p, rb, theta_b, comment=comment)
        self.cards.append((pid, mid, beam_type,
                           # type=1
                           A, i1, i2, j,
                           c1, c2, d1, d2, e1, e2, f1, f2, k1, k2,
                           nsm,
                           # common
                           rc, zc,
                           # beam_type=1
                           delta_n,
                           # beam_type=2
                           fsi, rm, t, p,
                           rb, theta_b,
                           centerline_spacing, alpha, flange, kx, ky, kz, sy, sz,
                           ifile, comment))
        self.n += 1
        return self.n - 1

    @Property.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        idtype = self.model.idtype

        def nans() -> np.ndarray:
            return np.full(ncards, np.nan, dtype=fdtype)

        # common; blank (None) floats are stored as nan
        ifile = np.zeros(ncards, dtype='int32')
        property_id = np.zeros(ncards, dtype=idtype)
        material_id = np.zeros(ncards, dtype=idtype)
        nsm = np.zeros(ncards, dtype=fdtype)
        beam_type = np.zeros(ncards, dtype='int32')
        fsi = np.zeros(ncards, dtype='int32')
        rb = nans()
        theta_b = nans()
        rc = np.zeros(ncards, dtype=fdtype)
        zc = np.zeros(ncards, dtype=fdtype)

        # beam_type = 1
        A = nans()
        J = nans()
        I1 = nans()
        I2 = nans()
        k1 = nans()
        k2 = nans()
        c1 = nans()
        c2 = nans()
        d1 = nans()
        d2 = nans()
        e1 = nans()
        e2 = nans()
        f1 = nans()
        f2 = nans()
        delta_n = nans()

        # beam_type = 2
        p = nans()
        t = nans()
        rm = nans()
        kx = nans()
        ky = nans()
        kz = nans()
        alpha = nans()
        centerline_spacing = nans()
        flange = np.zeros(ncards, dtype='int32')  # 0 = blank
        sy = nans()
        sz = nans()

        comment = {}
        for icard, card in enumerate(self.cards):
            (pid, mid, beam_typei, areai, i1i, i2i, ji,
             c1i, c2i, d1i, d2i, e1i, e2i, f1i, f2i,
             k1i, k2i, nsmi,
             rci, zci, delta_ni, fsii, rmi, ti,
             pi, rbi, theta_bi,
             centerline_spacingi, alphai, flangei, kxi, kyi, kzi, syi, szi,
             ifilei, commenti) = card

            # common
            ifile[icard] = ifilei
            property_id[icard] = pid
            material_id[icard] = mid
            nsm[icard] = 0. if nsmi is None else nsmi
            beam_type[icard] = beam_typei
            rc[icard] = 0. if rci is None else rci
            zc[icard] = 0. if zci is None else zci
            rb[icard] = rbi
            theta_b[icard] = theta_bi

            if beam_typei == 1:
                A[icard] = areai
                J[icard] = ji
                I1[icard] = i1i
                I2[icard] = i2i
                k1[icard] = k1i
                k2[icard] = k2i
                c1[icard] = c1i
                c2[icard] = c2i
                d1[icard] = d1i
                d2[icard] = d2i
                e1[icard] = e1i
                e2[icard] = e2i
                f1[icard] = f1i
                f2[icard] = f2i
                delta_n[icard] = delta_ni
            elif beam_typei == 2:
                fsi[icard] = fsii
                rm[icard] = rmi
                p[icard] = pi
                t[icard] = ti
                flange[icard] = 0 if flangei is None else flangei
                alpha[icard] = alphai
                centerline_spacing[icard] = centerline_spacingi
                kx[icard] = kxi
                ky[icard] = kyi
                kz[icard] = kzi
                sy[icard] = syi
                sz[icard] = szi
            else:  # pragma: no cover
                raise RuntimeError(beam_typei)

        self._save(property_id, material_id, beam_type, nsm,
                   rb, theta_b, rc, zc,
                   # beam_type = 1
                   A, J, I1, I2,
                   c1, c2, d1, d2, e1, e2, f1, f2,
                   k1, k2, delta_n,
                   # beam_type = 2
                   fsi, rm, t, p,
                   centerline_spacing, alpha, flange,
                   kx, ky, kz, sy, sz,
                   ifile=ifile, comment=comment)
        self.sort()
        self.cards = []

    def _save(self, property_id, material_id, beam_type, nsm,
              rb, theta_b, rc, zc,
              # beam_type = 1
              A, J, I1, I2,
              c1, c2, d1, d2, e1, e2, f1, f2,
              k1, k2, delta_n,
              # beam_type = 2
              fsi, rm, t, p,
              centerline_spacing, alpha, flange,
              kx, ky, kz, sy, sz,
              ifile=None, comment=None) -> None:
        ncards = len(property_id)
        assert ncards > 0, ncards
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')

        if len(self.property_id):
            ifile = np.hstack([self.ifile, ifile])
            property_id = np.hstack([self.property_id, property_id])
            assert len(np.unique(property_id)) == len(property_id), property_id
            material_id = np.hstack([self.material_id, material_id])
            rb = np.hstack([self.rb, rb])
            theta_b = np.hstack([self.theta_b, theta_b])
            beam_type = np.hstack([self.beam_type, beam_type])
            rc = np.hstack([self.rc, rc])
            zc = np.hstack([self.zc, zc])
            nsm = np.hstack([self._nsm, nsm])

            # beam_type = 1
            A = np.hstack([self.A, A])
            J = np.hstack([self.J, J])
            I1 = np.hstack([self.I1, I1])
            I2 = np.hstack([self.I2, I2])

            c1 = np.hstack([self.c1, c1])
            c2 = np.hstack([self.c2, c2])
            d1 = np.hstack([self.d1, d1])
            d2 = np.hstack([self.d2, d2])
            e1 = np.hstack([self.e1, e1])
            e2 = np.hstack([self.e2, e2])
            f1 = np.hstack([self.f1, f1])
            f2 = np.hstack([self.f2, f2])
            k1 = np.hstack([self.k1, k1])
            k2 = np.hstack([self.k2, k2])
            delta_n = np.hstack([self.delta_n, delta_n])
            # beam_type = 2
            fsi = np.hstack([self.fsi, fsi])
            p = np.hstack([self.p, p])
            t = np.hstack([self.t, t])
            rm = np.hstack([self.rm, rm])
            centerline_spacing = np.hstack([self.centerline_spacing, centerline_spacing])
            alpha = np.hstack([self.alpha, alpha])
            flange = np.hstack([self.flange, flange])
            kx = np.hstack([self.kx, kx])
            ky = np.hstack([self.ky, ky])
            kz = np.hstack([self.kz, kz])
            sy = np.hstack([self.sy, sy])
            sz = np.hstack([self.sz, sz])

        save_ifile_comment(self, ifile, comment)
        self.property_id = property_id
        self.material_id = material_id
        self.beam_type = beam_type
        self.rb = rb
        self.theta_b = theta_b
        self.rc = rc
        self.zc = zc
        self._nsm = nsm

        # beam_type = 1
        self.A = A
        self.J = J
        self.I1 = I1
        self.I2 = I2

        self.c1 = c1
        self.c2 = c2
        self.d1 = d1
        self.d2 = d2
        self.e1 = e1
        self.e2 = e2
        self.f1 = f1
        self.f2 = f2

        self.k1 = k1
        self.k2 = k2
        self.delta_n = delta_n

        # beam_type = 2
        self.fsi = fsi
        self.p = p
        self.t = t
        self.rm = rm
        self.centerline_spacing = centerline_spacing
        self.alpha = alpha
        self.flange = flange
        self.kx = kx
        self.ky = ky
        self.kz = kz
        self.sy = sy
        self.sz = sz
        self.n = len(ifile)
        assert self.n > 0, self.n

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['material_id'].append(self.material_id)

    def convert(self, xyz_scale: float=1.0,
                area_scale: float=1.0,
                area_inertia_scale:float=1.0,
                nsm_per_length_scale: float=1.0,
                pressure_scale: float=1.0,
                **kwargs):
        # common (easy)
        self.rc *= xyz_scale
        self.zc *= xyz_scale
        self.rb *= xyz_scale
        self._nsm *= nsm_per_length_scale

        # beam_type = 1 (easy)
        self.A *= area_scale
        self.J *= area_inertia_scale
        self.I1 *= area_inertia_scale
        self.I2 *= area_inertia_scale

        self.c1 *= xyz_scale
        self.c2 *= xyz_scale
        self.d1 *= xyz_scale
        self.d2 *= xyz_scale
        self.e1 *= xyz_scale
        self.e2 *= xyz_scale
        self.f1 *= xyz_scale
        self.f2 *= xyz_scale
        self.delta_n *= xyz_scale

        # beam_type = 2 (easy)
        self.p *= pressure_scale
        self.t *= xyz_scale
        self.rm *= xyz_scale
        self.centerline_spacing *= xyz_scale

        # ???
        #self.k1 = k1
        #self.k2 = k2

    def __apply_slice__(self, prop: PBEND, i: np.ndarray) -> None:
        prop.ifile = self.ifile[i]
        prop.property_id = self.property_id[i]
        prop.material_id = self.material_id[i]
        prop.beam_type = self.beam_type[i]
        prop._nsm = self._nsm[i]
        prop.A = self.A[i]
        prop.J = self.J[i]
        prop.I1 = self.I1[i]
        prop.I2 = self.I2[i]
        prop.rm = self.rm[i]
        prop.flange = self.flange[i]
        prop.rc = self.rc[i]
        prop.zc = self.zc[i]

        prop.rb = self.rb[i]
        prop.theta_b = self.theta_b[i]

        # beam_type = 1
        prop.c1 = self.c1[i]
        prop.c2 = self.c2[i]
        prop.d1 = self.d1[i]
        prop.d2 = self.d2[i]
        prop.e1 = self.e1[i]
        prop.e2 = self.e2[i]
        prop.f1 = self.f1[i]
        prop.f2 = self.f2[i]

        prop.k1 = self.k1[i]
        prop.k2 = self.k2[i]
        prop.delta_n = self.delta_n[i]

        # beam_type = 2
        prop.fsi = self.fsi[i]
        prop.p = self.p[i]
        prop.t = self.t[i]

        prop.centerline_spacing = self.centerline_spacing[i]
        prop.alpha = self.alpha[i]
        prop.kx = self.kx[i]
        prop.ky = self.ky[i]
        prop.kz = self.kz[i]
        prop.sy = self.sy[i]
        prop.sz = self.sz[i]
        prop.centerline_spacing = self.centerline_spacing[i]
        assert len(prop.ifile) == len(prop._nsm), (len(prop.ifile), len(prop._nsm))
        prop.n = len(i)

    def geom_check(self, missing: dict[str, np.ndarray]):
        materials = self.allowed_materials
        mids = hstack_msg([prop.material_id for prop in materials],
                          msg=f'no materials for {self.type}; {self.all_materials}')
        mids = np.unique(mids)
        geom_check(self,
                   missing,
                   material_id=(mids, self.material_id))

    @property
    def all_materials(self) -> list[MAT1]:
        if self.model.is_thermal:
            return [self.model.mat4, self.model.mat5]
        return [self.model.mat1]

    @property
    def allowed_materials(self) -> list[MAT1]:
        all_materials = self.all_materials
        materials = [mat for mat in all_materials if mat.n > 0]
        assert len(materials) > 0, f'{self.type}: all_allowed_materials={all_materials}\nall_materials={self.model.material_cards}'
        return materials

    def rho(self) -> np.ndarray:
        rho = get_density_from_material(self.material_id, self.allowed_materials)
        return rho

    def mass_per_length(self) -> np.ndarray:
        """m/L = rho*A + nsm (A from ``area``, so the pipe form works too)"""
        return self.rho() * self.area() + self._nsm

    @property
    def is_pipe(self) -> np.ndarray:
        """True for the curved pipe/elbow (FSI=1-6) form"""
        return self.beam_type == 2

    @property
    def max_id(self) -> int:
        return max(self.property_id.max(),
                   self.material_id.max(), )

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)

        def blank(value: float) -> Optional[float]:
            """nan -> blank"""
            return None if np.isnan(value) else value

        for (pid, mid, beam_type, nsm, rc, zc, rb, theta_b,
             # beam_type=1
             area, j, i1, i2,
             c1, c2, d1, d2, e1, e2, f1, f2,
             k1, k2, delta_n,
             # beam_type=2
             fsi, rm, t, p,
             centerline_spacing, alpha, flange,
             kx, ky, kz, sy, sz) in zip_longest(
                 self.property_id, self.material_id, self.beam_type,
                 self._nsm, self.rc, self.zc, self.rb, self.theta_b,
                 # beam_type=1
                 self.A, self.J, self.I1, self.I2,
                 self.c1, self.c2, self.d1, self.d2,
                 self.e1, self.e2, self.f1, self.f2,
                 self.k1, self.k2, self.delta_n,
                 # beam_type=2
                 self.fsi, self.rm, self.t, self.p,
                 self.centerline_spacing, self.alpha, self.flange,
                 self.kx, self.ky, self.kz, self.sy, self.sz):

            list_fields = ['PBEND', pid, mid, ]  # other
            if beam_type == 1:
                list_fields += [
                    area, i1, i2, j, blank(rb), blank(theta_b),
                    blank(c1), blank(c2), blank(d1), blank(d2),
                    blank(e1), blank(e2), blank(f1), blank(f2),
                    blank(k1), blank(k2), nsm, rc, zc, blank(delta_n)]
            elif beam_type == 2:
                list_fields += [
                    fsi, rm, t, blank(p), blank(rb), blank(theta_b),
                    blank(centerline_spacing), blank(alpha), nsm, rc, zc,
                    flange if flange != 0 else None, None, None,
                    blank(kx), blank(ky), blank(kz), None, blank(sy), blank(sz)]
            else:  # pragma: no cover
                raise RuntimeError(beam_type)
            bdf_file.write(print_card(list_fields))
        return

    def area(self) -> np.ndarray:
        """
        Gets the cross-sectional area

        Pipe form (FSI=1-6): A = pi*(ro^2 - ri^2) = 2*pi*RM*T with
        ro/ri = RM +/- T/2; T=0 is a solid circle of radius RM (QRG remark 5).
        """
        area = self.A.copy()
        ipipe = self.is_pipe
        if np.any(ipipe):
            rm = self.rm[ipipe]
            t = self.t[ipipe]
            area[ipipe] = np.where(t == 0., np.pi * rm ** 2, 2. * np.pi * rm * t)
        return area

    def area_inertia(self) -> tuple[np.ndarray, np.ndarray]:
        """
        Gets the area moments of inertia I1 (plane 1: R-theta; about Z)
        and I2 (plane 2: theta-Z; about R)

        Pipe form: I1 = I2 = pi/4*(ro^4 - ri^4); T=0 is a solid circle.
        """
        i1 = self.I1.copy()
        i2 = self.I2.copy()
        ipipe = self.is_pipe
        if np.any(ipipe):
            rm = self.rm[ipipe]
            t = self.t[ipipe]
            ro = rm + t / 2.
            ri = np.where(t == 0., 0., rm - t / 2.)
            ipipe_inertia = np.pi / 4. * (ro ** 4 - ri ** 4)
            i1[ipipe] = ipipe_inertia
            i2[ipipe] = ipipe_inertia
        return i1, i2

def listify(ji, nstations: int) -> np.ndarray:
    if ji is None:
        j = np.zeros(nstations)
    elif isinstance(ji, np.ndarray):
        j = ji
    elif isinstance(ji, float_types):
        j = np.full(nstations, ji)
    elif isinstance(ji, (tuple, list)):
        j = np.asarray(ji)
    else:  # pragma: no cover
        raise TypeError(type(ji))
    return j
