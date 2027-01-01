from __future__ import annotations
from typing import Optional, Any, TYPE_CHECKING
import numpy as np

from pyNastran.utils.numpy_utils import integer_types, float_types
from pyNastran.bdf.bdf_interface.assign_type_force import force_double, force_double_or_blank
from pyNastran.bdf.bdf_interface.assign_type import (
    integer, double, string, blank,
    integer_or_blank, double_or_blank, doubles_or_blank, string_or_blank,
    integer_double_or_blank,
    fields)
#from pyNastran.bdf.cards.elements.bars import set_blank_if_default

from pyNastran.bdfv.cards.base_card import (
    Element, Property, parse_check, save_ifile_comment)
from pyNastran.bdf.field_writer_8 import array_float_8_ascii
from pyNastran.bdfv.cards.write_utils import (
    get_print_card_size, array_str,
    array_default_int, array_default_float, array_float_nan,
    array_int_8_ascii, array_int_16_ascii, array_float_16_ascii)
from .rod import line_length_nan, line_centroid, line_centroid_with_spoints
from .bar import get_bar_vector, safe_normalize
from .utils import get_mass_from_property
from pyNastran.bdfv.bdf_interface.geom_check import geom_check, get_tabled_ids, get_tables_ids
from pyNastran.bdfv.utils import hstack_msg

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdfv.types import TextIOLike
    from pyNastran.bdf.bdf_interface.bdf_card import BDFCard
    from pyNastran.bdfv.bdf import BDF


class CBUSH(Element):
    """
    Generalized Spring-and-Damper Connection

    Defines a generalized spring-and-damper structural element that
    may be nonlinear or frequency dependent.

    +-------+-----+------+----+----+-------+----+----+-----+
    |   1   |  2  |  3   |  4 |  5 |   6   |  7 |  8 |  9  |
    +=======+=====+======+====+====+=======+====+====+=====+
    | CBUSH | EID | PID  | GA | GB | GO/X1 | X2 | X3 | CID |
    +-------+-----+------+----+----+-------+----+----+-----+
    |       |  S  | OCID | S1 | S2 |   S3  |    |    |     |
    +-------+-----+------+----+----+-------+----+----+-----+
    """
    _skip_equal_check = ['allowed_properties']
    @Element.clear_check
    def clear(self) -> None:
        self.property_id = np.array([], dtype='int32')

    def add(self, eid: int, pid: int, nids: list[int],
            x: Optional[list[float]], g0: Optional[int], cid=None,
            s: float=0.5, ocid: int=-1, si: Optional[list[float]]=None,
            ifile: int=0, comment: str='') -> int:
        """
        Creates a CBUSH card

        Parameters
        ----------
        eid : int
            Element id
        pid : int
            Property id (PBUSH)
        nids : list[int, int]
            node ids; connected grid points at ends A and B
            The nodes may be coincident, but then cid is required.
        x : list[float, float, float]; None
            list : the directional vector used to define the stiffnesses
                   or damping from the PBUSH card
            None : use g0
        g0 : int/None
            int : the directional vector used to define the stiffnesses
                  or damping from the PBUSH card
            None : use x
        cid : int; default=None
            Element coordinate system identification. A 0 means the basic
            coordinate system. If CID is blank, then the element coordinate
            system is determined from GO or Xi.
        s: float; default=0.5
            Location of spring damper (0 <= s <= 1.0)
        ocid : int; default=-1
            Coordinate system identification of spring-damper offset.
            (Integer > -1; Default = -1, which means the offset
            point lies on the line between GA and GB)
        si : list[float, float, float]; default=None
            Components of spring-damper offset in the OCID coordinate system
            if OCID > 0.
            None : [None, None, None]
        comment : str; default=''
            a comment for the card

        """
        nids = [0 if n is None else n for n in nids]
        self.cards.append((eid, pid, nids, cid, g0, x, s, ocid, si, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        fdouble_or_blank = double_or_blank if self.model.is_strict_card_parser else force_double_or_blank

        eid = integer(card, 1, 'eid')
        pid = integer_or_blank(card, 2, 'pid', default=eid)
        nfields = len(card)
        ga = integer(card, 3, 'ga')
        gb = integer_or_blank(card, 4, 'gb', default=0)

        #: Element coordinate system identification. A 0 means the basic
        #: coordinate system. If CID is blank, then the element coordinate
        #: system is determined from GO or Xi.
        #: (default=blank=element-based)
        cid = integer_or_blank(card, 8, 'cid', default=-1) if nfields > 8 else -1

        if nfields > 5:
            x1_g0 = integer_double_or_blank(card, 5, 'x1_g0')
            if type(x1_g0) is int or isinstance(x1_g0, integer_types):
                g0 = x1_g0
                x = None
            elif type(x1_g0) is float or isinstance(x1_g0, float):
                g0 = None
                x1 = x1_g0
                x2 = fdouble_or_blank(card, 6, 'x2', default=0.0)
                x3 = fdouble_or_blank(card, 7, 'x3', default=0.0)
                x = [x1, x2, x3]
                if not isinstance(cid, integer_types):
                    assert max(x) != min(x), 'x=%s' % x
            else:
                g0 = -1
                x = None
        else:
            g0 = -1
            x = None

        if nfields > 9:
            #: Location of spring damper (0 <= s <= 1.0)
            s = fdouble_or_blank(card, 9, 's', default=0.5)

            #: Coordinate system identification of spring-damper offset. See
            #: Remark 9. (Integer > -1; Default = -1, which means the offset
            #: point lies on the line between GA and GB
            ocid = integer_or_blank(card, 10, 'ocid', default=-1)

            #: Components of spring-damper offset in the OCID coordinate system
            #: if OCID > 0.
            if nfields > 11:
                if self.model.is_strict_card_parser:
                    si = doubles_or_blank(card, 11, 14, 's%d')
                else:
                    si = [force_double_or_blank(card, 11, 's1'),
                          force_double_or_blank(card, 12, 's2'),
                          force_double_or_blank(card, 13, 's3')]
            else:
                si = [None, None, None]
            assert nfields <= 14, f'len(CBUSH card) = {nfields:d}\ncard={card}'
        else:
            s = 0.5
            ocid = -1
            si = [None, None, None]
        self.cards.append((eid, pid, [ga, gb], cid, g0, x, s, ocid, si, ifile, comment))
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
        g0 = np.full(ncards, -1, dtype=idtype)
        x = np.full((ncards, 3), np.nan, dtype=fdtype)

        coord_id = np.zeros(ncards, dtype=idtype)
        s = np.zeros(ncards, dtype=fdtype)
        ocid = np.zeros(ncards, dtype=idtype)
        ocid_offset = np.full((ncards, 3), np.nan, dtype=fdtype)
        for icard, card in enumerate(cards):
            (eid, pid, _nodesi, cidi, g0i, xi, si, ocidi, ocid_offseti, ifilei, comment) = card
            if cidi is None:
                cidi = -1

            s[icard] = si
            coord_id[icard] = cidi
            ocid[icard] = ocidi
            if ocid_offseti is not None and ocid_offseti != [None, None, None]:
                ocid_offset[icard, :] = ocid_offseti

            if ifilei:
                ifile[icard] = ifilei
            element_id[icard] = eid
            property_id[icard] = pid
            if g0i is None or g0i <= 0:
                if xi is not None:
                    x[icard, :] = xi
                    if not np.all(np.isnan(x[icard, :])):
                        g0[icard] = 0
            else:
                g0[icard] = g0i
        self._save(element_id, property_id, nodes, x, g0,
                   s, coord_id, ocid, ocid_offset)
        self.cards = []

    def _save(self, element_id: np.ndarray,
              property_id: np.ndarray,
              nodes: np.ndarray,
              x: np.ndarray, g0: np.ndarray,
              s: np.ndarray,
              coord_id: np.ndarray,
              ocid: np.ndarray, ocid_offset: np.ndarray,
              ifile=None, comment=None) -> None:
        ncards = len(element_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.element_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            element_id = np.hstack([self.element_id, element_id])
            property_id = np.hstack([self.property_id, property_id])
            nodes = np.vstack([self.nodes, nodes])
            x = np.vstack([self.x, x])
            g0 = np.hstack([self.g0, g0])
            s = np.hstack([self.s, s])
            coord_id = np.hstack([self.coord_id, coord_id])
            ocid = np.hstack([self.ocid, ocid])
            ocid_offset = np.vstack([self.ocid_offset, ocid_offset])
        save_ifile_comment(self, ifile, comment)
        self.element_id = element_id
        self.property_id = property_id
        self.nodes = nodes
        self.x = x
        self.g0 = g0
        self.s = s
        self.coord_id = coord_id
        self.ocid = ocid
        self.ocid_offset = ocid_offset
        self.n = len(self.property_id)

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        nodes = np.hstack([self.nodes.ravel(), self.g0])
        used_dict['node_id'].append(nodes[nodes > 0])
        used_dict['property_id'].append(self.property_id)
        coords = np.unique(np.hstack([self.coord_id, self.ocid]))
        coords = coords[coords >= 0]
        used_dict['coord_id'].append(coords)

    def convert(self, xyz_scale: float=1.0, **kwargs) -> None:
        """
        s: float; default=0.5
            Location of spring damper (0 <= s <= 1.0)
        si : list[float, float, float]; default=None
            Components of spring-damper offset in the OCID coordinate system
            if OCID > 0.
            None : [None, None, None]
        """
        icoord = (self.coord_id != -1)
        ncoord = icoord.sum()

        is_x = self.is_x

        #xmax = self.x.max(axis=1)
        #xnan = np.isnan(xmax)
        nx = is_x.sum()
        if nx:
            ga = self.nodes[is_x, 0]
            grid_ga = self.model.grid.slice_card_by_id(ga, assume_sorted=True, sort_ids=False)
            cp = grid_ga.cp
            coords = self.model.coord.slice_card_by_id(cp, assume_sorted=True, sort_ids=False)
            xi = self.x[is_x, :].copy()
            ixyz = (coords.coord_type == 'R')
            irtz = (coords.coord_type == 'C')
            irtp = (coords.coord_type == 'S')
            xi[ixyz, :] *= xyz_scale
            xi[irtz, 0] *= xyz_scale
            xi[irtz, 2] *= xyz_scale
            xi[irtp, 0] *= xyz_scale
            self.x[is_x] = xi

        #if ncoord:
            #asfd
            #ib = self.offt
        self.s *= xyz_scale
        self.si *= xyz_scale

    def __apply_slice__(self, elem: CBUSH, i: np.ndarray) -> None:
        self._slice_comment(elem, i)
        elem.ifile = self.ifile[i]
        elem.element_id = self.element_id[i]
        elem.property_id = self.property_id[i]
        elem.nodes = self.nodes[i, :]
        elem.g0 = self.g0[i]
        elem.x = self.x[i, :]
        elem.s = self.s[i]
        elem.coord_id = self.coord_id[i]
        elem.ocid = self.ocid[i]
        elem.ocid_offset = self.ocid_offset[i, :]
        elem.n = len(i)

    @property
    def is_x(self) -> np.ndarray:
        return self.g0 == 0

    @property
    def is_g0(self) -> np.ndarray:
        return self.g0 > 0

    @property
    def si(self) -> np.ndarray:
        return self.ocid_offset
    @si.setter
    def si(self, ocid_offset: np.ndarray) -> None:
        self.ocid_offset = ocid_offset

    @property
    def max_id(self) -> int:
        return max(self.element_id.max(), self.property_id.max(), self.nodes.max(),
                   self.g0.max(), self.coord_id.max(), self.ocid.max())

    @parse_check
    def write_file_8(self, bdf_file: TextIOLike,
                     write_card_header: bool=False) -> None:
        n = len(self.element_id)
        if n == 0:
            return
        if self.max_id >= 100_000_000:
            self.write_file(bdf_file, size=16, write_card_header=write_card_header)
            return
        if np.any(np.isnan(self.s)):
            raise RuntimeError('nans found')

        no_cid = bool(np.all(self.coord_id == -1))
        no_ocid = bool(np.all(self.ocid == -1))
        all_s_default = bool(np.all(self.s == 0.5))
        no_si = bool(np.all(np.isnan(self.si)))
        no_line2 = no_ocid and all_s_default and no_si

        all_g0_none = bool(np.all(self.g0 == -1))
        all_g0_pos = bool(np.all(self.g0 > 0))
        chunk = 65_536
        cbush_prefix = np.frombuffer(b'CBUSH', dtype=np.uint8)

        if no_line2:
            if not no_cid:
                width = 73
            elif all_g0_none:
                width = 41
            elif all_g0_pos:
                width = 49
            else:
                width = 65

            line_buf = np.full((min(n, chunk), width), 32, dtype=np.uint8)
            line_buf[:, 0:5] = cbush_prefix
            line_buf[:, width - 1] = 10
            for i0 in range(0, n, chunk):
                i1 = min(i0 + chunk, n)
                m = i1 - i0
                lb = line_buf[:m]
                lb[:, 8:16] = array_int_8_ascii(self.element_id[i0:i1])
                lb[:, 16:24] = array_int_8_ascii(self.property_id[i0:i1])
                lb[:, 24:40] = array_int_8_ascii(self.nodes[i0:i1].ravel()).reshape(m, 16)
                if not all_g0_none:
                    g0_c = self.g0[i0:i1]
                    if all_g0_pos:
                        lb[:, 40:48] = array_int_8_ascii(g0_c)
                    else:
                        lb[:, 40:64] = 32
                        pos_g0 = g0_c > 0
                        use_x = (g0_c != -1) & ~pos_g0
                        if np.any(pos_g0):
                            lb[pos_g0, 40:48] = array_int_8_ascii(g0_c[pos_g0])
                        if np.any(use_x):
                            xc = self.x[i0:i1][use_x]
                            assert not np.any(np.isnan(xc)), xc
                            lb[use_x, 40:64] = array_float_8_ascii(xc).reshape(int(np.count_nonzero(use_x)), 24)
                if not no_cid:
                    lb[:, 64:72] = array_int_8_ascii(self.coord_id[i0:i1], default=-1)
                bdf_file.write(lb.tobytes().decode('ascii'))
            return

        # Multiline-capable path (some elements have s != 0.5, ocid != -1, or si)
        for i0 in range(0, n, chunk):
            i1 = min(i0 + chunk, n)
            m = i1 - i0
            g0_c = self.g0[i0:i1]
            s_c = self.s[i0:i1]
            ocid_c = self.ocid[i0:i1]
            si_c = self.si[i0:i1]
            has_si = ~np.all(np.isnan(si_c), axis=1)
            has_line2 = (s_c != 0.5) | (ocid_c != -1) | has_si

            line1 = np.full((m, 73), 32, dtype=np.uint8)
            line1[:, 0:5] = cbush_prefix
            line1[:, 8:16] = array_int_8_ascii(self.element_id[i0:i1])
            line1[:, 16:24] = array_int_8_ascii(self.property_id[i0:i1])
            line1[:, 24:40] = array_int_8_ascii(self.nodes[i0:i1].ravel()).reshape(m, 16)
            if not all_g0_none:
                if all_g0_pos:
                    line1[:, 40:48] = array_int_8_ascii(g0_c)
                else:
                    pos_g0 = g0_c > 0
                    use_x = (g0_c != -1) & ~pos_g0
                    if np.any(pos_g0):
                        line1[pos_g0, 40:48] = array_int_8_ascii(g0_c[pos_g0])
                    if np.any(use_x):
                        xc = self.x[i0:i1][use_x]
                        assert not np.any(np.isnan(xc)), xc
                        line1[use_x, 40:64] = array_float_8_ascii(xc).reshape(int(np.count_nonzero(use_x)), 24)
            if not no_cid:
                line1[:, 64:72] = array_int_8_ascii(self.coord_id[i0:i1], default=-1)
            line1[:, 72] = 10

            n_line2 = int(np.count_nonzero(has_line2))
            if n_line2 == 0:
                bdf_file.write(line1.tobytes().decode('ascii'))
            else:
                line2 = np.full((n_line2, 49), 32, dtype=np.uint8)
                s_sub = s_c[has_line2]
                s_nondef = (s_sub != 0.5)
                if np.any(s_nondef):
                    line2[s_nondef, 8:16] = array_float_8_ascii(s_sub[s_nondef])
                line2[:, 16:24] = array_int_8_ascii(ocid_c[has_line2], default=-1)
                si_sub = si_c[has_line2]
                si_valid = ~np.isnan(si_sub)
                if np.any(si_valid):
                    si_buf = np.full((n_line2, 3, 8), 32, dtype=np.uint8)
                    si_buf[si_valid] = array_float_8_ascii(si_sub[si_valid])
                    line2[:, 24:48] = si_buf.reshape(n_line2, 24)
                line2[:, 48] = 10

                if n_line2 == m:
                    buf2 = np.empty((m, 122), dtype=np.uint8)
                    buf2[:, :73] = line1
                    buf2[:, 73:] = line2
                    bdf_file.write(buf2.tobytes().decode('ascii'))
                else:
                    splits = np.flatnonzero(has_line2[1:] != has_line2[:-1]) + 1
                    starts = np.concatenate(([0], splits))
                    ends = np.concatenate((splits, [m]))
                    parts = []
                    l2_pos = 0
                    for s_i, e_i in zip(starts.tolist(), ends.tolist()):
                        if has_line2[s_i]:
                            k = e_i - s_i
                            pair = np.empty((k, 122), dtype=np.uint8)
                            pair[:, :73] = line1[s_i:e_i]
                            pair[:, 73:] = line2[l2_pos:l2_pos + k]
                            parts.append(pair.tobytes())
                            l2_pos += k
                        else:
                            parts.append(line1[s_i:e_i].tobytes())
                    bdf_file.write(b''.join(parts).decode('ascii'))

    @parse_check
    def write_file(self, bdf_file: TextIOLike, size: int=8,
                   is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        if size == 8:
            self.write_file_8(bdf_file, write_card_header=write_card_header)
            return

        # Fast vectorized large-field path when no continuation line (s=0.5, ocid=-1, si=nan)
        n = len(self.element_id)
        if n == 0:
            return
        no_cont = (
            bool(np.all(self.ocid == -1)) and
            bool(np.all(np.isnan(self.s) | (self.s == 0.5))) and
            bool(np.all(np.isnan(self.si)))
        )
        if no_cont:
            chunk = 65_536
            # Line 1: 'CBUSH*  '(8)+eid(16)+pid(16)+ga(16)+gb(16)+'\n'(1) = 73
            # Line 2: '*       '(8)+x1/g0(16)+x2(16)+x3(16)+cid(16)+'\n'(1) = 73 -> 146
            line_buf = np.full((min(n, chunk), 146), 32, dtype=np.uint8)
            line_buf[:, 0:6] = np.frombuffer(b'CBUSH*', dtype=np.uint8)
            line_buf[:, 72] = 10
            line_buf[:, 73] = 42
            line_buf[:, 145] = 10
            for i0 in range(0, n, chunk):
                i1 = min(i0 + chunk, n)
                m = i1 - i0
                lb = line_buf[:m]
                lb[:, 8:24] = array_int_16_ascii(self.element_id[i0:i1])
                lb[:, 24:40] = array_int_16_ascii(self.property_id[i0:i1])
                lb[:, 40:56] = array_int_16_ascii(self.nodes[i0:i1, 0])
                lb[:, 56:72] = array_int_16_ascii(self.nodes[i0:i1, 1], default=0)
                lb[:, 81:129] = 32
                g0_sub = self.g0[i0:i1]
                is_g0 = g0_sub > 0
                is_vec = g0_sub == 0
                if np.any(is_g0):
                    lb[is_g0, 81:97] = array_int_16_ascii(g0_sub[is_g0])
                if np.any(is_vec):
                    lb[is_vec, 81:129] = array_float_16_ascii(
                        self.x[i0:i1][is_vec], is_double=is_double).reshape(-1, 48)
                lb[:, 129:145] = array_int_16_ascii(self.coord_id[i0:i1], default=-1)
                bdf_file.write(lb.tobytes().decode('ascii'))
            return

        element_ids = array_str(self.element_id, size=size)
        property_ids = array_str(self.property_id, size=size)
        nodess = array_str(self.nodes, size=size)
        ocids = array_default_int(self.ocid, default=-1, size=size)
        cids = array_default_int(self.coord_id, default=-1, size=size)
        ss = array_default_float(self.s, default=0.5, size=size, is_double=False)
        for eid, pid, nodes, g0, x, cid, s, ocid, si in zip(element_ids, property_ids, nodess,
                                                            self.g0, self.x, cids, ss, ocids, self.si):
            n1, n2 = nodes

            if g0 == -1:
                x1 = ''
                x2 = ''
                x3 = ''
            elif g0 > 0:
                x1 = g0
                x2 = ''
                x3 = ''
            else:
                x1, x2, x3 = x # self.get_x_g0_defaults()
                assert not np.any(np.isnan(x)), x

            si1, si2, si3 = '', '', ''
            if not np.all(np.isnan(si)):
                si1, si2, si3 = si
            list_fields = ['CBUSH', eid, pid, n1, n2,
                           x1, x2, x3,
                           cid, s, ocid, si1, si2, si3]
            bdf_file.write(print_card(list_fields))
        return

    def geom_check(self, missing: dict[str, np.ndarray]):
        nid = self.model.grid.node_id
        pids = hstack_msg([prop.property_id for prop in self.allowed_properties],
                          msg=f'no bush properties for {self.type}')
        pids.sort()
        geom_check(self,
                   missing,
                   node=(nid, self.nodes),
                   property_id=(pids, self.property_id))

    @property
    def allowed_properties(self):
        return [prop for prop in [self.model.pbush]
                if prop.n > 0]

    def mass(self) -> np.ndarray:
        mass = get_mass_from_property(self.property_id, self.allowed_properties)
        return mass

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

    def get_bar_vector(self, xyz1: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        idefault = (self.coord_id == -1)
        icoord = ~idefault

        i = np.full(self.x.shape, np.nan, self.x.dtype)
        j = np.full(self.x.shape, np.nan, self.x.dtype)
        k = np.full(self.x.shape, np.nan, self.x.dtype)
        xyz1, xyz2 = self.get_xyz()
        i_vector = xyz2 - xyz1
        nelement = self.n
        maxs = np.abs(i_vector).max(axis=1)
        assert len(maxs) == nelement, (len(maxs), nelement)

        if np.any(idefault):
            sub_i = i_vector[idefault, :]
            ihat = safe_normalize(sub_i)

            index = np.where(idefault)[0]
            sub_cbush = self.slice_card_by_index(index)
            v, cd = get_bar_vector(sub_cbush, xyz1[idefault, :])

            ki = np.cross(ihat, v, axis=1)
            khat = safe_normalize(ki)
            jhat = np.cross(khat, ihat, axis=1)
            i[idefault, :] = ihat
            j[idefault, :] = jhat
            k[idefault, :] = khat

        if np.any(icoord):
            coord_ids = self.coord_id[icoord]
            assert len(coord_ids) == icoord.sum()
            coords = self.model.coord.slice_card_by_id(coord_ids, sort_ids=False)
            ihat = coords.i
            jhat = coords.j
            khat = coords.k
            i[icoord, :] = ihat
            j[icoord, :] = jhat
            k[icoord, :] = khat
        #if 0:
            #v, cd = get_bar_vector(self, xyz1)
        return i, j, k

    def get_axes(self, xyz1: np.ndarray, xyz2: np.ndarray,
                 ) -> tuple[np.ndarray, np.ndarray, np.ndarray,
                            np.ndarray, np.ndarray, np.ndarray]:
        #log = self.model.log
        coords = self.model.coord
        #xyz1, xyz2 = self.get_xyz()

        neids = xyz1.shape[0]
        #i = xyz2 - xyz1
        #ihat_norm = np.linalg.norm(i, axis=1)
        #assert len(ihat_norm) == neids
        #if min(ihat_norm) == 0.:
            #msg = 'xyz1=%s xyz2=%s\n%s' % (xyz1, xyz2, self)
            #log.error(msg)
            #raise ValueError(msg)
        #i_offset = i / ihat_norm[:, np.newaxis]

        #log.info(f'x =\n{self.x}')
        #log.info(f'g0   = {self.g0}')
        ihat, yhat, zhat = self.get_bar_vector(xyz1)

        v = yhat
        wa = np.zeros(ihat.shape, ihat.dtype)
        wb = wa
        #ihat = xform[0, :]
        #yhat = xform[1, :]
        #zhat = xform[2, :]
        #wa, wb, _ihat, jhat, khat = out

        # we finally have the nodal coordaintes!!!! :)
        return v, ihat, yhat, zhat, wa, wb

    def length(self) -> np.ndarray:
        length = line_length_nan(self.model, self.nodes, default_node=-1)
        return length

    def centroid(self) -> np.ndarray:
        centroid = line_centroid_with_spoints(self.model, self.nodes)
        return centroid


class PBUSH(Property):
    """
    Generalized Spring-and-Damper Property
    Defines the nominal property values for a generalized spring-and-damper
    structural element.

    +-------+-----+-------+------+-------+-----+-----+-----+----+
    |   1   |  2  |   3   |   4  |   5   |  6  |  7  |  8  | 9  |
    +=======+=====+=======+======+=======+=====+=====+=====+====+
    | PBUSH | PID |   K   |  K1  |   K2  |  K3 |  K4 |  K5 | K6 |
    +-------+-----+-------+------+-------+-----+-----+-----+----+
    |       |  B  |  B1   |  B2  |   B3  |  B4 |  B5 |  B6 |    |
    +-------+-----+-------+------+-------+-----+-----+-----+----+
    |       | GE  |  GE1  |  GE2 |  GE3  | GE4 | GE5 | GE6 |    |
    +-------+-----+-------+------+-------+-----+-----+-----+----+
    |       | RCV |  SA   |  ST  |   EA  |  ET |     |     |    |
    +-------+-----+-------+------+-------+-----+-----+-----+----+
    |       |  M  |  MASS |      |       |     |     |     |    |
    +-------+-----+-------+------+-------+-----+-----+-----+----+
    |       |  T  | ALPHA | TREF | COINL |     |     |     |    |
    +-------+-----+-------+------+-------+-----+-----+-----+----+

    RCV was added <= MSC 2016
    MASS was added <= MSC 2016
    T/ALPHA/TREF/COINL was added in MSC 2021
    """
    @Property.clear_check
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.property_id = np.array([], dtype='int32')
        self.k_fields = np.zeros((0, 6), dtype=fdtype)
        self.b_fields = np.zeros((0, 6), dtype=fdtype)
        self.ge_fields = np.zeros((0, 6), dtype=fdtype)
        self.rcv_fields = np.zeros((0, 4), dtype=fdtype)
        self._mass = np.array([], dtype=fdtype)
        self.alpha = np.array([], dtype=fdtype)
        self.tref = np.array([], dtype=fdtype)
        self.coincident_length = np.array([], dtype=fdtype)

    def add(self, pid: int, k: list[float], b: list[float], ge: list[float],
            rcv: Optional[list[float]]=None, mass: float=0.0,
            alpha: float=0.0, tref: float=0.0, coincident_length=None,
            ifile: int=0, comment: str='') -> int:
        """
        Creates a PBUSH card, which defines a property for a PBUSH

        Parameters
        ----------
        pid : int
            property id
        k : list[float]
            Stiffness values in directions 1 through 6.
            len(k) = 6
        b : list[float]
            Damping coefficients in direction 1 through 6 in units of
            force per unit velocity
            len(b) = 6
        ge : list[float]
            Structural damping constant in directions 1 through 6.
            len(ge) = 6
        rcv : list[float]; default=None -> (None, None, None, None)
            [sa, st, ea, et] = rcv
            length(rcv) = 4
        mass : float; default=0.0
            lumped mass of the CBUSH
            This is an MSC only parameter.
        comment : str; default=''
            a comment for the card

        """
        if isinstance(k, float_types):
            k = [k] * 6
        if isinstance(b, float_types):
            b = [b] * 6
        if isinstance(ge, float_types):
            ge = [ge] * 6
        assert len(k) >= 0
        self.cards.append((pid, k, b, ge, rcv,
                           mass, alpha, tref, coincident_length, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        model = self.model
        fdouble_or_blank = double_or_blank if model.is_strict_card_parser else force_double_or_blank

        k_fields = []
        b_fields = []
        ge_fields = []
        t_fields = [np.nan, np.nan, np.nan]
        rcv_fields = [1., 1., 1., 1.]
        mass = 0.0

        pid = integer(card, 1, 'pid')

        nfields = card.nfields
        istart = 2
        while istart < nfields:
            pname = string(card, istart, 'pname')

            if pname == 'K':
                # Flag indicating that the next 1 to 6 fields are stiffness values in
                # the element coordinate system.
                #self.k = string(card, istart, 'k')

                #: Nominal stiffness values in directions 1 through 6.
                #: See Remarks 2 and 3. (Real; Default = 0.0)
                k_fields = self._read_var(card, 'Ki', istart + 1, istart + 7)

            elif pname == 'B':
                # Flag indicating that the next 1 to 6 fields are force-per-velocity
                # damping.
                #self.b = string(card, istart, 'b')

                #: Force per unit velocity (Real)
                #: Nominal damping coefficients in direction 1 through 6 in units of
                #: force per unit velocity. See Remarks 2, 3, and 9. (Real; Default=0.)
                b_fields = self._read_var(card, 'Bi', istart + 1, istart + 7)

            elif pname == 'GE':
                # Flag indicating that the next fields, 1 through 6 are structural
                # damping constants. See Remark 7. (Character)
                #self.ge = string(card, istart, 'ge')

                #: Nominal structural damping constant in directions 1 through 6. See
                #: Remarks 2. and 3. (Real; Default = 0.0)
                ge_fields = self._read_var(card, 'GEi', istart + 1, istart + 7)
            elif pname == 'RCV':
                rcv_fields = read_pbush_rcv(model, card, istart)
            elif pname == 'M':
                # Lumped mass of the cbush; default=0.0
                mass = fdouble_or_blank(card, istart + 1, 'mass', default=0.0)
            elif pname == 'T':
                t_fields = self._read_var(card, 'Ti', istart + 1, istart + 4)
                assert len(t_fields) == 3, t_fields
            else:
                raise RuntimeError(f'unsupported PBUSH type; pname={pname!r}\n{card}')
                #break #  old version...
            istart += 8

        alpha, tref, coincident_length = t_fields
        assert len(k_fields) >= 0
        self.cards.append((pid, k_fields, b_fields, ge_fields, rcv_fields,
                           mass, alpha, tref, coincident_length, ifile, comment))
        self.n += 1
        return self.n - 1

    @Property.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        property_id = np.zeros(ncards, dtype=idtype)

        k_fields = np.zeros((ncards, 6), dtype=fdtype)
        b_fields = np.zeros((ncards, 6), dtype=fdtype)
        ge_fields = np.zeros((ncards, 6), dtype=fdtype)
        rcv_fields = np.zeros((ncards, 4), dtype=fdtype)
        _mass = np.zeros(ncards, dtype=fdtype)
        alpha = np.zeros(ncards, dtype=fdtype)
        tref = np.zeros(ncards, dtype=fdtype)
        coincident_length = np.zeros(ncards, dtype=fdtype)
        comment = {}
        for icard, card in enumerate(self.cards):
            (pid, k_fieldsi, b_fieldsi, ge_fieldsi, rcv_fieldsi,
             massi, alphai, trefi, coincident_lengthi, ifilei, commenti) = card

            ifile[icard] = ifilei
            property_id[icard] = pid
            if commenti:
                comment[pid] = commenti
            if k_fieldsi:
                k_fields[icard, :len(k_fieldsi)] = k_fieldsi
            if b_fieldsi:
                b_fields[icard, :len(b_fieldsi)] = b_fieldsi
            if ge_fieldsi:
                ge_fields[icard, :len(ge_fieldsi)] = ge_fieldsi
            #t_fields[icard, :] = t_fields
            rcv_fields[icard, :] = rcv_fieldsi
            _mass[icard] = massi
            alpha[icard] = alphai
            tref[icard] = trefi
            coincident_length[icard] = coincident_lengthi
        self._save(property_id, k_fields, b_fields, ge_fields, rcv_fields,
                   _mass, alpha, tref, coincident_length, ifile=ifile, comment=comment)
        self.cards = []

    def _save(self, property_id, k_fields, b_fields, ge_fields, rcv_fields,
              _mass, alpha, tref, coincident_length,
              ifile=None, comment=None) -> None:
        fdtype = self.model.fdtype
        ncards = len(property_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if _mass is None:
            _mass = np.zeros(ncards, dtype=fdtype)
        if alpha is None:
            alpha = np.zeros(ncards, dtype=fdtype)
        if tref is None:
            tref = np.zeros(ncards, dtype=fdtype)
        if coincident_length is None:
            coincident_length = np.zeros(ncards, dtype=fdtype)
        if ge_fields.ndim == 1:
            ge_fields2 = np.zeros((ncards, 6), dtype=fdtype)
            ge_fields2[:, :] = ge_fields[:, np.newaxis]
            ge_fields = ge_fields2
            del ge_fields2

        if len(self.property_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            property_id = np.hstack([self.property_id, property_id])
            k_fields = np.vstack([self.k_fields, k_fields])
            b_fields = np.vstack([self.b_fields, b_fields])
            ge_fields = np.vstack([self.ge_fields, ge_fields])
            rcv_fields = np.vstack([self.rcv_fields, rcv_fields])
            _mass = np.hstack([self._mass, _mass])
            alpha = np.hstack([self.alpha, alpha])
            tref = np.hstack([self.tref, tref])
            coincident_length = np.hstack([self.coincident_length, coincident_length])

        save_ifile_comment(self, ifile, comment)
        self.property_id = property_id
        self.k_fields = k_fields
        self.b_fields = b_fields
        self.ge_fields = ge_fields
        self.rcv_fields = rcv_fields
        self._mass = _mass
        self.alpha = alpha
        self.tref = tref
        self.coincident_length = coincident_length
        self.n = len(self.property_id)

    def __apply_slice__(self, prop: PBUSH, i: np.ndarray) -> None:
        self._slice_comment(prop, i)
        prop.ifile = self.ifile[i]
        prop.property_id = self.property_id[i]
        prop.k_fields = self.k_fields[i, :]
        prop.b_fields = self.b_fields[i, :]
        prop.ge_fields = self.ge_fields[i, :]
        prop.rcv_fields = self.rcv_fields[i, :]
        prop._mass = self._mass[i]
        prop.alpha = self.alpha[i]
        prop.tref = self.tref[i]
        prop.coincident_length = self.coincident_length[i]
        prop.n = len(i)

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        used_dict['pbusht_id'].append(self.property_id)

    def convert(self,
                xyz_scale: float=1.0,
                mass_scale: float=1.0,
                temperature_scale: float=1.0,
                linear_stiffness_scale: float= 1.0,
                rotational_stiffness_scale: float= 1.0,
                linear_damping_scale: float= 1.0,
                rotational_damping_scale: float= 1.0,
                alpha_scale: float=1.0, **kwargs) -> None:
        self._mass *= mass_scale
        self.k_fields[:, [0, 1, 2]] *= linear_stiffness_scale
        self.k_fields[:, [3, 4, 5]] *= rotational_stiffness_scale

        self.b_fields[:, [0, 1, 2]] *= linear_damping_scale
        self.b_fields[:, [3, 4, 5]] *= rotational_damping_scale
        self.coincident_length *= temperature_scale
        self.tref *= xyz_scale
        self.alpha *= alpha_scale

    @classmethod
    def _read_var(cls, card, var_prefix, istart, iend):
        ki = fields(double_or_blank, card, var_prefix, istart, iend)
        return ki

    def geom_check(self, missing: dict[str, np.ndarray]):
        pass
        #nid = self.model.grid.node_id
        #pids = hstack_msg(
          #[prop.property_id for prop in self.allowed_properties],
          #msg=f'no spring properties for {self.type}')
        #pids.sort()
        #geom_check(self,
                   #missing,
                   #node=(nid, self.nodes),
                   #property_id=(pids, self.property_id))

    @property
    def max_id(self) -> int:
        return self.property_id.max()

    @parse_check
    def write_file(self, bdf_file: TextIOLike, size: int=8,
                   is_double: bool=False,
                   write_card_header: bool=False) -> None:
        n = len(self.property_id)
        if n == 0:
            return
        print_card, size = get_print_card_size(size, self.max_id)

        # Fast vectorized path for K-only PBUSH cards (no B, GE, RCV, T, MASS)
        is_k_only = (
            bool(np.all(np.isnan(self.b_fields))) and
            bool(np.all(np.isnan(self.ge_fields))) and
            bool(np.all(self.rcv_fields == 1.0)) and
            bool(np.all(np.isnan(self.alpha))) and
            bool(np.all(np.isnan(self.tref))) and
            bool(np.all(np.isnan(self.coincident_length))) and
            bool(np.all(self._mass == 0.0)) and
            bool(np.all(np.any(np.isfinite(self.k_fields), axis=1)))
        )
        if is_k_only:
            chunk = 65_536
            if size == 8:
                # 'PBUSH   '(8) + pid(8) + '       K'(8) + k1..k6(48) + '\n'(1) = 73
                line_buf = np.full((min(n, chunk), 73), 32, dtype=np.uint8)
                line_buf[:, 0:5] = np.frombuffer(b'PBUSH', dtype=np.uint8)
                line_buf[:, 23] = 75  # 'K'
                line_buf[:, 72] = 10
                for i0 in range(0, n, chunk):
                    i1 = min(i0 + chunk, n)
                    m = i1 - i0
                    lb = line_buf[:m]
                    lb[:, 8:16] = array_int_8_ascii(self.property_id[i0:i1])
                    kf = self.k_fields[i0:i1]
                    lb[:, 24:72] = 32
                    fin = np.isfinite(kf)
                    if np.all(fin):
                        lb[:, 24:72] = array_float_8_ascii(kf).reshape(m, 48)
                    else:
                        k_view = lb[:, 24:72].reshape(m, 6, 8)
                        k_view[fin] = array_float_8_ascii(kf[fin])
                    bdf_file.write(lb.tobytes().decode('ascii'))
            else:
                # Line 1: 'PBUSH*  '(8)+pid(16)+'               K'(16)+k1(16)+k2(16)+'\n'(1)=73
                # Line 2: '*       '(8)+k3(16)+k4(16)+k5(16)+k6(16)+'\n'(1)=73 -> 146
                line_buf = np.full((min(n, chunk), 146), 32, dtype=np.uint8)
                line_buf[:, 0:6] = np.frombuffer(b'PBUSH*', dtype=np.uint8)
                line_buf[:, 39] = 75  # 'K'
                line_buf[:, 72] = 10
                line_buf[:, 73] = 42
                line_buf[:, 145] = 10
                for i0 in range(0, n, chunk):
                    i1 = min(i0 + chunk, n)
                    m = i1 - i0
                    lb = line_buf[:m]
                    lb[:, 8:24] = array_int_16_ascii(self.property_id[i0:i1])
                    kf = self.k_fields[i0:i1]
                    fin = np.isfinite(kf)
                    if np.all(fin):
                        ka = array_float_16_ascii(kf, is_double=is_double)
                        lb[:, 40:72] = ka[:, 0:2, :].reshape(m, 32)
                        lb[:, 81:145] = ka[:, 2:6, :].reshape(m, 64)
                    else:
                        ka = np.full((m, 6, 16), 32, dtype=np.uint8)
                        ka[fin] = array_float_16_ascii(kf[fin], is_double=is_double)
                        lb[:, 40:72] = ka[:, 0:2, :].reshape(m, 32)
                        lb[:, 81:145] = ka[:, 2:6, :].reshape(m, 64)
                    bdf_file.write(lb.tobytes().decode('ascii'))
            return

        #RCV was added <= MSC 2016
        #MASS was added <= MSC 2016
        #T/ALPHA/TREF/COINL was added in MSC 2021
        no_rcv = self.rcv_fields.max() == 1. and self.rcv_fields.min() == 1.
        no_t = np.any(np.isfinite(self.alpha)) | np.any(np.isfinite(self.tref)) | np.any(np.isfinite(self.coincident_length))
        no_mass = np.any(np.abs(self._mass) > 0.0)
        if no_rcv and no_t and no_mass:
            # MSC 2005r2
            for pid, k_fields, b_fields, ge_fields in zip(self.property_id, self.k_fields, self.b_fields,
                                                          self.ge_fields):
                list_fields = ['PBUSH', pid]
                _set_fields_pbush(list_fields, 'K', k_fields)
                _set_fields_pbush(list_fields, 'B', b_fields)
                _set_fields_pbush(list_fields, 'GE', ge_fields)
                bdf_file.write(print_card(list_fields))
        #elif no_t:
        else:
            for pid, k_fields, b_fields, ge_fields, rcv_fields, alpha, tref, coincident_length, mass in zip(
                    self.property_id, self.k_fields, self.b_fields,
                    self.ge_fields, self.rcv_fields,
                    self.alpha, self.tref, self.coincident_length, self._mass):
                #self.k_fields[icard, :] = k_fields
                #if b_fields:
                    #self.b_fields[icard, :] = b_fields
                #if ge_fields:
                    #self.ge_fields[icard, :] = ge_fields
                #self.rcv_fields[icard, :] = rcv_fields
                #self.mass[icard] = mass
                #self.alpha[icard] = alpha
                #self.tref[icard] = tref
                #self.coinl[icard] = coinl

                mass = None if mass == 0.0 else mass
                rcv_fields = [None if rcv == 1.0 else rcv
                              for rcv in rcv_fields]
                list_fields = ['PBUSH', pid]
                _set_fields_pbush(list_fields, 'K', k_fields)
                _set_fields_pbush(list_fields, 'B', b_fields)
                _set_fields_pbush(list_fields, 'GE', ge_fields)
                _set_fields_pbush(list_fields, 'RCV', rcv_fields)
                _set_fields_pbush(list_fields, 'M', [mass])
                _set_fields_pbush(list_fields, 'T', [alpha, tref, coincident_length])

                bdf_file.write(print_card(list_fields))
        return

    # @property
    # def all_materials(self) -> list[Any]:
    #     return [self.model.mat1]

    # @property
    # def allowed_materials(self) -> list[Any]:
    #     all_materials = self.all_materials
    #     materials = [mat for mat in all_materials if mat.n > 0]
    #     assert len(materials) > 0, f'{self.type}: all_allowed_materials={all_materials}\nall_materials={self.model.material_cards}'
    #     return materials

    # TODO: PBUSH1D.mass() method is shadowed by the self.mass ndarray attribute set in clear()/_save().
    def mass(self) -> np.ndarray:
        mass = self._mass
        return mass

def read_pbush_rcv(model: BDF, card, istart: int) -> tuple[float, float, float, float]:
    """
    Flag indicating that the next 1 to 4 fields are stress or strain
    coefficients. (Character)
    """
    fdouble_or_blank = double_or_blank if model.is_strict_card_parser else force_double_or_blank

    #self.rcv = string(card, istart, 'rcv')
    sa = fdouble_or_blank(card, istart + 1, 'sa', default=1.)
    st = fdouble_or_blank(card, istart + 2, 'st', default=1.)
    ea = fdouble_or_blank(card, istart + 3, 'ea', default=1.)
    et = fdouble_or_blank(card, istart + 4, 'et', default=1.)
    return sa, st, ea, et


class PBUSHT(Property):
    #def __init__(self, pid, k_tables, b_tables,
                 #ge_tables, kn_tables, comment=''):
        #BushingProperty.__init__(self)
        #if comment:
            #self.comment = comment
        #self.pid = pid

        #_append_nones(k_tables, 6)
        #_append_nones(b_tables, 6)
        #_append_nones(ge_tables, 6)
        #_append_nones(kn_tables, 6)

        #self.k_tables = k_tables
        #self.b_tables = b_tables
        #self.ge_tables = ge_tables
        #self.kn_tables = kn_tables

    @Property.clear_check
    def clear(self) -> None:
        self.property_id = np.array([], dtype='int32')
        self.k_tables = np.zeros((0, 6), dtype='int32')
        self.b_tables = np.zeros((0, 6), dtype='int32')
        self.ge_tables = np.zeros((0, 6), dtype='int32')
        self.kn_tables = np.zeros((0, 6), dtype='int32')

    def add(self, pid: int, k_tables: Optional[list[int]]=None,
            b_tables: Optional[list[int]]=None,
            ge_tables: Optional[list[int]]=None,
            kn_tables: Optional[list[int]]=None,
            ifile: int=0, comment: str='') -> int:
        self.cards.append((pid, k_tables, b_tables, ge_tables, kn_tables, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """
        Adds a PBUSHT card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        k_tables = [0] * 6
        b_tables = [0] * 6
        ge_tables = [0] * 6
        kn_tables = [0] * 6

        pid = integer(card, 1, 'pid')
        nfields = len(card) - 1
        nrows = nfields // 8
        if nfields % 8 != 0:
            nrows += 1

        for irow in range(nrows):
            ifield = 1 + irow * 8
            param = string(card, ifield + 1, 'param_type')
            table = []
            for j in range(6):
                table_value = integer_or_blank(card, ifield + j + 2, param + '%i' % (j+1),
                                               default=0)
                table.append(table_value)
            if param == 'K':
                k_tables = table
            elif param == 'B':
                b_tables = table
            elif param == 'GE':
                ge_tables = table
            elif param == 'KN':
                kn_tables = table
            else:  # pragma: no cover
                raise ValueError(param)
        self.cards.append((pid, k_tables, b_tables, ge_tables, kn_tables, ifile, comment))
        self.n += 1
        return self.n - 1
        #return PBUSHT(pid, k_tables, b_tables, ge_tables, kn_tables,
                      #comment=comment)

    @Property.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        ifile = np.zeros(ncards, dtype='int32')
        property_id = np.zeros(ncards, dtype='int32')
        k_tables = np.zeros((ncards, 6), dtype='int32')
        b_tables = np.zeros((ncards, 6), dtype='int32')
        ge_tables = np.zeros((ncards, 6), dtype='int32')
        kn_tables = np.zeros((ncards, 6), dtype='int32')
        for icard, card in enumerate(self.cards):
            pid, k_tablesi, b_tablesi, ge_tablesi, kn_tablesi, ifilei, commenti = card
            ifile[icard] = ifilei
            property_id[icard] = pid
            is_tablei = False
            if k_tablesi:
                k_tables[icard, :] = k_tablesi
                is_tablei = True
            if b_tablesi:
                b_tables[icard, :] = b_tablesi
                is_tablei = True
            if ge_tablesi:
                ge_tables[icard, :] = ge_tablesi
                is_tablei = True
            if kn_tablesi:
                kn_tables[icard, :] = kn_tablesi
                is_tablei = True
            assert is_tablei, (f'PBUSHT: pid={pid:d} is empty')
        self._save(property_id, k_tables, b_tables, ge_tables, kn_tables,
                   ifile=ifile)

    def _save(self, property_id, k_tables, b_tables, ge_tables, kn_tables,
              ifile=None, comment=None):
        ncards = len(property_id)
        ncards_existing = len(self.property_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if ncards_existing != 0:
            ifile = np.hstack([self.ifile, ifile])
            property_id = np.hstack([self.property_id, property_id])
            k_tables = np.vstack([self.k_tables, k_tables])
            b_tables = np.vstack([self.b_tables, b_tables])
            ge_tables = np.vstack([self.ge_tables, ge_tables])
            kn_tables = np.vstack([self.kn_tables, kn_tables])

        save_ifile_comment(self, ifile, comment)
        self.property_id = property_id
        self.k_tables = k_tables
        self.b_tables = b_tables
        self.ge_tables = ge_tables
        self.kn_tables = kn_tables
        self.n = len(ifile)

    def __apply_slice__(self, prop: PBUSHT, i: np.ndarray) -> None:
        self._slice_comment(prop, i)
        prop.ifile = self.ifile[i]
        prop.property_id = self.property_id[i]
        prop.k_tables = self.k_tables[i, :]
        prop.b_tables = self.b_tables[i, :]
        prop.ge_tables = self.ge_tables[i, :]
        prop.kn_tables = self.kn_tables[i, :]
        prop.n = len(i)

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        used_dict['tabled_id'].append(self.k_tables.ravel())
        used_dict['tabled_id'].append(self.b_tables.ravel())
        used_dict['tabled_id'].append(self.ge_tables.ravel())
        used_dict['tabled_id'].append(self.kn_tables.ravel())

    def geom_check(self, missing: dict[str, np.ndarray]):
        tabled_ids = get_tabled_ids(self.model)
        tables_ids = get_tables_ids(self.model)
        used_tabled = np.hstack([
            self.k_tables.ravel(),
            self.b_tables.ravel(),
            self.ge_tables.ravel(),
        ])
        geom_check(self,
                   missing,
                   tabled_id=(tabled_ids, used_tabled),
                   tables_id=(tables_ids, self.kn_tables.ravel()))

    @property
    def max_id(self) -> int:
        return max(self.property_id.max(),
                   self.k_tables.max(), self.b_tables.max(),
                   self.ge_tables.max(), self.kn_tables.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike, size: int=8,
                   is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)

        property_id = array_str(self.property_id, size=size)
        k_tables = array_default_int(self.k_tables, default=0, size=size).tolist()
        b_tables = array_default_int(self.b_tables, default=0, size=size).tolist()
        ge_tables = array_default_int(self.ge_tables, default=0, size=size).tolist()
        kn_tables = array_default_int(self.kn_tables, default=0, size=size).tolist()
        is_k = self.k_tables.max(axis=1) > 0
        is_b = self.b_tables.max(axis=1) > 0
        is_ge = self.ge_tables.max(axis=1) > 0
        is_kn = self.kn_tables.max(axis=1) > 0
        assert len(is_k) == len(property_id)
        for pid, ik, ib, ige, ikn, k_tablesi, b_tablesi, ge_tablesi, kn_tablesi in \
                zip(property_id,
                    is_k, is_b, is_ge, is_kn,
                    k_tables, b_tables, ge_tables, kn_tables):
            list_fields = ['PBUSHT', pid]
            if ik:
                list_fields += ['K'] + k_tablesi + [None]
            if ib:
                list_fields += ['B'] + b_tablesi + [None]
            if ige:
                list_fields += ['GE'] + ge_tablesi + [None]
            if ikn:
                list_fields += ['KN'] + kn_tablesi + [None]
            bdf_file.write(print_card(list_fields))
        return

def _set_fields_pbush(list_fields: list[Any], var: str, fields: list[Any]):
    """helper method for PBUSH"""
    fields2 = []
    write_fields = False
    for field in fields:
        if field is None or np.isnan(field):
            fields2.append(None)
        else:
            fields2.append(field)
            write_fields = True
    if not write_fields:
        return
    list_fields += [var] + fields2

    nspaces = 8 - (len(list_fields) - 1) % 8
    if nspaces == 8:
        list_fields += [None]
    elif nspaces < 8:
        list_fields += [None] * (nspaces + 1)


class CBUSH1D(Element):
    _skip_equal_check = ['allowed_properties']
    @Element.clear_check
    def clear(self) -> None:
        self.property_id = np.array([], dtype='int32')

    def add(self, eid: int, pid: int, nids: list[int], cid: int=-1,
            ifile: int=0, comment: str='') -> int:
        if cid is None:
            cid = -1
        self.cards.append((eid, pid, nids, cid, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        eid = integer(card, 1, 'eid')
        pid = integer_or_blank(card, 2, 'pid', default=eid)
        ga = integer(card, 3, 'ga')
        gb = integer_or_blank(card, 4, 'gb', default=-1)
        cid = integer_or_blank(card, 5, 'cid', default=-1)
        assert len(card) <= 6, f'len(CBUSH1D card) = {len(card):d}\ncard={card}'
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
        coord_id = np.full(ncards, -1, dtype='int32')
        for icard, card in enumerate(self.cards):
            (eid, pid, nodesi, cid, ifilei, comment) = card
            ifile[icard] = ifilei
            element_id[icard] = eid
            property_id[icard] = pid
            nodes[icard, :] = nodesi
            coord_id[icard] = cid
        self._save(element_id, property_id, nodes, coord_id)
        self.cards = []

    def _save(self, element_id, property_id, nodes, coord_id,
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
        self.n = len(element_id)

    def __apply_slice__(self, elem: CBUSH1D, i: np.ndarray) -> None:
        self._slice_comment(elem, i)
        elem.ifile = self.ifile[i]
        elem.element_id = self.element_id[i]
        elem.property_id = self.property_id[i]
        elem.nodes = self.nodes[i, :]
        elem.coord_id = self.coord_id[i]
        elem.n = len(i)

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['property_id'].append(self.property_id)
        coords = np.unique(self.coord_id)
        coords = coords[coords >= 0]
        used_dict['coord_id'].append(coords)

    def geom_check(self, missing: dict[str, np.ndarray]):
        nid = self.model.grid.node_id
        pids = hstack_msg([prop.property_id for prop in self.allowed_properties],
                          msg=f'no pbush1d properties for {self.type}')
        pids.sort()
        cids = self.model.coord.coord_id
        coord_id = self.coord_id[self.coord_id != -1]
        geom_check(self,
                   missing,
                   node=(nid, self.nodes),
                   property_id=(pids, self.property_id),
                   coord=(cids, coord_id))

    @property
    def max_id(self) -> int:
        return max(self.element_id.max(), self.property_id.max(), self.nodes.max(),
                   self.coord_id.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike, size: int=8,
                   is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)

        element_ids = array_str(self.element_id, size=size)
        property_ids = array_str(self.property_id, size=size)
        nodess = array_str(self.nodes, size=size)
        cids = array_default_int(self.coord_id, default=-1, size=size)
        for eid, pid, nodes, cid in zip(element_ids, property_ids, nodess, cids):
            n1, n2 = nodes
            list_fields = ['CBUSH1D', eid, pid, n1, n2, cid]
            bdf_file.write(print_card(list_fields))
        return

    @property
    def allowed_properties(self):
        return [prop for prop in [self.model.pbush1d]
                if prop.n > 0]

    #def mass(self) -> np.ndarray:
        #mass = get_mass_from_property(self.property_id, self.allowed_properties)
        #return mass

    def length(self) -> np.ndarray:
        length = line_length_nan(self.model, self.nodes, default_node=-1)
        return length

    def centroid(self) -> np.ndarray:
        centroid = line_centroid(self.model, self.nodes)
        return centroid


class PBUSH1D(Property):
    """
    +---------+--------+-------+--------+--------+-------+-------+-------+
    |   1     |    2   |   3   |    4   |    5   |   6   |   7   |   8   |
    +=========+========+=======+========+========+=======+=======+=======+
    | PBUSH1D |   PID  |   K   |    C   |    M   |       |   SA  |   SE  |
    +---------+--------+-------+--------+--------+-------+-------+-------+
    |         | SHOCKA | TYPE  |   CVT  |   CVC  | EXPVT | EXPVC |  IDTS |
    +---------+--------+-------+--------+--------+-------+-------+-------+
    |         | IDETS  | IDECS | IDETSD | IDECSD |       |       |       |
    +---------+--------+-------+--------+--------+-------+-------+-------+
    |         | SPRING |  TYPE |   IDT  |   IDC  | IDTDU | IDCDU |       |
    +---------+--------+-------+--------+--------+-------+-------+-------+
    |         | DAMPER |  TYPE |   IDT  |   IDC  | IDTDV | IDCDV |       |
    +---------+--------+-------+--------+--------+-------+-------+-------+
    |         | GENER  |  IDT  |   IDC  |  IDTDU | IDCDU | IDTDV | IDCDV |
    +---------+--------+-------+--------+--------+-------+-------+-------+
    """
    @Property.clear_check
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.property_id = np.array([], dtype='int32')
        self.k = np.array([], dtype=fdtype)
        self.c = np.array([], dtype=fdtype)
        self.sa = np.array([], dtype=fdtype)
        self.se = np.array([], dtype=fdtype)
        self._mass = np.array([], dtype=fdtype)

        self.spring_type = np.array([], dtype='|U8')
        self.spring_table = np.zeros((0, 4), dtype='int32')
        self.spring_equation = np.zeros((0, 4), dtype='int32')

        self.damper_type = np.array([], dtype='|U8')
        self.damper_table = np.zeros((0, 4), dtype='int32')
        self.damper_equation = np.zeros((0, 4), dtype='int32')

        self.shock_type = np.array([], dtype='|U8')
        self.shock_table = np.zeros((0, 5), dtype='int32')
        self.shock_equation = np.zeros((0, 4), dtype='int32')

        # TYPE = EQUAT
        self.gener_equation = np.zeros((0, 6), dtype='int32')

    def add(self, pid: int,
            k: float=0., c: float=0., m: float=0.,
            sa: float=0., se: float=0., optional_vars=None,
            ifile: int=0, comment: str='') -> int:
        """Creates a PBUSH1D card"""

        if optional_vars is None:
            optional_vars = {}
        self.cards.append((pid, k, c, m, sa, se, optional_vars, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        model = self.model
        fdouble_or_blank = double_or_blank if model.is_strict_card_parser else force_double_or_blank

        pid = integer(card, 1, 'pid')
        k = fdouble_or_blank(card, 2, 'k', default=0.0)
        c = fdouble_or_blank(card, 3, 'c', default=0.0)
        m = fdouble_or_blank(card, 4, 'm', default=0.0)

        sa = fdouble_or_blank(card, 6, 'sa', default=0.0)
        se = fdouble_or_blank(card, 7, 'se', default=0.0)

        nfields = card.nfields
        optional_vars = {}
        istart = 9
        while istart < nfields:
            pname = string(card, istart, 'pname')
            if pname == 'SHOCKA':
                istart, out = read_pbush1d_shock(model, card, istart)
                optional_vars['SHOCKA'] = out

            elif pname == 'SPRING':
                out = read_pbush1d_spring(card, istart)
                optional_vars['SPRING'] = out

            elif pname == 'DAMPER':
                out = read_pbush1d_damper(model, card, istart)
                optional_vars['DAMPER'] = out

            elif pname == 'GENER':
                out = read_pbush1d_gener(card, istart)
                optional_vars['GENER'] = out
            else:
                break
            istart += 8

        #return PBUSH1D(pid, k=k, c=c, m=m, sa=sa, se=se,
                       #optional_vars=optional_vars, comment=comment)
        self.cards.append((pid, k, c, m, sa, se, optional_vars, ifile, comment))
        self.n += 1
        return self.n - 1

    @Property.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        property_id = np.zeros(ncards, dtype=idtype)

        k = np.zeros(ncards, dtype=fdtype)
        c = np.zeros(ncards, dtype=fdtype)
        sa = np.zeros(ncards, dtype=fdtype)
        se = np.zeros(ncards, dtype=fdtype)
        mass = np.zeros(ncards, dtype=fdtype)

        spring_type = np.zeros(ncards, dtype='|U8')
        spring_table = np.zeros((ncards, 4), dtype='int32')
        spring_equation = np.zeros((ncards, 4), dtype='int32')

        damper_type = np.zeros(ncards, dtype='|U8')
        damper_table = np.zeros((ncards, 4), dtype='int32')
        damper_equation = np.zeros((ncards, 4), dtype='int32')

        shock_type = np.zeros(ncards, dtype='|U8')
        shock_table = np.zeros((ncards, 5), dtype='int32')
        shock_equation = np.zeros((ncards, 4), dtype='int32')

        # TYPE = EQUAT
        gener_equation = np.zeros((ncards, 6), dtype='int32')
        #self.gener_idt = gener_idt
        #self.gener_idc = gener_idc
        #self.gener_idtdu = gener_idtdu
        #self.gener_idcdu = gener_idcdu
        #self.gener_idtdv = gener_idtdv
        #self.gener_idcdv = gener_idcdv

        for icard, card in enumerate(self.cards):
            (pid, ki, ci, massi, sai, sei, optional_vars, ifilei, commenti) = card
            ifile[icard] = ifilei
            property_id[icard] = pid
            k[icard] = ki
            c[icard] = ci
            mass[icard] = massi
            sa[icard] = sai
            se[icard] = sei

            self.model.log.info(f'PBUSH pid={pid}')
            for key, values in optional_vars.items():
                self.model.log.info(f'  {key} values={values}')
                if key == 'SPRING':
                    spring_typei, *spring_data = values
                    spring_type[icard] = spring_typei
                    if spring_typei == 'TABLE':
                        spring_table[icard, :] = spring_data
                    elif spring_typei == 'EQUAT':
                        spring_equation[icard, :] = spring_data
                    else:
                        raise RuntimeError(values)

                elif key == 'DAMPER':
                    damper_typei, *damper_data = values
                    damper_type[icard] = damper_typei
                    if damper_typei == 'TABLE':
                        damper_table[icard, :] = damper_data
                    elif damper_typei == 'EQUAT':
                        damper_equation[icard, :] = damper_data
                    else:
                        raise RuntimeError(values)
                elif key == 'SHOCKA':
                    #shock_cvt = double(card, istart + 2, 'shockCVT')
                    #shock_cvc = double_or_blank(card, istart + 3, 'shockCVC', default=shock_cvt)
                    #shock_exp_vt = double_or_blank(card, istart + 4, 'shockExpVT', default=1.0)
                    #shock_exp_vc = double_or_blank(card, istart + 5,

                    shock_typei, shock_cvt, scock_cvc, shock_exp_vt, shock_exp_vc, *shock_data = values
                    shock_type[icard] = shock_typei
                    if shock_typei == 'TABLE':
                        self.model.log.debug(f'shock_data={shock_data}')
                        shock_table[icard, :] = shock_data
                    elif shock_typei == 'EQUAT':
                        shock_equation[icard, :] = shock_data
                    else:
                        raise RuntimeError(values)
                elif key == 'GENER':
                    #  F(u, v) = Ft(u, v)
                    #IDT IDC IDTDU IDCDU IDTDV IDCDV
                    gener_idt, gener_idc, gener_idtdu, gener_idcdu, gener_idtdv, gener_idcdv = values
                    print('values =', values)

                    #gener_idt   = integer(card, istart + 2, 'generIDT')
                    #gener_idc   = integer_or_blank(card, istart + 3, 'generIDC', gener_idt)
                    #gener_idtdu = integer(card, istart + 4, 'generIDTDU')
                    #gener_idcdu = integer_or_blank(card, istart + 5, 'generIDCDU', gener_idtdu)
                    #gener_idtdv = integer(card, istart + 6, 'generIDTDV')
                    #gener_idcdv = integer_or_blank(card, istart + 7, 'generIDCDV', gener_idtdv)
                    #shock_cvt = double(card, istart + 2, 'shockCVT')
                    #shock_cvc = double_or_blank(card, istart + 3, 'shockCVC', default=shock_cvt)
                    #shock_exp_vt = double_or_blank(card, istart + 4, 'shockExpVT', default=1.0)
                    #shock_exp_vc = double_or_blank(card, istart + 5,

                    self.model.log.debug(f'gener_data={values}')
                    gener_equation[icard, :] = values
                    #self.gener_idt[icard, :] = gener_idt
                    #self.gener_idc[icard, :] = gener_idc
                    #self.gener_idtdu[icard, :] = gener_idtdu
                    #self.gener_idcdu[icard, :] = gener_idcdu
                    #self.gener_idtdv[icard, :] = gener_idtdv
                    #self.gener_idcdv[icard, :] = gener_idcdv
                else:
                    raise NotImplementedError(key)
            #assert len(optional_vars) == 0, optional_vars
        self._save(property_id, k, c, sa, se, mass,
                   spring_type, spring_table, spring_equation,
                   damper_type, damper_table, damper_equation,
                   shock_type, shock_table, shock_equation,
                   gener_equation,
                   #gener_idt, gener_idc,
                   #gener_idtdu, gener_idcdu, gener_idtdv, gener_idcdv,
                   ifile=ifile)
        self.sort()
        assert len(self.property_id) > 0, self.property_id
        self.cards = []

    def _save(self, property_id, k, c, sa, se, mass,
              spring_type, spring_table, spring_equation,
              damper_type, damper_table, damper_equation,
              shock_type, shock_table, shock_equation,
              gener_equation,
              ifile=None, comment=None):
        ncards = len(property_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.property_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            property_id = np.hstack([self.property_id, property_id])
            k = np.hstack([self.k, k])
            c = np.hstack([self.c, c])
            sa = np.hstack([self.sa, sa])
            se = np.hstack([self.se, se])
            mass = np.hstack([self._mass, mass])
            spring_type = np.hstack([self.spring_type, spring_type])
            spring_table = np.vstack([self.spring_table, spring_table])
            spring_equation = np.vstack([self.spring_equation, spring_equation])
            damper_type = np.hstack([self.damper_type, damper_type])
            damper_table = np.vstack([self.damper_table, damper_table])
            damper_equation = np.vstack([self.damper_equation, damper_equation])
            shock_type = np.hstack([self.shock_type, shock_type])
            shock_table = np.vstack([self.shock_table, shock_table])
            shock_equation = np.vstack([self.shock_equation, shock_equation])
            gener_equation = np.vstack([self.gener_equation, gener_equation])
        save_ifile_comment(self, ifile, comment)
        self.property_id = property_id
        self.k = k
        self.c = c
        self.sa = sa
        self.se = se
        self._mass = mass

        self.spring_type = spring_type
        self.spring_table = spring_table
        self.spring_equation = spring_equation

        self.damper_type = damper_type
        self.damper_table = damper_table
        self.damper_equation = damper_equation

        self.shock_type = shock_type
        self.shock_table = shock_table
        self.shock_equation = shock_equation

        self.gener_equation = gener_equation
        #self.gener_idt = gener_idt
        #self.gener_idc = gener_idc
        #self.gener_idtdu = gener_idtdu
        #self.gener_idcdu = gener_idcdu
        #self.gener_idtdv = gener_idtdv
        #self.gener_idcdv = gener_idcdv
        #assert isinstance(self.shock_table, np.ndarray), type(self.shock_table)
        self.n = len(ifile)

    def __apply_slice__(self, prop: PBUSH1D, i: np.ndarray) -> None:
        self._slice_comment(prop, i)
        prop.ifile = self.ifile[i]
        prop.property_id = self.property_id[i]
        prop.k = self.k[i]
        prop.c = self.c[i]
        prop.sa = self.sa[i]
        prop.se = self.se[i]
        prop._mass = self._mass[i]

        prop.spring_type = self.spring_type[i]
        prop.spring_table = self.spring_table[i, :]
        prop.spring_equation = self.spring_equation[i, :]

        prop.damper_type = self.damper_type[i]
        prop.damper_table = self.damper_table[i, :]
        prop.damper_equation = self.damper_equation[i, :]

        prop.shock_type = self.shock_type[i]
        prop.shock_table = self.shock_table[i, :]
        prop.shock_equation = self.shock_equation[i, :]

        prop.gener_equation = self.gener_equation[i, :]
        prop.n = len(i)

    def geom_check(self, missing: dict[str, np.ndarray]):
        tids = get_tabled_ids(self.model)
        used_tids = np.hstack([
            self.spring_table.ravel(),
            self.damper_table.ravel(),
            self.shock_table.ravel(),
        ])
        geom_check(self,
                   missing,
                   tabled_id=(tids, used_tids))

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        pass

    @property
    def max_id(self) -> int:
        return max(self.property_id.max(),
                   self.spring_table.max(), self.spring_equation.max(),
                   self.damper_table.max(), self.damper_equation.max(),
                   self.shock_table.max(), self.shock_equation.max(),)

    @parse_check
    def write_file(self, bdf_file: TextIOLike, size: int=8,
                   is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)

        property_id = array_str(self.property_id, size=size)
        sas = array_float_nan(self.sa, size=size, is_double=False)
        ses = array_float_nan(self.se, size=size, is_double=False)
        for pid, k, c, mass, sa, se in zip(property_id, self.k, self.c,
                                           self._mass, sas, ses):
            list_fields = ['PBUSH1D', pid, k, c, mass, None,
                           sa, se, None]
            self_vars = {}
            for var in self_vars:
                if var == 'SHOCKA':
                    list_fields += self._shock_fields()
                elif var == 'SPRING':
                    list_fields += self._spring_fields()
                elif var == 'DAMPER':
                    list_fields += self._damper_fields()
                elif var == 'GENER':
                    list_fields += self._gener_fields()
                else:
                    msg = f'var={var!r} not supported PBUSH1D field...'
                    raise RuntimeError(msg)
                nspaces = 8 - (len(list_fields) - 1) % 8

                if nspaces < 8:
                    list_fields += [None] * nspaces

            bdf_file.write(print_card(list_fields))
        return

    # @property
    # def all_materials(self) -> list[Any]:
    #     return [self.model.mat1]

    # @property
    # def allowed_materials(self) -> list[Any]:
    #     all_materials = self.all_materials
    #     materials = [mat for mat in all_materials if mat.n > 0]
    #     assert len(materials) > 0, f'{self.type}: all_allowed_materials={all_materials}\nall_materials={self.model.material_cards}'
    #     return materials

    def mass(self) -> np.ndarray:
        return self._mass

def read_pbush1d_spring(card: BDFCard, istart: int) -> tuple[str, int, int, int, int]:
    """
    F(u) = Ft(u)
    """
    spring_type = string_or_blank(card, istart + 1, 'springType', default='TABLE')
    spring_idt = integer(card, istart + 2, 'springIDT')

    if spring_type == 'TABLE':
        spring_idc = integer_or_blank(card, istart + 3, 'springIDC', default=spring_idt)
        spring_idtdu = integer_or_blank(card, istart + 4, 'springIDTDU', default=0)
        spring_idcdu = integer_or_blank(card, istart + 5, 'springIDCDU', default=spring_idtdu)
    elif spring_type == 'EQUAT':
        spring_idc = integer_or_blank(card, istart + 3, 'springIDC', default=spring_idt)
        spring_idtdu = integer(card, istart + 4, 'springIDTDU')
        spring_idcdu = integer_or_blank(card, istart + 5, 'springIDCDU', default=spring_idtdu)
    else:
        msg = 'Invalid spring_type=%r on card\n%s' % (spring_type, card)
        raise RuntimeError(msg)

    return spring_type, spring_idt, spring_idc, spring_idtdu, spring_idcdu

def read_pbush1d_damper(model: BDF, card: BDFCard, istart: int) -> tuple[str, int, int, int, int]:
    """
    F(v) = Ft(u)
    """
    damper_type = string_or_blank(card, istart + 1, 'damperType', default='TABLE')
    damper_idt = integer(card, istart + 2, 'damperIDT')
    if damper_type == 'TABLE':
        damper_idc = integer_or_blank(card, istart + 3, 'damperIDC', default=damper_idt)
        damper_idtdv = integer_or_blank(card, istart + 4, 'damperIDTDV', default=0)
        damper_idcdv = integer_or_blank(card, istart + 5, 'damperIDCDV', default=damper_idtdv)
    elif damper_type == 'EQUAT':
        damper_idc = integer_or_blank(card, istart + 3, 'damperIDC', default=damper_idt)
        damper_idtdv = integer(card, istart + 4, 'damperIDTDV')
        damper_idcdv = integer_or_blank(card, istart + 5, 'damperIDCDV', default=damper_idtdv)
    else:
        msg = 'Invalid damper_type=%r on card\n%s' % (damper_type, card)
        raise RuntimeError(msg)

    return damper_type, damper_idt, damper_idc, damper_idtdv, damper_idcdv


def read_pbush1d_shock(model: BDF, card: BDFCard, istart: int) -> tuple[int,
                                                     tuple[str, float, float, float, float]]:
    """
    F(u, v) = Cv * S(u) * sign(v) * |v|^ev
    """
    fdouble = double if model.is_strict_card_parser else force_double
    fdouble_or_blank = double_or_blank if model.is_strict_card_parser else force_double_or_blank

    #CVT   Viscous damping coefficient CV for tension v > 0,
    #      force per unit velocity. (Real).
    #CVC   Viscous damping coefficient CV for compression v > 0, force
    #      per unit velocity. (Real); default = CVT
    #EXPVT Exponent of velocity EXPV for tension v > 0. (Real); default = 1.
    #EXPVC Exponent of velocity EXPV for compression v < 0. (Real). EXPVT

    # TYPE=TABLE
    # IDTS   TABLEDi id for tension and compression. Defines the
    #        scale factor S, versus displacement u.
    #
    # Type=EQUAT
    # IDETS DEQATN id for tension. Defines the scale
    #       factor S, versus displacement u, for tension u > 0.
    # IDECS DEQATN id for compression. Defines the scale
    #       factor S, versus displacement u, for compression u < 0; default = IDETS
    # IDETSD DEQATN id for tension. Defines the
    #        derivative of the scale factor S, with respect
    shock_type = string_or_blank(card, istart + 1, 'shockType')
    shock_cvt = fdouble(card, istart + 2, 'shockCVT')
    shock_cvc = fdouble_or_blank(card, istart + 3, 'shockCVC', default=shock_cvt)
    shock_exp_vt = fdouble_or_blank(card, istart + 4, 'shockExpVT', default=1.0)
    shock_exp_vc = fdouble_or_blank(card, istart + 5,
                                    'shockExpVC', default=shock_exp_vt)

    if shock_type == 'TABLE':
        #shock_idts = None
        shock_idets = 0
        shock_idecs = 0
        shock_idetsd = 0
        shock_idecsd = 0
        shock_idts = integer(card, istart + 6, 'shockIDTS')
        #shock_idets = blank(card, istart + 9, 'shockIDETS')
        #shock_idecs = blank(card, istart + 10, 'shockIDECS')
        #shock_idetsd = blank(card, istart + 11, 'shockIDETSD')
        #shock_idecsd = blank(card, istart + 12, 'shockIDECSD')
    elif shock_type == 'EQUAT':
        shock_idts = blank(card, istart + 6, 'shockIDTS')
        shock_idets = integer(card, istart + 9, 'shockIDETS')
        shock_idecs = integer_or_blank(card, istart + 10,
                                       'shockIDECS', default=shock_idets)
        shock_idetsd = integer(card, istart + 11, 'shockIDETSD')
        shock_idecsd = integer_or_blank(card, istart + 12,
                                        'shockIDECSD', default=shock_idetsd)
        #def DEquation(self):
            #if isinstance(self.dequation, int):
                #return self.dequation
            #return self.dequation.equation_id
    else:
        msg = 'Invalid shockType=%r on card\n%s' % (shock_type, card)
        raise RuntimeError(msg)

    out = (
        shock_type, shock_cvt, shock_cvc, shock_exp_vt, shock_exp_vc,
        shock_idts, shock_idets, shock_idecs, shock_idetsd, shock_idecsd
    )
    istart += 8
    return istart, out

def read_pbush1d_gener(card: BDFCard, istart: int) -> tuple[int,
                                                            tuple[int, int, int, int, int, int]]:
    """
    F(u, v) = Ft(u, v)
    """
    gener_idt = integer(card, istart + 2, 'generIDT')
    gener_idc = integer_or_blank(card, istart + 3,
                                 'generIDC', gener_idt)
    gener_idtdu = integer(card, istart + 4, 'generIDTDU')
    gener_idcdu = integer_or_blank(card, istart + 5,
                                   'generIDCDU', gener_idtdu)
    gener_idtdv = integer(card, istart + 6, 'generIDTDV')
    gener_idcdv = integer_or_blank(card, istart + 7,
                                   'generIDCDV', gener_idtdv)
    out = (
        gener_idt, gener_idc,
        gener_idtdu, gener_idcdu,
        gener_idtdv, gener_idcdv,
    )
    return out


class CBUSH2D(Element):
    """
    2-D Linear-Nonlinear Connection
    Defines the connectivity of a two-dimensional Linear-Nonlinear element.

    +---------+-----+-----+----+----+-----+-------+-------+
    |    1    |  2  |  3  |  4 |  5 |  6  |   7   |   8   |
    +=========+=====+=====+====+====+=====+=======+=======+
    | CBUSH2D | EID | PID | GA | GB | CID | PLANE | SPTID |
    +---------+-----+-----+----+----+-----+-------+-------+
    """
    _skip_equal_check = ['allowed_properties', 'all_properties']

    @Element.clear_check
    def clear(self) -> None:
        self.element_id = np.array([], dtype='int32')
        self.property_id = np.array([], dtype='int32')
        self.nodes = np.zeros((0, 2), dtype='int32')
        self.coord_id = np.array([], dtype='int32')
        self.plane = np.array([], dtype='|U2')
        self.sptid = np.array([], dtype='int32')

    def add(self, eid: int, pid: int, nids: list[int],
            cid: int=0, plane: str='XY', sptid: int | None=None,
            ifile: int=0, comment: str='') -> int:
        """Creates a CBUSH2D card"""
        if plane not in ('XY', 'YZ', 'ZX'):
            raise RuntimeError(f"CBUSH2D eid={eid}: plane={plane!r}; expected ['XY', 'YZ', 'ZX']")
        sptidi = 0 if sptid is None else int(sptid)
        pidi = eid if pid is None else int(pid)
        cidi = 0 if cid is None else int(cid)
        self.cards.append((eid, pidi, nids, cidi, plane, sptidi, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """Adds a CBUSH2D card from ``BDF.add_card(...)``"""
        eid = integer(card, 1, 'eid')
        pid = integer_or_blank(card, 2, 'pid', default=eid)
        ga = integer(card, 3, 'ga')
        gb = integer(card, 4, 'gb')
        cid = integer_or_blank(card, 5, 'cid', default=0)
        plane = string_or_blank(card, 6, 'plane', default='XY')
        sptid = integer_or_blank(card, 7, 'sptid', default=0)
        assert len(card) <= 8, f'len(CBUSH2D card) = {len(card):d}\ncard={card}'
        if plane not in ('XY', 'YZ', 'ZX'):
            raise RuntimeError(f"CBUSH2D eid={eid}: plane={plane!r}; expected ['XY', 'YZ', 'ZX']")
        self.cards.append((eid, pid, [ga, gb], cid, plane, sptid, ifile, comment))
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
        plane = np.zeros(ncards, dtype='|U2')
        sptid = np.zeros(ncards, dtype=idtype)
        comment = {}

        for icard, card in enumerate(self.cards):
            (eid, pid, nids, cid, planei, sptidi, ifilei, commenti) = card
            ifile[icard] = ifilei
            element_id[icard] = eid
            property_id[icard] = pid
            nodes[icard, :] = nids
            coord_id[icard] = cid
            plane[icard] = planei
            sptid[icard] = sptidi
            if commenti:
                comment[eid] = commenti

        self._save(element_id, property_id, nodes, coord_id, plane, sptid,
                   ifile=ifile, comment=comment)
        self.sort()
        self.cards = []

    def _save(self, element_id: np.ndarray, property_id: np.ndarray,
              nodes: np.ndarray, coord_id: np.ndarray,
              plane: np.ndarray, sptid: np.ndarray,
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
            plane = np.hstack([self.plane, plane])
            sptid = np.hstack([self.sptid, sptid])
        save_ifile_comment(self, ifile, comment)
        self.element_id = element_id
        self.property_id = property_id
        self.nodes = nodes
        self.coord_id = coord_id
        self.plane = plane
        self.sptid = sptid
        self.n = len(ifile)

    def __apply_slice__(self, elem: CBUSH2D, i: np.ndarray) -> None:
        self._slice_comment(elem, i)
        elem.n = len(i)
        elem.ifile = self.ifile[i]
        elem.element_id = self.element_id[i]
        elem.property_id = self.property_id[i]
        elem.nodes = self.nodes[i, :]
        elem.coord_id = self.coord_id[i]
        elem.plane = self.plane[i]
        elem.sptid = self.sptid[i]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['property_id'].append(self.property_id)
        used_dict['node_id'].append(self.nodes.ravel())
        used_dict['coord_id'].append(self.coord_id)

    @property
    def all_properties(self) -> list[Any]:
        return [self.model.pbush2d]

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
                          msg=f'no bush2d properties for {self.type}')
        pids.sort()
        geom_check(self, missing,
                   node=(nid, self.nodes),
                   coord=(cid, self.coord_id),
                   property_id=(pids, self.property_id))

    @property
    def max_id(self) -> int:
        return max(
            self.element_id.max(),
            self.property_id.max(),
            self.nodes.max(),
            self.coord_id.max(),
            self.sptid.max(),
        )

    @parse_check
    def write_file(self, bdf_file: TextIOLike, size: int=8,
                   is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        eids = array_str(self.element_id, size=size)
        pids = array_str(self.property_id, size=size)
        nodes = array_str(self.nodes, size=size)
        cids = array_default_int(self.coord_id, default=0, size=size)
        sptids = array_default_int(self.sptid, default=0, size=size)
        for eid, pid, (ga, gb), cid, plane, sptid in zip(
                eids, pids, nodes, cids, self.plane, sptids):
            list_fields = ['CBUSH2D', eid, pid, ga, gb, cid, str(plane), sptid]
            bdf_file.write(print_card(list_fields))
        return


class PBUSH2D(Property):
    """
    2-D Linear-Nonlinear Connection Property (MSC)
    CROSS / blank options supported.

    +---------+---------+-------+--------+-------+--------+---------+---------+
    |   1     |    2    |   3   |    4   |   5   |    6   |    7    |    8    |
    +=========+=========+=======+========+=======+========+=========+=========+
    | PBUSH2D |   PID   |  K11  |   K22  |  B11  |   B22  |   M11   |   M22   |
    +---------+---------+-------+--------+-------+--------+---------+---------+
    |         |  CROSS  |  K12  |   K21  |  B12  |   B21  |   M12   |   M21   |
    +---------+---------+-------+--------+-------+--------+---------+---------+
    """
    @Property.clear_check
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.property_id = np.array([], dtype='int32')
        self.k11 = np.array([], dtype=fdtype)
        self.k22 = np.array([], dtype=fdtype)
        self.b11 = np.array([], dtype=fdtype)
        self.b22 = np.array([], dtype=fdtype)
        self.m11 = np.array([], dtype=fdtype)
        self.m22 = np.array([], dtype=fdtype)
        self.cross_flag = np.array([], dtype='|U5')
        self.k12 = np.array([], dtype=fdtype)
        self.k21 = np.array([], dtype=fdtype)
        self.b12 = np.array([], dtype=fdtype)
        self.b21 = np.array([], dtype=fdtype)
        self.m12 = np.array([], dtype=fdtype)
        self.m21 = np.array([], dtype=fdtype)

    def add(self, pid: int,
            k11: float, k22: float,
            b11: float=0.0, b22: float=0.0,
            m11: float=0.0, m22: float=0.0,
            cross_flag: str='',
            k12: float | None=None, k21: float | None=None,
            b12: float | None=None, b21: float | None=None,
            m12: float | None=None, m21: float | None=None,
            ifile: int=0, comment: str='') -> int:
        """Creates a PBUSH2D card"""
        if cross_flag == 'CROSS':
            k12 = 0.0 if k12 is None else k12
            k21 = 0.0 if k21 is None else k21
            b12 = 0.0 if b12 is None else b12
            b21 = 0.0 if b21 is None else b21
            m12 = 0.0 if m12 is None else m12
            m21 = 0.0 if m21 is None else m21
        else:
            assert cross_flag == '', f'PBUSH2D pid={pid}: cross_flag={cross_flag!r}'
            k12 = np.nan
            k21 = np.nan
            b12 = np.nan
            b21 = np.nan
            m12 = np.nan
            m21 = np.nan
        self.cards.append((pid, k11, k22, b11, b22, m11, m22,
                           cross_flag, k12, k21, b12, b21, m12, m21,
                           ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """Adds a PBUSH2D card from ``BDF.add_card(...)``"""
        pid = integer(card, 1, 'pid')
        k11 = double(card, 2, 'k11')
        k22 = double(card, 3, 'k22')
        b11 = double_or_blank(card, 4, 'b11', default=0.0)
        b22 = double_or_blank(card, 5, 'b22', default=0.0)
        m11 = double_or_blank(card, 6, 'm11', default=0.0)
        m22 = double_or_blank(card, 7, 'm22', default=0.0)
        cross_flag = string_or_blank(card, 9, 'cross_flag', default='')
        if cross_flag == 'CROSS':
            k12 = double(card, 10, 'k12')
            k21 = double(card, 11, 'k21')
            b12 = double_or_blank(card, 12, 'b12', default=0.0)
            b21 = double_or_blank(card, 13, 'b21', default=0.0)
            m12 = double_or_blank(card, 14, 'm12', default=0.0)
            m21 = double_or_blank(card, 15, 'm21', default=0.0)
        else:
            assert cross_flag == '', f'PBUSH2D pid={pid}: cross_flag={cross_flag!r}\ncard={card}'
            k12 = np.nan
            k21 = np.nan
            b12 = np.nan
            b21 = np.nan
            m12 = np.nan
            m21 = np.nan
        self.cards.append((pid, k11, k22, b11, b22, m11, m22,
                           cross_flag, k12, k21, b12, b21, m12, m21,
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
        k11 = np.zeros(ncards, dtype=fdtype)
        k22 = np.zeros(ncards, dtype=fdtype)
        b11 = np.zeros(ncards, dtype=fdtype)
        b22 = np.zeros(ncards, dtype=fdtype)
        m11 = np.zeros(ncards, dtype=fdtype)
        m22 = np.zeros(ncards, dtype=fdtype)
        cross_flag = np.zeros(ncards, dtype='|U5')
        k12 = np.full(ncards, np.nan, dtype=fdtype)
        k21 = np.full(ncards, np.nan, dtype=fdtype)
        b12 = np.full(ncards, np.nan, dtype=fdtype)
        b21 = np.full(ncards, np.nan, dtype=fdtype)
        m12 = np.full(ncards, np.nan, dtype=fdtype)
        m21 = np.full(ncards, np.nan, dtype=fdtype)
        comment = {}

        for icard, card in enumerate(self.cards):
            (pid, k11i, k22i, b11i, b22i, m11i, m22i,
             cflagi, k12i, k21i, b12i, b21i, m12i, m21i,
             ifilei, commenti) = card
            ifile[icard] = ifilei
            property_id[icard] = pid
            k11[icard] = k11i
            k22[icard] = k22i
            b11[icard] = b11i
            b22[icard] = b22i
            m11[icard] = m11i
            m22[icard] = m22i
            cross_flag[icard] = cflagi
            k12[icard] = k12i
            k21[icard] = k21i
            b12[icard] = b12i
            b21[icard] = b21i
            m12[icard] = m12i
            m21[icard] = m21i
            if commenti:
                comment[pid] = commenti

        self._save(property_id, k11, k22, b11, b22, m11, m22,
                   cross_flag, k12, k21, b12, b21, m12, m21,
                   ifile=ifile, comment=comment)
        self.sort()
        self.cards = []

    def _save(self, property_id: np.ndarray,
              k11: np.ndarray, k22: np.ndarray,
              b11: np.ndarray, b22: np.ndarray,
              m11: np.ndarray, m22: np.ndarray,
              cross_flag: np.ndarray,
              k12: np.ndarray, k21: np.ndarray,
              b12: np.ndarray, b21: np.ndarray,
              m12: np.ndarray, m21: np.ndarray,
              ifile=None, comment=None) -> None:
        ncards = len(property_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.property_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            property_id = np.hstack([self.property_id, property_id])
            k11 = np.hstack([self.k11, k11])
            k22 = np.hstack([self.k22, k22])
            b11 = np.hstack([self.b11, b11])
            b22 = np.hstack([self.b22, b22])
            m11 = np.hstack([self.m11, m11])
            m22 = np.hstack([self.m22, m22])
            cross_flag = np.hstack([self.cross_flag, cross_flag])
            k12 = np.hstack([self.k12, k12])
            k21 = np.hstack([self.k21, k21])
            b12 = np.hstack([self.b12, b12])
            b21 = np.hstack([self.b21, b21])
            m12 = np.hstack([self.m12, m12])
            m21 = np.hstack([self.m21, m21])
        save_ifile_comment(self, ifile, comment)
        self.property_id = property_id
        self.k11 = k11
        self.k22 = k22
        self.b11 = b11
        self.b22 = b22
        self.m11 = m11
        self.m22 = m22
        self.cross_flag = cross_flag
        self.k12 = k12
        self.k21 = k21
        self.b12 = b12
        self.b21 = b21
        self.m12 = m12
        self.m21 = m21
        self.n = len(ifile)

    def __apply_slice__(self, prop: PBUSH2D, i: np.ndarray) -> None:
        self._slice_comment(prop, i)
        prop.n = len(i)
        prop.ifile = self.ifile[i]
        prop.property_id = self.property_id[i]
        prop.k11 = self.k11[i]
        prop.k22 = self.k22[i]
        prop.b11 = self.b11[i]
        prop.b22 = self.b22[i]
        prop.m11 = self.m11[i]
        prop.m22 = self.m22[i]
        prop.cross_flag = self.cross_flag[i]
        prop.k12 = self.k12[i]
        prop.k21 = self.k21[i]
        prop.b12 = self.b12[i]
        prop.b21 = self.b21[i]
        prop.m12 = self.m12[i]
        prop.m21 = self.m21[i]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        pass

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        pass

    @property
    def max_id(self) -> int:
        return self.property_id.max()

    @parse_check
    def write_file(self, bdf_file: TextIOLike, size: int=8,
                   is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        pids = array_str(self.property_id, size=size)
        for (pid, k11, k22, b11, b22, m11, m22,
             cflag, k12, k21, b12, b21, m12, m21) in zip(
                 pids, self.k11, self.k22, self.b11, self.b22, self.m11, self.m22,
                 self.cross_flag, self.k12, self.k21, self.b12, self.b21, self.m12, self.m21):
            list_fields = ['PBUSH2D', pid, k11, k22, b11, b22, m11, m22]
            if cflag == 'CROSS':
                list_fields.extend([None, 'CROSS', k12, k21, b12, b21, m12, m21])
            bdf_file.write(print_card(list_fields))
        return
