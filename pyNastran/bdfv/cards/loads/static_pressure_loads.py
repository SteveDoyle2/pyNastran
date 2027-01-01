from __future__ import annotations
from typing import Any, TYPE_CHECKING
import numpy as np

from pyNastran.bdf.cards.base_card import expand_thru
from pyNastran.bdf.field_writer_8 import (
    set_blank_if_default, print_card_8) # , print_float_8 # , print_field_8
from pyNastran.bdf.field_writer_16 import print_card_16 # , print_scientific_16, print_field_16
#from pyNastran.bdf.field_writer_double import print_scientific_double
from pyNastran.bdf.bdf_interface.assign_type import (
    integer, integers, double, string,
    integer_or_blank, double_or_blank, doubles_or_blank, string_or_blank,
    integer_string_or_blank)
from pyNastran.bdf.bdf_interface.assign_type_force import force_double_or_blank
from pyNastran.utils.numpy_utils import integer_types

from pyNastran.bdfv.cards.elements.solid import (
    CTETRA, CTETRA_FACE_MAPPER,
    CPENTA, CPENTA_FACE_MAPPER,
    CHEXA, CHEXA_FACE_MAPPER,
    CPYRAM
)
from pyNastran.bdfv.bdf_interface.geom_check import geom_check
from pyNastran.bdfv.cards.elements.bar import get_offset_end_points
from pyNastran.bdfv.cards.base_card import (
    hslice_by_idim, make_idim, searchsorted_filter,
    parse_check,)
from pyNastran.bdfv.cards.write_utils import (
    array_float, array_str, array_default_int, array_default_float,
    get_print_card_size, array_int_8_ascii, array_int_16_ascii,
    array_float_8_ascii, array_float_16_ascii)
from pyNastran.bdfv.utils import hstack_msg
from .static_loads import Load

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.bdf_interface.bdf_card import BDFCard
    from pyNastran.bdfv.types import TextIOLike
    #from pyNastran.bdfv.bdf import BDF
    from .dynamic_loads import LOADSET


class PLOAD(Load):
    """
    Static Pressure Load

    Defines a uniform static pressure load on a triangular or quadrilateral surface
    comprised of surface elements and/or the faces of solid elements.

    +-------+-----+------+----+----+----+----+
    |   1   |  2  |  3   | 4  | 5  | 6  | 7  |
    +=======+=====+======+====+====+====+====+
    | PLOAD | SID |  P   | G1 | G2 | G3 | G4 |
    +-------+-----+------+----+----+----+----+
    | PLOAD |  1  | -4.0 | 16 | 32 | 11 |    |
    +-------+-----+------+----+----+----+----+

    """
    _id_name = 'load_id'

    def add(self, sid: int, pressure: float, nodes: list[int],
            comment: str='') -> int:
        """
        Creates a PLOAD card, which defines a uniform pressure load on a
        shell/solid face or arbitrarily defined quad/tri face

        Parameters
        ----------
        sid : int
            load id
        pressure : float
            the pressure to apply
        nodes : list[int]
            The nodes that are used to define the normal are defined
            using the same method as the CTRIA3/CQUAD4 normal.
            n = 3 or 4
        comment : str; default=''
            a comment for the card

        """
        self.cards.append((sid, pressure, nodes, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        sid = integer(card, 1, 'sid')
        pressure = double(card, 2, 'pressure')
        nodes = [integer(card, 3, 'n1'),
                 integer(card, 4, 'n2'),
                 integer(card, 5, 'n3'),
                 integer_or_blank(card, 6, 'n4', default=0)]
        assert len(card) <= 7, f'len(PLOAD card) = {len(card):d}\ncard={card}'
        self.cards.append((sid, pressure, nodes, comment))
        self.n += 1
        return self.n - 1

    @Load.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        load_id = np.zeros(ncards, dtype='int32')
        pressure = np.zeros(ncards, dtype=self.model.fdtype)
        node_id = np.zeros((ncards, 4), dtype=idtype)

        for icard, card in enumerate(self.cards):
            (sid, pressurei, nodesi, comment) = card
            load_id[icard] = sid
            pressure[icard] = pressurei
            if len(nodesi) == 3:
                node_id[icard, :-1] = nodesi
            else:
                node_id[icard, :] = nodesi
        self._save(load_id, pressure, node_id)
        self.cards = []

    def _save(self, load_id, pressure, node_id):
        if len(self.load_id) != 0:
            load_id = np.hstack([self.load_id, load_id])
            pressure = np.hstack([self.pressure, pressure])
            node_id = np.vstack([self.node_id, node_id])
        nloads = len(load_id)
        self.load_id = load_id
        self.pressure = pressure
        self.node_id = node_id
        self.n = nloads

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        nodes = self.node_id.ravel()
        nodes2 = nodes[nodes > 0]
        used_dict['node_id'].append(nodes2)

    def equivalence_nodes(self, nid_old_to_new: dict[int, int]) -> None:
        """helper for bdf_equivalence_nodes"""
        nodes = self.node_id.ravel()
        for i, nid1 in enumerate(nodes):
            nid2 = nid_old_to_new.get(nid1, nid1)
            nodes[i] = nid2

    def convert(self, pressure_scale: float, **kwargs) -> None:
        self.pressure *= pressure_scale

    def __apply_slice__(self, load: PLOAD, i: np.ndarray) -> None:  # ignore[override]
        load.n = len(i)
        load.load_id = self.load_id[i]
        load.pressure = self.pressure[i]
        load.node_id = self.node_id[i, :]

    def geom_check(self, missing: dict[str, np.ndarray]):
        nid = self.model.grid.node_id
        node_id = self.node_id.flatten()
        node_id = node_id[node_id != 0]
        geom_check(self,
                   missing,
                   node=(nid, node_id),)

    @property
    def max_id(self) -> int:
        return max(self.load_id.max(), self.node_id.max())

    @parse_check
    def write_file_8(self, bdf_file: TextIOLike,
                     write_card_header: bool=False) -> None:
        if self.max_id >= 100_000_000:
            self.write_file(bdf_file, size=8, write_card_header=write_card_header)
            return
        sids = np.char.rjust(array_default_int(self.load_id, size=8), 8).tolist()
        pressures = np.char.rjust(array_float(self.pressure, size=8, is_double=False), 8).tolist()
        nodes_str = np.char.rjust(array_default_int(self.node_id, default=0, size=8), 8)
        n1s = nodes_str[:, 0].tolist()
        n2s = nodes_str[:, 1].tolist()
        n3s = nodes_str[:, 2].tolist()
        n4s = nodes_str[:, 3].tolist()
        lines = [f'PLOAD   {sid}{p}{n1}{n2}{n3}{n4}\n'
                 for sid, p, n1, n2, n3, n4
                 in zip(sids, pressures, n1s, n2s, n3s, n4s)]
        bdf_file.write(''.join(lines))

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        n = len(self.load_id)
        if n == 0:
            return
        print_card, size = get_print_card_size(size, self.max_id)

        if not np.any(np.isnan(self.pressure)):
            all_tri = bool(np.all(self.node_id[:, 3] == 0))
            chunk = 65_536
            if size == 8:
                if all_tri:
                    # 'PLOAD   '(8) + sid(8) + p(8) + n1(8) + n2(8) + n3(8) + '\n'(1) = 49
                    line_buf = np.full((min(n, chunk), 49), 32, dtype=np.uint8)
                    line_buf[:, 0:5] = np.frombuffer(b'PLOAD', dtype=np.uint8)
                    line_buf[:, 48] = 10
                    for i0 in range(0, n, chunk):
                        i1 = min(i0 + chunk, n)
                        m = i1 - i0
                        lb = line_buf[:m]
                        lb[:, 8:16] = array_int_8_ascii(self.load_id[i0:i1])
                        lb[:, 16:24] = array_float_8_ascii(self.pressure[i0:i1])
                        lb[:, 24:32] = array_int_8_ascii(self.node_id[i0:i1, 0], default=0)
                        lb[:, 32:40] = array_int_8_ascii(self.node_id[i0:i1, 1], default=0)
                        lb[:, 40:48] = array_int_8_ascii(self.node_id[i0:i1, 2], default=0)
                        bdf_file.write(lb.tobytes().decode('ascii'))
                else:
                    # 'PLOAD   '(8) + sid(8) + p(8) + n1(8) + n2(8) + n3(8) + n4(8) + '\n'(1) = 57
                    line_buf = np.full((min(n, chunk), 57), 32, dtype=np.uint8)
                    line_buf[:, 0:5] = np.frombuffer(b'PLOAD', dtype=np.uint8)
                    line_buf[:, 56] = 10
                    for i0 in range(0, n, chunk):
                        i1 = min(i0 + chunk, n)
                        m = i1 - i0
                        lb = line_buf[:m]
                        lb[:, 8:16] = array_int_8_ascii(self.load_id[i0:i1])
                        lb[:, 16:24] = array_float_8_ascii(self.pressure[i0:i1])
                        lb[:, 24:32] = array_int_8_ascii(self.node_id[i0:i1, 0], default=0)
                        lb[:, 32:40] = array_int_8_ascii(self.node_id[i0:i1, 1], default=0)
                        lb[:, 40:48] = array_int_8_ascii(self.node_id[i0:i1, 2], default=0)
                        lb[:, 48:56] = array_int_8_ascii(self.node_id[i0:i1, 3], default=0)
                        bdf_file.write(lb.tobytes().decode('ascii'))
            else:
                if all_tri:
                    # Line 1: 'PLOAD*  '(8) + sid(16) + p(16) + n1(16) + n2(16) + '\n'(1) = 73
                    # Line 2: '*       '(8) + n3(16) + '\n'(1) = 25 -> total 98
                    line_buf = np.full((min(n, chunk), 98), 32, dtype=np.uint8)
                    line_buf[:, 0:6] = np.frombuffer(b'PLOAD*', dtype=np.uint8)
                    line_buf[:, 72] = 10
                    line_buf[:, 73] = 42
                    line_buf[:, 97] = 10
                    for i0 in range(0, n, chunk):
                        i1 = min(i0 + chunk, n)
                        m = i1 - i0
                        lb = line_buf[:m]
                        lb[:, 8:24] = array_int_16_ascii(self.load_id[i0:i1])
                        lb[:, 24:40] = array_float_16_ascii(self.pressure[i0:i1], is_double=is_double)
                        lb[:, 40:56] = array_int_16_ascii(self.node_id[i0:i1, 0], default=0)
                        lb[:, 56:72] = array_int_16_ascii(self.node_id[i0:i1, 1], default=0)
                        lb[:, 81:97] = array_int_16_ascii(self.node_id[i0:i1, 2], default=0)
                        bdf_file.write(lb.tobytes().decode('ascii'))
                else:
                    # Line 1: 'PLOAD*  '(8) + sid(16) + p(16) + n1(16) + n2(16) + '\n'(1) = 73
                    # Line 2: '*       '(8) + n3(16) + n4(16) + '\n'(1) = 41 -> total 114
                    line_buf = np.full((min(n, chunk), 114), 32, dtype=np.uint8)
                    line_buf[:, 0:6] = np.frombuffer(b'PLOAD*', dtype=np.uint8)
                    line_buf[:, 72] = 10
                    line_buf[:, 73] = 42
                    line_buf[:, 113] = 10
                    for i0 in range(0, n, chunk):
                        i1 = min(i0 + chunk, n)
                        m = i1 - i0
                        lb = line_buf[:m]
                        lb[:, 8:24] = array_int_16_ascii(self.load_id[i0:i1])
                        lb[:, 24:40] = array_float_16_ascii(self.pressure[i0:i1], is_double=is_double)
                        lb[:, 40:56] = array_int_16_ascii(self.node_id[i0:i1, 0], default=0)
                        lb[:, 56:72] = array_int_16_ascii(self.node_id[i0:i1, 1], default=0)
                        lb[:, 81:97] = array_int_16_ascii(self.node_id[i0:i1, 2], default=0)
                        lb[:, 97:113] = array_int_16_ascii(self.node_id[i0:i1, 3], default=0)
                        bdf_file.write(lb.tobytes().decode('ascii'))
            return

        load_ids = array_default_int(self.load_id, size=size)
        node_ids = array_default_int(self.node_id, default=0, size=size)
        pressures = array_float(self.pressure, size=8, is_double=False)
        for load_id, pressure, nodes in zip(load_ids, pressures, node_ids):
            #list_fields = ['PLOAD', load_id, pressure] + nodes
            msg = 'PLOAD   %8s%8s%8s%8s%8s%8s\n' % (load_id, pressure,
                                                    nodes[0], nodes[1], nodes[2], nodes[3])
            bdf_file.write(msg)
        return

    def sum_forces_moments(self) -> np.ndarray:
        fdtype = self.model.fdtype
        nloads = len(self.load_id)
        grid = self.model.grid
        xyz_cid0 = grid.xyz_cid0()
        inode = np.searchsorted(grid.node_id, self.node_id)

        is_tri = (self.node_id[:, 3] == 0)
        is_quad = ~is_tri

        in1 = inode[:, 0]
        in2 = inode[:, 1]
        in3 = inode[:, 2]
        xyz1 = xyz_cid0[in1, :]
        xyz2 = xyz_cid0[in2, :]
        xyz3 = xyz_cid0[in3, :]

        area_normal = np.full((nloads, 3), np.nan, dtype=fdtype)
        centroid = np.full((nloads, 3), np.nan, dtype=fdtype)
        if np.any(is_tri):
            area_normali = np.cross(xyz2[is_tri, :]-xyz1[is_tri, :], xyz3[is_tri, :]-xyz1[is_tri, :])
            centroidi = (xyz1[is_tri, :] + xyz2[is_tri, :] + xyz3[is_tri, :]) / 3.
            area_normal[is_tri] = area_normali
            centroid[is_tri] = centroidi

        if np.any(is_quad):
            in4 = inode[:, 3]
            xyz4 = xyz_cid0[in4, :]
            area_normali = np.cross(xyz2[is_quad, :]-xyz1[is_quad, :], xyz3[is_quad, :]-xyz1[is_quad, :])
            centroidi = (xyz1[is_quad, :] + xyz2[is_quad, :] + xyz3[is_quad, :] + xyz4[is_quad, :]) / 4.
            area_normal[is_quad] = area_normali
            centroid[is_quad] = centroidi

        force = self.pressure[:, np.newaxis] * area_normal
        moment = np.cross(centroid, force)
        force_moment = np.hstack([force, moment])
        assert force_moment.shape == (nloads, 6)
        return force_moment


class PLOAD1(Load):
    """
    Applied Load on CBAR, CBEAM or CBEND Elements

    Defines concentrated, uniformly distributed, or linearly distributed
    applied loads to the CBAR or CBEAM elements at user-chosen points
    along the axis. For the CBEND element, only distributed loads over
    an entire length may be defined.

    +--------+-----+------+------+-------+-----+-------+-----+-------+
    |   1    |  2  |  3   |  4   |   5   |  6  |   7   |  8  |   9   |
    +========+=====+======+======+=======+=====+=======+=====+=======+
    | PLOAD1 | SID | EID  | TYPE | SCALE | X1  |  P1   |  X2 |  P2   |
    +--------+-----+------+------+-------+-----+-------+-----+-------+
    | PLOAD1 | 25  | 1065 |  MY  | FRPR  | 0.2 | 2.5E3 | 0.8 | 3.5E3 |
    +--------+-----+------+------+-------+-----+-------+-----+-------+

    """
    valid_types = ['FX', 'FY', 'FZ', 'FXE', 'FYE', 'FZE',
                   'MX', 'MY', 'MZ', 'MXE', 'MYE', 'MZE']

    # LE: length-based; FR: fractional; PR:projected
    valid_scales = ['LE', 'FR', 'LEPR', 'FRPR']

    _id_name = 'load_id'
    def add(self, sid: int, eid: int, load_type: str, scale: float,
            x1: float, p1: float,
            x2: Optional[float]=None, p2: Optional[float]=None,
            comment: str='') -> PLOAD1:
        """
        Creates a PLOAD1 card, which may be applied to a CBAR/CBEAM

        Parameters
        ----------
        sid : int
            load id
        eid : int
            element to apply the load to
        load_type : str
            type of load that's applied
            valid_types = {FX, FY, FZ, FXE, FYE, FZE,
                           MX, MY, MZ, MXE, MYE, MZE}
        scale : str
            Determines scale factor for X1, X2.
            {LE, FR, LEPR, FRPR}
        x1 / x2 : float / float
            the starting/end position for the load application
            the default for x2 is x1
        p1 / p2 : float / float
            the magnitude of the load at x1 and x2
            the default for p2 is p1
        comment : str; default=''
            a comment for the card

        Point Load       : x1 == x2
        Distributed Load : x1 != x2

        """
        x2 = x2 if x2 is not None else x1
        p2 = p2 if p2 is not None else p1
        assert isinstance(eid, integer_types), eid
        assert isinstance(load_type, str), load_type
        assert load_type in self.valid_types, f'load_type={load_type!r}'
        assert scale in self.valid_scales, f'scale={scale!r}'
        self.cards.append((sid, eid, load_type, scale, [x1, x2], [p1, p2], comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        sid = integer(card, 1, 'sid')
        eid = integer(card, 2, 'eid')
        load_type = string(card, 3, 'Type ("%s")' % '",  "'.join(self.valid_types))
        scale = string(card, 4, 'scale ("%s")' % '", "'.join(self.valid_scales))
        x1 = double(card, 5, 'x1')
        p1 = double(card, 6, 'p1')
        x2 = double_or_blank(card, 7, 'x2', default=x1)
        # Nastran (verified on NX: models/unit/pload4/pload1.bdf) treats a
        # blank P2 as 0.0, not P1
        p2 = double_or_blank(card, 8, 'p2', default=0.0)
        assert len(card) <= 9, f'len(PLOAD1 card) = {len(card):d}\ncard={card}'
        self.cards.append((sid, eid, load_type, scale, [x1, x2], [p1, p2], comment))
        self.n += 1
        return self.n - 1

    @Load.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        load_id = np.zeros(ncards, dtype='int32')
        idtype = self.model.idtype
        element_id = np.zeros(ncards, dtype=idtype)
        load_type = np.zeros(ncards, dtype='|U8')
        scale = np.zeros(ncards, dtype='|U8')
        x = np.zeros((ncards, 2), dtype=fdtype)
        pressure = np.zeros((ncards, 2), dtype=fdtype)

        for icard, card in enumerate(self.cards):
            (sid, eid, load_typei, scalei, x12, pressurei, comment) = card
            load_id[icard] = sid
            element_id[icard] = eid
            load_type[icard] = load_typei
            scale[icard] = scalei
            x[icard] = x12
            pressure[icard, :] = pressurei
        self._save(load_id, element_id, load_type, scale, x, pressure)
        self.cards = []

    def _save(self, load_id, element_id, load_type, scale, x, pressure):
        if len(self.load_id) != 0:
            load_id = np.hstack([self.load_id, load_id])
            element_id = np.hstack([self.element_id, element_id])
            load_type = np.hstack([self.load_type, load_type])
            scale = np.hstack([self.scale, scale])
            x = np.vstack([self.x, x])
            pressure = np.vstack([self.pressure, pressure])
        nloads = len(load_id)
        self.load_id = load_id
        self.element_id = element_id
        self.load_type = load_type
        self.scale = scale
        self.x = x
        self.pressure = pressure
        self.n = nloads

    def __apply_slice__(self, load: PLOAD1, i: np.ndarray) -> None:  # ignore[override]
        load.n = len(i)
        load.load_id = self.load_id[i]
        load.element_id = self.element_id[i]
        load.load_type = self.load_type[i]
        load.scale = self.scale[i]
        load.x = self.x[i, :]
        load.pressure = self.pressure[i, :]

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        used_dict['element_id'].append(self.element_id)

    def convert(self, force_scale: float=1.0,
                pressure_scale: float=1.0, **kwargs) -> None:
        x1 = self.x.min(axis=1)
        x2 = self.x.max(axis=1)
        is_fixed = (x1 == x2)
        is_dist = ~is_fixed
        self.pressure[is_fixed] *= force_scale
        self.pressure[is_dist] *= pressure_scale

    @property
    def max_id(self) -> int:
        return max(self.load_id.max(), self.element_id.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> str:
        n = len(self.load_id)
        if n == 0:
            return
        print_card, size = get_print_card_size(size, self.max_id)

        if not np.any(np.isnan(self.x)) and not np.any(np.isnan(self.pressure)):
            u_lt, inv_lt = np.unique(self.load_type, return_inverse=True)
            u_sc, inv_sc = np.unique(self.scale, return_inverse=True)
            lt_lut = np.char.rjust(u_lt, size).astype(f'S{size}').view(np.uint8).reshape(-1, size).copy()
            lt_lut[lt_lut == 0] = 32
            sc_lut = np.char.rjust(u_sc, size).astype(f'S{size}').view(np.uint8).reshape(-1, size).copy()
            sc_lut[sc_lut == 0] = 32

            chunk = 65_536
            if size == 8:
                # 'PLOAD1  '(8) + sid(8) + eid(8) + type(8) + scale(8) + x1(8) + p1(8) + x2(8) + p2(8) + '\n'(1) = 73
                line_buf = np.full((min(n, chunk), 73), 32, dtype=np.uint8)
                line_buf[:, 0:6] = np.frombuffer(b'PLOAD1', dtype=np.uint8)
                line_buf[:, 72] = 10
                for i0 in range(0, n, chunk):
                    i1 = min(i0 + chunk, n)
                    m = i1 - i0
                    lb = line_buf[:m]
                    lb[:, 8:16] = array_int_8_ascii(self.load_id[i0:i1])
                    lb[:, 16:24] = array_int_8_ascii(self.element_id[i0:i1])
                    lb[:, 24:32] = lt_lut[inv_lt[i0:i1]]
                    lb[:, 32:40] = sc_lut[inv_sc[i0:i1]]
                    x_ascii = array_float_8_ascii(self.x[i0:i1])
                    p_ascii = array_float_8_ascii(self.pressure[i0:i1])
                    lb[:, 40:48] = x_ascii[:, 0, :]
                    lb[:, 48:56] = p_ascii[:, 0, :]
                    lb[:, 56:64] = x_ascii[:, 1, :]
                    lb[:, 64:72] = p_ascii[:, 1, :]
                    bdf_file.write(lb.tobytes().decode('ascii'))
            else:
                # Line 1: 'PLOAD1* '(8) + sid(16) + eid(16) + type(16) + scale(16) + '\n'(1) = 73
                # Line 2: '*       '(8) + x1(16) + p1(16) + x2(16) + p2(16) + '\n'(1) = 73 -> total 146
                line_buf = np.full((min(n, chunk), 146), 32, dtype=np.uint8)
                line_buf[:, 0:7] = np.frombuffer(b'PLOAD1*', dtype=np.uint8)
                line_buf[:, 72] = 10
                line_buf[:, 73] = 42
                line_buf[:, 145] = 10
                for i0 in range(0, n, chunk):
                    i1 = min(i0 + chunk, n)
                    m = i1 - i0
                    lb = line_buf[:m]
                    lb[:, 8:24] = array_int_16_ascii(self.load_id[i0:i1])
                    lb[:, 24:40] = array_int_16_ascii(self.element_id[i0:i1])
                    lb[:, 40:56] = lt_lut[inv_lt[i0:i1]]
                    lb[:, 56:72] = sc_lut[inv_sc[i0:i1]]
                    x_ascii = array_float_16_ascii(self.x[i0:i1], is_double=is_double)
                    p_ascii = array_float_16_ascii(self.pressure[i0:i1], is_double=is_double)
                    lb[:, 81:97] = x_ascii[:, 0, :]
                    lb[:, 97:113] = p_ascii[:, 0, :]
                    lb[:, 113:129] = x_ascii[:, 1, :]
                    lb[:, 129:145] = p_ascii[:, 1, :]
                    bdf_file.write(lb.tobytes().decode('ascii'))
            return

        load_ids = array_str(self.load_id, size=size)
        element_ids = array_str(self.element_id, size=size)
        xs = array_float(self.x, size=size, is_double=is_double)
        pressures = array_float(self.pressure, size=size, is_double=is_double)
        for sid, eid, load_type, scale, x, pressure in zip(load_ids, element_ids, self.load_type,
                                                           self.scale, xs, pressures):
            x1, x2 = x
            p1, p2 = pressure
            list_fields = ['PLOAD1', sid, eid, load_type, scale,
                           x1, p1, x2, p2]
            bdf_file.write(print_card(list_fields))
        return

    @property
    def line_elements(self) -> list[Any]:
        model = self.model
        return [card for card in [model.cbar, model.cbeam] if card.n]

    def geom_check(self, missing: dict[str, np.ndarray]):
        eids = hstack_msg([elem.element_id for elem in self.line_elements],
                          msg=f'no bar/beam elements for {self.type}')
        eids.sort()
        geom_check(self,
                   missing,
                   element_id=(eids, self.element_id))

    def sum_forces_moments(self) -> np.ndarray:
        """
        Sums the force/moment of each PLOAD1 about the basic origin.

        Returns
        -------
        force_moment : (nloads, 6) float ndarray
            [Fx, Fy, Fz, Mx, My, Mz] in the basic frame

        Notes
        -----
        Implements the NX QRG PLOAD1 remarks (same as the non-vectorized
        ``pyNastran.bdf.mesh_utils.loads.get_pload1_nodal_loads``):
         - X2 == X1: concentrated load P1 at X1 (P2 unused)
         - X2 != X1: linear intensity P1 at X1 to P2 at X2 (per unit length)
         - LE/LEPR: X is a distance; FR/FRPR: X is a fraction of the length
         - LEPR/FRPR on a distributed FX..MZ load: the total is scaled by
           sin(theta) = sqrt(1 - (ihat . d)^2); ignored for FXE..MZE
         - the load acts on the line between the offset ends (GA+WA, GB+WB);
           element y/z axes come from v

        For s in [0, 1] from end A, the moment about the origin is
        r_A x d F0 + (r_B - r_A) x d F1, with F0 = L int(p ds) and
        F1 = L int(p s ds).

        TODO: CBEND is not supported (the load is zero with a warning).
        TODO: CBEAM loads act on the shear center line (QRG remark 14);
              the shear center offset is ignored.

        """
        fdtype = self.model.fdtype
        log = self.model.log
        nloads = len(self.load_id)
        load_type = self.load_type
        scale = self.scale

        end_a = np.full((nloads, 3), np.nan, dtype=fdtype)
        end_b = np.full((nloads, 3), np.nan, dtype=fdtype)
        vector = np.full((nloads, 3), np.nan, dtype=fdtype)
        for card in self.line_elements:
            i_lookup, i_all = searchsorted_filter(
                card.element_id, self.element_id, msg=f'{card.type} eids')
            if len(i_lookup) == 0:
                continue
            xyz1, xyz2 = card.get_xyz()
            v = card.get_axes(xyz1, xyz2)[0]
            p1, p2 = get_offset_end_points(card)
            end_a[i_lookup, :] = p1[i_all, :]
            end_b[i_lookup, :] = p2[i_all, :]
            vector[i_lookup, :] = v[i_all, :]

        is_missing = np.isnan(end_a[:, 0])
        if np.any(is_missing):
            log.warning(f'PLOAD1: skipping loads on non CBAR/CBEAM elements; '
                        f'eids={np.unique(self.element_id[is_missing])}')
            end_a[is_missing, :] = 0.
            end_b[is_missing, :] = 0.
            end_b[is_missing, 0] = 1.
            vector[is_missing, :] = [0., 1., 0.]

        bar_vector = end_b - end_a
        length = np.linalg.norm(bar_vector, axis=1)
        if np.any(length == 0.):
            raise FloatingPointError(f'PLOAD1: element length=0; '
                                     f'eids={self.element_id[length == 0.]}')
        ihat = bar_vector / length[:, np.newaxis]
        khat = np.cross(ihat, vector)
        khat /= np.linalg.norm(khat, axis=1)[:, np.newaxis]
        jhat = np.cross(khat, ihat)

        direction = np.zeros((nloads, 3), dtype=fdtype)
        for axis, iaxis in [('X', 0), ('Y', 1), ('Z', 2)]:
            for kind in 'FM':
                direction[load_type == kind + axis, iaxis] = 1.
        for axis, axes in [('X', ihat), ('Y', jhat), ('Z', khat)]:
            for kind in 'FM':
                ielement = (load_type == f'{kind}{axis}E')
                direction[ielement, :] = axes[ielement, :]
        is_basic = np.isin(load_type, ['FX', 'FY', 'FZ', 'MX', 'MY', 'MZ'])
        is_valid_type = is_basic | np.isin(load_type, ['FXE', 'FYE', 'FZE', 'MXE', 'MYE', 'MZE'])
        if not np.all(is_valid_type):
            raise NotImplementedError(f'PLOAD1: Type={np.unique(load_type[~is_valid_type])} '
                                      'is not supported')

        is_length = np.isin(scale, ['LE', 'LEPR'])
        is_fraction = np.isin(scale, ['FR', 'FRPR'])
        if not np.all(is_length | is_fraction):
            raise NotImplementedError(f'PLOAD1: scale={np.unique(scale[~(is_length | is_fraction)])} '
                                      'is not supported')
        x1 = self.x[:, 0].copy()
        x2 = self.x[:, 1].copy()
        x1[is_length] /= length[is_length]
        x2[is_length] /= length[is_length]
        if np.any(x1 > x2):
            raise ValueError(f'PLOAD1: x1 > x2; eids={self.element_id[x1 > x2]}')

        p1 = self.pressure[:, 0]
        p2 = self.pressure[:, 1]
        dx = x2 - x1
        is_concentrated = (dx == 0.)

        # distributed: total = L h (p1 + p2) / 2
        #              total_b = L h (p1 (2 x1 + x2) + p2 (x1 + 2 x2)) / 6
        length_eff = length.copy()
        is_projected = np.isin(scale, ['LEPR', 'FRPR']) & is_basic
        cos_theta = np.einsum('ij,ij->i', ihat, direction)
        length_eff[is_projected] *= np.sqrt(np.clip(1. - cos_theta[is_projected] ** 2, 0., None))
        total = length_eff * dx * (p1 + p2) / 2.
        total_b = length_eff * dx * (p1 * (2 * x1 + x2) + p2 * (x1 + 2 * x2)) / 6.

        # concentrated: p1 at x1
        total[is_concentrated] = p1[is_concentrated]
        total_b[is_concentrated] = p1[is_concentrated] * x1[is_concentrated]
        total[is_missing] = 0.
        total_b[is_missing] = 0.

        is_force = np.array([load_typei[0] == 'F' for load_typei in load_type], dtype='bool')
        force = np.zeros((nloads, 3), dtype=fdtype)
        moment = np.zeros((nloads, 3), dtype=fdtype)
        force[is_force, :] = total[is_force, np.newaxis] * direction[is_force, :]
        moment[is_force, :] = (
            np.cross(end_a[is_force, :], force[is_force, :]) +
            np.cross(bar_vector[is_force, :],
                     total_b[is_force, np.newaxis] * direction[is_force, :]))
        is_moment = ~is_force
        moment[is_moment, :] = total[is_moment, np.newaxis] * direction[is_moment, :]
        force_moment = np.hstack([force, moment])
        assert force_moment.shape == (nloads, 6)
        return force_moment


class PLOAD2(Load):
    """
    +--------+-----+------+------+------+------+------+------+------+
    |    1   |   2 |  3   |  4   |   5  |   6  |   7  |   8  |   9  |
    +========+=====+======+======+======+=============+======+======+
    | PLOAD2 | SID |  P   | EID1 | EID2 | EID3 | EID4 | EID5 | EID6 |
    +--------+-----+------+------+------+------+------+------+------+
    | PLOAD2 | 21  | -3.6 |  4   |  16  |  2   |      |      |      |
    +--------+-----+------+------+------+------+------+------+------+
    | PLOAD2 | SID |  P   | EID1 | THRU | EID2 |      |      |      |
    +--------+-----+------+------+------+------+------+------+------+

    """
    _id_name = 'load_id'
    #def __init__(self, model: BDF):
        #super().__init__(model)
        #self.load_id = np.array([], dtype='int32')

    #def slice_card_by_index(self, i: np.ndarray) -> PLOAD2:
        #if len(i) == self.n:
            #return self
        #load = PLOAD2(self.model)
        #self.__apply_slice__(load, i)
        #return load

    def add(self, sid: int, pressure: float, eids: list[int],
            comment: str='') -> int:
        """
        Creates a PLOAD2 card, which defines an applied load normal
        to the quad/tri face

        Parameters
        ----------
        sid : int
            load id
        pressure : float
            the pressure to apply to the elements
        eids : list[int]
            the elements to apply pressure to
            n < 6 or a continouus monotonic list of elements (e.g., [1, 2, ..., 1000])
        comment : str; default=''
            a comment for the card

        """
        self.cards.append((sid, pressure, eids, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        sid = integer(card, 1, 'sid')
        pressure = double(card, 2, 'p')

        if integer_string_or_blank(card, 4, 'THRU') == 'THRU':
            e1 = integer(card, 3, 'Element1')
            e2 = integer(card, 5, 'Element1')
            eids = [i for i in range(e1, e2 + 1)]
            assert len(card) == 6, f'len(PLOAD2 card) = {len(card):d}\ncard={card}'
        else:
            eids = integers(card, 3, len(card), 'eid%d')
            assert len(eids) <= 6, f'A maximum of 6 eids may be on the PLOAD2; n={len(eids)}\ncard={card}'
        self.cards.append((sid, pressure, eids, comment))
        self.n += 1
        return self.n - 1

    @Load.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        load_id = np.zeros(ncards, dtype='int32')
        pressure = np.zeros(ncards, dtype=self.model.fdtype)
        nelement = np.zeros(ncards, dtype='int32')

        element_ids_ = []
        for icard, card in enumerate(self.cards):
            (sid, pressurei, eids, comment) = card
            eids = expand_thru(eids, set_fields=True, sort_fields=False)
            load_id[icard] = sid
            pressure[icard] = pressurei
            nelement[icard] = len(eids)
            element_ids_.extend(eids)
        element_ids = np.array(element_ids_, dtype=idtype)
        self. _save(load_id, pressure, element_ids, nelement)
        self.cards = []

    def _save(self, load_id, pressure, element_ids, nelement):
        if len(self.load_id):
            load_id = np.hstack([self.load_id, load_id])
            pressure = np.hstack([self.pressure, pressure])
            element_ids = np.hstack([self.element_ids, element_ids])
            nelement = np.hstack([self.nelement, nelement])
        nloads = len(load_id)
        self.load_id = load_id
        self.pressure = pressure
        self.element_ids = element_ids
        self.nelement = nelement
        self.n = nloads

    def convert(self, pressure_scale: float=1.0, **kwargs) -> None:
        self.pressure *= pressure_scale

    def __apply_slice__(self, load: PLOAD2, i: np.ndarray) -> None:  # ignore[override]
        load.n = len(i)
        load.load_id = self.load_id[i]
        load.pressure = self.pressure[i]
        load.nelement = self.nelement[i]

        idim = self.idim
        load.element_ids = hslice_by_idim(i, idim, self.element_ids)

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        used_dict['element_id'].append(self.element_ids)

    @property
    def idim(self) -> np.ndarray:
        return make_idim(self.n, self.nelement)

    @property
    def shell_elements(self) -> list[Any]:
        model = self.model
        elements = [card for card in [model.ctria3, model.ctria6, model.ctriar,
                                      model.cquad4, model.cquad8, model.cquadr, model.cquad]
                if card.n]
        return elements

    def geom_check(self, missing: dict[str, np.ndarray]):
        eids = hstack_msg([elem.element_id for elem in self.shell_elements],
                          msg=f'no shell elements for {self.type}')
        eids.sort()
        geom_check(self,
                   missing,
                   element_id=(eids, self.element_ids))

    @property
    def max_id(self) -> int:
        return max(self.load_id.max(), self.element_ids.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        n = len(self.load_id)
        if n == 0:
            return
        print_card, size = get_print_card_size(size, self.max_id)

        if np.all(self.nelement == 1):
            chunk = 65_536
            if size == 8:
                # 'PLOAD2  '(8) + sid(8) + p(8) + eid(8) + '\n'(1) = 33
                line_buf = np.full((min(n, chunk), 33), 32, dtype=np.uint8)
                line_buf[:, 0:6] = np.frombuffer(b'PLOAD2', dtype=np.uint8)
                line_buf[:, 32] = 10
                for i0 in range(0, n, chunk):
                    i1 = min(i0 + chunk, n)
                    m = i1 - i0
                    lb = line_buf[:m]
                    lb[:, 8:16] = array_int_8_ascii(self.load_id[i0:i1])
                    lb[:, 16:24] = array_float_8_ascii(self.pressure[i0:i1])
                    lb[:, 24:32] = array_int_8_ascii(self.element_ids[i0:i1])
                    bdf_file.write(lb.tobytes().decode('ascii'))
            else:
                # 'PLOAD2* '(8) + sid(16) + p(16) + eid(16) + '\n'(1) + '*\n'(2) = 59
                line_buf = np.full((min(n, chunk), 59), 32, dtype=np.uint8)
                line_buf[:, 0:7] = np.frombuffer(b'PLOAD2*', dtype=np.uint8)
                line_buf[:, 56] = 10
                line_buf[:, 57] = 42
                line_buf[:, 58] = 10
                for i0 in range(0, n, chunk):
                    i1 = min(i0 + chunk, n)
                    m = i1 - i0
                    lb = line_buf[:m]
                    lb[:, 8:24] = array_int_16_ascii(self.load_id[i0:i1])
                    lb[:, 24:40] = array_float_16_ascii(self.pressure[i0:i1], is_double=is_double)
                    lb[:, 40:56] = array_int_16_ascii(self.element_ids[i0:i1])
                    bdf_file.write(lb.tobytes().decode('ascii'))
            return

        for load_id, pressure, idim in zip(self.load_id, self.pressure, self.idim):
            idim0, idim1 = idim
            eids = self.element_ids[idim0:idim1]
            list_fields = ['PLOAD2', load_id, pressure]
            eids = self.element_ids[idim0:idim1].tolist()
            if len(eids) <= 6:
                list_fields += eids
            else:
                eids.sort()
                delta_eid = eids[-1] - eids[0] + 1
                if delta_eid != len(eids):
                    msg = 'eids=%s len(eids)=%s delta_eid=%s must be continuous' % (
                        eids, len(eids), delta_eid)
                    raise RuntimeError(msg)
                #list_fields += eids
                list_fields += [eids[0], 'THRU', eids[-1]]
            bdf_file.write(print_card(list_fields))
        return

    def sum_forces_moments(self) -> np.ndarray:
        #log = self.model.log
        fdtype = self.model.fdtype
        load_ids = np.unique(self.load_id)
        nloads = len(self.load_id)
        grid = self.model.grid
        xyz_cid0 = grid.xyz_cid0()

        ithru_load, ithru_result = _get_ithru(self.nelement)
        pressure = self.pressure[ithru_result]

        nelement = self.nelement.sum()
        area = np.full(nelement, np.nan, dtype=fdtype)
        centroid = np.full((nelement, 3), np.nan, dtype=fdtype)
        normal = np.full((nelement, 3), np.nan, dtype=fdtype)
        #pressure = np.full(nelement, np.nan, dtype='float64')
        for card in self.shell_elements:
            i_lookup, i_all = searchsorted_filter(card.element_id, self.element_ids, msg=f'{card.type} eids', debug=True)
            if len(i_lookup) == 0:
                continue

            # we're at least using some loads
            nnids = card.base_nodes.shape[1]
            #pressure[i_lookup] = load_pressure[i_lookup, :nnids]
            areai, centroidi, normali = card.area_centroid_normal()
            area[i_lookup] = areai[i_all]
            centroid[i_lookup, :] = centroidi[i_all, :]
            normal[i_lookup, :] = normali[i_all, :]

        #inode = np.searchsorted(grid.node_id, self.node_id)

        #self.load_id = np.zeros(ncards, dtype='int32')
        #self.pressure = np.zeros(ncards, dtype='float64')
        #self.nelement = np.zeros(ncards, dtype='int32')

        pa =pressure * area
        force = pa[:, np.newaxis] * normal
        moment = np.cross(centroid, force)
        force_moment = np.hstack([force, moment])
        assert force_moment.shape == (nelement, 6)
        return force_moment


class PLOAD4(Load):
    _id_name = 'load_id'
    #def slice_card_by_index(self, i: np.ndarray) -> PLOAD4:
        #load = PLOAD4(self.model)
        #self.__apply_slice__(load, i)
        #return load

    def add(self,
            sid: int,
            eids: list[int],
            pressures: list[float],
            g1: int=0, g34: int=0, cid: int=0,
            nvector=None,
            surf_or_line: str='SURF', line_load_dir: str='NORM',
            comment: str='') -> int:
        """
        Creates a PLOAD4 card

        Parameters
        ----------
        sid : int
            the load id
        eids : list[int, ...]
            shells : the range of element ids; must be sequential
            solids : must be length 1
        pressures : list[float, float, float, float]
            tri : must be length 4 (the last value should be the same as the 0th value)
            quad : must be length 4
        g1 : int/None
            only used for solid elements
        g34 : int / None
            only used for solid elements
        cid : int; default=0
            the coordinate system for ???
        nvector : (3, ) float ndarray
           blank : load acts normal to the face
           the local pressure vector
        surf_or_line : str; default='SURF'
           SURF : surface load
           LINE : line load (only defined for QUADR, TRIAR)
           not supported
        line_load_dir : str; default='NORM'
           direction of the line load (see surf_or_line); {X, Y, Z, TANG, NORM}
           not supported
        comment : str; default=''
            a comment for the card

        TODO: fix the way "pressures" works

        """
        if nvector is None:
            nvector = [0., 0., 0.]
        if isinstance(eids, integer_types):
            eids = [eids]
        eid = eids[0]

        g1 = g1 if g1 is not None else 0
        g34 = g34 if g34 is not None else 0
        self.cards.append((sid, eid, pressures, eids, g1, g34,
                           cid, nvector, surf_or_line, line_load_dir, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        nfields = len(card)
        sid = integer(card, 1, 'sid')
        eid = integer(card, 2, 'eid')
        if self.model.is_strict_card_parser:
            p1 = double_or_blank(card, 3, 'p1', default=0.0)
            pressures = [p1] + doubles_or_blank(card, 4, 7, 'p%d', default=np.nan, istart_name=2)
        else:
            p1 = force_double_or_blank(card, 3, 'p1', default=0.0)
            pressures = [
                p1,
                force_double_or_blank(card, 4, 'p2', default=np.nan),
                force_double_or_blank(card, 5, 'p3', default=np.nan),
                force_double_or_blank(card, 6, 'p4', default=np.nan),
            ]

        if nfields > 7:
            g1_thru = integer_string_or_blank(card, 7, 'g1/THRU')
            if g1_thru == 'THRU' and integer_or_blank(card, 8, 'eid2'):
                # alternate form
                eid2 = integer(card, 8, 'eid2')
                if eid2:
                    eids = list(np.unique(
                        expand_thru([eid, 'THRU', eid2], set_fields=False, sort_fields=False)
                    ))
                else:
                    eids = [eid]
                g1 = 0
                g34 = 0
            else:
                # standard form
                eids = [eid]
                g1 = integer_or_blank(card, 7, 'g1', default=0)
                g34 = integer_or_blank(card, 8, 'g34', default=0)
        else:
            eids = [eid]
            g1 = 0
            g34 = 0

        # If both (CID, N1, n2, N3) and LDIR are blank, then the default is LDIR=NORM.
        if nfields > 9:
            cid = integer_or_blank(card, 9, 'cid', default=-1)
            nvector = doubles_or_blank(card, 10, 13, 'N%d', default=0.0)
            surf_or_line = string_or_blank(card, 13, 'sorl', default='SURF')
            line_load_dir = string_or_blank(card, 14, 'ldir', default='NORM')
            assert nfields <= 15, f'len(PLOAD4 card) = {nfields:d}\ncard={card}'
        else:
            cid = -1
            nvector = [0.0, 0.0, 0.0]
            surf_or_line = 'SURF'
            line_load_dir = 'NORM'
        assert isinstance(g1, integer_types), g1
        assert isinstance(g34, integer_types), g34
        self.cards.append((sid, eid, pressures, eids, g1, g34,
                           cid, nvector, surf_or_line, line_load_dir, comment))
        self.n += 1
        return self.n - 1

    @Load.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        idtype = self.model.idtype
        load_id = np.zeros(ncards, dtype='int32')
        coord_id = np.full(ncards, -1, dtype='int32')
        pressure = np.zeros((ncards, 4), dtype=fdtype)
        nodes_g1_g34 = np.zeros((ncards, 2), dtype=idtype)

        surf_or_line = np.full(ncards, '', dtype='|U8')
        line_load_dir = np.full(ncards, '', dtype='|U8')
        nvector = np.zeros((ncards, 3), dtype=fdtype)
        nelement = np.zeros(ncards, dtype='int32')
        element_ids = []
        for icard, card in enumerate(self.cards):
            (sid, eid, pressures, eids, g1, g34,
             cid, n123, surf_or_linei, line_load_diri, comment) = card
            load_id[icard] = sid
            pressure[icard, :] = pressures
            if cid is not None:
                coord_id[icard] = cid
            #element_id[icard] = eid
            nvector[icard, :] = n123
            surf_or_line[icard] = surf_or_linei
            line_load_dir[icard] = line_load_diri
            nodes_g1_g34[icard, :] = [g1, g34]
            nelement[icard] = len(eids)
            element_ids.extend(eids)

        element_ids_array = np.array(element_ids, dtype=idtype)
        self._save(load_id, element_ids_array, coord_id, pressure, nodes_g1_g34,
                   surf_or_line, line_load_dir, nvector, nelement)
        self.cards = []
        self.nvector

    def _save(self, load_id, element_ids, coord_id, pressure, nodes_g1_g34,
              surf_or_line, line_load_dir, nvector, nelement):

        nloads = len(load_id)
        if surf_or_line is None:
            surf_or_line = np.full(nloads, 'SURF', dtype='|U8')
        if line_load_dir is None:
            line_load_dir = np.full(nloads, 'NOMR', dtype='|U8')

        if len(self.load_id) != 0:
            load_id = np.hstack([self.load_id, load_id])
            element_ids = np.hstack([self.element_ids, element_ids])
            coord_id = np.hstack([self.coord_id, coord_id])
            pressure = np.vstack([self.pressure, pressure])
            nodes_g1_g34 = np.vstack([self.nodes_g1_g34, nodes_g1_g34])
            surf_or_line = np.hstack([self.surf_or_line, surf_or_line])
            line_load_dir = np.hstack([self.line_load_dir, line_load_dir])
            nvector = np.vstack([self.nvector, nvector])
            nelement = np.hstack([self.nelement, nelement])

        nloads = len(load_id)
        self.load_id = load_id
        self.element_ids = element_ids
        self.coord_id = coord_id
        self.pressure = pressure
        assert pressure.shape == (nloads, 4), pressure
        self.nodes_g1_g34 = nodes_g1_g34

        self.surf_or_line = surf_or_line
        self.line_load_dir = line_load_dir
        assert nvector is not None
        self.nvector = nvector
        self.nelement = nelement
        self.n = nloads

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        nodes = self.nodes_g1_g34.ravel()
        coords = self.coord_id
        used_dict['node_id'].append(nodes[nodes > 0])
        used_dict['coord_id'].append(coords[coords >= 0])
        used_dict['element_id'].append(self.element_ids)

    def equivalence_nodes(self, nid_old_to_new: dict[int, int]) -> None:
        """helper for bdf_equivalence_nodes"""
        nodes = self.nodes_g1_g34.ravel()
        for i, nid1 in enumerate(nodes):
            if nid1 <= 0:
                continue
            nid2 = nid_old_to_new.get(nid1, nid1)
            nodes[i] = nid2

    def convert(self, pressure_scale: float=1.0, **kwargs) -> None:
        self.pressure *= pressure_scale

    def geom_check(self, missing: dict[str, np.ndarray]):
        nid = self.model.grid.node_id

        shell_elements = self.shell_elements

        is_solid = self.is_solid
        is_shell = self.is_shell
        if np.any(is_shell):
            eids_shell = hstack_msg([elem.element_id for elem in shell_elements],
                                    msg=f'no shell elements for {self.type}')
            eids_shell.sort()
            shell_element_ids = np.hstack([self.element_ids[idim0:idim1]
                                           for is_solidi, (idim0, idim1) in zip(is_shell, self.ielement)])
            geom_check(self,
                       missing,
                       element_id=(eids_shell, shell_element_ids))

        if np.any(is_solid):
            solid_elements = self.solid_elements
            eids_solid = hstack_msg([elem.element_id for elem in solid_elements],
                                    msg=f'no solid elements for {self.type}')
            eids_solid.sort()
            solid_element_ids = np.hstack([self.element_ids[idim0:idim1]
                                           for is_solidi, (idim0, idim1) in zip(is_solid, self.ielement)])
            solid_nodes = self.nodes_g1_g34[is_solid, :]
            solid_element_ids = np.array([]),
            geom_check(self,
                       missing,
                       node=(nid, solid_nodes),
                       element_id=(eids_solid, solid_element_ids),)
        #pids.sort()
        # shells
        self.nodes_g1_g34
        shell_elements

    def __apply_slice__(self, load: PLOAD4, i: np.ndarray) -> None:  # ignore[override]
        nloads = len(self.load_id)
        assert self.nvector.shape == (nloads, 3), self.nvector.shape
        load.n = len(i)
        load.load_id = self.load_id[i]
        load.coord_id = self.coord_id[i]
        load.pressure = self.pressure[i]
        load.nodes_g1_g34 = self.nodes_g1_g34[i, :]
        if len(i) == 0:
            load.element_ids = load.element_ids[i]
        else:
            load.element_ids = hslice_by_idim(i, self.ielement, self.element_ids)
        load.surf_or_line = self.surf_or_line[i]
        load.line_load_dir = self.line_load_dir[i]
        load.nvector = self.nvector[i, :]
        load.nelement = self.nelement[i]

        nloads = len(load.load_id)
        assert load.nvector.shape == (nloads, 3), load.nvector.shape

    @property
    def ielement(self) -> np.ndarray:
        return make_idim(self.n, self.nelement)

    @property
    def max_id(self) -> int:
        return max(self.load_id.max(),
                   self.element_ids.max(),
                   self.coord_id.max(),
                   self.nodes_g1_g34.max())

    @parse_check
    def write_file_8(self, bdf_file: TextIOLike,
                     write_card_header: bool=False) -> None:
        if self.max_id >= 100_000_000:
            self.write_file(bdf_file, size=8, write_card_header=write_card_header)
            return

        # Fast path: shell loads with single element, uniform pressure,
        # no nvector, default SURF/NORM
        all_single_eid = np.all(self.nelement == 1)
        all_shell = np.all(self.nodes_g1_g34 == 0)
        no_nvector = np.all(self.nvector == 0.)
        all_surf = np.all((self.surf_or_line == 'SURF') | (self.surf_or_line == ''))
        all_norm = np.all((self.line_load_dir == 'NORM') | (self.line_load_dir == ''))

        p = self.pressure
        uniform_pressure = np.all(
            (p[:, 1] == p[:, 0]) | np.isnan(p[:, 1])) and np.all(
            (p[:, 2] == p[:, 0]) | np.isnan(p[:, 2])) and np.all(
            (p[:, 3] == p[:, 0]) | np.isnan(p[:, 3]))

        no_cid = np.all(self.coord_id == -1)
        is_basic = all_single_eid and all_shell and no_nvector and all_surf and all_norm and uniform_pressure
        if is_basic:
            sids = np.char.rjust(array_str(self.load_id, size=8), 8).tolist()
            eids = np.char.rjust(array_str(self.element_ids, size=8), 8).tolist()
            p1s = np.char.rjust(array_float(p[:, 0], size=8, is_double=False), 8).tolist()
            if no_cid:
                lines = [f'PLOAD4  {sid}{eid}{p1}\n'
                         for sid, eid, p1 in zip(sids, eids, p1s)]
            else:
                cids = np.char.rjust(array_str(self.coord_id, size=8), 8).tolist()
                lines = [f'PLOAD4  {sid}{eid}{p1}\n        {cid}      0.      0.      0.\n'
                         for sid, eid, p1, cid in zip(sids, eids, p1s, cids)]
            bdf_file.write(''.join(lines))
        else:
            self.write_file(bdf_file, size=8, write_card_header=write_card_header)

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        n = len(self.load_id)
        if n == 0:
            return
        print_card, size = get_print_card_size(size, self.max_id)
        assert self.nvector is not None

        # Fast vectorized path for uniform single-element surface pressures
        p1 = self.pressure[:, 0]
        p_rest = self.pressure[:, 1:]
        is_uniform_simple = (
            bool(np.all(self.nelement == 1)) and
            bool(np.all(self.nodes_g1_g34 == 0)) and
            bool(np.all(self.coord_id == 0)) and
            bool(np.all(self.nvector == 0.0)) and
            bool(np.all(self.surf_or_line == 'SURF')) and
            bool(np.all(self.line_load_dir == 'NORM')) and
            bool(np.all(np.isnan(p_rest) | (p_rest == p1[:, np.newaxis])))
        )
        if is_uniform_simple:
            chunk = 65_536
            if size == 8:
                # 'PLOAD4  '(8) + sid(8) + eid(8) + p1(8) + '\n'(1) = 33
                line_buf = np.full((min(n, chunk), 33), 32, dtype=np.uint8)
                line_buf[:, 0:6] = np.frombuffer(b'PLOAD4', dtype=np.uint8)
                line_buf[:, 32] = 10
                for i0 in range(0, n, chunk):
                    i1 = min(i0 + chunk, n)
                    m = i1 - i0
                    lb = line_buf[:m]
                    lb[:, 8:16] = array_int_8_ascii(self.load_id[i0:i1])
                    lb[:, 16:24] = array_int_8_ascii(self.element_ids[i0:i1])
                    lb[:, 24:32] = array_float_8_ascii(p1[i0:i1])
                    bdf_file.write(lb.tobytes().decode('ascii'))
            else:
                # 'PLOAD4* '(8) + sid(16) + eid(16) + p1(16) + '\n'(1) + '*\n'(2) = 59
                line_buf = np.full((min(n, chunk), 59), 32, dtype=np.uint8)
                line_buf[:, 0:7] = np.frombuffer(b'PLOAD4*', dtype=np.uint8)
                line_buf[:, 56] = 10
                line_buf[:, 57] = 42
                line_buf[:, 58] = 10
                for i0 in range(0, n, chunk):
                    i1 = min(i0 + chunk, n)
                    m = i1 - i0
                    lb = line_buf[:m]
                    lb[:, 8:24] = array_int_16_ascii(self.load_id[i0:i1])
                    lb[:, 24:40] = array_int_16_ascii(self.element_ids[i0:i1])
                    lb[:, 40:56] = array_float_16_ascii(p1[i0:i1], is_double=is_double)
                    bdf_file.write(lb.tobytes().decode('ascii'))
            return

        #nvectors = array_default_float(self.nvector)
        for load_id, cid, pressures, g1_g34, nvector, \
            surf_or_line, line_load_dir, ielement in zip(self.load_id, self.coord_id, self.pressure,
                                                         self.nodes_g1_g34, self.nvector,
                                                         self.surf_or_line, self.line_load_dir,
                                                         self.ielement):
            idim0, idim1 = ielement
            eids = self.element_ids[idim0:idim1]
            eid = eids[0]
            p1 = pressures[0]
            p2 = set_blank_if_default(pressures[1], p1)
            p3 = set_blank_if_default(pressures[2], p1)
            p4 = set_blank_if_default(pressures[3], p1)
            list_fields = ['PLOAD4', load_id, eid, pressures[0], p2, p3, p4]

            g1, g34 = g1_g34
            if g1 != 0:
                # is it a SOLID element
                list_fields += [g1, set_blank_if_default(g34, 0)]
            else:
                if len(eids) > 1:
                    try:
                        list_fields.append('THRU')
                        eidi = eids[-1]
                    except Exception:
                        print("g1  = %s" % g1)
                        print("g34 = %s" % g34)
                        print("self.eids = %s" % eids)
                        raise
                    list_fields.append(eidi)
                else:
                    list_fields += [None, None]

            #+--------+-----+-----+----+----+------+------+------+-------+
            #|   1    |  2  |  3  |  4 |  5 |  6   |   7  |   8  |   9   |
            #+========+=====+=====+====+====+======+======+======+=======+
            #| PLOAD4 | SID | EID | P1 | P2 |  P3  |  P4  | THRU | EID2  |
            #+--------+-----+-----+----+----+------+------+------+-------+
            #|        | CID | N1  | N2 | N3 | SORL | LDIR |      |       |
            #+--------+-----+-----+----+----+------+------+------+-------+

            if cid != -1 or np.abs(nvector).max() > 0.:
                n1, n2, n3 = nvector
                list_fields.append(cid)
                list_fields += [n1, n2, n3]
                surf_or_line = set_blank_if_default(surf_or_line, 'SURF')
                line_load_dir = set_blank_if_default(line_load_dir, 'NORM')
            else:
                list_fields += [None, None, None, None]
                surf_or_line = set_blank_if_default(surf_or_line, 'SURF')
                line_load_dir = set_blank_if_default(line_load_dir, 'NORM')
            list_fields.append(surf_or_line)
            if surf_or_line == 'LINE':
                list_fields.append(line_load_dir)
            bdf_file.write(print_card(list_fields))
        return

    @property
    def shell_elements(self) -> list[Any]:
        model = self.model
        elements = [card for card in [model.ctria3, model.ctria6, model.ctriar,
                                      model.cquad4, model.cquad8, model.cquadr, model.cquad]
                    if card.n]
        return elements
    @property
    def solid_elements(self) -> list[Any]:
        model = self.model
        elements = [card for card in [model.ctetra, model.cpenta, model.cpyram, model.chexa]
                    if card.n]
        return elements

    @property
    def applied_pressure(self) -> np.ndarray:
        pressure = self.pressure
        applied_pressure = pressure.copy()
        for j in range(1, 4):
            pressurej = pressure[:, j]
            inan = np.isnan(pressurej)
            applied_pressure[inan, j] = pressure[inan, 0]
        return applied_pressure

    @property
    def is_shell(self) -> np.ndarray:
        nloads = len(self.load_id)
        min_nid = self.nodes_g1_g34.min(axis=1)
        assert len(min_nid) == nloads, min_nid.shape
        is_shell = (min_nid == 0)
        #assert len(is_shell) == self.element_ids
        return is_shell

    @property
    def is_solid(self) -> np.ndarray:
        return ~self.is_shell

    def geom_check(self, missing: dict[str, np.ndarray]):
        available_eids = hstack_msg([elem.element_id for elem in self.shell_elements + self.solid_elements],
                                    msg=f'no shell/solid elements for {self.type}')
        available_eids.sort()
        geom_check(self,
                   missing,
                   element_id=(available_eids, self.element_ids))

        #available_shell_eids = hstack_msg([elem.element_id for elem in self.shell_elements],
                                          #msg=f'no shell elements for {self.type}')
        #available_solid_eids = hstack_msg([elem.element_id for elem in self.solid_elements],
                                          #msg=f'no solid elements for {self.type}')
        #available_shell_eids.sort()
        #available_solid_eids.sort()

        #shell_eids = self.element_ids[self.is_shell]
        #solid_eids = self.element_ids[self.is_solid]
        #geom_check(self,
                   #missing,
                   #element_id=(available_shell_eids, shell_eids))
        #geom_check(self,
                   #missing,
                   #element_id=(available_solid_eids, solid_eids))

    def area_centroid_normal_pressure(self) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """
        Gets the area, centroid, normal, and pressure.
        The normal acts in the direction of the pressure.
        """
        return self.face_area_centroid_normal_pressure()[1:]

    def face_area_centroid_normal_pressure(self) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """
        Gets the face,area, centroid, normal, and pressure.
        The normal acts in the direction of the pressure.
        """
        fdtype = self.model.fdtype
        log = self.model.log

        xyz_cid0 = self.model.grid.xyz_cid0()
        nids = self.model.grid.node_id
        #self.load_id[icard] = sid
        #self.pressure[icard, :] = pressures
        #self.coord_id[icard] = cid
        #self.nvector[icard, :] = [n1, n2, n3]
        #self.surf_or_line[icard] = surf_or_line
        #self.line_load_dir[icard] = line_load_dir
        #self.nodes_g1_g34[icard, :] = [g1, g34]
        nloads = len(self.load_id)
        assert self.nvector.shape == (nloads, 3), self.nvector.shape

        #grid = self.model.grid
        #xyz_cid0 = grid.xyz_cid0()
        #nid = grid.node_id

        is_shell_ = self.is_shell
        is_solid_ = ~is_shell_

        # nvector defined in coord_id
        is_normal_ = self.nvector.max(axis=1) == 0.0
        assert len(is_normal_) == nloads

        nvector_norm_ = np.linalg.norm(self.nvector, axis=1)
        assert len(nvector_norm_) == nloads

        with np.errstate(divide='ignore', invalid='ignore'):
            nvector_ = self.nvector / nvector_norm_[:, np.newaxis]
        assert nvector_.shape == (nloads, 3)

        nelement = self.nelement.sum()
        area = np.full(nelement, np.nan, dtype=fdtype)
        centroid = np.full((nelement, 3), np.nan, dtype=fdtype)
        normal = np.full((nelement, 3), np.nan, dtype=fdtype)
        #pressure = np.full((nelement, 4), np.nan, dtype='float64')
        mean_pressure = np.full(nelement, np.nan, dtype=fdtype)

        ithru_load, ithru_result = _get_ithru(self.nelement)

        # transform these to the thru numbering system
        #load_id = self.load_id[ithru_result]
        #coord_id = self.coord_id[ithru_result]
        nvector = nvector_[ithru_result]
        #nvector_norm = nvector_norm_[ithru_result]
        is_normal = is_normal_[ithru_result]
        is_shell = is_shell_[ithru_result]
        is_solid = is_solid_[ithru_result]

        applied_pressure = self.applied_pressure
        #applied_pressure2 = applied_pressure.mean(axis=1)
        load_pressure = applied_pressure[ithru_result, :]

        if np.all(is_shell_) and 0:
            for card in shell_elements:
                # TODO: use is_shell
                i_lookup, i_all = searchsorted_filter(card.element_id, self.element_ids, msg=f'{card.type} eids', debug=True)
                if len(i_lookup) == 0:
                    continue

                # we're at least using some loads
                #print(card.type)
                nnids = card.base_nodes.shape[1]
                pressurei = load_pressure[i_lookup, :nnids].copy()
                remove_nan_pressure(pressurei)
                #pressure[i_lookup, :nnids] = pressurei
                mean_pressure[i_lookup] = pressurei.mean(axis=1)
                areai, centroidi, normali = card.area_centroid_normal()
                area[i_lookup] = areai[i_all]
                centroid[i_lookup, :] = centroidi[i_all, :]
                normal[i_lookup, :] = normali[i_all, :]

        elif np.all(is_solid) and 0:
            for card in solid_elements:
                # TODO: use is_shell
                i_lookup, i_all = searchsorted_filter(card.element_id, self.element_ids, msg=f'{card.type} eids', debug=True)
                if len(i_lookup) == 0:
                    continue

                load_pressurei = load_pressure[i_lookup]
                element_nodes = card.base_nodes[i_all, :]
                #print(nodes)
                #assert nodes.shape[0] == 1, nodes.shape

                g1 = self.nodes_g1_g34[i_lookup, 0]
                g34 = self.nodes_g1_g34[i_lookup, 1]
                if load_pressurei.shape[0] != len(g1):
                    msg = f'ng1 = {len(g1)}\nload_pressurei.shape={load_pressurei.shape}'
                    raise ValueError(msg)

                #print(self)
                areai, centroidi, normali, mean_pressurei = get_solid_face_area(
                    card.type, card,
                    nids, xyz_cid0, element_nodes,
                    g1, g34, load_pressurei)
                area[i_lookup] = areai
                mean_pressure[i_lookup] = mean_pressurei
                assert len(areai) == len(mean_pressurei)
                assert len(normali) == len(mean_pressurei)
                normal[i_lookup, :] = normali
                centroid[i_lookup, :] = centroidi

            if np.any(np.isnan(mean_pressure)):
                raise RuntimeError('there are nan pressures', mean_pressure)

        else:
            # mixed or maybe mixed
            #print(self)
            #mixed
            #print('is_shell =', is_shell)
            nelements = len(self.element_ids)
            face_out = np.zeros((nelements, 4), dtype='int32')

            shell_elements = [card for card in self.shell_elements if card.n > 0]
            solid_elements = [card for card in self.solid_elements if card.n > 0]
            for card in shell_elements:
                # TODO: use is_shell
                #self.model.log.debug(card.type)
                i_lookup, i_all = searchsorted_filter(card.element_id, self.element_ids, msg=f'{card.type} eids', debug=True)
                if len(i_lookup) == 0:
                    continue
                #log.debug(f'ilookup = {i_lookup}')

                # we're at least using some loads
                nnids = card.base_nodes.shape[1]
                pressurei = load_pressure[i_lookup, :nnids].copy()
                remove_nan_pressure(pressurei)
                #pressure[i_lookup, :nnids] = pressurei
                mean_pressure[i_lookup] = pressurei.mean(axis=1)
                areai, centroidi, normali = card.area_centroid_normal()
                area[i_lookup] = areai[i_all]
                centroid[i_lookup, :] = centroidi[i_all, :]
                normal[i_lookup, :] = normali[i_all, :]

            for card in solid_elements:
                # TODO: use is_shell
                i_lookup, i_all = searchsorted_filter(card.element_id, self.element_ids, msg=f'{card.type} eids', debug=True)
                if len(i_lookup) == 0:
                    continue

                load_pressurei = load_pressure[i_lookup]
                element_nodes = card.base_nodes[i_all, :]
                #print(nodes)
                #assert nodes.shape[0] == 1, nodes.shape

                g1 = self.nodes_g1_g34[i_lookup, 0]
                g34 = self.nodes_g1_g34[i_lookup, 1]
                if load_pressurei.shape[0] != len(g1):
                    msg = f'ng1 = {len(g1)}\nload_pressurei.shape={load_pressurei.shape}'
                    raise ValueError(msg)

                #print(self)
                facei, areai, centroidi, normali, mean_pressurei = get_solid_face_area(
                    card.type, card,
                    nids, xyz_cid0, element_nodes,
                    g1, g34, load_pressurei)

                if facei.shape[1] == 3:
                    face_out[i_lookup, :3] = facei
                else:
                    face_out[i_lookup] = facei
                area[i_lookup] = areai
                mean_pressure[i_lookup] = mean_pressurei
                assert len(areai) == len(mean_pressurei)
                assert len(normali) == len(mean_pressurei)
                normal[i_lookup, :] = normali
                centroid[i_lookup, :] = centroidi

        # apply nvector to the normal for places that the normal vector isn't used
        normal[~is_normal, :] = nvector[~is_normal, :]

        inan = np.isnan(mean_pressure)
        if np.any(inan):
            assert len(mean_pressure) == len(self.element_ids)
            eids_nan = self.element_ids[inan]
            raise RuntimeError(f'there are nan PLOAD4 pressures for eids={eids_nan}')
        assert len(area) == nelement, f'narea={len(area)}; nelement={nelement}'
        assert len(mean_pressure) == nelement, f'npressure={len(mean_pressure)}; nelement={nelement}'

        normal_norm = np.linalg.norm(normal)
        if np.any(np.isnan(normal_norm)):
            raise RuntimeError('there are nan normals', normal)


        centroid_norm = np.linalg.norm(centroid)
        if np.any(np.isnan(centroid_norm)):
            raise RuntimeError('there are nan centroid', centroid)
        assert centroid.shape == normal.shape

        return face_out, area, centroid, normal, mean_pressure

    def sum_forces_moments(self):
        area, centroid, normal, mean_pressure = self.area_centroid_normal_pressure()
        nelement = len(area)

        # global or default
        if self.coord_id.max() in {-1, 0} and self.coord_id.min() in {-1, 0}:
            # F = p*A
            pa = mean_pressure * area
            force = pa[:, np.newaxis] * normal
            moment = np.cross(centroid, force)
        else:
            ucoords = np.unique(self.coord_id)
            msg = f'coords={ucoords}'
            raise NotImplementedError(msg)

        #print('mean_pressure =', mean_pressure)
        #print('area =', area)
        #print('pa =', pa)
        #print('normal=', normal)
        force_moment = np.hstack([force, moment])
        assert force_moment.shape == (nelement, 6)
        #force_moment = np.zeros((nelement, 6), dtype='float64')
        #force_moment[:, :3] = force
        #force_moment[:, 3:] = moment
        return force_moment

def _get_ithru(nelement: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    nelementi = nelement.sum()
    is_thru = (nelement.max() > 1)

    ithru_load = np.arange(nelementi, dtype='int32')
    if is_thru:
        ithru_result_ = []
        for i, nelement_ in enumerate(nelement):
            ithru_result_.extend([i]*nelement_)
        ithru_result = np.array(ithru_result_, dtype='int32')
        #del ithru_result_
    else:
        ithru_result = ithru_load
    return ithru_load, ithru_result

def remove_nan_pressure(pressure: np.ndarray):
    nnodes = pressure.shape[1]
    for i in range(1, nnodes):
        inan = np.isnan(pressure[:, i])
        pressure[inan, i] = pressure[inan, 0]

def _solid_mean_pressure(face, pressure):
    nnodes_on_face = len(face)
    pi = pressure[:, :nnodes_on_face]
    #remove_nan_pressure(pi)
    mean_pressures = pi.mean(axis=1)
    return mean_pressures

CTETRA_FACE_MAPPER = {
    #(3, 1, 0),
    #(1, 2):
    #(2, 3): (1, 2, 4),
    #(1, 3): (1, 2, 4),
    #(1, 4): ,
    #(3, 2, 1),
    #(0, 2, 3),
    (1, 0): (0, 2, 3),
}


def get_solid_face_area(element_type: str, element: CTETRA | CHEXA | CPENTA | CPYRAM,
                        nids, xyz_cid0,
                        element_nodes,
                        g1: np.ndarray, g34: np.ndarray,
                        pressure: np.ndarray) -> list[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Returns
    -------
    face, area, centroid, normal, mean_pressure
    """
    # we're at least using some loads
    nnodes = element.base_nodes.shape[1]
    nloads = len(g1)

    area = np.full(nloads, np.nan, dtype=xyz_cid0.dtype)
    normal = np.full((nloads, 3), np.nan, dtype=xyz_cid0.dtype)
    centroid = np.full((nloads, 3), np.nan, dtype=xyz_cid0.dtype)

    iblank34 = (g34 == 0)
    i34 = ~iblank34
    all_ids = np.arange(nloads, dtype=element_nodes.dtype)
    ids_with_34 = all_ids[i34]
    ids_no_34 = all_ids[iblank34]
    log = element.model.log
    #log.debug(f'g1 = {g1}')
    #log.debug(f'g3/4 = {g34}')

    #ig1_list = []
    #ig34_list = []
    # both nodes are valid?
    #for enodes, g1i, g34i in zip(nodes[i34, :].tolist(), g1[i34], g34[i34]):
        #ig1i = enodes.index(g1i)
        #ig34i = enodes.index(g34i)
        #print(f'{element_type}: nnodes={nnodes}; ig1={ig1i}; ig3/4={ig34i}')
        ##card.map_node_index_to_face_number(ig1, ig34)
        #ig1_list.append(ig1i)
        #ig34_list.append(ig34i)
    #ig1 = np.array(ig1_list, dtype=nodes.dtype)
    #ig34 = np.array(ig34_list, dtype=nodes.dtype)


    face_out_list = []
    face_list = []
    #print(ig1)
    #print(ig34)
    if len(g1) == 0:
        area_list = []
        return area_list
    #print('nsum =', iblank34.sum())
    #from itertools import count

    # i1 and i34; CHEXA/CPYRAM/CPENTA/CTETRA only
    #face = np.full((nloads, 4), -1, dtype='int32')
    CPYRAM_FACE_MAPPER = {
        # quad bottom
        (0, 2): np.array([0, 1, 2, 3]),
        (1, 3): np.array([0, 1, 2, 3]),
        (2, 0): np.array([0, 1, 2, 3]),  # flipped
        (3, 1): np.array([0, 1, 2, 3]),

        # tri faces???
        #(0, 1) : np.array([0, 1, 4]),
        #(1, 2) : np.array([1, 2, 4]),
        #(2, 3) : np.array([2, 3, 4]),
        #(3, 0) : np.array([3, 0, 4]),
    }
    for i, enodes, enodes_list, g1i, g34i in zip(ids_with_34,
                                                 element_nodes[i34, :],
                                                 element_nodes[i34, :].tolist(),
                                                 g1[i34], g34[i34]):
        ig1i = enodes_list.index(g1i)
        ig34i = enodes_list.index(g34i)

        assert element_type in ['CTETRA', 'CHEXA', 'CPENTA', 'CPYRAM'], element_type
        #print(enodes_list, g1i)
        face_list = []
        if element_type == 'CHEXA':
            #For CHEXA, CPYRAM, or CPENTA quadrilateral faces, G3 is the
            #identification number of a grid point connected to a corner diagonally
            #opposite to G1. Required for quadrilateral faces of CHEXA,
            facei = CHEXA_FACE_MAPPER[(ig1i, ig34i)]
            #print(f'  face={facei}')
            #print('enodes =', enodes)
            enodes2 = enodes[facei]
            #print(f'  enodes2={enodes2}')

        elif element_type == 'CPYRAM':
            facei = CPYRAM_FACE_MAPPER[(ig1i, ig34i)]
            enodes2 = enodes[facei]
        elif element_type == 'CPENTA':
            facei = CPENTA_FACE_MAPPER[(ig1i, ig34i)]
            enodes2 = enodes[facei]
        elif element_type == 'CTETRA':
            #print('ig1=', g1i, ig1i)
            #
            #
            #
            #
            # g1 is irrelevant? - on the face
            # g4 not on the face
            # g1 loaded, g2 not loaded
            _ctetra_faces = {
                2: np.array([3, 1, 0], dtype='int32'),
                3: np.array([0, 1, 2], dtype='int32'),
                0: np.array([3, 2, 1], dtype='int32'),
                1: np.array([0, 2, 3], dtype='int32'),
            }
            for face_ in _ctetra_faces.values():
                if ig1i in face_ and ig34i not in face_:
                    found_face = face_
            #print((ig1i, ig34i), found_face)


            #face = CTETRA_FACE_MAPPER[(ig1i, ig34i)]
            face = _ctetra_faces[ig34i]
            facei = found_face
            del found_face
            #print(f'  face={facei}; type={type(face)}')
            #print(f'   enodes={enodes}; type={type(enodes)}')
            enodes2 = enodes[facei]
            #print(f'  enodes2={enodes2}')
        else:
            raise NotImplementedError(element_type)
        face_out_list.append(facei)
        face_list.append(enodes2)
        assert len(face_list) > 0, face_list
        face = np.array(face_list, dtype=element_nodes.dtype)
        #print('face =', face)
        #element_nodes = element.nodes[:, face]
        #print('element_nodes =', element_nodes)
        if element_type == 'CTETRA':
            areai, centroidi, normali = _solid_tri_area(nids, xyz_cid0, face)
        else:
            areai, centroidi, normali = _solid_quad_area(nids, xyz_cid0, face, g1, g34)
        #n1 = enodes[ig1i]
        #n1 = nodes[]
        assert len(areai) == 1, areai
        area[i] = areai[0]
        centroid[i, :] = centroidi
        normal[i, :] = normali

    for i, enodes, enodes_list, g1i, g34i in zip(ids_no_34,
                                                 element_nodes[iblank34, :],
                                                 element_nodes[iblank34, :].tolist(),
                                                 g1[iblank34],
                                                 g34[iblank34]):
        ig1 = enodes_list.index(g1i)
        #log.debug(f'{element_type}: nnodes={nnodes}; ig1={ig1}; g3/4={g34}')
        ig34 = -1
        #card.map_node_index_to_face_number(ig1, ig34)

        nids = [ig1, ig34]
        nids.sort()
        assert element_type in {'CPENTA'}, element_type
        if element_type == 'CPENTA':
            #if load.g34 is None:
                #face_acn = elem.get_face_area_centroid_normal(g1)
                #nface = 3
            #else:
                #face_acn = elem.get_face_area_centroid_normal(g1, load.g34_ref.nid)
                #nface = 4
            facei = CPENTA_FACE_MAPPER[(ig1, ig34)]
            #log.debug(f'  face={facei}')
        elif element_type == 'CHEXA':
            facei = CHEXA_FACE_MAPPER[(ig1, ig34)]
            #log.debug(f'  face={facei}')
        elif element_type == 'CTETRA':
            #log.debug('(ig1, ig34)=', (ig1, ig34))
            #
            #
            #
            #
            # g1 is irrelevant? - on the face
            # g4 not on the face
            # g1 loaded, g2 not loaded
            _ctetra_faces = (
                (3, 1, 0),
                (0, 1, 2),
                (3, 2, 1),
                (0, 2, 3),
            )
            for face in _ctetra_faces:
                if ig1 in face and ig34 not in face:
                    found_face = face
            #log.debug(f'(ig1={ig1} ig34={ig34} found_face={found_face}')

            face = CTETRA_FACE_MAPPER[(ig1, ig34)]
            facei = found_face
            del found_face
            #log.debug(f'  face={facei}')
        else:
            raise NotImplementedError(element)
        #print(enodes, type(enodes))
        #print(facei, type(facei))
        enodes2 = enodes[facei]
        #print(enodes2)
        face_list.append(enodes2)
        face_out_list.append(facei)

        assert len(facei) == 3, facei
        areai = 1.
        centroidi = [0., 0., 0.]
        normali = [0., 0., 1.]
        #areai, centroidi, normali = _tri_area(nids, xyz_cid0, face)
        area[i] = areai
        centroid[i, :] = centroidi
        normal[i, :] = normali

        #print('area =', area)
        del facei
    assert len(face_list) > 0, face_list

    face = np.array(face_list)
    #log.debug(f'face = {face}')

    #if element_type == 'CHEXA':
        #face = np.array(face_list)
        #print(face)
        #n1 = face[:, 0]
        #n2 = face[:, 1]
        #n3 = face[:, 2]
        #n4 = face[:, 3]
        #crossi = np.cross(n3-n1, n4-n2)
    #elif element_type == 'CTETRA':
        #face = np.array(face_list)
        #print(face)
        #n1 = face[:, 0]
        #n2 = face[:, 1]
        #n3 = face[:, 2]
        #crossi = np.cross(n2-n1, n3-n1)
    #elif element_type == 'CTETRA':
        #face = np.array(face_list)
        #print(face)
        #n1 = face[:, 0]
        #n2 = face[:, 1]
        #n3 = face[:, 2]
        #crossi = np.cross(n2-n1, n3-n1)
    #else:
        #raise NotImplementedError(element)
    #print(crossi.shape)
    #area = np.linalg.norm(crossi, axis=0)
    #assert len(area) == len(n1)

    mean_pressure = _solid_mean_pressure(face, pressure)
    #mean_pressure_list.extend(mean_pressures)
    #n1 = face
    if np.any(np.isnan(area)):
        raise RuntimeError(f'there is nan area; area={area}')
    if np.any(np.isnan(centroid)):
        raise RuntimeError(f'there is nan centroid; centroid={centroid}')
    if np.any(np.isnan(normal)):
        raise RuntimeError(f'there is nan normal; normal={normal}')
    if np.any(np.isnan(mean_pressure)):
        raise RuntimeError(f'there is nan pressure; mean_pressure={mean_pressure}')

    face_out = np.array(face_out_list)
    assert face_out.max() < 8, face_out
    return face_out, area, centroid, normal, mean_pressure


def _solid_tri_area(nids: np.ndarray, xyz_cid0: np.ndarray,
                    face: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    iface = np.searchsorted(nids, face)
    in1 = iface[:, 0]
    in2 = iface[:, 1]
    in3 = iface[:, 2]
    nelements = len(in1)

    n1 = xyz_cid0[in1, :]
    n2 = xyz_cid0[in2, :]
    n3 = xyz_cid0[in3, :]
    centroid = (n1 + n2 + n3) / 3.
    crossi = np.cross(n2-n1, n3-n1)

    norm = np.linalg.norm(crossi, axis=1)
    normal = crossi / norm[:, np.newaxis]
    area = 0.5 * norm
    assert len(area) == nelements, f'len(area)={len(area)}; nelmements={nelements}'
    assert normal.shape == (nelements, 3), normal.shape
    return area, centroid, normal

def _solid_quad_area(nids: np.ndarray,
                     xyz_cid0: np.ndarray,
                     face: np.ndarray,
                     g1, g34) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    iface = np.searchsorted(nids, face)
    in1 = iface[:, 0]
    in2 = iface[:, 1]
    in3 = iface[:, 2]
    in4 = iface[:, 3]
    xyz1 = xyz_cid0[in1, :]
    xyz2 = xyz_cid0[in2, :]
    xyz3 = xyz_cid0[in3, :]
    xyz4 = xyz_cid0[in4, :]
    centroid = (xyz1 + xyz2 + xyz3 + xyz4) / 4.

    # CPENTA
    #[3, 4, 1, 0]
    #a = p1 - p3
    #b = p2 - p4
    #a = array([-1.,  0.,  2.])
    #b = array([1., 0., 2.])
    #p1 = array([0., 0., 2.])
    #p2 = array([1., 0., 2.])
    #p3 = array([1., 0., 0.])
    #p4 = array([0., 0., 0.])

    # new
    #face = [0, 1, 4, 3]
    a = xyz3 - xyz1
    b = xyz4 - xyz2

    # per CPENTA - backwards face
    #a = n1 - n3
    #b = n2 - n4
    crossi = np.cross(a, b)
    norm = np.linalg.norm(crossi, axis=1)
    normal = crossi / norm[:, np.newaxis]
    area = 0.5 * norm
    assert len(area) == len(xyz1)
    return area, centroid, normal


class PLOADX1(Load):
    """
    Pressure Load on Axisymmetric Element

    +---------+-----+-----+----+----+----+----+-------+
    |    1    |  2  |  3  |  4 |  5 |  6 |  7 |   8   |
    +=========+=====+=====+====+====+====+====+=======+
    | PLOADX1 | SID | EID | PA | PB | GA | GB | THETA |
    +---------+-----+-----+----+----+----+----+-------+
    """
    _id_name = 'load_id'

    @Load.clear_check
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.load_id = np.array([], dtype='int32')
        self.element_id = np.array([], dtype='int32')
        self.surface_traction = np.zeros((0, 2), dtype=fdtype)
        self.nodes = np.zeros((0, 2), dtype='int32')
        self.theta = np.array([], dtype=fdtype)

    def add(self, sid: int, eid: int, pa: float, pb: float,
            ga: int, gb: int, theta: float=0.0,
            comment: str='') -> int:
        if pb is None:
            pb = pa
        self.cards.append((sid, eid, pa, pb, ga, gb, theta, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        sid = integer(card, 1, 'sid')
        eid = integer(card, 2, 'eid')
        pa = double(card, 3, 'pa')
        pb = double_or_blank(card, 4, 'pb', default=pa)
        ga = integer(card, 5, 'ga')
        gb = integer(card, 6, 'gb')
        theta = double_or_blank(card, 7, 'theta', default=0.0)
        assert len(card) <= 8, f'len(PLOADX1 card) = {len(card):d}\ncard={card}'
        self.cards.append((sid, eid, pa, pb, ga, gb, theta, comment))
        self.n += 1
        return self.n - 1

    @Load.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        idtype = self.model.idtype
        load_id = np.zeros(ncards, dtype='int32')
        element_id = np.zeros(ncards, dtype=idtype)
        surface_traction = np.zeros((ncards, 2), dtype=fdtype)
        nodes = np.zeros((ncards, 2), dtype=idtype)
        theta = np.zeros(ncards, dtype=fdtype)
        for icard, card in enumerate(self.cards):
            (sid, eid, pai, pbi, gai, gbi, thetai, comment) = card
            load_id[icard] = sid
            element_id[icard] = eid
            surface_traction[icard, :] = [pai, pbi]
            nodes[icard, :] = [gai, gbi]
            theta[icard] = thetai
        self._save(load_id, element_id, nodes, surface_traction, theta)
        self.cards = []

    def _save(self, load_id, element_id, nodes, surface_traction, theta):
        nodes = np.asarray(nodes)
        surface_traction = np.asarray(surface_traction)
        if len(self.load_id) != 0:
            load_id = np.hstack([self.load_id, load_id])
            element_id = np.hstack([self.element_id, element_id])
            surface_traction = np.vstack([self.surface_traction, surface_traction])
            nodes = np.vstack([self.nodes, nodes])
            theta = np.hstack([self.theta, theta])
        self.load_id = load_id
        self.element_id = element_id
        self.surface_traction = surface_traction
        self.nodes = nodes
        self.theta = theta
        self.n = len(load_id)


    def __apply_slice__(self, load: PLOADX1, i: np.ndarray) -> None:
        load.n = len(i)
        load.load_id = self.load_id[i]
        load.element_id = self.element_id[i]
        load.surface_traction = self.surface_traction[i, :]
        load.nodes = self.nodes[i, :]
        load.theta = self.theta[i]

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        used_dict['element_id'].append(self.element_id)
        used_dict['node_id'].append(self.nodes.ravel())

    def equivalence_nodes(self, nid_old_to_new: dict[int, int]) -> None:
        """helper for bdf_equivalence_nodes"""
        nodes = self.nodes.ravel()
        for i, nid1 in enumerate(nodes):
            nid2 = nid_old_to_new.get(nid1, nid1)
            nodes[i] = nid2

    def geom_check(self, missing: dict[str, np.ndarray]):
        nid = self.model.grid.node_id
        geom_check(self, missing, node=(nid, self.nodes.ravel()))

    @property
    def max_id(self) -> int:
        return max(self.load_id.max(), self.element_id.max(),
                   self.nodes.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        for load_id, eid, (pa, pb), (ga, gb), theta in zip(
                self.load_id, self.element_id, self.surface_traction,
                self.nodes, self.theta):
            list_fields = ['PLOADX1', load_id, eid, pa, pb, ga, gb, theta]
            bdf_file.write(print_card(list_fields))
