from __future__ import annotations
from itertools import zip_longest
from typing import Any, TYPE_CHECKING
import numpy as np
#from pyNastran.utils.numpy_utils import integer_types
from pyNastran.bdf.bdf_interface.assign_type import (
    integer, double, string, # blank,
    integer_or_blank, double_or_blank, # string_or_blank,
    #integer_double_or_blank,
    #fields,
)
#from pyNastran.bdf.cards.elements.bars import set_blank_if_default

from pyNastran.bdfv.cards.base_card import (
    Element, Property, parse_check, save_ifile_comment)
from pyNastran.bdfv.cards.write_utils import (
    array_str, array_default_int, get_print_card_size,
    array_int_8_ascii, array_int_16_ascii,
    array_float_8_ascii, array_float_16_ascii)
from pyNastran.bdfv.bdf_interface.geom_check import geom_check

#from .rod import line_length, line_centroid, line_centroid_with_spoints
#from .utils import get_mass_from_property

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.bdf_interface.bdf_card import BDFCard
    from pyNastran.bdfv.bdf import BDF
    from pyNastran.bdfv.types import TextIOLike


class CFAST(Element):
    _skip_equal_check = ['allowed_properties']
    @Element.clear_check
    def clear(self) -> None:
        self.element_id = np.array([], dtype='int32')
        self.property_id = np.array([], dtype='int32')
        self.nodes = np.zeros((0, 2), dtype='int32')
        self.fast_type = np.array([], dtype='int32')
        self.ids = np.zeros((0, 2), dtype='int32')
        self.fastener_node = np.array([], dtype='int32')
        self.fastener_xyz = np.zeros((0, 3), dtype=self.model.fdtype)

    def add(self, eid: int, pid: int, fast_type: str,
            ids: list[int],
            gs=None, ga=None, gb=None,
            xs=None, ys=None, zs=None,
            ifile: int=0, comment: str='') -> int:
        """Creates a CFAST card"""
        ga = 0 if ga is None else ga
        gb = 0 if gb is None else gb
        gs = 0 if gs is None else gs
        self.cards.append((eid, pid, fast_type, ids, [ga, gb], gs, [xs, ys, zs], ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """
        Adds a CFAST card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        eid = integer(card, 1, 'eid')
        pid = integer_or_blank(card, 2, 'pid', default=eid)
        fast_type = string(card, 3, 'Type')
        ida = integer(card, 4, 'ida')
        idb = integer(card, 5, 'idb')
        gs = integer_or_blank(card, 6, 'gs', default=0)
        ga = integer_or_blank(card, 7, 'ga', default=0)
        gb = integer_or_blank(card, 8, 'gb', default=0)
        xs = double_or_blank(card, 9, 'xs')
        ys = double_or_blank(card, 10, 'ys')
        zs = double_or_blank(card, 11, 'zs')
        assert len(card) <= 12, f'len(CFAST card) = {len(card):d}\ncard={card}'

        #if self.fast_type not in ['PROP', 'ELEM']:
            #msg = f'CFAST; eid={self.eid} Type={self.Type!r} must be in [PROP, ELEM]'
            #raise TypeError(msg)

        #gab_is_none = self.ga is None or self.gb is None
        #xyz_is_none = self.xs is None or self.ys is None or self.zs is None
        #if self.gs is None and gab_is_none and xyz_is_none:
            #msg = ('CFAST; eid=%s; gs=%s is not an integer or\n'
                   #'              [ga=%s, gb=%s] are not integers or \n'
                   #'              [xs=%s, ys=%s, zs=%s] are not floats' % (
                       #self.eid, self.gs, self.ga, self.gb, self.xs, self.ys, self.zs))
            #raise ValueError(msg)
        #if self.Type=='PROP': # PSHELL/PCOMP  ida & idb
        #return CFAST(eid, pid, Type, ida, idb, gs=gs, ga=ga, gb=gb,
                     #xs=xs, ys=ys, zs=zs, comment=comment)
        self.cards.append((eid, pid, fast_type, [ida, idb],
                           [ga, gb], gs, [xs, ys, zs], ifile, comment))
        self.n += 1
        return self.n - 1

    @Element.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        element_id = np.zeros(ncards, dtype=idtype)
        property_id = np.zeros(ncards, dtype=idtype)

        # If both GA and GB are specified, they must lie on or at least
        # have projections onto surface patches A and B respectively.
        # If GA and GB are both specified, GS is ignored. By default,
        # the locations of user specified GA and GB will not be changed.
        # If the user specifies "SWLDPRM, MOVGAB, 1,", then the locations
        # will be corrected so that they lie on the surface patches A and
        # B within machine precision. The length of the fastener is the
        # final distance between GA and GB. If the length is zero, the
        # normal to patch A is used to define the axis of the fastener.
        nodes = np.zeros((ncards, 2), dtype=idtype)

        fast_type = np.zeros(ncards, dtype='|U4')
        ids = np.zeros((ncards, 2), dtype=idtype)
        fastener_node = np.zeros(ncards, dtype=idtype)
        fastener_xyz = np.zeros((ncards, 3), dtype=self.model.fdtype)
        for icard, card in enumerate(self.cards):
            (eid, pid, fast_typei, idsi, nodesi, gs, xyz, ifilei, comment) = card
            ifile[icard] = ifilei
            element_id[icard] = eid
            property_id[icard] = pid
            nodes[icard, :] = nodesi
            fast_type[icard] = fast_typei
            ids[icard, :] = idsi
            fastener_node[icard] = gs
            fastener_xyz[icard, :] = xyz
        self._save(element_id, property_id, nodes, fast_type, ids, fastener_node, fastener_xyz)
        self.cards = []

    def _save(self, element_id, property_id, nodes, fast_type, ids, fastener_node, fastener_xyz,
              ifile=None, comment=None):
        ncards = len(element_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        save_ifile_comment(self, ifile, comment)
        self.element_id = element_id
        self.property_id = property_id
        self.nodes = nodes
        self.fast_type = fast_type
        self.ids = ids
        self.fastener_node = fastener_node
        self.fastener_xyz = fastener_xyz

    def __apply_slice__(self, elem: CFAST, i: np.ndarray) -> None:
        self._slice_comment(elem, i)
        elem.ifile = self.ifile[i]
        elem.element_id = self.element_id[i]
        elem.property_id = self.property_id[i]
        elem.nodes = self.nodes[i, :]
        elem.fast_type = self.fast_type[i]
        elem.ids = self.ids[i, :]
        elem.fastener_node = self.fastener_node[i]
        elem.fastener_xyz = self.fastener_xyz[i, :]
        elem.n = len(i)

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        used_dict['property_id'].append(self.property_id)
        used_dict['node_id'].append(self.nodes.ravel())
        used_dict['node_id'].append(self.fastener_node)

    def geom_check(self, missing: dict[str, np.ndarray]):
        nid = self.model.grid.node_id
        pids = self.model.pfast.property_id
        geom_check(self,
                   missing,
                   node=(nid, self.nodes),
                   property_id=(pids, self.property_id))

    def set_from_op2(self, element_id, property_id, gs, elem_grid_flag, nodes):
        assert element_id.min() > 0, element_id
        assert property_id.min() > 0, property_id
        #assert nodes.min() > 0, nodes
        ncards = len(element_id)

        self.ifile = np.zeros(ncards, dtype='int32')
        self.element_id = element_id
        self.property_id = property_id
        self.nodes = nodes
        self.fast_type = elem_grid_flag

        self.ids = np.zeros((ncards, 2), dtype='int32')
        self.fastener_node = gs
        self.fastener_xyz = np.zeros((ncards, 3), dtype=self.model.fdtype)
        self.n = ncards

    @property
    def max_id(self) -> int:
        return max(self.element_id.max(), self.property_id.max(),
                   self.nodes.max(), self.fastener_node.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        n = len(self.element_id)
        if n == 0:
            return
        max_id = max(self.max_id, int(self.ids.max()))
        print_card, size = get_print_card_size(size, max_id)

        no_xyz = bool(np.all(np.isnan(self.fastener_xyz)))
        all_xyz = bool(np.all(~np.isnan(self.fastener_xyz)))
        if no_xyz or all_xyz:
            chunk = 65_536
            if size == 8:
                if no_xyz:
                    # 'CFAST   '(8)+eid(8)+pid(8)+type(8)+ida(8)+idb(8)+gs(8)+ga(8)+gb(8)+'\n'(1) = 73
                    line_buf = np.full((min(n, chunk), 73), 32, dtype=np.uint8)
                    line_buf[:, 0:5] = np.frombuffer(b'CFAST', dtype=np.uint8)
                    line_buf[:, 72] = 10
                else:
                    # Line 1 (73) + Line 2: '        '(8)+xs(8)+ys(8)+zs(8)+'\n'(1) = 33 -> 106
                    line_buf = np.full((min(n, chunk), 106), 32, dtype=np.uint8)
                    line_buf[:, 0:5] = np.frombuffer(b'CFAST', dtype=np.uint8)
                    line_buf[:, 72] = 10
                    line_buf[:, 105] = 10
                for i0 in range(0, n, chunk):
                    i1 = min(i0 + chunk, n)
                    m = i1 - i0
                    lb = line_buf[:m]
                    lb[:, 8:16] = array_int_8_ascii(self.element_id[i0:i1])
                    lb[:, 16:24] = array_int_8_ascii(self.property_id[i0:i1])
                    ft = np.char.rjust(self.fast_type[i0:i1], 8).astype('S8').view(np.uint8).reshape(m, 8)
                    lb[:, 24:32] = np.where(ft == 0, 32, ft)
                    lb[:, 32:48] = array_int_8_ascii(self.ids[i0:i1].ravel()).reshape(m, 16)
                    lb[:, 48:56] = array_int_8_ascii(self.fastener_node[i0:i1], default=0)
                    lb[:, 56:72] = array_int_8_ascii(self.nodes[i0:i1].ravel(), default=0).reshape(m, 16)
                    if not no_xyz:
                        lb[:, 81:105] = array_float_8_ascii(self.fastener_xyz[i0:i1]).reshape(m, 24)
                    bdf_file.write(lb.tobytes().decode('ascii'))
            else:
                if no_xyz:
                    # Line 1: 'CFAST*  '(8)+eid(16)+pid(16)+type(16)+ida(16)+'\n'(1) = 73
                    # Line 2: '*       '(8)+idb(16)+gs(16)+ga(16)+gb(16)+'\n'(1) = 73 -> 146
                    line_buf = np.full((min(n, chunk), 146), 32, dtype=np.uint8)
                    line_buf[:, 0:6] = np.frombuffer(b'CFAST*', dtype=np.uint8)
                    line_buf[:, 72] = 10
                    line_buf[:, 73] = 42  # '*'
                    line_buf[:, 145] = 10
                else:
                    # Line 1 (73) + Line 2 (73) + Line 3: '*       '(8)+xs(16)+ys(16)+zs(16)+'\n'(1) (57) + Line 4: '*\n' (2) = 205
                    line_buf = np.full((min(n, chunk), 205), 32, dtype=np.uint8)
                    line_buf[:, 0:6] = np.frombuffer(b'CFAST*', dtype=np.uint8)
                    line_buf[:, 72] = 10
                    line_buf[:, 73] = 42  # '*'
                    line_buf[:, 145] = 10
                    line_buf[:, 146] = 42  # '*'
                    line_buf[:, 202] = 10
                    line_buf[:, 203] = 42  # '*'
                    line_buf[:, 204] = 10
                for i0 in range(0, n, chunk):
                    i1 = min(i0 + chunk, n)
                    m = i1 - i0
                    lb = line_buf[:m]
                    lb[:, 8:24] = array_int_16_ascii(self.element_id[i0:i1])
                    lb[:, 24:40] = array_int_16_ascii(self.property_id[i0:i1])
                    ft = np.char.rjust(self.fast_type[i0:i1], 16).astype('S16').view(np.uint8).reshape(m, 16)
                    lb[:, 40:56] = np.where(ft == 0, 32, ft)
                    lb[:, 56:72] = array_int_16_ascii(self.ids[i0:i1, 0])
                    lb[:, 81:97] = array_int_16_ascii(self.ids[i0:i1, 1])
                    lb[:, 97:113] = array_int_16_ascii(self.fastener_node[i0:i1], default=0)
                    lb[:, 113:145] = array_int_16_ascii(self.nodes[i0:i1].ravel(), default=0).reshape(m, 32)
                    if not no_xyz:
                        lb[:, 154:202] = array_float_16_ascii(
                            self.fastener_xyz[i0:i1], is_double=is_double).reshape(m, 48)
                    bdf_file.write(lb.tobytes().decode('ascii'))
            return

        element_ids = array_str(self.element_id, size=size)
        property_ids = array_str(self.property_id, size=size)
        gab_nodes = array_default_int(self.nodes, default=0, size=size)
        fastener_node = array_default_int(self.fastener_node, default=0, size=size)
        for eid, pid, fast_type, (ida, idb), (ga, gb), gs, (xs, ys, zs) in zip_longest(
                element_ids, property_ids, self.fast_type, self.ids,
                gab_nodes, fastener_node, self.fastener_xyz):

            xs = None if np.isnan(xs) else xs
            ys = None if np.isnan(ys) else ys
            zs = None if np.isnan(zs) else zs
            list_fields = ['CFAST', eid, pid, fast_type, ida, idb,
                           gs, ga, gb, xs, ys, zs]
            bdf_file.write(print_card(list_fields))
        return

    @property
    def allowed_properties(self):
        return [prop for prop in [self.model.pbush]
                if prop.n > 0]

    def length(self) -> np.ndarray:
        self.model.log.warning('CFAST length is not supported')
        length = np.zeros(len(self.element_id), dtype=self.model.fdtype)
        return length


class PFAST(Property):
    """
    +------+-----+-----+------+-------+---------+--------+--------+-----+
    |   1  |  2  |  3  |   4  |   5   |    6    |    7   |    8   |  9  |
    +======+=====+=====+======+=======+=========+========+========+=====+
    |PFAST | PID |  D  | MCID | MFLAG |   KT1   |   KT2  |   KT3  | KR1 |
    +------+-----+-----+------+-------+---------+--------+--------+-----+
    |      | KR2 | KR3 | MASS |   GE  |         |        |        |     |
    +------+-----+-----+------+-------+---------+--------+--------+-----+
    |PFAST |  7  | 1.1 | 70   |       | 100000. | 46000. | 12300. |     |
    +------+-----+-----+------+-------+---------+--------+--------+-----+
    """
    @Property.clear_check
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.property_id = np.array([], dtype='int32')
        self.diameter = np.array([], dtype=fdtype)
        self.kt = np.zeros((0, 3), dtype=fdtype)
        self.kr = np.zeros((0, 3), dtype=fdtype)
        self._mass = np.array([], dtype=fdtype)
        self.ge = np.array([], dtype=fdtype)
        self.mflag = np.array([], dtype='int32')
        self.coord_id = np.array([], dtype='int32')

    def add(self, pid: int, d: int,
            kt1: float, kt2: float, kt3: float,
            mcid: int=-1, mflag: int=0,
            kr1: float=0., kr2: float=0., kr3: float=0.,
            mass: float=0., ge: float=0.,
            ifile: int=0, comment: str='') -> int:
        """
        Creates a PFAST card

        Parameters
        ----------
        pid : int
            property id
        d : int
            diameter of the fastener
        kt1, kt2, kt3 : float
            stiffness values in directions 1-3
        mcid : int; default=-1
            specifies the element stiffness coordinate system
        mflag : int; default=0
            0-absolute; 1-relative
        kr1, kr2, kr3 : float; default=0.0
            rotational stiffness values in directions 1-3
        mass : float; default=0.0
            lumped mass of the fastener
        ge : float; default=0.0
            structural damping
        comment : str; default=''
            a comment for the card

        """
        self.cards.append((pid, d,
                           kt1, kt2, kt3,
                           kr1, kr2, kr3,
                           mass, ge,
                           mcid, mflag, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """
        Adds a PFAST card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        pid = integer(card, 1, 'pid')
        d = double(card, 2, 'd')
        mcid = integer_or_blank(card, 3, 'mcid', default=-1)
        mflag = integer_or_blank(card, 4, 'mflag', default=0)

        kt1 = double(card, 5, 'kt1')
        kt2 = double(card, 6, 'kt2')
        kt3 = double(card, 7, 'kt3')

        kr1 = double_or_blank(card, 8, 'kr1', default=0.0)
        kr2 = double_or_blank(card, 9, 'kr2', default=0.0)
        kr3 = double_or_blank(card, 10, 'kr3', default=0.0)
        mass = double_or_blank(card, 11, 'mass', default=0.0)
        ge = double_or_blank(card, 12, 'ge', default=0.0)
        assert len(card) <= 13, f'len(PFAST card) = {len(card):d}\ncard={card}'
        #return PFAST(pid, d, kt1, kt2, kt3, mcid=mcid, mflag=mflag,
                     #kr1=kr1, kr2=kr2, kr3=kr3, mass=mass, ge=ge,
                     #comment=comment)
        self.cards.append((pid, d,
                           kt1, kt2, kt3,
                           kr1, kr2, kr3,
                           mass, ge,
                           mcid, mflag, ifile, comment))
        self.n += 1
        return self.n - 1

    @Property.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        ifile = np.zeros(ncards, dtype='int32')
        property_id = np.zeros(ncards, dtype='int32')
        diameter = np.zeros(ncards, dtype=fdtype)
        kt = np.zeros((ncards, 3), dtype=fdtype)
        kr = np.zeros((ncards, 3), dtype=fdtype)
        mass = np.zeros(ncards, dtype=fdtype)
        ge = np.zeros(ncards, dtype=fdtype)
        mflag = np.zeros(ncards, dtype='int32')
        coord_id = np.zeros(ncards, dtype='int32')

        for icard, card in enumerate(self.cards):
            (pid, d, kt1, kt2, kt3, kr1, kr2, kr3,
             massi, gei, mcid, mflagi, ifilei, commenti) = card
            ifile[icard] = ifilei
            property_id[icard] = pid
            diameter[icard] = d
            coord_id[icard] = mcid
            mflag[icard] = mflagi
            kt[icard, :] = [kt1, kt2, kt3]
            kr[icard, :] = [kr1, kr2, kr3]
            mass[icard] = massi
            ge[icard] = gei
        self._save(property_id, diameter, kt, kr, mass, coord_id, mflag, ge,
                   ifile=ifile)
        self.sort()
        self.cards = []

    def _save(self, property_id, diameter, kt, kr, mass, coord_id, mflag, ge,
              ifile=None, comment=None):
        ncards = len(property_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        save_ifile_comment(self, ifile, comment)
        self.property_id = property_id
        self.diameter = diameter
        self.kt = kt
        self.kr = kr
        self._mass = mass
        self.coord_id = coord_id
        self.mflag = mflag
        self.ge = ge
        self.n = len(ifile)

    def __apply_slice__(self, prop: PFAST, i: np.ndarray) -> None:
        self._slice_comment(prop, i)
        prop.ifile = self.ifile[i]
        prop.property_id = self.property_id[i]
        prop.diameter = self.diameter[i]
        prop.kt = self.kt[i]
        prop.kr = self.kr[i]
        prop._mass = self._mass[i]
        prop.coord_id = self.coord_id[i]
        prop.mflag = self.mflag[i]
        prop.ge = self.ge[i]
        prop.n = len(i)

    def convert(self, xyz_scale: float=1.0, mass_scale: float=1.0,
                linear_stiffness_scale: float=1.0,
                rotational_stiffness_scale: float=1.0, **kwargs) -> None:
        self.diameter *= xyz_scale
        self.kt *= linear_stiffness_scale
        self.kr *= rotational_stiffness_scale
        self._mass *= mass_scale

    def set_used(self, used_dict: dict[str, np.ndarray]) -> None:
        used_dict['coord_id'].append(self.coord_id)

    def geom_check(self, missing: dict[str, np.ndarray]):
        cid = self.model.coord.coord_id
        geom_check(self,
                   missing,
                   coord=(cid, self.coord_id))

    @property
    def max_id(self) -> int:
        return max(self.property_id.max(), self.coord_id.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)

        for pid, diameter, (kt1, kt2, kt3), (kr1, kr2, kr3), mcid, mflag, mass, ge in zip_longest(
                self.property_id, self.diameter, self.kt, self.kr,
                self.coord_id, self.mflag, self._mass, self.ge):

            #mass = None if mass == 0. else mass
            list_fields = ['PFAST', pid, diameter, mcid, mflag, kt1,
                           kt2, kt3, kr1, kr2, kr3, mass,
                           ge]
            bdf_file.write(print_card(list_fields))
        return

    # # @property
    # # def all_materials(self) -> list[Any]:
    # #     return [self.model.mat1]
    #
    # @property
    # def allowed_materials(self) -> list[Any]:
    #     all_materials = self.all_materials
    #     materials = [mat for mat in all_materials if mat.n > 0]
    #     assert len(materials) > 0, f'{self.type}: all_allowed_materials={all_materials}\nall_materials={self.model.material_cards}'
    #     return materials

    def mass(self) -> np.ndarray:
        mass = self._mass
        return mass
