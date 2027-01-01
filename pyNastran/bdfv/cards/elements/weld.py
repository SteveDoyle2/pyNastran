from __future__ import annotations
from itertools import zip_longest
from typing import Any, TYPE_CHECKING
import numpy as np

from pyNastran.bdf.bdf_interface.assign_type import (
    integer, double, string,
    integer_or_blank, double_or_blank, string_or_blank,
)
from pyNastran.bdfv.cards.base_card import (
    Element, Property, parse_check, save_ifile_comment)
from pyNastran.bdfv.cards.write_utils import (
    array_str, array_default_int, array_float, array_float_nan,
    get_print_card_size)
from pyNastran.bdfv.bdf_interface.geom_check import geom_check
from pyNastran.bdfv.utils import hstack_msg

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.bdf_interface.bdf_card import BDFCard
    from pyNastran.bdfv.bdf import BDF
    from pyNastran.bdfv.types import TextIOLike


class CWELD(Element):
    """
    Weld Element Connection (ELEMID, ELPAT, PARTPAT, ALIGN formats)

    ELEMID format:
    +-------+------+------+-----+---------+-----+-----+-----+------+
    |   1   |  2   |  3   |  4  |    5    |  6  |  7  |  8  |  9   |
    +=======+======+======+=====+=========+=====+=====+=====+======+
    | CWELD | EWID | PWID | GS  | ELEMID  | GA  | GB  |     | MCID |
    +-------+------+------+-----+---------+-----+-----+-----+------+
    |       |SHIDA |SHIDB |     |         |     |     |     |      |
    +-------+------+------+-----+---------+-----+-----+-----+------+

    ELPAT / PARTPAT format:
    +-------+------+------+-----+---------+-----+-----+-----+------+
    | CWELD | EWID | PWID | GS  | ELPAT   | GA  | GB  |     | MCID |
    +-------+------+------+-----+---------+-----+-----+-----+------+
    |       |SHIDA |SHIDB |     |         |     |     |     |      |
    +-------+------+------+-----+---------+-----+-----+-----+------+
    |       |  XS  |  YS  | ZS  |         |     |     |     |      |
    +-------+------+------+-----+---------+-----+-----+-----+------+

    ALIGN format:
    +-------+------+------+-----+---------+-----+-----+-----+------+
    | CWELD | EWID | PWID | GS  | ALIGN   | GA  | GB  |     | MCID |
    +-------+------+------+-----+---------+-----+-----+-----+------+
    """
    _skip_equal_check = ['allowed_properties', 'all_properties']

    @Element.clear_check
    def clear(self) -> None:
        self.element_id = np.array([], dtype='int32')
        self.property_id = np.array([], dtype='int32')
        self.gs = np.array([], dtype='int32')
        self.connect_type = np.array([], dtype='|U7')
        self.nodes = np.zeros((0, 2), dtype='int32')
        self.mcid = np.array([], dtype='int32')
        self.ids = np.zeros((0, 2), dtype='int32')
        self.xyz = np.zeros((0, 3), dtype=self.model.fdtype)

    def add(self, eid: int, pid: int | None, gs: int | None,
            connect_type: str, ga: int | None=None, gb: int | None=None,
            mcid: int=-1,
            shida: int | None=None, shidb: int | None=None,
            pida: int | None=None, pidb: int | None=None,
            x: list[float] | np.ndarray | None=None,
            ifile: int=0, comment: str='') -> int:
        """Creates a CWELD card"""
        assert connect_type in ('ELEMID', 'ELPAT', 'PARTPAT', 'ALIGN'), (
            f'CWELD eid={eid}: unsupported connect_type={connect_type!r}')
        pidi = eid if pid is None else int(pid)
        gsi = 0 if gs is None else int(gs)
        gai = 0 if ga is None else int(ga)
        gbi = 0 if gb is None else int(gb)
        mcidi = -1 if mcid is None else int(mcid)
        if connect_type == 'PARTPAT':
            ida = 0 if pida is None else int(pida)
            idb = 0 if pidb is None else int(pidb)
        else:
            ida = 0 if shida is None else int(shida)
            idb = 0 if shidb is None else int(shidb)
        if x is None:
            xyzi = [np.nan, np.nan, np.nan]
        else:
            xyzi = [float(x[0]), float(x[1]), float(x[2])]
        self.cards.append((eid, pidi, gsi, connect_type, [gai, gbi], mcidi,
                           [ida, idb], xyzi, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """Adds a CWELD card from ``BDF.add_card(...)``"""
        eid = integer(card, 1, 'eid')
        pid = integer_or_blank(card, 2, 'pid', default=eid)
        gs = integer_or_blank(card, 3, 'gs', default=0)
        connect_type = string(card, 4, 'connect_type')
        ga = integer_or_blank(card, 5, 'ga', default=0)
        gb = integer_or_blank(card, 6, 'gb', default=0)
        mcid = integer_or_blank(card, 8, 'mcid', default=-1)
        ida = integer_or_blank(card, 9, 'shida/pida', default=0)
        idb = integer_or_blank(card, 10, 'shidb/pidb', default=0)

        if connect_type == 'ELEMID':
            xyz = [np.nan, np.nan, np.nan]
            assert len(card) <= 11, f'len(CWELD ELEMID card) = {len(card):d}\ncard={card}'
        elif connect_type in ('ELPAT', 'PARTPAT'):
            if len(card) > 17:
                xyz = [
                    double_or_blank(card, 17, 'xs', default=0.0),
                    double_or_blank(card, 18, 'ys', default=0.0),
                    double_or_blank(card, 19, 'zs', default=0.0),
                ]
            else:
                xyz = [np.nan, np.nan, np.nan]
            assert len(card) <= 20, f'len(CWELD {connect_type} card) = {len(card):d}\ncard={card}'
        elif connect_type == 'ALIGN':
            xyz = [np.nan, np.nan, np.nan]
            assert len(card) <= 9, f'len(CWELD ALIGN card) = {len(card):d}\ncard={card}'
        else:
            raise NotImplementedError(f'CWELD eid={eid}: connect_type={connect_type!r} is not supported')

        self.cards.append((eid, pid, gs, connect_type, [ga, gb], mcid,
                           [ida, idb], xyz, ifile, comment))
        self.n += 1
        return self.n - 1

    @Element.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        element_id = np.zeros(ncards, dtype=idtype)
        property_id = np.zeros(ncards, dtype=idtype)
        gs = np.zeros(ncards, dtype=idtype)
        connect_type = np.zeros(ncards, dtype='|U7')
        nodes = np.zeros((ncards, 2), dtype=idtype)
        mcid = np.full(ncards, -1, dtype=idtype)
        ids = np.zeros((ncards, 2), dtype=idtype)
        xyz = np.full((ncards, 3), np.nan, dtype=self.model.fdtype)
        comment = {}

        for icard, card in enumerate(self.cards):
            (eid, pid, gsi, ctype, gab, mcidi, idab, xyzi, ifilei, commenti) = card
            ifile[icard] = ifilei
            element_id[icard] = eid
            property_id[icard] = pid
            gs[icard] = gsi
            connect_type[icard] = ctype
            nodes[icard, :] = gab
            mcid[icard] = mcidi
            ids[icard, :] = idab
            xyz[icard, :] = xyzi
            if commenti:
                comment[eid] = commenti

        self._save(element_id, property_id, gs, connect_type, nodes, mcid, ids, xyz,
                   ifile=ifile, comment=comment)
        self.sort()
        self.cards = []

    def _save(self, element_id: np.ndarray, property_id: np.ndarray,
              gs: np.ndarray, connect_type: np.ndarray,
              nodes: np.ndarray, mcid: np.ndarray,
              ids: np.ndarray, xyz: np.ndarray,
              ifile=None, comment=None) -> None:
        ncards = len(element_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.element_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            element_id = np.hstack([self.element_id, element_id])
            property_id = np.hstack([self.property_id, property_id])
            gs = np.hstack([self.gs, gs])
            connect_type = np.hstack([self.connect_type, connect_type])
            nodes = np.vstack([self.nodes, nodes])
            mcid = np.hstack([self.mcid, mcid])
            ids = np.vstack([self.ids, ids])
            xyz = np.vstack([self.xyz, xyz])
        save_ifile_comment(self, ifile, comment)
        self.element_id = element_id
        self.property_id = property_id
        self.gs = gs
        self.connect_type = connect_type
        self.nodes = nodes
        self.mcid = mcid
        self.ids = ids
        self.xyz = xyz
        self.n = len(ifile)

    def __apply_slice__(self, elem: CWELD, i: np.ndarray) -> None:
        self._slice_comment(elem, i)
        elem.n = len(i)
        elem.ifile = self.ifile[i]
        elem.element_id = self.element_id[i]
        elem.property_id = self.property_id[i]
        elem.gs = self.gs[i]
        elem.connect_type = self.connect_type[i]
        elem.nodes = self.nodes[i, :]
        elem.mcid = self.mcid[i]
        elem.ids = self.ids[i, :]
        elem.xyz = self.xyz[i, :]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['property_id'].append(self.property_id)
        nodes = np.hstack([self.gs, self.nodes.ravel()])
        nodes = nodes[nodes > 0]
        if len(nodes):
            used_dict['node_id'].append(nodes)
        mcids = self.mcid[self.mcid >= 0]
        if len(mcids):
            used_dict['coord_id'].append(mcids)

    @property
    def all_properties(self) -> list[Any]:
        return [self.model.pweld]

    @property
    def allowed_properties(self) -> list[Any]:
        all_props = self.all_properties
        props = [prop for prop in all_props if prop.n > 0]
        assert len(props) > 0, f'{self.type}: all_props={all_props}'
        return props

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        nid = self.model.grid.node_id
        pids = hstack_msg([prop.property_id for prop in self.allowed_properties],
                          msg=f'no weld properties for {self.type}')
        pids.sort()
        nodes = np.hstack([self.gs, self.nodes.ravel()])
        geom_check(self, missing,
                   node=(nid, nodes), filter_node0=True,
                   property_id=(pids, self.property_id))
        mcids = self.mcid[self.mcid >= 0]
        if len(mcids):
            cids = self.model.coord.coord_id
            geom_check(self, missing, coord=(cids, mcids))

    @property
    def max_id(self) -> int:
        return max(
            self.element_id.max(),
            self.property_id.max(),
            self.gs.max(),
            self.nodes.max(),
            self.mcid.max(),
            self.ids.max(),
        )

    @parse_check
    def write_file(self, bdf_file: TextIOLike, size: int=8,
                   is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        eids = array_str(self.element_id, size=size)
        pids = array_str(self.property_id, size=size)
        gss = array_default_int(self.gs, default=0, size=size)
        nodes = array_default_int(self.nodes, default=0, size=size)
        mcids = array_default_int(self.mcid, default=-1, size=size)
        idss = array_default_int(self.ids, default=0, size=size)
        xyzs = array_float_nan(self.xyz, size=size, is_double=is_double)

        for eid, pid, gs, ctype, (ga, gb), mcid, (ida, idb), (xs, ys, zs) in zip(
                eids, pids, gss, self.connect_type, nodes, mcids, idss, xyzs):
            ctype_str = str(ctype)
            list_fields = ['CWELD', eid, pid, gs, ctype_str, ga, gb, None, mcid]
            if ctype_str == 'ELEMID':
                list_fields.extend([ida, idb])
            elif ctype_str in ('ELPAT', 'PARTPAT'):
                list_fields.extend([ida, idb])
                if xs != '' or ys != '' or zs != '':
                    list_fields.extend([None, None, None, None, None, None, xs, ys, zs])
            elif ctype_str == 'ALIGN':
                pass
            else:  # pragma: no cover
                raise NotImplementedError(f'CWELD connect_type={ctype_str!r}')
            bdf_file.write(print_card(list_fields))
        return


class PWELD(Property):
    """
    Weld Property

    +-------+-------+-------+-----+-----+-----+------+------+------+
    |   1   |   2   |   3   |  4  |  5  |  6  |   7  |   8  |  9   |
    +=======+=======+=======+=====+=====+=====+======+======+======+
    | PWELD |  PID  |  MID  |  D  |     |     | MSET |      | TYPE |
    +-------+-------+-------+-----+-----+-----+------+------+------+
    |       | LDMIN | LDMAX |     |     |     |      |      |      |
    +-------+-------+-------+-----+-----+-----+------+------+------+
    """
    _skip_equal_check = ['allowed_materials', 'all_materials']

    @Property.clear_check
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.property_id = np.array([], dtype='int32')
        self.material_id = np.array([], dtype='int32')
        self.diameter = np.array([], dtype=fdtype)
        self.mset = np.array([], dtype='|U3')
        self.connect_type = np.array([], dtype='|U4')
        self.ldmin = np.array([], dtype=fdtype)
        self.ldmax = np.array([], dtype=fdtype)

    def add(self, pid: int, mid: int, d: float,
            mset: str='OFF', connect_type: str='',
            ldmin: float | None=None, ldmax: float | None=None,
            ifile: int=0, comment: str='') -> int:
        """Creates a PWELD card"""
        assert connect_type in ('', 'SPOT'), f'PWELD pid={pid}: connect_type={connect_type!r}'
        ldmini = np.nan if ldmin is None else float(ldmin)
        ldmaxi = np.nan if ldmax is None else float(ldmax)
        self.cards.append((pid, mid, float(d), mset, connect_type, ldmini, ldmaxi, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """Adds a PWELD card from ``BDF.add_card(...)``"""
        pid = integer(card, 1, 'pid')
        mid = integer(card, 2, 'mid')
        d = double(card, 3, 'd')
        mset = string_or_blank(card, 6, 'mset', default='OFF')
        connect_type = string_or_blank(card, 8, 'connect_type', default='')
        ldmin = double_or_blank(card, 9, 'ldmin', default=np.nan)
        ldmax = double_or_blank(card, 10, 'ldmax', default=np.nan)
        assert len(card) <= 11, f'len(PWELD card) = {len(card):d}\ncard={card}'
        assert connect_type in ('', 'SPOT'), f'PWELD pid={pid}: connect_type={connect_type!r}'
        self.cards.append((pid, mid, d, mset, connect_type, ldmin, ldmax, ifile, comment))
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
        diameter = np.zeros(ncards, dtype=fdtype)
        mset = np.zeros(ncards, dtype='|U3')
        connect_type = np.zeros(ncards, dtype='|U4')
        ldmin = np.full(ncards, np.nan, dtype=fdtype)
        ldmax = np.full(ncards, np.nan, dtype=fdtype)
        comment = {}

        for icard, card in enumerate(self.cards):
            (pid, mid, d, mseti, ctype, ldmini, ldmaxi, ifilei, commenti) = card
            ifile[icard] = ifilei
            property_id[icard] = pid
            material_id[icard] = mid
            diameter[icard] = d
            mset[icard] = mseti
            connect_type[icard] = ctype
            ldmin[icard] = ldmini
            ldmax[icard] = ldmaxi
            if commenti:
                comment[pid] = commenti

        self._save(property_id, material_id, diameter, mset, connect_type, ldmin, ldmax,
                   ifile=ifile, comment=comment)
        self.sort()
        self.cards = []

    def _save(self, property_id: np.ndarray, material_id: np.ndarray,
              diameter: np.ndarray, mset: np.ndarray,
              connect_type: np.ndarray,
              ldmin: np.ndarray, ldmax: np.ndarray,
              ifile=None, comment=None) -> None:
        ncards = len(property_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.property_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            property_id = np.hstack([self.property_id, property_id])
            material_id = np.hstack([self.material_id, material_id])
            diameter = np.hstack([self.diameter, diameter])
            mset = np.hstack([self.mset, mset])
            connect_type = np.hstack([self.connect_type, connect_type])
            ldmin = np.hstack([self.ldmin, ldmin])
            ldmax = np.hstack([self.ldmax, ldmax])
        save_ifile_comment(self, ifile, comment)
        self.property_id = property_id
        self.material_id = material_id
        self.diameter = diameter
        self.mset = mset
        self.connect_type = connect_type
        self.ldmin = ldmin
        self.ldmax = ldmax
        self.n = len(ifile)

    def __apply_slice__(self, prop: PWELD, i: np.ndarray) -> None:
        self._slice_comment(prop, i)
        prop.n = len(i)
        prop.ifile = self.ifile[i]
        prop.property_id = self.property_id[i]
        prop.material_id = self.material_id[i]
        prop.diameter = self.diameter[i]
        prop.mset = self.mset[i]
        prop.connect_type = self.connect_type[i]
        prop.ldmin = self.ldmin[i]
        prop.ldmax = self.ldmax[i]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['material_id'].append(self.material_id)

    @property
    def all_materials(self) -> list[Any]:
        return [self.model.mat1]

    @property
    def allowed_materials(self) -> list[Any]:
        all_materials = self.all_materials
        materials = [mat for mat in all_materials if mat.n > 0]
        assert len(materials) > 0, f'{self.type}: all_materials={all_materials}'
        return materials

    def geom_check(self, missing: dict[str, np.ndarray]) -> None:
        mids = hstack_msg([mat.material_id for mat in self.allowed_materials],
                          msg=f'no weld materials for {self.type}')
        mids.sort()
        geom_check(self, missing, material_id=(mids, np.unique(self.material_id)))

    @property
    def max_id(self) -> int:
        return max(self.property_id.max(), self.material_id.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike, size: int=8,
                   is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        pids = array_str(self.property_id, size=size)
        mids = array_str(self.material_id, size=size)
        ds = array_float(self.diameter, size=size, is_double=is_double)
        ldmins = array_float_nan(self.ldmin, size=size, is_double=is_double)
        ldmaxs = array_float_nan(self.ldmax, size=size, is_double=is_double)

        for pid, mid, d, mseti, ctype, ldmini, ldmaxi in zip_longest(
                pids, mids, ds, self.mset, self.connect_type, ldmins, ldmaxs):
            mset_out = None if mseti == 'OFF' else str(mseti)
            ctype_out = None if ctype == '' else str(ctype)
            list_fields = ['PWELD', pid, mid, d, None, None, mset_out, None, ctype_out]
            if ldmini != '' or ldmaxi != '':
                list_fields.extend([ldmini, ldmaxi])
            bdf_file.write(print_card(list_fields))
        return
