from __future__ import annotations
from typing import Optional, Any, TYPE_CHECKING
import numpy as np
#from pyNastran.bdf.field_writer_8 import print_card_8 # , print_float_8, print_field_8
#from pyNastran.bdf.field_writer_16 import print_card_16 # , print_scientific_16, print_field_16
#from pyNastran.bdf.field_writer_double import print_scientific_double
#from pyNastran.bdf.cards.elements.bars import set_blank_if_default
#from pyNastran.bdf.cards.elements.solid import volume4
#from pyNastran.bdf.field_writer_8 import set_blank_if_default
from pyNastran.bdf.bdf_interface.assign_type_force import force_double_or_blank
from pyNastran.bdf.bdf_interface.assign_type import (
    integer, double, integer_or_blank, integers, integers_or_blank, double_or_blank,
    integer_string_or_blank, string_or_blank)
from pyNastran.bdf.cards.elements.solid import hexa_centroid

from pyNastran.bdfv.utils import hstack_msg
from pyNastran.bdfv.bdf_interface.geom_check import geom_check, find_missing, stack_ids
from pyNastran.bdfv.cards.base_card import (
    Element, Property, make_idim, hslice_by_idim,
    parse_check, save_ifile_comment) # searchsorted_filter,
from pyNastran.bdfv.cards.write_utils import (
    array_str, array_default_str, array_default_int, array_float_nan,
    array_int_8_ascii, array_int_16_ascii, get_print_card_size, )
from .utils import (
    get_density_from_material, get_density_from_property,
    basic_mass_material_id, check_partial_midside_nodes,
)

from .solid_quality import chexa_quality, tetra_quality, penta_quality, pyram_quality, Quality
from .jacobian_ratio import (
    tetra_jacobian_ratio, penta_jacobian_ratio, pyram_jacobian_ratio, hexa_jacobian_ratio)
from .solid_utils import chexa_centroid
from .solid_volume import (
    volume_ctetra, volume_cpenta, volume_cpyram, volume_chexa,
    volume_ctetra10, volume_cpenta15, volume_cpyram13, volume_chexa20,
)
from .solid_coords import (
    _W_CHEXA,
    _W_CPENTA,
    _W_CPYRAM,
    _W_CTETRA,
    _solid_element_coordinate_system_from_nodes,
    _solid_material_coordinate_system_from_nodes,
    chexa_element_coordinate_system,
    cpenta_element_coordinate_system,
    cpyram_element_coordinate_system,
    ctetra_element_coordinate_system,
    solid_material_coordinate_system,
)
from .solid_mass import (
    consistent_mass_ctetra4, consistent_mass_ctetra10,
    consistent_mass_cpenta6, consistent_mass_cpenta15,
    consistent_mass_chexa8, consistent_mass_chexa20,
    consistent_mass_cpyram5, consistent_mass_cpyram13,
)

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.bdf_interface.bdf_card import BDFCard
    #from pyNastran.bdfv.bdf import BDF
    from pyNastran.bdfv.types import TextIOLike


def _hexa_center_of_mass(elem: SolidElement, ihexa: list[int]) -> np.ndarray:
    """Gets the center of mass of a CHEXA or a collapsed CHEXA (CPENTA, CPYRAM)"""
    grid = elem.model.grid
    inode = np.searchsorted(grid.node_id, elem.base_nodes[:, ihexa])
    xyz = grid.xyz_cid0()[inode]  # (nelements, 8, 3)
    return hexa_centroid(*xyz.transpose(1, 0, 2))

class SolidElement(Element):
    nnode = 0
    nnode_base = 0
    # the corner nodes on both sides of each midside node
    _midside_edges: list[tuple[int, int]] = []
    _skip_equal_check = ['allowed_properties']

    @Element.clear_check
    def clear(self) -> None:
        self.nodes: np.ndarray = np.array([[]], dtype='int32')
        self.property_id: np.ndarray = np.array([], dtype='int32')

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        nodes = np.unique(self.nodes.ravel())
        nodes = nodes[nodes > 0]
        used_dict['node_id'].append(nodes)
        used_dict['property_id'].append(self.property_id)

    def __apply_slice__(self, elem: SolidElement, i: np.ndarray) -> None:  # ignore[override]
        self._slice_comment(elem, i)
        elem.ifile = self.ifile[i]
        elem.element_id = self.element_id[i]
        elem.property_id = self.property_id[i]
        elem.nodes = self.nodes[i, :]
        elem.n = len(i)

    def add(self, eid: int, pid: int, nids: list[int],
            ifile: int=0, comment: str='') -> int:
        #nids2 = [0] * self.nodes.shape[1]
        nids2 = [0 if nid is None else nid
                 for nid in nids]
        nnodes_to_extend = self.nnode - len(nids)
        nids2.extend([0]*nnodes_to_extend)
        self.cards.append((eid, pid, nids2, ifile, comment))
        self.n += 1
        return self.n - 1

    def volume(self) -> np.ndarray:
        raise RuntimeError(f'volume is not impemented for {self.type}')

    def _quadratic_xyz(self) -> tuple[np.ndarray, np.ndarray]:
        """
        Gets the elements that have midside nodes and the locations of their nodes.

        A blank midside node is put in the middle of its edge, which makes
        the edge linear.

        Returns
        -------
        ielem : (nquadratic,) int array
            the rows of the elements with at least one midside node
        xyz : (nquadratic, nnode, 3) float array
            the corner and midside node locations in the global frame
        """
        ielem = np.where((self.midside_nodes > 0).any(axis=1))[0]
        if len(ielem) == 0:
            return ielem, np.zeros((0, self.nnode, 3))

        grid = self.model.grid
        nodes = self.nodes[ielem, :]
        xyz = grid.xyz_cid0()[np.searchsorted(grid.node_id, nodes)]

        iblank, imid = np.where(nodes[:, self.nnode_base:] == 0)
        edges = np.array(self._midside_edges)[imid]
        xyz[iblank, self.nnode_base + imid] = (
            xyz[iblank, edges[:, 0]] + xyz[iblank, edges[:, 1]]) / 2.
        return ielem, xyz

    @property
    def allowed_properties(self) -> list[Any]:
        model = self.model
        allowed_properties = [model.psolid, model.plsolid, model.pcomps,
                              model.pmic]  # PMIC: massless microphone
        return [prop for prop in allowed_properties if prop.n > 0]

    def rho(self) -> np.ndarray:
        rho = get_density_from_property(self.property_id, self.allowed_properties)
        return rho

    def mass_breakdown(self) -> np.ndarray:
        """[rho, volume, mass]"""
        #material_id = get_material_from_property(self.property_id, self.allowed_properties)
        rho = self.rho()
        if rho.max() == 0. and rho.min() == 0.:
            return np.zeros((len(rho), 3), dtype=rho.dtype)
        volume = self.volume()
        mass = rho * volume
        breakdown = np.column_stack([rho, volume, mass])
        return breakdown

    def mass(self) -> np.ndarray:
        #material_id = get_material_from_property(self.property_id, self.allowed_properties)
        rho = self.rho()
        if rho.max() == 0. and rho.min() == 0.:
            return np.zeros(len(rho), dtype=rho.dtype)
        volume = self.volume()
        mass = rho * volume
        return mass

    def consistent_mass_matrix(self) -> np.ndarray:
        """Consistent mass matrix via Gauss quadrature.

        Returns (nelements, ndof, ndof) where ndof = 3 * nnodes_per_element.
        """
        raise RuntimeError(f'consistent_mass_matrix is not implemented for {self.type}')

    def mass_material_id(self) -> np.ndarray:
        material_id = basic_mass_material_id(self.property_id, self.allowed_properties, self.type)
        return material_id

    def geom_check(self, missing: dict[str, np.ndarray]):
        model = self.model
        nid = model.grid.node_id
        pids = hstack_msg([prop.property_id for prop in self.allowed_properties],
                          msg=f'no solid properties for {self.type}')
        pids.sort()

        geom_check(self,
                   missing,
                   node=(nid, self.base_nodes),
                   property_id=(pids, self.property_id))
        geom_check(self,
                   missing,
                   node=(nid, self.midside_nodes), filter_node0=True)

    @property
    def base_nodes(self) -> np.ndarray:  # pragma: no cover
        raise NotImplementedError(f'add base_nodes to {self.type}')
    @property
    def midside_nodes(self) -> np.ndarray:  # pragma: no cover
        raise NotImplementedError(f'add midside_nodes to {self.type}')

    def _save(self,
             element_id: np.ndarray,
             property_id: np.ndarray,
             nodes: np.ndarray,
             ifile=None, comment=None) -> None:
        ncards = len(element_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        ncards_existing = len(self.element_id)
        midside_nodes = nodes[:, self.nnode_base:]
        nmid = midside_nodes.shape[1]
        if ncards > 0 and nmid > 0:
            check_partial_midside_nodes(
                self.type, element_id, nodes, self.nnode_base,
                self.model.log, is_version_dependent=False)
            if self.model.filter_midside_nodes and midside_nodes.max() == 0:
                nodes = nodes[:, :self.nnode_base]

        if ncards_existing != 0:
            ifile = np.hstack([self.ifile, ifile])
            element_id = np.hstack([self.element_id, element_id])
            property_id = np.hstack([self.property_id, property_id])
            nnode_old = self.nodes.shape[1]
            nnode_new = nodes.shape[1]
            if nnode_old == nnode_new:
                nodes = np.vstack([self.nodes, nodes])
            elif nnode_old > nnode_new:
                pad = np.zeros((nodes.shape[0], nnode_old - nnode_new), dtype=nodes.dtype)
                nodes = np.vstack([self.nodes, np.hstack([nodes, pad])])
            else:
                pad = np.zeros((self.nodes.shape[0], nnode_new - nnode_old), dtype=self.nodes.dtype)
                nodes = np.vstack([np.hstack([self.nodes, pad]), nodes])
        save_ifile_comment(self, ifile, comment)
        self.element_id = element_id
        self.property_id = property_id
        self.nodes = nodes
        self.n = len(element_id)

        self.sort()
        self.cards = []

    @property
    def max_id(self) -> int:
        return max(self.element_id.max(), self.property_id.max(),
                   self.nodes.max())

    def write_h5(self, h5file, element_group):
        neid, nnode = self.nodes.shape
        if neid == 0:
            return
        from tables import Int64Col
        h5_dict = {
            'EID': Int64Col(pos=0),  # Signed 64-bit integer
            'PID': Int64Col(pos=1),  # Signed 64-bit integer
            'G': Int64Col(shape=(nnode,), pos=2),  # double (double-precision)
            'DOMAIN_ID': Int64Col(pos=3),
        }
        table = h5file.create_table(element_group, self.type, h5_dict)
        arr = np.empty(neid, dtype=table.dtype)
        arr["EID"] = self.element_id
        arr["PID"] = self.property_id
        arr["G"] = self.nodes
        arr["DOMAIN_ID"] = np.ones(neid, dtype='int64')
        table.append(arr)

    @parse_check
    def write_file_8(self, bdf_file: TextIOLike,
                     write_card_header: bool=False) -> None:
        n = len(self.element_id)
        if n == 0:
            return
        if self.max_id >= 100_000_000:
            self.write_file(bdf_file, size=16, is_double=False,
                            write_card_header=write_card_header)
            return

        nodes = self.nodes
        nbase = self.nnode_base
        ncols = nodes.shape[1]
        assert nodes[:, :nbase].min() > 0, (nodes[:, :nbase].min(), nodes[:, :nbase].max())

        card_prefix = np.frombuffer(f'{self.type:<8s}'.encode('ascii'), dtype=np.uint8)
        chunk = 65_536
        has_midside = (ncols > nbase) and bool(np.any(nodes[:, nbase:] > 0))

        if not has_midside:
            if nbase <= 6:
                # CTETRA(4), CPYRAM(5), CPENTA(6) — single line
                width = 25 + 8 * nbase
                line_buf = np.full((min(n, chunk), width), 32, dtype=np.uint8)
                line_buf[:, 0:8] = card_prefix
                line_buf[:, width - 1] = 10
                for i0 in range(0, n, chunk):
                    i1 = min(i0 + chunk, n)
                    m = i1 - i0
                    lb = line_buf[:m]
                    lb[:, 8:16] = array_int_8_ascii(self.element_id[i0:i1])
                    lb[:, 16:24] = array_int_8_ascii(self.property_id[i0:i1])
                    lb[:, 24:24 + 8 * nbase] = array_int_8_ascii(
                        nodes[i0:i1, :nbase].ravel()).reshape(m, 8 * nbase)
                    bdf_file.write(lb.tobytes().decode('ascii'))
            else:
                # CHEXA(8) — 2 lines (73 + 25 = 98 bytes)
                line_buf = np.full((min(n, chunk), 98), 32, dtype=np.uint8)
                line_buf[:, 0:8] = card_prefix
                line_buf[:, 72] = 10
                line_buf[:, 97] = 10
                for i0 in range(0, n, chunk):
                    i1 = min(i0 + chunk, n)
                    m = i1 - i0
                    lb = line_buf[:m]
                    lb[:, 8:16] = array_int_8_ascii(self.element_id[i0:i1])
                    lb[:, 16:24] = array_int_8_ascii(self.property_id[i0:i1])
                    lb[:, 24:72] = array_int_8_ascii(nodes[i0:i1, :6].ravel()).reshape(m, 48)
                    lb[:, 81:97] = array_int_8_ascii(nodes[i0:i1, 6:8].ravel()).reshape(m, 16)
                    bdf_file.write(lb.tobytes().decode('ascii'))
            return

        # Quadratic / partial-midside / mixed solid elements (up to 3 lines)
        n2 = min(ncols - 6, 8)
        n3 = max(ncols - 14, 0)
        w1 = 73
        w2 = 9 + 8 * n2
        w3 = (9 + 8 * n3) if n3 > 0 else 0

        for i0 in range(0, n, chunk):
            i1 = min(i0 + chunk, n)
            m = i1 - i0
            nc = nodes[i0:i1]

            if n3 > 0:
                need_l3 = np.any(nc[:, 14:] > 0, axis=1)
                has_l2_nodes = np.any(nc[:, 6:14] > 0, axis=1)
                need_l2 = need_l3 | has_l2_nodes
                nlines = 1 + need_l2.astype(np.int8) + need_l3.astype(np.int8)
            else:
                need_l3 = None
                need_l2 = np.any(nc[:, 6:] > 0, axis=1)
                nlines = 1 + need_l2.astype(np.int8)

            line1 = np.full((m, w1), 32, dtype=np.uint8)
            line1[:, 0:8] = card_prefix
            line1[:, 8:16] = array_int_8_ascii(self.element_id[i0:i1])
            line1[:, 16:24] = array_int_8_ascii(self.property_id[i0:i1])
            line1[:, 24:72] = array_int_8_ascii(nc[:, :6].ravel(), default=0).reshape(m, 48)
            line1[:, 72] = 10

            min_nl = int(nlines.min())
            max_nl = int(nlines.max())
            if min_nl == max_nl:
                if min_nl == 1:
                    bdf_file.write(line1.tobytes().decode('ascii'))
                elif min_nl == 2:
                    buf = np.full((m, w1 + w2), 32, dtype=np.uint8)
                    buf[:, :w1] = line1
                    buf[:, w1 + 8:w1 + w2 - 1] = array_int_8_ascii(
                        nc[:, 6:6 + n2].ravel(), default=0).reshape(m, 8 * n2)
                    buf[:, w1 + w2 - 1] = 10
                    bdf_file.write(buf.tobytes().decode('ascii'))
                else:
                    buf = np.full((m, w1 + w2 + w3), 32, dtype=np.uint8)
                    buf[:, :w1] = line1
                    buf[:, w1 + 8:w1 + w2 - 1] = array_int_8_ascii(
                        nc[:, 6:14].ravel(), default=0).reshape(m, 8 * n2)
                    blank_l2 = ~has_l2_nodes
                    if np.any(blank_l2):
                        buf[blank_l2, w1] = 43  # '+'
                    buf[:, w1 + w2 - 1] = 10
                    buf[:, w1 + w2 + 8:w1 + w2 + w3 - 1] = array_int_8_ascii(
                        nc[:, 14:].ravel(), default=0).reshape(m, 8 * n3)
                    buf[:, w1 + w2 + w3 - 1] = 10
                    bdf_file.write(buf.tobytes().decode('ascii'))
            else:
                # Mixed 1-/2-/3-line rows: format lines 2 & 3 only for rows that need them
                line2 = np.full((m, w2), 32, dtype=np.uint8)
                if np.any(need_l2):
                    nl2 = int(np.count_nonzero(need_l2))
                    line2[need_l2, 8:w2 - 1] = array_int_8_ascii(
                        nc[need_l2, 6:6 + n2].ravel(), default=0).reshape(nl2, 8 * n2)
                    if n3 > 0:
                        blank_l2 = need_l3 & ~has_l2_nodes
                        if np.any(blank_l2):
                            line2[blank_l2, 0] = 43  # '+'
                    line2[need_l2, w2 - 1] = 10

                line3 = None
                if n3 > 0 and np.any(need_l3):
                    line3 = np.full((m, w3), 32, dtype=np.uint8)
                    nl3 = int(np.count_nonzero(need_l3))
                    line3[need_l3, 8:w3 - 1] = array_int_8_ascii(
                        nc[need_l3, 14:].ravel(), default=0).reshape(nl3, 8 * n3)
                    line3[need_l3, w3 - 1] = 10

                splits = np.flatnonzero(nlines[1:] != nlines[:-1]) + 1
                starts = np.concatenate(([0], splits))
                ends = np.concatenate((splits, [m]))
                parts = []
                for s, e in zip(starts.tolist(), ends.tolist()):
                    nl = int(nlines[s])
                    if nl == 1:
                        parts.append(line1[s:e].tobytes())
                    elif nl == 2:
                        k = e - s
                        pair = np.empty((k, w1 + w2), dtype=np.uint8)
                        pair[:, :w1] = line1[s:e]
                        pair[:, w1:] = line2[s:e]
                        parts.append(pair.tobytes())
                    else:
                        k = e - s
                        trip = np.empty((k, w1 + w2 + w3), dtype=np.uint8)
                        trip[:, :w1] = line1[s:e]
                        trip[:, w1:w1 + w2] = line2[s:e]
                        trip[:, w1 + w2:] = line3[s:e]
                        parts.append(trip.tobytes())
                bdf_file.write(b''.join(parts).decode('ascii'))

    def _write_file_16_base(self, bdf_file: TextIOLike) -> bool:
        """Vectorized large-field writer for base (non-midside) solid elements.

        Returns True if handled, False if midside nodes are present.
        """
        n = len(self.element_id)
        if n == 0:
            return True
        nodes = self.nodes
        nbase = self.nnode_base
        ncols = nodes.shape[1]
        has_midside = (ncols > nbase) and bool(np.any(nodes[:, nbase:] > 0))
        if has_midside:
            return False
        assert nodes[:, :nbase].min() > 0, (nodes[:, :nbase].min(), nodes[:, :nbase].max())

        card_prefix = np.frombuffer(f'{self.type}*'.ljust(8).encode('ascii'), dtype=np.uint8)
        chunk = 65_536
        if nbase <= 6:
            # CTETRA(4): 73+41=114, CPYRAM(5): 73+57=130, CPENTA(6): 73+73=146
            rem = nbase - 2
            width = 73 + 8 + 16 * rem + 1
            line_buf = np.full((min(n, chunk), width), 32, dtype=np.uint8)
            line_buf[:, 0:8] = card_prefix
            line_buf[:, 72] = 10
            line_buf[:, 73] = 42
            line_buf[:, width - 1] = 10
            for i0 in range(0, n, chunk):
                i1 = min(i0 + chunk, n)
                m = i1 - i0
                lb = line_buf[:m]
                lb[:, 8:24] = array_int_16_ascii(self.element_id[i0:i1])
                lb[:, 24:40] = array_int_16_ascii(self.property_id[i0:i1])
                lb[:, 40:56] = array_int_16_ascii(nodes[i0:i1, 0])
                lb[:, 56:72] = array_int_16_ascii(nodes[i0:i1, 1])
                for j in range(rem):
                    c0 = 81 + 16 * j
                    lb[:, c0:c0 + 16] = array_int_16_ascii(nodes[i0:i1, 2 + j])
                bdf_file.write(lb.tobytes().decode('ascii'))
            return True

        # CHEXA(8): line1(73) + line2(73) + line3(41) + '*\n'(2) = 189 bytes
        width = 189
        line_buf = np.full((min(n, chunk), width), 32, dtype=np.uint8)
        line_buf[:, 0:8] = card_prefix
        line_buf[:, 72] = 10
        line_buf[:, 73] = 42
        line_buf[:, 145] = 10
        line_buf[:, 146] = 42
        line_buf[:, 186] = 10
        line_buf[:, 187] = 42
        line_buf[:, 188] = 10
        for i0 in range(0, n, chunk):
            i1 = min(i0 + chunk, n)
            m = i1 - i0
            lb = line_buf[:m]
            lb[:, 8:24] = array_int_16_ascii(self.element_id[i0:i1])
            lb[:, 24:40] = array_int_16_ascii(self.property_id[i0:i1])
            lb[:, 40:56] = array_int_16_ascii(nodes[i0:i1, 0])
            lb[:, 56:72] = array_int_16_ascii(nodes[i0:i1, 1])
            lb[:, 81:97] = array_int_16_ascii(nodes[i0:i1, 2])
            lb[:, 97:113] = array_int_16_ascii(nodes[i0:i1, 3])
            lb[:, 113:129] = array_int_16_ascii(nodes[i0:i1, 4])
            lb[:, 129:145] = array_int_16_ascii(nodes[i0:i1, 5])
            lb[:, 154:170] = array_int_16_ascii(nodes[i0:i1, 6])
            lb[:, 170:186] = array_int_16_ascii(nodes[i0:i1, 7])
            bdf_file.write(lb.tobytes().decode('ascii'))
        return True


class CTETRA(SolidElement):
    nnode = 10
    nnode_base = 4
    _midside_edges = [(0, 1), (1, 2), (0, 2), (0, 3), (1, 3), (2, 3)]
    def clear(self) -> None:
        self.n = 0
        self.nodes = np.zeros((0, 10), dtype='int32')

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        eid = integer(card, 1, 'eid')
        pid = integer(card, 2, 'pid')
        nids = (
            integers(card, 3, 7, 'nid%d') +
            integers_or_blank(card, 7, 13, 'nid%d', default=0, istart_name=5)
        )
        assert len(card) <= 13, f'len(CTETRA card) = {len(card):d}\ncard={card}'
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
        nodes = np.zeros((ncards, 10), dtype=idtype)
        for icard, card in enumerate(self.cards):
            (eid, pid, nids, ifilei, comment) = card
            ifile[icard] = ifilei
            element_id[icard] = eid
            property_id[icard] = pid
            nodes[icard, :] = nids
        self._save(element_id, property_id, nodes, ifile=ifile)

    @property
    def base_nodes(self) -> np.ndarray:
        base_nodes = self.nodes[:, :4]
        return base_nodes

    @property
    def midside_nodes(self) -> np.ndarray:
        midside_nodes = self.nodes[:, 4:]
        if midside_nodes.shape[1] == 0:
            return midside_nodes
        assert midside_nodes.shape[1] == 6, midside_nodes.shape
        return midside_nodes

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        if size == 8:
            self.write_file_8(bdf_file, write_card_header=write_card_header)
            return
        if self._write_file_16_base(bdf_file):
            return

        base_nodes = self.base_nodes
        midside_nodes = self.midside_nodes
        assert base_nodes.min() > 0, (base_nodes.min(), base_nodes.max())

        if midside_nodes.shape[1] == 0:
            for eid, pid, nodes in zip(self.element_id, self.property_id, base_nodes):
                msg = print_card(['CTETRA', eid, pid] + nodes.tolist())
                bdf_file.write(msg)
        else:
            for eid, pid, nodes in zip(self.element_id, self.property_id, self.nodes):
                msg = print_card(['CTETRA', eid, pid] + nodes.tolist())
                bdf_file.write(msg)
        return

    def volume(self) -> np.ndarray:
        xyz = self.model.grid.xyz_cid0()
        nid = self.model.grid.node_id
        nodes = self.base_nodes
        inode = np.searchsorted(nid, nodes)
        n1 = xyz[inode[:, 0], :]
        n2 = xyz[inode[:, 1], :]
        n3 = xyz[inode[:, 2], :]
        n4 = xyz[inode[:, 3], :]
        volume = volume_ctetra(n1, n2, n3, n4)

        ielem, xyz_quad = self._quadratic_xyz()
        if len(ielem):
            volume[ielem] = volume_ctetra10(xyz_quad)
        return volume

    def consistent_mass_matrix(self) -> np.ndarray:
        """Returns (nelements, ndof, ndof) consistent mass matrix."""
        xyz = self.model.grid.xyz_cid0()
        nid = self.model.grid.node_id
        rho = self.rho()
        midside_nodes = self.midside_nodes
        has_midside = midside_nodes.shape[1] > 0 and midside_nodes.max() > 0

        if has_midside:
            inode = np.searchsorted(nid, self.nodes)
            all_xyz = xyz[inode]
            return consistent_mass_ctetra10(all_xyz, rho)

        inode = np.searchsorted(nid, self.base_nodes)
        all_xyz = xyz[inode]
        return consistent_mass_ctetra4(all_xyz, rho)

    def centroid(self) -> np.ndarray:
        xyz = self.model.grid.xyz_cid0()
        nid = self.model.grid.node_id
        nodes = self.base_nodes
        #nelements = nodes.shape[0]

        inode = np.searchsorted(nid, nodes)
        n1 = xyz[inode[:, 0], :]
        n2 = xyz[inode[:, 1], :]
        n3 = xyz[inode[:, 2], :]
        n4 = xyz[inode[:, 3], :]
        centroid = (n1 + n2 + n3 + n4) / 4
        return centroid

    def center_of_mass(self) -> np.ndarray:
        return self.centroid()

    def element_coordinate_system(self) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Returns (centroid, xe, ye, ze) each (nelements, 3)."""
        xyz = self.model.grid.xyz_cid0()
        nid = self.model.grid.node_id
        return _solid_element_coordinate_system_from_nodes(
            xyz, nid, self.base_nodes, _W_CTETRA)

    def material_coordinate_system(self) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Returns (centroid, xm, ym, zm) each (nelements, 3).

        Uses PSOLID CORDM to determine the material coordinate system.
        """
        return _solid_material_coordinate_system_from_nodes(
            self.model, self.element_id, self.property_id,
            self.base_nodes, _W_CTETRA)

    def geom_check(self, missing: dict[str, np.ndarray]):
        nid = self.model.grid.node_id
        inode, umissing = find_missing(nid, self.nodes, 'nodes')
        if len(umissing):
            missing['node_id'] = umissing
        #x = 1

    def quality(self) -> Quality:
        out = tetra_quality(self)
        return out

    def jacobian_ratio(self) -> np.ndarray:
        """min(det J) / max(|det J|) at the corner nodes; 1.0 is ideal"""
        return tetra_jacobian_ratio(self.model.grid, self.nodes)

CTETRA_FACE_MAPPER: dict[tuple[int, int], tuple[int, int, int]] = {
}
CPENTA_FACE_MAPPER = {
    # tri faces
    (0, -1): np.array([0, 1, 2]),  # close
    (1, -1): np.array([0, 1, 2]),
    (2, -1): np.array([0, 1, 2]),

    (3, -1): np.array([3, 4, 5]),  # far-reverse
    (4, -1): np.array([3, 4, 5]),
    (5, -1): np.array([3, 4, 5]),

    # reverse points away from the element
    (0, 1): np.array([0, 1, 2]),  # close
    (1, 2): np.array([0, 1, 2]),
    (0, 2): np.array([0, 1, 2]),

    (3, 4): np.array([3, 4, 5]),  # far-reverse
    (4, 5): np.array([3, 4, 5]),
    (3, 5): np.array([3, 4, 5]),

    (0, 4): np.array([0, 1, 4, 3]),  # bottom
    (1, 3): np.array([0, 1, 4, 3]),
    (4, 0): np.array([0, 1, 4, 3]),  # bottom (flipped)
    (3, 1): np.array([0, 1, 4, 3]),

    (0, 5): np.array([0, 3, 5, 2]),  # left-reverse
    (2, 3): np.array([0, 3, 5, 2]),
    (5, 0): np.array([0, 3, 5, 2]),  # left-reverse (flipped)
    (3, 2): np.array([0, 3, 5, 2]),

    (1, 5): np.array([1, 4, 5, 2]),  # right
    (2, 4): np.array([1, 4, 5, 2]),
    (5, 1): np.array([1, 4, 5, 2]),  # right (flipped)
    (4, 2): np.array([1, 4, 5, 2]),
}
CHEXA_FACE_MAPPER = {
    # normals point inward

    # top
    (7, 5) : np.array([7, 6, 5, 4]),
    (5, 7) : np.array([7, 6, 5, 4]),
    (6, 4) : np.array([7, 6, 5, 4]),
    (4, 6) : np.array([7, 6, 5, 4]),

    # bottom
    (0, 2) : np.array([0, 1, 2, 3]),
    (2, 0) : np.array([0, 1, 2, 3]),
    (1, 3) : np.array([0, 1, 2, 3]),
    (3, 1) : np.array([0, 1, 2, 3]),

    # left
    (0, 7) : np.array([0, 3, 7, 4]),
    (7, 0) : np.array([0, 3, 7, 4]),
    (3, 4) : np.array([0, 3, 7, 4]),
    (4, 3) : np.array([0, 3, 7, 4]),

    # right
    (5, 2) : np.array([5, 6, 2, 1]),
    (2, 5) : np.array([5, 6, 2, 1]),
    (6, 1) : np.array([5, 6, 2, 1]),
    (1, 6) : np.array([5, 6, 2, 1]),

    # front
    (4, 1) : np.array([4, 5, 1, 0]),
    (1, 4) : np.array([4, 5, 1, 0]),
    (5, 0) : np.array([4, 5, 1, 0]),
    (0, 5) : np.array([4, 5, 1, 0]),

    # back
    (2, 7) : np.array([2, 6, 7, 3]),
    (7, 2) : np.array([2, 6, 7, 3]),
    (6, 3) : np.array([2, 6, 7, 3]),
    (3, 6) : np.array([2, 6, 7, 3]),
}

class SolidPenta(SolidElement):
    r"""
    +--------+-----+-----+----+----+----+----+----+----+
    |    1   |  2  |  3  |  4 |  5 |  6 |  7 |  8 |  9 |
    +========+=====+=====+====+====+====+====+====+====+
    | CPENTA | EID | PID | G1 | G2 | G3 | G4 | G5 | G6 |
    +--------+-----+-----+----+----+----+----+----+----+

    """
    nnode = 15
    nnode_base = 6
    _midside_edges = [
        (0, 1), (1, 2), (0, 2),
        (0, 3), (1, 4), (2, 5),
        (3, 4), (4, 5), (3, 5)]
    def clear(self) -> None:
        self.n = 0
        self.nodes = np.zeros((0, 15), dtype='int32')

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        eid = integer(card, 1, 'eid')
        pid = integer(card, 2, 'pid')
        nids = (
            integers(card, 3, 9, 'nid%d') +
            integers_or_blank(card, 9, 18, 'nid%d', default=0, istart_name=7)
        )
        assert len(card) <= 18, f'len(CPENTA card) = {len(card):d}\ncard={card}'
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
        nodes = np.zeros((ncards, 15), dtype=idtype)
        assert ncards > 0, ncards
        for icard, card in enumerate(self.cards):
            (eid, pid, nids, ifilei, comment) = card
            ifile[icard] = ifilei
            element_id[icard] = eid
            property_id[icard] = pid
            nodes[icard, :] = nids
        self._save(element_id, property_id, nodes, ifile=ifile)

    @property
    def base_nodes(self) -> np.ndarray:
        base_nodes = self.nodes[:, :6]
        return base_nodes

    @property
    def midside_nodes(self) -> np.ndarray:
        midside_nodes = self.nodes[:, 6:]
        if midside_nodes.shape[1] == 0:
            return midside_nodes
        assert midside_nodes.shape[1] == 9, midside_nodes.shape
        return midside_nodes

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        if size == 8:
            self.write_file_8(bdf_file, write_card_header=write_card_header)
            return
        if self._write_file_16_base(bdf_file):
            return

        base_nodes = self.base_nodes
        midside_nodes = self.midside_nodes
        assert base_nodes.min() > 0, (base_nodes.min(), base_nodes.max())

        element_ids = array_str(self.element_id, size=size)
        property_ids = array_str(self.property_id, size=size)
        #card_name = 'CPENTA' if size == 8 else 'CPENTA*'
        base_nodes_str = array_str(base_nodes, size=size)
        if midside_nodes.shape[1] == 0:
            #if size == 8:
            for eid, pid, nodes in zip(element_ids, property_ids, base_nodes_str):
                #msg1 = (
                    #f'{card_name:<8s}{eid:>8s}{pid:>8s}{nodes[0]:>8s}'
                    #f'{nodes[1]:>8s}{nodes[2]:>8s}{nodes[3]:>8s}{nodes[4]:>8s}{nodes[5]:>8s}\n')
                msg2 = print_card([self.type, eid, pid] + nodes.tolist())
                #assert msg1 == msg2
                bdf_file.write(msg2)
            #else:
                #for eid, pid, nodes in zip(element_ids, property_ids, base_nodes_str):
                    #msg1 = (
                        #f'{card_name:<8s}{eid:>16s}{pid:>16s}{nodes[0]:>16s}{nodes[1]:>16s}\n'
                        #f'{"*":<8s}{nodes[2]:>16s}{nodes[3]:>16s}{nodes[4]:>16s}{nodes[5]:>16s}\n')
                    #msg2 = print_card([self.type, eid, pid] + nodes.tolist())
                    #assert msg1 == msg2
                    #lines.append(msg2)
        else:
            #midside_nodes_str = array_default_int(midside_nodes, default=0, size=size)
            nodes_str = array_default_int(self.nodes, default=0, size=size)
            for eid, pid, nodes in zip(element_ids, property_ids, nodes_str):
                msg = print_card([self.type, eid, pid] + nodes.tolist())
                bdf_file.write(msg)
        return

    def volume(self):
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
        volume = volume_cpenta(n1, n2, n3, n4, n5, n6)

        ielem, xyz_quad = self._quadratic_xyz()
        if len(ielem):
            volume[ielem] = volume_cpenta15(xyz_quad)
        return volume

    def consistent_mass_matrix(self) -> np.ndarray:
        """Returns (nelements, ndof, ndof) consistent mass matrix."""
        xyz = self.model.grid.xyz_cid0()
        nid = self.model.grid.node_id
        rho = self.rho()
        midside_nodes = self.midside_nodes
        has_midside = midside_nodes.shape[1] > 0 and midside_nodes.max() > 0

        if has_midside:
            inode = np.searchsorted(nid, self.nodes)
            all_xyz = xyz[inode]
            return consistent_mass_cpenta15(all_xyz, rho)

        inode = np.searchsorted(nid, self.base_nodes)
        all_xyz = xyz[inode]
        return consistent_mass_cpenta6(all_xyz, rho)

    def centroid(self) -> np.ndarray:
        xyz = self.model.grid.xyz_cid0()
        nid = self.model.grid.node_id
        nodes = self.base_nodes
        #nelements = nodes.shape[0]

        inode = np.searchsorted(nid, nodes)
        n1 = xyz[inode[:, 0], :]
        n2 = xyz[inode[:, 1], :]
        n3 = xyz[inode[:, 2], :]
        n4 = xyz[inode[:, 3], :]
        n5 = xyz[inode[:, 4], :]
        n6 = xyz[inode[:, 5], :]
        centroid = (n1 + n2 + n3 + n4 + n5 + n6) / 6
        return centroid

    def center_of_mass(self) -> np.ndarray:
        return _hexa_center_of_mass(self, [0, 1, 2, 2, 3, 4, 5, 5])

    def element_coordinate_system(self) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Returns (centroid, xe, ye, ze) each (nelements, 3)."""
        xyz = self.model.grid.xyz_cid0()
        nid = self.model.grid.node_id
        return _solid_element_coordinate_system_from_nodes(
            xyz, nid, self.base_nodes, _W_CPENTA)

    def material_coordinate_system(self) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Returns (centroid, xm, ym, zm) each (nelements, 3).

        Uses PSOLID CORDM to determine the material coordinate system.
        """
        return _solid_material_coordinate_system_from_nodes(
            self.model, self.element_id, self.property_id,
            self.base_nodes, _W_CPENTA)

    def quality(self) -> Quality:
        out = penta_quality(self)
        return out

    def jacobian_ratio(self) -> np.ndarray:
        """min(det J) / max(|det J|) at the corner nodes; 1.0 is ideal"""
        return penta_jacobian_ratio(self.model.grid, self.nodes)


class CPYRAM(SolidElement):
    nnode = 13
    nnode_base = 5
    _midside_edges = [
        (0, 1), (1, 2), (2, 3), (3, 0),
        (0, 4), (1, 4), (2, 4), (3, 4)]
    def clear(self) -> None:
        self.n = 0
        self.nodes = np.zeros((0, 13), dtype='int32')

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        eid = integer(card, 1, 'eid')
        pid = integer(card, 2, 'pid')
        nids = (
            integers(card, 3, 8, 'nid%d') +
            integers_or_blank(card, 8, 16, 'nid%d', default=0, istart_name=6)
        )
        assert len(card) <= 16, f'len(CPYRAM13 1card) = {len(card):d}\ncard={card}'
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
        nodes = np.zeros((ncards, 13), dtype=idtype)
        for icard, card in enumerate(self.cards):
            (eid, pid, nids, ifilei, comment) = card
            ifile[icard] = ifilei
            element_id[icard] = eid
            property_id[icard] = pid
            nodes[icard, :] = nids
        self._save(element_id, property_id, nodes, ifile=ifile)

    @property
    def base_nodes(self) -> np.ndarray:
        base_nodes = self.nodes[:, :5]
        return base_nodes

    @property
    def midside_nodes(self) -> np.ndarray:
        midside_nodes = self.nodes[:, 5:]
        if midside_nodes.shape[1] == 0:
            return midside_nodes
        assert midside_nodes.shape[1] == 8, midside_nodes.shape
        return midside_nodes

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        if size == 8:
            self.write_file_8(bdf_file, write_card_header=write_card_header)
            return
        if self._write_file_16_base(bdf_file):
            return

        base_nodes = self.base_nodes
        midside_nodes = self.midside_nodes
        assert midside_nodes.shape[1] in [0, 8], midside_nodes.shape
        assert base_nodes.min() > 0, (base_nodes.min(), base_nodes.max())

        if midside_nodes.shape[1] == 0:
            for eid, pid, nodes in zip(self.element_id, self.property_id, base_nodes):
                msg = print_card(['CPYRAM', eid, pid] + nodes.tolist())
                bdf_file.write(msg)
        else:
            for eid, pid, nodes in zip(self.element_id, self.property_id, self.nodes):
                msg = print_card(['CPYRAM', eid, pid] + nodes.tolist())
                bdf_file.write(msg)
        return

    def volume(self):
        xyz = self.model.grid.xyz_cid0()
        nid = self.model.grid.node_id
        nodes = self.base_nodes
        inode = np.searchsorted(nid, nodes)
        n1 = xyz[inode[:, 0], :]
        n2 = xyz[inode[:, 1], :]
        n3 = xyz[inode[:, 2], :]
        n4 = xyz[inode[:, 3], :]
        n5 = xyz[inode[:, 4], :]
        volume = volume_cpyram(n1, n2, n3, n4, n5)

        ielem, xyz_quad = self._quadratic_xyz()
        if len(ielem):
            volume[ielem] = volume_cpyram13(xyz_quad)
        return volume

    def consistent_mass_matrix(self) -> np.ndarray:
        """Returns (nelements, ndof, ndof) consistent mass matrix."""
        xyz = self.model.grid.xyz_cid0()
        nid = self.model.grid.node_id
        rho = self.rho()
        midside_nodes = self.midside_nodes
        has_midside = midside_nodes.shape[1] > 0 and midside_nodes.max() > 0

        if has_midside:
            inode = np.searchsorted(nid, self.nodes)
            all_xyz = xyz[inode]
            return consistent_mass_cpyram13(all_xyz, rho)

        inode = np.searchsorted(nid, self.base_nodes)
        all_xyz = xyz[inode]
        return consistent_mass_cpyram5(all_xyz, rho)

    def centroid(self) -> np.ndarray:
        xyz = self.model.grid.xyz_cid0()
        nid = self.model.grid.node_id
        nodes = self.base_nodes
        #nelements = nodes.shape[0]

        inode = np.searchsorted(nid, nodes)
        n1 = xyz[inode[:, 0], :]
        n2 = xyz[inode[:, 1], :]
        n3 = xyz[inode[:, 2], :]
        n4 = xyz[inode[:, 3], :]
        n5 = xyz[inode[:, 4], :]
        centroid = (n1 + n2 + n3 + n4 + n5) / 5
        return centroid

    def center_of_mass(self) -> np.ndarray:
        return _hexa_center_of_mass(self, [0, 1, 2, 3, 4, 4, 4, 4])

    def element_coordinate_system(self) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Returns (centroid, xe, ye, ze) each (nelements, 3)."""
        xyz = self.model.grid.xyz_cid0()
        nid = self.model.grid.node_id
        return _solid_element_coordinate_system_from_nodes(
            xyz, nid, self.base_nodes, _W_CPYRAM, is_pyram=True)

    def material_coordinate_system(self) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Returns (centroid, xm, ym, zm) each (nelements, 3).

        Uses PSOLID CORDM to determine the material coordinate system.
        """
        return _solid_material_coordinate_system_from_nodes(
            self.model, self.element_id, self.property_id,
            self.base_nodes, _W_CPYRAM, is_pyram=True)

    def quality(self) -> Quality:
        out = pyram_quality(self)
        return out

    def jacobian_ratio(self) -> np.ndarray:
        """min(det J) / max(|det J|) at the corner nodes; 1.0 is ideal"""
        return pyram_jacobian_ratio(self.model.grid, self.nodes)


class SolidHex(SolidElement):
    nnode_base = 8
    nnode = 20
    _midside_edges = [
        (0, 1), (1, 2), (2, 3), (3, 0),
        (0, 4), (1, 5), (2, 6), (3, 7),
        (4, 5), (5, 6), (6, 7), (7, 4)]
    def clear(self) -> None:
        self.n = 0
        self.nodes = np.zeros((0, 20), dtype='int32')

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        eid = integer(card, 1, 'eid')
        pid = integer(card, 2, 'pid')
        nids = (
            integers(card, 3, 11, 'nid%d') +
            integers_or_blank(card, 11, 23, 'nid%d', default=0, istart_name=9)
        )
        assert len(card) <= 23, f'len(CHEXA20 card) = {len(card):d}\ncard={card}'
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
        for icard, card in enumerate(self.cards):
            (eid, pid, nids, ifilei, commenti) = card
            ifile[icard] = ifilei
            element_id[icard] = eid
            property_id[icard] = pid
            nodes[icard, :] = nids
        self._save(element_id, property_id, nodes, ifile=ifile)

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

    def faces(self, sort_faces: bool=False):
        """TODO: support quadratic faces"""
        base_nodes = self.base_nodes
        n1 = base_nodes[:, 0]
        n2 = base_nodes[:, 1]
        n3 = base_nodes[:, 2]
        n4 = base_nodes[:, 3]
        n5 = base_nodes[:, 4]
        n6 = base_nodes[:, 5]
        n7 = base_nodes[:, 6]
        n8 = base_nodes[:, 7]
        # get faces
        face1 = np.column_stack([n1, n2, n3, n4])
        face2 = np.column_stack([n1, n2, n6, n5])
        face3 = np.column_stack([n2, n3, n7, n6])
        face4 = np.column_stack([n3, n4, n8, n7])
        face5 = np.column_stack([n4, n1, n5, n8])
        face6 = np.column_stack([n5, n6, n7, n8])
        faces = np.vstack([face1, face2, face3, face4, face5, face6])

        if sort_faces:
            pass
            # "sort" faces to start from the min

            # "sort" faces to be positively increasing
            #face_a = face[:, 1]
            #face_b = face[:, -1]

        #1: [nodes[0], nodes[1], nodes[2], nodes[3]],  # 1 2 3 4
        #2: [nodes[0], nodes[1], nodes[5], nodes[4]],  # 1 2 6 5
        #3: [nodes[1], nodes[2], nodes[6], nodes[5]],  # 2 3 7 6
        #4: [nodes[2], nodes[3], nodes[7], nodes[6]],  # 3 4 8 7
        #5: [nodes[3], nodes[0], nodes[4], nodes[7]],  # 4 1 5 8
        #6: [nodes[4], nodes[5], nodes[6], nodes[7]],  # 5 6 7 8
        return faces

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)
        if size == 8:
            self.write_file_8(bdf_file, write_card_header=write_card_header)
            return
        if self._write_file_16_base(bdf_file):
            return

        base_nodes = self.base_nodes
        midside_nodes = self.midside_nodes
        assert base_nodes.min() > 0, (base_nodes.min(), base_nodes.max())

        if midside_nodes.shape[1] == 0:
            for eid, pid, nodes in zip(self.element_id, self.property_id, base_nodes):
                msg = print_card([self.type, eid, pid] + nodes.tolist())
                bdf_file.write(msg)
        else:
            for eid, pid, nodes in zip(self.element_id, self.property_id, self.nodes):
                msg = print_card([self.type, eid, pid] + nodes.tolist())
                bdf_file.write(msg)
        return

    def centroid(self) -> np.ndarray:
        centroid = chexa_centroid(self)
        return centroid

    def center_of_mass(self) -> np.ndarray:
        return _hexa_center_of_mass(self, [0, 1, 2, 3, 4, 5, 6, 7])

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

        ielem, xyz_quad = self._quadratic_xyz()
        if len(ielem):
            volume[ielem] = volume_chexa20(xyz_quad)
        return volume

    def consistent_mass_matrix(self) -> np.ndarray:
        """Returns (nelements, ndof, ndof) consistent mass matrix."""
        xyz = self.model.grid.xyz_cid0()
        nid = self.model.grid.node_id
        rho = self.rho()
        midside_nodes = self.midside_nodes
        has_midside = midside_nodes.shape[1] > 0 and midside_nodes.max() > 0

        if has_midside:
            inode = np.searchsorted(nid, self.nodes)
            all_xyz = xyz[inode]
            return consistent_mass_chexa20(all_xyz, rho)

        inode = np.searchsorted(nid, self.base_nodes)
        all_xyz = xyz[inode]
        return consistent_mass_chexa8(all_xyz, rho)

    def element_coordinate_system(self) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Returns (centroid, xe, ye, ze) each (nelements, 3)."""
        xyz = self.model.grid.xyz_cid0()
        nid = self.model.grid.node_id
        return _solid_element_coordinate_system_from_nodes(
            xyz, nid, self.base_nodes, _W_CHEXA)

    def material_coordinate_system(self) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Returns (centroid, xm, ym, zm) each (nelements, 3).

        Uses PSOLID CORDM to determine the material coordinate system.
        """
        return _solid_material_coordinate_system_from_nodes(
            self.model, self.element_id, self.property_id,
            self.base_nodes, _W_CHEXA)

    def quality(self) -> Quality:
        out = chexa_quality(self)
        return out

    def jacobian_ratio(self) -> np.ndarray:
        """min(det J) / max(|det J|) at the corner nodes; 1.0 is ideal"""
        return hexa_jacobian_ratio(self.model.grid, self.nodes)

class CPENTCZ(SolidPenta):
    """NX cohesive zone"""
    @property
    def allowed_properties(self) -> list[Any]:
        model = self.model
        allowed_properties = [model.psolcz]
        return [prop for prop in allowed_properties if prop.n > 0]
class CHEXCZ(SolidHex):
    """NX cohesive zone"""
    @property
    def allowed_properties(self) -> list[Any]:
        model = self.model
        allowed_properties = [model.psolcz]
        return [prop for prop in allowed_properties if prop.n > 0]


class CIFPENT(SolidPenta):
    """MSC cohesive zone"""
    @property
    def allowed_properties(self) -> list[Any]:
        model = self.model
        allowed_properties = [model.pcohe]
        return [prop for prop in allowed_properties if prop.n > 0]

class CIFHEX(SolidHex):
    """MSC cohesive zone"""
    @property
    def allowed_properties(self) -> list[Any]:
        model = self.model
        allowed_properties = [model.pcohe]
        return [prop for prop in allowed_properties if prop.n > 0]

class CPENTA(SolidPenta):
    @property
    def allowed_properties(self) -> list[Any]:
        model = self.model
        allowed_properties = [model.psolid, model.plsolid, model.pcomps, model.pcompls,
                              model.pmic]  # PMIC: massless microphone
        return [prop for prop in allowed_properties if prop.n > 0]

class CHEXA(SolidHex):
    @property
    def allowed_properties(self) -> list[Any]:
        model = self.model
        allowed_properties = [model.psolid, model.plsolid, model.pcomps, model.pcompls,
                              model.pmic]  # PMIC: massless microphone
        return [prop for prop in allowed_properties if prop.n > 0]


class PSOLID(Property):
    """
    +--------+-----+-----+-------+-----+--------+---------+------+
    |    1   |  2  |  3  |   4   |  5  |    6   |    7    |   8  |
    +========+=====+=====+=======+=====+========+=========+======+
    | PSOLID | PID | MID | CORDM | IN  | STRESS |   ISOP  | FCTN |
    +--------+-----+-----+-------+-----+--------+---------+------+
    | PSOLID |  1  |     |   1   | 0   |        |         |      |
    +--------+-----+-----+-------+-----+--------+---------+------+
    | PSOLID |  2  | 100 |   6   | TWO |  GRID  | REDUCED |      |
    +--------+-----+-----+-------+-----+--------+---------+------+
    """
    _show_attributes = ['property_id', 'material_id', 'coord_id',
                        'integ', 'stress', 'isop', 'fctn']
    @Property.clear_check
    def clear(self) -> None:
        self.property_id = np.array([], dtype='int32')
        self.material_id = np.array([], dtype='int32')
        self.coord_id = np.array([], dtype='int32')

        self.integ = np.array([], dtype='|U8')
        self.stress = np.array([], dtype='|U8')
        self.isop = np.array([], dtype='|U8')
        self.fctn = np.array([], dtype='|U8')

    def slice_card_by_property_id(self, property_id: np.ndarray) -> PSOLID:
        """uses a node_ids to extract PSOLIDs"""
        iprop = self.index(property_id)
        prop = self.slice_card_by_index(iprop)
        return prop

    def __apply_slice__(self, prop: PSOLID, i: np.ndarray) -> None:  # ignore[override]
        self._slice_comment(prop, i)
        prop.ifile = self.ifile[i]
        prop.property_id = self.property_id[i]
        prop.material_id = self.material_id[i]
        prop.coord_id = self.coord_id[i]
        prop.integ = self.integ[i]
        prop.stress = self.stress[i]
        prop.isop = self.isop[i]
        prop.fctn = self.fctn[i]
        prop.n = len(i)

    def add(self, pid: int, mid: int, cordm: int=0,
            integ: Optional[str|int]=None,
            stress: Optional[str]='',
            isop: Optional[str]='',
            fctn: str='SMECH', ifile: int=0, comment: str='') -> int:
        if integ is None:
            integ = ''
        if stress is None:
            stress = ''
        if isop is None:
            isop = ''
        self.cards.append((pid, mid, cordm, integ, stress, isop, fctn,
                           ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        pid = integer(card, 1, 'pid')
        fctn = string_or_blank(card, 7, 'fctn', default='SMECH')
        if fctn == 'PFLUIDEX':
            # NX: fluid properties come from the ACTEMP file; MID is blank (stored as 0)
            mid = integer_or_blank(card, 2, 'mid', default=0)
        else:
            mid = integer(card, 2, 'mid')
        # NX QRG: blank CORDM = 0 (basic); -1 is the element frame
        cordm = integer_or_blank(card, 3, 'cordm', default=0)
        integ = integer_string_or_blank(card, 4, 'integ', default='')
        stress = integer_string_or_blank(card, 5, 'stress', default='')
        isop = integer_string_or_blank(card, 6, 'isop', default='')
        assert len(card) <= 8, f'len(PSOLID card) = {len(card):d}\ncard={card}'

        self.cards.append((pid, mid, cordm, integ, stress, isop, fctn,
                           ifile, comment))
        self.n += 1
        return self.n - 1

    @Property.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        ifile = np.zeros(ncards, dtype='int32')
        property_id = np.zeros(ncards, dtype='int32')
        material_id = np.zeros(ncards, dtype='int32')
        coord_id = np.zeros(ncards, dtype='int32')

        integ = np.full(ncards, '', dtype='|U8')
        stress = np.full(ncards, '', dtype='|U8')
        isop = np.full(ncards, '', dtype='|U8')
        fctn = np.full(ncards, '', dtype='|U8')

        for icard, card in enumerate(self.cards):
            (pid, mid, cordm, integi, stressi, isopi, fctni, ifilei, comment) = card
            if integi == 0:
                integi = '0'
            elif integi == 1:
                integi = '1'
            elif integi == 2:
                integi = 'TWO'
            elif integi == 3:
                integi = 'THREE'

            if stressi == 0:
                stressi = '0' # TODO: not 100%
            elif stressi == 1:
                stressi = 'GAUSS'

            if isopi == 0:
                isopi = '0'
            elif isopi == 1:
                isopi = 'FULL'
            elif isopi == 2:
                isopi = 'TWO'
            elif isopi == 3:
                isopi = 'THREE'

            property_id[icard] = pid
            material_id[icard] = mid
            coord_id[icard] = cordm

            assert isinstance(integi, str), integi
            assert isinstance(stressi, str), stressi
            assert isinstance(isopi, str), isopi
            assert isinstance(fctni, str), fctni
            integ[icard] = integi
            stress[icard] = stressi
            isop[icard] = isopi
            fctn[icard] = fctni
        self._save(property_id, material_id, coord_id, integ, stress, isop, fctn,
                   ifile=ifile)
        self.sort()
        self.cards = []

    def _save(self, property_id, material_id, coord_id, integ, stress, isop, fctn,
              ifile=None, comment=None):
        ncards = len(property_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.property_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            property_id = np.hstack([self.property_id, property_id])
            material_id = np.hstack([self.material_id, material_id])
            coord_id = np.hstack([self.coord_id, coord_id])
            integ = np.hstack([self.integ, integ])
            stress = np.hstack([self.stress, stress])
            isop = np.hstack([self.isop, isop])
            fctn = np.hstack([self.fctn, fctn])

        ncards = len(property_id)
        save_ifile_comment(self, ifile, comment)
        self.property_id = property_id
        self.material_id = material_id
        self.coord_id = coord_id

        #assert isinstance(integ, str), integ
        #assert isinstance(stress, str), stress
        #assert isinstance(isop, str), isop
        #assert isinstance(fctn, str), fctn
        self.integ = integ
        self.stress = stress
        self.isop = isop
        self.fctn = fctn
        self.n = ncards

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['material_id'].append(self.material_id)
        used_dict['coord_id'].append(self.coord_id[self.coord_id >= 0])

    def geom_check(self, missing: dict[str, np.ndarray]):
        model = self.model
        cid = model.coord.coord_id
        mids = hstack_msg([mat.material_id for mat in self.allowed_materials],
                          msg=f'no solid materials for {self.type}')
        ucoord_id = np.unique(self.coord_id)
        ucoord_id = np.setdiff1d(ucoord_id, [-1])
        mids.sort()
        # FCTN=PFLUIDEX has no MID (stored as 0)
        material_id = self.material_id[self.material_id > 0]
        geom_check(self,
                   missing,
                   coord=(cid, ucoord_id),
                   material_id=(mids, material_id))

    @property
    def integ_int(self) -> np.ndarray:
        mapper = {
            '': 0,
            '0': 0,
            'BUBBLE': 0,
            'REDUCED': 0,
            '1': 1,
            'GAUSS': 1,
            'FULL': 1,
            '2': 2,
            'TWO': 2,
            '3': 3,
            'THREE': 3,
        }
        return np.array([mapper.get(str(integi).strip(), 0) for integi in self.integ], dtype='int64')

    @property
    def isop_int(self) -> np.ndarray:
        mapper = {
            '': 0,
            '0': 0,
            'REDUCED': 0,
            '1': 1,
            'FULL': 1,
            '2': 2,
            'TWO': 2,
            '3': 3,
            'THREE': 3,
        }
        return np.array([mapper.get(str(isopi).strip(), 0) for isopi in self.isop], dtype='int64')

    @property
    def stress_int(self) -> np.ndarray:
        mapper = {
            '': 0,
            '0': 0,
            'GRID': 0,
            '1': 1,
            'GAUSS': 1,
        }
        return np.array([mapper.get(str(stressi).strip(), 0) for stressi in self.stress], dtype='int64')

    @property
    def max_id(self) -> int:
        return max(self.property_id.max(), self.material_id.max(), self.coord_id.max())

    def write_h5(self, h5file, property_group):
        nprop = len(self.property_id)
        if nprop == 0:
            return
        from tables import Int64Col, StringCol
        h5_dict = {
            'PID': Int64Col(pos=0),
            'MID': Int64Col(pos=1),
            'CORDM': Int64Col(pos=2),
            'IN': Int64Col(pos=3),
            'STRESS': Int64Col(pos=4),
            'ISOP': Int64Col(pos=5),
            'FCTN': StringCol(4, pos=6),
            'DOMAIN_ID': Int64Col(pos=7),
        }
        table = h5file.create_table(property_group, 'PSOLID', h5_dict)
        arr = np.empty(nprop, dtype=table.dtype)
        arr["PID"] = self.property_id
        arr["MID"] = self.material_id
        arr["CORDM"] = self.coord_id
        arr["IN"] = self.integ_int
        arr["STRESS"] = self.stress_int
        arr["ISOP"] = self.isop_int
        arr["FCTN"] = self.fctn
        arr["DOMAIN_ID"] = np.ones(nprop, dtype='int64')
        table.append(arr)

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        n = len(self.property_id)
        if n == 0:
            return
        print_card, size = get_print_card_size(size, self.max_id)

        is_simple = (
            bool(np.all(self.integ == '')) and
            bool(np.all(self.stress == '')) and
            bool(np.all(self.isop == '')) and
            bool(np.all((self.fctn == 'SMECH') | (self.fctn == '')))
        )
        if is_simple:
            has_cid = bool(np.any(self.coord_id != 0))
            chunk = 65_536
            if size == 8:
                width = 33 if has_cid else 25
                line_buf = np.full((min(n, chunk), width), 32, dtype=np.uint8)
                line_buf[:, 0:6] = np.frombuffer(b'PSOLID', dtype=np.uint8)
                line_buf[:, width - 1] = 10
                for i0 in range(0, n, chunk):
                    i1 = min(i0 + chunk, n)
                    m = i1 - i0
                    lb = line_buf[:m]
                    lb[:, 8:16] = array_int_8_ascii(self.property_id[i0:i1])
                    lb[:, 16:24] = array_int_8_ascii(self.material_id[i0:i1])
                    if has_cid:
                        lb[:, 24:32] = array_int_8_ascii(self.coord_id[i0:i1], default=0)
                    bdf_file.write(lb.tobytes().decode('ascii'))
            else:
                width = 59 if has_cid else 43
                line_buf = np.full((min(n, chunk), width), 32, dtype=np.uint8)
                line_buf[:, 0:7] = np.frombuffer(b'PSOLID*', dtype=np.uint8)
                line_buf[:, width - 3] = 10
                line_buf[:, width - 2] = 42
                line_buf[:, width - 1] = 10
                for i0 in range(0, n, chunk):
                    i1 = min(i0 + chunk, n)
                    m = i1 - i0
                    lb = line_buf[:m]
                    lb[:, 8:24] = array_int_16_ascii(self.property_id[i0:i1])
                    lb[:, 24:40] = array_int_16_ascii(self.material_id[i0:i1])
                    if has_cid:
                        lb[:, 40:56] = array_int_16_ascii(self.coord_id[i0:i1], default=0)
                    bdf_file.write(lb.tobytes().decode('ascii'))
            return

        property_id = array_str(self.property_id, size=size)
        material_id = array_str(self.material_id, size=size)
        fctns = array_default_str(self.fctn, default='SMECH', size=size)
        coord_id = array_default_int(self.coord_id, default=0, size=size)
        for pid, mid, cordm, integ, stress, isop, fctn in zip(property_id, material_id, coord_id,
                                                              self.integ, self.stress, self.isop, fctns):
            #fctn = set_blank_if_default(fctn, 'SMECH')
            if fctn.strip() == 'PFLUIDEX' and mid.strip() == '0':
                mid = None
            fields = ['PSOLID', pid, mid, cordm, integ, stress, isop, fctn]
            bdf_file.write(print_card(fields))
        return

    @property
    def allowed_materials(self) -> list[Any]:
        """TODO: what about SOL 200 or undefined case control decks?"""
        #MAT1, MAT3, MAT4, MAT5, MAT9, MAT10,
        #MAT10C, MATF10C, MAT11, or MATPOR
        model = self.model
        if model.is_thermal:
            all_materials = [model.mat4, model.mat5]
        else:
            # MAT10C/MATPOR: fluid/porous (FCTN=PFLUID); MATF10C shares the MAT10C id
            all_materials = [model.mat1, model.mat9, model.mat10, model.mat11,
                             model.mat10c, model.matpor]
        materials = [mat for mat in all_materials if mat.n > 0]
        assert len(materials) > 0, f'{self.type}: all_allowed_materials={all_materials}\nall_materials={self.model.material_cards}'
        return materials

    def rho(self) -> np.ndarray:
        rho = get_density_from_material(self.material_id, self.allowed_materials)
        return rho


class PLSOLID(Property):
    """
    Defines a fully nonlinear (i.e., large strain and large rotation)
    hyperelastic solid element.

    +---------+-----+-----+-----+
    |    1    |  2  |  3  |  4  |
    +=========+=====+=====+=====+
    | PLSOLID | PID | MID | STR |
    +---------+-----+-----+-----+
    | PLSOLID |  20 |  21 |     |
    +---------+-----+-----+-----+
    """
    _show_attributes = ['property_id', 'material_id', 'stress_strain']
    @Property.clear_check
    def clear(self) -> None:
        self.property_id = np.array([], dtype='int32')
        self.material_id = np.array([], dtype='int32')
        self.stress_strain = np.array([], dtype='|U4')

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['material_id'].append(self.material_id)

    def __apply_slice__(self, prop: PLSOLID, i: np.ndarray) -> None:  # ignore[override]
        self._slice_comment(prop, i)
        prop.ifile = self.ifile[i]
        prop.property_id = self.property_id[i]
        prop.material_id = self.material_id[i]
        prop.stress_strain = self.stress_strain[i]
        prop.n = len(i)

    def add(self, pid, mid, stress_strain='GRID', ge=0.,
            ifile: int=0, comment: str='') -> int:
        self.cards.append((pid, mid, stress_strain, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """
        Adds a PLSOLID card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        pid = integer(card, 1, 'pid')
        mid = integer(card, 2, 'mid')
        stress_strain = string_or_blank(card, 3, 'stress_strain', 'GRID')
        assert len(card) <= 4, f'len(PLSOLID card) = {len(card):d}\ncard={card}'
        self.cards.append((pid, mid, stress_strain, ifile, comment))
        self.n += 1
        return self.n - 1

    @Property.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        self.ifile = np.zeros(ncards, dtype='int32')
        self.property_id = np.zeros(ncards, dtype='int32')
        self.material_id = np.zeros(ncards, dtype='int32')
        self.stress_strain = np.zeros(ncards, dtype='|U4')

        for icard, card in enumerate(self.cards):
            (pid, mid, stress_strain, ifilei, comment) = card
            assert isinstance(stress_strain, str), stress_strain
            self.ifile[icard] = ifilei
            self.property_id[icard] = pid
            self.material_id[icard] = mid
            self.stress_strain[icard] = stress_strain
        self.sort()
        self.cards = []

    def geom_check(self, missing: dict[str, np.ndarray]):
        mids = hstack_msg([mat.material_id for mat in self.allowed_materials],
                          msg=f'no solid materials for {self.type}')
        mids.sort()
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
        print_card, size = get_print_card_size(size, self.max_id)

        property_ids = array_str(self.property_id, size=size)
        material_ids = array_str(self.material_id, size=size)
        stress_strains = array_default_str(self.stress_strain, default='GRID', size=size)
        for pid, mid, stress_strain in zip(property_ids, material_ids, stress_strains):
            fields = ['PLSOLID', pid, mid, stress_strain]
            bdf_file.write(print_card(fields))
        return

    @property
    def all_materials(self) -> list[Any]:
        model = self.model
        #if model.is_thermal:
            #materials = []
            #return [mat for mat in [model.mat4, model.mat5] if mat.n > 0]
        #else:
            #materials = []
            #return [mat for mat in [model.mat1, model.mat9, model.mat10, model.mat11] if mat.n > 0]

        #Identification number of a MATHP or MATHE entry.
        materials = [model.mathp, #model.mathe,
                     ]

        #3. For SOL 106, MID must refer to a MATHP entry.
        return materials

    @property
    def allowed_materials(self) -> list[Any]:
        """TODO: what about SOL 200 or undefined case control decks?"""
        #MAT1, MAT3, MAT4, MAT5, MAT9, MAT10,
        #MAT10C, MATF10C, MAT11, or MATPOR
        model = self.model
        all_materials = self.all_materials
        materials = [mat for mat in all_materials if mat.n > 0]
        assert len(materials) > 0, f'{self.type}: all_allowed_materials={all_materials}\nall_materials={model.material_cards}'
        return materials

    def rho(self) -> np.ndarray:
        rho = get_density_from_material(self.material_id, self.allowed_materials)
        return rho


class PSOLCZ(Property):
    """
    Defines the properties of cohesive elements
    (CHEXCZ and CPENTCZ entries).

    +---------+-----+-----+-------+-------+
    |    1    |  2  |  3  |   4   |   4   |
    +=========+=====+=====+=======+=======+
    |  PSOLCZ | PID | MID | CORDM | THICK |
    +---------+-----+-----+-------+-------+
    |  PSOLCZ |  20 |  21 |   3   |  0.75 |
    +---------+-----+-----+-------+-------+

    NX 2019.2
    """
    @Property.clear_check
    def clear(self) -> None:
        self.property_id = np.array([], dtype='int32')
        self.material_id = np.array([], dtype='int32')
        self.mcid = np.array([], dtype='int32')
        self.thickness = np.array([], dtype=self.model.fdtype)

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['material_id'].append(self.material_id)
        used_dict['coord_id'].append(self.mcid)

    def __apply_slice__(self, prop: PSOLCZ, i: np.ndarray) -> None:  # ignore[override]
        self._slice_comment(prop, i)
        prop.ifile = self.ifile[i]
        prop.property_id = self.property_id[i]
        prop.material_id = self.material_id[i]
        prop.mcid = self.mcid[i]
        prop.thickness = self.thickness[i]
        prop.n = len(i)

    def add(self, pid: int, mid: int, thickness: float,
            mcid: int=0, ifile: int=0, comment: str='') -> int:
        self.cards.append((pid, mid, mcid, thickness, ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """
        Adds a PLSOLCZ card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card
        """
        pid = integer(card, 1, 'pid')
        mid = integer(card, 2, 'mid')
        mcid = integer_or_blank(card, 3, 'mcid', default=0)
        thickness = double(card, 4, 'thickness')
        assert len(card) <= 5, f'len(PSOLCZ card) = {len(card):d}\ncard={card}'
        self.cards.append((pid, mid, mcid, thickness, ifile, comment))
        self.n += 1
        return self.n - 1

    @Property.parse_cards_check
    def parse_cards(self) -> None:
        ncards = len(self.cards)
        idtype = self.model.idtype
        ifile = np.zeros(ncards, dtype='int32')
        property_id = np.zeros(ncards, dtype=idtype)
        material_id = np.zeros(ncards, dtype=idtype)
        mcid = np.zeros(ncards, dtype=idtype)
        thickness = np.zeros(ncards, dtype=self.model.fdtype)

        for icard, card in enumerate(self.cards):
            (pid, mid, mcidi, thicknessi, ifilei, commenti) = card
            ifile[icard] = ifilei
            property_id[icard] = pid
            material_id[icard] = mid
            mcid[icard] = mcidi
            thickness[icard] = thicknessi
        self._save(property_id, material_id, mcid, thickness,
                   ifile=ifile)
        self.sort()
        self.cards = []

    def _save(self, property_id, material_id, mcid, thickness,
              ifile=None, comment=None) -> None:
        ncards = len(property_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.property_id):
            ifile = np.hstack([self.ifile, ifile])
            property_id = np.hstack([self.property_id, property_id])
            material_id = np.hstack([self.material_id, material_id])
            mcid = np.hstack([self.mcid, mcid])
            thickness = np.hstack([self.thickness, thickness])
        save_ifile_comment(self, ifile, comment)
        self.property_id = property_id
        self.material_id = material_id
        self.mcid = mcid
        self.thickness = thickness

    def geom_check(self, missing: dict[str, np.ndarray]):
        mids = hstack_msg([mat.material_id for mat in self.allowed_materials],
                          msg=f'no solid materials for {self.type}')
        mids.sort()
        geom_check(self,
                   missing,
                   material_id=(mids, self.material_id))

    @property
    def max_id(self) -> int:
        return max(self.property_id.max(), self.material_id.max(), self.mcid.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)

        property_ids = array_str(self.property_id, size=size)
        material_ids = array_str(self.material_id, size=size)
        for pid, mid, mcidi, thicknessi in zip(property_ids, material_ids, self.mcid, self.thickness):
            fields = ['PSOLCZ', pid, mid, mcidi, thicknessi]
            bdf_file.write(print_card(fields))
        return

    @property
    def all_materials(self) -> list[Any]:
        model = self.model
        materials = [model.mat1, model.mat11, #model.matcz,
                     ]
        return materials

    @property
    def allowed_materials(self) -> list[Any]:
        """TODO: what about SOL 200 or undefined case control decks?"""
        #MAT1, MAT3, MAT4, MAT5, MAT9, MAT10,
        #MAT10C, MATF10C, MAT11, or MATPOR
        model = self.model
        all_materials = self.all_materials
        materials = [mat for mat in all_materials if mat.n > 0]
        assert len(materials) > 0, f'{self.type}: all_allowed_materials={all_materials}\nall_materials={model.material_cards}'
        return materials

    def rho(self) -> np.ndarray:
        rho = get_density_from_material(self.material_id, self.allowed_materials)
        return rho


class PCOMPS(Property):
    @Property.clear_check
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.property_id = np.array([], dtype='int32')
        self.material_id = np.array([], dtype='int32')
        self.coord_id = np.array([], dtype='int32')
        self.psdir = np.array([], dtype='int32')
        self.sb = np.array([], dtype=fdtype)
        self.nb = np.array([], dtype=fdtype)
        self.tref = np.array([], dtype=fdtype)
        self.ge = np.array([], dtype=fdtype)

        self.global_ply_id = np.array([], dtype='int32')
        self.material_id = np.array([], dtype='int32')
        self.thickness = np.array([], dtype=fdtype)
        self.theta = np.array([], dtype=fdtype)

        self.failure_theory = np.array([], dtype='|U8')
        self.interlaminar_failure_theory = np.array([], dtype='|U8')
        self.sout = np.array([], dtype='|U8')

    def add(self, pid: int,
            global_ply_ids: list[int],
            mids: list[int],
            thicknesses: list[float],
            thetas: list[float],
            cordm: int=0, psdir: int=13,
            sb: Optional[float]=None,
            nb: Optional[float]=None,
            tref: float=0.0, ge: float=0.0,
            failure_theories=None, interlaminar_failure_theories=None,
            souts=None, ifile: int=0, comment: str='') -> int:
        nb = nb if nb is not None else np.nan
        sb = sb if sb is not None else np.nan

        nplies = len(mids)
        if failure_theories is None:
            failure_theories = [''] * nplies
        else:
            failure_theories = ['' if ft is None else ft for ft in failure_theories]
        if interlaminar_failure_theories is None:
            interlaminar_failure_theories = [''] * nplies
        else:
            interlaminar_failure_theories = ['' if ft is None else ft for ft in interlaminar_failure_theories]
        if souts is None:
            souts = ['NO'] * nplies

        self.cards.append((pid, cordm, psdir, sb, nb, tref, ge,
                           global_ply_ids, mids, thicknesses, thetas,
                           failure_theories, interlaminar_failure_theories, souts,
                           ifile, comment))
        self.n += 1
        return self.n - 1

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """
        Adds a PCOMPS card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card

        """
        pid = integer(card, 1, 'pid')
        cordm = integer_or_blank(card, 2, 'cordm', default=0)
        psdir = integer_or_blank(card, 3, 'psdir', default=13)
        sb = double_or_blank(card, 4, 'sb', default=np.nan)
        nb = double_or_blank(card, 5, 'nb', default=np.nan)
        tref = double_or_blank(card, 6, 'tref', default=0.0)
        ge = double_or_blank(card, 7, 'ge', default=0.0)

        nfields = len(card) - 1
        #nrows =
        ifield = 9
        global_ply_ids = []
        mids = []
        thicknesses = []
        thetas = []
        failure_theories = []
        interlaminar_failure_theories = []
        souts = []
        iply = 1
        while ifield < nfields:
            global_ply_id = integer(card, ifield, 'global_ply_id_%d' % iply)
            mid = integer(card, ifield + 1, 'mid_%d' % iply)
            t = double(card, ifield + 2, 'thickness_%d' % iply)
            theta = double(card, ifield + 3, 'theta_%d' % iply)
            ft = string_or_blank(card, ifield + 4, 'failure_theory_%d' % iply, default='')
            ift = string_or_blank(card, ifield + 5, 'interlaminar_failure_theory_%d' % iply, default='')
            sout = string_or_blank(card, ifield + 6, 'sout_%d' % iply, default='NO')
            global_ply_ids.append(global_ply_id)
            mids.append(mid)
            thicknesses.append(t)
            thetas.append(theta)
            failure_theories.append(ft)
            interlaminar_failure_theories.append(ift)

            #'HILL'  Hill failure theory.
            #'HOFF'  Hoffman failure theory.
            #'TSAI'  Tsai-Wu failure theory.
            #'STRN'  Maximum Strain failure theory.
            #'STRS'  Maximum Stress failure theory.
            #'TS'    Maximum Transverse Shear Stress failure theory.
            #'PFA'   progressive ply failure. See Remark 6.
            assert ft in {'', 'TSAI', 'HOFF', 'HILL', 'PFA', 'STRN', 'STRS', 'TS'}, f'PCOMPS pid={pid} failure_theory={ft!r}'
            assert ift in {'', 'SB', 'NB'}, f'PCOMPS pid={pid} interlaminar_failure_theory={ift!r}'
            souts.append(sout)
            iply += 1
            ifield += 8
        assert len(card) <= ifield, f'len(PCOMPS card) = {len(card):d}\ncard={card}'
        self.cards.append((pid, cordm, psdir, sb, nb, tref, ge,
                           global_ply_ids, mids, thicknesses, thetas,
                           failure_theories, interlaminar_failure_theories, souts,
                           ifile, comment))
        self.n += 1
        return self.n - 1

    @Property.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        ifile = np.zeros(ncards, dtype='int32')
        property_id = np.zeros(ncards, dtype='int32')
        coord_id = np.zeros(ncards, dtype='int32')
        psdir = np.zeros(ncards, dtype='int32')
        sb = np.zeros(ncards, dtype=fdtype)
        nb = np.zeros(ncards, dtype=fdtype)
        tref = np.zeros(ncards, dtype=fdtype)
        ge = np.zeros(ncards, dtype=fdtype)

        nlayer = np.zeros(ncards, dtype='int32')
        all_global_ply_ids = []
        all_mids = []
        all_thicknesses = []
        all_thetas = []
        all_failure_theories = []
        all_interlaminar_failure_theories = []
        all_souts = []

        for icard, card in enumerate(self.cards):
            (pid, cordm, psdiri, sbi, nbi, trefi, gei,
             global_ply_ids, mids, thicknesses, thetas,
             failure_theories, interlaminar_failure_theories, souts,
             ifilei, commenti) = card
            ifile[icard] = ifilei
            property_id[icard] = pid
            coord_id[icard] = cordm
            psdir[icard] = psdiri
            sb[icard] = sbi
            nb[icard] = nbi
            tref[icard] = trefi
            ge[icard] = gei
            nlayer[icard] = len(global_ply_ids)

            all_global_ply_ids.extend(global_ply_ids)
            all_mids.extend(mids)
            all_thicknesses.extend(thicknesses)
            all_thetas.extend(thetas)
            all_failure_theories.extend(failure_theories)
            all_interlaminar_failure_theories.extend(interlaminar_failure_theories)
            all_souts.extend(souts)
            for souti in souts:
                assert len(souti) <= 3, souti

        global_ply_id = np.array(all_global_ply_ids, dtype='int32')
        material_id = np.array(all_mids, dtype='int32')
        thickness = np.array(all_thicknesses, dtype=fdtype)
        theta = np.array(all_thetas, dtype=fdtype)
        failure_theory = np.array(all_failure_theories, dtype='|U8')
        interlaminar_failure_theory = np.array(all_interlaminar_failure_theories, dtype='|U8')
        sout = np.array(all_souts, dtype='|U3')

        self._save(property_id, global_ply_id, material_id, thickness, theta, nlayer,
                   failure_theory, interlaminar_failure_theory, sout,
                   sb, nb, psdir, tref, ge, coord_id, ifile=ifile)

        self.sort()
        self.cards = []

    def _save(self, property_id, global_ply_id, material_id, thickness, theta, nlayer,
              failure_theory, interlaminar_failure_theory, sout,
              sb, nb, psdir, tref, ge, coord_id,
              ifile=None, comment=None):
        if ifile is None:
            ncards = len(property_id)
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.property_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            property_id = np.hstack([self.property_id, property_id])
            global_ply_id = np.hstack([self.global_ply_id, global_ply_id])
            material_id = np.hstack([self.material_id, material_id])
            thickness = np.hstack([self.thickness, thickness])
            theta = np.hstack([self.theta, theta])
            nlayer = np.hstack([self.nlayer, nlayer])
            failure_theory = np.hstack([self.failure_theory, failure_theory])
            interlaminar_failure_theory = np.hstack([self.interlaminar_failure_theory, interlaminar_failure_theory])
            sout = np.hstack([self.sout, sout])
            sb = np.hstack([self.sb, sb])
            nb = np.hstack([self.nb, nb])
            psdir = np.hstack([self.psdir, psdir])
            tref = np.hstack([self.tref, tref])
            ge = np.hstack([self.ge, ge])
            coord_id = np.hstack([self.coord_id, coord_id])
        save_ifile_comment(self, ifile, comment)
        self.property_id = property_id
        self.global_ply_id = global_ply_id
        self.material_id = material_id
        self.thickness = thickness
        self.theta = theta
        self.nlayer = nlayer

        self.failure_theory = failure_theory
        self.interlaminar_failure_theory = interlaminar_failure_theory
        self.sout = sout

        self.sb = sb
        self.nb = nb
        self.psdir = psdir
        self.tref = tref
        self.ge = ge
        self.coord_id = coord_id
        self.n = len(ifile)

    def slice_card_by_property_id(self, property_id: np.ndarray) -> PCOMPS:
        """uses a property_id to extract PCOMPSs"""
        iprop = self.index(property_id)
        prop = self.slice_card_by_index(iprop)
        return prop

    def __apply_slice__(self, prop: PCOMPS, i: np.ndarray) -> None:  # ignore[override]
        prop.n = len(i)
        self._slice_comment(prop, i)
        prop.ifile = self.ifile[i]
        prop.property_id = self.property_id[i]

        prop.coord_id = self.coord_id[i]
        prop.psdir = self.psdir[i]
        prop.sb = self.sb[i]
        prop.nb = self.nb[i]
        prop.tref = self.tref[i]
        prop.ge = self.ge[i]

        ilayer = self.ilayer
        prop.global_ply_id = hslice_by_idim(i, ilayer, self.global_ply_id)
        prop.material_id = hslice_by_idim(i, ilayer, self.material_id)
        prop.thickness = hslice_by_idim(i, ilayer, self.thickness)
        prop.theta = hslice_by_idim(i, ilayer, self.theta)
        prop.failure_theory = hslice_by_idim(i, ilayer, self.failure_theory)
        prop.interlaminar_failure_theory = hslice_by_idim(i, ilayer, self.interlaminar_failure_theory)
        prop.sout = hslice_by_idim(i, ilayer, self.sout)

        prop.nlayer = self.nlayer[i]

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['material_id'].append(self.material_id)
        used_dict['coord_id'].append(self.coord_id)

    def convert(self, xyz_scale: float=1.0,
                temperature_scale: float=1.0,
                **kwargs) -> None:
        #self.sb
        #self.nb
        self.tref *= temperature_scale
        #self.ge # should be non-dimensional
        self.thickness *= xyz_scale

    @property
    def ilayer(self) -> np.ndarray:
        return make_idim(self.n, self.nlayer)

    def geom_check(self, missing: dict[str, np.ndarray]):
        cid = self.model.coord.coord_id
        # TODO: limit to the allowed material types
        mids = stack_ids(self.model.material_cards, 'material_id')
        coord_id = np.unique(self.coord_id)
        coord_id = coord_id[coord_id >= 0]
        geom_check(self,
                   missing,
                   coord=(cid, coord_id),
                   material_id=(mids, self.material_id))

    @property
    def max_id(self) -> int:
        return max(self.property_id.max(), self.coord_id.max(),
                   self.global_ply_id.max(), self.material_id.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)


        for pid, cordm, psdir, sb, nb, tref, ge, ilayer in zip(self.property_id, self.coord_id,
                                                               self.psdir, self.sb, self.nb, self.tref, self.ge, self.ilayer):
            iply0, iply1 = ilayer

            if np.isnan(sb):
                sb = None
            if np.isnan(nb):
                nb = None
            list_fields = ['PCOMPS', pid, cordm, psdir, sb,
                           nb, tref, ge, None]

            global_ply_ids = self.global_ply_id[iply0:iply1]
            mids = self.material_id[iply0:iply1]
            thicknesses = self.thickness[iply0:iply1]
            thetas = self.theta[iply0:iply1]
            failure_theories = self.failure_theory[iply0:iply1]
            interlaminar_failure_theories = self.interlaminar_failure_theory[iply0:iply1]
            souts = self.sout[iply0:iply1]
            for glply, mid, t, theta, ft, ift, sout in zip(global_ply_ids,
                                                           mids, thicknesses, thetas,
                                                           failure_theories,
                                                           interlaminar_failure_theories,
                                                           souts):
                list_fields += [glply, mid, t, theta, ft, ift, sout, None]
            bdf_file.write(print_card(list_fields))
        return

    @property
    def allowed_materials(self) -> list[Any]:
        """TODO: what about SOL 200 or undefined case control decks?"""
        model = self.model
        if model.is_thermal:
            all_materials = [model.mat4]
        else:
            all_materials = [model.mat1, model.mat10]
        materials = [mat for mat in all_materials if mat.n > 0]
        assert len(materials) > 0, f'{self.type}: all_allowed_materials={all_materials}\nall_materials={self.model.material_cards}'
        return materials

    def rho(self) -> np.ndarray:
        rho = get_density_from_material(self.material_id, self.allowed_materials)
        return rho


class PCOMPLS(Property):
    """
    +---------+------+--------+--------+--------+--------+
    | PCOMPLS |  PID | DIRECT |  CORDM |   SB   |  ANAL  |
    +---------+------+--------+--------+--------+--------+
    |         |  C8  |  BEH8  |  INT8  | BEH8H  | INT8H  |
    +---------+------+--------+--------+--------+--------+
    |         |  C20 |  BEH20 |  INT20 | BEH20H | INT20H |
    +---------+------+--------+--------+--------+--------+
    |         |  ID1 |  MID1  |   T1   | THETA1 |        |
    +---------+------+--------+--------+--------+--------+
    |         |  ID2 |  MID2  |   T2   | THETA2 |        |
    +---------+------+--------+--------+--------+--------+

    +---------+------+--------+--------+--------+--------+
    | PCOMPLS | 782  | 1      |        |        |        |
    +---------+------+--------+--------+--------+--------+
    |         | 1001 |   171  |   .3   |  12.3  |        |
    +---------+------+--------+--------+--------+--------+
    |         | 100  |   175  |   .7   |  77.7  |        |
    +---------+------+--------+--------+--------+--------+
    """
    @Property.clear_check
    def clear(self) -> None:
        fdtype = self.model.fdtype
        self.property_id = np.array([], dtype='int32')
        self.material_id = np.array([], dtype='int32')

        #material_id = np.zeros(ncards, dtype='int32')
        self.coord_id = np.array([], dtype='int32')
        #psdir = np.zeros(ncards, dtype='int32')
        self.sb = np.array([], dtype=fdtype)
        #nb = np.zeros(ncards, dtype='float64')
        #tref = np.zeros(ncards, dtype='float64')
        #ge = np.zeros(ncards, dtype='float64')
        self.analysis = np.array([], dtype='|U4')
        self.direct = np.array([], dtype='int32')

        self.global_ply_id = np.array([], dtype='int32')
        self.material_id = np.array([], dtype='int32')
        self.thickness = np.array([], dtype=fdtype)
        self.theta = np.array([], dtype=fdtype)
        self.c8 = np.array([], dtype='|U8')
        self.c20 = np.array([], dtype='|U8')

    def add_card(self, card: BDFCard, ifile: int, comment: str='') -> int:
        """
        Adds a PCOMPLS card from ``BDF.add_card(...)``

        Parameters
        ----------
        card : BDFCard()
            a BDFCard object
        comment : str; default=''
            a comment for the card
        """
        fdouble_or_blank = double_or_blank if self.model.is_strict_card_parser else force_double_or_blank
        pid = integer(card, 1, 'pid')
        direct = integer_or_blank(card, 2, 'direct', default=1)
        cordm = integer_or_blank(card, 3, 'cordm', default=0)
        sb = fdouble_or_blank(card, 4, 'sb')
        analysis = string_or_blank(card, 5, 'tref', default='ISH')
        nfields = len(card) - 1
        #nrows =
        ifield = 9
        global_ply_ids = []
        mids = []
        thicknesses = []
        thetas = []
        iply = 1
        c8: list[str] = []
        c20: list[str] = []
        while ifield < nfields:
            value = card[ifield].upper()
            """
            | PCOMPLS | PID | DIRECT | CORDM |   SB   |  ANAL  |
            |         | C8  |  BEH8  | INT8  | BEH8H  | INT8H  |
            |         | C20 |  BEH20 | INT20 | BEH20H | INT20H |
            |         | ID1 |  MID1  |   T1  | THETA1 |        |
            |         | ID2 |  MID2  |   T2  | THETA2 |        |
            """
            if value == 'C8':
                assert c8 == [], c8
                #['C8', 'SLCOMP', 'L', None, None, None, None, None]

                #Element structural behavior. See Remarks 4. and 7.
                #(Character default: SLCOMP for BEH8 and BEH20)
                behavior_structural8 = string_or_blank(card, ifield+1, 'behavior_structural8', default='SLCOMP')
                # (Character default: L for INT8, Q for INT20)
                integration_structural8 = string_or_blank(card, ifield+2, 'integration_structural8', default='L')

                # BEHiH Element heat behavior. See Remarks 4. and 8.
                # (Character Default: SLCOMP for BEH8H and BEH20H)
                behavior_heat8 = string_or_blank(card, ifield+3, 'behavior_heat8', default='SLCOMP')

                # INTiH Integration scheme. See Remark 9.
                # (Character Default: L for INT8H, Q for INT20H)
                integration_heat8 = string_or_blank(card, ifield+4, 'integration_heat8', default='L')
                c8 = [
                    behavior_structural8, integration_structural8,
                    behavior_heat8, integration_heat8,
                ]
                ifield += 8
                continue
            elif value == 'C20':
                assert c20 == [], c20
                #['C8', 'SLCOMP', 'L', None, None, None, None, None]

                #Element structural behavior. See Remarks 4. and 7.
                #(Character default: SLCOMP for BEH8 and BEH20)
                behavior_structural20 = string_or_blank(card, ifield+1, 'behavior_structural20', default='SLCOMP')
                # (Character default: L for INT8, Q for INT20)
                integration_structural20 = string_or_blank(card, ifield+2, 'integration_structural20', default='Q')

                # BEHiH Element heat behavior. See Remarks 4. and 8.
                # (Character Default: SLCOMP for BEH8H and BEH20H)
                behavior_heat20 = string_or_blank(card, ifield+3, 'behavior_heat20', default='SLCOMP')

                # INTiH Integration scheme. See Remark 9.
                # (Character Default: L for INT8H, Q for INT20H)
                integration_heat20 = string_or_blank(card, ifield+4, 'integration_heat20', default='Q')
                c8 = [
                    behavior_structural20, integration_structural20,
                    behavior_heat20, integration_heat20,
                ]
                ifield += 8
                continue
            global_ply_id = integer(card, ifield, 'global_ply_id_%d' % iply)
            mid = integer(card, ifield + 1, 'mid_%d' % iply)
            t = double(card, ifield + 2, 'thickness_%d' % iply)
            theta = double_or_blank(card, ifield + 3, 'theta_%d' % iply, default=0.0)
            global_ply_ids.append(global_ply_id)
            mids.append(mid)
            thicknesses.append(t)
            thetas.append(theta)
            iply += 1
            ifield += 8
        assert len(card) <= ifield, f'len(PCOMPLS card) = {len(card):d}\ncard={card}'
        if len(c8) == 0:
            c8 = ['', '', '', '']
        if len(c20) == 0:
            c20 = ['', '', '', '']

        #return PCOMPLS(pid, global_ply_ids, mids, thicknesses, thetas,
                       #direct=direct, cordm=cordm, sb=sb, analysis=analysis,
                       #c8=c8, c20=c20,
                       #comment=comment)
        self.cards.append((pid, global_ply_ids, mids, thicknesses, thetas,
                           direct, cordm, sb, analysis,
                           c8, c20,
                           ifile, comment))
        self.n += 1
        return self.n - 1

    @Property.parse_cards_check
    def parse_cards(self) -> None:
        fdtype = self.model.fdtype
        ncards = len(self.cards)
        ifile = np.zeros(ncards, dtype='int32')
        property_id = np.zeros(ncards, dtype='int32')
        #material_id = np.zeros(ncards, dtype='int32')
        coord_id = np.zeros(ncards, dtype='int32')
        #psdir = np.zeros(ncards, dtype='int32')
        sb = np.zeros(ncards, dtype=fdtype)
        #nb = np.zeros(ncards, dtype='float64')
        #tref = np.zeros(ncards, dtype='float64')
        #ge = np.zeros(ncards, dtype='float64')
        analysis = np.zeros(ncards, dtype='|U4')
        direct = np.zeros(ncards, dtype='int32')

        self.nply = np.zeros(ncards, dtype='int32')
        all_global_ply_ids = []
        all_mids = []
        all_thicknesses = []
        all_thetas = []
        #all_failure_theories = []
        #all_interlaminar_failure_theories = []
        #all_souts = []

        c8 = np.zeros((ncards, 4), dtype='|U8')
        c20 = np.zeros((ncards, 4), dtype='|U8')
        for icard, card in enumerate(self.cards):
            #print(card)
            (pid, global_ply_idi, midi, thicknessi, thetai,
             directi, cordmi, sbi, analysisi,
             c8i, c20i, ifilei, commenti) = card
            ifile[icard] = ifilei
            property_id[icard] = pid
            coord_id[icard] = cordmi
            sb[icard] = sbi
            analysis[icard] = analysisi
            assert len(analysisi) <= 4, analysisi
            direct[icard] = directi
            #print('8:', c8i)
            #print('20:', c20i)
            c8[icard, :] = c8i
            c20[icard, :] = c20i
            #self.nb[icard] = nb
            #self.tref[icard] = tref
            #self.ge[icard] = ge
            self.nply[icard] = len(global_ply_idi)

            all_global_ply_ids.extend(global_ply_idi)
            all_mids.extend(midi)
            all_thicknesses.extend(thicknessi)
            all_thetas.extend(thetai)
            #all_failure_theories.extend(failure_theories)
            #all_interlaminar_failure_theories.extend(interlaminar_failure_theories)
            #all_souts.extend(souts)

        global_ply_id = np.array(all_global_ply_ids, dtype='int32')
        material_id = np.array(all_mids, dtype='int32')
        thickness = np.array(all_thicknesses, dtype=fdtype)
        theta = np.array(all_thetas, dtype=fdtype)
        #failure_theory = np.array(all_failure_theories, dtype='|U8')
        #interlaminar_failure_theory = np.array(all_interlaminar_failure_theories, dtype='|U8')

        self._save(property_id, material_id, global_ply_id,
                   theta, thickness, coord_id,
                   c8, c20, direct, analysis, sb,
                   ifile=ifile)

        #for sout in souts:
            #assert len(sout) <= 3, sout
        #self.sout = np.array(all_souts, dtype='|U3')

        self.sort()
        self.cards = []

    def _save(self, property_id, material_id, global_ply_id,
              theta, thickness, coord_id,
              c8, c20,
              direct, analysis, sb, ifile=None, comment=None):
        ncards = len(property_id)
        if ifile is None:
            ifile = np.zeros(ncards, dtype='int32')
        if len(self.property_id) != 0:
            ifile = np.hstack([self.ifile, ifile])
            property_id = np.hstack([self.property_id, property_id])
            material_id = np.hstack([self.material_id, material_id])
            global_ply_id = np.hstack([self.global_ply_id, global_ply_id])
            theta = np.hstack([self.theta, theta])
            thickness = np.hstack([self.thickness, thickness])
            coord_id = np.hstack([self.coord_id, coord_id])
            direct = np.hstack([self.direct, direct])
            analysis = np.hstack([self.analysis, analysis])
            sb = np.hstack([self.sb, sb])
            c8 = np.vstack([self.c8, c8])
            c20 = np.vstack([self.c20, c20])
        save_ifile_comment(self, ifile, comment)
        self.property_id = property_id
        self.material_id = material_id
        self.global_ply_id = global_ply_id
        self.theta = theta
        self.thickness = thickness
        self.coord_id = coord_id

        self.direct = direct
        self.analysis = analysis
        self.sb = sb

        self.c8 = c8
        self.c20 = c20
        #self.model.log.warning(f'saved PCOMPLS; material_id={self.material_id}')
        assert len(self.material_id) > 0, self.material_id
        self.n = len(ifile)

    def slice_card_by_property_id(self, property_id: np.ndarray) -> PCOMPLS:
        """uses a property_id to extract PCOMPLSs"""
        iprop = self.index(property_id)
        prop = self.slice_card_by_index(iprop)
        return prop

    def __apply_slice__(self, prop: PCOMPLS, i: np.ndarray) -> None:
        prop.n = len(i)
        self._slice_comment(prop, i)
        prop.ifile = self.ifile[i]
        prop.property_id = self.property_id[i]

        prop.coord_id = self.coord_id[i]
        prop.sb = self.sb[i]
        #prop.tref = self.tref[i]
        #prop.ge = self.ge[i]
        prop.c8 = self.c8[i, :]
        prop.c20 = self.c20[i, :]

        iply = self.iply
        prop.global_ply_id = hslice_by_idim(i, iply, self.global_ply_id)
        prop.material_id = hslice_by_idim(i, iply, self.material_id)
        prop.thickness = hslice_by_idim(i, iply, self.thickness)
        prop.theta = hslice_by_idim(i, iply, self.theta)

        prop.nply = self.nply[i]
        prop.write()

    def set_used(self, used_dict: dict[str, list[np.ndarray]]) -> None:
        used_dict['material_id'].append(self.material_id)
        used_dict['coord_id'].append(self.coord_id)

    def convert(self, xyz_scale: float=1.0,
                **kwargs) -> None:
        #self.sb
        #self.nb
        #self.ge # should be non-dimensional
        self.thickness *= xyz_scale

    @property
    def iply(self) -> np.ndarray:
        return make_idim(self.n, self.nply)

    def geom_check(self, missing: dict[str, np.ndarray]):
        cid = self.model.coord.coord_id
        # TODO: limit to the allowed material types
        mids = stack_ids(self.model.material_cards, 'material_id')
        coord_id = np.unique(self.coord_id)
        coord_id = coord_id[coord_id >= 0]
        geom_check(self,
                   missing,
                   coord=(cid, coord_id),
                   material_id=(mids, self.material_id))

    @property
    def max_id(self) -> int:
        return max(self.property_id.max(), self.coord_id.max(),
                   self.global_ply_id.max(), self.material_id.max())

    @parse_check
    def write_file(self, bdf_file: TextIOLike,
                   size: int=8, is_double: bool=False,
                   write_card_header: bool=False) -> None:
        print_card, size = get_print_card_size(size, self.max_id)

        property_ids = array_str(self.property_id, size=size)
        material_ids = array_str(self.material_id, size=size)
        coord_ids = array_default_int(self.coord_id, default=0, size=size)
        sbs = array_float_nan(self.sb, size=size, is_double=False)

        for pid, mid, cordm, direct, analysis, sb, iply, c8, c20 in zip(property_ids, material_ids, coord_ids,
                                                                        self.direct, self.analysis, sbs,
                                                                        self.iply, self.c8, self.c20):
            iply0, iply1 = iply
            global_ply_ids = self.global_ply_id[iply0:iply1]
            mids = self.material_id[iply0:iply1]
            thicknesses = self.thickness[iply0:iply1]
            thetas = self.theta[iply0:iply1]
            #c8 = self.c8[iply0:iply1, :]
            #c20 = self.c20[iply0:iply1, :]
            #failure_theories = self.failure_theory[iply0:iply1]
            #interlaminar_failure_theories = self.interlaminar_failure_theory[iply0:iply1]
            #souts = self.sout[iply0:iply1]
            list_fields = ['PCOMPLS', pid, direct, cordm, sb, analysis, None, None, None]

            c8_ = [val for val in c8 if len(val)]
            c20_ = [val for val in c20 if len(val)]
            if len(c8_):
                list_fields += ['C8'] + c8.tolist() + [None, None, None]
            if len(c20_):
                list_fields += ['C20'] + c20.tolist() + [None, None, None]

            for glply, mid, t, theta in zip(global_ply_ids,
                                            mids, thicknesses, thetas):
                list_fields += [glply, mid, t, theta, None, None, None, None]
            bdf_file.write(print_card(list_fields))
        return

    @property
    def allowed_materials(self) -> list[Any]:
        """TODO: what about SOL 200 or undefined case control decks?"""
        model = self.model
        #MAT1, MAT9, MATORT, MATHE, MATUSR or MATDIGI
        if model.is_thermal:
            all_materials = [model.mat4, model.mat5]
        else:
            #all_materials = [model.mat1, model.mat10]

            # The MIDi entry may point to MAT1, MAT9, MATORT, MATHE, MATUSR or MATDIGI
            # entries. The following table shows associated nonlinear entries.
            # The association is established through the material entries having
            # the same values as the MID entry.
            all_materials = [model.mat1, model.mat9, model.matort]
        materials = [mat for mat in all_materials if mat.n > 0]
        assert len(materials) > 0, f'{self.type}: all_allowed_materials={all_materials}\nall_materials={self.model.material_cards}'
        return materials

    def rho(self) -> np.ndarray:
        print(self.material_id, self.model.matort.rho)
        rho = get_density_from_material(
            self.material_id, self.allowed_materials, debug=False)
        return rho
