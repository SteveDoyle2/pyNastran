"""Unit tests for solid element skinning (linear + quadratic) in bdf.mesh_utils."""
import os
import tempfile
import unittest
import numpy as np
from cpylog import SimpleLogger

from pyNastran.bdf.bdf import BDF, read_bdf
from pyNastran.bdf.mesh_utils.free_faces import (
    get_element_faces,
    get_solid_skin_faces,
    write_skin_solid_faces,
)
from pyNastran.bdf.mesh_utils.skin_solid_elements import (
    skin_solid_elements,
    get_solid_skin_faces as skin_get_solid_skin_faces,
    write_skin_solid_faces as skin_write_skin_solid_faces,
)


def _make_model() -> BDF:
    log = SimpleLogger(level='warning')
    model = BDF(log=log)
    model.add_psolid(1, 1)
    model.add_mat1(1, 3.0e7, None, 0.3)
    return model


def _face_normal_and_centroid(model: BDF, face: list[int]) -> tuple[np.ndarray, np.ndarray]:
    """Compute geometric normal and centroid from corner nodes of a 3/4/6/8-node face."""
    n = len(face)
    if n in (3, 6):
        p0 = model.nodes[face[0]].get_position()
        p1 = model.nodes[face[1]].get_position()
        p2 = model.nodes[face[2]].get_position()
        normal = np.cross(p1 - p0, p2 - p0)
        centroid = (p0 + p1 + p2) / 3.0
    elif n in (4, 8):
        p0 = model.nodes[face[0]].get_position()
        p1 = model.nodes[face[1]].get_position()
        p2 = model.nodes[face[2]].get_position()
        p3 = model.nodes[face[3]].get_position()
        normal = np.cross(p2 - p0, p3 - p1)
        centroid = (p0 + p1 + p2 + p3) / 4.0
    else:
        raise AssertionError(f'Unexpected face length {n}')
    norm = np.linalg.norm(normal)
    assert norm > 0.0
    return normal / norm, centroid


def _assert_midside_alignment(test_case: unittest.TestCase, model: BDF, face: list[int]) -> None:
    """Verify each midside node sits at the midpoint of its corresponding corner edge."""
    n = len(face)
    if n == 6:
        edges = ((0, 1, 3), (1, 2, 4), (2, 0, 5))
    elif n == 8:
        edges = ((0, 1, 4), (1, 2, 5), (2, 3, 6), (3, 0, 7))
    else:
        return
    for i, j, m in edges:
        if face[m] is None:
            continue
        pi = model.nodes[face[i]].get_position()
        pj = model.nodes[face[j]].get_position()
        pm = model.nodes[face[m]].get_position()
        np.testing.assert_allclose(pm, 0.5 * (pi + pj), atol=1e-12)


def _add_midside_nodes(model: BDF, corner_nids: list[int],
                       edge_pairs: list[tuple[int, int]], next_nid: int) -> tuple[list[int], int]:
    """Create midside GRID cards at the exact midpoint of each (i, j) corner edge."""
    mid_nids: list[int] = []
    # Deduplicate midside nodes by sorted coordinate key when building multi-element meshes
    coord_to_nid: dict[tuple[float, float, float], int] = {}
    for nid, node in model.nodes.items():
        key = tuple(np.round(node.xyz, 9))
        coord_to_nid[key] = nid

    for i, j in edge_pairs:
        pi = model.nodes[corner_nids[i]].xyz
        pj = model.nodes[corner_nids[j]].xyz
        pm = 0.5 * (pi + pj)
        key = tuple(np.round(pm, 9))
        if key in coord_to_nid:
            mid_nids.append(coord_to_nid[key])
        else:
            model.add_grid(next_nid, pm.tolist())
            coord_to_nid[key] = next_nid
            mid_nids.append(next_nid)
            next_nid += 1
    return mid_nids, next_nid


def _build_single_ctetra10() -> BDF:
    model = _make_model()
    corners = [
        (1, [0.0, 0.0, 0.0]),
        (2, [1.0, 0.0, 0.0]),
        (3, [0.0, 1.0, 0.0]),
        (4, [0.0, 0.0, 1.0]),
    ]
    for nid, xyz in corners:
        model.add_grid(nid, xyz)
    # Nastran CTETRA10 midside edges: G5(0-1), G6(1-2), G7(2-0), G8(0-3), G9(1-3), G10(2-3)
    edges = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]
    mids, _ = _add_midside_nodes(model, [1, 2, 3, 4], edges, next_nid=5)
    model.add_ctetra(1, 1, [1, 2, 3, 4] + mids)
    model.cross_reference()
    return model


def _build_single_cpenta15() -> BDF:
    model = _make_model()
    corners = [
        (1, [0.0, 0.0, 0.0]),
        (2, [1.0, 0.0, 0.0]),
        (3, [0.0, 1.0, 0.0]),
        (4, [0.0, 0.0, 1.0]),
        (5, [1.0, 0.0, 1.0]),
        (6, [0.0, 1.0, 1.0]),
    ]
    for nid, xyz in corners:
        model.add_grid(nid, xyz)
    # Nastran CPENTA15 midside edges:
    # G7-G9: bottom tri (0-1, 1-2, 2-0)
    # G10-G12: vertical (0-3, 1-4, 2-5)
    # G13-G15: top tri (3-4, 4-5, 5-3)
    edges = [
        (0, 1), (1, 2), (2, 0),
        (0, 3), (1, 4), (2, 5),
        (3, 4), (4, 5), (5, 3),
    ]
    mids, _ = _add_midside_nodes(model, [1, 2, 3, 4, 5, 6], edges, next_nid=7)
    model.add_cpenta(1, 1, [1, 2, 3, 4, 5, 6] + mids)
    model.cross_reference()
    return model


def _build_single_cpyram13() -> BDF:
    model = _make_model()
    corners = [
        (1, [0.0, 0.0, 0.0]),
        (2, [1.0, 0.0, 0.0]),
        (3, [1.0, 1.0, 0.0]),
        (4, [0.0, 1.0, 0.0]),
        (5, [0.5, 0.5, 1.0]),
    ]
    for nid, xyz in corners:
        model.add_grid(nid, xyz)
    # Nastran CPYRAM13 midside edges:
    # G6-G9: base quad (0-1, 1-2, 2-3, 3-0)
    # G10-G13: slanted edges (0-4, 1-4, 2-4, 3-4)
    edges = [
        (0, 1), (1, 2), (2, 3), (3, 0),
        (0, 4), (1, 4), (2, 4), (3, 4),
    ]
    mids, _ = _add_midside_nodes(model, [1, 2, 3, 4, 5], edges, next_nid=6)
    model.add_cpyram(1, 1, [1, 2, 3, 4, 5] + mids)
    model.cross_reference()
    return model


def _build_chexa20_grid(nx: int, ny: int, nz: int) -> BDF:
    """Build an nx x ny x nz structured grid of CHEXA20 elements."""
    model = _make_model()
    coord_to_nid: dict[tuple[float, float, float], int] = {}
    next_nid = 1

    def get_or_add_node(x: float, y: float, z: float) -> int:
        nonlocal next_nid
        key = (round(x, 9), round(y, 9), round(z, 9))
        if key not in coord_to_nid:
            model.add_grid(next_nid, [x, y, z])
            coord_to_nid[key] = next_nid
            next_nid += 1
        return coord_to_nid[key]

    # Nastran CHEXA20 midside edges:
    # G9-G12: bottom (0-1, 1-2, 2-3, 3-0)
    # G13-G16: vertical (0-4, 1-5, 2-6, 3-7)
    # G17-G20: top (4-5, 5-6, 6-7, 7-4)
    hex_edges = [
        (0, 1), (1, 2), (2, 3), (3, 0),
        (0, 4), (1, 5), (2, 6), (3, 7),
        (4, 5), (5, 6), (6, 7), (7, 4),
    ]
    eid = 1
    for ix in range(nx):
        for iy in range(ny):
            for iz in range(nz):
                x0, x1 = float(ix), float(ix + 1)
                y0, y1 = float(iy), float(iy + 1)
                z0, z1 = float(iz), float(iz + 1)
                c = [
                    get_or_add_node(x0, y0, z0),
                    get_or_add_node(x1, y0, z0),
                    get_or_add_node(x1, y1, z0),
                    get_or_add_node(x0, y1, z0),
                    get_or_add_node(x0, y0, z1),
                    get_or_add_node(x1, y0, z1),
                    get_or_add_node(x1, y1, z1),
                    get_or_add_node(x0, y1, z1),
                ]
                mids = []
                for i, j in hex_edges:
                    pi = model.nodes[c[i]].xyz
                    pj = model.nodes[c[j]].xyz
                    pm = 0.5 * (pi + pj)
                    mids.append(get_or_add_node(float(pm[0]), float(pm[1]), float(pm[2])))
                model.add_chexa(eid, 1, c + mids)
                eid += 1

    model.cross_reference()
    return model


class TestSkinSolidElements(unittest.TestCase):
    """Tests for linear and quadratic solid skinning."""

    def _assert_all_faces_outward(self, model: BDF, eid_set: dict, face_map: dict) -> None:
        for tface, eids in eid_set.items():
            face = face_map[tface]
            elem = model.elements[eids[0]]
            elem_centroid = elem.Centroid()
            normal, face_centroid = _face_normal_and_centroid(model, face)
            outward_dot = float(np.dot(normal, face_centroid - elem_centroid))
            self.assertGreater(
                outward_dot, 0.0,
                f'Inward normal for {elem.type} eid={elem.eid} face={face}: dot={outward_dot}',
            )
            _assert_midside_alignment(self, model, face)

    def test_linear_solids_outward_normals(self):
        """Test CTETRA4, CPENTA6, CPYRAM5, CHEXA8 single-element skinning and outward normals."""
        # CTETRA4
        m_tet = _make_model()
        m_tet.add_grid(1, [0.0, 0.0, 0.0])
        m_tet.add_grid(2, [1.0, 0.0, 0.0])
        m_tet.add_grid(3, [0.0, 1.0, 0.0])
        m_tet.add_grid(4, [0.0, 0.0, 1.0])
        m_tet.add_ctetra(1, 1, [1, 2, 3, 4])
        m_tet.cross_reference()
        eid_set, face_map = get_solid_skin_faces(m_tet)
        self.assertEqual(len(eid_set), 4)
        self.assertTrue(all(len(face_map[k]) == 3 for k in eid_set))
        self._assert_all_faces_outward(m_tet, eid_set, face_map)

        # CPENTA6
        m_pen = _make_model()
        for nid, xyz in [
            (1, [0.0, 0.0, 0.0]), (2, [1.0, 0.0, 0.0]), (3, [0.0, 1.0, 0.0]),
            (4, [0.0, 0.0, 1.0]), (5, [1.0, 0.0, 1.0]), (6, [0.0, 1.0, 1.0]),
        ]:
            m_pen.add_grid(nid, xyz)
        m_pen.add_cpenta(1, 1, [1, 2, 3, 4, 5, 6])
        m_pen.cross_reference()
        eid_set, face_map = get_solid_skin_faces(m_pen)
        self.assertEqual(len(eid_set), 5)
        counts = sorted(len(face_map[k]) for k in eid_set)
        self.assertEqual(counts, [3, 3, 4, 4, 4])
        self._assert_all_faces_outward(m_pen, eid_set, face_map)

        # CPYRAM5
        m_pyr = _make_model()
        for nid, xyz in [
            (1, [0.0, 0.0, 0.0]), (2, [1.0, 0.0, 0.0]),
            (3, [1.0, 1.0, 0.0]), (4, [0.0, 1.0, 0.0]),
            (5, [0.5, 0.5, 1.0]),
        ]:
            m_pyr.add_grid(nid, xyz)
        m_pyr.add_cpyram(1, 1, [1, 2, 3, 4, 5])
        m_pyr.cross_reference()
        eid_set, face_map = get_solid_skin_faces(m_pyr)
        self.assertEqual(len(eid_set), 5)
        counts = sorted(len(face_map[k]) for k in eid_set)
        self.assertEqual(counts, [3, 3, 3, 3, 4])
        self._assert_all_faces_outward(m_pyr, eid_set, face_map)

        # CHEXA8
        m_hex = _make_model()
        for nid, xyz in [
            (1, [0.0, 0.0, 0.0]), (2, [1.0, 0.0, 0.0]),
            (3, [1.0, 1.0, 0.0]), (4, [0.0, 1.0, 0.0]),
            (5, [0.0, 0.0, 1.0]), (6, [1.0, 0.0, 1.0]),
            (7, [1.0, 1.0, 1.0]), (8, [0.0, 1.0, 1.0]),
        ]:
            m_hex.add_grid(nid, xyz)
        m_hex.add_chexa(1, 1, [1, 2, 3, 4, 5, 6, 7, 8])
        m_hex.cross_reference()
        eid_set, face_map = get_solid_skin_faces(m_hex)
        self.assertEqual(len(eid_set), 6)
        self.assertTrue(all(len(face_map[k]) == 4 for k in eid_set))
        self._assert_all_faces_outward(m_hex, eid_set, face_map)

    def test_ctetra10_skin(self):
        """Test single CTETRA10 produces 4 outward CTRIA6 faces with aligned midside nodes."""
        model = _build_single_ctetra10()
        eid_set, face_map = get_solid_skin_faces(model)
        self.assertEqual(len(eid_set), 4)
        self.assertTrue(all(len(face_map[k]) == 6 for k in eid_set))
        self._assert_all_faces_outward(model, eid_set, face_map)

        skin = skin_solid_elements(model)
        self.assertEqual(len(skin.elements), 4)
        self.assertEqual(len(skin.nodes), 10)
        for elem in skin.elements.values():
            self.assertEqual(elem.type, 'CTRIA6')
            _assert_midside_alignment(self, skin, elem.node_ids)

    def test_cpenta15_skin(self):
        """Test single CPENTA15 produces 2 CTRIA6 + 3 CQUAD8 outward faces with aligned midsides."""
        model = _build_single_cpenta15()
        eid_set, face_map = get_solid_skin_faces(model)
        self.assertEqual(len(eid_set), 5)
        counts = sorted(len(face_map[k]) for k in eid_set)
        self.assertEqual(counts, [6, 6, 8, 8, 8])
        self._assert_all_faces_outward(model, eid_set, face_map)

        skin = skin_solid_elements(model)
        self.assertEqual(len(skin.elements), 5)
        self.assertEqual(len(skin.nodes), 15)
        types = sorted(e.type for e in skin.elements.values())
        self.assertEqual(types, ['CQUAD8', 'CQUAD8', 'CQUAD8', 'CTRIA6', 'CTRIA6'])

    def test_cpyram13_skin(self):
        """Test single CPYRAM13 produces 4 CTRIA6 + 1 CQUAD8 outward faces with aligned midsides."""
        model = _build_single_cpyram13()
        eid_set, face_map = get_solid_skin_faces(model)
        self.assertEqual(len(eid_set), 5)
        counts = sorted(len(face_map[k]) for k in eid_set)
        self.assertEqual(counts, [6, 6, 6, 6, 8])
        self._assert_all_faces_outward(model, eid_set, face_map)

        skin = skin_solid_elements(model)
        self.assertEqual(len(skin.elements), 5)
        self.assertEqual(len(skin.nodes), 13)
        types = sorted(e.type for e in skin.elements.values())
        self.assertEqual(types, ['CQUAD8', 'CTRIA6', 'CTRIA6', 'CTRIA6', 'CTRIA6'])

    def test_chexa20_single_and_two_block_cancellation(self):
        """Test CHEXA20 single element and 2x1x1 block internal quadratic face cancellation."""
        # Single CHEXA20: 6 CQUAD8 faces
        m1 = _build_chexa20_grid(1, 1, 1)
        eid_set1, face_map1 = get_solid_skin_faces(m1)
        self.assertEqual(len(eid_set1), 6)
        self.assertTrue(all(len(face_map1[k]) == 8 for k in eid_set1))
        self._assert_all_faces_outward(m1, eid_set1, face_map1)

        # Two adjacent CHEXA20: 12 total faces -> 1 shared internal face cancels -> 10 CQUAD8
        m2 = _build_chexa20_grid(2, 1, 1)
        all_faces = get_element_faces(m2)
        self.assertEqual(len(all_faces), 12)
        eid_set2, face_map2 = get_solid_skin_faces(m2)
        self.assertEqual(len(eid_set2), 10)
        self._assert_all_faces_outward(m2, eid_set2, face_map2)

        # Verify shared x=1.0 internal face is not present
        for tface in eid_set2:
            xs = [m2.nodes[nid].xyz[0] for nid in face_map2[tface]]
            self.assertFalse(all(abs(x - 1.0) < 1e-9 for x in xs))

    def test_chexa20_2x2x2_block_excludes_interior_node(self):
        """Test 2x2x2 CHEXA20 block: 48 faces -> 24 exterior CQUAD8, interior node dropped."""
        model = _build_chexa20_grid(2, 2, 2)
        skin = skin_solid_elements(model)
        self.assertEqual(len(skin.elements), 24)
        self.assertTrue(all(e.type == 'CQUAD8' for e in skin.elements.values()))

        # The center node (1, 1, 1) and the 6 face-center interior edge midside nodes
        # at (1,1,0.5), (1,1,1.5), (1,0.5,1), (1,1.5,1), (0.5,1,1), (1.5,1,1) are strictly interior
        for nid, node in skin.nodes.items():
            x, y, z = node.xyz
            on_boundary = (
                abs(x) < 1e-9 or abs(x - 2.0) < 1e-9 or
                abs(y) < 1e-9 or abs(y - 2.0) < 1e-9 or
                abs(z) < 1e-9 or abs(z - 2.0) < 1e-9
            )
            self.assertTrue(on_boundary, f'Interior node {nid} at {node.xyz} leaked into skin')

        # Total skin area of 2x2x2 cube = 6 * 4 = 24.0
        total_area = sum(elem.Area() for elem in skin.elements.values())
        self.assertAlmostEqual(total_area, 24.0, places=9)

    def test_two_adjacent_ctetra10_cancellation(self):
        """Test two CTETRA10 elements sharing a quadratic triangular face cancel it out."""
        model = _make_model()
        # Shared base triangle: (0,0,0), (1,0,0), (0,1,0); apexes at z=+1 and z=-1
        model.add_grid(1, [0.0, 0.0, 0.0])
        model.add_grid(2, [1.0, 0.0, 0.0])
        model.add_grid(3, [0.0, 1.0, 0.0])
        model.add_grid(4, [0.0, 0.0, 1.0])
        model.add_grid(5, [0.0, 0.0, -1.0])

        edges = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]
        mids1, next_nid = _add_midside_nodes(model, [1, 2, 3, 4], edges, next_nid=10)
        # Second tet has reversed base orientation (1, 3, 2) so apex 5 (z=-1) gives positive volume
        mids2, _ = _add_midside_nodes(model, [1, 3, 2, 5], edges, next_nid=next_nid)

        model.add_ctetra(1, 1, [1, 2, 3, 4] + mids1)
        model.add_ctetra(2, 1, [1, 3, 2, 5] + mids2)
        model.cross_reference()

        eid_set, face_map = get_solid_skin_faces(model)
        self.assertEqual(len(eid_set), 6)
        self._assert_all_faces_outward(model, eid_set, face_map)

        # Shared z=0 face must be cancelled
        for tface in eid_set:
            zs = [model.nodes[nid].xyz[2] for nid in face_map[tface]]
            self.assertFalse(all(abs(z) < 1e-9 for z in zs))

    def test_partial_and_empty_midside_nodes(self):
        """Test quadratic solid with some None midside nodes and with all None midside nodes."""
        # Partial None midside node on CTETRA10
        m_partial = _build_single_ctetra10()
        # Blank out G5 (index 4)
        elem = m_partial.elements[1]
        elem.uncross_reference()
        elem.nodes[4] = None
        m_partial.cross_reference()

        eid_set, face_map = get_solid_skin_faces(m_partial)
        self.assertEqual(len(eid_set), 4)
        self.assertTrue(all(len(face_map[k]) == 6 for k in eid_set))
        skin = skin_solid_elements(m_partial)
        self.assertEqual(len(skin.elements), 4)
        self.assertTrue(all(e.type == 'CTRIA6' for e in skin.elements.values()))

        # All None midside nodes on CTETRA10 -> treated as linear CTRIA3 faces
        m_empty = _make_model()
        m_empty.add_grid(1, [0.0, 0.0, 0.0])
        m_empty.add_grid(2, [1.0, 0.0, 0.0])
        m_empty.add_grid(3, [0.0, 1.0, 0.0])
        m_empty.add_grid(4, [0.0, 0.0, 1.0])
        m_empty.add_ctetra(1, 1, [1, 2, 3, 4, None, None, None, None, None, None])
        m_empty.cross_reference()
        skin_lin = skin_solid_elements(m_empty)
        self.assertEqual(len(skin_lin.elements), 4)
        self.assertTrue(all(e.type == 'CTRIA3' for e in skin_lin.elements.values()))

    def test_element_ids_subset(self):
        """Test element_ids filtering in get_element_faces and get_solid_skin_faces."""
        model = _build_chexa20_grid(2, 1, 1)
        faces_e1 = get_element_faces(model, element_ids=[1])
        self.assertEqual(len(faces_e1), 6)
        self.assertTrue(all(eid == 1 for eid, _f in faces_e1))

        eid_set, _face_map = get_solid_skin_faces(model, element_ids=[1])
        self.assertEqual(len(eid_set), 6)

    def test_write_skin_solid_faces_and_roundtrip(self):
        """Test write_skin_solid_faces for quadratic solids (size=8 and size=16) and roundtrip."""
        model = _build_chexa20_grid(2, 1, 1)
        with tempfile.TemporaryDirectory() as tmpdir:
            skin8 = os.path.join(tmpdir, 'skin8.bdf')
            write_skin_solid_faces(model, skin8, write_solids=False, write_shells=True, size=8)
            reloaded8 = read_bdf(skin8, log=model.log)
            self.assertEqual(len(reloaded8.elements), 10)
            self.assertTrue(all(e.type == 'CQUAD8' for e in reloaded8.elements.values()))
            for e in reloaded8.elements.values():
                _assert_midside_alignment(self, reloaded8, e.node_ids)

            skin16 = os.path.join(tmpdir, 'skin16.bdf')
            skin_write_skin_solid_faces(
                model, skin16, write_solids=True, write_shells=True, size=16, is_double=True,
            )
            reloaded16 = read_bdf(skin16, log=model.log)
            # 2 CHEXA20 solids + 10 CQUAD8 shells = 12 elements
            self.assertEqual(len(reloaded16.elements), 12)
            n_hex = sum(1 for e in reloaded16.elements.values() if e.type == 'CHEXA')
            n_quad8 = sum(1 for e in reloaded16.elements.values() if e.type == 'CQUAD8')
            self.assertEqual(n_hex, 2)
            self.assertEqual(n_quad8, 10)

            with self.assertRaises(RuntimeError):
                write_skin_solid_faces(model, skin8, write_solids=False, write_shells=False)

    def test_skin_solid_elements_options_and_multiple_materials(self):
        """Test skin_solid_elements with multiple materials, write_solids, coords, and file output."""
        model = _build_chexa20_grid(2, 1, 1)
        # Add a second property/material and assign element 2 to it
        model.add_mat1(2, 1.0e7, None, 0.33)
        model.add_psolid(2, 2)
        model.add_cord2r(10, [0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
        model.elements[2].uncross_reference()
        model.elements[2].pid = 2
        model.cross_reference()

        with tempfile.TemporaryDirectory() as tmpdir:
            skin_path = os.path.join(tmpdir, 'skin_multi.bdf')
            skin = skin_solid_elements(
                model,
                skin_filename=skin_path,
                write_solids=True,
                write_shells=True,
            )
            self.assertTrue(os.path.exists(skin_path))
            # 2 solids + 10 CQUAD8 shells
            self.assertEqual(len(skin.elements), 12)
            # 2 PSOLID + 2 PSHELL
            self.assertEqual(len(skin.properties), 4)
            # 2 original MAT1 + 2 shell MAT1
            self.assertEqual(len(skin.materials), 4)
            # Non-zero CORD2R preserved
            self.assertIn(10, skin.coords)

            # Verify shell PIDs distinguish the two solid materials
            shell_pids = {e.Pid() for e in skin.elements.values() if e.type == 'CQUAD8'}
            self.assertEqual(len(shell_pids), 2)

            # Verify file roundtrip matches element count
            reloaded = read_bdf(skin_path, log=model.log)
            self.assertEqual(len(reloaded.elements), 12)

    def test_skin_solid_elements_edge_cases(self):
        """Test skin_solid_elements on empty model, shell-only model, no-PSOLID model, and invalid flags."""
        log = SimpleLogger(level='warning')

        # Empty model
        empty = BDF(log=log)
        skin_empty = skin_solid_elements(empty)
        self.assertEqual(len(skin_empty.elements), 0)

        # Shell-only model
        shell_only = BDF(log=log)
        shell_only.add_grid(1, [0.0, 0.0, 0.0])
        shell_only.add_grid(2, [1.0, 0.0, 0.0])
        shell_only.add_grid(3, [0.0, 1.0, 0.0])
        shell_only.add_ctria3(1, 1, [1, 2, 3])
        shell_only.add_pshell(1, 1, 0.1)
        shell_only.add_mat1(1, 3.0e7, None, 0.3)
        skin_none = skin_solid_elements(shell_only)
        self.assertEqual(len(skin_none.elements), 0)

        # Solid without PSOLID/MAT1 -> falls back to default PSHELL/MAT1
        no_prop = BDF(log=log)
        no_prop.add_grid(1, [0.0, 0.0, 0.0])
        no_prop.add_grid(2, [1.0, 0.0, 0.0])
        no_prop.add_grid(3, [0.0, 1.0, 0.0])
        no_prop.add_grid(4, [0.0, 0.0, 1.0])
        no_prop.add_ctetra(1, 1, [1, 2, 3, 4])
        skin_fallback = skin_solid_elements(no_prop)
        self.assertEqual(len(skin_fallback.elements), 4)
        self.assertEqual(len(skin_fallback.properties), 1)
        self.assertEqual(len(skin_fallback.materials), 1)

        # Invalid flags
        with self.assertRaises(RuntimeError):
            skin_solid_elements(no_prop, write_solids=False, write_shells=False)

        # Re-export check from skin_solid_elements module
        self.assertIs(skin_get_solid_skin_faces, get_solid_skin_faces)
        self.assertIs(skin_write_skin_solid_faces, write_skin_solid_faces)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
