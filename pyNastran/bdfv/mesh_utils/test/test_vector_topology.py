"""Unit tests for vectorized topology utilities: free_edges, free_faces, skin_solid_elements."""
from __future__ import annotations
import os
import tempfile
import unittest
from pathlib import Path

import numpy as np
from cpylog import SimpleLogger

import pyNastran
from pyNastran.bdfv.bdf import BDF, read_bdf
from pyNastran.bdfv.mesh_utils.free_edges import (
    free_edges,
    non_paired_edges,
    free_edges_array,
    non_paired_edges_array,
)
from pyNastran.bdfv.mesh_utils.free_faces import (
    get_element_faces,
    get_element_faces_arrays,
    get_solid_skin_faces,
    get_solid_skin_faces_arrays,
    write_skin_solid_faces,
)
from pyNastran.bdfv.mesh_utils.skin_solid_elements import (
    skin_solid_elements,
)

LOG = SimpleLogger(level='error')
PKG_PATH = Path(pyNastran.__path__[0])
MODEL_PATH = (PKG_PATH / '..' / 'models').resolve()


def _verify_outward_normals(model: BDF, elem_centroid: np.ndarray, faces: list[list[int]]) -> None:
    """Assert every face has an outward-pointing normal relative to elem_centroid."""
    nid_to_xyz = {
        int(nid): xyz
        for nid, xyz in zip(model.grid.node_id.tolist(), model.grid.xyz_cid0())
    }
    for face in faces:
        # Use corner nodes: first 3 for tri (3 or 6), first 4 for quad (4 or 8)
        ncorners = 3 if len(face) in (3, 6) else 4
        pts = np.array([nid_to_xyz[n] for n in face[:ncorners]], dtype='float64')
        fc = pts.mean(axis=0)
        if ncorners == 3:
            normal = np.cross(pts[1] - pts[0], pts[2] - pts[0])
        else:
            normal = np.cross(pts[2] - pts[0], pts[3] - pts[1])
        dot = float(np.dot(normal, fc - elem_centroid))
        assert dot > 0.0, f'Inward normal for face={face}: dot={dot}'


def _verify_quadratic_face_midsides(model: BDF, faces: list[list[int]]) -> None:
    """Assert each midside node on a 6-node tri or 8-node quad lies between its two adjacent corners."""
    nid_to_xyz = {
        int(nid): xyz
        for nid, xyz in zip(model.grid.node_id.tolist(), model.grid.xyz_cid0())
    }
    for face in faces:
        if len(face) == 6:
            pairs = [(0, 1, 3), (1, 2, 4), (2, 0, 5)]
        elif len(face) == 8:
            pairs = [(0, 1, 4), (1, 2, 5), (2, 3, 6), (3, 0, 7)]
        else:
            continue
        for i0, i1, im in pairs:
            expected = 0.5 * (nid_to_xyz[face[i0]] + nid_to_xyz[face[i1]])
            actual = nid_to_xyz[face[im]]
            assert np.allclose(actual, expected, atol=1e-12), (
                f'Midside node {face[im]} not midpoint of ({face[i0]}, {face[i1]}): '
                f'expected={expected}, actual={actual}'
            )


def _add_unit_chexa8(model: BDF, eid: int, pid: int, origin=(0.0, 0.0, 0.0), nid_start: int = 1) -> list[int]:
    """Add a unit cube CHEXA8 and its 8 grids starting at nid_start."""
    ox, oy, oz = origin
    coords = [
        (ox, oy, oz),
        (ox + 1.0, oy, oz),
        (ox + 1.0, oy + 1.0, oz),
        (ox, oy + 1.0, oz),
        (ox, oy, oz + 1.0),
        (ox + 1.0, oy, oz + 1.0),
        (ox + 1.0, oy + 1.0, oz + 1.0),
        (ox, oy + 1.0, oz + 1.0),
    ]
    nids = list(range(nid_start, nid_start + 8))
    for nid, xyz in zip(nids, coords):
        model.add_grid(nid, list(xyz))
    model.add_chexa(eid, pid, nids)
    return nids


def _build_grid_of_hexas(nx: int, ny: int, nz: int) -> BDF:
    """Build an nx x ny x nz structured grid of unit CHEXA8 elements."""
    model = BDF(log=LOG)
    nid_map: dict[tuple[int, int, int], int] = {}
    nid = 1
    for k in range(nz + 1):
        for j in range(ny + 1):
            for i in range(nx + 1):
                nid_map[(i, j, k)] = nid
                model.add_grid(nid, [float(i), float(j), float(k)])
                nid += 1

    eid = 1
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                pid = 1 if i == 0 else 2
                nids = [
                    nid_map[(i, j, k)],
                    nid_map[(i + 1, j, k)],
                    nid_map[(i + 1, j + 1, k)],
                    nid_map[(i, j + 1, k)],
                    nid_map[(i, j, k + 1)],
                    nid_map[(i + 1, j, k + 1)],
                    nid_map[(i + 1, j + 1, k + 1)],
                    nid_map[(i, j + 1, k + 1)],
                ]
                model.add_chexa(eid, pid, nids)
                eid += 1

    model.add_psolid(1, 1)
    model.add_mat1(1, 3.0e7, None, 0.3)
    if nx > 1:
        model.add_psolid(2, 2)
        model.add_mat1(2, 1.0e7, None, 0.33)
    model.setup(run_geom_check=False)
    return model


class TestVectorFreeEdges(unittest.TestCase):
    """Tests for pyNastran.bdfv.mesh_utils.free_edges."""

    def test_empty_model(self) -> None:
        model = BDF(log=LOG)
        model.setup(run_geom_check=False)
        self.assertEqual(free_edges(model), [])
        self.assertEqual(non_paired_edges(model), [])
        self.assertEqual(free_edges_array(model).shape, (0, 2))
        self.assertEqual(non_paired_edges_array(model).shape, (0, 2))

    def test_tri_t_junction_and_eids_filter(self) -> None:
        """Single tri -> 2 tris -> 3 tris sharing edge (1, 3) (T-junction)."""
        model = BDF(log=LOG)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [1., 1., 0.])
        model.add_grid(4, [0., 1., 0.])
        model.add_grid(5, [1., 1., 1.])
        model.add_ctria3(1, 1, [1, 2, 3])
        model.add_pshell(1, 1, 0.1)
        model.add_mat1(1, 3.0e7, None, 0.3)
        model.setup(run_geom_check=False)

        expected_single = {(1, 2), (1, 3), (2, 3)}
        self.assertEqual(set(free_edges(model)), expected_single)
        self.assertEqual(set(non_paired_edges(model)), expected_single)
        self.assertEqual(set(free_edges(model, eids=1)), expected_single)
        self.assertEqual(set(free_edges(model, eids=[1])), expected_single)
        self.assertEqual(free_edges(model, eids=[]), [])

        # Add second tri sharing edge (1, 3)
        model = BDF(log=LOG)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [1., 1., 0.])
        model.add_grid(4, [0., 1., 0.])
        model.add_grid(5, [1., 1., 1.])
        model.add_ctria3(1, 1, [1, 2, 3])
        model.add_ctria3(2, 1, [1, 3, 4])
        model.add_pshell(1, 1, 0.1)
        model.add_mat1(1, 3.0e7, None, 0.3)
        model.setup(run_geom_check=False)

        expected_two = {(1, 2), (2, 3), (3, 4), (1, 4)}
        self.assertEqual(set(free_edges(model)), expected_two)
        self.assertEqual(set(non_paired_edges(model)), expected_two)

        # Add third tri sharing edge (1, 3) -> T-junction (count == 3)
        model = BDF(log=LOG)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [1., 1., 0.])
        model.add_grid(4, [0., 1., 0.])
        model.add_grid(5, [1., 1., 1.])
        model.add_ctria3(1, 1, [1, 2, 3])
        model.add_ctria3(2, 1, [1, 3, 4])
        model.add_ctria3(3, 1, [1, 3, 5])
        model.add_pshell(1, 1, 0.1)
        model.add_mat1(1, 3.0e7, None, 0.3)
        model.setup(run_geom_check=False)

        expected_free = {(1, 2), (2, 3), (3, 4), (1, 4), (3, 5), (1, 5)}
        expected_non_paired = expected_free | {(1, 3)}
        self.assertEqual(set(free_edges(model)), expected_free)
        self.assertEqual(set(non_paired_edges(model)), expected_non_paired)

        # Filtering to eids=[1, 2] ignores element 3, so (1, 3) is paired again
        self.assertEqual(set(free_edges(model, eids=[1, 2])), expected_two)
        self.assertEqual(set(non_paired_edges(model, eids=[1, 2])), expected_two)

        # Vectorized array helpers
        fe_arr = free_edges_array(model)
        npe_arr = non_paired_edges_array(model)
        self.assertEqual(fe_arr.shape, (6, 2))
        self.assertEqual(npe_arr.shape, (7, 2))

    def test_quad_grid_and_closed_box(self) -> None:
        """2x2 quad grid has 8 free edges; closed 6-quad box has 0 free edges."""
        # 2x2 quad grid (9 nodes, 4 quads)
        model = BDF(log=LOG)
        nid = 1
        for j in range(3):
            for i in range(3):
                model.add_grid(nid, [float(i), float(j), 0.0])
                nid += 1
        # Nodes:
        # 7 - 8 - 9
        # 4 - 5 - 6
        # 1 - 2 - 3
        model.add_cquad4(1, 1, [1, 2, 5, 4])
        model.add_cquad4(2, 1, [2, 3, 6, 5])
        model.add_cquad4(3, 1, [4, 5, 8, 7])
        model.add_cquad4(4, 1, [5, 6, 9, 8])
        model.add_pshell(1, 1, 0.1)
        model.add_mat1(1, 3.0e7, None, 0.3)
        model.setup(run_geom_check=False)

        expected = {(1, 2), (2, 3), (3, 6), (6, 9), (8, 9), (7, 8), (4, 7), (1, 4)}
        self.assertEqual(set(free_edges(model)), expected)
        self.assertEqual(set(non_paired_edges(model)), expected)

        # Closed unit cube (6 CQUAD4 faces -> 0 free edges, 0 non-paired edges)
        box = BDF(log=LOG)
        coords = [
            (0., 0., 0.), (1., 0., 0.), (1., 1., 0.), (0., 1., 0.),
            (0., 0., 1.), (1., 0., 1.), (1., 1., 1.), (0., 1., 1.),
        ]
        for i, xyz in enumerate(coords, start=1):
            box.add_grid(i, list(xyz))
        box.add_cquad4(1, 1, [1, 4, 3, 2])
        box.add_cquad4(2, 1, [5, 6, 7, 8])
        box.add_cquad4(3, 1, [1, 2, 6, 5])
        box.add_cquad4(4, 1, [2, 3, 7, 6])
        box.add_cquad4(5, 1, [3, 4, 8, 7])
        box.add_cquad4(6, 1, [4, 1, 5, 8])
        box.add_pshell(1, 1, 0.1)
        box.add_mat1(1, 3.0e7, None, 0.3)
        box.setup(run_geom_check=False)

        self.assertEqual(free_edges(box), [])
        self.assertEqual(non_paired_edges(box), [])

    def test_mixed_shell_types_and_quadratic_shells(self) -> None:
        """CTRIA6, CTRIAR, CQUAD8, CQUADR, CSHEAR all contribute corner edges."""
        model = BDF(log=LOG)
        # 6 corner nodes in a 2x1 strip + midside nodes
        # 4 -- 5 -- 6
        # | q8 |sh  |
        # 1 -- 2 -- 3
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [2., 0., 0.])
        model.add_grid(4, [0., 1., 0.])
        model.add_grid(5, [1., 1., 0.])
        model.add_grid(6, [2., 1., 0.])
        # Midsides for CQUAD8 (1-2-5-4)
        model.add_grid(11, [0.5, 0.0, 0.0])
        model.add_grid(12, [1.0, 0.5, 0.0])
        model.add_grid(13, [0.5, 1.0, 0.0])
        model.add_grid(14, [0.0, 0.5, 0.0])
        # Extra node for CTRIA6 & CTRIAR
        model.add_grid(7, [2., 2., 0.])
        model.add_grid(15, [1.5, 1.0, 0.0])
        model.add_grid(16, [2.0, 1.5, 0.0])
        model.add_grid(17, [1.5, 1.5, 0.0])

        model.add_cquad8(1, 1, [1, 2, 5, 4, 11, 12, 13, 14])
        model.add_cshear(2, 2, [2, 3, 6, 5])
        model.add_ctria6(3, 1, [5, 6, 7, 15, 16, 17])
        # Also test CTRIAR, CQUADR, and a collapsed quad [4, 5, 7, 4]
        model.add_grid(8, [0., 2., 0.])
        model.add_cquadr(4, 1, [4, 5, 7, 8])
        model.add_ctriar(5, 1, [7, 8, 9])
        model.add_grid(9, [1., 3., 0.])
        model.add_pshell(1, 1, 0.1)
        model.add_pshear(2, 1, 0.1)
        model.add_mat1(1, 3.0e7, None, 0.3)
        model.setup(run_geom_check=False)

        # Shared edges: (2,5), (5,6), (4,5), (5,7), (7,8)
        expected = {(1, 2), (2, 3), (3, 6), (6, 7), (7, 9), (8, 9), (4, 8), (1, 4)}
        self.assertEqual(set(free_edges(model)), expected)

        # Collapsed quad [1, 2, 3, 1] should drop degenerate edge (1, 1)
        m_deg = BDF(log=LOG)
        m_deg.add_grid(1, [0., 0., 0.])
        m_deg.add_grid(2, [1., 0., 0.])
        m_deg.add_grid(3, [0., 1., 0.])
        m_deg.add_cquad4(1, 1, [1, 2, 3, 1])
        m_deg.add_pshell(1, 1, 0.1)
        m_deg.add_mat1(1, 3.0e7, None, 0.3)
        m_deg.setup(run_geom_check=False)
        self.assertEqual(set(free_edges(m_deg)), {(1, 2), (2, 3), (1, 3)})


class TestVectorFreeFaces(unittest.TestCase):
    """Tests for pyNastran.bdfv.mesh_utils.free_faces."""

    def test_single_linear_solids_and_outward_normals(self) -> None:
        """Verify face counts and outward normals for CHEXA8, CTETRA4, CPENTA6, CPYRAM5."""
        # 1. CHEXA8
        m_hex = BDF(log=LOG)
        _add_unit_chexa8(m_hex, 1, 1)
        m_hex.add_psolid(1, 1)
        m_hex.add_mat1(1, 3.0e7, None, 0.3)
        m_hex.setup(run_geom_check=False)

        eid_faces = get_element_faces(m_hex)
        self.assertEqual(len(eid_faces), 6)
        eid_set, face_map = get_solid_skin_faces(m_hex)
        self.assertEqual(len(eid_set), 6)
        _verify_outward_normals(m_hex, np.array([0.5, 0.5, 0.5]), [face_map[k] for k in eid_set])

        # 2. CTETRA4
        m_tet = BDF(log=LOG)
        m_tet.add_grid(1, [0., 0., 0.])
        m_tet.add_grid(2, [1., 0., 0.])
        m_tet.add_grid(3, [0., 1., 0.])
        m_tet.add_grid(4, [0., 0., 1.])
        m_tet.add_ctetra(1, 1, [1, 2, 3, 4])
        m_tet.add_psolid(1, 1)
        m_tet.add_mat1(1, 3.0e7, None, 0.3)
        m_tet.setup(run_geom_check=False)

        eid_set, face_map = get_solid_skin_faces(m_tet)
        self.assertEqual(len(eid_set), 4)
        _verify_outward_normals(m_tet, np.array([0.25, 0.25, 0.25]), [face_map[k] for k in eid_set])

        # 3. CPENTA6
        m_pen = BDF(log=LOG)
        m_pen.add_grid(1, [0., 0., 0.])
        m_pen.add_grid(2, [1., 0., 0.])
        m_pen.add_grid(3, [0., 1., 0.])
        m_pen.add_grid(4, [0., 0., 1.])
        m_pen.add_grid(5, [1., 0., 1.])
        m_pen.add_grid(6, [0., 1., 1.])
        m_pen.add_cpenta(1, 1, [1, 2, 3, 4, 5, 6])
        m_pen.add_psolid(1, 1)
        m_pen.add_mat1(1, 3.0e7, None, 0.3)
        m_pen.setup(run_geom_check=False)

        skin_arrs = get_solid_skin_faces_arrays(m_pen)
        self.assertEqual(skin_arrs[3][1].shape, (2, 3))
        self.assertEqual(skin_arrs[4][1].shape, (3, 4))
        eid_set, face_map = get_solid_skin_faces(m_pen)
        self.assertEqual(len(eid_set), 5)
        _verify_outward_normals(m_pen, np.array([1./3., 1./3., 0.5]), [face_map[k] for k in eid_set])

        # 4. CPYRAM5
        m_pyr = BDF(log=LOG)
        m_pyr.add_grid(1, [0., 0., 0.])
        m_pyr.add_grid(2, [1., 0., 0.])
        m_pyr.add_grid(3, [1., 1., 0.])
        m_pyr.add_grid(4, [0., 1., 0.])
        m_pyr.add_grid(5, [0.5, 0.5, 1.0])
        m_pyr.add_cpyram(1, 1, [1, 2, 3, 4, 5])
        m_pyr.add_psolid(1, 1)
        m_pyr.add_mat1(1, 3.0e7, None, 0.3)
        m_pyr.setup(run_geom_check=False)

        skin_arrs = get_solid_skin_faces_arrays(m_pyr)
        self.assertEqual(skin_arrs[3][1].shape, (4, 3))
        self.assertEqual(skin_arrs[4][1].shape, (1, 4))
        eid_set, face_map = get_solid_skin_faces(m_pyr)
        self.assertEqual(len(eid_set), 5)
        _verify_outward_normals(m_pyr, np.array([0.5, 0.5, 0.2]), [face_map[k] for k in eid_set])

    def test_multi_element_blocks_cancel_internal_faces(self) -> None:
        """Internal shared faces cancel in multi-element CHEXA, CPENTA, and mixed blocks."""
        # 2x2x2 CHEXA8 block -> 8*6 = 48 total faces, 24 exterior skin faces
        m_block = _build_grid_of_hexas(2, 2, 2)
        all_faces = get_element_faces(m_block)
        self.assertEqual(len(all_faces), 48)
        eid_set, _face_map = get_solid_skin_faces(m_block)
        self.assertEqual(len(eid_set), 24)

        # Subset filtering via element_ids
        sub_faces = get_element_faces(m_block, element_ids=[1, 2])
        self.assertEqual(len(sub_faces), 12)
        sub_skin, _ = get_solid_skin_faces(m_block, element_ids=[1, 2])
        self.assertEqual(len(sub_skin), 10)

        # Mixed CHEXA8 + CPYRAM5 sharing top face [5, 6, 7, 8]
        m_mix = BDF(log=LOG)
        _add_unit_chexa8(m_mix, 1, 1)
        m_mix.add_grid(9, [0.5, 0.5, 2.0])
        m_mix.add_cpyram(2, 1, [5, 6, 7, 8, 9])
        m_mix.add_psolid(1, 1)
        m_mix.add_mat1(1, 3.0e7, None, 0.3)
        m_mix.setup(run_geom_check=False)

        skin_arrs = get_solid_skin_faces_arrays(m_mix)
        # 6 - 1 = 5 quad faces from hex (top face cancelled with pyramid base), 4 tri faces from pyramid
        self.assertEqual(skin_arrs[4][1].shape, (5, 4))
        self.assertEqual(skin_arrs[3][1].shape, (4, 3))

    def test_quadratic_solids_ctetra10_and_chexa20(self) -> None:
        """Verify CTETRA10, CHEXA20, CPENTA15, CPYRAM13 face extraction, deduplication, and midside alignment."""
        # --- Two CTETRA10 sharing face (1, 2, 3) with midsides (5, 6, 7) ---
        m_tet10 = BDF(log=LOG)
        pts = {
            1: (0., 0., 0.),
            2: (1., 0., 0.),
            3: (0., 1., 0.),
            4: (0., 0., 1.),
            11: (0., 0., -1.),
        }
        # Shared base midsides
        pts[5] = (0.5, 0.0, 0.0)   # 1-2
        pts[6] = (0.5, 0.5, 0.0)   # 2-3
        pts[7] = (0.0, 0.5, 0.0)   # 3-1
        # Upper tet midsides to node 4
        pts[8] = (0.0, 0.0, 0.5)   # 1-4
        pts[9] = (0.5, 0.0, 0.5)   # 2-4
        pts[10] = (0.0, 0.5, 0.5)  # 3-4
        # Lower tet midsides to node 11
        pts[12] = (0.0, 0.0, -0.5)  # 1-11
        pts[13] = (0.5, 0.0, -0.5)  # 2-11
        pts[14] = (0.0, 0.5, -0.5)  # 3-11
        for nid, xyz in pts.items():
            m_tet10.add_grid(nid, list(xyz))
        # Upper tet: positive volume with base (1,2,3) -> apex 4
        m_tet10.add_ctetra(1, 1, [1, 2, 3, 4, 5, 6, 7, 8, 9, 10])
        # Lower tet: positive volume with base (1,3,2) -> apex 11
        m_tet10.add_ctetra(2, 1, [1, 3, 2, 11, 7, 6, 5, 12, 14, 13])
        m_tet10.add_psolid(1, 1)
        m_tet10.add_mat1(1, 3.0e7, None, 0.3)
        m_tet10.setup(run_geom_check=False)

        all_arrs = get_element_faces_arrays(m_tet10)
        self.assertEqual(all_arrs[6][1].shape, (8, 6))
        skin_arrs = get_solid_skin_faces_arrays(m_tet10)
        self.assertEqual(skin_arrs[6][1].shape, (6, 6))
        _verify_quadratic_face_midsides(m_tet10, skin_arrs[6][1].tolist())
        # Verify outward normals for element 1 alone
        s1, fm1 = get_solid_skin_faces(m_tet10, element_ids=[1])
        self.assertEqual(len(s1), 4)
        _verify_outward_normals(m_tet10, np.array([0.25, 0.25, 0.25]), [fm1[k] for k in s1])

        # --- Two CHEXA20 sharing an 8-node face ---
        m_hex20 = BDF(log=LOG)
        coord_to_nid: dict[tuple[float, float, float], int] = {}
        next_nid = 1

        def get_nid(x: float, y: float, z: float) -> int:
            nonlocal next_nid
            key = (round(x, 6), round(y, 6), round(z, 6))
            if key not in coord_to_nid:
                coord_to_nid[key] = next_nid
                m_hex20.add_grid(next_nid, [x, y, z])
                next_nid += 1
            return coord_to_nid[key]

        for eid, ox in ((1, 0.0), (2, 1.0)):
            corners = [
                (ox, 0., 0.), (ox + 1., 0., 0.), (ox + 1., 1., 0.), (ox, 1., 0.),
                (ox, 0., 1.), (ox + 1., 0., 1.), (ox + 1., 1., 1.), (ox, 1., 1.),
            ]
            mid_pairs = [
                (0, 1), (1, 2), (2, 3), (3, 0),
                (0, 4), (1, 5), (2, 6), (3, 7),
                (4, 5), (5, 6), (6, 7), (7, 4),
            ]
            nids = [get_nid(*c) for c in corners]
            for a, b in mid_pairs:
                ca, cb = corners[a], corners[b]
                nids.append(get_nid(0.5 * (ca[0] + cb[0]), 0.5 * (ca[1] + cb[1]), 0.5 * (ca[2] + cb[2])))
            m_hex20.add_chexa(eid, 1, nids)

        m_hex20.add_psolid(1, 1)
        m_hex20.add_mat1(1, 3.0e7, None, 0.3)
        m_hex20.setup(run_geom_check=False)

        all_hex = get_element_faces_arrays(m_hex20)
        self.assertEqual(all_hex[8][1].shape, (12, 8))
        skin_hex = get_solid_skin_faces_arrays(m_hex20)
        self.assertEqual(skin_hex[8][1].shape, (10, 8))
        _verify_quadratic_face_midsides(m_hex20, skin_hex[8][1].tolist())
        sh1, fmh1 = get_solid_skin_faces(m_hex20, element_ids=[1])
        self.assertEqual(len(sh1), 6)
        _verify_outward_normals(m_hex20, np.array([0.5, 0.5, 0.5]), [fmh1[k] for k in sh1])

        # Write and re-read quadratic skins (CTRIA6 and CQUAD8)
        with tempfile.TemporaryDirectory() as tmpdir:
            tet_skin_bdf = Path(tmpdir) / 'tet10_skin.bdf'
            write_skin_solid_faces(m_tet10, tet_skin_bdf)
            tet_skin = read_bdf(tet_skin_bdf, punch=True, log=LOG, validate=False)
            self.assertEqual(tet_skin.ctria6.n, 6)
            self.assertEqual(free_edges(tet_skin), [])

            hex_skin_bdf = Path(tmpdir) / 'hex20_skin.bdf'
            write_skin_solid_faces(m_hex20, hex_skin_bdf)
            hex_skin = read_bdf(hex_skin_bdf, punch=True, log=LOG, validate=False)
            self.assertEqual(hex_skin.cquad8.n, 10)
            self.assertAlmostEqual(float(hex_skin.cquad8.area().sum()), 10.0, places=10)
            self.assertEqual(free_edges(hex_skin), [])

        # --- CPENTA15 ---
        m_pen15 = BDF(log=LOG)
        p_corners = [
            (0., 0., 0.), (1., 0., 0.), (0., 1., 0.),
            (0., 0., 1.), (1., 0., 1.), (0., 1., 1.),
        ]
        p_mids = [
            (0, 1), (1, 2), (2, 0),
            (0, 3), (1, 4), (2, 5),
            (3, 4), (4, 5), (5, 3),
        ]
        p_coords = list(p_corners) + [
            tuple(0.5 * (p_corners[a][k] + p_corners[b][k]) for k in range(3))
            for a, b in p_mids
        ]
        for i, xyz in enumerate(p_coords, start=1):
            m_pen15.add_grid(i, list(xyz))
        m_pen15.add_cpenta(1, 1, list(range(1, 16)))
        m_pen15.add_psolid(1, 1)
        m_pen15.add_mat1(1, 3.0e7, None, 0.3)
        m_pen15.setup(run_geom_check=False)

        pen15_skin = get_solid_skin_faces_arrays(m_pen15)
        self.assertEqual(pen15_skin[6][1].shape, (2, 6))
        self.assertEqual(pen15_skin[8][1].shape, (3, 8))
        _verify_quadratic_face_midsides(m_pen15, pen15_skin[6][1].tolist() + pen15_skin[8][1].tolist())
        _verify_outward_normals(m_pen15, np.array([1./3., 1./3., 0.5]),
                                pen15_skin[6][1].tolist() + pen15_skin[8][1].tolist())

        # --- CPYRAM13 ---
        m_pyr13 = BDF(log=LOG)
        y_corners = [
            (0., 0., 0.), (1., 0., 0.), (1., 1., 0.), (0., 1., 0.),
            (0.5, 0.5, 1.0),
        ]
        y_mids = [
            (0, 1), (1, 2), (2, 3), (3, 0),
            (0, 4), (1, 4), (2, 4), (3, 4),
        ]
        y_coords = list(y_corners) + [
            tuple(0.5 * (y_corners[a][k] + y_corners[b][k]) for k in range(3))
            for a, b in y_mids
        ]
        for i, xyz in enumerate(y_coords, start=1):
            m_pyr13.add_grid(i, list(xyz))
        m_pyr13.add_cpyram(1, 1, list(range(1, 14)))
        m_pyr13.add_psolid(1, 1)
        m_pyr13.add_mat1(1, 3.0e7, None, 0.3)
        m_pyr13.setup(run_geom_check=False)

        pyr13_skin = get_solid_skin_faces_arrays(m_pyr13)
        self.assertEqual(pyr13_skin[8][1].shape, (1, 8))
        self.assertEqual(pyr13_skin[6][1].shape, (4, 6))
        _verify_quadratic_face_midsides(m_pyr13, pyr13_skin[6][1].tolist() + pyr13_skin[8][1].tolist())
        _verify_outward_normals(m_pyr13, np.array([0.5, 0.5, 0.2]),
                                pyr13_skin[6][1].tolist() + pyr13_skin[8][1].tolist())


class TestVectorSkinSolidElements(unittest.TestCase):
    """Tests for write_skin_solid_faces and skin_solid_elements."""

    def test_write_and_reread_chexa_block_skin(self) -> None:
        """Skin a 2x1x1 CHEXA8 block with 2 materials, write BDF, re-read, verify area & watertightness."""
        model = _build_grid_of_hexas(2, 1, 1)

        with tempfile.TemporaryDirectory() as tmpdir:
            skin_bdf = Path(tmpdir) / 'hex_skin.bdf'
            write_skin_solid_faces(model, skin_bdf, write_solids=False, write_shells=True)
            self.assertTrue(skin_bdf.exists())

            skin_read = read_bdf(skin_bdf, punch=True, log=LOG, validate=False)
            self.assertEqual(skin_read.cquad4.n, 10)
            self.assertEqual(skin_read.ctria3.n, 0)
            self.assertEqual(skin_read.chexa.n, 0)
            self.assertEqual(skin_read.pshell.n, 2)
            self.assertEqual(skin_read.mat1.n, 2)
            self.assertEqual(skin_read.grid.n, 12)
            # Surface area of 2x1x1 box = 2*(2*1 + 2*1 + 1*1) = 10.0
            self.assertAlmostEqual(float(skin_read.cquad4.area().sum()), 10.0, places=10)
            # Closed watertight skin has 0 free edges!
            self.assertEqual(free_edges(skin_read), [])

            # Also test write_solids=True, write_shells=True
            both_bdf = Path(tmpdir) / 'hex_both.bdf'
            write_skin_solid_faces(model, both_bdf, write_solids=True, write_shells=True)
            both_read = read_bdf(both_bdf, punch=True, log=LOG, validate=False)
            self.assertEqual(both_read.cquad4.n, 10)
            self.assertEqual(both_read.chexa.n, 2)
            self.assertEqual(both_read.psolid.n, 2)
            self.assertEqual(both_read.pshell.n, 2)

    def test_skin_solid_elements_in_memory_and_mixed_mesh(self) -> None:
        """Test skin_solid_elements on a cube split into two CPENTA6 wedges."""
        model = BDF(log=LOG)
        coords = [
            (0., 0., 0.), (1., 0., 0.), (1., 1., 0.), (0., 1., 0.),
            (0., 0., 1.), (1., 0., 1.), (1., 1., 1.), (0., 1., 1.),
        ]
        for i, xyz in enumerate(coords, start=1):
            model.add_grid(i, list(xyz))
        # Diagonal plane (1, 3, 7, 5) splits unit cube into 2 CPENTA6 wedges
        model.add_cpenta(1, 1, [1, 2, 3, 5, 6, 7])
        model.add_cpenta(2, 1, [1, 3, 4, 5, 7, 8])
        model.add_psolid(1, 1)
        model.add_mat1(1, 3.0e7, None, 0.3)
        model.setup(run_geom_check=False)

        with tempfile.TemporaryDirectory() as tmpdir:
            skin_bdf = Path(tmpdir) / 'penta_skin.bdf'
            skin_model = skin_solid_elements(model, skin_filename=skin_bdf)
            self.assertEqual(skin_model.ctria3.n, 4)
            self.assertEqual(skin_model.cquad4.n, 4)
            self.assertEqual(skin_model.pshell.n, 1)
            self.assertEqual(skin_model.mat1.n, 1)
            total_area = float(skin_model.ctria3.area().sum() + skin_model.cquad4.area().sum())
            self.assertAlmostEqual(total_area, 6.0, places=10)
            self.assertEqual(free_edges(skin_model), [])

            # Re-read written file and confirm identical counts & area
            reread = read_bdf(skin_bdf, punch=True, log=LOG, validate=False)
            self.assertEqual(reread.ctria3.n, 4)
            self.assertEqual(reread.cquad4.n, 4)
            reread_area = float(reread.ctria3.area().sum() + reread.cquad4.area().sum())
            self.assertAlmostEqual(reread_area, 6.0, places=10)
            self.assertEqual(free_edges(reread), [])

    def test_write_skin_invalid_flags(self) -> None:
        model = _build_grid_of_hexas(1, 1, 1)
        with tempfile.TemporaryDirectory() as tmpdir:
            with self.assertRaises(RuntimeError):
                write_skin_solid_faces(model, Path(tmpdir) / 'bad.bdf',
                                       write_solids=False, write_shells=False)
            with self.assertRaises(RuntimeError):
                skin_solid_elements(model, write_solids=False, write_shells=False)

    def test_solid_bending_ctetra_model(self) -> None:
        """Skin the repo's solid_bending.bdf (186 CTETRA4) and verify closed CTRIA3 skin."""
        bdf_filename = MODEL_PATH / 'solid_bending' / 'solid_bending.bdf'
        if not bdf_filename.exists():
            self.skipTest(f'{bdf_filename} not found')

        model = read_bdf(bdf_filename, log=LOG, validate=False)
        with tempfile.TemporaryDirectory() as tmpdir:
            skin_bdf = Path(tmpdir) / 'solid_bending_skin.bdf'
            write_skin_solid_faces(model, skin_bdf)
            skin_read = read_bdf(skin_bdf, punch=True, log=LOG, validate=False)
            self.assertGreater(skin_read.ctria3.n, 0)
            self.assertEqual(skin_read.ctetra.n, 0)
            self.assertEqual(free_edges(skin_read), [])


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
