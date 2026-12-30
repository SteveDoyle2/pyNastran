# coding: utf-8
"""Unit tests for vectorized BDF mirroring (pyNastran.bdfv.mesh_utils.mirror_mesh)."""
from __future__ import annotations
from io import StringIO
import unittest
import numpy as np
from cpylog import SimpleLogger

from pyNastran.bdfv.bdf import BDF, read_bdf
from pyNastran.bdfv.mesh_utils.mass_properties import mass_properties
from pyNastran.bdfv.mesh_utils.mirror_mesh import (
    bdf_mirror,
    bdf_mirror_plane,
    write_bdf_symmetric,
    _asymmetrically_mirror_coords,
)


def _make_base_model(log: SimpleLogger) -> BDF:
    """Creates a basic model with a material and shell/solid properties."""
    model = BDF(log=log, debug=False)
    model.add_mat1(100, 3.0e7, None, 0.3, rho=2.0)
    model.add_pshell(10, mid1=100, t=0.5)
    model.add_psolid(20, 100)
    return model


def _total_mass_props(model: BDF, sym_axis: str='') -> tuple[float, np.ndarray, np.ndarray]:
    """Returns total (mass, cg, inertia) aggregated across all elements."""
    _, mass_arr, cg_arr, inertia_arr = mass_properties(model, sym_axis=sym_axis)
    total_mass = float(mass_arr.sum())
    total_cg = (mass_arr[:, np.newaxis] * cg_arr).sum(axis=0) / total_mass
    total_inertia = inertia_arr.sum(axis=0)
    return total_mass, total_cg, total_inertia


class TestVectorMirror(unittest.TestCase):
    def setUp(self) -> None:
        self.log = SimpleLogger(level='warning')

    def test_mirror_planes_xz_yz_xy_shells(self) -> None:
        """Tests CTRIA3 and CQUAD4 mirroring across xz, yz, and xy planes."""
        for plane, iy in [('xz', 1), ('yz', 0), ('xy', 2), ('ZX', 1)]:
            model = _make_base_model(self.log)
            # Tilted quad & tri in the (+x, +y, +z) octant so all normal components are nonzero
            model.add_grid(1, [1.0, 2.0, 3.0])
            model.add_grid(2, [3.0, 2.5, 3.2])
            model.add_grid(3, [3.2, 4.5, 4.0])
            model.add_grid(4, [1.1, 4.2, 3.8])
            model.add_grid(5, [4.5, 3.0, 5.0])

            model.add_cquad4(1, 10, [1, 2, 3, 4], zoffset=0.25)
            model.add_ctria3(2, 10, [2, 5, 3], zoffset=-0.1)
            model.setup(run_geom_check=True)

            area_q1 = model.cquad4.area().copy()
            norm_q1 = model.cquad4.normal().copy()
            area_t1 = model.ctria3.area().copy()
            norm_t1 = model.ctria3.normal().copy()
            mass1, cg1, _ = _total_mass_props(model)

            model, nid_offset, eid_offset = bdf_mirror(
                model, plane=plane, log=self.log, debug=False)

            self.assertEqual(nid_offset, 5)
            self.assertEqual(eid_offset, 2)
            self.assertEqual(model.grid.n, 10)
            self.assertEqual(model.cquad4.n, 2)
            self.assertEqual(model.ctria3.n, 2)

            # Areas must remain positive and equal
            area_q2 = model.cquad4.area()
            area_t2 = model.ctria3.area()
            self.assertTrue(np.all(area_q2 > 0.0))
            self.assertTrue(np.all(area_t2 > 0.0))
            np.testing.assert_allclose(area_q2[0], area_q2[1], rtol=1e-12)
            np.testing.assert_allclose(area_t2[0], area_t2[1], rtol=1e-12)

            # Normals must be exact reflections of the originals
            reflect = np.ones(3)
            reflect[iy] = -1.0
            norm_q2 = model.cquad4.normal()
            norm_t2 = model.ctria3.normal()
            np.testing.assert_allclose(norm_q2[1], norm_q1[0] * reflect, atol=1e-12)
            np.testing.assert_allclose(norm_t2[1], norm_t1[0] * reflect, atol=1e-12)

            # Total mass doubles and CG lies on symmetry plane
            mass2, cg2, _ = _total_mass_props(model)
            np.testing.assert_allclose(mass2, 2.0 * mass1, rtol=1e-12)
            np.testing.assert_allclose(cg2[iy], 0.0, atol=1e-12)

    def test_mirror_higher_order_shells_and_cshear(self) -> None:
        """Tests CTRIA6, CQUAD8, CTRIAR, CQUADR, and CSHEAR mirroring."""
        model = _make_base_model(self.log)
        model.add_pshear(15, 100, t=0.2)
        # Corners
        model.add_grid(1, [0.0, 1.0, 0.0])
        model.add_grid(2, [2.0, 1.0, 0.0])
        model.add_grid(3, [2.0, 3.0, 0.0])
        model.add_grid(4, [0.0, 3.0, 0.0])
        # Midsides for CQUAD8
        model.add_grid(5, [1.0, 1.0, 0.0])
        model.add_grid(6, [2.0, 2.0, 0.0])
        model.add_grid(7, [1.0, 3.0, 0.0])
        model.add_grid(8, [0.0, 2.0, 0.0])
        # Midside on diagonal 1-3 for CTRIA6
        model.add_grid(9, [1.0, 2.0, 0.0])

        model.add_cquad8(1, 10, [1, 2, 3, 4, 5, 6, 7, 8])
        model.add_ctria6(2, 10, [1, 2, 3, 5, 6, 9])
        model.add_cquadr(3, 10, [1, 2, 3, 4])
        model.add_ctriar(4, 10, [1, 2, 3])
        model.add_cshear(5, 15, [1, 2, 3, 4])
        model.setup(run_geom_check=True)

        model, nid_offset, eid_offset = bdf_mirror(
            model, plane='xz', log=self.log, debug=False)

        self.assertEqual(model.cquad8.n, 2)
        self.assertEqual(model.ctria6.n, 2)
        self.assertEqual(model.cquadr.n, 2)
        self.assertEqual(model.ctriar.n, 2)
        self.assertEqual(model.cshear.n, 2)

        # Check all mirrored shell normals point in +Z (reflected from +Z across xz)
        for card in (model.cquad8, model.ctria6, model.cquadr, model.ctriar):
            areas = card.area()
            norms = card.normal()
            np.testing.assert_allclose(areas[0], areas[1], rtol=1e-12)
            np.testing.assert_allclose(norms[1], [0.0, 0.0, 1.0], atol=1e-12)

        # Verify midside nodes on mirrored CQUAD8 lie at the midpoints of their edges
        xyz = model.grid.xyz_cid0()
        nids = model.grid.node_id
        q8_m = model.cquad8.nodes[1]
        idx = np.searchsorted(nids, q8_m)
        pts = xyz[idx]
        np.testing.assert_allclose(pts[4], 0.5 * (pts[0] + pts[1]), atol=1e-12)
        np.testing.assert_allclose(pts[5], 0.5 * (pts[1] + pts[2]), atol=1e-12)
        np.testing.assert_allclose(pts[6], 0.5 * (pts[2] + pts[3]), atol=1e-12)
        np.testing.assert_allclose(pts[7], 0.5 * (pts[3] + pts[0]), atol=1e-12)

    def test_mirror_solids_linear_and_quadratic(self) -> None:
        """Tests CTETRA (4&10), CHEXA (8&20), CPENTA (6&15), CPYRAM (5&13) volumes > 0."""
        for plane, iy in [('xz', 1), ('yz', 0), ('xy', 2)]:
            model = _make_base_model(self.log)

            # 1. CHEXA8: [1..3] x [1..4] x [1..5] -> vol = 2*3*4 = 24
            hex_pts = [
                [1., 1., 1.], [3., 1., 1.], [3., 4., 1.], [1., 4., 1.],
                [1., 1., 5.], [3., 1., 5.], [3., 4., 5.], [1., 4., 5.],
            ]
            for i, p in enumerate(hex_pts, start=1):
                model.add_grid(i, p)
            model.add_chexa(1, 20, [1, 2, 3, 4, 5, 6, 7, 8])

            # 2. CTETRA4: vol = (1/6) * 2 * 3 * 4 = 4
            model.add_ctetra(2, 20, [1, 2, 4, 5])

            # 3. CPENTA6: vol = 0.5 * 2 * 3 * 4 = 12
            model.add_cpenta(3, 20, [1, 2, 4, 5, 6, 8])

            # 4. CPYRAM5: base [1,2,3,4], apex 9=(2,2.5,5) -> vol = (1/3)*6*4 = 8
            model.add_grid(9, [2.0, 2.5, 5.0])
            model.add_cpyram(4, 20, [1, 2, 3, 4, 9])

            model.setup(run_geom_check=True)
            v_hex1 = model.chexa.volume().copy()
            v_tet1 = model.ctetra.volume().copy()
            v_pen1 = model.cpenta.volume().copy()
            v_pyr1 = model.cpyram.volume().copy()
            mass1, _, _ = _total_mass_props(model)

            model, nid_offset, eid_offset = bdf_mirror(
                model, plane=plane, log=self.log, debug=False)

            for card, v_orig in [
                (model.chexa, v_hex1[0]),
                (model.ctetra, v_tet1[0]),
                (model.cpenta, v_pen1[0]),
                (model.cpyram, v_pyr1[0]),
            ]:
                vols = card.volume()
                self.assertEqual(len(vols), 2)
                self.assertGreater(vols[0], 0.0, f'{card.type} orig vol <= 0')
                self.assertGreater(vols[1], 0.0, f'{card.type} mirror vol <= 0 on plane={plane}')
                np.testing.assert_allclose(vols[1], v_orig, rtol=1e-12)

            mass2, cg2, _ = _total_mass_props(model)
            np.testing.assert_allclose(mass2, 2.0 * mass1, rtol=1e-12)
            np.testing.assert_allclose(cg2[iy], 0.0, atol=1e-12)

    def test_mirror_quadratic_solids(self) -> None:
        """Tests CTETRA10, CPENTA15, CPYRAM13, and CHEXA20 positive volumes & midside mapping."""
        model = _make_base_model(self.log)
        nid = 1

        def add_pts(pts):
            nonlocal nid
            ids = []
            for p in pts:
                model.add_grid(nid, p)
                ids.append(nid)
                nid += 1
            return ids

        # CHEXA20
        c = np.array([
            [1., 1., 1.], [3., 1., 1.], [3., 3., 1.], [1., 3., 1.],
            [1., 1., 3.], [3., 1., 3.], [3., 3., 3.], [1., 3., 3.],
        ])
        m = np.array([
            0.5*(c[0]+c[1]), 0.5*(c[1]+c[2]), 0.5*(c[2]+c[3]), 0.5*(c[3]+c[0]),
            0.5*(c[0]+c[4]), 0.5*(c[1]+c[5]), 0.5*(c[2]+c[6]), 0.5*(c[3]+c[7]),
            0.5*(c[4]+c[5]), 0.5*(c[5]+c[6]), 0.5*(c[6]+c[7]), 0.5*(c[7]+c[4]),
        ])
        hex20_ids = add_pts(np.vstack([c, m]))
        model.add_chexa(1, 20, hex20_ids)

        # CTETRA10
        tc = np.array([[1., 1., 1.], [3., 1., 1.], [1., 3., 1.], [1., 1., 3.]])
        tm = np.array([
            0.5*(tc[0]+tc[1]), 0.5*(tc[1]+tc[2]), 0.5*(tc[0]+tc[2]),
            0.5*(tc[0]+tc[3]), 0.5*(tc[1]+tc[3]), 0.5*(tc[2]+tc[3]),
        ])
        tet10_ids = add_pts(np.vstack([tc, tm]))
        model.add_ctetra(2, 20, tet10_ids)

        # CPENTA15
        pc = np.array([
            [1., 1., 1.], [3., 1., 1.], [1., 3., 1.],
            [1., 1., 3.], [3., 1., 3.], [1., 3., 3.],
        ])
        pm = np.array([
            0.5*(pc[0]+pc[1]), 0.5*(pc[1]+pc[2]), 0.5*(pc[0]+pc[2]),
            0.5*(pc[0]+pc[3]), 0.5*(pc[1]+pc[4]), 0.5*(pc[2]+pc[5]),
            0.5*(pc[3]+pc[4]), 0.5*(pc[4]+pc[5]), 0.5*(pc[3]+pc[5]),
        ])
        pen15_ids = add_pts(np.vstack([pc, pm]))
        model.add_cpenta(3, 20, pen15_ids)

        # CPYRAM13
        yc = np.array([
            [1., 1., 1.], [3., 1., 1.], [3., 3., 1.], [1., 3., 1.],
            [2., 2., 3.],
        ])
        ym = np.array([
            0.5*(yc[0]+yc[1]), 0.5*(yc[1]+yc[2]), 0.5*(yc[2]+yc[3]), 0.5*(yc[3]+yc[0]),
            0.5*(yc[0]+yc[4]), 0.5*(yc[1]+yc[4]), 0.5*(yc[2]+yc[4]), 0.5*(yc[3]+yc[4]),
        ])
        pyr13_ids = add_pts(np.vstack([yc, ym]))
        model.add_cpyram(4, 20, pyr13_ids)

        model.setup(run_geom_check=True)
        v_orig = [
            model.chexa.volume()[0],
            model.ctetra.volume()[0],
            model.cpenta.volume()[0],
            model.cpyram.volume()[0],
        ]

        model, _, _ = bdf_mirror(model, plane='xz', log=self.log, debug=False)

        for card, v0 in zip([model.chexa, model.ctetra, model.cpenta, model.cpyram], v_orig):
            vols = card.volume()
            self.assertEqual(len(vols), 2)
            self.assertGreater(vols[1], 0.0, f'{card.type} quadratic mirrored vol <= 0')
            np.testing.assert_allclose(vols[1], v0, rtol=1e-8)

    def test_mirror_1d_elements(self) -> None:
        """Tests CROD, CONROD, CTUBE, CBAR, CBEAM, CBUSH mirroring."""
        model = _make_base_model(self.log)
        model.add_prod(30, 100, A=1.5)
        model.add_ptube(31, 100, OD1=2.0, t=0.1)
        model.add_pbar(32, 100, area=1.0, i1=1.0, i2=2.0, j=0.5)
        model.add_pbeam(33, 100, xxb=[0.0, 1.0], so=['YES', 'YES'],
                        area=[1.0, 1.0], i1=[1.0, 1.0], i2=[2.0, 2.0],
                        i12=[0.0, 0.0], j=[0.5, 0.5])
        model.add_pbush(34, k=[1e4, 1e4, 1e4], b=[], ge=[])

        model.add_grid(1, [0.0, 1.0, 0.0])
        model.add_grid(2, [2.0, 3.0, 1.0])
        model.add_grid(3, [1.0, 4.0, 2.0])

        model.add_crod(1, 30, [1, 2])
        model.add_conrod(2, 100, [1, 2], A=0.5)
        model.add_ctube(3, 31, [1, 2])
        model.add_cbar(4, 32, [1, 2], x=[0.0, 1.0, 2.0], g0=None,
                       wa=[0.1, 0.2, 0.3], wb=[0.4, 0.5, 0.6])
        model.add_cbeam(5, 33, [1, 2], x=None, g0=3,
                        wa=[0.0, 0.5, 0.0], wb=[0.0, -0.5, 0.0])
        model.add_cbush(6, 34, [1, 2], x=[0.0, 1.0, 0.0], g0=None)
        model.setup(run_geom_check=True)

        mass1, _, _ = _total_mass_props(model)
        model, nid_offset, eid_offset = bdf_mirror(
            model, plane='xz', log=self.log, debug=False)

        self.assertEqual(model.crod.n, 2)
        self.assertEqual(model.conrod.n, 2)
        self.assertEqual(model.ctube.n, 2)
        self.assertEqual(model.cbar.n, 2)
        self.assertEqual(model.cbeam.n, 2)
        self.assertEqual(model.cbush.n, 2)

        # CBAR orientation x and offsets wa/wb must have Y flipped
        np.testing.assert_allclose(model.cbar.x[1], [0.0, -1.0, 2.0], atol=1e-12)
        np.testing.assert_allclose(model.cbar.wa[1], [0.1, -0.2, 0.3], atol=1e-12)
        np.testing.assert_allclose(model.cbar.wb[1], [0.4, -0.5, 0.6], atol=1e-12)

        # CBEAM g0 must be offset and wa/wb Y flipped
        self.assertEqual(model.cbeam.g0[1], 3 + nid_offset)
        np.testing.assert_allclose(model.cbeam.wa[1], [0.0, -0.5, 0.0], atol=1e-12)
        np.testing.assert_allclose(model.cbeam.wb[1], [0.0, 0.5, 0.0], atol=1e-12)

        # CBUSH orientation x must have Y flipped
        np.testing.assert_allclose(model.cbush.x[1], [0.0, -1.0, 0.0], atol=1e-12)

        mass2, cg2, _ = _total_mass_props(model)
        np.testing.assert_allclose(mass2, 2.0 * mass1, rtol=1e-12)
        np.testing.assert_allclose(cg2[1], 0.0, atol=1e-12)

    def test_mirror_cbush(self) -> None:
        """
        Dedicated test for CBUSH mirroring covering:
          - two-node CBUSH with orientation vector x
          - two-node CBUSH with orientation node g0 and s=0.25
          - grounded CBUSH (gb=0) with cid=0
          - CBUSH with local cid > 0 (asymmetrically mirrored CORD2R)
          - CBUSH with ocid=0 and si offset vector
          - CBUSH with local ocid > 0 and si offset vector
          - round-trip write_bdf + read_bdf
        """
        model = BDF(log=self.log, debug=False)
        model.add_pbush(34, k=[1e4, 2e4, 3e4], b=[], ge=[])
        # Local CORD2R rotated 90 deg about Z: i=(0,1,0), j=(-1,0,0), k=(0,0,1)
        model.add_cord2r(10, [1.0, 2.0, 0.0], [1.0, 2.0, 1.0], [1.0, 3.0, 0.0])

        model.add_grid(1, [0.0, 1.0, 0.0])
        model.add_grid(2, [2.0, 3.0, 1.0])
        model.add_grid(3, [1.0, 4.0, 2.0])

        # 1. Orientation vector x + ocid=0 with si
        model.add_cbush(1, 34, [1, 2], x=[0.0, 1.0, 2.0], g0=None,
                        cid=None, s=0.3, ocid=0, si=[0.1, 0.2, 0.3])
        # 2. Orientation node g0 + s=0.25
        model.add_cbush(2, 34, [1, 2], x=None, g0=3,
                        cid=None, s=0.25)
        # 3. Grounded CBUSH (gb=0) with cid=0
        model.add_cbush(3, 34, [1, 0], x=None, g0=None, cid=0)
        # 4. Local cid=10 and local ocid=10 with si=[1, 0, 0] (which is (0, +1, 0) in basic)
        model.add_cbush(4, 34, [1, 2], x=None, g0=None,
                        cid=10, s=0.5, ocid=10, si=[1.0, 0.0, 0.0])
        model.setup(run_geom_check=True)

        model, nid_offset, eid_offset = bdf_mirror(
            model, plane='xz', log=self.log, debug=False)

        self.assertEqual(model.cbush.n, 8)
        self.assertEqual(nid_offset, 3)
        self.assertEqual(eid_offset, 4)

        # Element 1 mirrored (index 4): x and si have Y flipped, s preserved
        np.testing.assert_array_equal(model.cbush.nodes[4], [1 + nid_offset, 2 + nid_offset])
        np.testing.assert_allclose(model.cbush.x[4], [0.0, -1.0, 2.0], atol=1e-12)
        self.assertAlmostEqual(model.cbush.s[4], 0.3)
        self.assertEqual(model.cbush.ocid[4], 0)
        np.testing.assert_allclose(model.cbush.ocid_offset[4], [0.1, -0.2, 0.3], atol=1e-12)

        # Element 2 mirrored (index 5): g0 offset, s preserved
        self.assertEqual(model.cbush.g0[5], 3 + nid_offset)
        self.assertAlmostEqual(model.cbush.s[5], 0.25)

        # Element 3 mirrored (index 6): grounded gb=0 stays 0, cid=0 stays 0
        np.testing.assert_array_equal(model.cbush.nodes[6], [1 + nid_offset, 0])
        self.assertEqual(model.cbush.coord_id[6], 0)

        # Element 4 mirrored (index 7): cid mirrored to 20, ocid converted to 0 with si reflected
        self.assertEqual(model.cbush.coord_id[7], 20)
        self.assertIn(20, model.coord.coord_id)
        self.assertEqual(model.cbush.ocid[7], 0)
        # Local [1, 0, 0] in coord 10 = [0, +1, 0] in basic -> reflected across xz = [0, -1, 0]
        np.testing.assert_allclose(model.cbush.ocid_offset[7], [0.0, -1.0, 0.0], atol=1e-12)

        # Round-trip write_bdf + read_bdf
        buf = StringIO()
        model.write_bdf(buf, size=16, close=False)
        buf.seek(0)
        model2 = read_bdf(buf, log=self.log, debug=False)
        self.assertEqual(model2.cbush.n, 8)
        np.testing.assert_array_equal(model2.cbush.nodes[6], [1 + nid_offset, 0])
        np.testing.assert_allclose(model2.cbush.x[4], [0.0, -1.0, 2.0], atol=1e-6)
        np.testing.assert_allclose(model2.cbush.ocid_offset[7], [0.0, -1.0, 0.0], atol=1e-6)

    def test_mirror_conm2_mass_cg_and_inertia_symmetry(self) -> None:
        """
        Tests CONM2 mirroring across xz, yz, and xy planes:
          - total mass doubles
          - mirrored CG lies exactly on the symmetry plane
          - mirrored inertia tensor matches mass_properties(..., sym_axis=plane) exactly!
        """
        for plane, iy, zero_idx in [
            ('xz', 1, (3, 5)),  # Ixy=0, Iyz=0
            ('yz', 0, (3, 4)),  # Ixy=0, Ixz=0
            ('xy', 2, (4, 5)),  # Ixz=0, Iyz=0
        ]:
            model = BDF(log=self.log, debug=False)
            model.add_grid(1, [2.0, 3.0, 4.0])
            model.add_grid(2, [5.0, 1.5, 2.5])
            # CONM2 with cid=0 (relative offset) and full 6-component inertia
            model.add_conm2(
                10, 1, mass=12.5, cid=0,
                X=[0.5, 1.2, -0.8],
                I=[10.0, 1.5, 20.0, -2.5, 3.5, 30.0],
            )
            # CONM2 with cid=-1 (absolute basic position)
            model.add_conm2(
                11, 2, mass=7.5, cid=-1,
                X=[6.0, 2.5, 3.0],
                I=[4.0, -0.7, 5.0, 1.1, -1.3, 6.0],
            )
            model.setup(run_geom_check=True)

            mass_sym, cg_sym, inertia_sym = _total_mass_props(model, sym_axis=plane)

            model, nid_offset, eid_offset = bdf_mirror(
                model, plane=plane, log=self.log, debug=False)

            self.assertEqual(model.conm2.n, 4)
            mass_full, cg_full, inertia_full = _total_mass_props(model)

            np.testing.assert_allclose(mass_full, mass_sym, rtol=1e-12)
            np.testing.assert_allclose(cg_full, cg_sym, atol=1e-12)
            np.testing.assert_allclose(cg_full[iy], 0.0, atol=1e-12)
            np.testing.assert_allclose(inertia_full, inertia_sym, atol=1e-11)
            for z_i in zero_idx:
                np.testing.assert_allclose(inertia_full[z_i], 0.0, atol=1e-11)

    def test_mirror_rigid_springs_dampers_loads_constraints(self) -> None:
        """Tests RBE2/RBE3/RBAR/RROD, CELAS/CDAMP, FORCE/MOMENT/PLOAD2/PLOAD4, SPC/SPC1/MPC."""
        model = _make_base_model(self.log)
        model.add_pelas(40, k=100.0)
        model.add_pdamp(41, b=10.0)

        model.add_grid(1, [0.0, 1.0, 0.0])
        model.add_grid(2, [2.0, 1.0, 0.0])
        model.add_grid(3, [2.0, 3.0, 0.0])
        model.add_grid(4, [0.0, 3.0, 0.0])
        model.add_grid(5, [1.0, 2.0, 1.0])

        model.add_cquad4(1, 10, [1, 2, 3, 4])
        model.add_rbe2(2, 5, '123456', [1, 2, 3, 4])
        model.add_rbe3(3, 5, '123', [1.0], ['123'], [[1, 2]])
        model.add_rbar(4, [1, 5], '123456', '', '', '123456')
        model.add_rrod(5, [2, 5], cma='1')
        model.add_celas1(6, 40, [1, 2], c1=1, c2=1)
        model.add_celas2(7, 200.0, [3, 4], c1=2, c2=2)
        model.add_cdamp1(8, 41, [1, 2], c1=1, c2=1)
        model.add_cdamp2(9, 20.0, [3, 4], c1=2, c2=2)

        # Loads
        model.add_force(100, 5, 10.0, [1.0, 2.0, 3.0])
        model.add_moment(100, 5, 5.0, [1.0, 2.0, 3.0])
        model.add_pload2(100, 50.0, [1])
        model.add_pload4(100, [1], [10.0, 10.0, 10.0, 10.0], nvector=[0.0, 1.0, 2.0])

        # Constraints
        model.add_spc(200, [1], ['123456'], [0.0])
        model.add_spc1(200, '123', [2, 3])
        model.add_mpc(300, [1, 4], [1, 1], [1.0, -1.0])

        model.setup(run_geom_check=True)

        model, nid_offset, eid_offset = bdf_mirror(
            model, plane='xz', log=self.log, debug=False)

        self.assertEqual(model.rbe2.n, 2)
        self.assertEqual(model.rbe3.n, 2)
        self.assertEqual(model.rbar.n, 2)
        self.assertEqual(model.rrod.n, 2)
        self.assertEqual(model.celas1.n, 2)
        self.assertEqual(model.celas2.n, 2)
        self.assertEqual(model.cdamp1.n, 2)
        self.assertEqual(model.cdamp2.n, 2)

        # FORCE: true vector -> [1, -2, 3]
        self.assertEqual(model.force.n, 2)
        self.assertEqual(model.force.node_id[1], 5 + nid_offset)
        np.testing.assert_allclose(model.force.xyz[1], [1.0, -2.0, 3.0], atol=1e-12)

        # MOMENT: pseudovector -> [-1, +2, -3]
        self.assertEqual(model.moment.n, 2)
        self.assertEqual(model.moment.node_id[1], 5 + nid_offset)
        np.testing.assert_allclose(model.moment.xyz[1], [-1.0, 2.0, -3.0], atol=1e-12)

        # PLOAD2 & PLOAD4
        self.assertEqual(model.pload2.n, 2)
        self.assertEqual(model.pload2.element_ids[1], 1 + eid_offset)
        self.assertEqual(model.pload4.n, 2)
        self.assertEqual(model.pload4.element_ids[1], 1 + eid_offset)
        np.testing.assert_allclose(model.pload4.nvector[1], [0.0, -1.0, 2.0], atol=1e-12)

        # SPC / SPC1 / MPC
        self.assertEqual(model.spc.n, 2)
        self.assertEqual(model.spc1.n, 2)
        self.assertEqual(model.mpc.n, 2)

    def test_mirror_aero_and_canted_coord(self) -> None:
        """Tests AEROS, CAERO1, SPLINE1, SET1, AELIST, AESURF and canted CORD2R mirroring."""
        model = _make_base_model(self.log)
        model.add_grid(1, [0.0, 1.0, 0.0])
        model.add_grid(2, [2.0, 1.0, 0.0])
        model.add_grid(3, [2.0, 5.0, 0.0])
        model.add_grid(4, [0.0, 5.0, 0.0])
        model.add_cquad4(1, 10, [1, 2, 3, 4])

        model.add_aeros(cref=2.0, bref=10.0, sref=8.0, acsid=0, rcsid=0, sym_xz=1, sym_xy=0)
        model.add_paero1(1)
        model.add_caero1(1000, 1, 1, [0.0, 1.0, 0.0], 2.0, [0.0, 5.0, 0.0], 2.0,
                         nspan=4, nchord=2)
        model.add_set1(50, [1, 2, 3, 4])
        model.add_spline1(10, 1000, 1000, 1007, 50)
        model.add_aelist(20, [1004, 1005, 1006, 1007])
        model.add_cord2r(10, [1.0, 3.0, 0.0], [1.0, 3.0, 1.0], [2.0, 3.0, 0.0])
        model.add_aesurf(1, 'AILERON', 10, 20)
        model.setup(run_geom_check=True)

        model, nid_offset, eid_offset = bdf_mirror(
            model, plane='xz', log=self.log, debug=False, is_aero=True)

        self.assertAlmostEqual(model.aeros.sref, 16.0)
        self.assertEqual(model.aeros.sym_xz, 0)
        self.assertEqual(model.caero1.n, 2)
        self.assertEqual(model.spline1.n, 2)
        self.assertEqual(model.set1.n, 2)
        self.assertEqual(model.aelist.n, 2)
        self.assertEqual(model.aesurf.n, 2)
        self.assertEqual(str(model.aesurf.label[1]), 'AILERONM')

        # Test canted coord asymmetric mirroring (xz and xy)
        i_vec = np.array([0.8447, -0.1112, -0.5236])
        j0 = np.array([0.5353, 0.1755, 0.8263])
        k_vec = np.cross(i_vec, j0)
        k_vec /= np.linalg.norm(k_vec)
        i_vec /= np.linalg.norm(i_vec)
        j_vec = np.cross(k_vec, i_vec)
        origin = np.array([1440.0, 310.12, 70.0])
        for plane, iplane in [('xz', 1), ('xy', 2), ('yz', 0)]:
            m_src = BDF(log=self.log, debug=False)
            m_src.add_cord2r(10, origin, origin + k_vec, origin + i_vec)
            m_src.setup(run_geom_check=False)
            m_dst = BDF(log=self.log, debug=False)
            _asymmetrically_mirror_coords(m_src, m_dst, {10}, 100, plane=plane)
            idx = int(np.searchsorted(m_dst.coord.coord_id, 110))
            reflect = np.ones(3)
            reflect[iplane] = -1.0
            np.testing.assert_allclose(m_dst.coord.origin[idx], origin * reflect, atol=1e-12)
            np.testing.assert_allclose(m_dst.coord.i[idx], i_vec * reflect, atol=1e-12)
            np.testing.assert_allclose(m_dst.coord.j[idx], j_vec * reflect, atol=1e-12)
            np.testing.assert_allclose(m_dst.coord.k[idx], -k_vec * reflect, atol=1e-12)

    def test_mirror_arbitrary_plane(self) -> None:
        """Tests bdf_mirror_plane about an oblique plane (y = x + 1)."""
        model = _make_base_model(self.log)
        model.add_grid(1, [2.0, 0.0, 0.0])
        model.add_grid(2, [3.0, 0.0, 0.0])
        model.add_grid(3, [3.0, 1.0, 0.0])
        model.add_grid(4, [2.0, 1.0, 0.0])
        model.add_cquad4(1, 10, [1, 2, 3, 4])
        model.setup(run_geom_check=True)

        # Plane y = x + 1 passes through (0, 1, 0), (1, 2, 0), (0, 1, 1)
        plane = np.array([
            [0.0, 1.0, 0.0],
            [1.0, 2.0, 0.0],
            [0.0, 1.0, 1.0],
        ])
        model, mirror_model, nid_offset, eid_offset = bdf_mirror_plane(
            model, plane, mirror_model=None, log=self.log, debug=False,
            use_nid_offset=True)

        self.assertEqual(mirror_model.grid.n, 4)
        self.assertEqual(mirror_model.cquad4.n, 1)
        # Reflection of (x, y, z) across y = x + 1 is (y - 1, x + 1, z)
        expected_xyz = np.array([
            [-1.0, 3.0, 0.0],
            [-1.0, 4.0, 0.0],
            [0.0, 4.0, 0.0],
            [0.0, 3.0, 0.0],
        ])
        np.testing.assert_allclose(mirror_model.grid.xyz_cid0(), expected_xyz, atol=1e-12)

    def test_write_bdf_symmetric_roundtrip(self) -> None:
        """Tests write_bdf_symmetric + read_bdf round-trip verification."""
        model = _make_base_model(self.log)
        model.add_grid(1, [0.0, 1.0, 0.0])
        model.add_grid(2, [2.0, 1.0, 0.0])
        model.add_grid(3, [2.0, 3.0, 0.0])
        model.add_grid(4, [0.0, 3.0, 0.0])
        model.add_grid(5, [0.0, 1.0, 2.0])
        model.add_grid(6, [2.0, 1.0, 2.0])
        model.add_grid(7, [2.0, 3.0, 2.0])
        model.add_grid(8, [0.0, 3.0, 2.0])

        model.add_cquad4(1, 10, [1, 2, 3, 4])
        model.add_chexa(2, 20, [1, 2, 3, 4, 5, 6, 7, 8])
        model.add_conm2(3, 5, mass=5.0, X=[0.2, 0.3, 0.4],
                        I=[1.0, 0.2, 2.0, 0.3, 0.4, 3.0])
        model.add_rbe2(4, 5, '123456', [1, 2])
        model.add_force(100, 5, 10.0, [0.0, 1.0, 2.0])
        model.add_spc1(200, '123456', [1, 4])
        model.setup(run_geom_check=True)

        mass1, _, _ = _total_mass_props(model)

        bdf_buf = StringIO()
        write_bdf_symmetric(
            model, out_filename=bdf_buf, size=16, is_double=False,
            close=False, plane='xz', log=self.log, debug=False)
        bdf_buf.seek(0)

        model2 = read_bdf(bdf_buf, log=self.log, debug=False)
        self.assertEqual(model2.grid.n, 16)
        self.assertEqual(model2.cquad4.n, 2)
        self.assertEqual(model2.chexa.n, 2)
        self.assertEqual(model2.conm2.n, 2)
        self.assertEqual(model2.rbe2.n, 2)
        self.assertEqual(model2.force.n, 2)
        self.assertEqual(model2.spc1.n, 2)

        # Positive solid volumes and exact doubled mass with CG on symmetry plane
        self.assertTrue(np.all(model2.chexa.volume() > 0.0))
        mass2, cg2, inertia2 = _total_mass_props(model2)
        np.testing.assert_allclose(mass2, 2.0 * mass1, rtol=1e-6)
        np.testing.assert_allclose(cg2[1], 0.0, atol=1e-6)
        np.testing.assert_allclose(inertia2[3], 0.0, atol=1e-6)  # Ixy
        np.testing.assert_allclose(inertia2[5], 0.0, atol=1e-6)  # Iyz


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
