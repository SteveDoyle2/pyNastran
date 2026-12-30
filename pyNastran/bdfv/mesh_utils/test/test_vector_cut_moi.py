"""Unit tests for vectorized BDF (``bdfv``) cutting-plane and MOI utilities."""
from __future__ import annotations
import os
import tempfile
import unittest
from pathlib import Path

import numpy as np
from cpylog import SimpleLogger

try:
    import matplotlib
    IS_MATPLOTLIB = True
except ImportError:  # pragma: no cover
    IS_MATPLOTLIB = False

from pyNastran.bdf.cards.coordinate_systems import CORD2R
from pyNastran.bdfv.bdf import BDF, read_bdf
from pyNastran.bdfv.mesh_utils.cut.cut_model_by_plane import (
    _setup_faces,
    cut_edge_model_by_coord,
    cut_face_model_by_coord,
    cut_face_model_by_plane,
    get_element_centroids,
    get_nid_cd_xyz_cid0,
    split_to_trias,
)
from pyNastran.bdfv.mesh_utils.cut.moi_plotter import (
    cut_and_plot_moi,
    load_moi_data,
    plot_compare_inertia,
    plot_inertia,
)

LOG_LEVEL = 'warning'


def _build_quad_plate_model() -> tuple[BDF, np.ndarray]:
    """Builds 3 quads spanning x=[0,1], y=[0,1] at z=0, 0.5, 1.0 + 1 far quad at x=[10,11]."""
    log = SimpleLogger(level=LOG_LEVEL)
    model = BDF(log=log, debug=False)
    pid = 10
    mid = 100

    # Quad 1 (z = 0.0)
    model.add_grid(1, [0., 0., 0.])
    model.add_grid(2, [1., 0., 0.])
    model.add_grid(3, [1., 1., 0.])
    model.add_grid(4, [0., 1., 0.])
    model.add_cquad4(1, pid, [1, 2, 3, 4])

    # Quad 2 (z = 1.0)
    model.add_grid(5, [0., 0., 1.])
    model.add_grid(6, [1., 0., 1.])
    model.add_grid(7, [1., 1., 1.])
    model.add_grid(8, [0., 1., 1.])
    model.add_cquad4(2, pid, [5, 6, 7, 8])

    # Quad 3 (z = 0.5)
    model.add_grid(9, [0., 0., 0.5])
    model.add_grid(10, [1., 0., 0.5])
    model.add_grid(11, [1., 1., 0.5])
    model.add_grid(12, [0., 1., 0.5])
    model.add_cquad4(3, pid, [9, 10, 11, 12])

    # Quad 4 (far away, y in [10, 11] — does not intersect y = 0.5)
    model.add_grid(13, [0., 10., 0.])
    model.add_grid(14, [1., 10., 0.])
    model.add_grid(15, [1., 11., 0.])
    model.add_grid(16, [0., 11., 0.])
    model.add_cquad4(4, pid, [13, 14, 15, 16])

    model.add_pshell(pid, mid1=mid, t=0.2)
    model.add_mat1(mid, 1.0e7, None, 0.3, rho=0.1)
    model.setup()

    # Linear nodal result f(x, y, z) = 10*x + 20*y + 30*z
    xyz = model.grid.xyz_cid0()
    nodal_result = 10. * xyz[:, 0] + 20. * xyz[:, 1] + 30. * xyz[:, 2]
    return model, nodal_result


def _build_box_beam_model(b: float=4.0, h: float=2.0, length: float=10.0,
                          t: float=0.1, E: float=1.0e7, nu: float=0.3,
                          nx: int=8, nz: int=4, ny: int=4) -> BDF:
    """
    Builds a thin-walled closed rectangular box beam extending along +y:
      x in [-b/2, +b/2], z in [-h/2, +h/2], y in [0, length].
    """
    log = SimpleLogger(level=LOG_LEVEL)
    model = BDF(log=log, debug=False)
    pid = 1
    mid = 1
    model.add_mat1(mid, E, None, nu, rho=0.1)
    model.add_pshell(pid, mid1=mid, t=t)

    xs = np.linspace(-b / 2., b / 2., nx + 1)
    zs = np.linspace(-h / 2., h / 2., nz + 1)
    ys = np.linspace(0., length, ny + 1)

    # Perimeter points (counter-clockwise in xz-plane, no duplicate corner)
    perim: list[tuple[float, float]] = []
    for xi in xs[:-1]:
        perim.append((xi, -h / 2.))
    for zi in zs[:-1]:
        perim.append((b / 2., zi))
    for xi in xs[::-1][:-1]:
        perim.append((xi, h / 2.))
    for zi in zs[::-1][:-1]:
        perim.append((-b / 2., zi))

    nperim = len(perim)
    nid_grid = np.zeros((ny + 1, nperim), dtype='int32')
    nid = 1
    for iy, yi in enumerate(ys):
        for ip, (xi, zi) in enumerate(perim):
            model.add_grid(nid, [xi, yi, zi])
            nid_grid[iy, ip] = nid
            nid += 1

    eid = 1
    for iy in range(ny):
        for ip in range(nperim):
            ip_next = (ip + 1) % nperim
            n1 = int(nid_grid[iy, ip])
            n2 = int(nid_grid[iy, ip_next])
            n3 = int(nid_grid[iy + 1, ip_next])
            n4 = int(nid_grid[iy + 1, ip])
            model.add_cquad4(eid, pid, [n1, n2, n3, n4])
            eid += 1

    model.setup()
    return model


class TestVectorCutMOI(unittest.TestCase):
    """Tests for ``pyNastran.bdfv.mesh_utils.cut``."""

    def test_get_nid_cd_xyz_cid0_and_centroids(self):
        """Verifies vectorized node coordinate and element centroid helpers."""
        model, _ = _build_quad_plate_model()
        nids, nid_cd, icd_transform, xyz_cid0 = get_nid_cd_xyz_cid0(model)
        self.assertEqual(len(nids), 16)
        self.assertEqual(nid_cd.shape, (16, 2))
        self.assertEqual(xyz_cid0.shape, (16, 3))
        self.assertIn(0, icd_transform)
        self.assertEqual(len(icd_transform[0]), 16)

        eids, centroids = get_element_centroids(model)
        self.assertTrue(np.array_equal(eids, [1, 2, 3, 4]))
        expected_centroids = np.array([
            [0.5, 0.5, 0.0],
            [0.5, 0.5, 1.0],
            [0.5, 0.5, 0.5],
            [0.5, 10.5, 0.0],
        ], dtype='float32')
        self.assertTrue(np.allclose(centroids, expected_centroids))

    def test_cut_face_by_coord_and_plane(self):
        """Tests ``cut_face_model_by_coord`` and ``cut_face_model_by_plane`` on a quad plate."""
        model, nodal_result = _build_quad_plate_model()
        # Cutting plane at y = 0.5 (local xz-plane of coord)
        coord = CORD2R(1, rid=0,
                       origin=[0., 0.5, 0.],
                       zaxis=[0., 0.5, 1.],
                       xzplane=[1., 0.5, 0.])
        model.add_cord2r(1, origin=[0., 0.5, 0.], zaxis=[0., 0.5, 1.], xzplane=[1., 0.5, 0.])
        model.coord.parse_cards()
        model.coord.setup()

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            csv_path = tmp / 'face_cut.csv'
            bdf1_path = tmp / 'plane_face1.bdf'
            bdf2_path = tmp / 'plane_face2.bdf'

            found, geom_list, res_list, rods = cut_face_model_by_coord(
                model, coord, nodal_result,
                plane_atol=1e-5, skip_cleanup=True,
                csv_filename=csv_path,
                plane_bdf_filename1=bdf1_path,
                plane_bdf_filename2=bdf2_path,
            )
            self.assertTrue(found)
            self.assertTrue(csv_path.exists())
            self.assertTrue(bdf1_path.exists())
            self.assertTrue(bdf2_path.exists())

            geom = geom_list[0]
            res = res_list[0]
            # 3 quads cut -> each quad split into 2 tris -> 3 unique cut edges per quad -> 9 rows
            self.assertEqual(geom.shape[1], 4)
            self.assertEqual(res.shape[1], 7)
            self.assertEqual(len(res), 9)

            # Every cut point must lie on y_local = 0 and y_global = 0.5
            self.assertTrue(np.allclose(res[:, 1], 0.0, atol=1e-6))
            self.assertTrue(np.allclose(res[:, 4], 0.5, atol=1e-6))

            # Interpolated nodal result must match f(x, y, z) = 10*x + 20*y + 30*z exactly
            xg, yg, zg = res[:, 3], res[:, 4], res[:, 5]
            expected_val = 10. * xg + 20. * yg + 30. * zg
            self.assertTrue(np.allclose(res[:, 6], expected_val, atol=1e-6))

            # Verify rods tuple
            rod_eid_nodes, rod_nids, rod_xyzs = rods
            self.assertEqual(rod_eid_nodes.shape, (6, 3))
            self.assertTrue(np.allclose(rod_xyzs[:, 1], 0.0, atol=1e-6))

            # Also test passing integer cid=1 directly
            found_cid, geom_cid, res_cid, _ = cut_face_model_by_coord(
                model, 1, nodal_result,
                plane_bdf_filename1='', plane_bdf_filename2='',
            )
            self.assertTrue(found_cid)
            self.assertTrue(np.allclose(res_cid[0], res))

            # Test cut_face_model_by_plane (Z-Axis Projection & Vector)
            found_p1, _, res_p1, _ = cut_face_model_by_plane(
                model,
                p1=[0., 0.5, 0.], p2=[1., 0.5, 0.], zaxis=[0., 0., 1.],
                nodal_result=nodal_result, method='Z-Axis Projection',
                plane_bdf_filename1='', plane_bdf_filename2='',
            )
            self.assertTrue(found_p1)
            self.assertTrue(np.allclose(res_p1[0], res))

            found_p2, _, res_p2, _ = cut_face_model_by_plane(
                model,
                p1=[0., 0.5, 0.], p2=[1., 0., 0.], zaxis=[0., 0., 1.],
                nodal_result=nodal_result, method='Vector',
                plane_bdf_filename1='', plane_bdf_filename2='',
            )
            self.assertTrue(found_p2)
            self.assertTrue(np.allclose(res_p2[0], res))

    def test_cut_edge_and_split_to_trias(self):
        """Tests ``cut_edge_model_by_coord`` and ``split_to_trias``."""
        model, nodal_result = _build_quad_plate_model()
        coord = CORD2R(1, rid=0,
                       origin=[0., 0.5, 0.],
                       zaxis=[0., 0.5, 1.],
                       xzplane=[1., 0.5, 0.])

        with tempfile.TemporaryDirectory() as tmpdir:
            csv_path = Path(tmpdir) / 'edge_cut.csv'
            local_pts, global_pts, res = cut_edge_model_by_coord(
                model, coord, tol=2.0, nodal_result=nodal_result,
                plane_atol=1e-5, csv_filename=csv_path,
            )
            self.assertTrue(csv_path.exists())
            # 3 quads, each has 2 edges crossing y=0.5 -> 6 intersections
            self.assertEqual(len(local_pts), 6)
            self.assertTrue(np.allclose(local_pts[:, 1], 0.0, atol=1e-6))
            self.assertTrue(np.allclose(global_pts[:, 1], 0.5, atol=1e-6))
            expected_val = 10. * global_pts[:, 0] + 20. * global_pts[:, 1] + 30. * global_pts[:, 2]
            self.assertEqual(res.shape, (6, 8))
            self.assertTrue(np.allclose(res[:, 7], expected_val, atol=1e-6))

            # Split CQUAD4 -> CTRIA3 and cut again (diagonal edges also cross y=0.5 -> 9 intersections)
            split_to_trias(model)
            self.assertEqual(model.cquad4.n, 0)
            self.assertEqual(model.ctria3.n, 8)
            local_pts2, global_pts2, res2 = cut_edge_model_by_coord(
                model, coord, tol=2.0, nodal_result=nodal_result,
                plane_atol=1e-5,
            )
            self.assertEqual(len(local_pts2), 9)
            self.assertTrue(np.allclose(global_pts2[:, 1], 0.5, atol=1e-6))

    def test_moi_closed_box_beam(self):
        """
        Verifies ``cut_and_plot_moi`` on a closed thin-walled rectangular box beam
        against analytical area, MOI, Bredt-Batho GJ, centroid/shear center,
        CSV round-trip, and equivalent CBEAM BDF output.
        """
        b, h, length, t = 4.0, 2.0, 10.0, 0.1
        E, nu = 1.0e7, 0.3
        G = E / (2. * (1. + nu))
        model = _build_box_beam_model(b=b, h=h, length=length, t=t, E=E, nu=nu,
                                      nx=16, nz=8, ny=4)
        log = model.log
        normal_plane = np.array([0., 1., 0.])
        stations = [1.25, 3.75, 6.25, 8.75]
        coords = [
            CORD2R(i + 1, rid=0,
                   origin=[0., y, 0.],
                   zaxis=[0., y, 1.],
                   xzplane=[1., y, 0.])
            for i, y in enumerate(stations)
        ]

        # Analytical thin-wall properties
        L_exact = 2. * (b + h)                     # 12.0
        A_exact = t * L_exact                      # 1.2
        # Ixx = int(x^2 dA) = 2*(t*h)*(b/2)^2 + 2*(t*b^3/12)
        Ixx_exact = 2. * t * h * (b / 2.) ** 2 + 2. * t * b ** 3 / 12.
        # Izz = int(z^2 dA) = 2*(t*b)*(h/2)^2 + 2*(t*h^3/12)
        Izz_exact = 2. * t * b * (h / 2.) ** 2 + 2. * t * h ** 3 / 12.
        # Bredt-Batho closed cell + wall self-torsion:
        # GJ = 4 * A_cell^2 / sum(s / (G*t)) + sum(G * s * t^3 / 3)
        A_cell = b * h
        GJ_exact = 4. * A_cell ** 2 * G * t / L_exact + G * L_exact * t ** 3 / 3.

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            out_dict, bdf1_list, bdf2_list, _ = cut_and_plot_moi(
                model, normal_plane, log,
                stations, coords, x_vector=[0., 0., 1.],
                dirname=tmp,
                plot=False, show=False,
                stop_on_failure=True,
                cut_data_span_filename='cut_data.csv',
                beam_model_bdf_filename='equiv_beam.bdf',
                thetas_csv_filename='thetas.csv',
            )
            self.assertEqual(len(bdf1_list), len(stations))
            self.assertEqual(len(bdf2_list), len(stations))

            self.assertTrue(np.allclose(out_dict['stations'], stations))
            self.assertTrue(np.allclose(out_dict['L'], L_exact, rtol=1e-6))
            self.assertTrue(np.allclose(out_dict['A'], A_exact, rtol=1e-6))
            # Discretized wall centroids converge within ~1% of exact continuous integral
            self.assertTrue(np.allclose(out_dict['I'][:, 0], Ixx_exact, rtol=1.5e-2))
            self.assertTrue(np.allclose(out_dict['I'][:, 2], Izz_exact, rtol=1.5e-2))
            self.assertTrue(np.allclose(out_dict['I'][:, 5], 0.0, atol=1e-6))
            self.assertTrue(np.allclose(out_dict['ExI'][:, 0], E * out_dict['I'][:, 0], rtol=1e-6))
            self.assertTrue(np.allclose(out_dict['GJ'], GJ_exact, rtol=1e-4))

            # Doubly symmetric: centroid, neutral axis, shear center all at (0, y, 0)
            expected_xyz = np.column_stack([np.zeros(len(stations)), stations, np.zeros(len(stations))])
            self.assertTrue(np.allclose(out_dict['avg_centroid'], expected_xyz, atol=1e-6))
            self.assertTrue(np.allclose(out_dict['neutral_axis'], expected_xyz, atol=1e-6))
            self.assertTrue(np.allclose(out_dict['shear_center'], expected_xyz, atol=1e-4))

            # CSV round-trip
            y_csv, A_csv, I_csv, J_csv, ExI_csv, EyI_csv, GJ_csv, cg_csv = load_moi_data(tmp / 'cut_data.csv')
            self.assertTrue(np.allclose(y_csv, stations))
            self.assertTrue(np.allclose(A_csv, out_dict['A']))
            self.assertTrue(np.allclose(I_csv, out_dict['I']))
            self.assertTrue(np.allclose(J_csv, out_dict['J']))
            self.assertTrue(np.allclose(ExI_csv, out_dict['ExI']))
            self.assertTrue(np.allclose(EyI_csv, out_dict['EyI']))
            self.assertTrue(np.allclose(GJ_csv, out_dict['GJ']))
            self.assertTrue(np.allclose(cg_csv, out_dict['avg_centroid']))

            # Equivalent CBEAM BDF readable by bdfv.read_bdf
            beam_model = read_bdf(tmp / 'equiv_beam.bdf', log=log, debug=False)
            self.assertEqual(beam_model.grid.n, len(stations))
            self.assertEqual(beam_model.cbeam.n, len(stations) - 1)
            self.assertEqual(beam_model.pbeam.n, len(stations) - 1)
            self.assertEqual(beam_model.mat1.n, 1)

    def test_moi_mat8_pshell_pcomp_pcompg(self):
        """Tests orthotropic ``MAT8`` across ``PSHELL``, ``PCOMP``, and ``PCOMPG``."""
        log = SimpleLogger(level=LOG_LEVEL)
        t = 0.1
        e11, e22, nu12, g12 = 100., 300., 0.3, 400.
        cut_length = 3.0
        j_open = cut_length * t ** 3 / 3.
        normal_plane = np.array([0., 1., 0.])
        coord = CORD2R(1, rid=0, origin=[0., 0., 0.], zaxis=[0., 0., 1.], xzplane=[1., 0., 0.])

        for ptype in ('PSHELL', 'PCOMP', 'PCOMPG'):
            model = BDF(log=log, debug=False)
            # Quad spanning x=[0, 3], y=[-0.5, 2.5], z=0; material x-axis along G1->G2 (+x)
            # Cut plane normal is +y, so Ex (normal to cut) is e22 and Ey (parallel) is e11
            model.add_grid(101, [0., -0.5, 0.])
            model.add_grid(102, [3., -0.5, 0.])
            model.add_grid(103, [3., 2.5, 0.])
            model.add_grid(104, [0., 2.5, 0.])
            model.add_cquad4(10, 11, [101, 102, 103, 104])
            model.add_mat8(12, e11, e22, nu12, g12=g12, g1z=1e8, g2z=1e8)
            if ptype == 'PSHELL':
                model.add_pshell(11, mid1=12, t=t)
            elif ptype == 'PCOMP':
                model.add_pcomp(11, [12], [t])
            else:
                model.add_pcompg(11, [8], [12], [t])
            model.setup()

            with tempfile.TemporaryDirectory() as tmpdir:
                out_dict, _, _, _ = cut_and_plot_moi(
                    model, normal_plane, log,
                    [0.0], [coord], x_vector=[0., 0., 1.],
                    dirname=tmpdir,
                    plot=False, show=False, stop_on_failure=True,
                    cut_data_span_filename='',
                    beam_model_bdf_filename='',
                    thetas_csv_filename='',
                )
                self.assertTrue(np.allclose(out_dict['L'], [cut_length]), ptype)
                self.assertTrue(np.allclose(out_dict['A'], [t * cut_length]), ptype)
                self.assertTrue(np.allclose(out_dict['I'][0, 0], 0.09375), ptype)
                self.assertTrue(np.allclose(out_dict['ExI'][0, 0], e22 * 0.09375), ptype)
                self.assertTrue(np.allclose(out_dict['EyI'][0, 0], e11 * 0.09375), ptype)
                self.assertTrue(np.allclose(out_dict['GJ'], [g12 * j_open]), ptype)

    def test_moi_torsion_modes(self):
        """Verifies ``torsion_mode`` options: ``'auto'``, ``'closed'``, ``'open'``, ``'polar'``."""
        b, h, length, t = 4.0, 2.0, 10.0, 0.1
        E, nu = 1.0e7, 0.3
        G = E / (2. * (1. + nu))
        model = _build_box_beam_model(b=b, h=h, length=length, t=t, E=E, nu=nu, nx=4, nz=2, ny=2)
        coord = CORD2R(1, rid=0, origin=[0., 2.5, 0.], zaxis=[0., 2.5, 1.], xzplane=[1., 2.5, 0.])
        normal_plane = np.array([0., 1., 0.])

        L_exact = 2. * (b + h)
        GJ_open = G * L_exact * t ** 3 / 3.
        GJ_closed = 4. * (b * h) ** 2 * G * t / L_exact + GJ_open

        gjs = {}
        with tempfile.TemporaryDirectory() as tmpdir:
            for mode in ('auto', 'closed', 'open', 'polar'):
                out_dict, _, _, _ = cut_and_plot_moi(
                    model, normal_plane, model.log,
                    [2.5], [coord], x_vector=[0., 0., 1.],
                    torsion_mode=mode,
                    dirname=tmpdir,
                    plot=False, show=False, stop_on_failure=True,
                    cut_data_span_filename='',
                    beam_model_bdf_filename='',
                    thetas_csv_filename='',
                )
                gjs[mode] = float(out_dict['GJ'][0])
                if mode == 'polar':
                    self.assertTrue(np.allclose(gjs['polar'], G * float(out_dict['J'][0]), rtol=1e-6))

        self.assertTrue(np.allclose(gjs['auto'], GJ_closed, rtol=1e-4))
        self.assertTrue(np.allclose(gjs['closed'], GJ_closed, rtol=1e-4))
        self.assertTrue(np.allclose(gjs['open'], GJ_open, rtol=1e-4))
        self.assertGreater(gjs['polar'], gjs['closed'])
        self.assertGreater(gjs['closed'], gjs['open'])

    def test_moi_with_bar_and_beam_stringers(self):
        """Tests ``include_lines=True`` with corner CBAR/PBAR stringers on a box beam."""
        b, h, length, t = 4.0, 2.0, 10.0, 0.1
        E, nu = 1.0e7, 0.3
        G = E / (2. * (1. + nu))
        model = _build_box_beam_model(b=b, h=h, length=length, t=t, E=E, nu=nu, nx=4, nz=2, ny=2)

        # Add 4 corner CBAR stringers along y=[0, 10]
        A_bar, i1_bar, i2_bar, j_bar = 0.5, 0.2, 0.3, 0.4
        model.add_pbar(10, 1, area=A_bar, i1=i1_bar, i2=i2_bar, i12=0.0, j=j_bar)
        nid0 = int(model.grid.node_id.max()) + 1
        eid0 = int(model.cquad4.element_id.max()) + 1
        corners = [(-b / 2., -h / 2.), (b / 2., -h / 2.), (b / 2., h / 2.), (-b / 2., h / 2.)]
        for k, (xc, zc) in enumerate(corners):
            na = nid0 + 2 * k
            nb = nid0 + 2 * k + 1
            model.add_grid(na, [xc, 0.0, zc])
            model.add_grid(nb, [xc, length, zc])
            # Orientation vector +x -> y_e along +x (I1 -> Ixx), z_e along -z (I2 -> Izz)
            model.add_cbar(eid0 + k, 10, [na, nb], [1., 0., 0.], None)
        model.setup()

        coord = CORD2R(1, rid=0, origin=[0., 2.5, 0.], zaxis=[0., 2.5, 1.], xzplane=[1., 2.5, 0.])
        normal_plane = np.array([0., 1., 0.])

        with tempfile.TemporaryDirectory() as tmpdir:
            out_shell, _, _, _ = cut_and_plot_moi(
                model, normal_plane, model.log,
                [2.5], [coord], x_vector=[0., 0., 1.],
                include_lines=False, dirname=tmpdir,
                plot=False, show=False, stop_on_failure=True,
                cut_data_span_filename='', beam_model_bdf_filename='', thetas_csv_filename='',
            )
            out_both, _, _, _ = cut_and_plot_moi(
                model, normal_plane, model.log,
                [2.5], [coord], x_vector=[0., 0., 1.],
                include_lines=True, dirname=tmpdir,
                plot=False, show=False, stop_on_failure=True,
                cut_data_span_filename='', beam_model_bdf_filename='', thetas_csv_filename='',
            )

        # Delta A = 4 * A_bar
        self.assertTrue(np.allclose(out_both['A'] - out_shell['A'], 4. * A_bar, rtol=1e-6))
        # Delta Ixx = 4 * (A_bar * (b/2)^2 + i1_bar)
        dIxx = 4. * (A_bar * (b / 2.) ** 2 + i1_bar)
        dIzz = 4. * (A_bar * (h / 2.) ** 2 + i2_bar)
        self.assertTrue(np.allclose(out_both['I'][0, 0] - out_shell['I'][0, 0], dIxx, rtol=1e-6))
        self.assertTrue(np.allclose(out_both['I'][0, 2] - out_shell['I'][0, 2], dIzz, rtol=1e-6))
        # Delta GJ = 4 * G * j_bar
        self.assertTrue(np.allclose(out_both['GJ'] - out_shell['GJ'], 4. * G * j_bar, rtol=1e-6))

    @unittest.skipUnless(IS_MATPLOTLIB, 'matplotlib is not installed')
    def test_moi_plotting(self):
        """Tests ``cut_and_plot_moi(..., plot=True, show=False)`` and ``plot_compare_inertia``."""
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt

        model = _build_box_beam_model(nx=4, nz=2, ny=2)
        stations = [2.5, 7.5]
        coords = [
            CORD2R(i + 1, rid=0, origin=[0., y, 0.], zaxis=[0., y, 1.], xzplane=[1., y, 0.])
            for i, y in enumerate(stations)
        ]
        normal_plane = np.array([0., 1., 0.])

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            out_dict, _, _, ifig = cut_and_plot_moi(
                model, normal_plane, model.log,
                stations, coords, x_vector=[0., 0., 1.],
                dirname=tmp,
                plot=True, show=False, stop_on_failure=True,
                cut_data_span_filename='span.csv',
                beam_model_bdf_filename='',
                thetas_csv_filename='thetas.csv',
            )
            self.assertGreater(ifig, 1)
            for png in (
                'normalized_inertia_vs_span.png',
                'amoi_vs_span.png',
                'e_amoi_vs_span.png',
                'centroid_vs_span.png',
            ):
                p = tmp / png
                self.assertTrue(p.exists(), f'missing {p}')
                self.assertGreater(p.stat().st_size, 0)

            # Test plot_compare_inertia
            ifig2 = plot_compare_inertia(
                model.log,
                [(tmp / 'span.csv', 'box ', '-')],
                dirname=tmp, save=True, show=False,
            )
            self.assertGreater(ifig2, 1)
            self.assertTrue((tmp / 'Areay_vs_span.png').exists())
            plt.close('all')


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
