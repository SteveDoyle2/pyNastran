"""
Tests for the ANSYS Mechanical-style Path Probe tool:
 - 3D geodesic along curved cylindrical shell mesh edges
 - 2D plane-intersection along a projection direction (front vs back wall disambiguation)
 - 3D surface-projected line along a projection direction
 - Node ID and XYZ start/end inputs
 - Nodal, centroidal, and geometry-only (icase=None) sampling
 - 3D VTK actor creation & cleanup
 - CSV and PNG export with zero Matplotlib figure leaks
 - Interactive PathProbeWindow and PathProbeObject (including hover-to-3D-marker sync)
"""
from __future__ import annotations
import csv
import json
import math
import os
import tempfile
import unittest

import numpy as np
try:
    import matplotlib.pyplot as plt
    IS_MATPLOTLIB = True
except ModuleNotFoundError:
    IS_MATPLOTLIB = False

from pyNastran.bdf.bdf import BDF
from pyNastran.gui.gui_objects.gui_result import GuiResult
from pyNastran.gui.headless import create_headless_gui, load_model
from pyNastran.gui.utils.path_probe import (
    PATH_MODES,
    draw_path_probe,
    plot_path_probe,
    probe_path,
    remove_path_probe_actors,
)
if IS_MATPLOTLIB:
    from pyNastran.gui.menus.path_probe import PathProbeObject, PathProbeWindow


def _build_cylinder_bdf(
    bdf_filename: str,
    radius: float = 10.0,
    length: float = 20.0,
    ntheta: int = 72,
    nz: int = 10,
) -> dict[tuple[int, int], int]:
    """
    Builds a full 360-degree cylindrical shell BDF (front AND back walls).

    Returns a mapping {(itheta, iz): nid} where:
     - theta = 2*pi * itheta / ntheta  (itheta in 0..ntheta-1)
     - z = length * iz / nz            (iz in 0..nz)
    """
    model = BDF(debug=False)
    model.add_mat1(mid=1, E=1.0e7, G=None, nu=0.3)
    model.add_pshell(pid=1, mid1=1, t=0.1)

    nid_map: dict[tuple[int, int], int] = {}
    nid = 1
    for iz in range(nz + 1):
        z = length * iz / nz
        for it in range(ntheta):
            theta = 2.0 * math.pi * it / ntheta
            x = radius * math.cos(theta)
            y = radius * math.sin(theta)
            model.add_grid(nid, [x, y, z])
            nid_map[(it, iz)] = nid
            nid += 1

    eid = 1
    for iz in range(nz):
        for it in range(ntheta):
            it_next = (it + 1) % ntheta
            n1 = nid_map[(it, iz)]
            n2 = nid_map[(it_next, iz)]
            n3 = nid_map[(it_next, iz + 1)]
            n4 = nid_map[(it, iz + 1)]
            model.add_cquad4(eid, 1, [n1, n2, n3, n4])
            eid += 1

    model.write_bdf(bdf_filename, size=16)
    return nid_map


class TestPathProbeCylinder(unittest.TestCase):
    """Tests Path Probe modes, sampling, VTK drawing, exports, and Qt GUI on a 360-deg cylinder."""

    RADIUS = 10.0
    LENGTH = 20.0
    NTHETA = 72   # 5 deg per element
    NZ = 10

    @classmethod
    def setUpClass(cls) -> None:
        cls._tmpdir = tempfile.TemporaryDirectory()
        cls.bdf_path = os.path.join(cls._tmpdir.name, 'cylinder.bdf')
        cls.nid_map = _build_cylinder_bdf(
            cls.bdf_path,
            radius=cls.RADIUS,
            length=cls.LENGTH,
            ntheta=cls.NTHETA,
            nz=cls.NZ,
        )

        cls.gui = create_headless_gui(200, 150, default_settings=True)
        load_model(cls.gui, cls.bdf_path)

        # Build known nodal fringe: f(theta, z) = cos(theta) + 0.1 * z
        pts = np.asarray(
            [cls.gui.grid.GetPoint(i) for i in range(cls.gui.grid.GetNumberOfPoints())],
            dtype='float64',
        )
        thetas = np.arctan2(pts[:, 1], pts[:, 0])
        nodal_vals = np.cos(thetas) + 0.1 * pts[:, 2]

        # Build known centroidal fringe: g(theta_c, z_c) = sin(theta_c) + 0.05 * z_c
        ncells = cls.gui.grid.GetNumberOfCells()
        cent_vals = np.zeros(ncells, dtype='float64')
        for ic in range(ncells):
            cell = cls.gui.grid.GetCell(ic)
            cpts = np.array([cls.gui.grid.GetPoint(cell.GetPointId(j)) for j in range(cell.GetNumberOfPoints())])
            c = cpts.mean(axis=0)
            tc = math.atan2(c[1], c[0])
            cent_vals[ic] = math.sin(tc) + 0.05 * c[2]

        next_icase = max(cls.gui.result_cases.keys(), default=-1) + 1
        nodal_res = GuiResult(
            subcase_id=1, header='NodalTest', title='NodalCosZ',
            location='node', scalar=nodal_vals,
        )
        cls.icase_nodal = next_icase
        cls.gui.result_cases[cls.icase_nodal] = (nodal_res, (0, 'NodalCosZ'))

        cent_res = GuiResult(
            subcase_id=1, header='CentTest', title='CentSinZ',
            location='centroid', scalar=cent_vals,
        )
        cls.icase_centroid = next_icase + 1
        cls.gui.result_cases[cls.icase_centroid] = (cent_res, (0, 'CentSinZ'))

        cls.gui.icase_fringe = cls.icase_nodal

    @classmethod
    def tearDownClass(cls) -> None:
        cls._tmpdir.cleanup()

    def _expected_nodal(self, xyz: np.ndarray) -> np.ndarray:
        theta = np.arctan2(xyz[:, 1], xyz[:, 0])
        return np.cos(theta) + 0.1 * xyz[:, 2]

    def _expected_centroid(self, xyz: np.ndarray) -> np.ndarray:
        theta = np.arctan2(xyz[:, 1], xyz[:, 0])
        return np.sin(theta) + 0.05 * xyz[:, 2]

    def test_3d_geodesic_90deg_arc_and_fringe(self) -> None:
        """3D geodesic between two nodes 90 deg apart follows the curved arc, not the chord."""
        iz_mid = self.NZ // 2  # z = 10.0
        n_start = self.nid_map[(0, iz_mid)]                   # theta = 0 deg
        n_end = self.nid_map[(self.NTHETA // 4, iz_mid)]      # theta = 90 deg

        res = probe_path(
            self.gui, start=n_start, end=n_end,
            icase=self.icase_nodal, mode='3d_geodesic', npoints=40,
        )

        # Curved arc length R*pi/2 ~= 15.708 (straight chord would be 14.142)
        expected_arc = self.RADIUS * math.pi / 2.0
        self.assertAlmostEqual(res['total_length'], expected_arc, delta=0.05)
        self.assertGreater(res['total_length'], 15.5)

        xyz = np.asarray(res['xyz'])
        radii = np.hypot(xyz[:, 0], xyz[:, 1])
        np.testing.assert_allclose(radii, self.RADIUS, atol=0.05)

        # Sampled values match cos(theta) + 0.1 * z
        vals = np.asarray(res['values'], dtype='float64')
        expected_vals = self._expected_nodal(xyz)
        np.testing.assert_allclose(vals, expected_vals, atol=0.02)

        # JSON serializable
        encoded = json.dumps(res)
        self.assertIn('"mode": "3d_geodesic"', encoded)
        self.assertEqual(res['location'], 'node')
        self.assertEqual(res['npoints'], 40)

    def test_2d_plane_cut_front_arc_not_back_wall(self) -> None:
        """2D plane cut between -45 deg and +45 deg picks ONLY the front 90-deg arc."""
        iz_mid = self.NZ // 2
        it_m45 = (self.NTHETA - self.NTHETA // 8) % self.NTHETA  # -45 deg
        it_p45 = self.NTHETA // 8                                 # +45 deg
        n_start = self.nid_map[(it_m45, iz_mid)]
        n_end = self.nid_map[(it_p45, iz_mid)]

        # Camera looking from +X toward origin -> projection_dir = [-1, 0, 0]
        res = probe_path(
            self.gui, start=n_start, end=n_end,
            icase=self.icase_nodal, mode='2d',
            projection_dir=[-1.0, 0.0, 0.0], npoints=50,
        )

        expected_arc = self.RADIUS * math.pi / 2.0
        self.assertAlmostEqual(res['total_length'], expected_arc, delta=0.1)

        xyz = np.asarray(res['xyz'])
        # All points must stay on the front wall (x > 0), NOT wrap around back wall (x < 0)
        self.assertTrue(np.all(xyz[:, 0] > 0.0), f'Min x={xyz[:, 0].min()} went to back wall!')
        radii = np.hypot(xyz[:, 0], xyz[:, 1])
        np.testing.assert_allclose(radii, self.RADIUS, atol=0.05)

        vals = np.asarray(res['values'], dtype='float64')
        np.testing.assert_allclose(vals, self._expected_nodal(xyz), atol=0.02)

    def test_2d_plane_cut_180deg_tie_breaks_by_projection_dir(self) -> None:
        """Exact 180-deg tie on cylinder disambiguates front vs back wall via projection_dir."""
        iz_mid = self.NZ // 2
        n_south = self.nid_map[(3 * self.NTHETA // 4, iz_mid)]  # -90 deg (0, -10, 10)
        n_north = self.nid_map[(self.NTHETA // 4, iz_mid)]      # +90 deg (0, +10, 10)

        res_front = probe_path(
            self.gui, start=n_south, end=n_north,
            icase=self.icase_nodal, mode='2d',
            projection_dir=[-1.0, 0.0, 0.0], npoints=30,
        )
        xyz_front = np.asarray(res_front['xyz'])
        self.assertGreater(float(xyz_front[:, 0].mean()), 5.0)

        res_back = probe_path(
            self.gui, start=n_south, end=n_north,
            icase=self.icase_nodal, mode='2d',
            projection_dir=[1.0, 0.0, 0.0], npoints=30,
        )
        xyz_back = np.asarray(res_back['xyz'])
        self.assertLess(float(xyz_back[:, 0].mean()), -5.0)

    def test_3d_project_front_wall_with_xyz_and_centroid_fringe(self) -> None:
        """3D surface projection stays on the front wall and supports XYZ + centroidal fringe."""
        z_mid = self.LENGTH / 2.0
        p_start = [self.RADIUS * math.cos(-math.pi / 4), self.RADIUS * math.sin(-math.pi / 4), z_mid]
        p_end = [self.RADIUS * math.cos(math.pi / 4), self.RADIUS * math.sin(math.pi / 4), z_mid]

        res = probe_path(
            self.gui,
            start={'xyz': p_start},
            end=p_end,
            icase=self.icase_centroid,
            mode='3d_project',
            projection_dir=[-1.0, 0.0, 0.0],
            npoints=40,
        )

        self.assertEqual(res['location'], 'centroid')
        expected_arc = self.RADIUS * math.pi / 2.0
        self.assertAlmostEqual(res['total_length'], expected_arc, delta=0.15)

        xyz = np.asarray(res['xyz'])
        self.assertTrue(np.all(xyz[:, 0] > 0.0))
        radii = np.hypot(xyz[:, 0], xyz[:, 1])
        np.testing.assert_allclose(radii, self.RADIUS, atol=0.05)

        vals = np.asarray(res['values'], dtype='float64')
        # Centroidal piecewise-constant values match smooth sin(theta) + 0.05*z within 1 element width
        np.testing.assert_allclose(vals, self._expected_centroid(xyz), atol=0.12)

        # Also test 3d_project with projection_dir=None (closest-point fallback)
        res_closest = probe_path(
            self.gui, start=p_start, end=p_end,
            icase=self.icase_nodal, mode='3d_project',
            projection_dir=None, npoints=25,
        )
        xyz_c = np.asarray(res_closest['xyz'])
        self.assertTrue(np.all(xyz_c[:, 0] > 0.0))
        np.testing.assert_allclose(np.hypot(xyz_c[:, 0], xyz_c[:, 1]), self.RADIUS, atol=0.05)

    def test_geometry_only_when_no_fringe(self) -> None:
        """probe_path works cleanly in geometry-only mode when no fringe is active."""
        prev = self.gui.icase_fringe
        try:
            self.gui.icase_fringe = None
            iz_mid = self.NZ // 2
            res = probe_path(
                self.gui,
                start={'node_id': self.nid_map[(0, iz_mid)]},
                end={'node_id': self.nid_map[(self.NTHETA // 4, iz_mid)]},
                icase=None,
                mode='3d_geodesic',
                npoints=20,
            )
            self.assertIsNone(res['icase'])
            self.assertTrue(all(v is None for v in res['values']))
            self.assertIsNone(res['min'])
            self.assertIsNone(res['max'])
            self.assertGreater(res['total_length'], 15.0)
            json.dumps(res)
        finally:
            self.gui.icase_fringe = prev

    @unittest.skipUnless(IS_MATPLOTLIB, 'requires matplotlib')
    def test_draw_actors_and_csv_png_export_no_leaks(self) -> None:
        """draw_path_probe adds/removes VTK actors cleanly; CSV & PNG exports succeed with zero plt leaks."""
        plt.close('all')
        self.assertEqual(plt.get_fignums(), [])

        iz_mid = self.NZ // 2
        n_start = self.nid_map[(0, iz_mid)]
        n_end = self.nid_map[(self.NTHETA // 4, iz_mid)]

        csv_path = os.path.join(self._tmpdir.name, 'probe.csv')
        png_path = os.path.join(self._tmpdir.name, 'probe.png')

        res = probe_path(
            self.gui, start=n_start, end=n_end,
            icase=self.icase_nodal, mode='3d_geodesic', npoints=30,
            csv_filename=csv_path, plot_filename=png_path,
        )

        # Verify CSV
        self.assertTrue(os.path.isfile(csv_path))
        with open(csv_path, 'r', encoding='utf-8') as f:
            rows = list(csv.reader(f))
        self.assertEqual(rows[0], ['distance', 'x', 'y', 'z', 'value'])
        self.assertEqual(len(rows), 31)

        # Verify PNG & no leaked pyplot figures
        self.assertTrue(os.path.isfile(png_path))
        self.assertGreater(os.path.getsize(png_path), 1000)
        self.assertEqual(plt.get_fignums(), [])

        # Verify VTK actors added and removed cleanly
        n_before = self.gui.rend.GetActors().GetNumberOfItems()
        actors = draw_path_probe(self.gui, res, show_endpoints=True, show_ticks=True)
        self.assertEqual(len(actors), 4)  # polyline + start + end + ticks
        n_after_add = self.gui.rend.GetActors().GetNumberOfItems()
        self.assertEqual(n_after_add, n_before + 4)

        remove_path_probe_actors(self.gui, actors, render=True)
        n_after_remove = self.gui.rend.GetActors().GetNumberOfItems()
        self.assertEqual(n_after_remove, n_before)

    @unittest.skipUnless(IS_MATPLOTLIB, 'requires matplotlib')
    def test_interactive_window_and_controller(self) -> None:
        """PathProbeObject + PathProbeWindow probe, sync hover 3D marker, export, and clear cleanly."""
        n_before = self.gui.rend.GetActors().GetNumberOfItems()
        obj = PathProbeObject(self.gui)
        win = obj.open_menu(exec_dialog=False)
        self.assertIsInstance(win, PathProbeWindow)

        iz_mid = self.NZ // 2
        n_start = self.nid_map[(0, iz_mid)]
        n_end = self.nid_map[(self.NTHETA // 4, iz_mid)]

        win.start_type_combo.setCurrentText('Node ID')
        win.end_type_combo.setCurrentText('Node ID')
        win.start_edit.setText(str(n_start))
        win.end_edit.setText(str(n_end))
        win.mode_combo.setCurrentIndex(0)  # 3D Geodesic
        win.npoints_spin.setValue(25)

        res = win.on_probe()
        self.assertIsNotNone(res)
        self.assertEqual(len(obj.path_actors), 4)
        self.assertEqual(self.gui.rend.GetActors().GetNumberOfItems(), n_before + 4)
        self.assertTrue(win.export_csv_button.isEnabled())
        self.assertTrue(win.save_png_button.isEnabled())

        # Hover-to-3D-marker sync
        hover_pt = win.sync_hover_distance(res['total_length'] * 0.5)
        self.assertIsNotNone(hover_pt)
        self.assertIsNotNone(obj.hover_actor)
        self.assertEqual(self.gui.rend.GetActors().GetNumberOfItems(), n_before + 5)

        # Export via dialog methods
        csv_gui = os.path.join(self._tmpdir.name, 'gui_probe.csv')
        png_gui = os.path.join(self._tmpdir.name, 'gui_probe.png')
        win.export_csv(csv_gui)
        win.save_png(png_gui)
        self.assertTrue(os.path.isfile(csv_gui))
        self.assertTrue(os.path.isfile(png_gui))

        # Clear removes both path and hover actors cleanly
        win.on_clear()
        self.assertEqual(len(obj.path_actors), 0)
        self.assertIsNone(obj.hover_actor)
        self.assertEqual(self.gui.rend.GetActors().GetNumberOfItems(), n_before)

        win.on_close()


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
