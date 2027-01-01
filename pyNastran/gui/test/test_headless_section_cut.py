"""Tests for pyNastran.gui.headless_section_cut (GPFORCE SMT, cutting planes, 3D overlays)."""
from __future__ import annotations
import json
import os
import tempfile
import unittest

try:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    IS_MATPLOTLIB = True
except ModuleNotFoundError:
    IS_MATPLOTLIB = False
import numpy as np

import pyNastran
from pyNastran.gui.headless import create_headless_gui, load_model
from pyNastran.gui.headless_cases import get_case_info
from pyNastran.gui.headless_section_cut import (
    draw_section_cut,
    section_cut_loads,
    section_cut_result,
    validate_section_cut_options,
)

PKG_PATH = pyNastran.__path__[0]
MODEL_PATH = os.path.join(PKG_PATH, '..', 'models')
BDF_PATH = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.bdf')
OP2_PATH = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.op2')


class TestHeadlessSectionCut(unittest.TestCase):
    """Tests headless GPFORCE loads, fringe cutting planes, and 3D VTK overlays."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.gui = create_headless_gui(320, 240, default_settings=True)
        load_model(cls.gui, BDF_PATH, OP2_PATH)

    @classmethod
    def tearDownClass(cls) -> None:
        cls.gui.close()

    def test_get_case_info_is_gpforce(self) -> None:
        info = get_case_info(self.gui)
        self.assertGreater(len(info), 0)
        for icase, entry in info.items():
            self.assertIn('is_gpforce', entry, f'missing is_gpforce in icase={icase}')
            self.assertIsInstance(entry['is_gpforce'], bool)
        gpforce_cases = [k for k, v in info.items() if v['is_gpforce']]
        self.assertEqual(len(gpforce_cases), 1)
        self.assertIn('Grid Point Forces', info[gpforce_cases[0]]['title'])

    def test_validate_section_cut_options(self) -> None:
        validate_section_cut_options(
            p1=[0., 0., 0.], p2=[1., 0., 0.], p3=[2., 0., 0.],
            zaxis=[0., 0., 1.], method='Vector', nplanes=5,
            station_location='End-Origin', cut_type='edge',
            opacity=0.4, color=(1., 0., 1.), line_width=2.0, point_size=5.0,
        )
        with self.assertRaises(ValueError):
            validate_section_cut_options(p1=[0., 1.])
        with self.assertRaises(ValueError):
            validate_section_cut_options(method='InvalidMethod')
        with self.assertRaises(ValueError):
            validate_section_cut_options(nplanes=0)
        with self.assertRaises(ValueError):
            validate_section_cut_options(station_location='W')
        with self.assertRaises(ValueError):
            validate_section_cut_options(cut_type='volume')
        with self.assertRaises(ValueError):
            validate_section_cut_options(opacity=1.5)
        with self.assertRaises(ValueError):
            validate_section_cut_options(color=(1.2, 0., 0.))
        with self.assertRaises(ValueError):
            validate_section_cut_options(stations=[])
        with self.assertRaises(ValueError):
            validate_section_cut_options(zaxis=[0., 0., 0.], method='Vector')

    @unittest.skipUnless(IS_MATPLOTLIB, 'requires matplotlib')
    def test_section_cut_loads_multi_station(self) -> None:
        figs_before = set(plt.get_fignums())
        with tempfile.TemporaryDirectory() as tmpdir:
            csv_path = os.path.join(tmpdir, 'smt.csv')
            png_path = os.path.join(tmpdir, 'smt.png')

            res = section_cut_loads(
                self.gui,
                icase=None,  # auto-select unique GPFORCE case
                p1=[0.5, 0.5, -2.5],
                p2=[0., 0., 1.],
                p3=[0.5, 0.5, 2.5],
                zaxis=[1., 0., 0.],
                method='Vector',
                nplanes=7,
                station_location='Z',
                length_scale=2.0, length_unit='mm',
                force_scale=0.001, force_unit='kN',
                moment_scale=0.001, moment_unit='kN-m',
                csv_filename=csv_path,
                plot_filename=png_path,
            )

            # Strict JSON serializability (no NaN, no numpy scalars)
            encoded = json.dumps(res, allow_nan=False)
            self.assertIsInstance(encoded, str)

            expected_keys = {
                'icase', 'title', 'subcase_id', 'itime', 'method',
                'station_location', 'units', 'coord_origin', 'coord_axes',
                'march_axis', 'stations', 'origins', 'forces', 'moments',
                'nelems', 'nnodes', 'max_abs_force', 'max_abs_moment',
            }
            self.assertTrue(expected_keys.issubset(res.keys()))
            self.assertEqual(len(res['stations']), 7)
            self.assertEqual(len(res['origins']), 7)
            self.assertEqual(len(res['forces']), 7)
            self.assertEqual(len(res['moments']), 7)
            self.assertEqual(len(res['nelems']), 7)
            self.assertEqual(len(res['nnodes']), 7)

            # Scaled Z stations should span [-5.0, 5.0]
            self.assertAlmostEqual(res['stations'][0], -5.0, places=5)
            self.assertAlmostEqual(res['stations'][-1], 5.0, places=5)
            self.assertEqual(res['units'], {'length': 'mm', 'force': 'kN', 'moment': 'kN-m'})

            # Non-zero forces or moments at interior stations
            max_f = [v for v in res['max_abs_force'] if v is not None]
            max_m = [v for v in res['max_abs_moment'] if v is not None]
            self.assertGreater(len(max_f), 0)
            self.assertGreater(max(max_f), 0.0)
            self.assertGreater(len(max_m), 0)

            # CSV exists and has header + 7 rows
            self.assertTrue(os.path.isfile(csv_path))
            with open(csv_path, 'r', encoding='utf-8') as f:
                lines = [ln.strip() for ln in f if ln.strip()]
            self.assertEqual(len(lines), 8)
            self.assertIn('(mm)', lines[0])
            self.assertIn('(kN)', lines[0])

            # Plot PNG exists and no matplotlib figures leaked
            self.assertTrue(os.path.isfile(png_path))
            self.assertGreater(os.path.getsize(png_path), 1000)
            self.assertEqual(set(plt.get_fignums()), figs_before)

        # Element filtering via group spec dict
        res_grp = section_cut_loads(
            self.gui,
            icase='Grid Point Forces',
            p1=[0.5, 0.5, -2.5],
            p2=[0., 0., 1.],
            p3=[0.5, 0.5, 2.5],
            zaxis=[1., 0., 0.],
            method='Vector',
            nplanes=5,
            group={'element_types': ['CQUAD4', 'CTRIA3']},
        )
        self.assertEqual(len(res_grp['stations']), 5)
        self.assertLessEqual(max(res_grp['nelems']), max(res['nelems']))

        # Non-GPFORCE case raises ValueError
        with self.assertRaises(ValueError):
            section_cut_loads(
                self.gui,
                icase='Displacement T_XYZ',
                p1=[0.5, 0.5, 0.],
                p2=[0., 0., 1.],
                zaxis=[1., 0., 0.],
            )

    @unittest.skipUnless(IS_MATPLOTLIB, 'requires matplotlib')
    def test_section_cut_loads_single_station(self) -> None:
        figs_before = set(plt.get_fignums())
        with tempfile.TemporaryDirectory() as tmpdir:
            csv_path = os.path.join(tmpdir, 'single.csv')
            png_path = os.path.join(tmpdir, 'single.png')

            # p3=None single station
            res = section_cut_loads(
                self.gui,
                p1=[0.5, 0.5, 0.0],
                p2=[0., 0., 1.],
                p3=None,
                zaxis=[1., 0., 0.],
                method='Vector',
                csv_filename=csv_path,
                plot_filename=png_path,
            )
            json.dumps(res, allow_nan=False)
            self.assertEqual(len(res['stations']), 1)
            self.assertEqual(len(res['forces']), 1)
            self.assertEqual(len(res['moments']), 1)
            self.assertGreater(res['nelems'][0], 0)
            self.assertGreater(res['nnodes'][0], 0)
            self.assertTrue(os.path.isfile(csv_path))
            self.assertTrue(os.path.isfile(png_path))
            self.assertEqual(set(plt.get_fignums()), figs_before)

        # nplanes=1 with p3 provided should also avoid IndexError
        res_n1 = section_cut_loads(
            self.gui,
            p1=[0.5, 0.5, 0.0],
            p2=[0., 0., 1.],
            p3=[0.5, 0.5, 2.5],
            zaxis=[1., 0., 0.],
            method='Vector',
            nplanes=1,
        )
        json.dumps(res_n1, allow_nan=False)
        self.assertEqual(len(res_n1['stations']), 1)

        # Explicit 1-element stations array
        res_s1 = section_cut_loads(
            self.gui,
            p1=[0.5, 0.5, -2.5],
            p2=[0., 0., 1.],
            p3=[0.5, 0.5, 2.5],
            zaxis=[1., 0., 0.],
            method='Vector',
            stations=[2.5],
        )
        json.dumps(res_s1, allow_nan=False)
        self.assertEqual(len(res_s1['stations']), 1)
        self.assertAlmostEqual(res_s1['origins'][0][2], 0.0, places=5)

    @unittest.skipUnless(IS_MATPLOTLIB, 'requires matplotlib')
    def test_section_cut_result_nodal_and_centroidal(self) -> None:
        figs_before = set(plt.get_fignums())
        with tempfile.TemporaryDirectory() as tmpdir:
            csv_node = os.path.join(tmpdir, 'cut_node.csv')
            png_node = os.path.join(tmpdir, 'cut_node.png')

            # Cut through shell elements in static_solid_shell_bar at y=0.5 (x-z plane)
            res_node = section_cut_result(
                self.gui,
                icase='Displacement T_XYZ',
                p1=[0.0, 0.5, 0.0],
                p2=[1.0, 0.5, 0.0],
                zaxis=[0.0, 0.0, 1.0],
                method='Z-Axis Projection',
                cut_type='edge',
                csv_filename=csv_node,
                plot_filename=png_node,
            )
            json.dumps(res_node, allow_nan=False)
            self.assertEqual(res_node['cut_type'], 'edge')
            self.assertGreater(res_node['npoints'], 0)
            self.assertEqual(len(res_node['local_xyz']), res_node['npoints'])
            self.assertEqual(len(res_node['global_xyz']), res_node['npoints'])
            self.assertEqual(len(res_node['values']), res_node['npoints'])
            self.assertIsNotNone(res_node['min'])
            self.assertIsNotNone(res_node['max'])
            self.assertLessEqual(res_node['min'], res_node['max'])
            self.assertTrue(os.path.isfile(csv_node))
            self.assertTrue(os.path.isfile(png_node))
            self.assertEqual(set(plt.get_fignums()), figs_before)

            # Centroidal fringe (ElementID is guaranteed centroidal on every model)
            csv_cent = os.path.join(tmpdir, 'cut_centroid.csv')
            png_cent = os.path.join(tmpdir, 'cut_centroid.png')
            res_cent = section_cut_result(
                self.gui,
                icase='ElementID',
                p1=[0.0, 0.5, 0.0],
                p2=[1.0, 0.5, 0.0],
                zaxis=[0.0, 0.0, 1.0],
                method='Z-Axis Projection',
                cut_type='edge',
                csv_filename=csv_cent,
                plot_filename=png_cent,
            )
            json.dumps(res_cent, allow_nan=False)
            self.assertGreater(res_cent['npoints'], 0)
            self.assertIsNotNone(res_cent['min'])
            self.assertIsNotNone(res_cent['max'])
            self.assertTrue(os.path.isfile(csv_cent))
            self.assertTrue(os.path.isfile(png_cent))
            self.assertEqual(set(plt.get_fignums()), figs_before)

            # Face cut mode
            res_face = section_cut_result(
                self.gui,
                icase='Displacement T_XYZ',
                p1=[0.0, 0.5, 0.0],
                p2=[1.0, 0.5, 0.0],
                zaxis=[0.0, 0.0, 1.0],
                method='Z-Axis Projection',
                cut_type='face',
            )
            json.dumps(res_face, allow_nan=False)
            self.assertEqual(res_face['cut_type'], 'face')
            self.assertGreater(res_face['npoints'], 0)

    def test_draw_section_cut_and_cleanup(self) -> None:
        props_before = self.gui.rend.GetViewProps().GetNumberOfItems()
        alt_grids_before = set(self.gui.alt_grids.keys())
        axes_before = set(self.gui.axes.keys())

        loads = section_cut_loads(
            self.gui,
            p1=[0.5, 0.5, -2.5],
            p2=[0., 0., 1.],
            p3=[0.5, 0.5, 2.5],
            zaxis=[1., 0., 0.],
            method='Vector',
            nplanes=5,
        )

        actors = draw_section_cut(
            self.gui,
            p1=[0.5, 0.5, -2.5],
            p2=[0., 0., 1.],
            p3=[0.5, 0.5, 2.5],
            zaxis=[1., 0., 0.],
            method='Vector',
            nplanes=5,
            show_plane=True,
            show_stations=True,
            show_axes=True,
            loads=loads,
        )
        # Plane (1) + march line (1) + station points (1) + axes (3) + load arrows (>=1)
        self.assertGreaterEqual(len(actors), 6)
        self.assertEqual(
            self.gui.rend.GetViewProps().GetNumberOfItems(),
            props_before + len(actors),
        )
        # Must NOT permanently mutate alt_grids or axes
        self.assertEqual(set(self.gui.alt_grids.keys()), alt_grids_before)
        self.assertEqual(set(self.gui.axes.keys()), axes_before)

        for actor in actors:
            self.gui.rend.RemoveActor(actor)
        self.assertEqual(
            self.gui.rend.GetViewProps().GetNumberOfItems(),
            props_before,
        )

        # Also test Z-Axis Projection plane without p3 or loads
        actors_z = draw_section_cut(
            self.gui,
            p1=[0.0, 0.5, 0.0],
            p2=[1.0, 0.5, 0.0],
            zaxis=[0.0, 0.0, 1.0],
            method='Z-Axis Projection',
            show_plane=True,
            show_stations=False,
        )
        self.assertEqual(len(actors_z), 1)
        for actor in actors_z:
            self.gui.rend.RemoveActor(actor)
        self.assertEqual(
            self.gui.rend.GetViewProps().GetNumberOfItems(),
            props_before,
        )


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
