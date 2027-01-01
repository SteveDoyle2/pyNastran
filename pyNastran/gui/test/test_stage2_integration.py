"""
Stage 2 integration tests wiring Standalone 3D Export, Physical Scale Bar,
Headless Section Cuts, and Curved-Shell Path Probe into GUI menus,
``headless.py``, and ``headless_recipe.py``.
"""
from __future__ import annotations
import json
import os
import tempfile
import unittest
try:
    import matplotlib
    IS_MATPLOTLIB = True
except ModuleNotFoundError:
    IS_MATPLOTLIB = False

import pyNastran
from pyNastran.gui import headless
from pyNastran.gui.headless import (
    create_headless_gui,
    draw_path_probe,
    draw_section_cut,
    export_3d,
    load_model,
    plot_path_probe,
    probe_path,
    save_views,
    section_cut_loads,
    section_cut_result,
    validate_save_views_args,
    validate_section_cut_options,
)
from pyNastran.gui.headless_cases import find_case
from pyNastran.gui.headless_recipe import export_recipe, read_recipe, run_recipe

PKG_PATH = pyNastran.__path__[0]
MODEL_PATH = os.path.join(PKG_PATH, '..', 'models', 'sol_101_elements')
STATIC_BDF = os.path.join(MODEL_PATH, 'static_solid_shell_bar.bdf')
STATIC_OP2 = os.path.join(MODEL_PATH, 'static_solid_shell_bar.op2')


class TestStage2Integration(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.gui = create_headless_gui(240, 180, default_settings=True)
        load_model(cls.gui, STATIC_BDF, STATIC_OP2)

    @unittest.skipUnless(IS_MATPLOTLIB, 'requires matplotlib')
    def test_reexports_and_gui_menus(self) -> None:
        """Module-level re-exports and interactive GUI menu actions exist."""
        for fn in (
            export_3d, probe_path, draw_path_probe, plot_path_probe,
            section_cut_loads, section_cut_result, draw_section_cut,
            validate_section_cut_options,
        ):
            self.assertTrue(callable(fn))
            self.assertIs(getattr(headless, fn.__name__), fn)

        self.assertIn('export_3d', self.gui.actions)
        self.assertIn('show_ruler', self.gui.actions)
        self.assertTrue(hasattr(self.gui, 'path_probe_obj'))
        self.assertIsNotNone(self.gui.path_probe_obj)
        self.assertIn('path_probe', self.gui.modules)
        self.assertIn('path_probe', self.gui.actions)
        self.assertIn(self.gui.actions['path_probe'], self.gui.menu_tools.actions())
        self.assertNotIn(self.gui.actions['path_probe'], self.gui.menu_view.actions())

    @unittest.skipUnless(IS_MATPLOTLIB, 'requires matplotlib')
    def test_save_views_stage2_all_together_and_restore(self) -> None:
        """save_views combines ruler, section_cuts, path_probes, and export_3d and restores state."""
        gui = self.gui
        gui.settings.set_ruler(show=False, units='', render=False, quiet=True)
        icase = find_case(gui, 'Displacement T_XYZ')
        nids = gui.node_ids
        start_nid = int(nids[0])
        end_nid = int(nids[-1])
        n_actors_before = gui.rend.GetActors().GetNumberOfItems()

        with tempfile.TemporaryDirectory() as tmpdir:
            png_path = os.path.join(tmpdir, 'stage2.png')
            html_path = os.path.join(tmpdir, 'stage2.html')
            csv_path = os.path.join(tmpdir, 'probe.csv')
            plot_path = os.path.join(tmpdir, 'probe.png')

            out = save_views(
                gui,
                png_path,
                views=['iso'],
                icase=icase,
                title='Stage 2 Combined',
                ruler=True,
                ruler_units='in',
                section_cuts=[{
                    'p1': [0.5, 0.0, 0.0],
                    'p2': [0.5, 1.0, 0.0],
                    'zaxis': [0.0, 0.0, 1.0],
                    'show_plane': True,
                    'show_axes': True,
                }],
                path_probes=[{
                    'start': start_nid,
                    'end': end_nid,
                    'mode': '3d_geodesic',
                    'npoints': 10,
                    'csv_filename': csv_path,
                    'plot_filename': plot_path,
                }],
                export_3d_filename=html_path,
            )

            self.assertEqual(out, [png_path])
            self.assertTrue(os.path.exists(png_path))
            self.assertGreater(os.path.getsize(png_path), 100)
            self.assertTrue(os.path.exists(html_path))
            self.assertGreater(os.path.getsize(html_path), 1000)
            self.assertTrue(os.path.exists(csv_path))
            self.assertTrue(os.path.exists(plot_path))

        # State restored cleanly
        self.assertFalse(gui.settings.show_ruler)
        self.assertEqual(gui.settings.ruler_units, '')
        n_actors_after = gui.rend.GetActors().GetNumberOfItems()
        self.assertEqual(n_actors_after, n_actors_before)

    def test_validate_save_views_stage2_errors(self) -> None:
        """validate_save_views_args rejects invalid Stage 2 options upfront."""
        gui = self.gui
        with self.assertRaises(ValueError):
            validate_save_views_args(gui, 'out.png', export_3d_filename='bad.stl')
        with self.assertRaises(ValueError):
            validate_save_views_args(gui, 'out.png', ruler='yes')
        with self.assertRaises(ValueError):
            validate_save_views_args(gui, 'out.png', section_cuts=[{'p1': [0, 0, 0]}])
        with self.assertRaises(ValueError):
            validate_save_views_args(
                gui, 'out.png',
                path_probes=[{'start': 1, 'end': 2, 'mode': 'bad_mode'}],
            )
        with self.assertRaises(ValueError):
            validate_save_views_args(
                gui, 'out.png',
                path_probes=[{'start': 1, 'end': 2, 'npoints': 1}],
            )

    def test_export_recipe_ruler(self) -> None:
        """export_recipe includes ruler and ruler_units when enabled."""
        gui = self.gui
        try:
            gui.settings.set_ruler(show=False, units='', render=False, quiet=True)
            rec_off = export_recipe(gui)
            self.assertNotIn('ruler', rec_off['shots'][0])

            gui.settings.set_ruler(show=True, units='mm', render=False, quiet=True)
            rec_on = export_recipe(gui)
            self.assertTrue(rec_on['shots'][0]['ruler'])
            self.assertEqual(rec_on['shots'][0]['ruler_units'], 'mm')
        finally:
            gui.settings.set_ruler(show=False, units='', render=False, quiet=True)

    @unittest.skipUnless(IS_MATPLOTLIB, 'requires matplotlib')
    def test_recipe_stage2_queries_and_shot(self) -> None:
        """run_recipe executes Stage 2 shot options and section_cut/path_probe queries."""
        gui = self.gui
        nids = gui.node_ids
        start_nid = int(nids[0])
        end_nid = int(nids[-1])

        recipe = {
            'input': STATIC_BDF,
            'results': STATIC_OP2,
            'size': [240, 180],
            'shots': [{
                'output': 'shot.png',
                'icase': 'Displacement T_XYZ',
                'ruler': True,
                'ruler_units': 'in',
                'export_3d_filename': 'shot.glb',
                'section_cuts': [{
                    'p1': [0.5, 0.0, 0.0],
                    'p2': [0.5, 1.0, 0.0],
                    'zaxis': [0.0, 0.0, 1.0],
                }],
                'path_probes': [{
                    'start': start_nid,
                    'end': end_nid,
                    'mode': '3d_geodesic',
                    'npoints': 8,
                    'csv_filename': 'shot_probe.csv',
                }],
            }],
            'queries': [
                {
                    'output': 'cut_result.json',
                    'section_cut_result': {
                        'icase': 'Displacement T_XYZ',
                        'p1': [0.5, 0.0, 0.0],
                        'p2': [0.5, 1.0, 0.0],
                        'zaxis': [0.0, 0.0, 1.0],
                        'csv_filename': 'cut_result.csv',
                        'plot_filename': 'cut_result.png',
                    },
                },
                {
                    'output': 'path_probe.json',
                    'path_probe': {
                        'icase': 'Displacement T_XYZ',
                        'start': start_nid,
                        'end': end_nid,
                        'mode': '3d_geodesic',
                        'npoints': 12,
                        'csv_filename': 'query_probe.csv',
                        'plot_filename': 'query_probe.png',
                    },
                },
            ],
        }

        with tempfile.TemporaryDirectory() as tmpdir:
            written = run_recipe(recipe, output_dir=tmpdir, gui=gui, load=False)
            self.assertTrue(os.path.exists(os.path.join(tmpdir, 'shot.png')))
            self.assertTrue(os.path.exists(os.path.join(tmpdir, 'shot.glb')))
            self.assertTrue(os.path.exists(os.path.join(tmpdir, 'shot_probe.csv')))
            self.assertTrue(os.path.exists(os.path.join(tmpdir, 'cut_result.json')))
            self.assertTrue(os.path.exists(os.path.join(tmpdir, 'cut_result.csv')))
            self.assertTrue(os.path.exists(os.path.join(tmpdir, 'cut_result.png')))
            self.assertTrue(os.path.exists(os.path.join(tmpdir, 'path_probe.json')))
            self.assertTrue(os.path.exists(os.path.join(tmpdir, 'query_probe.csv')))
            self.assertTrue(os.path.exists(os.path.join(tmpdir, 'query_probe.png')))
            self.assertEqual(len(written), 3)

            with open(os.path.join(tmpdir, 'path_probe.json'), 'r', encoding='utf-8') as f:
                pp_data = json.load(f)
            self.assertEqual(pp_data['query'], 'path_probe')
            self.assertEqual(pp_data['npoints'], 12)

            with open(os.path.join(tmpdir, 'cut_result.json'), 'r', encoding='utf-8') as f:
                cr_data = json.load(f)
            self.assertEqual(cr_data['query'], 'section_cut_result')

    def test_recipe_stage2_query_validation(self) -> None:
        """read_recipe rejects invalid Stage 2 query schemas upfront."""
        bad_recipes = [
            {'queries': [{'output': 'a.json', 'section_cut_loads': {'p1': [0, 0, 0]}}]},
            {'queries': [{'output': 'a.json', 'section_cut_result': {'p1': [0, 0, 0], 'p2': [1, 0, 0]}}]},
            {'queries': [{'output': 'a.json', 'path_probe': {'start': 1}}]},
            {'queries': [{'output': 'a.json', 'path_probe': {'start': 1, 'end': 2, 'mode': 'nope'}}]},
            {'queries': [{'output': 'a.json', 'path_probe': {'start': 1, 'end': 2, 'npoints': 1}}]},
        ]
        for bad in bad_recipes:
            with self.assertRaises(ValueError, msg=str(bad)):
                read_recipe(bad)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
