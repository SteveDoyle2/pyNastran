"""
Tests upfront recipe validation, richer recipe groups, threshold export
roundtrip, and non-displacement scene animations via ``run_recipe``.
"""
from __future__ import annotations
import json
import os
import tempfile
import unittest

import numpy as np

import pyNastran
from pyNastran.gui.headless import create_headless_gui, load_model, save_views
from pyNastran.gui.headless_cases import find_case
from pyNastran.gui.headless_recipe import export_recipe, read_recipe, run_recipe
from pyNastran.gui.menus.legend.write_gif import IS_IMAGEIO

PKG_PATH = pyNastran.__path__[0]
MODEL_PATH = os.path.join(PKG_PATH, '..', 'models', 'sol_101_elements')
STATIC_BDF = os.path.join(MODEL_PATH, 'static_solid_shell_bar.bdf')
STATIC_OP2 = os.path.join(MODEL_PATH, 'static_solid_shell_bar.op2')


class TestRecipeValidation(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.gui = create_headless_gui(200, 150, default_settings=True)
        load_model(cls.gui, STATIC_BDF, STATIC_OP2)

    def test_static_read_recipe_validation(self) -> None:
        """read_recipe rejects malformed size, custom_results, tiles, derived, and queries."""
        bad_recipes = [
            # bad size
            {'size': [200], 'shots': [{'output': 'a.png'}]},
            {'size': [0, 150], 'shots': [{'output': 'a.png'}]},
            {'size': [True, 150], 'shots': [{'output': 'a.png'}]},
            # bad custom_results
            {'custom_results': 'bad.csv', 'shots': [{'output': 'a.png'}]},
            {'custom_results': [{'location': 'centroid'}], 'shots': [{'output': 'a.png'}]},
            {'custom_results': [{'filename': 'a.csv', 'location': 'bad'}],
             'shots': [{'output': 'a.png'}]},
            # bad cases / defaults / shots types
            {'cases': ['not_a_dict'], 'shots': [{'output': 'a.png'}]},
            {'defaults': ['not_a_dict'], 'shots': [{'output': 'a.png'}]},
            {'shots': ['not_a_dict']},
            # derived validation
            {'cases': {'e': {'envelope': 'absmax', 'cases': '1:2', 'controlling_by': 'bad'}},
             'shots': [{'output': 'a.png'}]},
            {'cases': {'c': {'calc': '2 * x', 'variables': ['bad']}},
             'shots': [{'output': 'a.png'}]},
            {'cases': {'c': {'calc': '2 * x', 'location': 'bad'}},
             'shots': [{'output': 'a.png'}]},
            # tiles validation
            {'shots': [{'output': 't.png', 'tiles': []}]},
            {'shots': [{'output': 't.png', 'tiles': [{}], 'ncols': 0}]},
            {'shots': [{'output': 't.png', 'tiles': [{}], 'tile_size': [100, -5]}]},
            {'shots': [{'output': 't.gif', 'tiles': [{}]}]},
            {'shots': [{'output': 't.png', 'tiles': [{'unknown_key': 1}]}]},
            {'shots': [{'output': 't.png', 'tiles': [{'groups': ['g1']}]}]},
            {'defaults': {'groups': {'g1': [1]}},
             'shots': [{'output': 't.png', 'tiles': [{'icase': None}]}]},
            {'shots': [{'output': 't.png', 'tiles': [{'views': ['iso', '+z']}]}]},
            # cases + icase in defaults conflict
            {'defaults': {'icase': 1},
             'shots': [{'output': 'a.png', 'cases': 'Stress'}]},
            # static query validation
            {'queries': [{'output': 'p.json', 'probe': {'icase': 1, 'xyz': [[1, 2]]}}]},
            {'queries': [{'output': 'p.json', 'probe': {'icase': 1, 'xyz': [[0, 0, 0]], 'nnearest': 0}}]},
            {'queries': [{'output': 'p.json', 'probe': {'icase': 1, 'node_ids': 'bad:syntax:here:x'}}]},
            {'queries': [{'output': 's.json', 'stats': {'icase': 1, 'clip': ['not_a_clip']}}]},
            {'queries': [{'output': 'e.json', 'envelope_summary': {'cases': '1:2', 'by': 'bad'}}]},
        ]
        for bad in bad_recipes:
            with self.assertRaises(ValueError, msg=str(bad)):
                read_recipe(bad)

    def test_preload_missing_files_fail_fast(self) -> None:
        """run_recipe checks missing results_b and custom_results before rendering."""
        with tempfile.TemporaryDirectory() as dirname:
            recipe_b = {
                'input': STATIC_BDF,
                'results': STATIC_OP2,
                'results_b': os.path.join(dirname, 'missing_b.op2'),
                'shots': [{'output': 'shot0.png', 'icase': None}],
            }
            with self.assertRaises(FileNotFoundError):
                run_recipe(recipe_b, output_dir=dirname, gui=self.gui, load=False)
            assert os.listdir(dirname) == []

            recipe_csv = {
                'input': STATIC_BDF,
                'results': STATIC_OP2,
                'custom_results': [{'filename': os.path.join(dirname, 'missing.csv')}],
                'shots': [{'output': 'shot0.png', 'icase': None}],
            }
            with self.assertRaises(FileNotFoundError):
                run_recipe(recipe_csv, output_dir=dirname, gui=self.gui, load=False)
            assert os.listdir(dirname) == []

    def test_upfront_shot_validation_writes_nothing(self) -> None:
        """
        A recipe with valid shot 0 and invalid shot 1 must raise ValueError
        upfront WITHOUT writing shot 0's PNG to disk.
        """
        bad_shot1_cases = [
            # bad case name
            {'output': 'bad_case.png', 'icase': 'No Such Result Case'},
            # bad animation option
            {'output': 'bad_anim.gif', 'icase': None,
             'animation': {'type': 'bad_type', 'time': 0.5, 'fps': 4}},
            # explode + animation type='explode' conflict
            {'output': 'bad_exp.gif', 'icase': None,
             'explode': {'by': 'property'},
             'animation': {'type': 'explode', 'time': 0.5, 'fps': 4}},
            # bad result_options
            {'output': 'bad_ro.png', 'icase': 'Stress 11; Composite Plate Stress 11',
             'result_options': {'transform': 999}},
            # bad tile option (bad case name in tile 1)
            {'output': 'bad_tile.png',
             'tiles': [{'icase': None}, {'icase': 'No Such Tile Case'}]},
            # threshold_min > threshold_max
            {'output': 'bad_thresh.png', 'icase': 'Displacement T_XYZ; Subcase 1',
             'threshold_min': 10.0, 'threshold_max': 1.0},
            # bad coords
            {'output': 'bad_coord.png', 'icase': None, 'coords': [99999]},
            # bad actor in hidden_actors
            {'output': 'bad_actor.png', 'icase': None, 'hidden_actors': ['no_such_actor']},
            # bad actor in opacity
            {'output': 'bad_opacity.png', 'icase': None, 'opacity': {'no_such_actor': 0.5}},
        ]

        for bad_shot1 in bad_shot1_cases:
            with tempfile.TemporaryDirectory() as dirname:
                recipe = {
                    'input': STATIC_BDF,
                    'results': STATIC_OP2,
                    'size': [200, 150],
                    'defaults': {'quality': 'draft'},
                    'shots': [
                        {'output': 'shot0.png', 'icase': None},
                        bad_shot1,
                    ],
                }
                with self.assertRaises(ValueError, msg=str(bad_shot1)) as ctx:
                    run_recipe(recipe, output_dir=dirname, gui=self.gui, load=False)
                msg = str(ctx.exception)
                assert 'shot 1' in msg and bad_shot1['output'] in msg, msg
                assert not os.path.exists(os.path.join(dirname, 'shot0.png')), (
                    f'shot0.png was written despite invalid shot 1: {bad_shot1}')
                assert os.listdir(dirname) == [], os.listdir(dirname)

    def test_upfront_query_validation_writes_nothing(self) -> None:
        """
        A recipe with valid shot 0 and an invalid query must raise ValueError
        upfront WITHOUT writing shot 0's PNG to disk.
        """
        bad_queries = [
            # bad case name
            {'output': 'bad_case.json',
             'stats': {'icase': 'No Such Query Case'}},
            # node_ids on centroidal result
            {'output': 'bad_loc.json',
             'probe': {'icase': 'PropertyID', 'node_ids': [1]}},
            # bad transform
            {'output': 'bad_xform.json',
             'stats': {'icase': 'Displacement T_XYZ; Subcase 1', 'transform': 999}},
        ]

        for bad_query in bad_queries:
            with tempfile.TemporaryDirectory() as dirname:
                recipe = {
                    'input': STATIC_BDF,
                    'results': STATIC_OP2,
                    'size': [200, 150],
                    'defaults': {'quality': 'draft'},
                    'shots': [
                        {'output': 'shot0.png', 'icase': None},
                    ],
                    'queries': [bad_query],
                }
                with self.assertRaises(ValueError, msg=str(bad_query)) as ctx:
                    run_recipe(recipe, output_dir=dirname, gui=self.gui, load=False)
                msg = str(ctx.exception)
                assert 'query 0' in msg and bad_query['output'] in msg, msg
                assert not os.path.exists(os.path.join(dirname, 'shot0.png')), (
                    f'shot0.png was written despite invalid query: {bad_query}')
                assert os.listdir(dirname) == [], os.listdir(dirname)

    def test_richer_groups_end_to_end(self) -> None:
        """
        End-to-end recipe using material_ids, element_types, bbox, clip,
        union, subtract, and invert.
        """
        gui = self.gui
        bounds = gui.grid.GetBounds()
        xmid = 0.5 * (bounds[0] + bounds[1])
        all_count = len(gui.element_ids)

        with tempfile.TemporaryDirectory() as dirname:
            recipe = {
                'input': STATIC_BDF,
                'results': STATIC_OP2,
                'size': [200, 150],
                'defaults': {'quality': 'draft'},
                'groups': {
                    'mat1': {'material_ids': [1]},
                    'quads': {'element_types': ['CQUAD4']},
                    'box_half': {'bbox': [xmid, None, None, None, None, None]},
                    'clip_half': {'clip': [f'x>{xmid:.6g}']},
                    'u_group': {'union': ['mat1', 'quads']},
                    's_group': {'subtract': ['u_group', 'quads']},
                    'inv_quads': {'invert': 'quads'},
                },
                'shots': [
                    {'output': 'g.png', 'icase': None, 'groups': ['quads', 'inv_quads']},
                ],
                'queries': [
                    {'output': 'quads.json', 'stats': {'icase': 'ElementID', 'group': 'quads'}},
                    {'output': 'inv_quads.json', 'stats': {'icase': 'ElementID', 'group': 'inv_quads'}},
                    {'output': 'box_half.json', 'stats': {'icase': 'ElementID', 'group': 'box_half'}},
                    {'output': 'clip_half.json', 'stats': {'icase': 'ElementID', 'group': 'clip_half'}},
                    {'output': 'u_group.json', 'stats': {'icase': 'ElementID', 'group': 'u_group'}},
                    {'output': 's_group.json', 'stats': {'icase': 'ElementID', 'group': 's_group'}},
                ],
            }
            out = run_recipe(recipe, output_dir=dirname, gui=gui, load=False)
            assert len(out) == 8, out
            assert all(os.path.getsize(f) > 0 for f in out)

            def n_of(fname: str) -> int:
                with open(os.path.join(dirname, fname), 'r', encoding='utf-8') as f:
                    return json.load(f)['stats']['n']

            n_quads = n_of('quads.json')
            n_inv = n_of('inv_quads.json')
            n_u = n_of('u_group.json')
            n_s = n_of('s_group.json')
            assert n_quads > 0
            assert n_quads + n_inv == all_count
            assert n_s == n_u - n_quads
            assert n_of('box_half.json') == n_of('clip_half.json')

    def test_threshold_plotting_and_export_roundtrip(self) -> None:
        """
        Threshold plotting (threshold_min, nan_opacity, nan_color) in run_recipe
        and export_recipe roundtrip.
        """
        gui = self.gui
        idisp = find_case(gui, 'Displacement T_XYZ; Subcase 1')
        gui.cycle_results_explicit(idisp, explicit=True, show_msg=False)
        settings = gui.settings
        t_min0, t_max0 = settings.threshold_min, settings.threshold_max
        nan_c0, nan_o0 = settings.nan_color, settings.nan_opacity
        try:
            settings.set_fringe_threshold(0.001, 0.5, render=False, quiet=True)
            settings.set_nan_color((0.2, 0.3, 0.4), 0.15, render=False, quiet=True)
            with tempfile.TemporaryDirectory() as dirname:
                recipe_path = os.path.join(dirname, 'thresh_recipe.json')
                exported = export_recipe(gui, json_filename=recipe_path, output='thresh.png')
                shot = exported['shots'][0]
                assert np.isclose(shot['threshold_min'], 0.001)
                assert np.isclose(shot['threshold_max'], 0.5)
                assert np.allclose(shot['nan_color'], [0.2, 0.3, 0.4])
                assert np.isclose(shot['nan_opacity'], 0.15)

                out_dir = os.path.join(dirname, 'out')
                written = run_recipe(recipe_path, output_dir=out_dir, gui=gui, load=False)
                assert len(written) == 1 and os.path.getsize(written[0]) > 0
        finally:
            settings.set_fringe_threshold(t_min0, t_max0, render=False, quiet=True)
            settings.set_nan_color(nan_c0, nan_o0, render=False, quiet=True)

    @unittest.skipUnless(IS_IMAGEIO, 'imageio is required for GIF animations')
    def test_scene_animations_via_run_recipe(self) -> None:
        """
        Non-displacement scene animations (turntable, clip, explode) work
        end-to-end via run_recipe, including explode referencing recipe groups
        and ExplodeSweepAnimator fit_bounds framing.
        """
        gui = self.gui
        with tempfile.TemporaryDirectory() as dirname:
            recipe = {
                'input': STATIC_BDF,
                'results': STATIC_OP2,
                'size': [160, 120],
                'defaults': {'quality': 'draft'},
                'groups': {
                    'quads': {'element_types': ['CQUAD4']},
                    'rest': {'invert': 'quads'},
                },
                'shots': [
                    {
                        'output': 'turntable.gif',
                        'icase': 'Displacement T_XYZ; Subcase 1',
                        'animation': {'type': 'turntable', 'axis': 'z', 'angle': 90.0,
                                      'time': 0.5, 'fps': 4},
                    },
                    {
                        'output': 'clip_sweep.gif',
                        'icase': None,
                        'animation': {'type': 'clip', 'axis': 'x', 'round_trip': False,
                                      'time': 0.5, 'fps': 4},
                    },
                    {
                        'output': 'explode_sweep.gif',
                        'icase': None,
                        'animation': {'type': 'explode', 'by': ['quads', 'rest'],
                                      'factor': 0.4, 'round_trip': True,
                                      'time': 0.5, 'fps': 4},
                    },
                ],
            }
            out = run_recipe(recipe, output_dir=dirname, gui=gui, load=False)
            basenames = sorted(os.path.basename(f) for f in out)
            assert basenames == ['clip_sweep.gif', 'explode_sweep.gif', 'turntable.gif'], basenames
            assert all(os.path.getsize(f) > 0 for f in out)

            # Direct save_views conflict check between explode and animation type='explode'
            with self.assertRaises(ValueError):
                save_views(
                    gui, os.path.join(dirname, 'conflict.gif'), icase=None,
                    explode={'by': 'property'},
                    animation={'type': 'explode', 'time': 0.5, 'fps': 4},
                )


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
