"""
tests the headless result options (coordinate transforms, components,
plies), several-case loops, the controlling-case envelope, custom results,
recipes, and watching files (headless.py, headless_cases.py,
headless_recipe.py)
"""
from __future__ import annotations
import os
import json
import tempfile
import unittest
from typing import TYPE_CHECKING

from unittest import mock
import numpy as np

import pyNastran
from pyNastran.bdf.bdf import read_bdf
from pyNastran.gui.headless import (
    create_headless_gui, load_model, save_views, save_cases, case_title,
    load_custom_results, cmd_line, _apply_sidebar_options)
from pyNastran.gui.headless_cases import (
    find_case, find_cases, result_options, export_cases_csv, controlling_labels, envelope_case,
    envelope_summary, envelope_values, get_case_info, calculator_case)
from pyNastran.gui.headless_recipe import (
    read_recipe, run_recipe, recipe_files, watch_files, export_recipe)
from pyNastran.gui.headless_animation import _animation_ext, _check_animation
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow

PKG_PATH = pyNastran.__path__[0]
MODEL_PATH = os.path.join(PKG_PATH, '..', 'models', 'sol_101_elements')
STATIC_BDF = os.path.join(MODEL_PATH, 'static_solid_shell_bar.bdf')
STATIC_OP2 = os.path.join(MODEL_PATH, 'static_solid_shell_bar.op2')
MODE_BDF = os.path.join(MODEL_PATH, 'mode_solid_shell_bar.bdf')
MODE_OP2 = os.path.join(MODEL_PATH, 'mode_solid_shell_bar.op2')


def _fringe(gui: MainWindow, icase: int, **options) -> np.ndarray:
    """the float64 fringe of icase with the sidebar options (reset afterwards)"""
    obj, (i, resname) = gui.result_cases[icase]
    obj.set_sidebar_args(i, resname, **result_options(gui, icase, **options))
    try:
        return np.array(obj.get_fringe_result(i, resname), dtype='float64')
    finally:
        obj.set_sidebar_args(i, resname)


class TestHeadlessBatch(unittest.TestCase):
    def test_result_options_custom_results(self) -> None:
        """
        static_solid_shell_bar (CORD2C 2 at the origin, z axis = global z;
        5-ply composites):
         - result_options: an int coord -> 'Coord N' (0 -> 'Global'),
           case-insensitive methods, missing plies skipped, bad options raise
         - one component is signed (derivation 'Value'); the Coord 2
           (cylindrical) Tx of the displacement is the signed radial
           deflection u . r_hat from the Global Tx/Ty (rtol=1e-5, atol=1e-6 *
           max|u|; float32 results)
         - ply 1 differs from 'All Layers' and save_views(result_options=)
           leaves the defaults on the result object (exact)
         - find_cases: Patran syntax and text with several matches
         - save_cases: one image per case with the '_case<icase>' suffix;
           case_title fills the template and rejects unknown fields
         - load_custom_results maps a CSV by element id (exact; the id column is an extra case) and the
           calculator's pid variable is the PropertyID result (exact)
        """
        gui = create_headless_gui(200, 150, default_settings=True)
        load_model(gui, STATIC_BDF, STATIC_OP2)
        idisp = find_case(gui, 'Displacement T_XYZ; Subcase 1')
        icomp = find_case(gui, 'Stress 11; Composite Plate Stress 11')

        assert result_options(gui, idisp, transform=0) == {'transform': 'Global'}
        assert result_options(gui, idisp, transform=2, methods=['tx']) == {
            'transform': 'Coord 2', 'methods_keys': [1], 'min_max_method': 'Value'}
        assert result_options(gui, idisp, methods=['tx', 'Ty']) == {'methods_keys': [1, 2]}
        assert result_options(gui, icomp, layers=range(1, 11), derivation='Max') == {
            'methods_keys': [1, 2, 3, 4, 5], 'min_max_method': 'Max'}
        for kwargs in (dict(transform=99), dict(methods=['bad']), dict(layers=[50]),
                       dict(derivation='bad'), dict(nodal_combine='bad')):
            with self.assertRaises(ValueError):
                result_options(gui, icomp, **kwargs)

        # radial deflection in the cylindrical Coord 2
        xyz = gui.xyz_cid0
        ux = _fringe(gui, idisp, transform='Global', methods=['Tx'])
        uy = _fringe(gui, idisp, transform='Global', methods=['Ty'])
        radius = np.hypot(xyz[:, 0], xyz[:, 1])
        is_off_axis = radius > 1e-6
        radial_expected = (ux * xyz[:, 0] + uy * xyz[:, 1])[is_off_axis] / radius[is_off_axis]
        radial = _fringe(gui, idisp, transform=2, methods=['Tx'])[is_off_axis]
        umax = np.nanmax(np.abs(_fringe(gui, idisp)))
        assert np.allclose(radial, radial_expected, rtol=1e-5, atol=1e-6 * umax), (
            np.abs(radial - radial_expected).max())

        # plies
        all_layers = _fringe(gui, icomp)
        ply1 = _fringe(gui, icomp, layers=[1])
        assert not np.allclose(all_layers, ply1, equal_nan=True)
        obj, (i, resname) = gui.result_cases[icomp]
        with tempfile.TemporaryDirectory() as dirname:
            png = os.path.join(dirname, 'ply.png')
            assert save_views(gui, png, icase=icomp, quality='draft',
                              result_options={'layers': [1], 'derivation': 'Max'}) == [png]
            after = np.array(obj.get_fringe_result(i, resname), dtype='float64')
            assert np.array_equal(after, all_layers, equal_nan=True)
            with self.assertRaises(ValueError):
                save_views(gui, png, icase=icomp, result_options={'bad': 1})
            with self.assertRaises(ValueError):
                save_views(gui, png, icase=None, result_options={'layers': [1]})

            # several cases
            icases = find_cases(gui, 'Composite Plate Stress')
            assert len(icases) > 1 and icomp in icases, icases
            assert find_cases(gui, f'{idisp}:{idisp + 1},{icomp}') == [idisp, idisp + 1, icomp]
            with self.assertRaises(ValueError):
                find_cases(gui, 'no such result')
            assert case_title(gui, icomp, '{icase}: {subcase}') == f'{icomp}: 1'
            with self.assertRaises(ValueError):
                case_title(gui, icomp, '{bad}')
            png = os.path.join(dirname, 'cases.png')
            out = save_cases(gui, png, icases[:2], title='{legend}', quality='draft')
            assert out == [os.path.join(dirname, f'cases_case{icase}.png')
                           for icase in icases[:2]], out
            with self.assertRaises(ValueError):
                save_cases(gui, png, icases[:2], icase=icomp)

            # custom results + calculator pid
            model = read_bdf(STATIC_BDF, debug=None)
            csv_filename = os.path.join(dirname, 'allow.csv')
            with open(csv_filename, 'w', encoding='utf-8') as csv_file:
                csv_file.write('# eid, allowable\n')
                for eid in sorted(model.elements):
                    csv_file.write(f'{eid}, {1000. + eid}\n')
            icases_custom = load_custom_results(gui, csv_filename, 'centroid')
            # the id column is a case too ('index')
            assert len(icases_custom) == 2, icases_custom
            icase_allowable = find_case(gui, 'allowable', icases=icases_custom)
            allowable = _fringe(gui, icase_allowable)
            assert np.array_equal(allowable, 1000. + gui.element_ids), allowable
            icase_pid = calculator_case(gui, 'pid', 'pid copy')
            pids = gui.find_result_by_name('PropertyID', restype='fringe')
            assert np.array_equal(_fringe(gui, icase_pid), pids)
            with self.assertRaises(ValueError):
                load_custom_results(gui, csv_filename, 'bad')

    def test_controlling_envelope(self) -> None:
        """
        the 3 modes of mode_solid_shell_bar (all subcase 1):
         - controlling_labels: auto -> index (shared subcase), subcase
           raises, icase is the icase
         - the controlling fringe holds the 1-based mode index where that
           mode sets the envelope (exact)
         - envelope_summary counts sum to the node count and the fractions
           to 1 (rtol=1e-12); max_abs is the envelope max (rtol=1e-12)
        """
        gui = create_headless_gui(200, 150, default_settings=True)
        load_model(gui, MODE_BDF, MODE_OP2)
        icases = find_cases(gui, 'Eigenvectors T_XYZ')
        assert len(icases) == 3, icases
        by, labels = controlling_labels(gui, icases)
        assert by == 'index' and labels == {icase: i + 1 for i, icase in enumerate(icases)}
        with self.assertRaises(ValueError):
            controlling_labels(gui, icases, by='subcase')
        assert controlling_labels(gui, icases, by='icase')[1] == {icase: icase for icase in icases}

        location, values, controlling = envelope_values(gui, icases, mode='absmax')
        assert location == 'node'
        unused_icase_env, icase_ctrl = envelope_case(gui, icases, controlling_by='auto')
        assert get_case_info(gui)[icase_ctrl]['title'].endswith('controlling index')
        expected = np.array([labels[icase] for icase in controlling], dtype='float64')
        assert np.array_equal(_fringe(gui, icase_ctrl), expected)

        rows = envelope_summary(gui, icases, mode='absmax')
        assert sum(row['count'] for row in rows) == len(gui.node_ids)
        assert np.isclose(sum(row['fraction'] for row in rows), 1., rtol=1e-12)
        assert np.isclose(max(row['max_abs'] for row in rows), np.abs(values).max(), rtol=1e-12)
        assert [row['count'] for row in rows] == sorted((row['count'] for row in rows),
                                                        reverse=True)

    def test_export_cases_csv(self) -> None:
        """
        export_cases_csv / gui.export_case_data on static_solid_shell_bar
        (CORD2C 2):
         - the SPC force and load vector cases in Coord 2 with
           methods=['Fx', 'Fy'] -> one CSV with NodeID + 3 columns per case
           (fringe = Magnitude, then Fx, Fy in Coord 2); the columns match
           the GUI fringe with the same options (rtol=1e-6, atol=1e-12:
           float32 results written with %.8g); NaN rows stay NaN
         - the file loads back in as custom results (load_custom_results)
         - no options: the shown fringe case uses its current sidebar
           settings (Coord 2, Tx, Value) and its object keeps them after the
           export; a case that isn't shown uses its defaults (Magnitude)
         - node + centroid cases in one file / a bad transform raise
         - export_case_data(csv_filename=None) writes '<icase>_<title>.csv'
        """
        gui = create_headless_gui(200, 150, default_settings=True)
        load_model(gui, STATIC_BDF, STATIC_OP2)
        icases = [find_case(gui, 'SPC Forces F_XYZ'), find_case(gui, 'LoadVectors F_XYZ')]
        rtol = 1e-6
        with tempfile.TemporaryDirectory() as dirname:
            csv_filename = os.path.join(dirname, 'forces.csv')
            out = export_cases_csv(gui, csv_filename, icases, transform=2,
                                   methods=['Fx', 'Fy'])
            assert out == icases, out
            with open(csv_filename, 'r', encoding='utf-8') as csv_file:
                header = csv_file.readline()
            assert header.startswith('# NodeID(%i),'), header
            assert header.count('(%g)') == 3 * len(icases), header
            data = np.loadtxt(csv_filename, delimiter=',')
            assert data.shape == (len(gui.node_ids), 1 + 3 * len(icases)), data.shape
            assert np.array_equal(data[:, 0], gui.node_ids)
            for jcase, icase in enumerate(icases):
                magnitude = _fringe(gui, icase, transform=2, methods=['Fx', 'Fy'],
                                    derivation='Magnitude')
                radial = _fringe(gui, icase, transform=2, methods=['Fx'])
                tangential = _fringe(gui, icase, transform=2, methods=['Fy'])
                for kcol, expected in enumerate((magnitude, radial, tangential)):
                    actual = data[:, 1 + 3 * jcase + kcol]
                    assert np.allclose(actual, expected, rtol=rtol, atol=1e-12,
                                       equal_nan=True), (icase, kcol)
            icustom = load_custom_results(gui, csv_filename, 'node')
            assert len(icustom) == 1 + 3 * len(icases), icustom  # +1: the NodeID column

            # current settings for the shown case; defaults for the others
            icase_shown = find_case(gui, 'Displacement T_XYZ')
            icase_other = icases[1]
            restore = []
            _apply_sidebar_options(gui, restore, icase_shown,
                                   result_options(gui, icase_shown, transform=2, methods=['Tx']))
            assert gui.icase_fringe == icase_shown
            csv_filename = os.path.join(dirname, 'current.csv')
            export_cases_csv(gui, csv_filename, [icase_shown, icase_other],
                             include_components=False)
            data = np.loadtxt(csv_filename, delimiter=',')
            assert data.shape == (len(gui.node_ids), 3), data.shape
            radial = _fringe(gui, icase_shown, transform=2, methods=['Tx'])
            assert np.allclose(data[:, 1], radial, rtol=rtol, atol=1e-12, equal_nan=True)
            assert np.allclose(data[:, 2], _fringe(gui, icase_other), rtol=rtol,
                               atol=1e-12, equal_nan=True)
            obj, (i, resname) = gui.result_cases[icase_shown]
            gui.active_sidebar_kwargs = result_options(
                gui, icase_shown, transform=2, methods=['Tx'])
            obj.set_sidebar_args(i, resname, **gui.active_sidebar_kwargs)
            export_cases_csv(gui, csv_filename, [icase_other])
            assert obj.transform == 'Coord 2' and obj.min_max_method == 'Value'

            # errors
            inode_id = find_case(gui, 'NodeID')
            ielement_id = find_case(gui, 'ElementID')
            with self.assertRaises(ValueError):
                export_cases_csv(gui, csv_filename, [inode_id, ielement_id])
            with self.assertRaises(ValueError):
                export_cases_csv(gui, csv_filename, icases, transform=99)

            # one file per case (the scripting version in the GUI)
            cwd = os.getcwd()
            os.chdir(dirname)
            try:
                csv_filenames = gui.export_case_data(icases=[icases[0], ielement_id])
            finally:
                os.chdir(cwd)
            assert len(csv_filenames) == 2, csv_filenames
            assert all(name.startswith(f'{icase}_') for name, icase in
                       zip(csv_filenames, [icases[0], ielement_id])), csv_filenames
            assert all(os.path.exists(os.path.join(dirname, name)) for name in csv_filenames)

    def test_recipe_watch_cmd_line(self) -> None:
        """
        - read_recipe rejects unknown keys/shot keywords/derived cases before
          loading anything
        - run_recipe writes every shot (geometry, envelope, controlling,
          calculator with a derived name, plies, a case loop, tiles) into
          output_dir; recipe_files lists the recipe, model, and results
        - queries (probe / stats / envelope_summary / list_cases) write JSON:
          probed element ids are the requested ones; stats n = the region
          size and min <= mean <= max; the envelope_summary fractions sum to 1
          (rtol=1e-12); list_cases is filtered by text; bad queries are
          rejected by read_recipe
        - watch_files: runs once, reruns after a watched file changes (a
          fake sleep rewrites it), and keeps going when the run raises
        - save_views(result_options=) plies/derivation and transform/methods
          write an image
        - cmd_line: --recipe/--output_dir (rev B) and the argument checks
        """
        model = read_bdf(STATIC_BDF, debug=None)
        # composite shells (the composite envelope is NaN elsewhere)
        eids = sorted(eid for eid, elem in model.elements.items()
                      if elem.type in {'CQUAD4', 'CTRIA3'}
                      and model.properties[elem.pid].type == 'PCOMP')[:3]
        assert len(eids) == 3, eids
        eids_str = ','.join(str(eid) for eid in eids)
        with tempfile.TemporaryDirectory() as dirname:
            for bad in ({'shots': []}, {'bad': 1, 'shots': [{'output': 'a.png'}]},
                        {'shots': [{'output': 'a.png', 'bad_keyword': 1}]},
                        {'shots': [{'icase': 1}]},
                        {'cases': {'a': {'envelope': 'bad', 'cases': '1:2'}},
                         'shots': [{'output': 'a.png'}]},
                        {'cases': {'a': {'calc': 'x', 'envelope': 'max'}},
                         'shots': [{'output': 'a.png'}]},
                        {'queries': [{'probe': {'icase': 1, 'node_ids': [1]}}]},
                        {'queries': [{'output': 'a.json', 'probe': {'icase': 1}}]},
                        {'queries': [{'output': 'a.json', 'stats': {'element_ids': [1]}}]},
                        {'queries': [{'output': 'a.json', 'stats': {'icase': 1, 'bad': 1}}]},
                        {'queries': [{'output': 'a.json', 'stats': {'icase': 1},
                                      'list_cases': {}}]},
                        {'queries': [{'output': 'a.json',
                                      'envelope_summary': {'envelope': 'nope'}}]},
                        {'queries': [{'output': 'a.json',
                                      'envelope_summary': {'cases': '1:2', 'mode': 'bad'}}]}):
                with self.assertRaises(ValueError):
                    read_recipe(bad)

            recipe = {
                'input': STATIC_BDF, 'results': STATIC_OP2, 'size': [200, 150],
                'output_dir': 'out',
                'cases': {
                    'env': {'envelope': 'absmax', 'cases': 'Composite Plate Stress'},
                    'twice': {'calc': '2 * s', 'variables': {'s': 'env'}},
                },
                'defaults': {'quality': 'draft'},
                'shots': [
                    {'output': 'geom.png', 'icase': None},
                    {'output': 'env.png', 'icase': 'env'},
                    {'output': 'gov.png', 'icase': 'env:controlling'},
                    {'output': 'twice.png', 'icase': 'twice'},
                    {'output': 'ply.png', 'icase': 'Stress 11; Composite Plate Stress 11',
                     'result_options': {'layers': [1, 2]}},
                    {'output': 'loop.png', 'cases': 'Stress 11; Composite', 'title': '{legend}'},
                    {'output': 'tiles.png', 'tiles': [{'icase': 'env'}, {'icase': 'twice'}],
                     'tile_size': [100, 80]},
                ],
                'queries': [
                    {'output': 'probe.json', 'probe': {'icase': 'env', 'element_ids': eids_str}},
                    {'output': 'stats.json', 'stats': {'icase': 'twice', 'element_ids': eids,
                                                       'top': 2}},
                    {'output': 'governs.json', 'envelope_summary': {'envelope': 'env'}},
                    {'output': 'cases.json', 'list_cases': {'contains': 'composite'}},
                ],
            }
            recipe_filename = os.path.join(dirname, 'recipe.json')
            with open(recipe_filename, 'w', encoding='utf-8') as json_file:
                json.dump(recipe, json_file)
            assert recipe_files(recipe_filename) == [recipe_filename, STATIC_BDF, STATIC_OP2]
            gui = create_headless_gui(200, 150, default_settings=True)
            out = run_recipe(recipe_filename, gui=gui)
            out_dir = os.path.join(dirname, 'out')
            names = sorted(os.path.basename(filename) for filename in out)
            assert names == sorted(os.listdir(out_dir)), (names, os.listdir(out_dir))
            assert len(names) == 11, names  # one 'Stress 11; Composite' case + 4 queries
            assert all(os.path.getsize(filename) > 0 for filename in out)

            def load(name: str) -> dict:
                with open(os.path.join(out_dir, name), 'r', encoding='utf-8') as json_file:
                    return json.load(json_file)
            probe = load('probe.json')
            assert probe['query'] == 'probe' and probe['case'], probe
            assert sorted(row['element_id'] for row in probe['rows']) == eids, probe
            stats = load('stats.json')['stats']
            assert stats['n'] == len(eids), stats
            assert stats['min']['value'] <= stats['mean'] <= stats['max']['value'], stats
            assert len(stats['largest']) == 2, stats
            governs = load('governs.json')
            assert governs['mode'] == 'absmax'
            assert np.isclose(sum(row['fraction'] for row in governs['rows']), 1., rtol=1e-12)
            cases = load('cases.json')['cases']
            assert cases and all('composite' in (info['path'] or info['title']).lower()
                                 for info in cases.values()), cases

            # watch
            watched = os.path.join(dirname, 'watched.txt')
            with open(watched, 'w', encoding='utf-8') as file_obj:
                file_obj.write('a')
            calls = []

            def func() -> None:
                calls.append(1)
                if len(calls) == 2:
                    raise RuntimeError('a partial op2')

            def fake_sleep(unused_seconds: float) -> None:
                if len(calls) == 1 and os.path.getsize(watched) == 1:
                    with open(watched, 'w', encoding='utf-8') as file_obj:
                        file_obj.write('ab')
                elif len(calls) == 2 and os.path.getsize(watched) == 2:
                    with open(watched, 'w', encoding='utf-8') as file_obj:
                        file_obj.write('abc')
            assert watch_files([watched], func, interval=0.01, max_runs=3,
                               sleep=fake_sleep) == 3
            assert len(calls) == 3, calls
            with self.assertRaises(ValueError):
                watch_files([watched], func, interval=0.)

            # result options (the results sidebar)
            png = os.path.join(dirname, 'options.png')
            assert save_views(gui, png, icase='Stress 11; Composite Plate Stress 11',
                              result_options={'layers': list(range(1, 11)) + [12],
                                              'derivation': 'Max'},
                              quality='draft') == [png]
            assert save_views(gui, png, icase='Displacement T_XYZ; Subcase 1',
                              result_options={'transform': 2, 'methods': ['Tx']},
                              quality='draft') == [png]

            # command line
            base = ['headless', STATIC_BDF, STATIC_OP2, '--size', '200', '150']
            out_dir2 = os.path.join(dirname, 'rev_b')
            out = cmd_line(['headless', STATIC_BDF, STATIC_OP2, '--recipe', recipe_filename,
                            '--output_dir', out_dir2], quiet=True)
            assert len(out) == 11 and all(filename.startswith(out_dir2) for filename in out)
            for argv in (['headless'],
                         base + ['--recipe', recipe_filename, '--case', '1'],
                         base + ['--output_dir', dirname],
                         base + ['--watch', '--list_cases']):
                with self.assertRaises(ValueError):
                    cmd_line(argv, quiet=True)

    def test_recipe_groups(self) -> None:
        """
        reusable top-level "groups" in recipes:
         - validation: bad group specs, unknown group names in shots/defaults/
           explode/queries, conflicting group + element_ids/property_ids
         - execution: property_ids, element_ids (Patran syntax), and union of
           both; referenced in shots (str, list[str], explode.by) and queries
           (probe, stats, envelope_summary)
        """
        # validation errors (fail fast before loading a model)
        bad_recipes = [
            {'groups': ['not_a_dict'], 'shots': [{'output': 'a.png'}]},
            {'groups': {'g1': {}}, 'shots': [{'output': 'a.png'}]},
            {'groups': {'g1': {'bad_key': [1]}}, 'shots': [{'output': 'a.png'}]},
            {'groups': {'g1': {'element_ids': [1]}},
             'shots': [{'output': 'a.png', 'groups': 'missing'}]},
            {'groups': {'g1': {'element_ids': [1]}},
             'shots': [{'output': 'a.png', 'groups': ['g1', 'missing']}]},
            {'groups': {'g1': {'element_ids': [1]}},
             'defaults': {'groups': ['missing']},
             'shots': [{'output': 'a.png'}]},
            {'groups': {'g1': {'element_ids': [1]}},
             'shots': [{'output': 'a.png', 'explode': {'by': ['missing']}}]},
            {'groups': {'g1': {'element_ids': [1]}},
             'queries': [{'output': 'q.json', 'stats': {'icase': 1, 'group': 'missing'}}]},
            {'groups': {'g1': {'element_ids': [1]}},
             'queries': [{'output': 'q.json',
                          'stats': {'icase': 1, 'group': 'g1', 'element_ids': [1]}}]},
            {'groups': {'g1': {'element_ids': [1]}},
             'queries': [{'output': 'q.json',
                          'stats': {'icase': 1, 'group': 'g1', 'property_ids': [1]}}]},
        ]
        for bad in bad_recipes:
            with self.assertRaises(ValueError, msg=str(bad)):
                read_recipe(bad)

        gui = create_headless_gui(200, 150, default_settings=True)
        load_model(gui, STATIC_BDF, STATIC_OP2)
        pids = gui.find_result_by_name('PropertyID', restype='fringe')
        unique_pids = [int(p) for p in np.unique(pids)]
        pid0 = unique_pids[0]
        pid0_eids = sorted(int(e) for e in gui.element_ids[pids == pid0])
        first_two = [int(e) for e in gui.element_ids[:2]]

        with tempfile.TemporaryDirectory() as dirname:
            recipe = {
                'input': STATIC_BDF,
                'results': STATIC_OP2,
                'size': [200, 150],
                'output_dir': dirname,
                'groups': {
                    'prop0': {'property_ids': [pid0]},
                    'pair': {'element_ids': f'{first_two[0]},{first_two[1]}'},
                    'both': {'property_ids': [pid0], 'element_ids': first_two},
                },
                'cases': {
                    's11_env': {'envelope': 'absmax',
                                'cases': 'Stress 11; Composite Plate Stress 11'},
                },
                'defaults': {'quality': 'draft'},
                'shots': [
                    {'output': 'single.png', 'icase': None, 'groups': 'prop0'},
                    {'output': 'multi.png', 'icase': None, 'groups': ['prop0', 'pair']},
                    {'output': 'exploded.png', 'icase': None,
                     'explode': {'by': ['prop0', 'pair']}},
                ],
                'queries': [
                    {'output': 'probe.json',
                     'probe': {'icase': 'PropertyID', 'group': 'pair'}},
                    {'output': 'stats.json',
                     'stats': {'icase': 'PropertyID', 'group': 'both'}},
                    {'output': 'env.json',
                     'envelope_summary': {'envelope': 's11_env', 'group': 'prop0'}},
                ],
            }
            out = run_recipe(recipe, gui=gui, load=False)
            basenames = sorted(os.path.basename(f) for f in out)
            expected = sorted([
                'single_prop0.png', 'multi_prop0.png', 'multi_pair.png',
                'exploded.png', 'probe.json', 'stats.json', 'env.json',
            ])
            assert basenames == expected, (basenames, expected)
            with open(os.path.join(dirname, 'probe.json'), 'r', encoding='utf-8') as f:
                probe = json.load(f)
            assert sorted(r['element_id'] for r in probe['rows']) == sorted(first_two)
            with open(os.path.join(dirname, 'stats.json'), 'r', encoding='utf-8') as f:
                stats = json.load(f)['stats']
            assert stats['n'] == len(set(pid0_eids) | set(first_two))

    def test_video_animation(self) -> None:
        """
        .mp4 and .webm animation support in headless_animation:
         - extension detection (.gif, .mp4, .webm; others -> .gif)
         - fail-fast RuntimeError when ffmpeg is unavailable
         - end-to-end save_views(..., 'mode.mp4'/'mode.webm', animation=...)
           with mocked ffmpeg verifies PNG frames, frames.txt, codec/flags,
           and temp-directory cleanup
        """
        assert _animation_ext('a.gif') == '.gif'
        assert _animation_ext('a.MP4') == '.mp4'
        assert _animation_ext('a.webm') == '.webm'
        assert _animation_ext('a.png') == '.gif'
        assert _animation_ext('a') == '.gif'

        gui = create_headless_gui(161, 121, default_settings=True)
        load_model(gui, STATIC_BDF, STATIC_OP2)
        idisp = find_case(gui, 'Displacement T_XYZ; Subcase 1')

        with mock.patch('pyNastran.gui.headless_animation._find_ffmpeg', return_value=None):
            with self.assertRaises(RuntimeError):
                _check_animation(gui, {'time': 1.0, 'fps': 4}, idisp, None, None,
                                 png_filename='out.mp4')
            with self.assertRaises(RuntimeError):
                _check_animation(gui, {'time': 1.0, 'fps': 4}, idisp, None, None,
                                 png_filename='out.webm')

        recorded = []

        def fake_run(cmd, capture_output=True, text=True, check=False):
            list_idx = cmd.index('-i') + 1
            with open(cmd[list_idx], 'r', encoding='utf-8') as f:
                list_text = f.read()
            out_path = cmd[-1]
            with open(out_path, 'wb') as f:
                f.write(b'fake-video-bytes')
            recorded.append((list(cmd), list_text))
            return mock.Mock(returncode=0, stderr='')

        with tempfile.TemporaryDirectory() as dirname:
            with mock.patch('pyNastran.gui.headless_animation._find_ffmpeg',
                            return_value='/usr/bin/ffmpeg'), \
                 mock.patch('pyNastran.gui.headless_animation.subprocess.run',
                            side_effect=fake_run):
                mp4 = os.path.join(dirname, 'disp.mp4')
                out_mp4 = save_views(gui, mp4, icase=idisp, quality='draft',
                                     animation={'time': 0.5, 'fps': 6, 'profile': '0 to scale'})
                assert out_mp4 == [mp4] and os.path.getsize(mp4) > 0

                webm = os.path.join(dirname, 'disp.webm')
                out_webm = save_views(gui, webm, icase=idisp, quality='draft',
                                      animation={'time': 0.5, 'fps': 6, 'profile': '0 to scale'})
                assert out_webm == [webm] and os.path.getsize(webm) > 0

        assert len(recorded) == 2
        mp4_cmd, mp4_list = recorded[0]
        assert 'libx264' in mp4_cmd and '+faststart' in mp4_cmd, mp4_cmd
        assert 'pad=ceil(iw/2)*2:ceil(ih/2)*2' in mp4_cmd, mp4_cmd
        assert mp4_list.count('duration ') >= 2, mp4_list

        webm_cmd, webm_list = recorded[1]
        assert 'libvpx-vp9' in webm_cmd and '-crf' in webm_cmd, webm_cmd
        assert webm_list.count('duration ') >= 2, webm_list

    def test_export_recipe_roundtrip(self) -> None:
        """
        GUI -> headless recipe export (export_recipe and gui.on_export_recipe):
         - captures model/results/format, size, camera, active case (portable
           string), legend settings, active group (as top-level "groups"),
           and clipping
         - exported recipe validates and runs end-to-end with run_recipe
        """
        gui = create_headless_gui(200, 150, default_settings=True)
        # no model loaded -> on_export_recipe fails cleanly
        assert gui.on_export_recipe('unused.json') is True

        load_model(gui, STATIC_BDF, STATIC_OP2)
        idisp = find_case(gui, 'Displacement T_XYZ; Subcase 1')
        gui.cycle_results_explicit(idisp, explicit=True, show_msg=False)
        gui.settings.set_lighting('flat', render=False)
        gui.clipping_obj.set_clip_planes(['x>0'], mode='cut', render=False, show_log=False)

        # activate a subset group
        subset_eids = gui.element_ids[:4]
        from pyNastran.gui.menus.groups_modify.groups_modify import Group
        gui.groups['subset'] = Group(
            'subset', element_str='1:4', elements_pound=len(gui.element_ids),
            node_str='', nodes_pound=len(gui.node_ids), editable=True)
        gui.groups['subset'].element_ids = subset_eids
        gui.group_active = 'subset'

        with tempfile.TemporaryDirectory() as dirname:
            recipe_path = os.path.join(dirname, 'exported.json')
            assert gui.on_export_recipe(recipe_path) is False
            assert os.path.exists(recipe_path)

            recipe, unused_dir = read_recipe(recipe_path)
            assert recipe['format'] == 'nastran'
            assert recipe['size'] == [200, 150]
            assert 'subset' in recipe['groups']
            assert recipe['groups']['subset']['element_ids'] == subset_eids.tolist()

            shot = recipe['shots'][0]
            assert shot['output'] == 'exported.png'
            assert isinstance(shot['icase'], str)
            assert shot['lighting'] == 'flat'
            assert shot['groups'] == ['subset']
            assert shot['clip'] == ['x>0']
            assert 'camera' in shot and 'position' in shot['camera']

            # round-trip: run the exported recipe!
            out_dir = os.path.join(dirname, 'out')
            written = run_recipe(recipe_path, output_dir=out_dir)
            assert len(written) == 1 and os.path.getsize(written[0]) > 0, written

    def test_element_material_ply_transforms(self) -> None:
        """
        Headless Element / Material / Ply / Global / Coord N transforms:
         - result_options accepts case-insensitive 'element', 'material', 'ply', 'global', int cid
         - probe_case and case_stats accept transform= and restore the result's active frame
         - recipe probe/stats queries support 'transform'
         - export_recipe captures a non-default transform in shot['result_options']
         - CLI --transform passes through to save_views
        """
        from pyNastran.gui.headless import cmd_line
        from pyNastran.gui.headless_cases import probe_case, case_stats
        from pyNastran.gui.headless_recipe import export_recipe

        gui = create_headless_gui(200, 150, default_settings=True)
        load_model(gui, STATIC_BDF, STATIC_OP2)

        iplate = find_case(gui, 'Plate Stress; Normal XX')
        icomp = find_case(gui, 'Stress 11; Composite Plate Stress 11')
        isolid = find_case(gui, 'Solid Stress; Normal XX')
        iforce = find_case(gui, 'Plate Force; Mxy')

        # 1. result_options case-insensitive frame matching
        assert result_options(gui, iplate, transform='element') == {'transform': 'Element'}
        assert result_options(gui, iplate, transform='material') == {'transform': 'Material'}
        assert result_options(gui, iplate, transform=0) == {'transform': 'Global'}
        assert result_options(gui, iforce, transform='material') == {'transform': 'Material'}
        assert result_options(gui, icomp, transform='ply') == {'transform': 'Ply'}
        assert result_options(gui, icomp, transform='material') == {'transform': 'Material'}
        assert result_options(gui, icomp, transform='element') == {'transform': 'Element'}
        assert result_options(gui, isolid, transform='material') == {'transform': 'Material'}
        assert result_options(gui, isolid, transform='element') == {'transform': 'Element'}

        # 2. probe_case & case_stats with transform= restore the original frame
        obj_c, (ic, rname_c) = gui.result_cases[icomp]
        assert obj_c.transform == 'Ply'
        stats_ply = case_stats(gui, icomp, transform='Ply')
        stats_mat = case_stats(gui, icomp, transform='Material')
        stats_elem = case_stats(gui, icomp, transform='Element')
        stats_c2 = case_stats(gui, icomp, transform=2)
        assert obj_c.transform == 'Ply'
        assert stats_ply['n'] == stats_mat['n'] == stats_elem['n'] == stats_c2['n'] > 0
        assert not np.isclose(stats_ply['mean'], stats_c2['mean'])

        eids_solid = np.array([stats_elem['max']['id']])
        rows_elem = probe_case(gui, icomp, element_ids=eids_solid, transform='Element')
        assert len(rows_elem) == 1 and rows_elem[0]['value'] is not None
        assert obj_c.transform == 'Ply'

        # Solid Element frame
        obj_s, (is_, rname_s) = gui.result_cases[isolid]
        assert obj_s.transform == 'Material'
        stats_s_mat = case_stats(gui, isolid, transform='Material')
        stats_s_elem = case_stats(gui, isolid, transform='Element')
        assert obj_s.transform == 'Material'
        assert stats_s_mat['n'] == stats_s_elem['n'] > 0

        # 3. export_recipe preserves a non-default transform
        gui.icase_fringe = icomp
        obj_c.set_sidebar_args(ic, rname_c, transform='Material')
        try:
            recipe_exp = export_recipe(gui)
            assert recipe_exp['shots'][0].get('result_options') == {'transform': 'Material'}
        finally:
            obj_c.set_sidebar_args(ic, rname_c, transform='Ply')

        # 4. recipe query with transform + CLI --transform
        with tempfile.TemporaryDirectory() as dirname:
            recipe = {
                'input': STATIC_BDF,
                'results': STATIC_OP2,
                'size': [200, 150],
                'queries': [
                    {'output': 'comp_mat.json',
                     'stats': {'icase': 'Stress 11; Composite Plate Stress 11',
                               'transform': 'Material'}},
                    {'output': 'plate_mat.json',
                     'probe': {'icase': 'Plate Stress; Normal XX',
                               'element_ids': [int(gui.element_ids[0])],
                               'transform': 'Material'}},
                ],
            }
            written = run_recipe(recipe, output_dir=dirname, gui=gui, load=False)
            assert len(written) == 2
            with open(os.path.join(dirname, 'comp_mat.json'), encoding='utf-8') as f:
                qstats = json.load(f)['stats']
            assert np.isclose(qstats['mean'], stats_mat['mean'])

            cli_png = os.path.join(dirname, 'cli_mat.png')
            out = cmd_line(['headless', STATIC_BDF, STATIC_OP2,
                            '--case', 'Stress 11; Composite Plate Stress 11',
                            '--transform', 'Material',
                            '--size', '200', '150', '-o', cli_png], quiet=True)
            assert out == [cli_png] and os.path.getsize(cli_png) > 0


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
