"""Unit tests for saving and loading pyNastranGUI state to/from .pynas (PyTables HDF5) files."""
from __future__ import annotations
import json
import os
import tempfile
import unittest

import numpy as np

import pyNastran
from pyNastran.utils import h5_tables
from pyNastran.gui.headless import create_headless_gui
from pyNastran.gui.gui_objects.pynas_io import write_pynas, load_pynas, PYNAS_SPEC_VERSION


def _decode_str(val) -> str:
    if isinstance(val, (bytes, np.bytes_)):
        return bytes(val).decode('utf-8')
    return str(val)


class _DummyUnsupportedModel:
    """Mimics a format model (e.g., Panair) that has no write_h5 method."""
    pass


class _DummyUnsupportedResult:
    """Mimics a result class that has no write_h5 method."""
    pass


class TestPynasIO(unittest.TestCase):
    def test_write_and_load_pynas_nastranv_bwb_saero(self):
        bdf_path = os.path.abspath(
            os.path.join(os.path.dirname(pyNastran.__file__), '..', 'models', 'bwb', 'bwb_saero.bdf')
        )
        self.assertTrue(os.path.exists(bdf_path), bdf_path)

        gui = create_headless_gui()
        gui.on_load_geometry(bdf_path, geometry_format='nastranv')

        # Documentary source files (no-op on load)
        gui.results_filenames = ['bwb_saero.op2', 'results.csv']

        # Save named camera views (including one with '/')
        gui.camera_obj.save_camera('iso', show_log=False)
        gui.camera_obj.save_camera('top/side', show_log=False)
        cam_before = gui.camera_obj.get_camera_data()

        # Configure clipping
        gui.clipping_obj.set_clip_planes(['x>500'], mode='cut')

        # Customize a group's display properties
        custom_gname = 'PID 1 PCOMP'
        gui.groups[custom_gname].set_display(
            is_visible=True, color=(0.2, 0.4, 0.8), opacity=0.75, representation='wire'
        )

        with tempfile.TemporaryDirectory() as tmpdir:
            out_no_ext = os.path.join(tmpdir, 'bwb_session')
            written = gui.on_save_pynas(out_no_ext)
            self.assertTrue(written.endswith('.pynas'), written)
            self.assertTrue(os.path.exists(written))
            self.assertEqual(gui.pynas_filename, written)

            # Second Save with no argument overwrites gui.pynas_filename
            written2 = gui.on_save_pynas()
            self.assertEqual(written2, written)

            # --- Verify HDF5 schema ---
            with h5_tables.File(written, 'r') as h5:
                self.assertEqual(_decode_str(h5.attrs['version']), PYNAS_SPEC_VERSION)
                self.assertEqual(_decode_str(h5.attrs['format']), 'nastranv')
                self.assertIn('pynastran_version', h5.attrs)
                self.assertNotIn('preferences', h5)

                # Documentary files list
                self.assertIn('files', h5)
                self.assertEqual(_decode_str(h5['files/0'][()]), bdf_path)
                self.assertEqual(_decode_str(h5['files/1'][()]), 'bwb_saero.op2')
                self.assertEqual(_decode_str(h5['files/2'][()]), 'results.csv')

                # Cameras
                self.assertEqual(h5['cameras/current/position'][()].shape, (3,))
                saved = h5['cameras/saved']
                self.assertEqual(json.loads(_decode_str(saved.attrs['order'])), ['iso', 'top/side'])
                self.assertEqual(_decode_str(saved['0'].attrs['name']), 'iso')
                self.assertEqual(_decode_str(saved['1'].attrs['name']), 'top/side')

                # Main actor (index 0)
                actors = h5['actors']
                main = actors['0']
                self.assertEqual(_decode_str(main.attrs['name']), 'main')
                self.assertTrue(bool(main.attrs['is_main']))
                self.assertEqual(int(main.attrs['ifile']), 0)

                # Main model written via native bdfv Writer.write_h5 (NASTRAN/INPUT)
                self.assertIn('model', main)
                self.assertEqual(_decode_str(main['model'].attrs['class_obj']), 'BDFv')
                self.assertIn('NASTRAN', main['model'])
                self.assertIn('INPUT', main['model/NASTRAN'])

                # Points, cells, ids
                self.assertEqual(main['points/xyz'][()].shape, (10135, 3))
                self.assertEqual(len(main['cells/cell_types'][()]), 9424)
                self.assertEqual(len(main['node_ids'][()]), 10135)
                self.assertEqual(len(main['element_ids'][()]), 9424)

                # Results
                res = main['results']
                self.assertEqual(len(list(res['cases'].keys())), len(gui.result_cases))
                class_objs = {
                    _decode_str(res['objects'][oid].attrs['class_obj'])
                    for oid in res['objects'].keys()
                }
                self.assertIn('GuiResult', class_objs)
                self.assertIn('NormalResult', class_objs)

                # Secondary actors
                actor_names = {
                    _decode_str(actors[k].attrs['name'])
                    for k in actors.keys()
                    if k != '0'
                }
                self.assertIn('All SPCs id=100', actor_names)
                self.assertIn('caero', actor_names)
                self.assertIn('plotel', actor_names)

            # --- Round-trip load into a fresh GUI ---
            gui2 = create_headless_gui()
            loaded = gui2.on_load_pynas(written)
            self.assertEqual(loaded, written)
            self.assertEqual(gui2.pynas_filename, written)
            self.assertEqual(gui2.format, 'nastranv')

            # Model restored via native bdfv load_h5
            self.assertIn('main', gui2.load_actions.model_objs)
            m2 = gui2.load_actions.model_objs['main'].model
            self.assertEqual(len(m2.grid), 10135)
            self.assertEqual(len(m2.cquad4), 9236)
            self.assertEqual(len(m2.ctria3), 136)
            self.assertEqual(len(m2.cbar), 52)
            self.assertEqual(len(m2.pcomp), 63)
            self.assertEqual(len(m2.mat1), 4)

            # Grid, points, cells, IDs
            self.assertEqual(gui2.nnodes, 10135)
            self.assertEqual(gui2.nelements, 9424)
            self.assertEqual(gui2.grid.GetNumberOfPoints(), 10135)
            self.assertEqual(gui2.grid.GetNumberOfCells(), 9424)
            self.assertTrue(np.array_equal(gui2.node_ids, gui.node_ids))
            self.assertTrue(np.array_equal(gui2.element_ids, gui.element_ids))

            # Results restored with matching data
            self.assertEqual(len(gui2.result_cases), len(gui.result_cases))
            obj1, (i1, r1) = gui.result_cases[0]
            obj2, (i2, r2) = gui2.result_cases[0]
            self.assertEqual(type(obj1), type(obj2))
            self.assertEqual((i1, r1), (i2, r2))
            self.assertTrue(np.allclose(obj1.scalar, obj2.scalar, equal_nan=True))

            # Secondary actors restored
            self.assertEqual(set(gui2.alt_grids.keys()), set(gui.alt_grids.keys()))

            # Groups & display properties restored
            self.assertEqual(set(gui2.groups.keys()), set(gui.groups.keys()))
            self.assertEqual(gui2.group_active, gui.group_active)
            g2 = gui2.groups[custom_gname]
            self.assertTrue(g2.is_visible)
            self.assertAlmostEqual(g2.opacity, 0.75)
            self.assertEqual(g2.representation, 'wire')
            self.assertTrue(np.allclose(g2.color, (0.2, 0.4, 0.8)))

            # Cameras restored
            self.assertEqual(list(gui2.camera_obj.cameras.keys()), ['iso', 'top/side'])
            cam_after = gui2.camera_obj.get_camera_data()
            self.assertTrue(np.allclose(cam_after['position'], cam_before['position']))
            self.assertTrue(np.allclose(cam_after['focal_point'], cam_before['focal_point']))

            # Clipping restored
            self.assertEqual(gui2.clipping_obj.clips, ['x>500'])

    def test_write_pynas_warnings_on_unsupported_classes(self):
        bdf_path = os.path.abspath(
            os.path.join(os.path.dirname(pyNastran.__file__), '..', 'models', 'bwb', 'bwb_saero.bdf')
        )
        gui = create_headless_gui()
        gui.on_load_geometry(bdf_path, geometry_format='nastranv')

        gui.load_actions.model_objs['main'] = _DummyUnsupportedModel()
        next_icase = max(gui.result_cases.keys()) + 1
        gui.result_cases[next_icase] = (_DummyUnsupportedResult(), (0, 'dummy'))

        alt_name = next(iter(gui.alt_grids.keys()))
        gui.follower_nodes[alt_name] = [1, 2, 3]
        gui.follower_functions[alt_name] = lambda *args: None

        with tempfile.TemporaryDirectory() as tmpdir:
            out_path = os.path.join(tmpdir, 'warn_test.pynas')
            warnings_out = write_pynas(gui, out_path)
            self.assertTrue(os.path.exists(out_path))

            joined = '\n'.join(warnings_out)
            self.assertIn('_DummyUnsupportedModel', joined)
            self.assertIn('_DummyUnsupportedResult', joined)
            self.assertIn('not importable', joined)

            with h5_tables.File(out_path, 'r') as h5:
                self.assertNotIn('model', h5['actors/0'])
                self.assertNotIn(str(next_icase), h5['actors/0/results/cases'])

    def test_load_pynas_warnings_on_unsupported_classes(self):
        bdf_path = os.path.abspath(
            os.path.join(os.path.dirname(pyNastran.__file__), '..', 'models', 'bwb', 'bwb_saero.bdf')
        )
        gui = create_headless_gui()
        gui.on_load_geometry(bdf_path, geometry_format='nastranv')

        with tempfile.TemporaryDirectory() as tmpdir:
            out_path = os.path.join(tmpdir, 'load_warn.pynas')
            write_pynas(gui, out_path)

            # Mutate the file to include an unsupported format and an unknown result class
            with h5_tables.File(out_path, 'r+') as h5:
                h5.attrs['format'] = 'panair'
                bad_obj = h5['actors/0/results/objects'].create_group('999')
                bad_obj.attrs['class_obj'] = 'FutureStressObject'
                bad_obj.attrs['version'] = '1.0'
                bad_case = h5['actors/0/results/cases'].create_group('999')
                bad_case.attrs['obj_id'] = 999
                bad_case.attrs['i'] = 0
                bad_case.attrs['resname'] = json.dumps('future')

            gui2 = create_headless_gui()
            warnings_out = load_pynas(gui2, out_path)
            joined = '\n'.join(warnings_out)
            self.assertIn('no load_h5 method', joined)
            self.assertIn('FutureStressObject', joined)
            # Valid cases still loaded cleanly
            self.assertEqual(len(gui2.result_cases), len(gui.result_cases))
            self.assertNotIn(999, gui2.result_cases)

    def test_bdfv_optional_ifile_comments_and_file_mapper(self):
        import tables
        bdf_path = os.path.abspath(
            os.path.join(os.path.dirname(pyNastran.__file__), '..', 'models', 'bwb', 'bwb_saero.bdf')
        )
        gui = create_headless_gui()
        gui.on_load_geometry(bdf_path, geometry_format='nastranv')
        m1 = gui.load_actions.model_objs['main'].model

        # Add a synthetic include filename, non-zero ifile, and comments
        m1.active_filenames = [bdf_path, 'wing_include.bdf']
        nid0 = int(m1.grid.node_id[0])
        eid0 = int(m1.cquad4.element_id[0])
        m1.grid.ifile[0] = 1
        m1.grid.comment[nid0] = '$ root grid comment\n'
        m1.cquad4.ifile[0] = 1
        m1.cquad4.comment[eid0] = '$ wing skin quad\n'

        with tempfile.TemporaryDirectory() as tmpdir:
            # 1) Default BDFv.write_h5 omits FILES, IFILE, and COMMENT
            default_h5 = os.path.join(tmpdir, 'default.h5')
            m1.write_h5(default_h5)
            with tables.open_file(default_h5, 'r') as h5:
                input_grp = h5.get_node('/NASTRAN/INPUT')
                self.assertNotIn('FILES', input_grp)
                grid_cols = h5.get_node('/NASTRAN/INPUT/NODE/GRID').colnames
                self.assertNotIn('IFILE', grid_cols)
                self.assertNotIn('COMMENT', grid_cols)

            # 2) GUI .pynas write enables write_ifile=True and write_comments=True
            pynas_path = os.path.join(tmpdir, 'with_meta.pynas')
            gui.on_save_pynas(pynas_path)

            with tables.open_file(pynas_path, 'r') as h5:
                input_grp = h5.get_node('/actors/0/model/NASTRAN/INPUT')
                self.assertIn('FILES', input_grp)
                grid_cols = h5.get_node('/actors/0/model/NASTRAN/INPUT/NODE/GRID').colnames
                self.assertIn('IFILE', grid_cols)
                self.assertIn('COMMENT', grid_cols)

            # 3) Round-trip load restores active_filenames, ifile, and comments
            gui2 = create_headless_gui()
            gui2.on_load_pynas(pynas_path)
            m2 = gui2.load_actions.model_objs['main'].model
            self.assertEqual(m2.active_filenames, [bdf_path, 'wing_include.bdf'])
            self.assertEqual(int(m2.grid.ifile[0]), 1)
            self.assertEqual(m2.grid.comment.get(nid0), '$ root grid comment\n')
            self.assertEqual(int(m2.cquad4.ifile[0]), 1)
            self.assertEqual(m2.cquad4.comment.get(eid0), '$ wing skin quad\n')

    def test_write_and_load_pynas_fluent(self):
        from pyNastran.converters.fluent.fluent import Fluent

        node_id = np.array([1, 2, 3, 4, 5], dtype='int32')
        xyz = np.array([
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [2.0, 0.5, 0.0],
        ], dtype='float64')
        # [eid, region, n1, n2, n3, n4] and [eid, region, n1, n2, n3]
        quads = np.array([[10, 1, 1, 2, 3, 4]], dtype='int32')
        tris = np.array([[20, 2, 2, 5, 3]], dtype='int32')
        result_element_id = np.array([10, 20], dtype='int32')
        titles = np.array(['ShellID', 'Pressure', 'Zone'])
        quad_results = np.array([[101.5, 1.0]], dtype='float64')
        tri_results = np.array([[99.25, 2.0]], dtype='float64')

        fluent_model = Fluent.from_data(
            node_id, xyz, tris, quads, result_element_id, titles,
            quad_results, tri_results, auto_read_write_h5=False, debug=False,
        )
        fluent_model.result_labels = {'Zone': {1: 'wing', 2: 'body'}}

        gui = create_headless_gui()
        gui.on_load_geometry(fluent_model, geometry_format='fluent')

        with tempfile.TemporaryDirectory() as tmpdir:
            pynas_path = os.path.join(tmpdir, 'fluent_session.pynas')
            warnings_out = write_pynas(gui, pynas_path)
            self.assertEqual(warnings_out, [])

            with h5_tables.File(pynas_path, 'r') as h5:
                self.assertEqual(_decode_str(h5.attrs['format']), 'fluent')
                self.assertEqual(_decode_str(h5['actors/0/model'].attrs['class_obj']), 'Fluent')

            gui2 = create_headless_gui()
            load_warnings = load_pynas(gui2, pynas_path)
            self.assertEqual(load_warnings, [])
            self.assertEqual(gui2.format, 'fluent')
            self.assertIn('main', gui2.load_actions.model_objs)
            m2 = gui2.load_actions.model_objs['main'].model
            self.assertTrue(np.array_equal(m2.node_id, node_id))
            self.assertTrue(np.allclose(m2.xyz, xyz))
            self.assertTrue(np.array_equal(m2.quads, quads))
            self.assertTrue(np.array_equal(m2.tris, tris))
            self.assertTrue(np.allclose(m2.results, fluent_model.results))
            self.assertEqual(m2.result_labels, {'Zone': {1: 'wing', 2: 'body'}})
            self.assertEqual(gui2.nnodes, 5)
            self.assertEqual(gui2.nelements, 2)
            self.assertEqual(len(gui2.result_cases), len(gui.result_cases))

    def test_write_and_load_pynas_nastran_bdf_via_bdfv(self):
        bdf_path = os.path.abspath(
            os.path.join(os.path.dirname(pyNastran.__file__), '..', 'models', 'bwb', 'bwb_saero.bdf')
        )
        gui = create_headless_gui(default_settings=True)
        gui.on_load_geometry(bdf_path, geometry_format='nastran')

        with tempfile.TemporaryDirectory() as tmpdir:
            pynas_path = os.path.join(tmpdir, 'nastran_classic.pynas')
            gui.on_save_pynas(pynas_path)

            gui2 = create_headless_gui(default_settings=True)
            gui2.on_load_pynas(pynas_path)
            self.assertEqual(gui2.format, 'nastran')
            self.assertIsNotNone(gui2.model)
            self.assertEqual(len(gui2.model.nodes), 10135)
            self.assertEqual(len(gui2.model.elements), 9424)
            self.assertEqual(gui2.nnodes, 10135)
            self.assertEqual(gui2.nelements, 9424)
            self.assertEqual(len(gui2.result_cases), len(gui.result_cases))

    def test_write_and_load_pynas_op2_real_and_nastran_format(self):
        models_dir = os.path.abspath(os.path.join(os.path.dirname(pyNastran.__file__), '..', 'models'))
        bdf_path = os.path.join(models_dir, 'bwb', 'bwb_saero.bdf')
        op2_path = os.path.join(models_dir, 'bwb', 'bwb_saero.op2')

        gui = create_headless_gui()
        gui.on_load_geometry(bdf_path, geometry_format='nastranv')
        gui.on_load_results(op2_path)
        m1 = gui.load_actions.model_objs['main'].model
        m1._nastran_format = 'nx'

        with tempfile.TemporaryDirectory() as tmpdir:
            pynas_path = os.path.join(tmpdir, 'bwb_op2.pynas')
            w_warns = write_pynas(gui, pynas_path)
            self.assertEqual(w_warns, [])

            gui2 = create_headless_gui()
            l_warns = load_pynas(gui2, pynas_path, plot=True)
            self.assertEqual(l_warns, [])
            self.assertEqual(len(gui2.result_cases), len(gui.result_cases))

            # nastran_format preserved via GUI write_h5/load_h5
            m2 = gui2.load_actions.model_objs['main'].model
            self.assertEqual(m2._nastran_format, 'nx')

            # Verify every result case class, key, and fringe array matches
            seen_classes = set()
            for icase, (o1, (i1, r1)) in gui.result_cases.items():
                o2, (i2, r2) = gui2.result_cases[icase]
                self.assertIs(type(o1), type(o2))
                self.assertEqual((i1, r1), (i2, r2))
                seen_classes.add(type(o2).__name__)
                f1 = o1.get_fringe_result(i1, r1)
                f2 = o2.get_fringe_result(i2, r2)
                if f1 is not None:
                    with np.errstate(under='ignore'):
                        self.assertTrue(np.allclose(f1, f2, equal_nan=True))
                # Parent coords / geometry wired back on reload
                if hasattr(o2, 'coords'):
                    self.assertIn(0, o2.coords)

            for expected in ('DisplacementResultsGui', 'ForceResultsGui', 'GridPointForceResult',
                             'CompositeStrainStressResultsGui', 'SimpleTableResults',
                             'PlateForceTableResults'):
                self.assertIn(expected, seen_classes)

    def test_write_and_load_pynas_op2_complex_results(self):
        models_dir = os.path.abspath(os.path.join(os.path.dirname(pyNastran.__file__), '..', 'models'))
        bdf_path = os.path.join(models_dir, 'elements', 'freq_elements2.bdf')
        op2_path = os.path.join(models_dir, 'elements', 'freq_elements2.op2')

        gui = create_headless_gui()
        gui.on_load_geometry(bdf_path, geometry_format='nastranv')
        gui.on_load_results(op2_path)

        complex_icases = [
            ic for ic, (o, _) in gui.result_cases.items()
            if getattr(o, 'is_complex', False)
        ]
        self.assertGreater(len(complex_icases), 0)

        # Customize a non-zero phase on one complex case per class
        phased_icases = {}
        for ic in complex_icases:
            obj, (i, r) = gui.result_cases[ic]
            cname = type(obj).__name__
            if cname not in phased_icases:
                obj.set_phase(i, r, 45.0)
                phased_icases[cname] = ic

        with tempfile.TemporaryDirectory() as tmpdir:
            pynas_path = os.path.join(tmpdir, 'freq_complex.pynas')
            w_warns = write_pynas(gui, pynas_path)
            self.assertEqual(w_warns, [])

            gui2 = create_headless_gui()
            l_warns = load_pynas(gui2, pynas_path, plot=True)
            self.assertEqual(l_warns, [])
            self.assertEqual(len(gui2.result_cases), len(gui.result_cases))

            for expected in ('DisplacementResultsGui', 'ForceResultsGui', 'LayeredTableResults',
                             'SimpleTableResults', 'PlateForceTableResults'):
                self.assertIn(expected, phased_icases)

            # Phase preserved on every complex result class
            for cname, ic in phased_icases.items():
                o2, (i2, r2) = gui2.result_cases[ic]
                self.assertTrue(o2.is_complex, cname)
                self.assertAlmostEqual(o2.get_phase(i2, r2), 45.0, msg=cname)

            for icase in complex_icases:
                o1, (i1, r1) = gui.result_cases[icase]
                o2, (i2, r2) = gui2.result_cases[icase]
                self.assertIs(type(o1), type(o2))
                self.assertTrue(o2.is_complex)
                f1 = o1.get_fringe_result(i1, r1)
                f2 = o2.get_fringe_result(i2, r2)
                self.assertTrue(np.allclose(f1, f2, equal_nan=True))
                if type(o1).__name__ in ('DisplacementResults', 'ForceResults',
                                         'DisplacementResultsGui', 'ForceResultsGui'):
                    _, v1 = o1.get_vector_result(i1, r1)
                    _, v2 = o2.get_vector_result(i2, r2)
                    self.assertTrue(np.allclose(v1, v2, equal_nan=True))

            # Activating complex cases in reloaded GUI succeeds
            for ic in phased_icases.values():
                gui2.cycle_results_explicit(ic, explicit=True)

    def test_write_and_load_pynas_op2_plate_solid_energy(self):
        models_dir = os.path.abspath(os.path.join(os.path.dirname(pyNastran.__file__), '..', 'models'))
        bdf_path = os.path.join(models_dir, 'elements', 'static_elements.bdf')
        op2_path = os.path.join(models_dir, 'elements', 'static_elements.op2')

        gui = create_headless_gui()
        gui.on_load_geometry(bdf_path, geometry_format='nastranv')
        gui.on_load_results(op2_path)

        with tempfile.TemporaryDirectory() as tmpdir:
            pynas_path = os.path.join(tmpdir, 'static_elements.pynas')
            self.assertEqual(write_pynas(gui, pynas_path), [])

            gui2 = create_headless_gui()
            self.assertEqual(load_pynas(gui2, pynas_path, plot=True), [])
            self.assertEqual(len(gui2.result_cases), len(gui.result_cases))

            seen_classes = set()
            for icase, (o1, (i1, r1)) in gui.result_cases.items():
                o2, (i2, r2) = gui2.result_cases[icase]
                self.assertIs(type(o1), type(o2))
                seen_classes.add(type(o2).__name__)
                f1 = o1.get_fringe_result(i1, r1)
                f2 = o2.get_fringe_result(i2, r2)
                if f1 is not None:
                    with np.errstate(under='ignore'):
                        self.assertTrue(np.allclose(f1, f2, equal_nan=True))

            for expected in ('PlateStrainStressResultsGui', 'SolidStrainStressResultsGui',
                             'CentroidalNodalGuiResult'):
                self.assertIn(expected, seen_classes)

    def test_pynas_recent_cli_drag_drop_and_load_menu(self):
        from unittest import mock
        from qtpy.QtCore import QMimeData, QUrl
        from pyNastran.gui.arg_handling import (
            determine_format, determine_input_output_formats, get_inputs)

        models_dir = os.path.abspath(os.path.join(os.path.dirname(pyNastran.__file__), '..', 'models'))
        bdf_path = os.path.join(models_dir, 'elements', 'static_elements.bdf')

        gui = create_headless_gui(default_settings=True)
        gui.on_load_geometry(bdf_path, geometry_format='nastranv')

        with tempfile.TemporaryDirectory() as tmpdir:
            # 1) Save & SaveAs add .pynas to File -> Recent menu
            pynas1 = os.path.join(tmpdir, 'first.pynas')
            pynas2 = os.path.join(tmpdir, 'second.pynas')
            gui.on_save_pynas(pynas1)
            self.assertEqual(gui.settings.recent_files[0], (os.path.abspath(pynas1).lower() if os.name == 'nt' else os.path.abspath(pynas1), 'pynas'))
            self.assertEqual(gui.actions['file1'].text(), gui.settings.recent_files[0][0])

            gui.on_save_pynas_as(pynas2)
            expected2 = os.path.abspath(pynas2).lower() if os.name == 'nt' else os.path.abspath(pynas2)
            self.assertEqual(gui.settings.recent_files[0], (expected2, 'pynas'))
            self.assertEqual(gui.actions['file1'].text(), expected2)

            # 2) Triggering File -> Recent action loads the .pynas
            gui.pynas_filename = None
            gui.actions['file1'].trigger()
            self.assertEqual(os.path.normcase(gui.pynas_filename), os.path.normcase(pynas2))
            self.assertGreater(gui.nnodes, 0)

            # 3) CLI parsing recognizes .pynas
            self.assertEqual(determine_format(pynas2), 'pynas')
            self.assertEqual(
                determine_input_output_formats(gui.log, [pynas2], allowed_formats=gui.fmt_order),
                ['pynas'])
            inputs = get_inputs(argv=['pyNastranGUI', pynas2])
            self.assertEqual(inputs['format'], ['pynas'])
            self.assertEqual(inputs['input'], [pynas2])

            # Loading .pynas via startup inputs preserves saved camera
            cam = gui.rend.GetActiveCamera()
            saved_pos = (12.0, 34.0, 56.0)
            cam.SetPosition(*saved_pos)
            gui.on_save_pynas(pynas2)

            gui_cli = create_headless_gui(default_settings=True)
            gui_cli.load_batch_inputs({
                'format': ['pynas'],
                'input': [pynas2],
                'output': [],
                'geomscript': None,
                'postscript': None,
                'user_points': None,
                'user_geom': None,
            })
            self.assertEqual(os.path.normcase(gui_cli.pynas_filename), os.path.normcase(pynas2))
            self.assertTrue(np.allclose(gui_cli.rend.GetActiveCamera().GetPosition(), saved_pos, atol=1e-6))

            # 4) Drag-and-drop loads .pynas
            gui_drop = create_headless_gui(default_settings=True)
            mime = QMimeData()
            mime.setUrls([QUrl.fromLocalFile(pynas1)])
            fake_event = mock.Mock()
            fake_event.mimeData.return_value = mime
            gui_drop.dropEvent(fake_event)
            self.assertEqual(os.path.normcase(gui_drop.pynas_filename), os.path.normcase(pynas1))
            self.assertGreater(gui_drop.nnodes, 0)

            # 5) Load Geometry menu includes .pynas wildcard and loads .pynas
            gui_load = create_headless_gui(default_settings=True)
            seen_wildcards = []
            def fake_dialog(wildcard, title):
                seen_wildcards.append(wildcard)
                return 'pyNastranGUI Session (*.pynas)', pynas1
            with mock.patch.object(gui_load.load_actions, 'create_load_file_dialog', side_effect=fake_dialog):
                is_failed = gui_load.on_load_geometry()
            self.assertFalse(is_failed)
            self.assertIn('pyNastranGUI Session (*.pynas)', seen_wildcards[0])
            self.assertEqual(os.path.normcase(gui_load.pynas_filename), os.path.normcase(pynas1))
            self.assertGreater(gui_load.nnodes, 0)

    def test_recent_reload_fits_camera_and_single_r_zoom(self):
        models_dir = os.path.abspath(os.path.join(os.path.dirname(pyNastran.__file__), '..', 'models'))
        bdf_path = os.path.join(models_dir, 'elements', 'static_elements.bdf')

        gui = create_headless_gui(default_settings=True)
        gui.on_load_geometry(bdf_path, geometry_format='nastranv')

        # Coordinate axes must not inflate ResetCamera bounds
        self.assertGreater(len(gui.axes), 0)
        for axes in gui.axes.values():
            self.assertFalse(axes.GetUseBounds())

        # Record fitted camera distance / parallel scale
        cam = gui.rend.GetActiveCamera()
        gui.rend.ResetCamera()
        gui.vtk_interactor.Render()
        fitted_dist = cam.GetDistance()
        fitted_scale = cam.GetParallelScale()

        # Zoom way out so screen-scaled axes become huge, then press 'r' once
        cam.Zoom(0.01)
        gui.vtk_interactor.Render()
        if cam.GetParallelProjection():
            self.assertGreater(cam.GetParallelScale(), fitted_scale * 10.0)
        else:
            self.assertGreater(cam.GetDistance(), fitted_dist * 10.0)

        gui.rend.ResetCamera()
        gui.vtk_interactor.Render()
        dist_after_one = cam.GetDistance()
        scale_after_one = cam.GetParallelScale()
        self.assertAlmostEqual(dist_after_one, fitted_dist, delta=fitted_dist * 1e-4)
        self.assertAlmostEqual(scale_after_one, fitted_scale, delta=fitted_scale * 1e-4)

        # Zoom way out again and reload via File -> Recent -> should fit immediately
        cam.Zoom(0.01)
        gui.vtk_interactor.Render()
        gui.actions['file1'].trigger()
        self.assertAlmostEqual(cam.GetDistance(), fitted_dist, delta=fitted_dist * 1e-4)
        self.assertAlmostEqual(cam.GetParallelScale(), fitted_scale, delta=fitted_scale * 1e-4)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
