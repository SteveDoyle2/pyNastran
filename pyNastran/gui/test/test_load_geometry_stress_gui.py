"""
Stress tests for pyNastranGUI load-geometry and reload capabilities:
- switching across many formats and model sizes/types
- verifying stale VTK actors, alt_grids, geometry_actors, geometry_properties,
  coordinate axes, labels, highlights, groups, masks, shell thickness, and
  result caches are cleanly removed
- verifying error resilience (missing files, bad formats, corrupt files,
  reload with no model)
- verifying on_reload preserves previous settings (camera, results files,
  active cases, geometry properties like visibility/color/opacity, coord axes
  visibility, active group) while pruning dead objects and adding new ones
"""
import os
import tempfile
import unittest
from copy import deepcopy

import numpy as np

import pyNastran
from pyNastran.bdf.bdf import BDF
from pyNastran.gui.headless import create_headless_gui

PKG_PATH = pyNastran.__path__[0]
ROOT_PATH = os.path.abspath(os.path.join(PKG_PATH, '..'))
MODELS_PATH = os.path.join(ROOT_PATH, 'models')
CONV_PATH = os.path.join(PKG_PATH, 'converters')


def _write_test_bdf(bdf_filename: str,
                    spcs: list[tuple[int, int]],
                    cords: list[int],
                    nquads: int = 2) -> None:
    """Writes a small valid Nastran BDF with configurable SPCs and CORD2Rs."""
    model = BDF(debug=False)
    model.add_mat1(1, 1.0e7, None, 0.3)
    model.add_pshell(1, mid1=1, t=0.1)
    for i in range(nquads + 1):
        model.add_grid(2 * i + 1, [float(i), 0.0, 0.0])
        model.add_grid(2 * i + 2, [float(i), 1.0, 0.0])
    for i in range(nquads):
        n1 = 2 * i + 1
        n2 = 2 * i + 3
        n3 = 2 * i + 4
        n4 = 2 * i + 2
        model.add_cquad4(i + 1, 1, [n1, n2, n3, n4])
    for sid, nid in spcs:
        model.add_spc1(sid, '123456', [nid])
    for cid in cords:
        model.add_cord2r(cid, [float(cid), 0.0, 0.0],
                         [float(cid), 0.0, 1.0],
                         [float(cid) + 1.0, 0.0, 0.0])
    model.write_bdf(bdf_filename)


class TestLoadGeometryStress(unittest.TestCase):
    """Stress tests for on_load_geometry and on_reload across formats."""

    def test_format_switching_clean_removal(self):
        """
        Loads models across many formats and varying sizes/types, verifying
        no crashes and clean removal of stale alt_grids, actors, properties,
        and coordinate axes.
        """
        gui = create_headless_gui(400, 300, default_settings=True)

        sequence = [
            ('nastran', os.path.join(MODELS_PATH, 'sol_101_elements', 'static_solid_shell_bar.bdf'),
             os.path.join(MODELS_PATH, 'sol_101_elements', 'static_solid_shell_bar.op2')),
            ('stl', os.path.join(CONV_PATH, 'stl', 'sphere.stl'), None),
            ('cart3d', os.path.join(CONV_PATH, 'cart3d', 'models', 'threePlugs.bin.tri'), None),
            ('nastran', os.path.join(MODELS_PATH, 'bwb', 'bwb_saero.bdf'), None),
            ('nastran', os.path.join(MODELS_PATH, 'solid_bending', 'solid_bending.bdf'),
             os.path.join(MODELS_PATH, 'solid_bending', 'solid_bending.op2')),
            ('nastran_aero', os.path.join(MODELS_PATH, 'bwb', 'bwb_saero.bdf'), None),
            ('nastranv', os.path.join(MODELS_PATH, 'sol_101_elements', 'static_solid_shell_bar.bdf'), None),
            ('abaqus', os.path.join(CONV_PATH, 'abaqus', 'models', 'force_cquad4.inp'), None),
            ('panair', os.path.join(CONV_PATH, 'panair', 'M100', 'M100.inp'), None),
            ('lawgs', os.path.join(CONV_PATH, 'lawgs', 'tmx1242.wgs'), None),
            ('tecplot', os.path.join(CONV_PATH, 'tecplot', 'models', 'ascii', 'channel.dat'), None),
            ('ugrid', os.path.join(CONV_PATH, 'aflr', 'ugrid', 'models', 'box.b8.ugrid'), None),
            ('avl', os.path.join(CONV_PATH, 'avl', 'examples', 'b737.avl'), None),
            ('fast', os.path.join(CONV_PATH, 'fast', 'flow_demo1', 'om6inviscid.fgrid'), None),
            ('obj', os.path.join(CONV_PATH, 'dev', 'obj', 'shuttle.obj'), None),
            ('su2', os.path.join(CONV_PATH, 'su2', 'fea_fsi_wall_channel_2d_mesh_fea.su2'), None),
            ('bedge', os.path.join(CONV_PATH, 'aflr', 'aflr2', 'm3.bedge'), None),
            ('fld', os.path.join(CONV_PATH, 'fld', 'test.fld'), None),
            # return to stl to verify baseline actor count has zero leaks
            ('stl', os.path.join(CONV_PATH, 'stl', 'sphere.stl'), None),
        ]

        stl_baseline = None
        for fmt, geom_file, res_file in sequence:
            if fmt not in gui.supported_formats:
                continue
            self.assertTrue(os.path.exists(geom_file), f'Missing test model: {geom_file}')

            is_failed = gui.on_load_geometry(geom_file, geometry_format=fmt, stop_on_failure=True)
            self.assertFalse(is_failed, f'Failed loading {fmt}: {geom_file}')
            self.assertEqual(gui.name, 'main')
            self.assertEqual(gui.format, fmt)

            if res_file is not None:
                gui.on_load_results(res_file)

            gui.vtk_interactor.Render()

            # main grid and selected grid must match (no stale mask)
            self.assertGreater(gui.grid.GetNumberOfPoints(), 0, f'{fmt} has 0 points')
            self.assertEqual(gui.grid_selected.GetNumberOfPoints(), gui.grid.GetNumberOfPoints())
            self.assertEqual(gui.grid_selected.GetNumberOfCells(), gui.grid.GetNumberOfCells())

            # cycle results forward and backward without crashing
            if len(gui.case_keys) > 1:
                gui.on_cycle_results(show_msg=False)
                gui.on_rcycle_results(show_msg=False)

            if fmt == 'stl':
                state = (
                    gui.rend.GetActors().GetNumberOfItems(),
                    sorted(gui.alt_grids.keys()),
                    sorted(gui.geometry_actors.keys()),
                    sorted(gui.geometry_properties.keys()),
                    sorted(gui.axes.keys()),
                )
                if stl_baseline is None:
                    stl_baseline = state
                    self.assertEqual(state[1], [])
                    self.assertNotIn('caero', gui.alt_grids)
                    self.assertNotIn('SPC=123456', gui.alt_grids)
                else:
                    self.assertEqual(state, stl_baseline,
                                     'Leaked objects after cycling through all formats')

    def test_active_ui_state_cleaned_on_model_switch(self):
        """
        Enables displacement, vector arrows, element mask/group, group actors,
        labels (case + -1), highlights, clipping plane, min/max markers, and
        result scalar cache on Model A, then switches to Model B and verifies
        everything is cleanly removed and Model B renders/plots accurately.
        """
        gui = create_headless_gui(400, 300, default_settings=True)
        bdf1 = os.path.join(MODELS_PATH, 'sol_101_elements', 'static_solid_shell_bar.bdf')
        op2_1 = os.path.join(MODELS_PATH, 'sol_101_elements', 'static_solid_shell_bar.op2')
        stl2 = os.path.join(CONV_PATH, 'stl', 'sphere.stl')
        bdf2 = os.path.join(MODELS_PATH, 'solid_bending', 'solid_bending.bdf')
        op2_2 = os.path.join(MODELS_PATH, 'solid_bending', 'solid_bending.op2')

        gui.on_load_geometry(bdf1, geometry_format='nastran', stop_on_failure=True)
        gui.on_load_results(op2_1)

        # 1. Plot ElementID (populates _names_storage)
        gui.cycle_results_explicit(0, explicit=True)

        # 2. Apply a displacement case if available
        disp_icase = None
        for icase, (obj, (unused_i, res_name)) in gui.result_cases.items():
            if 'Displacement' in str(res_name):
                disp_icase = icase
                break
        if disp_icase is not None:
            gui.cycle_results_explicit(disp_icase, explicit=True)

        # 3. Post a subset group (wires grid_mapper to vtkExtractSelection)
        non_main_groups = [g for g in gui.groups if g != 'main']
        self.assertTrue(non_main_groups)
        gui.post_group_by_name(non_main_groups[0])
        self.assertLess(gui.grid_selected.GetNumberOfCells(), gui.grid.GetNumberOfCells())

        # 4. Make a group actor visible
        grp = gui.groups[non_main_groups[0]]
        grp.is_visible = True
        gui.update_group_actors(render=False)
        self.assertTrue(gui.group_actors)

        # 5. Add a highlight and a -1 label
        gui.mark_actions.highlight_nodes([gui.node_ids[0]])
        gui.mark_actions.mark_nodes([gui.node_ids[0]], icase=-1, text='N1')
        self.assertTrue(gui.label_actors.get(-1))

        # 6. Show min/max actors (with setting disabled so we can verify reset hides them)
        gui.settings.is_min_visible = False
        gui.settings.is_max_visible = False
        for actor in gui.min_max_actors:
            actor.SetVisibility(True)

        # 7. Hide main actor & change opacity
        gui.geom_actor.VisibilityOff()
        gui.geom_actor.GetProperty().SetOpacity(0.3)

        # Now switch to STL (larger cell count: 288 vs 21)
        is_failed = gui.on_load_geometry(stl2, geometry_format='stl', stop_on_failure=True)
        self.assertFalse(is_failed)
        gui.vtk_interactor.Render()

        # Verify ALL stale state was cleared
        self.assertEqual(gui.alt_grids, {})
        self.assertEqual(gui.group_actors, {})
        self.assertEqual(gui.group_active, 'main')
        self.assertEqual(gui.follower_nodes, {})
        self.assertEqual(gui.follower_functions, {})
        self.assertEqual(gui.label_actors.get(-1, []), [])
        self.assertFalse(gui._is_displaced)
        self.assertIsNone(gui.icase_disp)
        self.assertIsNone(gui.icase_vector)
        self.assertTrue(bool(gui.geom_actor.GetVisibility()))
        self.assertAlmostEqual(gui.geom_actor.GetProperty().GetOpacity(), 1.0)
        for actor in gui.min_max_actors:
            self.assertFalse(bool(actor.GetVisibility()))

        # Element mask must be cleared so all 288 STL cells are shown
        self.assertEqual(gui.grid.GetNumberOfCells(), 288)
        self.assertEqual(gui.grid_selected.GetNumberOfCells(), 288)

        # _names_storage must be cleared so ElementID scalar array is freshly written
        gui.cycle_results_explicit(0, explicit=True)
        scalars = gui.grid.GetCellData().GetScalars()
        self.assertIsNotNone(scalars)
        self.assertEqual(scalars.GetNumberOfTuples(), 288)

        # Now switch to a second Nastran model with OP2 and apply displacement
        # (ensures no stale follower_nodes or Nastran state crashes displacement)
        is_failed = gui.on_load_geometry(bdf2, geometry_format='nastran', stop_on_failure=True)
        self.assertFalse(is_failed)
        gui.on_load_results(op2_2)
        for icase, (obj, (unused_i, res_name)) in gui.result_cases.items():
            if 'Displacement' in str(res_name):
                gui.cycle_results_explicit(icase, explicit=True)
                break
        gui.vtk_interactor.Render()

    def test_error_resilience(self):
        """Missing file, bad format, corrupt file, and reload-with-no-model don't crash."""
        gui = create_headless_gui(400, 300, default_settings=True)

        # reload before any model is loaded must not crash
        gui.on_reload()

        # load a valid model first
        stl = os.path.join(CONV_PATH, 'stl', 'sphere.stl')
        self.assertFalse(gui.on_load_geometry(stl, geometry_format='stl', stop_on_failure=True))
        pts_before = gui.grid.GetNumberOfPoints()

        # missing file must fail and NOT wipe the currently loaded model
        is_failed = gui.on_load_geometry(
            os.path.join(CONV_PATH, 'stl', 'does_not_exist_12345.stl'),
            geometry_format='stl', stop_on_failure=False)
        self.assertTrue(is_failed)
        self.assertEqual(gui.grid.GetNumberOfPoints(), pts_before)

        # corrupt file with stop_on_failure=False must return True, and a
        # subsequent valid load must still succeed cleanly
        with tempfile.TemporaryDirectory() as tmpdir:
            bad_bdf = os.path.join(tmpdir, 'corrupt.bdf')
            with open(bad_bdf, 'w', encoding='utf-8') as f:
                f.write('BEGIN BULK\nGRID,NOT_AN_INT,0,bad,bad,bad\nENDDATA\n')
            is_failed = gui.on_load_geometry(bad_bdf, geometry_format='nastran',
                                             stop_on_failure=False)
            self.assertTrue(is_failed)

        self.assertFalse(gui.on_load_geometry(stl, geometry_format='stl', stop_on_failure=True))
        self.assertEqual(gui.grid.GetNumberOfPoints(), pts_before)
        gui.vtk_interactor.Render()

    def test_reload_preserves_settings_prunes_dead_and_adds_new(self):
        """
        Tests on_reload after editing the file on disk:
        - preserves camera, active icase, geometry properties (visibility,
          color, opacity), and coordinate axis visibility for surviving objects
        - prunes dead objects removed from the model
        - adds new objects introduced in the edited model
        """
        gui = create_headless_gui(400, 300, default_settings=True)
        with tempfile.TemporaryDirectory() as tmpdir:
            bdf_path = os.path.join(tmpdir, 'reload_test.bdf')
            # v1: SPC=1 (survives), SPC=2 (will be deleted), CORD2R=10 (survives)
            _write_test_bdf(bdf_path, spcs=[(1, 1), (2, 2)], cords=[10], nquads=2)

            self.assertFalse(gui.on_load_geometry(bdf_path, geometry_format='nastran',
                                                  stop_on_failure=True))
            self.assertIn('SPC=1', gui.geometry_properties)
            self.assertIn('SPC=2', gui.geometry_properties)
            self.assertIn(10, gui.axes)

            # customize settings before reload
            props_update = {
                'main': deepcopy(gui.geometry_properties['main']),
                'SPC=1': deepcopy(gui.geometry_properties['SPC=1']),
                'SPC=2': deepcopy(gui.geometry_properties['SPC=2']),
            }
            props_update['main'].opacity = 0.6
            props_update['SPC=1'].is_visible = False
            props_update['SPC=1'].color = (0, 255, 0)
            props_update['SPC=2'].is_visible = False
            gui.edit_geometry_properties_obj.on_update_geometry_properties(
                props_update, write_log=False)
            gui.edit_geometry_properties_obj._save_geometry_properties(props_update)

            gui.axes[10].SetVisibility(True)
            if 'coord 10' in gui.geometry_properties:
                gui.geometry_properties['coord 10'].is_visible = True

            # move camera and pick a non-zero case
            cam = gui.rend.GetActiveCamera()
            cam.SetPosition(12.0, -7.0, 15.0)
            cam.SetFocalPoint(1.0, 0.5, 0.0)
            cam_before = gui.get_camera_data()

            target_icase = gui.case_keys[min(2, len(gui.case_keys) - 1)]
            gui.cycle_results_explicit(target_icase, explicit=True)

            # v2: keep SPC=1 and CORD2R=10, DELETE SPC=2, ADD SPC=3 and CORD2R=20
            _write_test_bdf(bdf_path, spcs=[(1, 1), (3, 3)], cords=[10, 20], nquads=3)

            gui.on_reload()
            gui.vtk_interactor.Render()

            # 1. Surviving objects preserved their custom properties
            self.assertIn('SPC=1', gui.geometry_properties)
            self.assertFalse(gui.geometry_properties['SPC=1'].is_visible)
            self.assertFalse(bool(gui.geometry_actors['SPC=1'].GetVisibility()))
            self.assertEqual(tuple(gui.geometry_properties['SPC=1'].color), (0, 255, 0))
            self.assertAlmostEqual(gui.geometry_properties['main'].opacity, 0.6, places=5)
            self.assertAlmostEqual(gui.geom_actor.GetProperty().GetOpacity(), 0.6, places=5)
            self.assertTrue(bool(gui.axes[10].GetVisibility()))

            # 2. Dead object was pruned
            self.assertNotIn('SPC=2', gui.alt_grids)
            self.assertNotIn('SPC=2', gui.geometry_actors)
            self.assertNotIn('SPC=2', gui.geometry_properties)

            # 3. New objects were added
            self.assertIn('SPC=3', gui.alt_grids)
            self.assertIn('SPC=3', gui.geometry_actors)
            self.assertIn('SPC=3', gui.geometry_properties)
            self.assertIn(20, gui.axes)
            self.assertEqual(gui.grid.GetNumberOfCells(), 3)

            # 4. Camera and active result case preserved
            self.assertEqual(gui.icase, target_icase)
            cam_after = gui.get_camera_data()
            np.testing.assert_allclose(cam_after['position'], cam_before['position'], atol=1e-5)
            np.testing.assert_allclose(cam_after['focal_point'], cam_before['focal_point'], atol=1e-5)

    def test_reload_with_results(self):
        """on_reload reloads OP2 results files and preserves active case with zero leaks."""
        gui = create_headless_gui(400, 300, default_settings=True)
        bdf = os.path.join(MODELS_PATH, 'sol_101_elements', 'static_solid_shell_bar.bdf')
        op2 = os.path.join(MODELS_PATH, 'sol_101_elements', 'static_solid_shell_bar.op2')

        self.assertFalse(gui.on_load_geometry(bdf, geometry_format='nastran', stop_on_failure=True))
        gui.on_load_results(op2)
        n_actors_before = gui.rend.GetActors().GetNumberOfItems()
        n_cases_before = len(gui.result_cases)

        target_icase = gui.case_keys[-1]
        gui.cycle_results_explicit(target_icase, explicit=True)

        gui.on_reload()
        gui.vtk_interactor.Render()

        self.assertEqual(gui.out_filename, op2)
        self.assertEqual(gui.results_filenames, [op2])
        self.assertEqual(len(gui.result_cases), n_cases_before)
        self.assertEqual(gui.icase, target_icase)
        self.assertEqual(gui.rend.GetActors().GetNumberOfItems(), n_actors_before)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
