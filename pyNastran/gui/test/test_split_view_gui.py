"""tests for the GUI split-view feature (1, 2v, 2h, 4 clockwise views)"""
import os
import tempfile
import unittest
import numpy as np
from qtpy import QtCore
from qtpy.QtWidgets import QSplitter

import pyNastran
from pyNastran.gui.headless import create_headless_gui, load_model, save_split_view
from pyNastran.gui.headless_recipe import read_recipe, run_recipe
from pyNastran.gui.menus.legend.write_gif import IS_IMAGEIO
from pyNastran.gui.qt_files.split_view import normalize_split_layout

PKG_PATH = pyNastran.__path__[0]
MODEL_PATH = os.path.join(PKG_PATH, '..', 'models', 'sol_101_elements')


class TestSplitViewGui(unittest.TestCase):
    def test_normalize_split_layout(self):
        self.assertEqual(normalize_split_layout(1), '1')
        self.assertEqual(normalize_split_layout('1'), '1')
        self.assertEqual(normalize_split_layout('2v'), '2v')
        self.assertEqual(normalize_split_layout('2_vertical'), '2v')
        self.assertEqual(normalize_split_layout('2h'), '2h')
        self.assertEqual(normalize_split_layout('2_horizontal'), '2h')
        self.assertEqual(normalize_split_layout(4), '4')
        self.assertEqual(normalize_split_layout('4'), '4')
        with self.assertRaises(ValueError):
            normalize_split_layout('3')

    def test_split_view_layouts_button_results_and_labels(self):
        gui = create_headless_gui(500, 400, default_settings=True)
        load_model(
            gui,
            os.path.join(MODEL_PATH, 'static_solid_shell_bar.bdf'),
            os.path.join(MODEL_PATH, 'static_solid_shell_bar.op2'),
        )
        mgr = gui.split_view_manager
        btn = gui.res_widget.split_view_button

        # Default: 1 view, sidebar button is hidden
        self.assertEqual(mgr.layout_mode, '1')
        self.assertEqual(mgr.active_view_id, 1)
        self.assertTrue(btn.isHidden())

        # Record original GuiResult object identities (must NOT be shallow-copied)
        orig_result_objs = {k: v[0] for k, v in gui.result_cases.items()}

        # 2 vertical (side-by-side: Horizontal QSplitter)
        gui.set_split_view('2v')
        self.assertEqual(mgr.layout_mode, '2v')
        self.assertEqual(mgr.visible_view_ids, (1, 2))
        self.assertFalse(btn.isHidden())
        self.assertEqual(btn.text(), 'View: 1 / 2')
        self.assertEqual(len(mgr._splitters), 1)
        self.assertEqual(mgr._splitters[0].orientation(), QtCore.Qt.Horizontal)

        # Clicking the sidebar button cycles 1 -> 2 -> 1
        btn.click()
        self.assertEqual(mgr.active_view_id, 2)
        self.assertEqual(btn.text(), 'View: 2 / 2')
        btn.click()
        self.assertEqual(mgr.active_view_id, 1)
        self.assertEqual(btn.text(), 'View: 1 / 2')

        # 2 horizontal (stacked: Vertical QSplitter)
        gui.set_split_view('2h')
        self.assertEqual(mgr.layout_mode, '2h')
        self.assertEqual(mgr._splitters[0].orientation(), QtCore.Qt.Vertical)
        self.assertFalse(btn.isHidden())

        # 4 views in clockwise order: Top-Left=1, Top-Right=2, Bottom-Right=3, Bottom-Left=4
        gui.set_split_view('4')
        self.assertEqual(mgr.layout_mode, '4')
        self.assertEqual(mgr.visible_view_ids, (1, 2, 3, 4))
        self.assertFalse(btn.isHidden())
        top_splitter, btm_splitter, main_splitter = mgr._splitters
        self.assertEqual(main_splitter.orientation(), QtCore.Qt.Vertical)
        self.assertEqual(top_splitter.widget(0), mgr.panes[1].frame)
        self.assertEqual(top_splitter.widget(1), mgr.panes[2].frame)
        self.assertEqual(btm_splitter.widget(0), mgr.panes[4].frame)
        self.assertEqual(btm_splitter.widget(1), mgr.panes[3].frame)

        # Button cycles clockwise: 1 -> 2 -> 3 -> 4 -> 1
        order = [mgr.active_view_id]
        for _ in range(4):
            btn.click()
            order.append(mgr.active_view_id)
        self.assertEqual(order, [1, 2, 3, 4, 1])

        # Independent results per view (no shallow copy of GuiResult)
        case_a = gui.case_keys[0]
        case_b = gui.case_keys[1]
        case_c = gui.case_keys[2]
        gui.set_active_view(1)
        gui.cycle_results_explicit(case_a, explicit=True)
        gui.set_active_view(2)
        gui.cycle_results_explicit(case_b, explicit=True)
        gui.set_active_view(3)
        gui.cycle_results_explicit(case_c, explicit=True)
        self.assertEqual(gui.icase, case_c)

        # Switch back to View 1 so View 3's state is captured and View 1 is restored
        gui.set_active_view(1)
        self.assertEqual(gui.icase, case_a)
        self.assertEqual(mgr.panes[1].icase, case_a)
        self.assertEqual(mgr.panes[2].icase, case_b)
        self.assertEqual(mgr.panes[3].icase, case_c)
        for k, orig_obj in orig_result_objs.items():
            self.assertIs(gui.result_cases[k][0], orig_obj)

        # Independent xyz_cid0 and vtkPoints copies per pane
        if mgr.panes[1].xyz_cid0 is not None and mgr.panes[2].xyz_cid0 is not None:
            self.assertIsNot(mgr.panes[1].xyz_cid0, mgr.panes[2].xyz_cid0)
        self.assertIsNot(mgr.panes[1].grid.GetPoints(), mgr.panes[2].grid.GetPoints())
        p1_before = mgr.panes[1].grid.GetPoints().GetPoint(0)
        mgr.panes[2].grid.GetPoints().SetPoint(0, p1_before[0] + 10.0, p1_before[1], p1_before[2])
        self.assertEqual(mgr.panes[1].grid.GetPoints().GetPoint(0), p1_before)

        # Independent labels per view
        gui.set_active_view(1)
        ann1 = gui.mark_actions.create_annotation('Label-V1', 0.0, 0.0, 0.0)
        gui.label_actors[-1].append(ann1)

        gui.set_active_view(2)
        ann2 = gui.mark_actions.create_annotation('Label-V2', 1.0, 0.0, 0.0)
        gui.label_actors[-1].append(ann2)

        self.assertIn(ann1, mgr.panes[1].label_actors[-1])
        self.assertNotIn(ann2, mgr.panes[1].label_actors[-1])
        self.assertIn(ann2, mgr.panes[2].label_actors[-1])
        self.assertNotIn(ann1, mgr.panes[2].label_actors[-1])

        # Clearing labels in View 2 leaves View 1's labels untouched
        gui.set_active_view(2)
        gui.reset_labels(reset_minus1=True)
        self.assertEqual(len(mgr.panes[2].label_actors[-1]), 0)
        self.assertEqual(len(mgr.panes[1].label_actors[-1]), 1)

        # Camera sync
        gui.on_toggle_sync_cameras(True)
        cam1 = mgr.panes[1].rend.GetActiveCamera()
        cam2 = mgr.panes[2].rend.GetActiveCamera()
        cam1.SetPosition(12.0, 34.0, 56.0)
        self.assertEqual(cam2.GetPosition(), (12.0, 34.0, 56.0))
        gui.on_toggle_sync_cameras(False)
        cam1.SetPosition(1.0, 2.0, 3.0)
        self.assertEqual(cam2.GetPosition(), (12.0, 34.0, 56.0))

        # Returning to 1 view hides the sidebar button and resets active view to 1
        gui.set_active_view(3)
        gui.set_split_view('1')
        self.assertEqual(mgr.layout_mode, '1')
        self.assertEqual(mgr.active_view_id, 1)
        self.assertTrue(btn.isHidden())

        mgr.finalize()

    def test_reload_model_clears_labels_and_highlights_all_panes(self):
        gui = create_headless_gui(500, 400, default_settings=True)
        bdf = os.path.join(MODEL_PATH, 'static_solid_shell_bar.bdf')
        op2 = os.path.join(MODEL_PATH, 'static_solid_shell_bar.op2')
        load_model(gui, bdf, op2)
        mgr = gui.split_view_manager

        gui.set_split_view('2v')

        # Add labels and highlights in both View 1 and View 2
        gui.set_active_view(1)
        ann1 = gui.mark_actions.create_annotation('Old-V1', 0.0, 0.0, 0.0)
        gui.label_actors[-1].append(ann1)
        hl1 = gui.mark_actions.create_annotation('HL-V1', 0.0, 0.0, 0.0)
        gui.mark_actions.add_highlight('set1', [hl1])

        gui.set_active_view(2)
        ann2 = gui.mark_actions.create_annotation('Old-V2', 1.0, 0.0, 0.0)
        gui.label_actors[-1].append(ann2)
        hl2 = gui.mark_actions.create_annotation('HL-V2', 1.0, 0.0, 0.0)
        gui.mark_actions.add_highlight('set2', [hl2])

        # Reload geometry while View 1 is active
        gui.set_active_view(1)
        gui.on_load_geometry(bdf, geometry_format='nastran', plot=True)

        self.assertEqual(len(mgr.panes[1].label_actors[-1]), 0)
        self.assertEqual(len(mgr.panes[2].label_actors[-1]), 0)
        self.assertEqual(mgr.panes[1].highlights, {})
        self.assertEqual(mgr.panes[2].highlights, {})

        mgr.finalize()

    def test_split_view_legend_fits_large_numbers(self):
        gui = create_headless_gui(500, 400, default_settings=True)
        load_model(
            gui,
            os.path.join(MODEL_PATH, 'static_solid_shell_bar.bdf'),
            os.path.join(MODEL_PATH, 'static_solid_shell_bar.op2'),
        )
        mgr = gui.split_view_manager

        gui.set_split_view('4')
        pane = mgr.panes[1]
        sb = pane.scalar_bar
        self.assertTrue(sb.compact_mode)

        # Simulate a result with large scientific-notation numbers and fixed font size
        sb.update(
            'Von Mises Stress (MPa)', -1.2345e+08, 9.8765e+08, '%.4e',
            is_horizontal=False, is_shown=True,
        )
        sb.set_text_size(14)
        pane.vtk_interactor.Render()

        # Labels should precede (sit to the left of) the vertical bar and stay in bounds
        self.assertEqual(sb.scalar_bar.GetTextPosition(), 0)
        x, y = sb.scalar_bar.GetPosition()
        w = sb.scalar_bar.GetWidth()
        self.assertGreater(w, 0.20)
        self.assertLessEqual(x + w, 0.99)
        self.assertGreaterEqual(x, 0.0)

        # Returning to 1 view restores default legend mode
        gui.set_split_view('1')
        self.assertFalse(sb.compact_mode)
        self.assertEqual(sb.scalar_bar.GetTextPosition(), 1)

        mgr.finalize()

    def test_quad_splitters_are_coupled_2x2(self):
        gui = create_headless_gui(600, 400, default_settings=True)
        load_model(
            gui,
            os.path.join(MODEL_PATH, 'static_solid_shell_bar.bdf'),
            os.path.join(MODEL_PATH, 'static_solid_shell_bar.op2'),
        )
        mgr = gui.split_view_manager
        gui.set_split_view('4')
        top_splitter, btm_splitter, _main_splitter = mgr._splitters

        # Simulate dragging the top vertical divider -> bottom divider follows
        top_splitter.setSizes([200, 400])
        top_splitter.splitterMoved.emit(200, 1)
        self.assertEqual(btm_splitter.sizes(), top_splitter.sizes())

        # Simulate dragging the bottom vertical divider -> top divider follows
        btm_splitter.setSizes([450, 150])
        btm_splitter.splitterMoved.emit(450, 1)
        self.assertEqual(top_splitter.sizes(), btm_splitter.sizes())

        mgr.finalize()

    def test_headless_save_split_view_and_recipe(self):
        from vtkmodules.vtkIOImage import vtkPNGReader

        gui = create_headless_gui(500, 400, default_settings=True)
        bdf = os.path.join(MODEL_PATH, 'static_solid_shell_bar.bdf')
        op2 = os.path.join(MODEL_PATH, 'static_solid_shell_bar.op2')
        load_model(gui, bdf, op2)
        mgr = gui.split_view_manager

        case_a = gui.case_keys[0]
        case_b = gui.case_keys[1]

        with tempfile.TemporaryDirectory() as tmpdir:
            # 2v side-by-side with sync_cameras=True
            out_2v = os.path.join(tmpdir, 'split_2v.png')
            save_split_view(
                gui, out_2v,
                panes=[
                    {'icase': case_a, 'views': ['iso'], 'title': 'Case A'},
                    {'icase': case_b, 'title': 'Case B'},
                ],
                layout='2v', width=320, height=240, padding=4,
                sync_cameras=True, quality='draft',
            )
            self.assertTrue(os.path.exists(out_2v))
            reader = vtkPNGReader()
            reader.SetFileName(out_2v)
            reader.Update()
            nx, ny, _ = reader.GetOutput().GetDimensions()
            self.assertEqual((nx, ny), (2 * (320 + 4), 240 + 4))

            # State is restored to single view after save_split_view
            self.assertEqual(mgr.layout_mode, '1')
            self.assertEqual(mgr.active_view_id, 1)
            self.assertFalse(mgr.sync_cameras)

            # 4-pane 2x2 quad with dict-keyed panes
            out_4 = os.path.join(tmpdir, 'split_4.png')
            save_split_view(
                gui, out_4,
                panes={
                    1: {'icase': case_a, 'views': ['iso'], 'title': 'V1'},
                    '2': {'icase': case_b, 'views': ['+x'], 'title': 'V2'},
                    3: {'icase': case_a, 'views': ['+y'], 'title': 'V3'},
                    4: {'icase': case_b, 'views': ['+z'], 'title': 'V4'},
                },
                layout='4', width=200, height=150, padding=2, quality='draft',
            )
            self.assertTrue(os.path.exists(out_4))
            reader4 = vtkPNGReader()
            reader4.SetFileName(out_4)
            reader4.Update()
            nx4, ny4, _ = reader4.GetOutput().GetDimensions()
            self.assertEqual((nx4, ny4), (2 * (200 + 2), 2 * (150 + 2)))

            # Synchronized split-view GIF animation (if imageio is installed)
            if IS_IMAGEIO:
                out_gif = os.path.join(tmpdir, 'split_anim.gif')
                save_split_view(
                    gui, out_gif,
                    panes=[
                        {'icase': case_a, 'views': ['iso'], 'title': 'Iso'},
                        {'icase': case_b, 'views': ['+z'], 'title': 'Top'},
                    ],
                    layout='2v', width=200, height=150,
                    animation={'type': 'turntable', 'time': 0.5, 'fps': 4},
                    quality='draft',
                )
                self.assertTrue(os.path.exists(out_gif))
                self.assertGreater(os.path.getsize(out_gif), 0)

            # Recipe with a split_view shot
            recipe = {
                'input': bdf,
                'results': op2,
                'shots': [
                    {
                        'output': 'recipe_split.png',
                        'quality': 'draft',
                        'split_view': {
                            'layout': '2h',
                            'sync_cameras': True,
                            'pane_size': [240, 180],
                            'panes': [
                                {'icase': case_a, 'views': ['iso'], 'title': 'Top'},
                                {'icase': case_b, 'title': 'Bottom'},
                            ],
                        },
                    },
                ],
            }
            read_recipe(recipe)
            written = run_recipe(recipe, output_dir=tmpdir, gui=gui, load=False)
            self.assertEqual(len(written), 1)
            self.assertTrue(os.path.exists(written[0]))

            # Validation rejects bad layout / too many panes
            with self.assertRaises(ValueError):
                save_split_view(gui, out_2v, panes=[{}, {}, {}], layout='2v')
            with self.assertRaises(ValueError):
                save_split_view(gui, out_2v, panes=[{}, {}], layout='3')

        mgr.finalize()

    def test_interactive_multi_pane_animation(self):
        gui = create_headless_gui(500, 400, default_settings=True)
        bdf = os.path.join(MODEL_PATH, 'mode_solid_shell_bar.bdf')
        op2 = os.path.join(MODEL_PATH, 'mode_solid_shell_bar.op2')
        load_model(gui, bdf, op2)
        mgr = gui.split_view_manager

        # Find two displacement/eigenvector cases
        disp_cases = [
            icase for icase, (obj, (i, rname)) in gui.result_cases.items()
            if obj.get_scale(i, rname) != 0.0
        ]
        self.assertGreaterEqual(len(disp_cases), 2)
        case_1, case_2 = disp_cases[0], disp_cases[1]

        gui.set_split_view('2v')
        gui.set_active_view(1)
        gui.cycle_results_explicit(case_1, explicit=True)
        gui.set_active_view(2)
        gui.cycle_results_explicit(case_2, explicit=True)

        # Start animation on View 1, then on View 2 -> both run in lockstep
        gui.set_active_view(1)
        gui.make_gif(
            'v1.gif', scale=1.0, icase_fringe=case_1, icase_disp=case_1,
            time=0.5, fps=10, make_images=False, make_gif=False,
            animate_in_gui=True, stop_animation_after_cycle=False,
        )
        gui.set_active_view(2)
        gui.make_gif(
            'v2.gif', scale=1.0, icase_fringe=case_2, icase_disp=case_2,
            time=0.5, fps=10, make_images=False, make_gif=False,
            animate_in_gui=True, stop_animation_after_cycle=False,
        )
        self.assertEqual(set(gui._pane_animations), {1, 2})
        self.assertIsNotNone(gui._animation_timer)
        self.assertTrue(gui._animation_timer.isActive())

        # Stepping the master timer advances BOTH panes and preserves active_view_id=2
        gui._on_animation_tick()
        self.assertEqual(gui._pane_animations[1].timer_count, 1)
        self.assertEqual(gui._pane_animations[2].timer_count, 1)
        self.assertEqual(mgr.active_view_id, 2)

        # Stopping only View 2 keeps View 1 animating
        gui.stop_animation(show_msg=False, view_id=2)
        self.assertEqual(set(gui._pane_animations), {1})
        self.assertTrue(gui._animation_timer.isActive())
        gui._on_animation_tick()
        self.assertEqual(gui._pane_animations[1].timer_count, 2)

        # Stopping all clears everything and stops the timer
        gui.stop_animation(show_msg=False)
        self.assertEqual(gui._pane_animations, {})
        self.assertFalse(gui._animation_timer.isActive())

        # animate_all_views=True starts lockstep animations on all visible panes
        gui.set_active_view(1)
        gui.make_gif(
            'all.gif', scale=1.0, icase_fringe=case_1, icase_disp=case_1,
            time=0.5, fps=10, make_images=False, make_gif=False,
            animate_in_gui=True, stop_animation_after_cycle=False,
            animate_all_views=True,
        )
        self.assertEqual(set(gui._pane_animations), {1, 2})
        self.assertEqual(mgr.active_view_id, 1)
        gui._on_animation_tick()
        self.assertEqual(gui._pane_animations[1].timer_count, 1)
        self.assertEqual(gui._pane_animations[2].timer_count, 1)

        # finalize() stops animations cleanly
        mgr.finalize()
        self.assertEqual(gui._pane_animations, {})
        self.assertFalse(gui._animation_timer.isActive())

    def test_no_pick_bounding_box_and_no_gif_camera_drift(self):
        gui = create_headless_gui(400, 300, default_settings=True)
        bdf = os.path.join(MODEL_PATH, 'mode_solid_shell_bar.bdf')
        op2 = os.path.join(MODEL_PATH, 'mode_solid_shell_bar.op2')
        load_model(gui, bdf, op2)
        mgr = gui.split_view_manager

        # 1. Verify p-key EndPickEvent does not add VTK's red HighlightProp bounding box
        nactors0 = gui.rend.GetActors().GetNumberOfItems()
        gui.mouse_actions.setup_mouse_buttons(mode='default', force=True)
        gui.vtk_interactor.SetEventPosition(200, 150)
        gui.vtk_interactor.SetKeyCode('p')
        gui.vtk_interactor.CharEvent()
        self.assertEqual(gui.rend.GetActors().GetNumberOfItems(), nactors0)

        # 2. Verify make_gif preserves the exact camera (no drift)
        disp_case = [
            icase for icase, (obj, (i, rname)) in gui.result_cases.items()
            if obj.get_scale(i, rname) != 0.0
        ][0]
        gui.cycle_results_explicit(disp_case, explicit=True)
        cam = gui.rend.GetActiveCamera()
        cam.SetPosition(1.5, -2.5, 4.0)
        cam.SetFocalPoint(0.2, 0.3, 0.1)
        cam.SetViewUp(0.0, 0.0, 1.0)
        cam.OrthogonalizeViewUp()
        gui.rend.ResetCameraClippingRange()
        before = (
            cam.GetPosition(), cam.GetFocalPoint(), cam.GetViewUp(),
            cam.GetViewAngle(), cam.GetWindowCenter(), cam.GetParallelScale(),
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            gui.make_gif(
                os.path.join(tmpdir, 'nodrift.gif'), scale=1.0,
                icase_fringe=disp_case, icase_disp=disp_case,
                time=0.4, fps=5, magnify=2,
                make_images=True, delete_images=True, make_gif=IS_IMAGEIO,
                animate_in_gui=False, stop_animation_after_cycle=True,
            )
        after = (
            cam.GetPosition(), cam.GetFocalPoint(), cam.GetViewUp(),
            cam.GetViewAngle(), cam.GetWindowCenter(), cam.GetParallelScale(),
        )
        self.assertEqual(before, after)

        mgr.finalize()

    def test_split_view_result_switch_fits_scalar_bar_immediately(self):
        """
        Switching results in a split-view pane with a large legend_text_size
        must immediately refit the compact scalar bar font sizes before the
        next repaint (no oversized text until focus/repaint).
        """
        bdf_path = os.path.join(PKG_PATH, '..', 'models', 'solid_bending', 'solid_bending.bdf')
        gui = create_headless_gui(800, 600, default_settings=True)
        gui.settings.set_legend_text_size(32, render=False)
        gui.on_load_geometry(bdf_path, geometry_format='nastran')
        gui.set_split_view('4')
        gui.split_view_manager.set_active_view(3)
        sb = gui.scalar_bar
        gui.vtk_interactor.GetRenderWindow().Render()

        # Pick the result with the longest title (e.g., 'Max Interior Angle')
        icase_long = max(
            gui.result_cases,
            key=lambda ic: len(gui.result_cases[ic][0].get_legend_title(*gui.result_cases[ic][1])),
        )
        gui.cycle_results(icase_long)
        label_fs = sb.scalar_bar.GetLabelTextProperty().GetFontSize()
        title_fs = sb.scalar_bar.GetTitleTextProperty().GetFontSize()
        self.assertLess(label_fs, 32)
        self.assertLess(title_fs, 32)

        # A subsequent render must not need to change the already-fitted sizes
        gui.vtk_interactor.GetRenderWindow().Render()
        self.assertEqual(sb.scalar_bar.GetLabelTextProperty().GetFontSize(), label_fs)
        self.assertEqual(sb.scalar_bar.GetTitleTextProperty().GetFontSize(), title_fs)
        gui.split_view_manager.finalize()


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
