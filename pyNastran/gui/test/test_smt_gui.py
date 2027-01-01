"""Tests for context-sensitive SMT sidebar controls and Basic/Advanced SMT dialog."""
from __future__ import annotations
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
from pyNastran.gui.headless_cases import find_case
from pyNastran.gui.menus.cutting_plane.shear_moment_torque import ShearMomentTorqueWindow
from pyNastran.gui.menus.cutting_plane.shear_moment_torque_object import (
    PLANE_NAME, LINE_NAME, POINT_NAME,
)
from pyNastran.gui.menus.groups_modify.groups import Group

PKG_PATH = pyNastran.__path__[0]
MODEL_PATH = os.path.join(PKG_PATH, '..', 'models')
BDF_PATH = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.bdf')
OP2_PATH = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.op2')


@unittest.skipUnless(IS_MATPLOTLIB, 'requires matplotlib')
class TestSmtGui(unittest.TestCase):
    """Tests ResultsSidebar SMT controls, ShearMomentTorqueWindow tabs/presets, and run_quick_smt."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.gui = create_headless_gui(320, 240, default_settings=True)
        load_model(cls.gui, BDF_PATH, OP2_PATH)
        cls.gpforce_icase = find_case(cls.gui, 'Grid Point Forces')
        cls.disp_icase = find_case(cls.gui, 'Displacement T_XYZ')
        cls.node_icase = find_case(cls.gui, 'NodeID')

    @classmethod
    def tearDownClass(cls) -> None:
        cls.gui.close()

    def tearDown(self) -> None:
        self.gui.shear_moment_torque_obj.on_clear_plane_actors(render=False)
        if hasattr(self.gui, 'clipping_obj') and self.gui.clipping_obj.is_clipped:
            self.gui.clipping_obj.clear_clipping()
        if IS_MATPLOTLIB:
            plt.close('all')

    def _make_smt_window(self) -> ShearMomentTorqueWindow:
        gui = self.gui
        smt_obj = gui.shear_moment_torque_obj
        model = smt_obj.setup_model_data(gui.name)
        cids = sorted(model.coords.keys()) if hasattr(model, 'coords') else [0]
        is_failed, gpforce = smt_obj.get_gpforce_from_icase(self.gpforce_icase)
        self.assertFalse(is_failed)
        group = gui.groups[gui.group_active]
        data = {
            'font_size': gui.settings.font_size,
            'icase': self.gpforce_icase,
            'gpforce_cases': smt_obj.get_gpforce_cases(),
            'cids': cids,
            'elements_pound': group.elements_pound,
            'plane_color': gui.settings.shear_moment_torque_color,
            'plane_opacity': gui.settings.shear_moment_torque_opacity,
            'vector_line_width': gui.settings.shear_moment_torque_line_width,
            'vector_point_size': gui.settings.shear_moment_torque_point_size,
            'gpforce': gpforce,
            'model_name': gui.name,
            'clicked_ok': False,
            'close': False,
        }
        return ShearMomentTorqueWindow(data, win_parent=gui)

    def test_results_sidebar_smt_visibility(self) -> None:
        gui = self.gui
        sidebar = gui.res_widget

        # Select a non-GPFORCE case (NodeID) -> SMT controls stay hidden
        gui._set_case(None, self.node_icase, skip_click_check=True, explicit=True)
        self.assertTrue(sidebar.smt_label.isHidden())
        self.assertTrue(sidebar.smt_pulldown.isHidden())
        self.assertTrue(sidebar.smt_button.isHidden())
        self.assertEqual(sidebar._smt_icase, -1)

        # Select Displacement -> still hidden
        gui._set_case(None, self.disp_icase, skip_click_check=True, explicit=True)
        self.assertTrue(sidebar.smt_pulldown.isHidden())
        self.assertTrue(sidebar.smt_button.isHidden())
        self.assertEqual(sidebar._smt_icase, -1)

        # Select Grid Point Forces -> SMT controls become visible and _smt_icase is set
        sidebar.update_vtk_window(self.gpforce_icase, [0])
        self.assertFalse(sidebar.smt_label.isHidden())
        self.assertFalse(sidebar.smt_pulldown.isHidden())
        self.assertFalse(sidebar.smt_button.isHidden())
        self.assertEqual(sidebar._smt_icase, self.gpforce_icase)

        # Verify expected pulldown options
        modes = [sidebar.smt_pulldown.itemText(i) for i in range(sidebar.smt_pulldown.count())]
        self.assertEqual(
            modes,
            ['Sweep X', 'Sweep Y', 'Sweep Z', 'From Clip Plane', 'Custom...'],
        )

        # Switch back to a non-GPFORCE case -> hidden again
        sidebar.update_vtk_window(self.disp_icase, [0])
        self.assertTrue(sidebar.smt_label.isHidden())
        self.assertTrue(sidebar.smt_pulldown.isHidden())
        self.assertTrue(sidebar.smt_button.isHidden())
        self.assertEqual(sidebar._smt_icase, -1)

    def test_smt_window_tabs_and_backward_compat_widgets(self) -> None:
        win = self._make_smt_window()
        try:
            self.assertEqual(win.tab_widget.count(), 2)
            self.assertEqual(win.tab_widget.tabText(0), 'Basic')
            self.assertEqual(win.tab_widget.tabText(1), 'Advanced')

            # Preserve all existing widget attribute names
            expected_attrs = [
                'description', 'p1_label', 'p2_label', 'p3_label', 'zaxis_label',
                'station_location_pulldown', 'method_pulldown', 'zaxis_method_pulldown',
                'p1_cid_pulldown', 'p2_cid_pulldown', 'p3_cid_pulldown', 'zaxis_cid_pulldown',
                'p1_x_edit', 'p1_y_edit', 'p1_z_edit',
                'p2_x_edit', 'p2_y_edit', 'p2_z_edit',
                'p3_x_edit', 'p3_y_edit', 'p3_z_edit',
                'zaxis_x_edit', 'zaxis_y_edit', 'zaxis_z_edit',
                'plane_color_edit', 'plane_opacity_edit',
                'point_size_edit', 'line_width_edit',
                'icase_edit', 'element_node_checkbox', 'element_edit',
                'nplanes_spinner', 'export_checkbox', 'csv_edit', 'csv_button',
                'length_unit_edit', 'force_unit_edit', 'moment_unit_edit',
                'length_scale_edit', 'force_scale_edit', 'moment_scale_edit',
                'plot_plane_button', 'clear_plane_button', 'apply_button', 'cancel_button',
                # New Basic-tab widgets
                'sweep_x_button', 'sweep_y_button', 'sweep_z_button', 'clip_plane_button',
                'gpforce_case_pulldown', 'group_pulldown', 'show_arrows_checkbox', 'table_button',
            ]
            for attr in expected_attrs:
                self.assertTrue(hasattr(win, attr), f'Missing widget attribute: {attr}')

            # GPFORCE case dropdown is synced with icase
            self.assertEqual(win.gpforce_case_pulldown.currentData(), self.gpforce_icase)
            self.assertEqual(win.icase_edit.value(), self.gpforce_icase)
        finally:
            win.close()

    def test_smt_window_sweep_presets(self) -> None:
        win = self._make_smt_window()
        try:
            xyz = self.gui.shear_moment_torque_obj.model_data['xyz_cid0']
            xyz_min = xyz.min(axis=0)
            xyz_max = xyz.max(axis=0)

            for iaxis, (axis_char, station_expected, btn) in enumerate([
                ('x', 'X', win.sweep_x_button),
                ('y', 'Y', win.sweep_y_button),
                ('z', 'Z', win.sweep_z_button),
            ]):
                btn.click()
                self.assertEqual(win.method_pulldown.currentText(), 'Vector')
                self.assertEqual(win.station_location_pulldown.currentText(), station_expected)

                p1 = np.array([
                    float(win.p1_x_edit.text()),
                    float(win.p1_y_edit.text()),
                    float(win.p1_z_edit.text()),
                ])
                p2 = np.array([
                    float(win.p2_x_edit.text()),
                    float(win.p2_y_edit.text()),
                    float(win.p2_z_edit.text()),
                ])
                p3 = np.array([
                    float(win.p3_x_edit.text()),
                    float(win.p3_y_edit.text()),
                    float(win.p3_z_edit.text()),
                ])
                zaxis = np.array([
                    float(win.zaxis_x_edit.text()),
                    float(win.zaxis_y_edit.text()),
                    float(win.zaxis_z_edit.text()),
                ])

                self.assertAlmostEqual(p1[iaxis], xyz_min[iaxis], places=4)
                self.assertAlmostEqual(p3[iaxis], xyz_max[iaxis], places=4)
                self.assertAlmostEqual(float(np.dot(p2, zaxis)), 0.0, places=6)
                self.assertGreater(float(np.linalg.norm(p3 - p1)), 0.0)
                self.assertTrue(win.on_validate(), f'Validation failed for Sweep {axis_char}')
        finally:
            win.close()

    def test_smt_window_group_selection(self) -> None:
        gui = self.gui
        eids = gui.shear_moment_torque_obj.model_data['eids']
        subset_eids = eids[:3]
        subset_str = ' '.join(str(int(e)) for e in subset_eids)
        group_name = 'test_smt_subset'
        gui.groups[group_name] = Group(
            group_name, subset_str, int(eids.max()), '', 0, editable=True,
        )
        try:
            win = self._make_smt_window()
            try:
                idx = win.group_pulldown.findText(group_name)
                self.assertGreaterEqual(idx, 0)
                win.group_pulldown.setCurrentIndex(idx)
                self.assertTrue(win.element_node_checkbox.isChecked())
                self.assertEqual(win.element_edit.text().strip(), subset_str)

                # Switch back to All Elements -> unchecks & clears
                idx_all = win.group_pulldown.findText('All Elements')
                win.group_pulldown.setCurrentIndex(idx_all)
                self.assertFalse(win.element_node_checkbox.isChecked())
                self.assertEqual(win.element_edit.text(), '')
            finally:
                win.close()
        finally:
            gui.groups.pop(group_name, None)

    def test_smt_window_from_clip_plane_preset(self) -> None:
        gui = self.gui
        gui.clipping_obj.set_clip_planes(['z>0.0'])

        win = self._make_smt_window()
        try:
            win.clip_plane_button.click()
            self.assertEqual(win.method_pulldown.currentText(), 'Vector')
            self.assertEqual(win.station_location_pulldown.currentText(), 'Z')

            p1 = np.array([
                float(win.p1_x_edit.text()),
                float(win.p1_y_edit.text()),
                float(win.p1_z_edit.text()),
            ])
            p2 = np.array([
                float(win.p2_x_edit.text()),
                float(win.p2_y_edit.text()),
                float(win.p2_z_edit.text()),
            ])
            p3 = np.array([
                float(win.p3_x_edit.text()),
                float(win.p3_y_edit.text()),
                float(win.p3_z_edit.text()),
            ])
            zaxis = np.array([
                float(win.zaxis_x_edit.text()),
                float(win.zaxis_y_edit.text()),
                float(win.zaxis_z_edit.text()),
            ])

            # p1 lies on the clip plane z=0, p2 is normal [0, 0, 1], zaxis orthogonal
            self.assertAlmostEqual(p1[2], 0.0, places=5)
            np.testing.assert_allclose(p2, [0.0, 0.0, 1.0], atol=1e-6)
            self.assertAlmostEqual(float(np.dot(p2, zaxis)), 0.0, places=6)
            self.assertGreater(p3[2], p1[2])
            self.assertTrue(win.on_validate())
        finally:
            win.close()

    def test_run_quick_smt_sweep_x_and_actors(self) -> None:
        gui = self.gui
        smt_obj = gui.shear_moment_torque_obj

        old_last_dir = gui.last_dir
        with tempfile.TemporaryDirectory() as tmpdir:
            gui.last_dir = tmpdir
            try:
                res = smt_obj.run_quick_smt(
                    icase=self.gpforce_icase,
                    mode='Sweep X',
                    nplanes=6,
                    show_plots=False,
                    show_arrows=True,
                )
            finally:
                gui.last_dir = old_last_dir
        self.assertIsNotNone(res)
        self.assertEqual(res['icase'], self.gpforce_icase)
        self.assertEqual(res['mode'], 'Sweep X')

        forces = res['forces']
        moments = res['moments']
        stations = res['stations']
        self.assertEqual(forces.shape, (6, 3))
        self.assertEqual(moments.shape, (6, 3))
        self.assertEqual(len(stations), 6)

        # Non-zero forces or moments
        finite_f = forces[np.isfinite(forces)]
        finite_m = moments[np.isfinite(moments)]
        self.assertGreater(len(finite_f), 0)
        self.assertGreater(float(np.abs(finite_f).max()), 0.0)
        self.assertGreater(len(finite_m), 0)

        # 3D SMT actors created cleanly
        self.assertIn(PLANE_NAME, gui.geometry_actors)
        self.assertIn(LINE_NAME, gui.geometry_actors)
        self.assertIn(POINT_NAME, gui.geometry_actors)
        self.assertIn('smt_axes', gui.axes)
        self.assertGreater(len(smt_obj._arrow_actors), 0)

        # Cleanup removes all actors cleanly
        smt_obj.on_clear_plane_actors(render=False)
        self.assertNotIn('smt_axes', gui.axes)
        self.assertEqual(len(smt_obj._arrow_actors), 0)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
