"""
Tests the Plot Frequency/Transient plugin on a headless GUI for both
``nastran`` and ``nastranv`` formats.

Checks:
 - transient results (time_elements.bdf/.op2): displacements, forces,
   stresses, strains
 - frequency results (freq_elements2.bdf/.op2): complex displacements, forces
 - transient ESE (SimpleTableResults with time headers)
 - clicking on the matplotlib plot (MouseEvent) jumps ``gui.icase`` to the
   nearest time/frequency step
 - Jump to Peak, Envelope Fringe, CSV export, and script methods
"""
import os
import tempfile
import unittest

import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib.backend_bases import MouseEvent

import pyNastran
from pyNastran.gui.headless import create_headless_gui, load_model
from pyNastran.gui.menus.dynamic_results.dynamic_results import (
    collect_dynamic_series,
    extract_series_curve,
    export_curves_csv,
    get_active_dynamic_icase,
    get_entity_color_values,
)
from pyNastran.converters.nastran.gui.result_objects.simple_table_results import (
    SimpleTableResults)

PKG_PATH = pyNastran.__path__[0]
ELEMENTS_PATH = os.path.join(PKG_PATH, '..', 'models', 'elements')


class TestDynamicResultsGUI(unittest.TestCase):
    def test_transient_and_frequency_click_to_jump(self):
        """
        Tests transient (time_elements) and frequency (freq_elements2)
        plotting and click-to-jump for both ``nastran`` and ``nastranv``
        (exact icase/step matching, rtol=1e-6 for curve values).
        """
        time_bdf = os.path.join(ELEMENTS_PATH, 'time_elements.bdf')
        time_op2 = os.path.join(ELEMENTS_PATH, 'time_elements.op2')
        freq_bdf = os.path.join(ELEMENTS_PATH, 'freq_elements2.bdf')
        freq_op2 = os.path.join(ELEMENTS_PATH, 'freq_elements2.op2')

        for fmt in ['nastran', 'nastranv']:
            with self.subTest(case='transient', geometry_format=fmt):
                gui = create_headless_gui(300, 200, default_settings=True)
                load_model(gui, time_bdf, time_op2, input_format=fmt)

                series_list = collect_dynamic_series(gui)
                self.assertGreater(len(series_list), 0)
                self.assertTrue(all(s.domain == 'time' for s in series_list))

                labels = [s.label for s in series_list]
                self.assertTrue(any('Displacement' in lbl for lbl in labels), labels)
                self.assertTrue(any('Force' in lbl for lbl in labels), labels)
                if fmt == 'nastran':
                    # nastran also loads element stresses/strains/plate forces
                    self.assertTrue(
                        any(s.location == 'centroid' for s in series_list), labels)

                # Menu stays visible; clicking a dynamic result for the first
                # time auto-shows the window, and switching back to NodeID clears
                # the plot.
                gui.cycle_results(0)
                self.assertTrue(gui.actions['dynamic_results'].isVisible())

                plugin = gui.modules['dynamic_results']
                first_dyn_icase = int(series_list[0].icases[0])
                gui.is_gui = True
                try:
                    gui.cycle_results(first_dyn_icase)
                    self.assertTrue(gui.actions['dynamic_results'].isVisible())
                    window = plugin.window
                    self.assertIsNotNone(window)
                    self.assertTrue(window.isVisible())
                    self.assertIsNotNone(window.current_series)
                    self.assertGreater(len(window.current_curves), 0)

                    # Switching away from a dynamic result clears the plot
                    gui.cycle_results(0)
                    self.assertTrue(gui.actions['dynamic_results'].isVisible())
                    self.assertIsNone(window.current_series)
                    self.assertEqual(window.current_curves, {})
                    self.assertEqual(len(window.figure.axes), 0)

                    # Selecting the dynamic result again repopulates the plot
                    gui.cycle_results(first_dyn_icase)
                    self.assertIsNotNone(window.current_series)
                finally:
                    gui.is_gui = False

                # Axis limits and styles
                window.xmin_edit.setText('5.0')
                window.xmax_edit.setText('50.0')
                window.ymin_edit.setText('-1.0')
                window.ymax_edit.setText('2.0')
                window.yscale_combo.setCurrentText('Symlog')
                window.linestyle_combo.setCurrentIndex(1)  # Dashed (--)
                window.marker_combo.setCurrentIndex(2)     # Square (s)
                window.grid_combo.setCurrentText('Major')
                self.assertTrue(window.on_plot())
                ax = window.figure.axes[0]
                np.testing.assert_allclose(ax.get_xlim(), [5.0, 50.0])
                np.testing.assert_allclose(ax.get_ylim(), [-1.0, 2.0])
                self.assertEqual(ax.get_yscale(), 'symlog')

                # Reset limits/scale for click-to-jump check
                for edit in (window.xmin_edit, window.xmax_edit,
                             window.ymin_edit, window.ymax_edit):
                    edit.clear()
                window.yscale_combo.setCurrentText('Linear')
                self.assertTrue(window.on_plot())

                # Click on the matplotlib canvas near step 3 -> jumps gui.icase
                series = window.current_series
                self.assertIsNotNone(series)
                target_step = min(3, len(series.x_values) - 1)
                target_x = float(series.x_values[target_step])
                expected_icase = int(series.icases[target_step])

                ax = window.figure.axes[0]
                xdata_disp, ydata_disp = ax.transData.transform((target_x + 0.1, 0.0))
                event = MouseEvent('button_press_event', window.canvas,
                                   xdata_disp, ydata_disp, button=1)
                event.inaxes = ax
                event.xdata = target_x + 0.1
                event.ydata = 0.0
                window._on_canvas_click(event)
                self.assertEqual(gui.icase, expected_icase)
                self.assertEqual(window.selected_step, target_step)
                self.assertTrue(gui.actions['dynamic_results'].isVisible())

                # Respects groups / shown elements: hide most elements and create a group
                n_all_curves = len(window.current_curves)
                self.assertGreater(n_all_curves, 1)
                gui.visibility_actions.create_group_from_elements(
                    np.array([int(gui.element_ids[0])]), name='single_elem')
                window.update_scopes()
                window.ids_edit.clear()
                window.scope_combo.setCurrentText('Group: single_elem')
                self.assertTrue(window.on_plot())
                self.assertLess(len(window.current_curves), n_all_curves)

                # Color by X location (and Active Fringe) produces per-entity colors + colorbar
                window.color_combo.setCurrentText('X')
                self.assertTrue(window.on_plot())
                color_info = get_entity_color_values(
                    gui, window.current_series,
                    np.array(list(window.current_curves.keys()), dtype='int64'), 'X')
                self.assertIsNotNone(color_info)
                self.assertEqual(len(window.figure.axes), 2)  # plot axis + colorbar

                # Active deformed shape (icase_disp) takes precedence over static fringe
                gui.icase_disp = expected_icase
                gui.icase_fringe = 0
                self.assertEqual(get_active_dynamic_icase(gui), expected_icase)
                gui.icase_disp = None

                window.scope_combo.setCurrentText('Shown Elements')
                window.color_combo.setCurrentText('Active Fringe')

                # Jump to Peak + Envelope Fringe + CSV export + script method
                peak_icase = window.on_jump_to_peak()
                self.assertIn(peak_icase, series.icases)
                self.assertEqual(gui.icase, peak_icase)

                env_icase = window.on_envelope_fringe()
                self.assertIsNotNone(env_icase)
                self.assertIn(env_icase, gui.result_cases)

                with tempfile.TemporaryDirectory() as tmpdir:
                    csv_path = os.path.join(tmpdir, 'curves.csv')
                    export_curves_csv(csv_path, series, window.current_curves)
                    self.assertTrue(os.path.exists(csv_path))

                    png_path = os.path.join(tmpdir, 'curve.png')
                    res = gui.modules['dynamic_results'].plot_curve(
                        series_index=0, png_filename=png_path)
                    self.assertEqual(res['domain'], 'time')
                    self.assertTrue(os.path.exists(png_path))

                    jumped = gui.modules['dynamic_results'].jump_to_x(target_x)
                    self.assertEqual(jumped, expected_icase)
                    self.assertEqual(gui.icase, expected_icase)

                window.close()

            with self.subTest(case='frequency', geometry_format=fmt):
                gui = create_headless_gui(300, 200, default_settings=True)
                load_model(gui, freq_bdf, freq_op2, input_format=fmt)

                series_list = collect_dynamic_series(gui)
                self.assertGreater(len(series_list), 0)
                self.assertTrue(all(s.domain == 'freq' for s in series_list))
                self.assertTrue(any(s.is_complex for s in series_list))

                window = gui.modules['dynamic_results'].set_menu()
                self.assertIsNotNone(window)
                # Select a complex component (Tx) so Mag + Phase renders 2 data subplots (+ colorbar)
                if window.component_combo.findText('Tx') >= 0:
                    window.component_combo.setCurrentText('Tx')
                window.complex_combo.setCurrentText('Mag + Phase')
                self.assertTrue(window.on_plot())
                self.assertGreaterEqual(len(window.figure.axes), 2)

                # Click near 29 Hz -> snaps to 30 Hz step and updates gui.icase
                series = window.current_series
                self.assertIsNotNone(series)
                expected_step = int(np.argmin(np.abs(series.x_values - 29.0)))
                expected_icase = int(series.icases[expected_step])
                jumped = window.jump_to_x(29.0)
                self.assertEqual(jumped, expected_icase)
                self.assertEqual(gui.icase, expected_icase)

                window.close()

    def test_transient_ese_series(self):
        """
        Tests that transient ESE (SimpleTableResults with time headers) is
        collected, extracted, and supports click-to-jump (exact).
        """
        time_bdf = os.path.join(ELEMENTS_PATH, 'time_elements.bdf')
        gui = create_headless_gui(300, 200, default_settings=True)
        load_model(gui, time_bdf, input_format='nastran')

        nelements = len(gui.element_ids)
        times = np.array([0.0, 0.5, 1.0, 1.5], dtype='float64')
        data = np.zeros((len(times), nelements, 1), dtype='float32')
        for itime, tval in enumerate(times):
            data[itime, :, 0] = (itime + 1) * np.arange(1, nelements + 1, dtype='float32')

        ese_obj = SimpleTableResults(
            subcase_id=1,
            headers=['Strain Energy'],
            eids=np.arange(nelements),
            eid_max=nelements,
            scalars=data,
            methods=['Strain Energy'],
            data_format='%.4g',
            location='centroid',
            uname='Strain Energy (ESE)',
        )
        icase0 = max(gui.result_cases) + 1
        for itime, tval in enumerate(times):
            gui.result_cases[icase0 + itime] = (
                ese_obj, (1, (itime, 0, f'time = {tval} sec')))

        series_list = collect_dynamic_series(gui)
        ese_series = [s for s in series_list if 'Strain Energy' in s.label]
        self.assertEqual(len(ese_series), 1)
        series = ese_series[0]
        self.assertEqual(series.domain, 'time')
        self.assertEqual(series.location, 'centroid')
        np.testing.assert_allclose(series.x_values, times)

        eid0 = int(gui.element_ids[0])
        curves = extract_series_curve(series, np.array([eid0]), gui.element_ids,
                                      component=series.components[0])
        np.testing.assert_allclose(curves[eid0], [1.0, 2.0, 3.0, 4.0])


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
