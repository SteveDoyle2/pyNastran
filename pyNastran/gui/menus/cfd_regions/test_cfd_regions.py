"""tests the CFD Regions menu in the real MainWindow (requires qtpy)"""
import os
import tempfile
import unittest

import numpy as np
from qtpy.QtCore import Qt

from pyNastran.gui.menus.test.test_gui_menu import UsesQApplication
from pyNastran.gui.main_window import MainWindow, _annotate_plugin_tool_text
from pyNastran.utils.convert import convert_pressure
from pyNastran.gui.menus.cfd_regions.cfd_regions import (
    ICOL_SHOW, CfdRegionsWindow, get_default_pressure_kind)
from pyNastran.gui.menus.cfd_regions.cfd_regions_object import get_pressure_scale
from pyNastran.converters.fluent.fluent_io import FluentIO
from pyNastran.converters.fluent.test_fluent_gui import _two_element_cp_model


def _make_gui(tmp_dir: str, is_groups: bool) -> MainWindow:
    """a gui with default settings that doesn't read ~/pyNastranGUI.json"""
    inputs = {
        'debug': False, 'is_groups': is_groups, 'is_gui': False, 'log': None,
        'geomscript': None, 'postscript': None, 'format': None,
        'user_points': None, 'user_geom': None,
        'user_formats_filename': os.path.join(tmp_dir, 'missing.json'),
    }
    gui = MainWindow(inputs)
    gui.is_gui = False
    gui.settings.reset_settings(resize=False, reset_dim_max=False)
    return gui


class TestCfdRegions(UsesQApplication):
    def test_cfd_regions_window(self):
        """
        Two-element Fluent model (region 10: quad, region 20: tri), with
        groups off (the default) and on

        Tests:
         - CFD Regions... is a plugin in the Tools menu, only shown while
           a Fluent/Cart3D model is loaded
         - the element mask is built on demand without groups
         - unchecking Show hides the region; the main grid isn't overwritten
         - switching between every result case keeps the region hidden
         - Sum Shown Loads sums only the shown regions; after the first sum,
           showing/hiding a region re-sums automatically
         - Rotate About x by 45 deg transforms the summed loads without a
           re-sum and draws the x', y', z' axes
         - a reload with no filter shows everything again
         - the Force/Moment labels show the GUI units (lbf, in-lbf)
         - a dimensional Pressure uses a unitless scale; Cp switches q to
           psf, which is converted to lbf/in^2 (q=288 psf = 2 psi)
        Tolerance: exact cell counts; np.allclose defaults for the loads
        """
        with tempfile.TemporaryDirectory() as tmp_dir:
            for is_groups in [False, True]:
                gui = _make_gui(tmp_dir, is_groups)
                cfd_text = _annotate_plugin_tool_text(
                    [('cfd_regions', 'CFD Regions...')], gui.modules['cfd_regions'])[0][1]
                tools_actions = [action.text() for action in gui.menu_tools.actions()]
                assert cfd_text not in tools_actions, tools_actions

                FluentIO(gui).load_fluent_geometry(_two_element_cp_model())
                # on_load_geometry sets the format and rebuilds the Tools menu
                gui.format = 'fluent'
                gui.update_tools_menu()
                tools_actions = [action.text() for action in gui.menu_tools.actions()]
                assert cfd_text in tools_actions, tools_actions
                cfd = gui.cfd_regions_obj
                assert cfd is gui.modules['cfd_regions']
                assert _ncells_shown(gui) == 2

                gui.actions['cfd_regions'].trigger()
                win = cfd._window
                assert win is not None and cfd._window_shown

                # hide region 10
                win.table.item(0, ICOL_SHOW).setCheckState(Qt.Unchecked)
                assert np.array_equal(cfd.visible_regions, [20]), cfd.visible_regions
                assert _ncells_shown(gui) == 1
                assert gui.grid.GetNumberOfCells() == 2

                # every result keeps it hidden
                for icase in sorted(gui.result_cases):
                    (unused_obj, (unused_i, name)) = gui.result_cases[icase]
                    gui._set_case(name, icase, skip_click_check=True, explicit=True)
                    assert _ncells_shown(gui) == 1, (is_groups, name)

                # sum the shown regions; the units are scaled m -> in
                area_factor = float(gui.scale_length(np.ones(1))[0]) ** 2
                assert win.force_label.text() == 'Force (lbf):', win.force_label.text()
                assert win.moment_label.text() == 'Moment (in-lbf):', win.moment_label.text()
                win.pressure_pulldown.setCurrentText('Pressure')
                assert win.get_scale_units() == ''
                assert win.scale_label.text() == 'Scale:'
                assert win.on_sum_loads()
                assert np.allclose(cfd.force, [0., 0., 25000. * area_factor]), cfd.force
                assert gui.geometry_actors['cfd_summation_point'].GetVisibility()

                # showing region 10 re-sums
                win.table.item(0, ICOL_SHOW).setCheckState(Qt.Checked)
                assert np.allclose(cfd.force, [0., 0., 126325. * area_factor]), cfd.force
                assert win.force_edits[2].text() == f'{126325. * area_factor:.6g}'

                # Cp * q: q=288 psf -> 2 psi on an inch model
                win.pressure_pulldown.setCurrentText('Pressure Coefficient')
                assert win.get_scale_units() == 'psf'
                assert win.scale_label.text() == 'q:'
                win.scale_edit.setText('288.')
                assert win.on_sum_loads()
                assert np.allclose(cfd.force, [0., 0., 2.0 * 0.75 * area_factor]), cfd.force
                win.scale_edit.setText('1.0')
                win.pressure_pulldown.setCurrentText('Pressure')
                assert win.get_scale_units() == ''

                # rotate the summed loads 45 deg about x (no re-sum)
                force = cfd.force.copy()
                win.rotation_axis_pulldown.setCurrentText('x')
                win.rotation_angle_edit.setText('45')
                win.rotation_angle_edit.editingFinished.emit()
                c = np.sqrt(0.5)
                force_rotated = [0., force[2] * c, force[2] * c]
                assert np.allclose(cfd.force_rotated, force_rotated), cfd.force_rotated
                assert win.force_rotated_edits[1].text() == f'{force[2] * c:.6g}'
                assert win.force_rotated_label.text() == "Force' (lbf):"
                assert gui.axes['cfd_summation_axes'].GetVisibility()
                # a re-sum keeps the rotation
                assert win.on_sum_loads()
                assert np.allclose(cfd.rotation_matrix[:, 1], [0., c, c]), cfd.rotation_matrix

                win._set_column(ICOL_SHOW, False)
                assert _ncells_shown(gui) == 0
                assert win.force_edits[2].text() == ''
                assert win.force_rotated_edits[2].text() == ''
                win._set_column(ICOL_SHOW, True)
                assert _ncells_shown(gui) == 2

                # reload with a filter, then without one
                gui.settings.other_settings.cart3d_fluent_remove = (10,)
                FluentIO(gui).load_fluent_geometry(_two_element_cp_model())
                assert _ncells_shown(gui) == 1
                gui.settings.other_settings.cart3d_fluent_remove = ()
                FluentIO(gui).load_fluent_geometry(_two_element_cp_model())
                assert _ncells_shown(gui) == 2
                win.close()
                assert not cfd._window_shown


class TestPressureKinds(UsesQApplication):
    def test_cfd_regions_window_pressure_kinds(self):
        """
        The q/Pref/Scale input follows the result kind from the loader
        (no main window)

        Tests:
         - cp -> 'q:' in psf; nondimensional (Cart3D) -> 'Pref:' in psf;
           pressure -> 'Scale:' unitless
         - a dimensional result scaled by a pressure is labeled 'q:'
         - Force/Moment labels use the GUI units (N, m-N)
         - a missing kind is guessed from the name
        Tolerance: exact strings
        """
        data = {
            'font_size': 8, 'region_ids': np.array([1, 2]),
            'visible_regions': np.array([1, 2]),
            'pressure_names': ['Cp', 'Pressure', 'p'],
            'pressure_kinds': {'Cp': 'cp', 'Pressure': 'nondimensional',
                               'p': 'pressure'},
            'xyz_sum': np.zeros(3), 'units_length': 'm', 'units_force': 'N',
            'clicked_ok': False, 'close': False,
        }
        win = CfdRegionsWindow(data, win_parent=None)
        assert win.force_label.text() == 'Force (N):'
        assert win.moment_label.text() == 'Moment (m-N):'
        for name, label, units in [('Cp', 'q:', 'psf'),
                                   ('Pressure', 'Pref:', 'psf'),
                                   ('p', 'Scale:', ''),
                                   ('Cp', 'q:', 'psf')]:
            win.pressure_pulldown.setCurrentText(name)
            assert win.scale_label.text() == label, (name, win.scale_label.text())
            assert win.get_scale_units() == units, (name, win.get_scale_units())

        win.pressure_pulldown.setCurrentText('p')
        win.scale_units_pulldown.setCurrentText('psi')
        assert win.scale_label.text() == 'q:'

        assert get_default_pressure_kind('Pressure Coefficient') == 'cp'
        assert get_default_pressure_kind('Cp') == 'cp'
        assert get_default_pressure_kind('Pressure') == 'pressure'
        win.close()


class TestPressureScale(unittest.TestCase):
    def test_get_pressure_scale(self):
        """
        Tests q -> force/length^2 of the GUI units
         - unitless is used as is
         - 3040 psf on in/lbf -> 3040/144 lbf/in^2
         - 1 psi on in/lbf -> 1
         - 1 Pa on m/N -> 1; 1 kPa on mm/N -> 1e-3 (N/mm^2 = MPa)
         - 1 psf on ft/kN -> 4.448222e-3
        Tolerance: rtol=1e-6 (the lbf<->N factor has 7 digits)
        """
        assert get_pressure_scale(3040., '', 'in', 'lbf') == 3040.
        cases = [
            (3040., 'psf', 'in', 'lbf', 3040. / 144.),
            (1., 'psi', 'in', 'lbf', 1.),
            (1., 'Pa', 'm', 'N', 1.),
            (1., 'kPa', 'mm', 'N', 1e-3),
            (1., 'psf', 'ft', 'kN', 4.4482216e-3),
            (1., 'MPa', 'in', 'lbf', convert_pressure(1., 'MPa', 'psi')),
        ]
        for q, q_units, length, force, expected in cases:
            factor = get_pressure_scale(q, q_units, length, force)
            assert np.isclose(factor, expected, rtol=1e-6), (q_units, length, force, factor, expected)


def _ncells_shown(gui: MainWindow) -> int:
    """the number of cells that are actually drawn"""
    return gui.grid_mapper.GetInput().GetNumberOfCells()


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
