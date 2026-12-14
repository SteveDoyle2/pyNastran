"""
tests the V-g/V-f plugin (flutter plot, flutter mode shapes)
"""
import os
import unittest

import numpy as np
from qtpy.QtCore import QItemSelectionModel

import pyNastran
from pyNastran.op2.op2 import OP2
from pyNastran.gui.headless import create_headless_gui, load_model
from pyNastran.gui.menus.vg_vf.vg_vf import (
    read_flutter_f06, get_flutter_eigenvectors, make_flutter_modes,
    IMODE, IVELOCITY, IFREQ, IEIGR, IEIGI)

PKG_PATH = pyNastran.__path__[0]
MODEL_PATH = os.path.join(PKG_PATH, '..', 'models')
BAH_PATH = os.path.join(MODEL_PATH, 'aero', 'bah_plane')


def _complex_scale_error(actual: np.ndarray, expected: np.ndarray) -> float:
    """max(|c*actual - expected|) / max(|expected|) with the best complex scale c"""
    actual = actual.ravel()
    expected = expected.ravel()
    scale = np.vdot(actual, expected) / np.vdot(actual, actual)
    return np.abs(scale * actual - expected).max() / np.abs(expected).max()


class TestVgVf(unittest.TestCase):
    def test_flutter_modes(self):
        """
        Tests the flutter mode shapes of an NX PK flutter subcase (bah_plane3_nx)

         - the NX f06 (eigenvectors before the summary, no velocity;
           first subcase is 3) has 8 eigenvectors at V=450
         - each eigenvector is matched to the summary mode with the same
           eigenvalue (atol=1e-4 rad/s); freq = eigi/(2*pi) (rtol=1e-4)
         - phi @ q matches Nastran's complex eigenvectors (BOUGV1), up to a
           complex scale (rtol=1e-5; the f06 has 6 digits)
        """
        f06_filename = os.path.join(BAH_PATH, 'bah_plane3_nx.f06')
        op2_filename = os.path.join(BAH_PATH, 'bah_plane3_nx.op2')
        model = OP2(debug=None)
        model.log.level = 'warning'
        model.read_op2(op2_filename, combine=True)

        responses = read_flutter_f06(f06_filename, 'si', 'si', model.log)
        self.assertEqual(list(responses), [3])
        response = responses[3]
        rows = get_flutter_eigenvectors(response)
        self.assertEqual(rows.shape, (8, 9))
        np.testing.assert_allclose(rows[:, IVELOCITY], 450.)
        np.testing.assert_allclose(rows[:, IFREQ], rows[:, IEIGI] / (2 * np.pi),
                                   rtol=1e-4, atol=1e-6)
        imodes = np.searchsorted(response.modes, rows[:, IMODE].astype('int32'))
        np.testing.assert_allclose(response.results[imodes, 0, response.ieigr], rows[:, IEIGR],
                                   atol=1e-4)

        model_out = make_flutter_modes(model, response, rows, subcase_id=10)
        actual = model_out.eigenvectors[10]
        self.assertEqual(actual.data.shape, (8, 519, 6))
        np.testing.assert_array_equal(actual.modes, np.arange(1, 9))
        expected = model.eigenvectors[(3, 9, 1, 0, 0, '', '')]
        for i, (eigr, eigi) in enumerate(rows[:, [IEIGR, IEIGI]]):
            j = np.argmin(np.abs(np.array(expected.eigrs) + 1j * np.array(expected.eigis) -
                                 (eigr + 1j * eigi)))
            error = _complex_scale_error(actual.data[i], expected.data[j])
            self.assertLess(error, 1e-5, msg=f'eigenvector {i}')

    def test_vg_vf_gui(self):
        """
        Tests the V-g/V-f dialog (nastran and nastran3; bah_plane3_nx)

         - the f06 next to the OP2 is loaded; subcase 3 has 8 eigenvectors
         - selecting 2 rows and Show Flutter Mode loads a new subcase (the
           OP2's max + 1) with 2 complex modes and shows its 1st mode
         - the next new subcase id is 1 more
        """
        bdf_filename = os.path.join(BAH_PATH, 'bah_plane3_nx.bdf')
        op2_filename = os.path.join(BAH_PATH, 'bah_plane3_nx.op2')
        for geometry_format in ['nastran', 'nastran3']:
            gui = create_headless_gui(400, 300, default_settings=True)
            load_model(gui, bdf_filename, op2_filename, input_format=geometry_format)
            window = gui.modules['vg_vf'].set_menu()
            self.assertIsNotNone(window, msg=geometry_format)
            self.assertTrue(window.f06_edit.text().endswith('bah_plane3_nx.f06'))
            self.assertEqual(window.subcase_combo.currentData(), 3)
            self.assertEqual(window.table.rowCount(), 8)
            self.assertIn('tas', [window.plot_type_combo.itemText(i)
                                  for i in range(window.plot_type_combo.count())])
            subcase_out = window.subcase_out_spin.value()
            self.assertEqual(subcase_out, 4)

            selection = window.table.selectionModel()
            for irow in (2, 3):
                index = window.table.model().index(irow, 0)
                selection.select(index, QItemSelectionModel.Select | QItemSelectionModel.Rows)
            self.assertEqual(len(window.selected_rows()), 2)
            icase = window.on_show_flutter_mode()
            self.assertIsNotNone(icase, msg=geometry_format)
            self.assertEqual(gui.icase, icase)
            obj, (i, unused_name) = gui.result_cases[icase]
            self.assertEqual(obj.subcase_id, subcase_out)
            self.assertEqual(i, 0)
            self.assertEqual(window.subcase_out_spin.value(), subcase_out + 1)

            # the x-axis can change
            window.plot_type_combo.setCurrentText('kfreq')
            window.close()


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
