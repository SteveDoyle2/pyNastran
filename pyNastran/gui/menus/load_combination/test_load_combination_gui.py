"""
tests the Load Case Combination plugin (nastran and nastran3)
"""
import os
import unittest

import numpy as np

import pyNastran
from pyNastran.op2.op2 import read_op2
from pyNastran.gui.headless import create_headless_gui, load_model
from pyNastran.gui.menus.load_combination.load_combination import (
    combine_into_gui, default_title, read_static_subcases)

PKG_PATH = pyNastran.__path__[0]
MODEL_PATH = os.path.join(PKG_PATH, '..', 'models', 'sol_101_elements')
BDF_FILENAME = os.path.join(MODEL_PATH, 'static_solid_shell_bar.bdf')
OP2_FILENAME = os.path.join(MODEL_PATH, 'static_solid_shell_bar.op2')


class TestLoadCombination(unittest.TestCase):
    def test_load_combination_gui(self):
        """
        Tests the Load Case Combination dialog and combine_into_gui

         - the static subcases and the default new subcase id/title
         - 2*S1: displacements, plate oxx/von Mises/omax are 2x and the plate
           angle is unchanged (rtol=1e-5; float32 OP2 data)
         - the combined subcase's cases are added to the GUI (both formats)
         - errors: no nonzero factor, a subcase id that's already used, and a
           bad factor are logged (on_combine returns False)
        """
        base = read_op2(OP2_FILENAME, combine=True, build_dataframe=False, debug=None)
        disp0 = base.displacements[1].data
        stress0 = base.op2_results.stress.cquad4_stress[1].data
        self.assertEqual(default_title({1: 1.5, 2: 1.0}), '1.5*S1 + 1*S2')

        for geometry_format in ['nastran', 'nastran3']:
            gui = create_headless_gui(400, 300, default_settings=True)
            load_model(gui, BDF_FILENAME, OP2_FILENAME, input_format=geometry_format)
            model, subcases = read_static_subcases(OP2_FILENAME, gui.log)
            self.assertEqual(list(subcases), [1])

            ncases0 = len(gui.result_cases)
            combined = combine_into_gui(gui, model, {1: 2.0}, 2)
            self.assertGreater(len(gui.result_cases), ncases0, msg=geometry_format)
            disp = _get_result(combined.displacements, 2).data
            np.testing.assert_allclose(disp, 2. * disp0, rtol=1e-5, atol=1e-12)
            stress = _get_result(combined.op2_results.stress.cquad4_stress, 2).data
            # oxx, omax, von_mises scale; angle doesn't
            for icol in [1, 5, 7]:
                np.testing.assert_allclose(stress[..., icol], 2. * stress0[..., icol],
                                           rtol=1e-5, atol=1e-3)
            np.testing.assert_allclose(stress[..., 4], stress0[..., 4], atol=1e-3)

            with self.assertRaises(ValueError):
                combine_into_gui(gui, model, {1: 0.0}, 3)
            with self.assertRaises(ValueError):
                combine_into_gui(gui, model, {1: 1.0}, 1)

            # the dialog
            window = gui.modules['load_combination'].set_menu()
            self.assertEqual(window.subcase_spin.value(), 2)
            window.set_factors({1: 1.5})
            self.assertEqual(window.get_factors(), {1: 1.5})
            ncases1 = len(gui.result_cases)
            self.assertTrue(window.on_combine())
            self.assertGreater(len(gui.result_cases), ncases1)
            self.assertEqual(window.subcase_spin.value(), 3)
            window.table.item(0, 3).setText('abc')
            self.assertFalse(window.on_combine())
            window.close()


def _get_result(res_dict: dict, subcase_id: int):
    """the result of a subcase (int or 7-part tuple key)"""
    for key, obj in res_dict.items():
        if (key[0] if isinstance(key, tuple) else key) == subcase_id:
            return obj
    raise KeyError(subcase_id)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
