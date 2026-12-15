"""
tests the Load Case Combination plugin (nastran and nastran3)
"""
import os
import shutil
import tempfile
import unittest

import numpy as np
from qtpy.QtCore import Qt

import pyNastran
from pyNastran.op2.op2 import read_op2
from pyNastran.gui.headless import create_headless_gui, load_model, load_results
from pyNastran.gui.menus.load_combination.load_combination import (
    GeneratedCase, combine_into_gui, default_title, expand_factors,
    get_file_labels, read_static_subcases)

PKG_PATH = pyNastran.__path__[0]
MODEL_PATH = os.path.join(PKG_PATH, '..', 'models', 'sol_101_elements')
BDF_FILENAME = os.path.join(MODEL_PATH, 'static_solid_shell_bar.bdf')
OP2_FILENAME = os.path.join(MODEL_PATH, 'static_solid_shell_bar.op2')
LABEL = 'static_solid_shell_bar.op2'
LABEL2 = 'static_solid_shell_bar.op2 (2)'


class TestLoadCombination(unittest.TestCase):
    def test_load_combination_helpers(self):
        """
        Tests the titles, file labels and generated case expansion (exact)
        """
        self.assertEqual(default_title({('a.op2', 1): 1.5, ('a.op2', 2): 1.0}), '1.5*S1 + 1*S2')
        self.assertEqual(default_title({('a.op2', 1): 1.5, ('b.op2', 1): 1.0}, nfiles=2),
                         '1.5*a:S1 + 1*b:S1')
        self.assertEqual(default_title({('Generated 4', 4): 2.0}), '2*G4')

        labels = get_file_labels([os.path.join('x', 'a.op2'), os.path.join('y', 'a.op2'),
                                  os.path.join('y', 'b.op2')])
        self.assertEqual(list(labels), ['a.op2', 'a.op2 (2)', 'b.op2'])

        generated = {4: GeneratedCase('g4', '1.5*S1 + 1*S2',
                                      {('a.op2', 1): 1.5, ('a.op2', 2): 1.0})}
        expanded = expand_factors({('Generated 4', 4): 2.0, ('a.op2', 1): 1.0,
                                   ('a.op2', 2): -2.0}, generated)
        self.assertEqual(expanded, {('a.op2', 1): 4.0})

    def test_load_combination_gui(self):
        """
        Tests the Load Case Combination dialog and combine_into_gui

         - the static subcases and the default new subcase id/title
         - 2*S1: displacements, plate oxx/von Mises/omax are 2x and the plate
           angle is unchanged (rtol=1e-5; float32 OP2 data)
         - the combined subcase's cases are added to the GUI (both formats)
         - a combination is added to the table as 'Generated <id>' and can be
           combined again (2*G2 = 3*S1; rtol=1e-5)
         - a 2nd results file that also has a subcase 1 (same name, other
           folder) gets its own rows; 1*file1:S1 + 2*file2:S1 = 3*S1 (rtol=1e-5)
         - mismatched results (file 2 missing a node) raise a ValueError that
           names the table; the dialog logs it and loads nothing (no NaN)
         - errors: no nonzero factor, a subcase id that's already used, and a
           bad factor are logged (on_combine returns False)
        """
        base = read_op2(OP2_FILENAME, combine=True, build_dataframe=False, debug=None)
        disp0 = base.displacements[1].data
        stress0 = base.op2_results.stress.cquad4_stress[1].data

        for geometry_format in ['nastran', 'nastran3']:
            gui = create_headless_gui(400, 300, default_settings=True)
            load_model(gui, BDF_FILENAME, OP2_FILENAME, input_format=geometry_format)
            model, subcases = read_static_subcases(OP2_FILENAME, gui.log)
            self.assertEqual(list(subcases), [1])
            models = {LABEL: model}

            ncases0 = len(gui.result_cases)
            combined = combine_into_gui(gui, models, {(LABEL, 1): 2.0}, 2)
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
                combine_into_gui(gui, models, {(LABEL, 1): 0.0}, 3)
            with self.assertRaises(ValueError):
                combine_into_gui(gui, models, {(LABEL, 1): 1.0}, 1)

            # the dialog
            window = gui.modules['load_combination'].set_menu()
            self.assertEqual(list(window.subcases), [(LABEL, 1)])
            self.assertEqual(window.subcase_spin.value(), 2)
            window.set_factors({(LABEL, 1): 1.5})
            self.assertEqual(window.get_factors(), {(LABEL, 1): 1.5})
            ncases1 = len(gui.result_cases)
            self.assertTrue(window.on_combine())
            self.assertGreater(len(gui.result_cases), ncases1)
            self.assertEqual(list(window.subcases), [(LABEL, 1), ('Generated 2', 2)])
            self.assertEqual(window.table.item(1, 1).text(), 'Generated 2 = 1.5*S1')
            self.assertEqual(window.subcase_spin.value(), 3)

            # a combination of a combination
            window.set_factors({('Generated 2', 2): 2.0})
            self.assertTrue(window.on_combine())
            self.assertEqual(window.generated[3].factors, {(LABEL, 1): 3.0})
            self.assertEqual(window.generated[3].equation, '2*G2')

            window.table.item(0, 4).setText('abc')
            window.table.item(0, 0).setCheckState(Qt.Checked)
            self.assertFalse(window.on_combine())
            window.table.item(0, 4).setText('1.0')

            # a 2nd results file with the same name and a subcase 1
            with tempfile.TemporaryDirectory() as dirname:
                op2_filename2 = os.path.join(dirname, os.path.basename(OP2_FILENAME))
                shutil.copyfile(OP2_FILENAME, op2_filename2)
                load_results(gui, op2_filename2)
                self.assertTrue(window.update_results())
                self.assertEqual(list(window.subcases),
                                 [(LABEL, 1), (LABEL2, 1), ('Generated 2', 2), ('Generated 3', 3)])
                self.assertEqual(window.subcase_spin.value(), 4)
                window.set_factors({(LABEL, 1): 1.0, (LABEL2, 1): 2.0})
                window.title_edit.setText('')
                ncases2 = len(gui.result_cases)
                self.assertTrue(window.on_combine())
                self.assertGreater(len(gui.result_cases), ncases2)
                self.assertEqual(window.generated[4].title,
                                 '1*static_solid_shell_bar:S1 + 2*static_solid_shell_bar (2):S1')
                combined = combine_into_gui(gui, window.models, window.generated[4].factors, 5)
                disp = _get_result(combined.displacements, 5).data
                np.testing.assert_allclose(disp, 3. * disp0, rtol=1e-5, atol=1e-12)

                # mismatched results (a node is missing) are an error, not NaN
                disp2 = window.models[LABEL2].displacements[1]
                disp2.data = disp2.data[:, :-1, :]
                disp2.node_gridtype = disp2.node_gridtype[:-1, :]
                with self.assertRaisesRegex(ValueError, 'mismatched results: displacements'):
                    combine_into_gui(gui, window.models, {(LABEL, 1): 1.0, (LABEL2, 1): 1.0}, 5)
                window.set_factors({(LABEL, 1): 1.0, (LABEL2, 1): 1.0})
                ncases3 = len(gui.result_cases)
                self.assertFalse(window.on_combine())
                self.assertEqual(len(gui.result_cases), ncases3)
                self.assertNotIn(window.subcase_spin.value(), window.generated)
            window.close()


def _get_result(res_dict: dict, subcase_id: int):
    """the result of a subcase (int or 7-part tuple key)"""
    for key, obj in res_dict.items():
        if (key[0] if isinstance(key, tuple) else key) == subcase_id:
            return obj
    raise KeyError(subcase_id)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
