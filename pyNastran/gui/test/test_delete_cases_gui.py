"""tests deleting result cases (Results sidebar -> right click -> Delete)"""
import os
import unittest

import pyNastran
from pyNastran.gui.headless import create_headless_gui, load_model

PKG_PATH = pyNastran.__path__[0]
MODEL_PATH = os.path.join(PKG_PATH, '..', 'models', 'sol_101_elements')


def _result_name(gui, icase: int) -> str:
    """gets the result name of a case"""
    unused_obj, (unused_i, res_name) = gui.result_cases[icase]
    return res_name


class TestDeleteCases(unittest.TestCase):
    def test_delete_cases(self):
        """
        Tests delete_cases on static_solid_shell_bar (exact checks; no tolerances)

         - icase is the result_cases key, not a position in case_keys, so
           after deleting a case, selecting a later case shows that case
           (not its neighbor) and the last case doesn't raise IndexError
         - cycling forward/backward skips the deleted case
         - deleting the shown case clears it and moves to the next case
         - deleting every case doesn't crash
        """
        gui = create_headless_gui(400, 300, default_settings=True)
        load_model(gui, os.path.join(MODEL_PATH, 'static_solid_shell_bar.bdf'),
                   os.path.join(MODEL_PATH, 'static_solid_shell_bar.op2'))
        names = {icase: _result_name(gui, icase) for icase in gui.case_keys}
        icase_last = max(gui.case_keys)
        assert gui.case_keys[:6] == [0, 1, 2, 3, 4, 5], gui.case_keys[:6]

        gui.delete_cases([3], ask=False)
        self.assertNotIn(3, gui.case_keys)
        self.assertNotIn(3, gui.result_cases)

        # selecting a case after the hole shows that case
        gui.cycle_results_explicit(5, explicit=True)
        self.assertEqual(gui.icase, 5)
        self.assertEqual(gui.get_name_result_data(5)[0], names[5])
        gui.cycle_results_explicit(icase_last, explicit=True)
        self.assertEqual(gui.icase, icase_last)

        # cycling skips the hole
        gui.cycle_results_explicit(2, explicit=True)
        gui.on_cycle_results()
        self.assertEqual(gui.icase, 4)
        gui.on_cycle_results()
        self.assertEqual(gui.icase, 5)
        gui.on_rcycle_results()
        gui.on_rcycle_results()
        self.assertEqual(gui.icase, 2)

        # delete the shown case -> next remaining case
        gui.cycle_results_explicit(10, explicit=True)
        gui.delete_cases([10], ask=False)
        self.assertEqual(gui.icase, 11)
        self.assertEqual(gui.res_widget.icase, 11)

        gui.delete_cases(list(gui.case_keys), ask=False)
        self.assertEqual(len(gui.case_keys), 0)
        self.assertEqual(len(gui.result_cases), 0)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
