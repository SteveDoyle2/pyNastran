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

    def test_load_results_after_delete(self):
        """
        Loading results after a delete appends new case ids (exact checks)

         - deleted cases leave holes in the keys, so the new cases start
           after the largest key (not at len(result_cases), which would
           overwrite the last cases)
         - the kept cases are unchanged (the last case is the same object)
        """
        gui = create_headless_gui(400, 300, default_settings=True)
        op2_filename = os.path.join(MODEL_PATH, 'static_solid_shell_bar.op2')
        load_model(gui, os.path.join(MODEL_PATH, 'static_solid_shell_bar.bdf'), op2_filename)
        icases0 = sorted(gui.result_cases)
        icase_last = icases0[-1]
        obj_last = gui.result_cases[icase_last]
        gui.delete_cases([icases0[3], icases0[4]], ask=False)

        icases1 = set(gui.result_cases)
        gui.on_load_results(op2_filename)
        self.assertIs(gui.result_cases[icase_last], obj_last)
        new_icases = sorted(set(gui.result_cases) - icases1)
        self.assertTrue(new_icases)
        self.assertGreater(new_icases[0], icase_last)
        self.assertEqual(len(gui.result_cases), len(icases1) + len(new_icases))

    def test_replace_cases_rename(self):
        """
        Reloads results onto the existing case ids and renames the sidebar
        (exact checks)

         - replace_cases: the reloaded results take the old case ids (no new
           keys) and the replaced shown case can be shown again
         - update_form_names: renames by case id and by row path (folders);
           the form keeps its shape (case ids, order) and the expanded rows
         - get/set_sidebar_state survive set_form's rebuild
        """
        gui = create_headless_gui(400, 300, default_settings=True)
        op2_filename = os.path.join(MODEL_PATH, 'static_solid_shell_bar.op2')
        load_model(gui, os.path.join(MODEL_PATH, 'static_solid_shell_bar.bdf'), op2_filename)
        nform = len(gui.get_form())
        icases0 = set(gui.result_cases)
        gui.on_load_results(op2_filename)
        icases1 = sorted(set(gui.result_cases) - icases0)
        nform1 = len(gui.get_form())
        gui.cycle_results_explicit(icases1[0], explicit=True)

        gui.res_widget.result_case_window.tree_view.expandAll()
        state = gui.get_sidebar_state()
        self.assertTrue(state['expanded'])
        gui.on_load_results(op2_filename)  # the reload
        icases2 = sorted(set(gui.result_cases) - icases0 - set(icases1))
        self.assertEqual(len(icases2), len(icases1))
        objs2 = [gui.result_cases[icase] for icase in icases2]
        del gui.get_form()[nform1:]  # the reload's sidebar nodes

        gui.replace_cases(dict(zip(icases2, icases1)))
        self.assertEqual(sorted(gui.result_cases), sorted(icases0 | set(icases1)))
        for icase, obj in zip(icases1, objs2):
            self.assertIs(gui.result_cases[icase], obj)
        gui.cycle_results_explicit(icases1[0], explicit=True)
        self.assertEqual(gui.icase, icases1[0])
        # the reload's set_form collapsed the tree; put the view back
        gui.set_form(gui.get_form())
        gui.set_sidebar_state(state)
        self.assertEqual(gui.get_sidebar_state()['expanded'], state['expanded'])

        shape = _form_shape(gui.get_form())
        nrenamed = gui.update_form_names({icases1[0]: 'renamed case', (nform,): 'renamed folder'})
        self.assertEqual(nrenamed, 2)
        form = gui.get_form()
        self.assertEqual(_form_shape(form), shape)
        self.assertEqual(form[nform][0], 'renamed folder')
        self.assertIn('renamed case', _form_names(form))
        self.assertEqual(gui.get_sidebar_state()['expanded'], state['expanded'])

        gui.set_form(form)  # a rebuild collapses the tree...
        self.assertEqual(gui.get_sidebar_state()['expanded'], [])
        gui.set_sidebar_state(state)  # ...and the state puts it back
        self.assertEqual(gui.get_sidebar_state()['expanded'], state['expanded'])


def _form_shape(nodes: list) -> list:
    """a sidebar form without its names: [(icase, children), ...]"""
    return [(icase, _form_shape(children)) for unused_name, icase, children in nodes]


def _form_names(nodes: list) -> list[str]:
    """every name in a sidebar form"""
    names = []
    for name, unused_icase, children in nodes:
        names.append(name)
        names.extend(_form_names(children))
    return names


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
