"""Unit tests for shared Nastran / NastranV OP2 complex and random result loading."""
import pathlib
import unittest
import numpy as np
try:
    import scipy
    IS_SCIPY = True
except ModuleNotFoundError:  # pragma: no cover
    IS_SCIPY = False

import pyNastran
from pyNastran.op2.op2 import read_op2
if IS_SCIPY:
    from pyNastran.gui.testing_methods import FakeGUIMethods
    from pyNastran.converters.nastran.gui.nastran_io import NastranIO
    from pyNastran.bdfv.nastran_io3 import NastranV
from pyNastran.converters.nastran.gui.result_objects.simple_table_results import (
    SimpleTableResults)
from pyNastran.converters.nastran.gui.result_objects.layered_table_results import (
    LayeredTableResults)

PKG_PATH = pathlib.Path(pyNastran.__path__[0])
MODEL_PATH = PKG_PATH / '..' / 'models'


if IS_SCIPY:
    class _ClassicNastranGUI(FakeGUIMethods):
        def __init__(self):
            FakeGUIMethods.__init__(self, inputs={'debug': False})
            self.nastran_io = NastranIO(self)
            self.nastran_io.stop_on_failure = True
            self.stop_on_failure = True
            self.build_fmts(['nastran'], stop_on_failure=True)

        def load_nastran_geometry(self, *args, **kwargs):
            return self.nastran_io.load_nastran_geometry(*args, **kwargs)

        def load_nastran_results(self, *args, **kwargs):
            return self.nastran_io.load_nastran_results(*args, **kwargs)


    class _VectorNastranGUI(NastranV, FakeGUIMethods):
        def __init__(self):
            FakeGUIMethods.__init__(self, inputs={'debug': False})
            NastranV.__init__(self, self)
            self.stop_on_failure = True
            self.build_fmts(['nastranv'], stop_on_failure=True)


def _load_both(bdf_rel: str, op2_rel: str):
    bdf = str(MODEL_PATH / bdf_rel)
    op2 = str(MODEL_PATH / op2_rel)

    gui_classic = _ClassicNastranGUI()
    gui_classic.load_nastran_geometry(bdf)
    gui_classic.load_nastran_results(op2)

    gui_vec = _VectorNastranGUI()
    gui_vec.load_nastranv_geometry(bdf)
    gui_vec.load_nastranv_results(op2)
    return gui_classic, gui_vec


def _collect_folder_names(form) -> set[str]:
    names: set[str] = set()
    for item in form:
        if isinstance(item, tuple) and len(item) == 3:
            name, icase, children = item
            if icase is None:
                names.add(name)
                names.update(_collect_folder_names(children))
    return names


def _collect_unames(gui) -> set[str]:
    return {getattr(res, 'uname', '') for res, _ in gui.result_cases.values()}


class TestComplexTableResults(unittest.TestCase):
    def test_simple_table_complex_phase_and_magnitude(self):
        scalars = np.array([[[3.0 + 4.0j, -1.0 + 0.0j]]], dtype='complex128')
        res = SimpleTableResults(
            subcase_id=1, headers=[], eids=np.array([0]), eid_max=2,
            scalars=scalars, methods=['M0', 'M1'], data_format='%.3f',
            uname='TestSimple')
        name0 = (0, 0, 'freq=10')
        name1 = (0, 1, 'freq=10')
        self.assertTrue(res.is_complex)
        self.assertEqual(res.get_phase(1, name0), 0.0)
        res.set_phase(1, name0, 45.0)
        res.set_phase(1, name1, 90.0)
        self.assertEqual(res.get_phase(1, name0), 45.0)
        self.assertEqual(res.get_phase(1, name1), 90.0)

        mag = res.get_magnitude(1, name0)
        np.testing.assert_allclose(mag[0], 5.0, rtol=1e-6)
        self.assertTrue(np.isnan(mag[1]))
        self.assertEqual(res.get_min_max(1, name0), (5.0, 5.0))

    def test_simple_table_all_nan_min_max(self):
        scalars = np.full((1, 1, 1), np.nan, dtype='float32')
        res = SimpleTableResults(
            subcase_id=1, headers=[], eids=np.array([0]), eid_max=1,
            scalars=scalars, methods=['M0'], data_format='%.3f')
        mini, maxi = res.get_min_max(1, (0, 0, ''))
        self.assertTrue(np.isnan(mini) and np.isnan(maxi))

    def test_layered_table_complex_phase_and_magnitude(self):
        scalars = np.array([[[[3.0 + 4.0j], [0.0 + 2.0j]]]], dtype='complex128')
        res = LayeredTableResults(
            subcase_id=1, headers=[], eids=np.array([0]), eid_max=2,
            scalars=scalars, methods=['Normal XX'], data_formats=['%.3e'],
            uname='TestLayered')
        name_u = (0, 0, 0, 'freq=10')
        name_l = (0, 1, 0, 'freq=10')
        self.assertTrue(res.is_complex)
        res.set_phase(1, name_u, 30.0)
        res.set_phase(1, name_l, 60.0)
        self.assertEqual(res.get_phase(1, name_u), 30.0)
        self.assertEqual(res.get_phase(1, name_l), 60.0)
        self.assertEqual(res.get_data_format(1, name_u), '%.3e')
        np.testing.assert_allclose(res.get_magnitude(1, name_u)[0], 5.0, rtol=1e-6)
        np.testing.assert_allclose(res.get_magnitude(1, name_l)[0], 2.0, rtol=1e-6)


@unittest.skipUnless(IS_SCIPY, 'requires scipy')
class TestComplexAndRandomOp2Gui(unittest.TestCase):
    def test_complex_freq_solid_shell_bar(self):
        gui_classic, gui_vec = _load_both(
            'sol_101_elements/freq_solid_shell_bar.bdf',
            'sol_101_elements/freq_solid_shell_bar.op2',
        )
        expected_unames = {
            'Displacement', 'SPC Forces', 'LoadVectors',
            'Rod Stress', 'Bar Stress', 'Beam Stress', 'Plate Stress', 'Solid Stress',
            'Rod Strain', 'Bar Strain', 'Beam Strain', 'Plate Strain', 'Solid Strain',
            'Rod Force', 'Bar Force', 'Beam Force', 'Plate Force',
        }
        for label, gui in (('nastran', gui_classic), ('nastranv', gui_vec)):
            unames = _collect_unames(gui)
            for req in expected_unames:
                self.assertIn(req, unames, f'{label} missing {req}')
            gui.cycle_results()

        # compare complex Bar Stress (Stress XX, itime=1) against OP2 in both loaders
        op2 = read_op2(str(MODEL_PATH / 'sol_101_elements/freq_solid_shell_bar.op2'),
                       combine=False, debug=False)
        key = (1, 5, 1, 0, 0, '', '')
        bar_op2 = op2.op2_results.stress.cbar_stress[key]
        bar_eid = int(bar_op2.element[0])
        expected_axial = bar_op2.data[1, 0, 4]  # 'axial' is column 4

        for label, gui in (('nastran', gui_classic), ('nastranv', gui_vec)):
            eids = np.asarray(gui.element_ids)
            irow = np.where(eids == bar_eid)[0][0]
            found = False
            for res, (i, name) in gui.result_cases.values():
                if getattr(res, 'uname', '') == 'Bar Stress' and name[0] == 1:
                    if res.methods[name[1]] == 'Stress XX':
                        fringe = res.get_fringe_result(i, name)
                        np.testing.assert_allclose(fringe[irow], expected_axial, rtol=1e-6,
                                                   err_msg=label)
                        res.set_phase(i, name, 45.0)
                        self.assertEqual(res.get_phase(i, name), 45.0)
                        found = True
                        break
            self.assertTrue(found, f'{label} did not find Bar Stress XX')

    def test_complex_tet10_solid_stress(self):
        gui_classic, gui_vec = _load_both(
            'complex/tet10/simple_example.bdf',
            'complex/tet10/simple_example.op2',
        )
        op2 = read_op2(str(MODEL_PATH / 'complex/tet10/simple_example.op2'),
                       combine=False, debug=False)
        key = (1, 5, 1, 0, 0, '', '')
        tet_op2 = op2.op2_results.stress.ctetra_stress[key]
        icent = np.where(tet_op2.element_node[:, 1] == 0)[0]
        eid0 = int(tet_op2.element_node[icent[0], 0])
        expected_oxx = tet_op2.data[1, icent[0], 0]

        for label, gui in (('nastran', gui_classic), ('nastranv', gui_vec)):
            unames = _collect_unames(gui)
            self.assertIn('Solid Stress', unames, label)
            self.assertIn('Solid Strain', unames, label)
            eids = np.asarray(gui.element_ids)
            irow = np.where(eids == eid0)[0][0]
            found = False
            for res, (i, name) in gui.result_cases.values():
                if getattr(res, 'uname', '') == 'Solid Stress' and name[0] == 1 and name[1] == 0:
                    fringe = res.get_fringe_result(i, name)
                    np.testing.assert_allclose(fringe[irow], expected_oxx, rtol=1e-6,
                                               err_msg=label)
                    found = True
                    break
            self.assertTrue(found, f'{label} did not find Solid Stress Normal XX')

    def test_complex_modes_elements(self):
        gui_classic, gui_vec = _load_both(
            'elements/modes_complex_elements.bdf',
            'elements/modes_complex_elements.op2',
        )
        for label, gui in (('nastran', gui_classic), ('nastranv', gui_vec)):
            unames = _collect_unames(gui)
            for req in ('Eigenvectors', 'Bar Stress', 'Beam Stress',
                        'Plate Stress', 'Solid Stress', 'Shear Stress',
                        'Rod Force', 'Bar Force', 'Beam Force', 'Plate Force', 'Shear Force'):
                self.assertIn(req, unames, f'{label} missing {req}')

    def test_random_rms_no_psd_crm(self):
        gui_classic, gui_vec = _load_both(
            'random/rms_tri_oesrmx1.bdf',
            'random/rms_tri_oesrmx1.op2',
        )
        op2 = read_op2(str(MODEL_PATH / 'random/rms_tri_oesrmx1.op2'),
                       combine=False, debug=False)
        rms_quad = op2.op2_results.rms.cquad4_stress[(1, 5, 1, 0, 0, '', '')]
        quad_eid = int(rms_quad.element_node[0, 0])
        expected_ovm_upper = rms_quad.data[0, 0, 3]  # ovm is column 3

        for label, gui in (('nastran', gui_classic), ('nastranv', gui_vec)):
            folders = _collect_folder_names(gui.get_form())
            for rand_folder in ('RMS', 'NO', 'PSD', 'CRM'):
                self.assertIn(rand_folder, folders, f'{label} missing {rand_folder}')
            gui.cycle_results()

            eids = np.asarray(gui.element_ids)
            irow = np.where(eids == quad_eid)[0][0]
            found_ovm = False
            for res, (i, name) in gui.result_cases.values():
                if (isinstance(res, LayeredTableResults) and
                        res.uname == 'Plate Stress' and
                        'von Mises' in res.methods and
                        name[0] == 0 and name[1] == 0 and
                        res.methods[name[2]] == 'von Mises'):
                    fringe = res.get_fringe_result(i, name)
                    np.testing.assert_allclose(fringe[irow], expected_ovm_upper, rtol=1e-6,
                                               err_msg=label)
                    found_ovm = True
                    break
            self.assertTrue(found_ovm, f'{label} did not find RMS Plate Stress von Mises')

    def test_random_same_key_rms_psd_crm_no(self):
        """random_test_bar_plus_tri.op2 has RMS, NO, PSD, and CRM all on key (1, 5, 1, ...)."""
        gui_classic, gui_vec = _load_both(
            'random/random_test_bar_plus_tri.bdf',
            'random/random_test_bar_plus_tri.op2',
        )
        for label, gui in (('nastran', gui_classic), ('nastranv', gui_vec)):
            folders = _collect_folder_names(gui.get_form())
            for rand_folder in ('RMS', 'NO', 'PSD', 'CRM'):
                self.assertIn(rand_folder, folders, f'{label} missing {rand_folder}')
            gui.cycle_results()

    def test_random_modal_nx(self):
        gui_classic, gui_vec = _load_both(
            'elements/modal_random_elements_nx.bdf',
            'elements/modal_random_elements_nx.op2',
        )
        for label, gui in (('nastran', gui_classic), ('nastranv', gui_vec)):
            folders = _collect_folder_names(gui.get_form())
            for rand_folder in ('RMS', 'NO', 'PSD'):
                self.assertIn(rand_folder, folders, f'{label} missing {rand_folder}')
            gui.cycle_results()


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
