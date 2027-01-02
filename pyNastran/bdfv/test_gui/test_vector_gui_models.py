import os
import tempfile
import unittest
import pathlib
from typing import Optional
import numpy as np

import pyNastran
from pyNastran.utils import PathLike
from pyNastran.op2.op2_geom import read_op2_geom
from pyNastran.gui.gui_objects.displacement_results import DisplacementResults
from pyNastran.converters.nastran.gui.result_objects.solid_stress_results import SolidStrainStressResults

#from pyNastran.bdfv.test.test_bdf import main as test_bdf
#from pyNastran.op2v.test.test_op2 import main as test_op2

PKG_PATH = pathlib.Path(pyNastran.__path__[0])
TEST_PATH = PKG_PATH / 'bdf' / 'test'
MODEL_PATH = PKG_PATH / '..' / 'models'

# numpy < 2.0 silently wraps ids > int32 (DeprecationWarning, no OverflowError),
# so the int32 -> int64 GRID fallback never triggers (e.g., sdr11se_s2dclg.bdf)
IS_NUMPY1 = int(np.__version__.split('.')[0]) < 2

import vtkmodules

#from cpylog import SimpleLogger
from pyNastran.op2.op2 import read_op2
from pyNastran.gui.testing_methods import FakeGUIMethods
from pyNastran.bdfv.nastranv_io import NastranV
from pyNastran.converters.nastran.test_nastran_gui import (
    WINGBOX_BDF_FILENAME, check_wingbox_groups)
from pyNastran.bdfv.test.test_bdf_dtypes import _make_sample_bdf_text


class NastranGUI(NastranV, FakeGUIMethods):
    def __init__(self, debug: Optional[bool], inputs=None):
        if inputs is None:
            inputs = {'debug': debug}
        else:
            inputs['debug'] = debug
        FakeGUIMethods.__init__(self, inputs=inputs)
        NastranV.__init__(self, self)
        #self.stop_on_failure = True
        self.build_fmts(['nastranv'], stop_on_failure=True)

def run_nastran_gui(filename: PathLike,
                    debug: Optional[bool],
                    load_results: bool=True):
    assert os.path.exists(filename), filename
    filename = str(filename)
    test = NastranGUI(debug=debug)
    test.stop_on_failure = True
    test.load_nastranv_geometry(filename)
    if filename.lower().endswith(('.op2', '.h5')) and load_results:
        test.load_nastranv_results(filename)
    test.cycle_results()
    test.on_rcycle_results()

def run_nastran_gui_results(input_filename: PathLike,
                            output_filename: PathLike):
    assert os.path.exists(input_filename), input_filename
    assert os.path.exists(output_filename), output_filename
    input_filename = str(input_filename)
    output_filename = str(output_filename)
    test = NastranGUI(debug=False)
    test.load_nastranv_geometry(input_filename)
    test.load_nastranv_results(output_filename)
    test.cycle_results()
    test.on_rcycle_results()


class TestGuiModels(unittest.TestCase):
    def test_nastran_io3_uses_int32_float32(self):
        nv = NastranV(None)
        self.assertEqual(nv.idtype, 'int32')
        self.assertEqual(nv.fdtype, 'float32')
        self.assertEqual(nv.model.idtype, 'int32')
        self.assertEqual(nv.model.fdtype, 'float32')

        bdf_text = _make_sample_bdf_text()
        with tempfile.TemporaryDirectory() as tmpdir:
            bdf_path = pathlib.Path(tmpdir) / 'sample.bdf'
            bdf_path.write_text(bdf_text, encoding='utf-8')
            model = nv.get_bdf_geometry(bdf_path)
            self.assertEqual(model.idtype, 'int32')
            self.assertEqual(model.fdtype, 'float32')
            self.assertEqual(model.grid.node_id.dtype, np.int32)
            self.assertEqual(model.grid.xyz.dtype, np.float32)
            self.assertEqual(model.grid.xyz_cid0().dtype, np.float32)
            self.assertEqual(model.cquad4.element_id.dtype, np.int32)
            self.assertEqual(model.mat1.E.dtype, np.float32)

            # Explicit override works
            model64 = nv.get_bdf_geometry(bdf_path, idtype='int64', fdtype='float64')
            self.assertEqual(model64.idtype, 'int64')
            self.assertEqual(model64.fdtype, 'float64')
            self.assertEqual(model64.grid.node_id.dtype, np.int64)
            self.assertEqual(model64.grid.xyz.dtype, np.float64)

    def test_auto_groups_wingbox(self):
        """
        Tests the property/material/'$ group:' groups made by the vectorized
        loader match the BDF loader's (``check_wingbox_groups``; exact ids)
        """
        test = NastranGUI(debug=False)
        test.stop_on_failure = True
        test.load_nastranv_geometry(str(WINGBOX_BDF_FILENAME))
        check_wingbox_groups(test.groups)

    def test_h5_freq(self):
        h5_filename = MODEL_PATH / 'elements' / 'freq_elements.h5'
        run_nastran_gui(h5_filename, debug=False)

    def test_h5_transient(self):
        h5_filename = MODEL_PATH / 'elements' / 'time_elements.h5'
        run_nastran_gui(h5_filename, debug=False)

    def test_h5_transient_thermal(self):
        h5_filename = MODEL_PATH / 'elements' / 'time_thermal_elements.h5'
        run_nastran_gui(h5_filename, debug=False)

    def test_h5_static(self):
        h5_filename = MODEL_PATH / 'sol_101_elements' / 'static_solid_shell_bar.h5'
        run_nastran_gui(h5_filename, debug=False)

    def test_h5_modes(self):
        h5_filename = MODEL_PATH / 'elements' / 'modes_elements.h5'
        run_nastran_gui(h5_filename, debug=False)

    def test_h5_modes_complex(self):
        h5_filename = MODEL_PATH / 'elements' / 'modes_complex_elements.h5'
        run_nastran_gui(h5_filename, debug=False)

    def _test_h5_buckling(self):
        h5_filename = MODEL_PATH / 'sol_101_elements' / 'buckling_solid_shell_bar.h5'
        run_nastran_gui(h5_filename, debug=False)

    def _test_h5_buckling2(self):
        h5_filename = MODEL_PATH / 'sol_101_elements' / 'buckling2_solid_shell_bar.h5'
        run_nastran_gui(h5_filename, debug=False)

    #def test_h5_bwb(self):
        #h5_filename = r'C:\NASA\m4\formats\git\pyNastran\models\bwb\bwb_saero_saved.h5'
        #run_nastran_gui(h5_filename, debug=False)

    #def test_h5_mode_echo(self):
        #h5_filename = r'C:\NASA\m4\formats\git\pyNastran\models\msc\mode_echo.h5'
        #run_nastran_gui(h5_filename, debug=False)

    #def _test_h5_mode_cfast(self):
        #h5_filename = r'C:\NASA\m4\formats\git\pyNastran\models\msc\test_model_cfast.h5'
        #run_nastran_gui(h5_filename, debug=False)

    def test_beam_modes1(self):
        bdf_filename = MODEL_PATH / 'beam_modes' / 'beam_modes.dat'
        run_nastran_gui(bdf_filename, debug=False)
    def test_beam_modes2(self):
        bdf_filename = MODEL_PATH / 'beam_modes' / 'cbarao_cbeam_static.bdf'
        run_nastran_gui(bdf_filename, debug=False)
    def test_beam_modes3(self):
        bdf_filename = MODEL_PATH / 'beam_modes' / 'cbarao_cbeam_modes.bdf'
        run_nastran_gui(bdf_filename, debug=False)

    #def test_petite(self):
        #bdf_filename = MODEL_PATH / 'modele_petite_zone' / 'modele_petite_zone.dat'
        #args = ['test_bdf', str(bdf_filename), '--quiet']

    def test_random1(self):
        bdf_filename = MODEL_PATH / 'random' / 'random_test_bar_plus_tri.bdf'
        run_nastran_gui(bdf_filename, debug=False)
    def test_random2(self):
        bdf_filename = MODEL_PATH / 'random' / 'rms_tri_oesrmx1.bdf'
        run_nastran_gui(bdf_filename, debug=False)

    def test_freq_sine(self):
        bdf_filename = MODEL_PATH / 'freq_sine' / 'good_sine.dat'
        run_nastran_gui(bdf_filename, debug=False)
    def test_support_structure(self):
        bdf_filename = MODEL_PATH / 'support_structure' / 'W1000BOstat.dat'
        run_nastran_gui(bdf_filename, debug=False)
    def test_fsi(self):
        bdf_filename = MODEL_PATH / 'fsi' / 'fsi.bdf'
        run_nastran_gui(bdf_filename, debug=False)
    def test_bwb(self):
        bdf_filename = MODEL_PATH / 'bwb' / 'bwb_saero.bdf'
        run_nastran_gui(bdf_filename, debug=False)
    def test_solid_bending(self):
        bdf_filename = MODEL_PATH / 'solid_bending' / 'solid_bending.bdf'
        op2_filename = MODEL_PATH / 'solid_bending' / 'solid_bending.op2'
        #run_nastran_gui(bdf_filename, debug=False)
        run_nastran_gui_results(bdf_filename, op2_filename)

    def test_solid_bending_disp(self):
        op2_filename = MODEL_PATH / 'solid_bending' / 'solid_bending.op2'
        model = read_op2_geom(op2_filename, debug=None)
        subcase_id = 1

        nid_cp_cd, xyz_cid0, xyz_cp, icd_transform, icp_transform = model.get_xyz_in_coord_array()
        node_id = nid_cp_cd[:, 0]
        assert xyz_cid0.shape == (72, 3), xyz_cid0.shape
        disp = DisplacementResults.add_from_displacements(
            model.displacements, subcase_id, node_id, xyz_cid0,
        )
        #disp.set_coords(model.coords)
        #disp.set_coordiate_system(1)
        disp.set_translations([0, 1, 2], 'Magnitude')
        itime = 0
        res_name = 'junk'
        xyz, deflected_xyz = disp.get_vector_result(
            itime, res_name, scale=1.0, return_dense=True)
        assert xyz.shape == (72, 3), xyz.shape
        assert deflected_xyz.shape == (72, 3), deflected_xyz.shape

        #title = 'title'
        tetra_stress = model.op2_results.stress.ctetra_stress[subcase_id]
        element_id = np.array(list(model.elements))
        element_id.sort()
        #cases = [tetra_stress]

        #result_dict = {}
        # stress = SolidStrainStressResults2.add_stress(
        #     subcase_id, model, node_id, element_id, cases,
        #     result_dict, title)
        assert len(model.op2_results.stress.ctetra_stress) > 0
        stress = SolidStrainStressResults.add_stress(
            subcase_id, model, model, element_id)
        #print(f'layer_indices={stress.layer_indices}')
        #print(f'min_max_method={stress.min_max_method!r}')
        #print(f'nodal_combine={stress.nodal_combine!r}')

        for result_name in ['xx', 'yy', 'zz', 'xy', 'yz', 'xz',
                            'von_mises']:
            case_tuple = stress.get_case_tuple(itime, result_name)

            #iresult = 0
            #header = ''
            #case_tuple = (itime, iresult, header)
            stress.set_to_centroid()
            fringe = stress.get_fringe_result(itime, case_tuple)
            assert len(fringe) == len(element_id), fringe.shape
            out = stress.get_annotation(itime, case_tuple)
        assert out == 'Solid von Mises (Centroid, ): von Mises', f'out={out!r}'

        stress.set_to_node(nodal_combine='Absolute Max')
        fringe2 = stress.get_fringe_result(itime, case_tuple)
        assert len(fringe2) == len(node_id), fringe2.shape
        out = stress.get_annotation(itime, case_tuple)
        assert out == 'Solid von Mises (Corner, Absolute Max, ): von Mises', f'out={out!r}'

        stress.set_to_node(nodal_combine='Mean')
        out = stress.get_annotation(itime, case_tuple)
        assert out == 'Solid von Mises (Corner, Mean, ): von Mises', f'out={out!r}'
        fringe3 = stress.get_fringe_result(itime, case_tuple)
        assert not(np.array_equal(fringe2, fringe3))

    def test_isat1(self):
        bdf_filename = MODEL_PATH / 'iSat' / 'ISat_Dploy_Sm.dat'
        run_nastran_gui(bdf_filename, debug=False)
    def test_isat2(self):
        bdf_filename = MODEL_PATH / 'iSat' / 'iSat_launch_100Hz.dat'
        run_nastran_gui(bdf_filename, debug=False)

    def test_contact_1(self):
        bdf_filename = MODEL_PATH / 'contact' / 'contact.bdf'
        run_nastran_gui(bdf_filename, debug=False)
    def test_contact_2(self):
        bdf_filename = MODEL_PATH / 'contact' / '2bars_shell_s-contact.dat'
        run_nastran_gui(bdf_filename, debug=False)
    def test_contact_3(self):
        bdf_filename = MODEL_PATH / 'contact' / '2bars_shell_s-contact.dat'
        run_nastran_gui(bdf_filename, debug=False)

    def test_elements1(self):
        bdf_filename = MODEL_PATH / 'elements' / 'static_elements.bdf'
        h5_filename = MODEL_PATH / 'elements' / 'static_elements.h5'
        run_nastran_gui(bdf_filename, debug=False)
        run_nastran_gui(h5_filename, debug=False)
    def test_elements2(self):
        bdf_filename = MODEL_PATH / 'elements' / 'modes_elements.bdf'
        h5_filename = MODEL_PATH / 'elements' / 'modes_elements.h5'
        run_nastran_gui(bdf_filename, debug=False)
        run_nastran_gui(h5_filename, debug=False)
    def test_elements3(self):
        bdf_filename = MODEL_PATH / 'elements' / 'time_elements.bdf'
        h5_filename = MODEL_PATH / 'elements' / 'time_elements.h5'
        run_nastran_gui(bdf_filename, debug=False)
        run_nastran_gui(h5_filename, debug=False)
    def test_elements4(self):
        bdf_filename = MODEL_PATH / 'elements' / 'freq_elements.bdf'
        h5_filename = MODEL_PATH / 'elements' / 'freq_elements.h5'
        run_nastran_gui(bdf_filename, debug=False)
        run_nastran_gui(h5_filename, debug=False)
    def test_elements5(self):
        bdf_filename = MODEL_PATH / 'elements' / 'freq_elements2.bdf'
        h5_filename = MODEL_PATH / 'elements' / 'freq_elements2.h5'
        run_nastran_gui(bdf_filename, debug=None)
        run_nastran_gui(h5_filename, debug=None)
    def test_elements6(self):
        bdf_filename = MODEL_PATH / 'elements' / 'loadstep_elements.bdf'
        #h5_filename = MODEL_PATH / 'elements' / 'loadstep_elements.h5'
        run_nastran_gui(bdf_filename, debug=False)
        #run_nastran_gui(h5_filename, debug=False)
    def test_elements7(self):
        bdf_filename = MODEL_PATH / 'elements' / 'modes_complex_elements.bdf'
        h5_filename = MODEL_PATH / 'elements' / 'modes_complex_elements.h5'
        run_nastran_gui(bdf_filename, debug=False)
        run_nastran_gui(h5_filename, debug=False)
    def test_elements8(self):
        bdf_filename = MODEL_PATH / 'elements' / 'time_thermal_elements.bdf'
        h5_filename = MODEL_PATH / 'elements' / 'time_thermal_elements.h5'
        run_nastran_gui(bdf_filename, debug=False)
        run_nastran_gui(h5_filename, debug=False)

    def test_thermal_1(self):
        bdf_filename = MODEL_PATH / 'thermal' / 'hd15901.bdf'
        run_nastran_gui(bdf_filename, debug=False)
    def test_thermal_2(self):
        bdf_filename = MODEL_PATH / 'thermal' / 'htflw47.bdf'
        run_nastran_gui(bdf_filename, debug=False)
    def test_thermal_3(self):
        bdf_filename = MODEL_PATH / 'thermal' / 'thermal_elements.bdf'
        run_nastran_gui(bdf_filename, debug=False)
    def test_thermal_4(self):
        bdf_filename = MODEL_PATH / 'thermal' / 'thermal_elements2.bdf'
        run_nastran_gui(bdf_filename, debug=False)
    def test_thermal_5(self):
        bdf_filename = MODEL_PATH / 'thermal' / 'thermal_test_153.bdf'
        run_nastran_gui(bdf_filename, debug=False)

    #def test_sol200_1(self):
        #bdf_filename = MODEL_PATH / 'sol200' / 'd200obus.bdf'
    def test_sol200_2(self):
        bdf_filename = MODEL_PATH / 'sol200' / 'model_200.bdf'
        run_nastran_gui(bdf_filename, debug=False)
    def test_transfer_function(self):
        bdf_filename = MODEL_PATH / 'transfer_function' / 'actuator_tf_modeling.bdf'
        run_nastran_gui(bdf_filename, debug=False)
    def test_aero_1(self):
        #h5_filename = MODEL_PATH / 'aero' / 'freedlm' / 'freedlm_msc.h5'
        #run_nastran_gui(h5_filename, debug=False)
        bdf_filename = MODEL_PATH / 'aero' / 'freedlm' / 'freedlm.bdf'
        run_nastran_gui(bdf_filename, debug=False)
    def test_aero_2(self):
        bdf_filename = MODEL_PATH / 'aero' / 'bah_plane' / 'bah_plane.bdf'
        run_nastran_gui(bdf_filename, debug=False)

    def test_other_1(self):
        bdf_filename = MODEL_PATH / 'other' / 'ac10707a.bdf'
        run_nastran_gui(bdf_filename, debug=False)
    def _test_other_2(self):
        bdf_filename = MODEL_PATH / 'other' / 'dbxdra2.bdf'
        run_nastran_gui(bdf_filename, debug=False)

    @(unittest.expectedFailure if IS_NUMPY1 else lambda func: func)
    def test_other_3(self):
        # missing GRID card
        #bdf_filename = MODEL_PATH / 'other' / 'ofprand1.bdf'

        # missing GRID cards
        #bdf_filename = MODEL_PATH / 'other' / 'ac10707a.bdf'

        # TSTEP
        #bdf_filename = MODEL_PATH / 'other' / 'ac10901a.bdf'

        # replication error
        #bdf_filename = MODEL_PATH / 'other' / 'v10111.bdf'

        bdf_filename = MODEL_PATH / 'other' / 'ar29sadl.bdf'
        run_nastran_gui(bdf_filename, debug=False)

        # spoint centroid bug
        #bdf_filename = MODEL_PATH / 'other' / 'randvar2.bdf'

        bdf_filename = MODEL_PATH / 'other' / 'v12902.bdf'
        run_nastran_gui(bdf_filename, debug=False)

        # replication
        #bdf_filename = MODEL_PATH / 'other' / 'mne7a.bdf'

        bdf_filename = MODEL_PATH / 'other' / 'sdbush10.bdf'
        run_nastran_gui(bdf_filename, debug=False)

        bdf_filename = MODEL_PATH / 'other' / 'v10112.bdf'
        run_nastran_gui(bdf_filename, debug=False)

        # bad deck sections
        #bdf_filename = MODEL_PATH / 'other' / 'cbus129.bdf'

        # incorrect cbeam area
        bdf_filename = MODEL_PATH / 'other' / 'api3.bdf'
        #run_nastran_gui(bdf_filename, debug=False)

        # incorrect cbeam area
        ##bdf_filename = MODEL_PATH / 'other' / 'v10601s.bdf'

        ## PLOT MODAL, 0, SET 1, ORIGIN 1, SET 2, SYMBOL 3
        ##bdf_filename = MODEL_PATH / 'other' / 'sbuckl2a.bdf'

        # bad parsing of GRID
        bdf_filename = MODEL_PATH / 'other' / 'dbxdra2.bdf'

        # ADAPT - bad pshell mass/area
        #bdf_filename = MODEL_PATH / 'other' / 'phsflux4.bdf'

        # bad cpenta volume
        #bdf_filename = MODEL_PATH / 'other' / 'cc508a.bdf'

        # missing GRID for superelement
        #bdf_filename = MODEL_PATH / 'other' / 'see101nd.bdf'

        bdf_filename = MODEL_PATH / 'other' / 'see101ta.bdf'
        run_nastran_gui(bdf_filename, debug=False)

        # CGEN model - no nodes
        #bdf_filename = MODEL_PATH / 'other' / 'gpst17.bdf'

        # = parsing - replication
        #bdf_filename = MODEL_PATH / 'other' / 'cqra00366.bdf'

        # = parsing - replication
        #bdf_filename = MODEL_PATH / 'other' / 'dbxdra7.bdf'

        # axisymmetric
        #bdf_filename = MODEL_PATH / 'other' / 'ehbus69.bdf'

        # missing nodes crash
        #bdf_filename = MODEL_PATH / 'other' / 'tst1d3.bdf'

        bdf_filename = MODEL_PATH / 'other' / 'trncomp12.bdf'
        run_nastran_gui(bdf_filename, debug=False)

        # EGRID/SPCG
        #bdf_filename = MODEL_PATH / 'other' / 'tr1091x.bdf'

        # overflow
        bdf_filename = MODEL_PATH / 'other' / 'sdr11se_s2dclg.bdf'
        run_nastran_gui(bdf_filename, debug=False)

        # EIGC parsing
        #bdf_filename = MODEL_PATH / 'other' / 'rot063akd2s_107.bdf'

        bdf_filename = MODEL_PATH / 'other' / 'htrussx.bdf'
        run_nastran_gui(bdf_filename, debug=False)

        bdf_filename = MODEL_PATH / 'nx' / 'contact_model.bdf'
        run_nastran_gui(bdf_filename, debug=False)

        # missing properties - PCOMPS
        bdf_filename = MODEL_PATH / 'nx' / 'composite_solids' / 'test.bdf'
        run_nastran_gui(bdf_filename, debug=False)

    def test_reload_bdf_object(self):
        """
        Tests (exact unless noted):
         - the real (offscreen) GUI loads a BDFv3 object with 'nastranv'
           (add_* cards + setup, no file); headless.load_model picks 'nastranv'
           for it
         - gui.element_ids is in vtk cell order (CBARs first: card order, not
           id order); the main Group used to sort it in place
         - per-element results are on the right rows with the CBARs first:
           Total Thickness, MID1, 12/t^3, ts/t, E (MAT1), ElementDim,
           NormalZ, Area (shell area, bar A), Min Edge Length (bar length),
           Jacobian Ratio (nan for bars),
           Offset/OffsetZ (midsurface offset * normal: PSHELL ZOFFS,
           PCOMP ZOFFS + Z0 + t/2), MaterialTheta, is_bar/is_BOX
           (rtol=1e-6 for the float32 geometry results)
         - loading it again replaces the first model's cases (same case
           count/ids, element ids); before the fix, the 2nd load numbered its
           cases after the old ones and cycle_results_explicit raised IndexError
        """
        # function-level: create_headless_gui sets QT_QPA_PLATFORM=offscreen
        # before the QApplication exists
        from pyNastran.bdfv.bdf import BDF
        from pyNastran.gui.headless import create_headless_gui, load_model

        model = BDF(debug=None)
        for nid, xyz in enumerate([[0., 0., 0.], [1., 0., 0.], [1., 1., 0.],
                                   [0., 1., 0.], [2., 0., 0.], [2., 2., 0.],
                                   [0., 2., 0.]], start=1):
            model.add_grid(nid, xyz)
        model.add_mat1(1, 3.0e7, None, 0.3, rho=0.1)
        model.add_pshell(1, mid1=1, t=0.1, mid2=1, twelveIt3=1.5, mid3=1, tst=0.8)
        model.add_pbar(2, 1, 0.5, i1=0.1, i2=0.1, j=0.2)
        model.add_pbarl(3, 1, 'BOX', [1., 1., 0.1, 0.1])
        model.add_pcomp(4, [1, 1], [0.1, 0.1], thetas=[0., 90.], z0=0.)
        model.add_cquad4(1, 1, [1, 2, 3, 4], theta_mcid=30., zoffset=0.25)
        model.add_cquad4(2, 1, [2, 5, 6, 3])
        model.add_cquad4(3, 4, [4, 3, 6, 7], zoffset=-0.05)  # offset=-0.05+0+0.1
        model.add_cbar(10, 2, [2, 5], [0., 0., 1.], None)
        model.add_cbar(11, 3, [3, 6], [0., 0., 1.], None)
        model.setup()

        gui = create_headless_gui(default_settings=True)
        gui.stop_on_failure = True
        # Area/quality results follow the (saved) user setting
        gui.settings.nastran_settings.is_element_quality = True
        # headless.load_model picks 'nastranv' for a BDFv3 object
        self.assertEqual(load_model(gui, model), 'nastranv')
        eids = [10, 11, 1, 2, 3]
        np.testing.assert_array_equal(gui.element_ids, eids)
        self.assertEqual([gui.grid.GetCellType(i) for i in range(5)], [3, 3, 9, 9, 9])

        values = {}
        for res, (i, name) in gui.result_cases.values():
            if getattr(res, 'location', '') == 'centroid':
                values[name] = np.asarray(res.get_fringe_result(i, name), dtype='float64')
        nan = np.nan
        expected = {
            'Total Thickness': [nan, nan, 0.1, 0.1, nan],
            'MID1 - Membrane': [nan, nan, 1, 1, nan],  # -1 is masked
            '12/t^3': [nan, nan, 1.5, 1.5, nan],
            'ts/t': [nan, nan, 0.8, 0.8, nan],
            'E: MID1 - Membrane': [nan, nan, 3.0e7, 3.0e7, nan],
            'ElementDim': [1, 1, 2, 2, 2],
            'NormalZ': [nan, nan, 1., 1., 1.],
            'Area': [0.5, model.pbarl.area()[0], 1., 1.5, 1.5],
            'Min Edge Length': [1., np.sqrt(2.), 1., 1., 1.],
            # trapezoids: corner det J = 0.25 and 0.5 -> 0.5
            'Jacobian Ratio': [nan, nan, 1., 0.5, 0.5],
            'Offset': [nan, nan, 0.25, 0., 0.05],
            'OffsetZ': [nan, nan, 0.25, 0., 0.05],
            'MaterialTheta': [nan, nan, 30., 0., 0.],
            'is_bar': [1, 0, nan, nan, nan],
            'is_BOX': [0, 1, nan, nan, nan],
        }
        for name, expect in expected.items():
            np.testing.assert_allclose(values[name], expect, rtol=1e-6, err_msg=name)

        ncases = gui.ncases
        keys = sorted(gui.result_cases)
        self.assertFalse(gui.on_load_geometry(model, geometry_format='nastranv',
                                              stop_on_failure=True))
        self.assertEqual(gui.ncases, ncases)
        self.assertEqual(sorted(gui.result_cases), keys)
        np.testing.assert_array_equal(gui.element_ids, eids)

    def test_stress_beam_plate(self):
        """
        Tests (rtol=1e-6, float32 op2 data):
         - loading static_solid_shell_bar.op2 with 'nastranv' uses the shared
           results_helper pipeline to create Beam Stress and Plate Stress cases
         - CBEAM: Max Principal / Min Principal = max smax / min smin over the
           element's stations
         - CQUAD4 (corner output): Normal XX / Normal YY / Shear XY match the
           OP2 z1/z2 centroid rows (max-abs derivation by default)
        """
        # function-level: create_headless_gui sets QT_QPA_PLATFORM=offscreen
        # before the QApplication exists
        from pyNastran.gui.headless import create_headless_gui, load_model
        from pyNastran.converters.nastran.gui.result_objects.plate_stress_results import (
            PlateStrainStressResults)

        base = MODEL_PATH / 'sol_101_elements' / 'static_solid_shell_bar'
        gui = create_headless_gui(default_settings=True)
        load_model(gui, f'{base}.bdf', f'{base}.op2', input_format='nastranv')
        eids = np.asarray(gui.element_ids)

        beam_stress = {}
        plate_stress = {}
        for res, (i, name) in gui.result_cases.values():
            if getattr(res, 'uname', '') == 'Beam Stress' and isinstance(name, tuple):
                imethod = name[1]
                method = res.methods[imethod]
                if method in {'Max Principal', 'Min Principal'} and method not in beam_stress:
                    beam_stress[method] = np.asarray(res.get_fringe_result(i, name), dtype='float64')
            elif isinstance(res, PlateStrainStressResults) and res.is_stress and isinstance(name, tuple):
                iresult = name[1]
                if iresult in {1, 2, 3} and iresult not in plate_stress:
                    plate_stress[iresult] = np.asarray(res.get_fringe_result(i, name), dtype='float64')

        self.assertEqual(sorted(beam_stress), ['Max Principal', 'Min Principal'])
        self.assertEqual(sorted(plate_stress), [1, 2, 3])

        op2 = read_op2(f'{base}.op2', debug=None)
        beam = op2.op2_results.stress.cbeam_stress[1]
        station_eids = beam.element_node[:, 0]
        for eid in np.unique(station_eids):
            irow = eids == eid
            rows = station_eids == eid
            np.testing.assert_allclose(beam_stress['Max Principal'][irow],
                                       beam.data[0, rows, 4].max(), rtol=1e-6)
            np.testing.assert_allclose(beam_stress['Min Principal'][irow],
                                       beam.data[0, rows, 5].min(), rtol=1e-6)

        quad = op2.op2_results.stress.cquad4_stress[1]
        nrows = 2 * quad.nnodes
        for k, eid in enumerate(quad.element_node[::nrows, 0]):
            irow = eids == eid
            upper, lower = quad.data[0, nrows*k, :], quad.data[0, nrows*k + 1, :]
            for icol in (1, 2, 3):
                expect = max(abs(upper[icol]), abs(lower[icol]))
                np.testing.assert_allclose(abs(plate_stress[icol][irow]), expect,
                                           rtol=1e-6, err_msg=f'icol={icol} eid={eid}')

    def test_nastranv_superelements_code_generated(self):
        """Code-generated bdfv GUI superelement rendering: parent entities, local shadowing, and overlapping PARTs."""
        import tempfile
        from pyNastran.bdf.field_writer_8 import print_card_8
        cord_str = print_card_8(['CORD2R', 10, 0, 0., 0., 0., 0., 0., 1., 1., 0., 0.])
        deck_parent = f'''SOL 101
CEND
SUPER = ALL
BEGIN BULK
GRID, 1, 0, 0., 0., 0.
GRID, 2, 0, 1., 0., 0.
GRID, 5, 0, 99., 99., 99.
{cord_str}PSHELL, 1, 1, 0.1
MAT1, 1, 3.e7, , 0.3, 0.2
BEGIN SUPER=10
GRID, 3, 10, 1., 1., 0.
GRID, 4, 10, 0., 1., 0.
GRID, 5, 10, 0., 2., 0.
GRID, 6, 10, 1., 2., 0.
CQUAD4, 100, 1, 1, 2, 3, 4
CQUAD4, 101, 1, 4, 3, 6, 5
ENDDATA
'''
        deck_overlap = '''SOL 101
CEND
SUPER = ALL
BEGIN BULK
GRID, 1, 0, 0., 0., 0.
GRID, 2, 0, 1., 0., 0.
GRID, 3, 0, 1., 1., 0.
GRID, 4, 0, 0., 1., 0.
CQUAD4, 1, 1, 1, 2, 3, 4
PSHELL, 1, 1, 0.1
MAT1, 1, 3.e7, , 0.3, 0.1
BEGIN SUPER=10 LABEL=WING_IN
GRID, 1, 0, 1., 0., 0.
GRID, 2, 0, 2., 0., 0.
GRID, 3, 0, 2., 1., 0.
GRID, 4, 0, 1., 1., 0.
CQUAD4, 1, 10, 1, 2, 3, 4
PSHELL, 10, 10, 0.2
MAT1, 10, 3.e7, , 0.3, 0.1
ENDDATA
'''
        with tempfile.TemporaryDirectory() as tmp:
            p1 = os.path.join(tmp, 'se_parent.bdf')
            with open(p1, 'w') as f:
                f.write(deck_parent)
            gui1 = NastranGUI(debug=False)
            gui1.load_nastranv_geometry(p1)
            self.assertEqual(gui1.nnodes, 7)
            self.assertEqual(gui1.nelements, 2)
            # Verify SuperelementID result is present
            case_names = [name for _res, (_i, name) in gui1.result_cases.values()]
            self.assertIn('SuperelementID', case_names)

            p2 = os.path.join(tmp, 'se_overlap.bdf')
            with open(p2, 'w') as f:
                f.write(deck_overlap)
            gui2 = NastranGUI(debug=False)
            gui2.load_nastranv_geometry(p2)
            self.assertEqual(gui2.nnodes, 8)
            self.assertEqual(gui2.nelements, 2)
            # All node IDs and element IDs in the combined actor must be unique
            self.assertEqual(len(np.unique(gui2.node_ids)), 8)
            self.assertEqual(len(np.unique(gui2.element_ids)), 2)

    def test_nastranv_aero_results(self):
        """
        Tests NastranV nastran_aero geometry + OP2 aero results (deflection,
        aero_pressure, aero_force) using the shared aero_results logic.
        """
        import tempfile
        from types import SimpleNamespace
        from pyNastran.op2.op2 import OP2
        from pyNastran.op2.tables.oug.oug_displacements import RealDisplacementArray

        aero_deck = '''SOL 144
CEND
BEGIN BULK
GRID, 1, 0, 0., 0., 0.
GRID, 2, 0, 1., 0., 0.
GRID, 3, 0, 2., 0., 0.
GRID, 4, 0, 0., 1., 0.
GRID, 5, 0, 1., 1., 0.
GRID, 6, 0, 2., 1., 0.
CQUAD4, 10, 1, 1, 2, 5, 4
CQUAD4, 20, 1, 2, 3, 6, 5
PSHELL, 1, 1, 0.1
MAT1, 1, 3.e7, , 0.3, 0.1
ENDDATA
'''
        with tempfile.TemporaryDirectory() as tmp:
            bdf_path = os.path.join(tmp, 'aero_quad.bdf')
            with open(bdf_path, 'w') as f:
                f.write(aero_deck)

            gui = NastranGUI(debug=False)
            wdata = gui.get_nastran_aero_wildcard_geometry_results_functions()
            self.assertEqual(wdata[0], 'nastran_aero')
            gui.load_nastran_aero_geometry(bdf_path)
            self.assertTrue(gui.aero_is_quad_mesh)
            self.assertEqual(gui.nnodes, 6)
            self.assertEqual(gui.nelements, 2)

            # Build an OP2 with [structure(1), aero_nodes(6), aero_elements(2)] = 9 rows
            op2 = OP2(debug=False)
            op2.op2_filename = 'aero_quad.op2'
            key = (1, 1, 1, 0, 0, '', '')
            node_gridtype = np.array(
                [[100, 1]] + [[1000 + i, 1] for i in range(6)] + [[2000 + i, 1] for i in range(2)],
                dtype='int32')
            disp_data = np.zeros((1, 9, 6), dtype='float32')
            # aero nodal tz = [1, 2, 3, 4, 5, 6]
            disp_data[0, 1:7, 2] = np.array([1., 2., 3., 4., 5., 6.], dtype='float32')
            disp = RealDisplacementArray.add_static_case(
                table_name='OUGV1', node_gridtype=node_gridtype, data=disp_data,
                isubcase=1, is_sort1=True, subtitle='TRIM', label='LBL')
            op2.displacements[key] = disp

            # Aero pressure (Cp) and aero force (Fz, My) for the 2 quads (normal = +z)
            op2.op2_results.trim.aero_pressure[key] = SimpleNamespace(
                cp=np.array([0.5, -0.25], dtype='float64'),
                subtitle='TRIM', label='LBL',
            )
            force_arr = np.zeros((2, 6), dtype='float64')
            force_arr[0, 2] = 10.0  # elem 10 Fz
            force_arr[1, 2] = 20.0  # elem 20 Fz
            force_arr[0, 4] = 2.0   # elem 10 My
            force_arr[1, 4] = 4.0   # elem 20 My
            op2.op2_results.trim.aero_force[key] = SimpleNamespace(
                force=force_arr, title='Aero Force',
                subtitle='TRIM', label='LBL',
            )

            gui.load_op2_results(op2)
            case_by_name = {name: (res, i) for res, (i, name) in gui.result_cases.values()}
            for expected_name in ('Aero Deflection', 'Aero Cp', 'Aero Force - Fz',
                                  'Aero Force - My', 'Aero Force', 'Aero Moment'):
                self.assertIn(expected_name, case_by_name)

            cp_res, cp_i = case_by_name['Aero Cp']
            np.testing.assert_allclose(cp_res.get_fringe_result(cp_i, 'Aero Cp'), [0.5, -0.25])

            fz_res, fz_i = case_by_name['Aero Force - Fz']
            np.testing.assert_allclose(fz_res.get_fringe_result(fz_i, 'Aero Force - Fz'), [10.0, 20.0])

            # Nodes 1,4 belong only to elem 10 (Fz=10); nodes 2,5 belong to both (avg=15);
            # nodes 3,6 belong only to elem 20 (Fz=20)
            force_res, force_i = case_by_name['Aero Force']
            expected_nodal_fz = np.array([10.0, 15.0, 20.0, 10.0, 15.0, 20.0])
            np.testing.assert_allclose(force_res.case.data[0, :, 2], expected_nodal_fz)

            disp_res, disp_i = case_by_name['Aero Deflection']
            np.testing.assert_allclose(disp_res.case.data[0, :, 2], [1., 2., 3., 4., 5., 6.])

    def test_nastranv_geometry_group_rules(self):
        """Tests Edit Geometry Properties actor grouping in NastranV."""
        import tempfile
        from types import SimpleNamespace
        from pyNastran.gui.menus.edit_geometry_properties.group_names import (
            get_group_rules_for_format, group_geometry_names,
        )

        # 1. Hook discovery via format ('nastranv' and 'nastran_aero')
        gui_nastranv = NastranGUI(debug=False)
        gui_nastranv.format = 'nastranv'
        rules = get_group_rules_for_format(gui_nastranv)
        self.assertTrue(len(rules) > 0)

        fake_window = SimpleNamespace(
            format='nastran_aero',
            load_actions=SimpleNamespace(model_objs={'main': NastranV(None)}),
        )
        self.assertEqual(get_group_rules_for_format(fake_window), rules)

        # 2. Grouping of CONM2s, Rigid Elements, Splines, SPCs, Element Vectors
        data = {
            'main': None,
            'CG mass=10 xyz=[0, 0, 0]': None,
            'conm2': None,
            'All CONM2s CG mass=5 xyz=[1, 0, 0]': None,
            'All CONM2s mass=5': None,
            'CONM2 10 nid=1 mass=2  xyz=[0, 0, 0]': None,
            'CONM2 20 nid=2 mass=3  xyz=[1, 0, 0]': None,
            'RBE2 independents': None,
            'RBE2 dependents': None,
            'RBE2 lines': None,
            'RBE2 100 independent (dof=123456)': None,
            'RBE2 100 dependent': None,
            'RBE3 independents': None,
            'RBE3 Reference dependents': None,
            'RBE3 UM dependents': None,
            'RBE3_eid=200 ddof=123 idof=0': None,
            'spline1_10_boxes': None,
            'spline1_10_structure_points': None,
            'all_spline_points': None,
            'all_spline_boxes': None,
            'All SPCs id=1; dof=123456': None,
            'All SPCs id=2': None,
            'SPCs id=2; DOF=123': None,
            'All SPCADD id=10; dof=123': None,
            'SPCADD id=10; DOF=456': None,
            'CBAR nodes': None,
            'CBAR y axis': None,
            'CBAR z axis': None,
            'CBEAM y axis': None,
            'CBEAM z axis': None,
            'CBUSH y axis': None,
            'CBUSH z axis': None,
        }
        grouped = group_geometry_names(data, rules=rules)
        grouped_dict = {gname: members for gname, members in grouped if gname is not None}
        standalone = [members[0] for gname, members in grouped if gname is None]

        self.assertEqual(grouped[0], (None, ['main']))
        self.assertIn('CG mass=10 xyz=[0, 0, 0]', standalone)
        self.assertIn('CBAR nodes', standalone)
        self.assertEqual(set(grouped_dict['CONM2s']), {
            'conm2',
            'All CONM2s CG mass=5 xyz=[1, 0, 0]',
            'All CONM2s mass=5',
            'CONM2 10 nid=1 mass=2  xyz=[0, 0, 0]',
            'CONM2 20 nid=2 mass=3  xyz=[1, 0, 0]',
        })
        self.assertEqual(set(grouped_dict['Rigid Elements']), {
            'RBE2 independents',
            'RBE2 dependents',
            'RBE2 lines',
            'RBE2 100 independent (dof=123456)',
            'RBE2 100 dependent',
            'RBE3 independents',
            'RBE3 Reference dependents',
            'RBE3 UM dependents',
            'RBE3_eid=200 ddof=123 idof=0',
        })
        self.assertEqual(set(grouped_dict['Splines']), {
            'spline1_10_boxes',
            'spline1_10_structure_points',
            'all_spline_points',
            'all_spline_boxes',
        })
        self.assertEqual(set(grouped_dict['SPCs']), {
            'All SPCs id=1; dof=123456',
            'All SPCs id=2',
            'SPCs id=2; DOF=123',
            'All SPCADD id=10; dof=123',
            'SPCADD id=10; DOF=456',
        })
        self.assertEqual(set(grouped_dict['Element Vectors']), {
            'CBAR y axis', 'CBAR z axis',
            'CBEAM y axis', 'CBEAM z axis',
            'CBUSH y axis', 'CBUSH z axis',
        })

        # 3. Single actor in a group is NOT compressed
        single_data = {
            'main': None,
            'conm2': None,
            'RBE2 lines': None,
            'spline1_10_boxes': None,
            'All SPCs id=1; dof=123456': None,
            'CBAR y axis': None,
        }
        single_grouped = group_geometry_names(single_data, rules=rules)
        self.assertTrue(all(gname is None for gname, _ in single_grouped))
        self.assertEqual(
            {members[0] for _, members in single_grouped},
            set(single_data.keys()),
        )

        # 4. End-to-end load through NastranV with CONM2, RBE2, SPC1, CBAR, CBEAM, CBUSH
        bdf_text = '\n'.join([
            'SOL 101',
            'CEND',
            'SPC = 1',
            'BEGIN BULK',
            'GRID,1,,0.,0.,0.',
            'GRID,2,,1.,0.,0.',
            'GRID,3,,2.,0.,0.',
            'GRID,4,,3.,0.,0.',
            'MAT1,1,1.+7,,.3,1.-4',
            'PBAR,1,1,1.,1.,1.,1.',
            'PBEAM,2,1,1.,1.,1.,,1.',
            'PBUSH,3,K,1.+5,1.+5,1.+5',
            'CBAR,10,1,1,2,0.,1.,0.',
            'CBEAM,20,2,2,3,0.,1.,0.',
            'CBUSH,30,3,3,4,0.,1.,0.',
            'CONM2,40,2,,5.0',
            'CONM2,41,3,,3.0',
            'RBE2,50,1,123456,2',
            'SPC1,1,123,1',
            'SPC1,1,456,4',
            'ENDDATA',
        ])
        with tempfile.TemporaryDirectory() as tmpdir:
            bdf_path = os.path.join(tmpdir, 'group_test.bdf')
            with open(bdf_path, 'w') as f:
                f.write(bdf_text)
            gui = NastranGUI(debug=False)
            gui.load_nastranv_geometry(bdf_path)
            self.assertEqual(gui.format, 'nastranv')
            live_rules = get_group_rules_for_format(gui)
            live_groups = dict(group_geometry_names(gui.geometry_properties, rules=live_rules))
            self.assertIn('CONM2s', live_groups)
            self.assertIn('conm2', live_groups['CONM2s'])
            self.assertIn('Rigid Elements', live_groups)
            self.assertIn('RBE2 lines', live_groups['Rigid Elements'])
            self.assertIn('SPCs', live_groups)
            self.assertIn('Element Vectors', live_groups)
            self.assertEqual(set(live_groups['Element Vectors']), {
                'CBAR y axis', 'CBAR z axis',
                'CBEAM y axis', 'CBEAM z axis',
                'CBUSH y axis', 'CBUSH z axis',
            })
            # Single Global XYZ is not compressed into Coords
            self.assertNotIn('Coords', live_groups)

    def test_nastranv_bar_and_zero_length_cbush_scale(self):
        """Resizing CBAR/CBUSH axis actors works when model_obj is separate from gui,
        and zero-length CBUSH elements get a non-zero default axis length."""
        import tempfile
        from types import SimpleNamespace
        from pyNastran.gui.menus.edit_geometry_properties.edit_geometry_properties_object import (
            EditGeometryPropertiesObject,
        )

        bdf_text = '\n'.join([
            'SOL 101',
            'CEND',
            'BEGIN BULK',
            'GRID,1,,0.,0.,0.',
            'GRID,2,,10.,0.,0.',
            'GRID,3,,5.,0.,0.',
            'GRID,4,,5.,0.,0.',
            'MAT1,1,1.+7,,.3,1.-4',
            'PBAR,1,1,1.,1.,1.,1.',
            'PBUSH,3,K,1.+5,1.+5,1.+5',
            'CBAR,10,1,1,2,0.,1.,0.',
            'CBUSH,30,3,3,4,,,,0',
            'ENDDATA',
        ])
        with tempfile.TemporaryDirectory() as tmpdir:
            bdf_path = os.path.join(tmpdir, 'bar_cbush_scale.bdf')
            with open(bdf_path, 'w') as f:
                f.write(bdf_text)

            gui = FakeGUIMethods(inputs={'debug': False})
            model_obj = NastranV(gui)
            gui.load_actions = SimpleNamespace(model_objs={'main': model_obj})
            model_obj.load_nastranv_geometry(bdf_path)

            edit_obj = EditGeometryPropertiesObject(gui)
            for name in ('CBAR y axis', 'CBAR z axis', 'CBUSH y axis', 'CBUSH z axis'):
                self.assertIn(name, model_obj.bar_lines)
                lines = model_obj.bar_lines[name]
                dxyz = lines[:, 3:] - lines[:, :3]
                lengths = np.linalg.norm(dxyz, axis=1)
                self.assertTrue(np.all(lengths > 0.0), f'{name} has zero length: {lengths}')

                edit_obj.set_bar_scale(name, 2.5)
                pts = gui.alt_grids[name].GetPoints()
                p1 = np.array(pts.GetPoint(0))
                p2 = np.array(pts.GetPoint(1))
                np.testing.assert_allclose(p2 - p1, 2.5 * dxyz[0], rtol=1e-5, atol=1e-6)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
