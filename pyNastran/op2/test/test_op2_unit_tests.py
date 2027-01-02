"""various OP2 tests"""
import os
import tempfile
import copy
import struct
import unittest
import warnings
from unittest import mock
from io import StringIO
from pathlib import Path

import numpy as np
from cpylog import get_logger, SimpleLogger
try:
    from cpylog import capture_log
except ImportError:
    # TODO: remove once cpylog>1.6.0 (with capture_log) is released and required
    def capture_log(level: str = 'info') -> tuple[SimpleLogger, list[str]]:
        msgs = []
        log = SimpleLogger(level=level,
                           log_func=lambda typ, filename, lineno, msg: msgs.append(msg))
        return log, msgs

try:
    import pandas  # pylint: disable=unused-import
    IS_PANDAS = True
    # per http://stackoverflow.com/questions/35175949/ignore-pandas-warnings
    # doesn't work...
    # warnings.filterwarnings(
    #     'ignore',
    #     '.*unorderable dtypes; returning scalar but in the future this will be an error.*')
except ModuleNotFoundError:
    IS_PANDAS = False

try:
    from pyNastran.utils import h5_tables  # pylint: disable=unused-import
    IS_TABLES = True
except ModuleNotFoundError:  # pragma: no cover
    IS_TABLES = False


try:
    import matplotlib  # pylint: disable=unused-import
    matplotlib.use('Agg')
    IS_MATPLOTLIB = True
except (ModuleNotFoundError, ImportError):  # pragma: no cover
    IS_MATPLOTLIB = False

import pyNastran

from pyNastran.bdf.bdf import BDF, read_bdf
from pyNastran.op2.op2 import OP2, read_op2  # FatalError, FortranMarkerError
from pyNastran.op2.errors import OverwriteTableError
from pyNastran.op2.op2_interface.op2_common import get_scode_word
from pyNastran.op2.op2_geom import OP2Geom, read_op2_geom
from pyNastran.op2.test.test_op2 import run_op2, main as test_op2
from pyNastran.op2.result_objects.contact_traction_and_pressure import (
    RealContactTractionAndPressureArray)
from pyNastran.op2.result_objects.glue_force import GlueForceArray
from pyNastran.op4.op4 import read_op4

from pyNastran.bdf.test.test_bdf_unit_tests import Tester
from pyNastran.bdf.cards.test.utils import save_load_deck
from pyNastran.bdf.bdf_interface.compare_card_content import compare_elements

# from pyNastran.op2.tables.oef_forces.oef_force_objects import (
#     RealPlateBilinearForceArray, RealPlateForceArray)
from pyNastran.op2.tables.ogf_gridPointForces.ogf_objects import (
    RealGridPointForcesArray, stack_grid_point_force)
from pyNastran.op2.vector_utils import filter1d, abs_max_min_global, abs_max_min_vector
from pyNastran.op2.tables.oug.oug_displacements import RealDisplacementArray
from pyNastran.femutils.test.utils import is_array_close
from pyNastran.op2.result_objects.grid_point_weight import make_grid_point_weight
from pyNastran.op2.tables.geom.geom4 import _read_spcadd_mpcadd
from pyNastran.f06.csv_writer import write_csv
from pyNastran.f06.f06_tables.trim import (
    AeroPressure, AeroForce, TrimVariables, TrimDerivatives,
    HingeMomentDerivatives, ControlSurfacePositionHingeMoment)
from pyNastran.op2.stress_reduction import (
    von_mises_2d, principal_2d, max_shear_2d,
    max_shear,
    von_mises_3d, octahedral_shear_3d, ovm_shear_3d, principal_components_3d)

# quiet on CI; show warnings when running locally
LOG_LEVEL = 'error' if pyNastran.IS_CI else 'warning'

PKG_PATH = Path(pyNastran.__path__[0])
MODEL_PATH = (PKG_PATH / '..' / 'models').resolve()
OP2_TEST_PATH = (PKG_PATH / 'op2' / 'test' / 'examples').resolve()
OP2_TEST = PKG_PATH / 'op2' / 'test'


class TestOP2Unit(Tester):
    """various OP2 tests"""
    def test_real_applied_loads_vector(self):
        """tests RealAppliedLoadsVectorArray data_type"""
        from pyNastran.op2.tables.opg_appliedLoads.opg_objects import RealAppliedLoadsVectorArray
        data_code = {'table_name': 'OPG1', 'device_code': 1, 'analysis_code': 1, 'table_code': 2,
                     'sort_code': 0, 'format_code': 1, 's_code': 0, 'num_wide': 8, 'tCode': 2,
                     'data_names': ['lsdvmn'], 'name': 'subcase', 'nonlinear_factor': None}
        arr = RealAppliedLoadsVectorArray(data_code, is_sort1=True, isubcase=1, dt=None)
        self.assertEqual(arr.data_type(), 'float32')

    def test_params_flag3_double(self):
        """
        PVT0 flag=3 is 8 bytes: text or a double.  Numeric flag=3 values
        must be read as a double, not the top 4 bytes as a float.

        deck: PARAM,K6ROT,100. / PARAM,MAXRATIO,1.+7 / PARAM,WTMASS,.002588
              PARAM,UNITSYS,LBF-IN
        """
        log = get_logger(level='error')
        op2_filename = MODEL_PATH / 'bugs' / 'flat_plate_pcomp_test' / 'flat_plate_tip_loads_mixed_2cases.op2'
        model = OP2(log=log)
        model.IS_TESTING = True
        model.read_op2(op2_filename, build_dataframe=False)
        params = model.params
        assert params['K6ROT'].values == [100.0], params['K6ROT']
        assert params['MAXRATIO'].values == [1.0e7], params['MAXRATIO']
        assert np.allclose(params['WTMASS'].values, [0.002588], rtol=0., atol=1e-15), params['WTMASS']
        assert params['UNITSYS'].values == ['LBF-IN'], params['UNITSYS']
        assert params['GRDPNT'].values == [0], params['GRDPNT']
        assert params['POST'].values == [-2], params['POST']

    def test_stress_transform_2d(self):
        is_stress = True
        oxx = -10.
        oyy = 50.
        txy = 40.
        eig_max, eig_min = principal_2d(oxx, oyy, txy, is_stress)
        max_sheari1 = max_shear_2d(oxx, oyy, txy, is_stress)
        max_sheari2 = max_shear(eig_max, eig_min, is_stress)
        ovm = von_mises_2d(oxx, oyy, txy, is_stress)
        assert np.allclose(eig_min, -30), eig_min
        assert np.allclose(eig_max, 70), eig_max
        assert np.allclose(max_sheari1, 50), max_sheari1
        assert np.allclose(max_sheari2, 50), max_sheari2
        assert np.allclose(ovm, 88.88194417315589), ovm

        # flip the order
        oyy = -10.
        oxx = 50.
        eig_max, eig_min = principal_2d(oxx, oyy, txy, is_stress)
        max_sheari1 = max_shear_2d(oxx, oyy, txy, is_stress)
        max_sheari2 = max_shear(eig_max, eig_min, is_stress)
        ovm = von_mises_2d(oxx, oyy, txy, is_stress)
        assert np.allclose(eig_min, -30), eig_min
        assert np.allclose(eig_max, 70), eig_max
        assert np.allclose(max_sheari1, 50), max_sheari1
        assert np.allclose(max_sheari2, 50), max_sheari2
        assert np.allclose(ovm, 88.88194417315589), ovm

        oxx = 0.
        oyy = 0.
        txy = 40.
        eig_max, eig_min = principal_2d(oxx, oyy, txy, is_stress)
        max_sheari1 = max_shear_2d(oxx, oyy, txy, is_stress)
        max_sheari2 = max_shear(eig_max, eig_min, is_stress)
        ovm = von_mises_2d(oxx, oyy, txy, is_stress)
        assert np.allclose(eig_min, -40.), eig_min
        assert np.allclose(eig_max, 40.), eig_max
        assert np.allclose(max_sheari1, 40.), max_sheari1
        assert np.allclose(max_sheari2, 40.), max_sheari2
        assert np.allclose(ovm, 69.2820323027551), ovm

        oxx = -20.
        oyy = -20.
        txy = 0.
        eig_max, eig_min = principal_2d(oxx, oyy, txy, is_stress)
        max_sheari1 = max_shear_2d(oxx, oyy, txy, is_stress)
        max_sheari2 = max_shear(eig_max, eig_min, is_stress)
        ovm = von_mises_2d(oxx, oyy, txy, is_stress)
        assert np.allclose(eig_min, -20.), eig_min
        assert np.allclose(eig_max, -20.), eig_max
        assert np.allclose(max_sheari1, 0.), max_sheari1
        assert np.allclose(max_sheari2, 0.), max_sheari2
        assert np.allclose(ovm, 20.), ovm

    def test_strain_transform_2d(self):
        oxx = -10.
        oyy = 50.
        txy = 40.
        eig_max, eig_min = principal_2d(oxx, oyy, txy, is_stress=False)
        max_sheari1 = max_shear_2d(oxx, oyy, txy, is_stress=False)
        max_sheari2 = max_shear(eig_max, eig_min, is_stress=False)
        ovm = von_mises_2d(oxx, oyy, txy, is_stress=False)
        assert np.allclose(eig_min, -16.055512754639892), eig_min
        assert np.allclose(eig_max, 56.05551275463989), eig_max
        assert np.allclose(max_sheari1, 72.11102550927978), max_sheari1
        assert np.allclose(max_sheari2, 72.11102550927978), max_sheari2
        assert np.allclose(ovm, 43.71625682868), ovm

        oxx = 0.
        oyy = 0.
        txy = 40.
        eig_max, eig_min = principal_2d(oxx, oyy, txy, is_stress=False)
        max_sheari1 = max_shear_2d(oxx, oyy, txy, is_stress=False)
        max_sheari2 = max_shear(eig_max, eig_min, is_stress=False)
        ovm = von_mises_2d(oxx, oyy, txy, is_stress=False)
        assert np.allclose(eig_min, -20.), eig_min
        assert np.allclose(eig_max, 20.), eig_max
        assert np.allclose(max_sheari1, 40.), max_sheari1
        assert np.allclose(max_sheari2, 40.), max_sheari2
        assert np.allclose(ovm, 23.094010767585033), ovm

        oxx = -20.
        oyy = -20.
        txy = 0.
        eig_max, eig_min = principal_2d(oxx, oyy, txy, is_stress=False)
        max_sheari1 = max_shear_2d(oxx, oyy, txy, is_stress=False)
        max_sheari2 = max_shear(eig_max, eig_min, is_stress=False)
        ovm = von_mises_2d(oxx, oyy, txy, is_stress=False)
        assert np.allclose(eig_min, -20.), eig_min
        assert np.allclose(eig_max, -20.), eig_max
        assert np.allclose(max_sheari1, 0.), max_sheari1
        assert np.allclose(max_sheari2, 0.), max_sheari2
        assert np.allclose(ovm, 13.333333333333334), ovm

    def test_stress_transform_3d(self):
        is_stress = True
        shape = (1, 1, 1)
        oxx = np.array([-10.]).reshape(shape)
        oyy = np.array([50.]).reshape(shape)
        txy = np.array([40.]).reshape(shape)
        zero = np.zeros(shape)
        ozz = zero
        txz = zero
        tyz = zero
        ntimes = 1
        nelements_nnodes = 1
        eig_max, eig_mid, eig_min = principal_components_3d(
            ntimes, nelements_nnodes,
            oxx, oyy, ozz,
            txy, tyz, txz,
            is_stress)
        max_sheari = max_shear(eig_max, eig_min, is_stress)
        assert np.allclose(eig_min, -30), -eig_min
        assert np.allclose(eig_mid, 0), -eig_mid
        assert np.allclose(eig_max, 70), eig_max
        assert np.allclose(max_sheari, 50), max_sheari

        # Full 3D stress state verified against NX Nastran 2412 CHEXA (CENTER)
        oxx = np.array([178.44893], dtype='float32')
        oyy = np.array([-57.046513], dtype='float32')
        ozz = np.array([412.1391], dtype='float32')
        txy = np.array([252.51303], dtype='float32')
        tyz = np.array([51.214466], dtype='float32')
        txz = np.array([176.01707], dtype='float32')
        eig_max, eig_mid, eig_min = principal_components_3d(
            1, 1, oxx, oyy, ozz, txy, tyz, txz, is_stress=True)
        vm = von_mises_3d(oxx, oyy, ozz, txy, tyz, txz, is_stress=True)
        oct_s = octahedral_shear_3d(oxx, oyy, ozz, txy, tyz, txz, is_stress=True)
        ovm_true = ovm_shear_3d(oxx, oyy, ozz, txy, tyz, txz, eig_max, eig_min,
                                is_von_mises=True, is_stress=True)
        ovm_false = ovm_shear_3d(oxx, oyy, ozz, txy, tyz, txz, eig_max, eig_min,
                                 is_von_mises=False, is_stress=True)
        assert np.allclose(eig_max, 557.47974, rtol=1e-5), eig_max
        assert np.allclose(eig_mid, 198.53305, rtol=1e-5), eig_mid
        assert np.allclose(eig_min, -222.47127, rtol=1e-5), eig_min
        assert np.allclose(vm, 676.1697, rtol=1e-5), vm
        assert np.allclose(oct_s, 318.74945, rtol=1e-5), oct_s
        assert np.allclose(ovm_true, vm, rtol=1e-6), ovm_true
        assert np.allclose(ovm_false, oct_s, rtol=1e-6), ovm_false

    def test_strain_transform_3d(self):
        # Full 3D strain state verified against NX Nastran 2412 CHEXA (CENTER)
        exx = np.array([7.192116e-6], dtype='float32')
        eyy = np.array([-2.342229e-5], dtype='float32')
        ezz = np.array([3.757184e-5], dtype='float32')
        exy = np.array([6.565339e-5], dtype='float32')
        eyz = np.array([1.331576e-5], dtype='float32')
        exz = np.array([4.576444e-5], dtype='float32')
        eig_max, eig_mid, eig_min = principal_components_3d(
            1, 1, exx, eyy, ezz, exy, eyz, exz, is_stress=False)
        vm = von_mises_3d(exx, eyy, ezz, exy, eyz, exz, is_stress=False)
        oct_e = octahedral_shear_3d(exx, eyy, ezz, exy, eyz, exz, is_stress=False)
        ovm_true = ovm_shear_3d(exx, eyy, ezz, exy, eyz, exz, eig_max, eig_min,
                                is_von_mises=True, is_stress=False)
        ovm_false = ovm_shear_3d(exx, eyy, ezz, exy, eyz, exz, eig_max, eig_min,
                                 is_von_mises=False, is_stress=False)
        assert np.allclose(eig_max, 5.646612e-5, rtol=1e-5), eig_max
        assert np.allclose(eig_mid, 9.803051e-6, rtol=1e-5), eig_mid
        assert np.allclose(eig_min, -4.492751e-5, rtol=1e-5), eig_min
        assert np.allclose(vm, 5.860137e-5, rtol=1e-5), vm
        assert np.allclose(oct_e, 4.143743e-5, rtol=1e-5), oct_e
        assert np.allclose(ovm_true, vm, rtol=1e-6), ovm_true
        assert np.allclose(ovm_false, oct_e, rtol=1e-6), ovm_false

        # Verify RealSolidStressArray / RealSolidStrainArray update_data_components()
        # reproduces Nastran values without emitting UserWarning
        from pyNastran.op2.tables.oes_stressStrain.real.oes_solids import (
            RealSolidStressArray, RealSolidStrainArray)
        element_node = np.array([[1, 0]], dtype='int32')
        element_cid = np.array([[1, 0]], dtype='int32')

        stress_ref = np.array([[[
            178.44893, -57.046513, 412.1391, 252.51303, 51.214466, 176.01707,
            557.47974, 198.53305, -222.47127, 676.1697,
        ]]], dtype='float32')
        strain_ref = np.array([[[
            7.192116e-6, -2.342229e-5, 3.757184e-5, 6.565339e-5, 1.331576e-5, 4.576444e-5,
            5.646612e-5, 9.803051e-6, -4.492751e-5, 5.860137e-5,
        ]]], dtype='float32')

        for cls, ref, oct_val in [
            (RealSolidStressArray, stress_ref, 318.74945),
            (RealSolidStrainArray, strain_ref, 4.143743e-5),
        ]:
            for is_von_mises, expected_col9 in [(True, ref[0, 0, 9]), (False, oct_val)]:
                data = ref.copy()
                data[:, :, 6:] = 0.0
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter('always')
                    obj = cls.add_static_case(
                        'OES1X1' if cls is RealSolidStressArray else 'OSTR1X',
                        'CHEXA', element_node, element_cid, data, isubcase=1)
                    if not is_von_mises:
                        obj.stress_bits[4] = 0
                        obj.data[:, :, 6:] = 0.0
                        obj.update_data_components()
                user_warnings = [w for w in caught if issubclass(w.category, UserWarning)]
                assert len(user_warnings) == 0, [str(w.message) for w in user_warnings]
                assert np.allclose(obj.data[:, :, 6:9], ref[:, :, 6:9], rtol=1e-5), obj.data[:, :, 6:9]
                assert np.allclose(obj.data[0, 0, 9], expected_col9, rtol=1e-5), obj.data[0, 0, 9]

        # Verify write_op2 direction cosines are in (A=omax, B=omin, C=omid) order
        # and match NX Nastran 2412 (up to arbitrary eigenvector column sign)
        import io
        from pyNastran.op2.tables.oes_stressStrain.real.oes_solids import (
            calculate_principal_eigenvectors4)
        ref_dircos_abc = np.array([
            [0.556471, -0.558319, 0.615321],
            [0.293440,  0.824915, 0.483123],
            [0.777324,  0.088284, -0.622875],
        ], dtype='float32')
        for is_stress, ref in [(True, stress_ref), (False, strain_ref)]:
            oxx, oyy, ozz, txy, tyz, txz = [ref[0, :, i] for i in range(6)]
            eigs, v = calculate_principal_eigenvectors4(
                1, 1, oxx, oyy, ozz, txy, txz, tyz, is_stress, np.float32)
            # Nastran (A, B, C) = (omax, omin, omid) = columns [2, 0, 1]
            v_abc = v[0, 0][:, [2, 0, 1]]
            for col in range(3):
                err = min(np.max(np.abs(v_abc[:, col] - ref_dircos_abc[:, col])),
                          np.max(np.abs(v_abc[:, col] + ref_dircos_abc[:, col])))
                assert err < 1e-5, (is_stress, col, v_abc[:, col], ref_dircos_abc[:, col])
            # Verify tensor reconstruction V @ diag(A, B, C) @ V.T == tensor
            lam = np.diag([ref[0, 0, 6], ref[0, 0, 8], ref[0, 0, 7]])
            reconstructed = v_abc @ lam @ v_abc.T
            scale = 1.0 if is_stress else 0.5
            expected_tensor = np.array([
                [oxx[0], txy[0] * scale, txz[0] * scale],
                [txy[0] * scale, oyy[0], tyz[0] * scale],
                [txz[0] * scale, tyz[0] * scale, ozz[0]],
            ], dtype='float32')
            assert np.allclose(reconstructed, expected_tensor, rtol=1e-5, atol=1e-10)

            # Verify write_f06 uses (A, B, C) column order
            cls = RealSolidStressArray if is_stress else RealSolidStrainArray
            obj = cls.add_static_case(
                'OES1X1' if is_stress else 'OSTR1X',
                'CHEXA', element_node, element_cid, ref.copy(), isubcase=1)
            f06_buf = io.StringIO()
            obj.write_f06(f06_buf, page_num=1)
            f06_text = f06_buf.getvalue()
            assert 'LX' in f06_text and 'LY' in f06_text and 'LZ' in f06_text

    def test_op2_glue_force(self):
        cls = GlueForceArray
        isubcase = 1
        nnode = 10
        nodes = np.arange(1, nnode+1, dtype='int32')
        gridtype = np.zeros(nnode, dtype='int32')
        node_gridtype = np.vstack([nodes, gridtype])
        data = np.zeros((1, nnode, 4), dtype='float32')

        table_name = 'OBC1'
        # modes = np.array([1], dtype='int32')
        # eigenvalues = np.array([2.], dtype='float32')
        # mode_cycles = np.array([3.], dtype='float32')

        obj1 = cls.add_static_case(
            table_name, node_gridtype, data,
            isubcase,
            is_msc=False)
        obj1.assert_equal(obj1, rtol=1.e-5, atol=1.e-8)

    def test_op2_format_code_thermal_and_acoustic_flag(self):
        """Tests format_code=2 on complex tables, RealTemperatureArray thermal=1, and acoustic_flag."""
        from pyNastran.op2.tables.oug.oug_displacements import ComplexDisplacementArray
        from pyNastran.op2.tables.oug.oug_eigenvectors import RealEigenvectorArray
        from pyNastran.op2.tables.oug.oug_temperatures import RealTemperatureArray
        from pyNastran.op2.tables.oes_stressStrain.complex.oes_plates import ComplexPlateStressArray
        from pyNastran.op2.tables.oef_forces.oef_complex_force_objects import ComplexRodForceArray

        log = SimpleLogger(level='warning')
        node_gridtype = np.array([[1, 1], [2, 1]], dtype='int32')
        freqs = np.array([10.0, 20.0], dtype='float32')

        # 1. ComplexTableArray sets format_code=2 and writes format_code=2 in Table 3
        cdata = np.ones((2, 2, 6), dtype='complex64') * (1.0 + 2.0j)
        cdisp = ComplexDisplacementArray.add_freq_case(
            'OUGV1', node_gridtype, cdata, isubcase=1, freqs=freqs, is_msc=False)
        self.assertEqual(cdisp.format_code, 2)

        # Complex OES and OEF data_code helpers set format_code=2
        en = np.array([[10, 0], [10, 0]], dtype='int32')
        fiber = np.array([-0.5, 0.5], dtype='float32')
        plate_data = np.ones((2, 2, 3), dtype='complex64')
        cplate = ComplexPlateStressArray.add_freq_case(
            'OES1X', 'CTRIA3', en, fiber, plate_data, isubcase=1, freqs=freqs)
        self.assertEqual(cplate.format_code, 2)

        eids = np.array([10, 20], dtype='int32')
        rod_data = np.ones((2, 2, 2), dtype='complex64')
        crod = ComplexRodForceArray.add_freq_case(
            'OEF1X', 'CROD', eids, rod_data, isubcase=1, freqs=freqs)
        self.assertEqual(crod.format_code, 2)

        # 2. RealTemperatureArray hardcodes thermal=1 (static & transient)
        temp_ng = np.array([[1, 2], [2, 2]], dtype='int32')
        temp_data = np.zeros((1, 2, 6), dtype='float32')
        temp_data[0, :, 0] = [100.0, 200.0]
        temp_static = RealTemperatureArray.add_static_case(
            'OUGV1', temp_ng, temp_data, isubcase=2, is_msc=False)
        self.assertEqual(temp_static.thermal, 1)
        self.assertEqual(temp_static.data_code['thermal'], 1)

        times = np.array([0.5, 1.0], dtype='float32')
        temp_tr_data = np.zeros((2, 2, 6), dtype='float32')
        temp_tr_data[:, :, 0] = [[100.0, 200.0], [150.0, 250.0]]
        temp_tr = RealTemperatureArray.add_transient_case(
            'OUGV1', temp_ng, temp_tr_data, isubcase=3, times=times, is_msc=False)
        self.assertEqual(temp_tr.thermal, 1)
        self.assertEqual(temp_tr.data_code['thermal'], 1)

        # 3. acoustic_flag exposed on RealEigenvectorArray.add_modal_case
        modes = np.array([1, 2], dtype='int32')
        eigns = np.array([100.0, 400.0], dtype='float32')
        cycles = np.sqrt(eigns) / (2.0 * np.pi)
        eig_data = np.zeros((2, 2, 6), dtype='float32')
        eig_data[:, :, 0] = [[1.0, -1.0], [0.5, 0.5]]
        eig_ac = RealEigenvectorArray.add_modal_case(
            'OUGF1', temp_ng, eig_data, isubcase=4,
            modes=modes, eigenvalues=eigns, mode_cycles=cycles,
            is_msc=False, acoustic_flag=1)
        self.assertEqual(eig_ac.acoustic_flag, 1)
        self.assertEqual(eig_ac.data_code['acoustic_flag'], 1)

        # 4. Round-trip write/read verifies Table 3 format_code=2, thermal=1, acoustic_flag=1
        with tempfile.TemporaryDirectory() as tmpdir:
            op2_path = os.path.join(tmpdir, 'test_flags.op2')
            model = OP2(mode='nx', log=log)
            model.displacements[1] = cdisp
            model.temperatures[2] = temp_static
            model.temperatures[3] = temp_tr
            model.eigenvectors[4] = eig_ac
            model.write_op2(op2_path, post=-1, endian=b'<', nastran_format='nx')

            # Verify Table 3 wrote format_code=2, thermal=1, acoustic_flag=1
            model2 = read_op2(op2_path, log=log)
            self.assertIn(1, model2.displacements)
            self.assertEqual(model2.displacements[1].format_code, 2)
            self.assertIn(2, model2.temperatures)
            self.assertEqual(model2.temperatures[2].thermal, 1)
            self.assertIn(3, model2.temperatures)
            self.assertEqual(model2.temperatures[3].thermal, 1)
            self.assertIn(4, model2.eigenvectors_fluid)
            self.assertEqual(model2.eigenvectors_fluid[4].acoustic_flag, 1)

    def test_op2_missing_add_case_constructors(self):
        """Tests ComplexShear num_wide=5 and newly added add_*_case constructors."""
        from pyNastran.op2.tables.oes_stressStrain.complex.oes_shear import (
            ComplexShearStressArray, ComplexShearStrainArray)
        from pyNastran.op2.tables.oes_stressStrain.real.oes_bend import (
            RealBendStressArray, RealBendStrainArray)
        from pyNastran.op2.tables.oef_forces.oef_complex_force_objects import ComplexViscForceArray
        from pyNastran.op2.tables.oef_forces.oef_force_objects import (
            RealCShearForceArray, RealCGapForceArray, RealCWeldForceArray)

        eids = np.array([10, 20], dtype='int32')
        freqs = np.array([5.0, 10.0], dtype='float32')
        times = np.array([0.1, 0.2], dtype='float32')

        # ComplexShear num_wide == 5
        cshear_s = ComplexShearStressArray.add_freq_case(
            'OES1X', 'CSHEAR', eids, np.ones((2, 2, 2), dtype='complex64'), 1, freqs)
        cshear_e = ComplexShearStrainArray.add_freq_case(
            'OSTR1X', 'CSHEAR', eids, np.ones((2, 2, 2), dtype='complex64'), 1, freqs)
        self.assertEqual(cshear_s.num_wide, 5)
        self.assertEqual(cshear_e.num_wide, 5)
        self.assertEqual(cshear_s.format_code, 2)

        # ComplexViscForceArray.add_freq_case
        cvisc = ComplexViscForceArray.add_freq_case(
            'OEF1X', 'CVISC', eids, np.ones((2, 2, 2), dtype='complex64'), 1, freqs)
        self.assertEqual(cvisc.element_type, 24)
        self.assertEqual(cvisc.num_wide, 5)
        self.assertEqual(cvisc.format_code, 2)

        # RealCShearForceArray.add_static_case & add_transient_case
        rshear_s = RealCShearForceArray.add_static_case(
            'OEF1X', 'CSHEAR', eids, np.ones((1, 2, 16), dtype='float32'), 1)
        rshear_t = RealCShearForceArray.add_transient_case(
            'OEF1X', 'CSHEAR', eids, np.ones((2, 2, 16), dtype='float32'), 1, times)
        self.assertEqual((rshear_s.element_type, rshear_s.num_wide), (4, 17))
        self.assertEqual((rshear_t.element_type, rshear_t.num_wide), (4, 17))

        # RealCGapForceArray.add_static_case & add_transient_case
        rgap_s = RealCGapForceArray.add_static_case(
            'OEF1X', 'CGAP', eids, np.ones((1, 2, 8), dtype='float32'), 1)
        rgap_t = RealCGapForceArray.add_transient_case(
            'OEF1X', 'CGAP', eids, np.ones((2, 2, 8), dtype='float32'), 1, times)
        self.assertEqual((rgap_s.element_type, rgap_s.num_wide), (38, 9))
        self.assertEqual((rgap_t.element_type, rgap_t.num_wide), (38, 9))

        # RealCWeldForceArray.add_static_case & add_transient_case
        rweld_s = RealCWeldForceArray.add_static_case(
            'OEF1X', 'CWELD', eids, np.ones((1, 2, 8), dtype='float32'), 1)
        rweld_t = RealCWeldForceArray.add_transient_case(
            'OEF1X', 'WELD', eids, np.ones((2, 2, 8), dtype='float32'), 1, times)
        self.assertEqual((rweld_s.element_type, rweld_s.num_wide), (200, 9))
        self.assertEqual((rweld_t.element_type, rweld_t.num_wide), (200, 9))

        # RealBendStressArray / RealBendStrainArray.add_static_case
        bend_en = np.array([[10, 1], [10, 2], [20, 3], [20, 4]], dtype='int32')
        bend_data = np.ones((1, 4, 9), dtype='float32')
        rbend_s = RealBendStressArray.add_static_case('OES1X1', 'CBEND', bend_en, bend_data, 1)
        rbend_e = RealBendStrainArray.add_static_case('OSTR1X', 'CBEND', bend_en, bend_data, 1)
        self.assertEqual((rbend_s.element_type, rbend_s.num_wide, rbend_s.nelements), (69, 21, 2))
        self.assertEqual((rbend_e.element_type, rbend_e.num_wide, rbend_e.nelements), (69, 21, 2))
        self.assertEqual(rbend_s.s_code, 0)
        self.assertEqual(rbend_e.s_code, 10)

    def test_op2_grid_point_forces_add(self):
        cls = RealGridPointForcesArray
        table_name = 'OGPFB1'
        # modes = np.array([1], dtype='int32')
        # eigenvalues = np.array([2.], dtype='float32')
        # mode_cycles = np.array([3.], dtype='float32')

        node_element6 = np.array([
            [1, 10],
            [1, 0],
            [1, 0],
            [2, 12],
            [2, 0],
            [2, 0],
        ])
        element_names6 = np.array([
            'QUAD4', 'F-OF-SPC', '*TOTALS*',
            'TRIA3', 'F-OF-SPC', '*TOTALS*',
        ], dtype='U8')
        element_names6b = np.array([
            'QUAD4', 'F-OF-SPC', '*TOTALS*',
            'TRIA3', 'F-OF-MPC', '*TOTALS*',
        ], dtype='U8')
        data6 = np.array([[
            [10., 2., 3., 4., 5., 6.],
            [20., 2., 3., 4., 5., 6.],
            [0., 0., 0., 0., 0., 0.],
            [30., 2., 3., 4., 5., 6.],
            [40., 2., 3., 4., 5., 6.],
            [0., 0., 0., 0., 0., 0.],
        ]])

        # static, so easy
        isubcase = 1
        obj = cls.add_static_case(
            table_name, node_element6, element_names6, data6,
            isubcase, is_msc=False)
        str(obj)
        str(obj.print_f06())

        # same lengths, but different data
        times = np.arange(2)
        obj = cls.add_transient_case(
            table_name,
            [node_element6, node_element6],
            [element_names6, element_names6b],
            [data6, data6],
            isubcase, times, is_msc=False)
        str(obj)
        str(obj.print_f06())
        stack_grid_point_force(
            [node_element6, node_element6],
            [element_names6, element_names6b],
            [data6, data6], diff_method='same',
        )

        node_element7 = np.array([
            [1, 10],
            [1, 11],
            [1, 0],
            [1, 0],
            [2, 12],
            [2, 13],
            [2, 0],
        ])
        element_names7 = np.array([
            # 'QUAD4', 'F-OF-SPC', '*TOTALS*',  # og
            # 'TRIA3', 'F-OF-MPC', '*TOTALS*',  # og
            'QUAD4', 'F-OF-SPC', 'F-OF-MPC', '*TOTALS*',
            'TRIA3', 'APP-LOAD', '*TOTALS*',
        ], dtype='U8')
        data7 = np.array([[
            [100., 2., 3., 4., 5., 6.],
            [200., 2., 3., 4., 5., 6.],
            [300., 2., 3., 4., 5., 6.],
            [0., 0., 0., 0., 0., 0.],  # total
            [400., 2., 3., 4., 5., 6.],
            [500., 2., 3., 4., 5., 6.],
            [0., 0., 0., 0., 0., 0.],  # total
        ]])
        times = np.arange(2)

        # different lengths
        obj = cls.add_transient_case(
            table_name,
            [node_element6, node_element7],
            [element_names6, element_names7],
            [data6, data7],
            isubcase, times, is_msc=False)
        str(obj)
        str(obj.print_f06())
        stack_grid_point_force(
            [node_element6, node_element7],
            [element_names6, element_names7],
            [data6, data7], diff_method='same',
        )

    def test_op2_traction(self):
        cls = RealContactTractionAndPressureArray

        isubcase = 1
        nnode = 10
        nodes = np.arange(1, nnode+1, dtype='int32')
        gridtype = np.zeros(nnode, dtype='int32')
        node_gridtype = np.vstack([nodes, gridtype])
        data = np.zeros((1, nnode, 4), dtype='float32')

        table_name = 'OBC1'
        modes = np.array([1], dtype='int32')
        eigenvalues = np.array([2.], dtype='float32')
        mode_cycles = np.array([3.], dtype='float32')

        obj1 = cls.add_static_case(
            table_name, node_gridtype, data,
            isubcase,
            is_msc=False)

        obj2 = cls.add_modal_case(
            table_name, node_gridtype, data,
            isubcase, modes, eigenvalues, mode_cycles,
            is_msc=False)

        times = np.array([3.154], dtype='float32')
        obj3 = cls.add_transient_case(
            table_name, node_gridtype, data,
            isubcase, times,
            is_msc=False)

        obj1.assert_equal(obj1, rtol=1.e-5, atol=1.e-8)
        obj2.assert_equal(obj2, rtol=1.e-5, atol=1.e-8)
        obj3.assert_equal(obj3, rtol=1.e-5, atol=1.e-8)

        obj1.get_stats()
        obj2.get_stats()
        obj3.get_stats()
        f06_file = StringIO()
        obj1.write_f06(f06_file)
        obj2.write_f06(f06_file)
        obj3.write_f06(f06_file)

    def test_grid_point_weight(self):
        """tests GridPointWeight"""
        reference_point = 0
        MO = np.array([
            [9.25, -.933, 0, 0, 2., -2.967],
            [-.933, 10.75, 0., -3., 0., 6.058],
            [0., 0., 20., 5., -10., 0.],
            [0., -3., 5., 8., -2.5, -1.5],
            [2., 0., -10., -2.5, 9.5, 0.],
            [-2.967, 6.058, 0., -1.5, 0., 7.496],
        ])
        weight = make_grid_point_weight(
            reference_point, MO, approach_code=1, table_code=13,
            title='', subtitle='', label='',
            superelement_adaptivity_index='')
        str(weight)

    def test_op2_coupled_acoustic_modes(self):
        """structural eigenvectors of a vibro-acoustic SOL 103 (PARAM,POST,-1)

        models/nx/acoustic/acoustic_capsule_modes: NX 2412 SOL 103 of the
        coarse air-filled capsule (CTETRA PFLUID/MAT10 + CTRIA3 shell on
        separate grids), METHOD(STRUCTURE) (8 modes) + METHOD(FLUID) (6 modes)
        in one subcase. NX writes LAMAS, LAMAF and OUGV1 (structural grids
        only; no fluid eigenvectors). POST -2 writes BOPHIGS instead, which
        used to be read as a matrix and crash ("unexpected tout for
        b'BOPHIGS'"); there is no POST -2 deck in models/nx/acoustic.

        Tested: OUGV1 -> eigenvectors (one per LAMAS mode, at the structural
        grids only; exact ids), no warning logged, 8 structural / 6 fluid
        modes, the first fluid mode is the constant-pressure mode (< 1 Hz)
        and the fluid frequencies increase.
        """
        dirname = MODEL_PATH / 'nx' / 'acoustic'
        log, messages = capture_log(level='warning')
        model = read_bdf(dirname / 'acoustic_capsule_modes.bdf', xref=False, log=log)
        op2 = read_op2(dirname / 'acoustic_capsule_modes.op2', log=log)
        assert b'OUGV1' in op2.table_names, op2.table_names
        assert not messages, messages

        eigenvalues = list(op2.eigenvalues.values())[0]
        vectors = list(op2.eigenvectors.values())[0]
        structural_nids = sorted(nid for nid, node in model.nodes.items() if node.cd != -1)
        assert vectors.data.shape == (len(eigenvalues.cycles), len(structural_nids), 6)
        assert vectors.node_gridtype[:, 0].tolist() == structural_nids

        assert len(eigenvalues.cycles) == 8, eigenvalues.cycles
        fluid = np.asarray(list(op2.eigenvalues_fluid.values())[0].cycles)
        assert len(fluid) == 6, fluid
        assert abs(fluid[0]) < 1.0, fluid[0]  # constant-pressure mode
        assert np.all(np.diff(fluid) >= 0.0), fluid

    def test_cd_displacement(self):
        log = get_logger(level=LOG_LEVEL)
        data_code = {
            'device_code': 1,
            'analysis_code': 1,
            'table_code': 1,
            'nonlinear_factor': None,
            'sort_bits': [0, 0, 0],
            'sort_method': 1,
            'is_msc': True,
            'format_code': 1,
            'data_names': [],
            'tCode': 1,
            'table_name': 'OUGV1',
            '_encoding': 'utf-8',
        }

        bdf_model = BDF(log=log)
        bdf_model.add_grid(1, [0., 0., 0.], cd=0)
        bdf_model.add_grid(2, [0., 0., 0.], cd=1)
        bdf_model.add_grid(3, [0., 0., 0.], cp=2, cd=2)

        bdf_model.add_grid(11, [1., 0., 0.], cd=0)
        bdf_model.add_grid(12, [1., 0., 0.], cd=1)
        bdf_model.add_grid(13, [1., 0., 0.], cp=2, cd=2)

        #bdf_model.add_grid(21, [1., 0., 0.], cd=0)
        #bdf_model.add_grid(22, [1., 0., 0.], cd=1)
        bdf_model.add_grid(23, [1., 90., 0.], cp=2, cd=2)
        bdf_model.add_grid(24, [0., 1., 0.], cp=0, cd=2)
        bdf_model.add_grid(25, [-1., 0., 0.], cp=0, cd=2)

        #bdf_model.add_grid(31, [1., 0., 0.], cp=3, cd=3)  # [0,1,0]
        #bdf_model.add_grid(32, [1., 90., 0.], cp=3, cd=3) # [0,-1,0]

        origin = [0., 0., 0.]
        zaxis = [0., 0., 1.]
        xzplane = [1., 0., 0.]
        bdf_model.add_cord2r(1, origin, zaxis, xzplane, rid=0, comment='')
        unused_coord = bdf_model.add_cord2c(2, origin, zaxis, xzplane, rid=0, comment='')

        origin = [0., 0., 0.]
        zaxis = [1., 0., 0.]
        xzplane = [0., 1., 0.]
        bdf_model.add_cord2c(3, origin, zaxis, xzplane, rid=0, comment='')

        dxyz = np.array([[
            [1., 0., 0., 0., 0., 0.],  # 1
            [1., 0., 0., 0., 0., 0.],  # 2
            [1., 0., 0., 0., 0., 0.],  # 3

            [1., 0., 0., 0., 0., 0.],  # 11
            [1., 0., 0., 0., 0., 0.],  # 12
            [1., 0., 0., 0., 0., 0.],  # 13

            [1., 0., 0., 0., 0., 0.],  # 23 - [0., 1., 0.]
            [1., 0., 0., 0., 0., 0.],  # 24 - answer=same as 23
            [1., 0., 0., 0., 0., 0.],  # 25 - [-1, 0., 0.]

            # [1., 0., 0., 0., 0., 0.], # 31 - [0,1,0]
            # [1., 0., 0., 0., 0., 0.], # 32 - [0,-1,0]
        ]])
        #--------------------------------------------
        # out = bdf_model.get_displacement_index_xyz_cp_cd(
        #     fdtype='float64', idtype='int32', sort_ids=True)
        # out = icd_transform, icp_transform, xyz_cp, nid_cp_cd
        out = bdf_model.get_xyz_in_coord_array(
            cid=0, fdtype='float64', idtype='int32')
        unused_nid_cp_cd, xyz_cid0, unused_xyz_cp, icd_transform, unused_icp_transform = out

        op2_model = OP2(log=log)

        is_sort1 = True
        isubcase = 1
        dt = None
        disp = RealDisplacementArray(data_code, is_sort1, isubcase, dt)
        disp.data = dxyz
        op2_model.displacements[1] = disp

        op2_model.transform_displacements_to_global(
            icd_transform, bdf_model.coords, xyz_cid0=xyz_cid0, debug=True)

        # we're working in a 2D plane
        icd2 = icd_transform[2]
        unused_dispi_cd2 = op2_model.displacements[1].data[0, icd2, :2]
        #op2_model.log.info("dispi2:\n%s" % dispi_cd2)

        dispi = op2_model.displacements[1].data[0, :, :2]
        expected_disp = np.array([
            [1., 0.,],  # 1
            [1., 0.,],  # 2
            [1., 0.,],  # 3

            [1., 0.,],  # 11
            [1., 0.,],  # 12
            [1., 0.,],  # 13

            [0., 1.,],  # 23
            [0., 1.,],  # 24
            [-1., 0.,],  # 25

            #[0., 1.,],  # 31
            #[0., -1.,],  # 32
        ])
        assert is_array_close(dispi, expected_disp)
        # print(is_array_close(dispi, expected_disp))
        # print(dispi)

        ## TODO: fix the thetad in the cid=3 coordinates (nid=33,34)

    def test_spcadd(self):
        """tests loading SPCADD/MPCADDs"""
        model = BDF()
        model.is_debug_file = False
        datai = np.array([2, 1, 10, -1], dtype='int32')
        _read_spcadd_mpcadd(model, 'SPCADD', datai)

        datai = np.array([3, 1, -1], dtype='int32')
        _read_spcadd_mpcadd(model, 'SPCADD', datai)

        datai = np.array([4, 1, 10, -1], dtype='int32')
        _read_spcadd_mpcadd(model, 'MPCADD', datai)

        datai = np.array([5, 1, -1], dtype='int32')
        _read_spcadd_mpcadd(model, 'MPCADD', datai)
        assert len(model.spcadds) == 2, model.spcadds
        assert len(model.mpcadds) == 2, model.mpcadds


class TestOP2LoadAsH5(unittest.TestCase):
    """load_as_h5: results kept on disk in an h5 scratch file"""
    @unittest.skipIf(not IS_TABLES, "No tables")
    def test_load_as_h5_filename(self):
        """load_as_h5_filename puts the scratch file where asked (not next to the op2)
        and the eigenvectors match the in-memory read exactly

        TODO: load_as_h5 only works for some results (e.g. eigenvectors);
        CBAR stress fails in _get_result_group (h5_file is None), so only
        eigenvectors are read here.
        """
        import tempfile
        op2_filename = MODEL_PATH / 'beam_modes' / 'beam_modes_m1.op2'
        ref = read_op2(op2_filename, debug=None)
        with tempfile.TemporaryDirectory() as tmp:
            h5_filename = Path(tmp) / 'scratch.h5'
            op2 = OP2(debug=None)
            op2.set_results(['eigenvectors'])
            op2.load_as_h5 = True
            op2.load_as_h5_filename = str(h5_filename)
            try:
                op2.read_op2(op2_filename)
                assert h5_filename.exists()
                assert not op2_filename.with_suffix('.h5').exists()
                eig = op2.eigenvectors[1]
                assert np.array_equal(eig.data[...], ref.eigenvectors[1].data)
            finally:
                if hasattr(op2, 'h5_file') and op2.h5_file is not None:
                    op2.h5_file.close()


class TestOP2Params(unittest.TestCase):
    """PARAM (PVT/PVT0) reading"""
    def _get_op2(self) -> OP2:
        op2 = OP2(debug=None)
        op2._endian = b'<'
        op2._uendian = '<'
        op2._set_structs(4)
        return op2

    def test_pvt0_rvmass(self):
        """PARAM,RVMASS,YES is an NX string PARAM"""
        op2 = self._get_op2()
        data = (
            b'AUTOSPC ' + struct.pack('<i', 3) + b'YES     ' +
            b'RVMASS  ' + struct.pack('<i', 3) + b'YES     '
        )
        op2._read_pvto_4_helper(data, len(data))
        assert op2.params['RVMASS'].values == ['YES'], op2.params['RVMASS']
        assert op2.params['AUTOSPC'].values == ['YES'], op2.params['AUTOSPC']

    def test_pvt0_record_of_length_584(self):
        """a 584-byte PVT0 record is PARAM data, not a table3 header"""
        op2 = self._get_op2()
        op2.table_name = b'PVT0'
        reader = op2.op2_reader
        data = b'\x00' * 584
        calls = []

        def table3_parser(data, ndata):  # pragma: no cover
            calls.append('table3')
            raise RuntimeError('PVT0 data was sent to the table3 parser')

        def table4_parser(data, ndata):
            calls.append('table4')
            return ndata

        with mock.patch.object(reader, '_get_record_length', return_value=584), \
             mock.patch.object(reader, '_read_record_ndata', return_value=(data, 584)):
            reader._read_subtable_3_4(table3_parser, table4_parser, passer=False)
        assert calls == ['table4'], calls

    def test_pvt0_all_documented_params_32_and_64bit(self):
        """all documented MSC/NX PARAMS defaults round-trip through PVT0 in 32-bit and 64-bit OP2"""
        import tempfile
        from pathlib import Path
        from pyNastran.bdf.cards.params import PARAM, PARAMS
        from pyNastran.op2.writer.op2_stream_writer import OP2StreamWriter

        params_dict = {}
        for entry in PARAMS:
            name = entry[0]
            default = entry[1]
            vals = list(default) if isinstance(default, (list, tuple)) else [default]
            params_dict[name] = PARAM(name, vals)

        with tempfile.TemporaryDirectory() as td:
            for size in (4, 8):
                op2_path = Path(td) / f'all_params_{size}.op2'
                with OP2StreamWriter(op2_path, size=size, nastran_format='nx') as sw:
                    sw.write_params(params_dict)
                op2 = read_op2(str(op2_path), build_dataframe=False, debug=False)
                self.assertEqual(set(op2.params), set(params_dict))
                for key, expected in params_dict.items():
                    got_vals = op2.params[key].values
                    self.assertEqual(len(got_vals), len(expected.values), (size, key))
                    for gv, ev in zip(got_vals, expected.values):
                        if isinstance(ev, float):
                            exp_v = float(np.float32(ev)) if size == 4 else ev
                            self.assertEqual(gv, exp_v, (size, key, gv, exp_v))
                        else:
                            self.assertEqual(gv, ev, (size, key, gv, ev))

    def test_pvt0_unusual_string_param_values_32_and_64bit(self):
        """string PARAM values with digits, dots, spaces, hyphens, underscores round-trip"""
        import tempfile
        from pathlib import Path
        from pyNastran.bdf.cards.params import PARAM
        from pyNastran.op2.writer.op2_stream_writer import OP2StreamWriter

        params_dict = {
            'P1': PARAM('P1', ['8s']),
            'P2': PARAM('P2', ['s8']),
            'P3': PARAM('P3', ['8.0s']),
            'P4': PARAM('P4', ['8 s']),
            'UNITSYS': PARAM('UNITSYS', ['N-MM']),
            'PRTMAXIM': PARAM('PRTMAXIM', ['NOTEST_']),
        }
        with tempfile.TemporaryDirectory() as td:
            for size in (4, 8):
                op2_path = Path(td) / f'str_params_{size}.op2'
                with OP2StreamWriter(op2_path, size=size, nastran_format='nx') as sw:
                    sw.write_params(params_dict)
                op2 = read_op2(str(op2_path), build_dataframe=False, debug=False)
                for key, expected in params_dict.items():
                    self.assertEqual(op2.params[key].values, expected.values, (size, key))


class TestOP2Functions(unittest.TestCase):
    def test_filter1d(self):
        """tests filtering small values out of arrays"""
        a = np.array([1., 2., 0.1])
        i = filter1d(a, zero_tol=0.5)
        res = np.array([0, 1])
        self.assertTrue(np.array_equal(i, res), 'A i=%s res=%s' % (i, res))

        a = np.array([1., 2., 0.1])
        b = np.array([1., -0.1, 0.1])
        res = np.array([0, 1])
        i = filter1d(a, b, zero_tol=0.5)
        self.assertTrue(np.array_equal(i, res), 'B i=%s res=%s' % (i, res))

        a = np.array([1., 2., 0.1])
        b = np.array([1., -0.1, 0.1])
        i = filter1d(a, b, zero_tol=1.1)
        res = np.array([1])
        self.assertTrue(np.array_equal(i, res), 'C i=%s res=%s' % (i, res))

    def test_abs_max_min_global(self):
        #print(iformat('4si3f', 2))
        str(abs_max_min_global([0.0, 2.0, 1.0]))
        str(abs_max_min_global([0.0, 2.0, -1.0]))
        str(abs_max_min_global([0.0, 2.0, -3.0]))
        str(abs_max_min_global(np.array([0.0, 2.0, -3.0])))
        str(abs_max_min_global([1.0]))

        # gets the global max/min value
        str(abs_max_min_global([
            [0.0, 2.0, -3.0],
            [0.0, 2.0, -4.0],
        ]))
        str(abs_max_min_global(np.array([
            [0.0, 2.0, -3.0],
            [0.0, 2.0, -4.0],
        ])))

    def test_abs_max_min_vector(self):
        str(abs_max_min_vector(np.array([
            [0.0, 2.0, 1.0],
            [0.0, 2.0, -1.0],
            [0.0, 2.0, -3.0],
        ])))

        str(abs_max_min_vector([
            [0.0, 2.0, 1.0],
            [0.0, 2.0, -1.0],
            [0.0, 2.0, -3.0],
            [0.0, 2.0, 4.0],
        ]))
        str(abs_max_min_vector(np.array([
            [0.0, 2.0, 1.0],
            [0.0, 2.0, -1.0],
            [0.0, 2.0, -3.0],
            [0.0, 2.0, 4.0],
        ])))

        str(abs_max_min_vector(np.array([
            [3.0, 2.0, -3.0],
            [-3.0, 2.0, 3.0],
        ])))

        # not an array
        # print(abs_max_min([
        #     [0.0, 2.0, 1.0],
        #     [0.0, 2.0, -1.0],
        #     [0.0, 2.0, -3.0],
        #     [0.0, 2.0, 4.0],
        # ]))

    @unittest.skipIf(not IS_PANDAS, 'requires pandas')
    def test_build_pandas_transient_element_node_from_array(self):
        """
        tests the MultiIndex of a transient dataframe built from arrays
        (e.g., a transient plate stress); see #845
        """
        from pyNastran.op2.result_objects.utils_pandas import build_pandas_transient_element_node
        headers = ['fiber_distance', 'oxx', 'oyy']
        eids = np.array([1, 1, 2, 2])
        nids = np.array(['CEN', 'CEN', 'CEN', 'CEN'], dtype=object)
        locations = np.array(['Top', 'Bottom', 'Top', 'Bottom'])
        ntimes = 2
        nrows = len(eids)
        nheaders = len(headers)
        data = np.arange(ntimes * nrows * nheaders, dtype='float64').reshape(
            ntimes, nrows, nheaders)
        column_names = ['Time']
        column_values = [np.array([0.0, 0.1])]
        names = ['ElementID', 'NodeID', 'Location', 'Item']
        data_frame = build_pandas_transient_element_node(
            None, column_values, column_names,
            headers, [eids, nids, locations], data,
            names=names, from_tuples=False, from_array=True)

        assert data_frame.shape == (nrows * nheaders, ntimes), data_frame.shape
        assert data_frame.index.is_unique
        for irow, (eid, nid, location) in enumerate(zip(eids, nids, locations)):
            for iheader, header in enumerate(headers):
                values = data_frame.loc[(eid, nid, location, header)].to_numpy()
                assert np.array_equal(values, data[:, irow, iheader]), (eid, location, header, values)


class TestAutodeskOP2(Tester):
    """various OP2 tests"""
    def _test_op2_autodesk_1(self):
        """tests an Autodesk Nastran example"""
        op2_filename = OP2_TEST_PATH / 'autodesk' / 'aa8lzviq9.op2'
        log = get_logger(level=LOG_LEVEL)
        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=False, write_bdf=False, write_f06=False,
            is_autodesk=True, log=log, stop_on_failure=True, binary_debug=True, quiet=True,
            post=-4)

        assert len(op2.displacements) == 1
        assert len(op2.spc_forces) == 1
        stress = op2.op2_results.stress
        assert len(stress.ctetra_stress) == 1

        isubcase = 1
        ctetra_stress = stress.ctetra_stress[isubcase]
        if IS_PANDAS:
            ctetra_stress.build_dataframe()
        assert ctetra_stress.nelements == 810, ctetra_stress.nelements
        assert ctetra_stress.data.shape == (1, 810*5, 10), ctetra_stress.data.shape

        assert len(stress.cpenta_stress) == 0
        assert len(stress.chexa_stress) == 0
        assert len(op2.grid_point_forces) == 0

    def test_op2_autodesk_2(self):
        """tests an Autodesk Nastran example"""
        op2_filename = MODEL_PATH / 'autodesk' / '9zk6b5uuo.op2'
        log = get_logger(level=LOG_LEVEL)
        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=False, write_bdf=False, write_f06=False,
            log=log, stop_on_failure=True, binary_debug=True, quiet=True,
            is_autodesk=True, post=-4)

        stress = op2.op2_results.stress
        strain_energy = op2.op2_results.strain_energy
        assert len(op2.displacements) == 4, len(op2.displacements)
        assert len(op2.spc_forces) == 4, len(op2.spc_forces)
        assert len(stress.ctetra_stress) == 4, len(stress.ctetra_stress)
        assert len(strain_energy.ctetra_strain_energy) == 4, len(strain_energy.ctetra_strain_energy)

        isubcase = 1
        ctetra_stress = stress.ctetra_stress[isubcase]
        if IS_PANDAS:
            ctetra_stress.build_dataframe()
        nelements = 36
        assert ctetra_stress.nelements == nelements, ctetra_stress.nelements
        assert ctetra_stress.data.shape == (1, nelements*5, 10), ctetra_stress.data.shape

        assert len(stress.cpenta_stress) == 0
        assert len(stress.chexa_stress) == 0
        assert len(op2.grid_point_forces) == 0

    def test_op2_autodesk_3(self):
        """tests an Autodesk Nastran example"""
        op2_filename = MODEL_PATH / 'autodesk' / 'nonlinear_beam.op2'
        log = get_logger(level=LOG_LEVEL)
        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=False, write_bdf=False, write_f06=True,
            log=log, stop_on_failure=True, binary_debug=True, quiet=True,
            is_autodesk=True, post=-4)

        stress = op2.op2_results.stress
        nonlinear = op2.op2_results.nonlinear
        strain_energy = op2.op2_results.strain_energy
        assert len(op2.displacements) == 4, len(op2.displacements)
        assert len(op2.spc_forces) == 4, len(op2.spc_forces)
        assert len(stress.ctetra_stress) == 4, len(stress.ctetra_stress)
        assert len(nonlinear.ctetra_stress_strain) == 4, len(nonlinear.ctetra_stress_strain)

        # isubcase = 1
        # ctetra_stress = op2.ctetra_stress[isubcase]
        # if IS_PANDAS:
        #     ctetra_stress.build_dataframe()
        # nelements = 36
        # assert ctetra_stress.nelements == nelements, ctetra_stress.nelements
        # assert ctetra_stress.data.shape == (1, nelements*5, 10), ctetra_stress.data.shape

        assert len(strain_energy.ctetra_strain_energy) == 0, len(strain_energy.ctetra_strain_energy)
        assert len(stress.cpenta_stress) == 0, len(stress.cpenta_stress)
        assert len(stress.chexa_stress) == 0, len(stress.chexa_stress)
        assert len(op2.grid_point_forces) == 4, len(op2.grid_point_forces)


class TestOptistructOP2(Tester):
    """various OP2 tests"""
    def test_op2_optistruct_1(self):
        """
        Optistruct 2012 Tables : CASECC, GEOM1S, GEOM2S, GEOM3S, GEOM4S, EPTS, MPTS,
                                OUGV1, OES1X
        """
        op2_filename = MODEL_PATH / 'optistruct' / 'hm14.op2'
        make_geom = True
        write_bdf = False
        write_f06 = True
        log = get_logger(level=LOG_LEVEL)
        #debug_file = 'solid_bending.debug.out'
        model = os.path.splitext(op2_filename)[0]
        debug_file = model + '.debug.out'

        if os.path.exists(debug_file):
            os.remove(debug_file)
        read_op2_geom(op2_filename, log=log)
        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=make_geom, write_bdf=write_bdf,
            write_f06=write_f06,
            log=log, stop_on_failure=True, binary_debug=True, quiet=True)
        isubcase = 1

        stress = op2.op2_results.stress
        #strain = op2.op2_results.strain
        force = op2.op2_results.force

        # rod_force = force.crod_force[isubcase]
        # assert rod_force.nelements == 2, rod_force.nelements
        # assert rod_force.data.shape == (7, 2, 2), rod_force.data.shape

        # isubcases = [(1, 1, 1, 0, 'DEFAULT'), (1, 8, 1, 0, 'DEFAULT')]
        # isubcase = isubcases[1]

        #assert len(op2.rod_force) == 0
        assert len(stress.crod_stress) == 0

        assert len(force.cbar_force) == 0
        assert len(stress.cbar_stress) == 0
        assert len(stress.cbeam_stress) == 0

        assert len(stress.cquad4_stress) == 0
        assert len(stress.ctria3_stress) == 0

        ctetra_stress = stress.ctetra_stress[isubcase]
        if IS_PANDAS:
            ctetra_stress.build_dataframe()
        assert ctetra_stress.nelements == 3951, ctetra_stress.nelements
        assert ctetra_stress.data.shape == (1, 19755, 10), ctetra_stress.data.shape

        assert len(stress.cpenta_stress) == 0
        assert len(stress.chexa_stress) == 0

        assert len(op2.grid_point_forces) == 0
        os.remove(debug_file)

    def test_optistruct_2(self):
        op2_filename = MODEL_PATH / 'optistruct' / 'composite_strain_bug' / 'composite_plate_2022.op2'
        make_geom = True
        write_bdf = False
        write_f06 = True
        log = get_logger(level=LOG_LEVEL)
        #debug_file = 'solid_bending.debug.out'
        model = os.path.splitext(op2_filename)[0]
        debug_file = model + '.debug.out'

        if os.path.exists(debug_file):
            os.remove(debug_file)
        read_op2_geom(op2_filename, log=log)
        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=make_geom, write_bdf=write_bdf,
            write_f06=write_f06,
            log=log, stop_on_failure=True, binary_debug=True, quiet=True)


class TestSATKOP2(Tester):
    """various OP2 tests"""
    def test_bdf_op2_satk_1(self):
        """checks pn_mwe_s-solution_1.dat, which tests dynamics matrices"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'satk' / 'pn_mwe_s-solution_1.dat'
        op2_filename = MODEL_PATH / 'satk' / 'pn_mwe_s-solution_1.op2'

        #  can't parse replication
        # unused_fem1, unused_fem2, diff_cards = self.run_bdf(
        #     '', bdf_filename, log=log)
        # diff_cards2 = list(set(diff_cards))
        # diff_cards2.sort()
        # assert len(diff_cards2) == 0, diff_cards2

        unused_model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        # model.safe_cross_reference()
        # save_load_deck(model, run_save_load=False)

        log = get_logger(level=LOG_LEVEL)
        run_op2(op2_filename, make_geom=True, write_bdf=False, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=False, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)

    def test_bdf_op2_satk_2(self):
        """
        checks pn_mwe_s-response_dynamics_1-random_base_excitation_1.op2,
        which tests OUGPK1, OEFPK1 RMS results
        """
        #log = get_logger(level='info')
        #bdf_filename = MODEL_PATH / 'satk' / 'pn_mwe_s-solution_1.dat'
        op2_filename = MODEL_PATH / 'satk' / 'pn_mwe_s-response_dynamics_1-random_base_excitation_1.op2'

        #  can't parse replication
        # unused_fem1, unused_fem2, diff_cards = self.run_bdf(
        #     '', bdf_filename, log=log)
        # diff_cards2 = list(set(diff_cards))
        # diff_cards2.sort()
        # assert len(diff_cards2) == 0, diff_cards2
        #
        # unused_model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        # model.safe_cross_reference()
        # save_load_deck(model, run_save_load=False)

        log = get_logger(level=LOG_LEVEL)
        op2, is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=False, read_bdf=False,
            write_f06=True, write_op2=False,
            is_mag_phase=False,
            is_sort2=False, is_nx=None, delete_f06=True,
            subcases=None, exclude_results=None, short_stats=False,
            compare=False, debug=False, binary_debug=True,
            quiet=True,
            stop_on_failure=True, dev=False,
            build_pandas=True, log=log)
        assert is_passed, is_passed
        str(op2.get_op2_stats())

    def test_bdf_op2_satk_3(self):
        """checks pn_mwe_s-sol_111.dat, which tests PSD tables"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'cbush_psd_bug' / 'pn_mwe_s-sol_111.dat'
        op2_filename = MODEL_PATH / 'cbush_psd_bug' / 'pn_mwe_s-sol_111.op2'
        op2_filename2 = MODEL_PATH / 'cbush_psd_bug' / 'pn_mwe_s-rd_satk-rbe.op2'

        #  can't parse replication
        unused_fem1, unused_fem2, diff_cards = self.run_bdf(
            '', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        model.safe_cross_reference()

        save_load_deck(model, run_save_load=True, run_renumber=False, run_save_load_hdf5=False)

        log = get_logger(level=LOG_LEVEL)
        op2, is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=False, read_bdf=False,
            write_f06=True, write_op2=False,
            is_mag_phase=False,
            is_sort2=False, is_nx=None, delete_f06=True,
            subcases=None, exclude_results=None, short_stats=False,
            compare=False, debug=False, binary_debug=True,
            quiet=True,
            stop_on_failure=True, dev=False,
            build_pandas=True, log=log)
        assert is_passed, is_passed
        # op2_results.psds.accelerations:
        #     (subtitle, analysis_code, stress_strain_flag, node, dof)
        #     ('SUBCASE - MODAL FREQUENCY 1', 9, 4)
        #
        # op2_results.psds.force:
        #     (subtitle, analysis_code, stress_strain_flag, node, dof)
        #     ('SUBCASE - MODAL FREQUENCY 1', 2, 2)
        #     ('SUBCASE - MODAL FREQUENCY 1', 8, 2)
        #
        # op2_results.eqexin: EQEXIN(nid, ndof, doftype); nnodes=7
        # op2_results.gpdt: GPDT(nid_cp_cd_ps, xyz); nnodes=7
        # op2_results.bgpdt: BGPDT(cd, xyz); nnodes=7
        assert len(op2.op2_results.force.cbush_force[1].modes) == 8
        # type=RealCBushForceArray ntimes=8 nelements=1
        # data: [ntimes, nnodes, 6] where 6=[fx, fy, fz, mx, my, mz]
        # data.shape = (8, 1, 6)
        # element.shape = (1,)
        # element name: CBUSH
        # sort1
        # modes = [1 2 3 4 5 6 7 8]; dtype=int32
        # eigns = [1.607e+05 1.607e+05 2.224e+07 1.204e+09 1.204e+09 1.102e+10 1.102e+10
        #        2.544e+10]; dtype=float64
        # cycles = [   63.804    63.804   750.561  5522.769  5522.769 16707.479 16707.479
        #            25385.576]; dtype=float64

        assert len(op2.op2_results.force.cbar_force[1].modes) == 8
        # type=RealCBarForceArray ntimes=8 nelements=5; table_name='OEF1'
        # data: [ntimes, nnodes, 8] where 8=[bending_moment_a1, bending_moment_a2,
        #                                   bending_moment_b1, bending_moment_b2,
        #                                   shear1, shear2, axial, torque]
        # data.shape = (8, 5, 8)
        # element.shape = (5,)
        # element name: CBAR-34
        # sort1
        # modes = [1 2 3 4 5 6 7 8]; dtype=int32
        # eigns = [1.607e+05 1.607e+05 2.224e+07 1.204e+09 1.204e+09 1.102e+10 1.102e+10
        #        2.544e+10]; dtype=float64
        # cycles = [   63.804    63.804   750.561  5522.769  5522.769 16707.479 16707.479
        #            25385.576]; dtype=float64

        assert len(op2.op2_results.psd.accelerations[(3, 5, 2, 0, 0, '', 'RANDOM  103')].freqs) == 127
        # isubcase = 3
        # type=RealAccelerationArray ntimes=127 nnodes=7, table_name=OUGPSD1
        # data: [t1, t2, t3, r1, r2, r3] shape=[127, 7, 6] dtype=float32
        # node_gridtype.shape = (7, 2)
        # sort1
        # freqs = [  20.      20.943   21.93  ... 1861.173 1909.985 2000.   ]; dtype=float32

        key = (3, 5, 2, 0, 0, '', 'RANDOM  103')
        case = op2.op2_results.psd.cbar_force[key]
        assert len(case.freqs) == 127, len(case.freqs)
        # type=RealCBarForceArray ntimes=127 nelements=5; table_name='OEFPSD1'
        # data: [ntimes, nnodes, 8] where 8=[bending_moment_a1, bending_moment_a2,
        #                                    bending_moment_b1, bending_moment_b2,
        #                                    shear1, shear2, axial, torque]
        # data.shape = (127, 10, 8)
        # element.shape = (5,)
        # element name: CBAR-34
        # sort1
        # freqs = [  20.      20.943   21.93  ... 1861.173 1909.985 2000.   ]; dtype=float32

        assert len(op2.op2_results.psd.cbush_force[(3, 5, 2, 0, 0, '', 'RANDOM  103')].freqs) == 127
        # type=RealCBushForceArray ntimes=1 nelements=127
        # data: [ntimes, nnodes, 6] where 6=[fx, fy, fz, mx, my, mz]
        # data.shape = (127, 1, 6)
        # element.shape = (1,)
        # element name: CBUSH
        # sort1
        # freqs = [  20.      20.943   21.93  ... 1861.173 1909.985 2000.   ]; dtype=float32

        assert len(op2.op2_results.rms.accelerations[(3, 5, 1, 0, 0, '', 'RANDOM  103')].freqs) == 1
        # isubcase = 3
        # type=RealAccelerationArray ntimes=1 nnodes=7, table_name=OUGRMS1
        # data: [t1, t2, t3, r1, r2, r3] shape=[1, 7, 6] dtype=float32
        # node_gridtype.shape = (7, 2)
        # sort1
        # freqs = [0.]; dtype=float32

        assert len(op2.op2_results.rms.cbar_force[(3, 5, 1, 0, 0, '', 'RANDOM  103')].freqs) == 1
        # type=RealCBarForceArray ntimes=1 nelements=5; table_name='OEFRMS1'
        # data: [ntimes, nnodes, 8] where 8=[bending_moment_a1, bending_moment_a2,
        #        bending_moment_b1, bending_moment_b2, shear1, shear2, axial, torque]
        # data.shape = (1, 5, 8)
        # element.shape = (5,)
        # element name: CBAR-34
        # sort1
        # freqs = [0.]; dtype=float32

        assert len(op2.op2_results.rms.cbush_force[(3, 5, 1, 0, 0, '', 'RANDOM  103')].freqs) == 1
        # type=RealCBushForceArray ntimes=1 nelements=1
        # data: [ntimes, nnodes, 6] where 6=[fx, fy, fz, mx, my, mz]
        # data.shape = (1, 1, 6)
        # element.shape = (1,)
        # element name: CBUSH
        # sort1
        # freqs = [0.]; dtype=float32

        assert len(op2.op2_results.no.accelerations[(3, 5, 1, 0, 0, '', 'RANDOM  103')].freqs) == 1
        # isubcase = 3
        # type=RealAccelerationArray ntimes=1 nnodes=7, table_name=OUGNO1
        # data: [t1, t2, t3, r1, r2, r3] shape=[1, 7, 6] dtype=float32
        # node_gridtype.shape = (7, 2)
        # sort1
        # freqs = [0.]; dtype=float32

        assert len(op2.op2_results.no.cbar_force[(3, 5, 1, 0, 0, '', 'RANDOM  103')].freqs) == 1
        # type=RealCBarForceArray nelements=5; table_name='OEFNO1'
        # data: [1, nnodes, 8] where 8=[bending_moment_a1, bending_moment_a2,
        #                               bending_moment_b1, bending_moment_b2,
        #                               shear1, shear2, axial, torque]
        # data.shape = (1, 5, 8)
        # element.shape = (5,)
        # element name: CBAR-34
        # sort1
        # freqs = [0.]; dtype=float32

        assert len(op2.op2_results.no.cbush_force[(3, 5, 1, 0, 0, '', 'RANDOM  103')].freqs) == 1
        # type=RealCBushForceArray nelements=1
        # data: [1, nnodes, 6] where 6=[fx, fy, fz, mx, my, mz]
        # data.shape = (1, 1, 6)
        # element.shape = (1,)
        # element name: CBUSH
        # sort1
        # freqs = [0.]; dtype=float32

        str(op2.eigenvalues[''])
        # type=RealEigenvalues neigenvalues=8
        #   title, extraction_order, eigenvalues, radians, cycles,
        #   generalized_mass, generalized_stiffness

        str(op2.matrices['BHH'])
        str(op2.matrices['KHH'])
        # Matrix['BHH']; shape=(8, 8); type=scipy.sparse._coo.coo_matrix; dtype=float64;    desc=symmetric
        # Matrix['KHH']; shape=(8, 8); type=scipy.sparse._coo.coo_matrix; dtype=complex128; desc=symmetric

        str(op2.get_op2_stats())

        op2, is_passed = run_op2(
            op2_filename2, make_geom=True, write_bdf=False, read_bdf=False,
            write_f06=True, write_op2=False,
            is_mag_phase=False,
            is_sort2=False, is_nx=None, delete_f06=True,
            subcases=None, exclude_results=None, short_stats=False,
            compare=False, debug=False, binary_debug=True,
            quiet=True,
            stop_on_failure=True, dev=False,
            build_pandas=True, log=log)
        assert is_passed, is_passed
        #print(op2.get_op2_stats())
        #op2_results.gpdt: GPDT(nid_cp_cd_ps, xyz); nnodes=7

        assert len(op2.op2_results.psd.displacements[(1, 5, 2, 0, 0, '', '')].freqs) == 298
        # isubcase = 1
        # type=RealDisplacementArray ntimes=298 nnodes=6, table_name=OUGPSD1
        # data: [t1, t2, t3, r1, r2, r3] shape=[298, 6, 6] dtype=float32
        # node_gridtype.shape = (6, 2)
        # sort1
        # freqs = [  20.      20.222   20.447 ... 1987.249 1993.657 2000.   ]; dtype=float32

        assert len(op2.op2_results.psd.accelerations[(1, 5, 2, 0, 0, '', '')].freqs) == 298
        # isubcase = 1
        # type=RealAccelerationArray ntimes=298 nnodes=6, table_name=OUGPSD1
        # data: [t1, t2, t3, r1, r2, r3] shape=[298, 6, 6] dtype=float32
        # node_gridtype.shape = (6, 2)
        # sort1
        # freqs = [  20.      20.222   20.447 ... 1987.249 1993.657 2000.   ]; dtype=float32

        assert len(op2.op2_results.psd.cbar_force[(1, 5, 2, 0, 0, '', '')].freqs) == 298
        # type=RealCBarForceArray ntimes=298 nelements=5; table_name='OEFPSD1'
        # data: [ntimes, nnodes, 8] where 8=[bending_moment_a1, bending_moment_a2,
        #                                    bending_moment_b1, bending_moment_b2,
        #                                    shear1, shear2, axial, torque]
        # data.shape = (298, 10, 8)
        # element.shape = (5,)
        # element name: CBAR-34
        # sort1
        # freqs = [  20.      20.222   20.447 ... 1987.249 1993.657 2000.   ]; dtype=float32

        assert len(op2.op2_results.psd.cbush_force[(1, 5, 2, 0, 0, '', '')].freqs) == 298
        # type=RealCBushForceArray ntimes=1 nelements=298
        # data: [ntimes, nnodes, 6] where 6=[fx, fy, fz, mx, my, mz]
        # data.shape = (298, 1, 6)
        # element.shape = (1,)
        # element name: CBUSH
        # sort1
        # freqs = [  20.      20.222   20.447 ... 1987.249 1993.657 2000.   ]; dtype=float32

        rms = op2.op2_results.rms
        assert len(rms.displacements[(1, 5, 1, 0, 0, '', '')].freqs) == 1
        assert len(rms.velocities[(1, 5, 1, 0, 0, '', '')].freqs) == 1
        assert len(rms.accelerations[(1, 5, 1, 0, 0, '', '')].freqs) == 1
        assert len(rms.cbar_force[(1, 5, 1, 0, 0, '', '')].freqs) == 1
        assert len(rms.cbush_force[(1, 5, 1, 0, 0, '', '')].freqs) == 1


class TestNX(Tester):
    def test_nx_grid_point_forces_64(self):
        """tests a 64-bit RealGridPointForcesArray"""
        log = get_logger(level=LOG_LEVEL)
        folder = MODEL_PATH / 'nx'
        op2_filename = folder / 'z402cdamp1_04.op2'
        bdf_filename = folder / 'z402cdamp1_04.bdf'
        op2_model, unused_is_passed = run_op2(
            op2_filename, make_geom=False, write_bdf=False, read_bdf=None, write_f06=True,
            write_op2=False, write_hdf5=IS_TABLES, is_mag_phase=False, is_sort2=False,
            is_nx=True, delete_f06=True, build_pandas=True, subcases=None,
            exclude_results=None, short_stats=False, compare=True, debug=False, log=log,
            binary_debug=True, quiet=True, stop_on_failure=True,
            dev=False, xref_safe=False, post=None, load_as_h5=False)

    def test_nx_rotor_1(self):
        log = get_logger(level=LOG_LEVEL)
        folder = MODEL_PATH / 'nx' / 'rotor'
        op2_filename = folder / 'rotor049.op2'
        bdf_filename = folder / 'rotor049.dat'
        # unused_op2 = read_op2_geom(op2_filename, xref=False, log=log)

        op2_model, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=False, read_bdf=None, write_f06=True,
            write_op2=True, write_hdf5=IS_TABLES, is_mag_phase=False, is_sort2=False,
            is_nx=None, delete_f06=True, build_pandas=True, subcases=None,
            exclude_results=None, short_stats=False, compare=True, debug=False, log=log,
            binary_debug=True, quiet=True, stop_on_failure=True,
            dev=False, xref_safe=False, post=None, load_as_h5=False)
        cddata = op2_model.op2_results.cddata  # campbell_data
        campbell_data = cddata[2]
        assert campbell_data.is_sort1() is True
        assert campbell_data.is_sort2() is False
        assert campbell_data.is_real() is False
        assert campbell_data.is_complex() is True
        if IS_MATPLOTLIB:
            campbell_data.plot()

    def test_cddata_method1_eq_hdf5(self):
        import struct
        import tempfile
        from pyNastran.op2.result_objects.campbell import CampbellData

        # 1) CampbellData.__eq__
        c1 = CampbellData(2, [{'RPM': np.array([0.0, 100.0]), 'eigenfreq': np.array([10.0, 12.0])}])
        c2 = CampbellData(2, [{'RPM': np.array([0.0, 100.0]), 'eigenfreq': np.array([10.0, 12.0])}])
        c_diff_sol = CampbellData(3, [{'RPM': np.array([0.0, 100.0]), 'eigenfreq': np.array([10.0, 12.0])}])
        c_diff_val = CampbellData(2, [{'RPM': np.array([0.0, 200.0]), 'eigenfreq': np.array([10.0, 12.0])}])
        c_diff_len = CampbellData(2, [])
        self.assertEqual(c1, c2)
        self.assertNotEqual(c1, c_diff_sol)
        self.assertNotEqual(c1, c_diff_val)
        self.assertNotEqual(c1, c_diff_len)
        self.assertNotEqual(c1, 'not_campbell')

        # 2) HDF5 export/reload round-trip on rotor049.op2
        op2_filename = MODEL_PATH / 'nx' / 'rotor' / 'rotor049.op2'
        op2_model = read_op2(op2_filename, debug=False)
        cd_orig = op2_model.op2_results.cddata[2]
        if IS_TABLES:
            from pyNastran.op2.op2_interface.hdf5_interface import (
                export_op2_to_hdf5_filename, load_op2_from_hdf5_filename,
            )
            with tempfile.TemporaryDirectory() as tmpdir:
                h5_path = os.path.join(tmpdir, 'rotor049_cddata.h5')
                export_op2_to_hdf5_filename(h5_path, op2_model)
                reloaded = load_op2_from_hdf5_filename(h5_path, log=op2_model.log)
                self.assertIn(2, reloaded.op2_results.cddata)
                self.assertEqual(reloaded.op2_results.cddata[2], cd_orig)

        # 3) Synthetic binary OP2 with CDDATA method=1 (must not raise UnboundLocalError)
        def _rec(payload: bytes) -> bytes:
            return struct.pack('<i', len(payload)) + payload + struct.pack('<i', len(payload))

        def _marker(val: int) -> bytes:
            return _rec(struct.pack('<i', val))

        def _data_rec(payload: bytes) -> bytes:
            return _marker(len(payload) // 4) + _rec(payload)

        op2_bytes = b''.join([
            _marker(2),
            _rec(b'CDDATA  '),
            _marker(-1),
            _data_rec(struct.pack('<7i', 101, 2, 1, 7, 0, 1, 0)),
            _marker(-2), _marker(1), _marker(0),
            _data_rec(struct.pack('<8si', b'CDDATA  ', 1)),
            _marker(-3), _marker(1), _marker(0),
            _data_rec(struct.pack('<4i', 1, 1, 10011, 0)),
            _marker(-4), _marker(1), _marker(0),
            _marker(0),  # end of CDDATA records
            _marker(0),  # end of OP2 file
        ])
        with tempfile.TemporaryDirectory() as tmpdir:
            m1_path = os.path.join(tmpdir, 'cddata_method1.op2')
            with open(m1_path, 'wb') as f:
                f.write(op2_bytes)
            op2_m1 = read_op2(m1_path, debug=False)
            self.assertEqual(op2_m1.op2_results.cddata, {})

    def test_nx_response_spectrum_1(self):
        """NX SOL 103 RSAPPLY (response spectrum) of a 3-bar cantilever, 8 methods.

        One subcase per RSPOPT method: 1 ABS, 2 SRSS, 3 NRL, 4 CQC, 5 DSUM, 6 ROSE,
        7 GRP, 8 TEN. RSAPPLY writes DISP/VELO/ACCE as OUPV1 tables with thermal=0
        and SPCF as OQP1, all at TIME=0.

        Two modes respond to the Z input: mode 1 (3741.902 Hz) and mode 4
        (21122.52 Hz); mode 2 bends in Y, mode 3 is axial. Per value, with modal peaks a, b:
        ABS = |a| + |b| and SRSS = sqrt(a^2 + b^2) give |a b|; then

        - NRL = ABS (two modes), GRP = TEN = SRSS (modes 5.6x apart); rtol=1e-6
        - CQC^2 = SRSS^2 + 2 rho a b (Der Kiureghian 1981, zeta=0.02)
        - DSUM^2 = SRSS^2 + 2 eps |a b|, ROSE^2 = SRSS^2 + 2 eps a b
          (RG 1.92 eps, duration = FACTOR = 1 s)
          cross-term coefficients to rtol=0.02 (a 1e-5 difference of float32 data)

        Also: no warnings reading the bdf/op2, and the f06/op2 round trip (run_op2).
        """
        folder = MODEL_PATH / 'nx' / 'response_spectrum'
        op2_filename = folder / 'rsa_cantilever.op2'
        bdf_filename = folder / 'rsa_cantilever.bdf'
        log, messages = capture_log(level='warning')
        read_bdf(bdf_filename, xref=False, log=log)
        op2 = read_op2(op2_filename, log=log)
        assert not messages, messages

        isubcases = list(range(1, 9))
        for results in (op2.displacements, op2.velocities, op2.accelerations, op2.spc_forces):
            assert sorted(results) == isubcases, sorted(results)
        methods = ['ABS', 'SRSS', 'NRL', 'CQC', 'DSUM', 'ROSE', 'GRP', 'TEN']
        for isubcase, method in zip(isubcases, methods):
            # NX tags RSA results as a transient (analysis_code=6) at TIME=0,
            # like its f06; the subcase LABEL names the method
            for res in (op2.displacements[isubcase], op2.velocities[isubcase],
                        op2.accelerations[isubcase], op2.spc_forces[isubcase],
                        op2.op2_results.force.cbar_force[isubcase]):
                assert res.label.split() == [method, 'SUBCASE', str(isubcase)], res.label
                assert res.analysis_code == 6, res.analysis_code
                assert np.array_equal(res._times, [0.0]), res._times
            assert op2.velocities[isubcase].table_name == 'OUPV1'
            assert op2.spc_forces[isubcase].table_name == 'OQP1'
            disp = op2.displacements[isubcase]
            assert disp.data.shape == (1, 4, 6), disp.data.shape
            assert np.all(disp.data[0, 0, :] == 0.0)    # the clamped root

        # free-grid T3 displacement of each method
        tz = {isubcase: op2.displacements[isubcase].data[0, 1:, 2].astype('float64')
              for isubcase in isubcases}
        abs_, srss, nrl, cqc, dsum, rose, grp, ten = (tz[i] for i in isubcases)
        assert np.all(srss > 0.0) and np.all(abs_ > srss)
        assert np.allclose(nrl, abs_, rtol=1e-6)
        assert np.allclose(grp, srss, rtol=1e-6)
        assert np.allclose(ten, srss, rtol=1e-6)

        zeta, duration = 0.02, 1.0
        w1, w4 = 2 * np.pi * 3741.902, 2 * np.pi * 21122.52
        r = w4 / w1
        rho = (8 * zeta ** 2 * (1 + r) * r ** 1.5
               / ((1 - r ** 2) ** 2 + 4 * zeta ** 2 * r * (1 + r ** 2)
                  + 8 * zeta ** 2 * r ** 2))
        wd1, wd4 = w1 * np.sqrt(1 - zeta ** 2), w4 * np.sqrt(1 - zeta ** 2)
        z1, z4 = zeta + 2 / (duration * w1), zeta + 2 / (duration * w4)
        eps = 1 / (1 + ((wd1 - wd4) / (z1 * w1 + z4 * w4)) ** 2)

        ab = (abs_ ** 2 - srss ** 2) / 2                 # |a b|
        assert np.allclose(np.abs(cqc ** 2 - srss ** 2) / (2 * ab), rho, rtol=0.02)
        assert np.allclose((dsum ** 2 - srss ** 2) / (2 * ab), eps, rtol=0.02)
        assert np.allclose(np.abs(rose ** 2 - srss ** 2) / (2 * ab), eps, rtol=0.02)

        log = get_logger(level=LOG_LEVEL)
        run_op2(
            op2_filename, make_geom=False, write_bdf=False, read_bdf=None, write_f06=True,
            write_op2=True, write_hdf5=IS_TABLES, is_mag_phase=False, is_sort2=False,
            is_nx=True, delete_f06=True, build_pandas=True, subcases=None,
            exclude_results=None, short_stats=False, compare=True, debug=False, log=log,
            binary_debug=True, quiet=True, stop_on_failure=True,
            dev=False, xref_safe=False, post=None, load_as_h5=False)

    def test_nx_normalized_mass_density_1(self):
        log = get_logger(level=LOG_LEVEL)
        folder = MODEL_PATH / 'nx' / 'normalized_mass_density'
        op2_filename = folder / 's200tpgdsobj2e.op2'
        bdf_filename = folder / 's200tpgdsobj2e.dat'
        #unused_op2 = read_op2_geom(op2_filename, xref=False, log=log)

        unused_op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=False, read_bdf=None, write_f06=True,
            write_op2=True, write_hdf5=IS_TABLES, is_mag_phase=False, is_sort2=False,
            is_nx=None, delete_f06=True, build_pandas=True, subcases=None,
            exclude_results=None, short_stats=False, compare=True, debug=False, log=log,
            binary_debug=True, quiet=True, stop_on_failure=True,
            dev=False, xref_safe=False, post=None, load_as_h5=False)

    def test_nx_normalized_mass_density_2(self):
        log = get_logger(level=LOG_LEVEL)
        folder = MODEL_PATH / 'nx' / 'normalized_mass_density'
        op2_filename = folder / 's200tpgext1.op2'
        bdf_filename = folder / 's200tpgext1.dat'
        #unused_op2 = read_op2_geom(op2_filename, xref=False, log=log)

        unused_op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=False, read_bdf=None, write_f06=True,
            write_op2=True, write_hdf5=IS_TABLES, is_mag_phase=False, is_sort2=False,
            is_nx=None, delete_f06=True, build_pandas=True, subcases=None,
            exclude_results=None, short_stats=False, compare=True, debug=False, log=log,
            binary_debug=True, quiet=True, stop_on_failure=True,
            dev=False, xref_safe=False, post=None, load_as_h5=False)

    def test_op2_bwb_trim(self):
        log = SimpleLogger(level=LOG_LEVEL)
        # log = SimpleLogger(level='debug')
        BWB_PATH = MODEL_PATH / 'bwb'
        op2_filename = BWB_PATH / 'bwb_saero_trim.op2'
        f06_filename = BWB_PATH / 'bwb_saero_trim.test_op2.f06'
        model = read_op2_geom(op2_filename, log=log, xref=False)
        trim = model.op2_results.trim

        assert len(trim.variables) == 1, trim.variables
        assert len(trim.derivatives) == 1, trim.derivatives
        assert len(trim.hinge_moment_derivatives) == 1, trim.hinge_moment_derivatives
        assert len(trim.control_surface_position_hinge_moment) == 1, trim.control_surface_position_hinge_moment
        assert len(trim.aero_pressure) == 1, trim.aero_pressure
        assert len(trim.aero_force) == 1, trim.aero_force

        # combine_results collapses trim results to the subcase id
        # (hinge_moment_derivatives stays keyed by control surface)
        key = 1
        str(trim.derivatives[key])
        str(trim.control_surface_position_hinge_moment[key])
        str(trim.aero_pressure[key])
        str(trim.aero_force[key])
        str(trim.variables[key])

        key = (1, 1, 1, 0, 0, '', 'TFLAP')
        str(trim.hinge_moment_derivatives[key])

        model.get_op2_stats(short=True)
        model.get_op2_stats(short=False)
        model.write_f06(f06_filename)

    def test_nx_flutter(self):
        """reads/writes the wing_b1 flutter OP2 (geometry, F06, BDF round trip)

        Notes
        -----
        The geometry has ~1000 near-duplicate CORD2x cards, so each one logs a
        multi-line 'replacing coord' warning (~400 KB of output). Only errors
        are logged here.
        """
        log = SimpleLogger(level='error')
        op2_filename = MODEL_PATH / 'aero' / 'flutter_bug' / 'wing_b1.op2'
        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=True, read_bdf=True, write_f06=True,
            write_op2=False, write_hdf5=IS_TABLES, is_mag_phase=False, is_sort2=False,
            is_nx=None, delete_f06=True, build_pandas=True, subcases=None,
            exclude_results=None, short_stats=False, compare=True, debug=False, log=log,
            binary_debug=True, quiet=True, stop_on_failure=True,
            dev=False, xref_safe=False, post=None, load_as_h5=False)
        # assert len(op2.eigenvalues)

    def test_nx_bougv1_bophig_eigenvectors(self) -> None:
        """NX BOPHIG and BOUGV1 real modes are read with use_table_name_in_code

        NX SOL 146 (PARAM,LMODES) writes the real modes to both BOPHIG and
        BOUGV1 (table_code=7, analysis_code=2; BOUGV1 is truncated to LMODES).
        Both have the same result key, so by default the second table raises
        OverwriteTableError.  use_table_name_in_code=True adds the table name to
        the key, so both are stored in eigenvectors.

        The OP2 is synthesized (no Nastran run): the real BOPHIG modes of
        0012_flutter.op2 are copied into a BOUGV1 (approach_code=21) and written
        with an NX header.

        Tests (exact; data is unchanged by the round trip):
        - default read raises OverwriteTableError
        - use_table_name_in_code=True reads BOPHIG and BOUGV1 into eigenvectors
        - both hold the same mode shapes
        """
        log = SimpleLogger(level=LOG_LEVEL)
        op2_filename = MODEL_PATH / 'aero' / '2_mode_flutter' / '0012_flutter.op2'
        model = read_op2(op2_filename, include_results=['eigenvectors'], debug=None, log=log)
        assert model.is_nx
        key = [key for key, eig in model.eigenvectors.items()
               if eig.table_name == 'BOPHIG' and eig.analysis_code == 2][0]
        bophig = model.eigenvectors[key]

        bougv1 = copy.deepcopy(bophig)
        bougv1.table_name = 'BOUGV1'
        bougv1.approach_code = 21  # analysis_code=2 (modes), device_code=1
        bougv1.device_code = 1
        bougv1.data_code['table_name'] = 'BOUGV1'
        bougv1.data_code['approach_code'] = 21
        bougv1.data_code['device_code'] = 1
        model.eigenvectors = {key + ('BOPHIG',): bophig, key + ('BOUGV1',): bougv1}

        with tempfile.TemporaryDirectory() as dirname:
            op2_filename_out = Path(dirname) / 'tmp_nx_bougv1_modes.op2'
            model.write_op2(op2_filename_out, post=-1, nastran_format='nx')
            with self.assertRaises(OverwriteTableError):
                read_op2(op2_filename_out, debug=None, log=log)

            model2 = OP2(debug=None, log=log)
            model2.use_table_name_in_code = True
            model2.read_op2(op2_filename_out)

        assert len(model2.displacements) == 0, model2.displacements
        eigs = {eig.table_name: eig for eig in model2.eigenvectors.values()}
        assert sorted(eigs) == ['BOPHIG', 'BOUGV1'], model2.eigenvectors
        for keyi, eig in model2.eigenvectors.items():
            table_name = eig.table_name
            assert keyi[-1] == table_name, (keyi, table_name)
            assert type(eig).__name__ == 'RealEigenvectorArray', (table_name, type(eig))
            assert eig.analysis_code == 2, (table_name, eig.analysis_code)
            assert np.array_equal(eig.node_gridtype, bophig.node_gridtype), table_name
            assert np.array_equal(eig.data, bophig.data), table_name

    def test_nx_glue_slide_distance(self):
        """test NX 2020 version"""
        # log = SimpleLogger(level='warning')
        log = SimpleLogger(level=LOG_LEVEL)
        # log = SimpleLogger(level='debug')
        op2_filename = MODEL_PATH / 'nx' / 'glue' / 'n401gsh01.op2'
        # read_op2(op2_filename)
        #bdf_filename = folder / 'rms_tr0i_oesrmx1.bdf'
        #unused_op2 = read_op2_geom(op2_filename, xref=False, log=log)

        unused_op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=True, read_bdf=True, write_f06=True,
            write_op2=True, write_hdf5=IS_TABLES, is_mag_phase=False, is_sort2=False,
            is_nx=None, delete_f06=True, build_pandas=True, subcases=None,
            exclude_results=None, short_stats=False, compare=True, debug=False, log=log,
            binary_debug=True, quiet=True, stop_on_failure=True,
            dev=False, xref_safe=False, post=None, load_as_h5=False)

    def test_nx_gpforce_mass_names(self):
        """
        NX 2412 SOL 109 GPFORCE source names of mass elements (exact set):
        CONM1/CONM2 keep the C, CMASS1/2/3 are written as MASS1/2/3
        """
        log = get_logger(level=LOG_LEVEL)
        op2_filename = MODEL_PATH / 'elements' / 'time_mass_gpforce_nx.op2'
        model = read_op2(op2_filename, log=log)
        gpforce = next(iter(model.grid_point_forces.values()))
        names = {name.strip() for name in np.asarray(gpforce.element_names).ravel()}
        assert {'CONM1', 'CONM2', 'MASS1', 'MASS2', 'MASS3'} <= names, names

    def test_nx_bolt(self):
        """test NX 2020 version

        SOL 402 writes a 64-bit OP2 (OP2FMT=0): grid tables keep float64 on read
        (exact dtype check), and the 32-bit writer round trip still reads back.
        """
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'nx' / 'bolt' / 's402bolt304.bdf'
        op2_filename = MODEL_PATH / 'nx' / 'bolt' / 's402bolt304.op2'
        #unused_op2 = read_op2_geom(op2_filename, xref=False, log=log)
        model = read_op2(op2_filename, log=log)
        for disp in model.displacements.values():
            assert disp.size == 8, disp.size
            assert disp.data.dtype == np.float64, disp.data.dtype

        unused_op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=True, read_bdf=True, write_f06=True,
            write_op2=True, write_hdf5=IS_TABLES, is_mag_phase=False, is_sort2=False,
            is_nx=None, delete_f06=True, build_pandas=True, subcases=None,
            exclude_results=None, short_stats=False, compare=True, debug=False, log=log,
            binary_debug=True, quiet=True, stop_on_failure=True,
            dev=False, xref_safe=False, post=None, load_as_h5=False)

    def test_nx_initial_final_separation(self):
        """
        checks nx/contact_model.bdf, which tests
        initial/final contact separation distance
        """
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'nx' / 'contact_model.bdf'
        op2_filename = MODEL_PATH / 'nx' / 'contact_model.op2'

        #  can't parse replication
        unused_fem1, unused_fem2, diff_cards = self.run_bdf(
            '', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        unused_model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        #model.safe_cross_reference()

        #save_load_deck(model, run_save_load=False)

        log = get_logger(level=LOG_LEVEL)
        run_op2(op2_filename, make_geom=True, write_bdf=False, read_bdf=True,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=False, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)

    def test_nx_composite_solids(self):
        """
        checks nx/composite_solids/test.bdf, which tests
        centroidal CHEXA composite stress
        """
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'nx' / 'composite_solids' / 'test.bdf'
        op2_filename = MODEL_PATH / 'nx' / 'composite_solids' / 'test.op2'

        #  can't parse replication
        unused_fem1, unused_fem2, diff_cards = self.run_bdf(
            '', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        unused_model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        #model.safe_cross_reference()

        #save_load_deck(model, run_save_load=False)

        log = get_logger(level=LOG_LEVEL)
        run_op2(op2_filename, make_geom=True, write_bdf=False, read_bdf=True,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=False, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)

    def test_nx_thermal_plastic_strain(self):
        """tests thermal and plastic quad4 strain"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'nx' / 'laminate' / 'laminate_elstrn_fiber_center.bdf'
        op2_filename = MODEL_PATH / 'nx' / 'laminate' / 'laminate_elstrn_fiber_center.op2'

        #  can't parse replication
        unused_fem1, unused_fem2, diff_cards = self.run_bdf(
            '', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        unused_model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        #model.safe_cross_reference()

        #save_load_deck(model, run_save_load=False)

        log = get_logger(level=LOG_LEVEL)
        run_op2(op2_filename, make_geom=True, write_bdf=False, read_bdf=True,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=False, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)

    def test_nx_composite_solids_corner(self):
        """
        checks nx/composite_solids/test_nx_corner.bdf, which tests
        corner CHEXA composite stress
        """
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'nx' / 'composite_solids' / 'test_nx_corner.bdf'
        op2_filename = MODEL_PATH / 'nx' / 'composite_solids' / 'test_nx_corner.op2'

        #  can't parse replication
        unused_fem1, unused_fem2, diff_cards = self.run_bdf(
            '', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        unused_model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        #model.safe_cross_reference()

        #save_load_deck(model, run_save_load=False)

        log = get_logger(level=LOG_LEVEL)
        run_op2(op2_filename, make_geom=True, write_bdf=False, read_bdf=True,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=False, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)

    def test_nx_cplstn(self):
        """CPLSTN3, CPLSTN4, CPLSTN6, CPLSTN8"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'other' / 'conedg01e.bdf'
        op2_filename = MODEL_PATH / 'other' / 'conedg01e.op2'

        #  can't parse replication
        unused_fem1, unused_fem2, diff_cards = self.run_bdf(
            '', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        model.safe_cross_reference()
        save_load_deck(model, run_save_load=False, run_renumber=False)

        log = get_logger(level=LOG_LEVEL)
        exclude_results = None  # ['*cplstn3*']
        run_op2(op2_filename, make_geom=True, write_bdf=False, read_bdf=True,
                write_f06=True, write_op2=False, write_hdf5=False,  # IS_TABLES
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=exclude_results,
                short_stats=False,
                compare=True, debug=True, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)

    def test_nx_sol111_solid_stress(self):
        """OESVM1 for solids"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'nx' / 'sol111_solid_stress' / 'nx_sine.bdf'
        op2_filename = MODEL_PATH / 'nx' / 'sol111_solid_stress' / 'nx_sine.op2'

        unused_fem1, unused_fem2, diff_cards = self.run_bdf(
            '', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        #model = read_bdf(bdf_filename, debug=False, log=log, xref=True)
        #save_load_deck(model)

        log = get_logger(level=LOG_LEVEL)
        run_op2(op2_filename, make_geom=True, write_bdf=False, read_bdf=True,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=False, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)

    def test_nx_sol401_tstep1(self):
        """Test SOL401 simulation with a TSTEP1 card."""

        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'nx' / 'sol401' / 'sol401_tstep1.dat'
        op2_filename = MODEL_PATH / 'nx' / 'sol401' / 'sol401_tstep1.op2'

        #  can't parse replication
        unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        model.safe_cross_reference()
        save_load_deck(model, run_save_load=False, run_renumber=False)

        log = get_logger(level=LOG_LEVEL)
        exclude_results = None  # ['*cplstn3*']
        run_op2(op2_filename, make_geom=True, write_bdf=False, read_bdf=True,
                write_f06=True, write_op2=False, write_hdf5=False,  # IS_TABLES
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=exclude_results,
                short_stats=False,
                compare=False, debug=True, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)

    @unittest.skipUnless(
        (MODEL_PATH / 'nx' / 'contact_sol401' / 'punch_contact_sol401.op2').exists(),
        'missing punch_contact_sol401.op2 (not git-added)')
    def test_nx_sol401_contact_solid_stress(self):
        """
        NX 2412 SOL 401 frictional punch on an elastic-plastic slab (CHEXA,
        BSURFS/BCTSET, 2 subcases, SEQDEP=YES).

        Tests
        -----
        - read_op2 slices the NX solid stress (RealSolidStressArrayNx) by
          element id (it used to fail with AttributeError get_neid)
        - 210 CHEXA x 8 corner nodes in both subcases; punch-top grids
          moved by the SPCD (uz = -0.04, then ux = 0.2) to 1e-6
        """
        log = get_logger(level=LOG_LEVEL)
        op2_filename = MODEL_PATH / 'nx' / 'contact_sol401' / 'punch_contact_sol401.op2'
        model = read_op2(op2_filename, debug=None, log=log, mode='nx')
        stress = model.op2_results.stress.chexa_stress
        assert sorted(stress) == [1, 2], list(stress)
        for subcase in (1, 2):
            res = stress[subcase]
            assert res.data.shape[1] == 210 * 8, res.data.shape
            sliced = res.slice_by_element_id(np.array([1, 2, 1001]))
            assert sliced.nelements == 3, sliced.nelements
            assert sliced.data.shape[1] == 3 * 8, sliced.data.shape
        disp = model.displacements[2]
        inid = np.searchsorted(disp.node_gridtype[:, 0], 1033)  # a punch-top grid
        assert np.allclose(disp.data[-1, inid, :3], [0.2, 0., -0.04], atol=1e-6), disp.data[-1, inid, :3]
        run_op2(op2_filename, make_geom=False, write_bdf=False, read_bdf=False,
                write_f06=True, write_op2=False, write_hdf5=False,
                is_nx=True, delete_f06=True, compare=False, quiet=True,
                stop_on_failure=True, build_pandas=False, log=log)


class TestMSC(Tester):
    def test_cantilever_plate_nonlinear_msc_2021(self):
        log = get_logger(level=LOG_LEVEL)
        folder = MODEL_PATH / 'bugs' / 'cantilevered_plate'
        op2_filename1 = folder / '3Delements' / 'non_linear' / 'cantilevered_plate_3d.op2'
        unused_op2, unused_is_passed = run_op2(
            op2_filename1, make_geom=True, write_bdf=False, read_bdf=None, write_f06=True,
            write_op2=False, write_hdf5=IS_TABLES, is_mag_phase=False, is_sort2=False,
            is_nx=None, delete_f06=True, build_pandas=True, subcases=None,
            exclude_results=None, short_stats=False, compare=True, debug=False, log=log,
            binary_debug=True, quiet=True, stop_on_failure=True,
            dev=False, xref_safe=False, post=None, load_as_h5=False)

    def test_msc_pcompts(self):
        """per https://github.com/SteveDoyle2/pyNastran/issues/840"""
        log = get_logger(level=LOG_LEVEL)
        op2_filename = MODEL_PATH / 'msc' / 'sol103_test_pcompg_2021.op2'
        unused_op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=False, read_bdf=None, write_f06=True,
            write_op2=True, write_hdf5=IS_TABLES, is_mag_phase=False, is_sort2=False,
            is_nx=None, delete_f06=True, build_pandas=True, subcases=None,
            exclude_results=None, short_stats=False, compare=True, debug=False, log=log,
            binary_debug=True, quiet=True, stop_on_failure=True,
            dev=False, xref_safe=False, post=None, load_as_h5=False)

    def test_msc_force_vector(self):
        log = get_logger(level=LOG_LEVEL)
        folder = MODEL_PATH / 'msc' / 'force_vector'
        op2_filename = folder / 'nas102_ws21.op2'
        bdf_filename = folder / 'nas102_ws21.dat'
        #unused_op2 = read_op2_geom(op2_filename, xref=False, log=log)

        unused_op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=False, read_bdf=None, write_f06=True,
            write_op2=True, write_hdf5=IS_TABLES, is_mag_phase=False, is_sort2=False,
            is_nx=None, delete_f06=True, build_pandas=True, subcases=None,
            exclude_results=None, short_stats=False, compare=True, debug=False, log=log,
            binary_debug=True, quiet=True, stop_on_failure=True,
            dev=False, xref_safe=False, post=None, load_as_h5=False)

    def test_msc_contact_stress(self):
        log = get_logger(level=LOG_LEVEL)
        folder = MODEL_PATH / 'msc' / 'contact'
        op2_filename = folder / 'nsc01a_n.op2'
        bdf_filename = folder / 'nsc01a_n.dat'
        #unused_op2 = read_op2_geom(op2_filename, xref=False, log=log)

        unused_op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=False, read_bdf=None, write_f06=True,
            write_op2=True, write_hdf5=IS_TABLES, is_mag_phase=False, is_sort2=False,
            is_nx=None, delete_f06=True, build_pandas=True, subcases=None,
            exclude_results=None, short_stats=False, compare=True, debug=False, log=log,
            binary_debug=True, quiet=True, stop_on_failure=True,
            dev=False, xref_safe=False, post=None, load_as_h5=False)

    def test_msc_2014(self):
        """test MSC 2014 version"""
        log = get_logger(level=LOG_LEVEL)
        op2_filename1 = MODEL_PATH / 'bugs' / 'msc_2014' / 'sdof_crod_2014.op2'
        #bdf_filename = folder / 'rms_tri_oesrmx1.bdf'
        #unused_op2 = read_op2_geom(op2_filename, xref=False, log=log)

        unused_op2, unused_is_passed = run_op2(
            op2_filename1, make_geom=True, write_bdf=False, read_bdf=None, write_f06=True,
            write_op2=True, write_hdf5=IS_TABLES, is_mag_phase=False, is_sort2=False,
            is_nx=None, delete_f06=True, build_pandas=True, subcases=None,
            exclude_results=None, short_stats=False, compare=True, debug=False, log=log,
            binary_debug=True, quiet=True, stop_on_failure=True,
            dev=False, xref_safe=False, post=None, load_as_h5=False)

    def test_msc_cfast(self):
        """test MSC 126-CFAST"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'msc' / 'test_model_cfast.bdf'
        op2_filename = MODEL_PATH / 'msc' / 'test_model_cfast.op2'
        model = read_bdf(bdf_filename, encoding='ascii', debug=False, log=log)
        bdf_filename_out = MODEL_PATH / 'msc' / 'test_model_cfast_out.bdf'
        model.write_bdf(bdf_filename_out)
        os.remove(bdf_filename_out)

        unused_op2, unused_is_passed = run_op2(
            op2_filename, make_geom=False, write_bdf=False, read_bdf=None, write_f06=False,
            write_op2=True, write_hdf5=IS_TABLES, is_mag_phase=False, is_sort2=False,
            is_nx=None, delete_f06=True, build_pandas=True, subcases=None,
            exclude_results=None, short_stats=False, compare=True, debug=False, log=log,
            binary_debug=True, quiet=True, stop_on_failure=True,
            dev=False, xref_safe=False, post=None, load_as_h5=True)

    def test_msc_dscmcol(self):
        """test MSC 126 DSCMCOL-matrix sensitivites"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'bugs' / 'msc_dscmcol' / 'goland_final_test.bdf'
        op2_filename = MODEL_PATH / 'bugs' / 'msc_dscmcol' / 'goland_final_test.op2'
        model = read_bdf(bdf_filename, encoding='ascii', debug=False, log=log)
        bdf_filename_out = MODEL_PATH / 'bugs' / 'msc_dscmcol' / 'test_goland_final_test.bdf'
        model.write_bdf(bdf_filename_out)
        os.remove(bdf_filename_out)

        unused_op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=True, read_bdf=True, write_f06=True,
            write_op2=False, write_hdf5=IS_TABLES, is_mag_phase=False, is_sort2=False,
            is_nx=None, delete_f06=True, build_pandas=True, subcases=None,
            exclude_results=None, short_stats=False, compare=True, debug=False, log=log,
            binary_debug=True, quiet=True, stop_on_failure=True,
            dev=False, xref_safe=False, post=None, load_as_h5=True)

    def test_msc_2017_failure_indices_strength_ratio(self):
        """
        checks msc/failure_indices_strength_ratio/TestStressTemp.op2, which tests
         - op2_results.strength_ratio.cquad4_composite_stress[1]
         - op2_results.failure_indices.cquad4_composite_force[1]

        """
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'msc' / 'failure_indices_strength_ratio' / 'TestStressTemp.bdf'
        op2_filename = MODEL_PATH / 'msc' / 'failure_indices_strength_ratio' / 'TestStressTemp.op2'

        unused_fem1, unused_fem2, diff_cards = self.run_bdf(
            '', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        model = read_bdf(bdf_filename, debug=False, log=log, xref=True)
        #model.safe_cross_reference()

        save_load_deck(model, run_save_load=True)

        log = get_logger(level=LOG_LEVEL)
        run_op2(op2_filename, make_geom=True, write_bdf=False, read_bdf=True,
                write_f06=True, write_op2=False, write_hdf5=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=False, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)

    def test_msc_2017_units(self):
        """
        checks msc/units_mass_spring_damper/units_mass_spring_damper.op2, which tests
         - UNITS table for MSC 2014
        """
        log = get_logger(level=LOG_LEVEL)
        #bdf_filename = MODEL_PATH / 'msc' / 'units_mass_spring_damper' / 'test_nx_corner.bdf'
        op2_filename = MODEL_PATH / 'msc' / 'units_mass_spring_damper' / 'units_mass_spring_damper.op2'

        #  can't parse replication
        # unused_fem1, unused_fem2, diff_cards = self.run_bdf(
        #     '', bdf_filename, log=log)
        # diff_cards2 = list(set(diff_cards))
        # diff_cards2.sort()
        # assert len(diff_cards2) == 0, diff_cards2
        #
        # model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        # model.safe_cross_reference()
        # save_load_deck(model, run_save_load=False)

        log = get_logger(level=LOG_LEVEL)
        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=False, read_bdf=True,
            write_f06=True, write_op2=False,
            is_mag_phase=False,
            is_sort2=False, is_nx=None, delete_f06=True,
            subcases=None, exclude_results=None, short_stats=False,
            compare=False, debug=False, binary_debug=True,
            quiet=True,
            stop_on_failure=True, dev=False,
            build_pandas=True, log=log)

        # CPHSF: 1x2 complex double (tout=4) matrix
        cphsf = op2.matrices['CPHSF'].data.toarray()
        assert cphsf.shape == (1, 2), cphsf.shape
        assert cphsf.dtype == np.complex128, cphsf.dtype
        expected = np.array([[0.034635167996216576-0.03878865282190708j,
                              0.004334146986123152-0.0046695190746185505j]])
        assert np.array_equal(cphsf, expected), cphsf

    def test_msc_2021_cbush_rbe3(self):
        """
        checks msc/cbush_2021/cbush_test.op2, which tests
         - UNITS table for MSC 2021
        """
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'msc' / 'cbush_2021' / 'cbush_test.bdf'
        op2_filename = MODEL_PATH / 'msc' / 'cbush_2021' / 'cbush_test.op2'

        unused_fem1, unused_fem2, diff_cards = self.run_bdf(
            '', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        model = read_bdf(bdf_filename, debug=False, log=log, xref=True)
        #model.safe_cross_reference()

        save_load_deck(model, run_save_load=True)

        log = get_logger(level=LOG_LEVEL)
        run_op2(op2_filename, make_geom=True, write_bdf=False, read_bdf=True,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=False, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)

    def test_msc_2020_rbe2(self):
        """
        checks bugs/msc_RBE_tests/rigid_rbe2--v2020.op2, which tests
         - RBE2 alpha for MSC 2020
        """
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'bugs' / 'msc_RBE_tests' / 'rigid_rbe2.bdf'
        op2_filename = MODEL_PATH / 'bugs' / 'msc_RBE_tests' / 'rigid_rbe2--v2020.op2'

        run_op2(op2_filename, make_geom=True, write_bdf=False, read_bdf=True,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=False, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)

        unused_fem1, unused_fem2, diff_cards = self.run_bdf(
            '', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        model = read_bdf(bdf_filename, debug=False, log=log, xref=True)
        #model.safe_cross_reference()

        save_load_deck(model, run_save_load=True)

    def test_msc_2021_rbe2(self):
        """
        checks bugs/msc_RBE_tests/rigid_rbe2--v2021.1.op2, which tests
         - RBE2 tref for MSC 2021
        """
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'bugs' / 'msc_RBE_tests' / 'rigid_rbe2.bdf'
        op2_filename = MODEL_PATH / 'bugs' / 'msc_RBE_tests' / 'rigid_rbe2--v2021.1.op2'

        unused_fem1, unused_fem2, diff_cards = self.run_bdf(
            '', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        model = read_bdf(bdf_filename, debug=False, log=log, xref=True)
        #model.safe_cross_reference()

        save_load_deck(model, run_save_load=True)

        log = get_logger(level=LOG_LEVEL)
        run_op2(op2_filename, make_geom=True, write_bdf=False, read_bdf=True,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=False, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)

    def test_op2_nastran_2005r3b(self):
        """Nastran 2005r3 bug"""
        log = get_logger(level=LOG_LEVEL)
        folder = MODEL_PATH / 'modele_petite_zone'
        op2_filename = folder / 'modele_petite_zone.op2'
        f06_filename = folder / 'modele_petite_zone.test_op2.f06'
        op2 = read_op2_geom(op2_filename, debug=False, log=log)
        op2.write_f06(f06_filename)
        os.remove(f06_filename)


class TestOP2Random(Tester):

    def test_nx_cbush_psd(self):
        log = get_logger(level=LOG_LEVEL)
        folder = MODEL_PATH / 'bugs' / 'random_cbush_example'
        op2_filename = folder / 'cbush_example.op2'
        bdf_filename = folder / 'cbush_example.bdf'
        op2_model, unused_is_passed = run_op2(
            op2_filename, make_geom=False, write_bdf=False, read_bdf=None, write_f06=True,
            write_op2=False, write_hdf5=IS_TABLES, is_mag_phase=False, is_sort2=False,
            is_nx=True, delete_f06=True, build_pandas=True, subcases=None,
            exclude_results=None, short_stats=False, compare=True, debug=False, log=log,
            binary_debug=True, quiet=True, stop_on_failure=True,
            dev=False, xref_safe=False, post=None, load_as_h5=False)

    def test_nx_cbeam_psd(self):
        log = get_logger(level=LOG_LEVEL)
        folder = MODEL_PATH / 'bugs' / 'random_cbeam_example'
        op2_filename = folder / 'cbeam_example.op2'
        bdf_filename = folder / 'cbeam_example.bdf'
        op2_model, unused_is_passed = run_op2(
            op2_filename, make_geom=False, write_bdf=False, read_bdf=None, write_f06=True,
            write_op2=False, write_hdf5=IS_TABLES, is_mag_phase=False, is_sort2=False,
            is_nx=True, delete_f06=True, build_pandas=True, subcases=None,
            exclude_results=None, short_stats=False, compare=True, debug=False, log=log,
            binary_debug=True, quiet=True, stop_on_failure=True,
            dev=False, xref_safe=False, post=None, load_as_h5=False)

    def test_nx_random_cquad8_ctria6_corners(self):
        """
        NX 2412 SOL 111 RMS stress/strain of shells with corner output (BILIN).

        Model: models/elements/modal_random_elements_nx.bdf (modes_elements.bdf with
        geom.inc flattened and CQUAD8 60 / CTRIA6 61 given every midside grid, which NX
        requires); two uncorrelated force PSDs. The CQUAD8/CTRIA6 von Mises tables (OES random,
        num_wide 57: center + corners, 2 fibers each) once stored fiber 2's
        oxx/oyy/txy in the fiber 1 row.

        Tested:
        - run_op2 round trip (read, F06 write, compare)
        - RMS CQUAD8 60 / CTRIA6 61 stress (oxx, oyy, txy, ovm) and strain
          (exx, eyy, exy), center + first corner, both fibers, vs the values NX
          prints in modal_random_elements_nx.f06: rtol 1e-3 (the F06 prints 4
          significant digits for stresses, 7 for strains)
        - fiber 1 != fiber 2 in every CQUAD8/CTRIA6 RMS stress row (the old bug)
        """
        log = get_logger(level=LOG_LEVEL)
        folder = MODEL_PATH / 'elements'
        bdf_filename = folder / 'modal_random_elements_nx.bdf'
        op2_filename = folder / 'modal_random_elements_nx.op2'
        model = read_bdf(bdf_filename, log=log)
        assert model.elements[60].type == 'CQUAD8', model.elements[60]
        assert model.elements[61].type == 'CTRIA6', model.elements[61]
        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=False, write_bdf=False, read_bdf=None, write_f06=True,
            write_op2=False, write_hdf5=IS_TABLES, is_mag_phase=False, is_sort2=False,
            is_nx=True, delete_f06=True, build_pandas=True, subcases=None,
            exclude_results=None, short_stats=False, compare=True, debug=False, log=log,
            binary_debug=False, quiet=True, stop_on_failure=True,
            dev=False, xref_safe=False, post=None, load_as_h5=False)

        # rows [eid, nid]: center (0) fibers 1, 2, then the first corner fibers 1, 2
        f06_rms = {
            'cquad8_stress': ([[60, 0], [60, 0], [60, 4], [60, 4]], [
                [47620., 40260., 33670., 73300.],
                [47820., 40900., 32740., 72250.],
                [84180., 45920., 23850., 83880.],
                [83250., 52550., 21760., 82080.]]),
            'ctria6_stress': ([[61, 0], [61, 0], [61, 6], [61, 6]], [
                [8284., 30530., 14140., 36710.],
                [9032., 31490., 15170., 38460.],
                [5770., 17950., 22760., 44870.],
                [8194., 15910., 17820., 37460.]]),
            'cquad8_strain': ([[60, 0], [60, 0], [60, 4], [60, 4]], [
                [1.197824e-03, 8.628375e-04, 3.065444e-03],
                [1.197495e-03, 8.827583e-04, 2.980877e-03],
                [2.395900e-03, 6.547618e-04, 2.171273e-03],
                [2.290688e-03, 8.934772e-04, 1.980913e-03]]),
            'ctria6_strain': ([[61, 0], [61, 0], [61, 6], [61, 6]], [
                [5.117381e-05, 9.611786e-04, 1.287682e-03],
                [3.597643e-05, 9.860527e-04, 1.381369e-03],
                [3.970708e-04, 6.827562e-04, 2.072011e-03],
                [4.581300e-04, 6.390641e-04, 1.622112e-03]]),
        }
        rms = op2.op2_results.rms
        for name, (element_node, expected) in f06_rms.items():
            result = next(iter(getattr(rms, name).values()))   # key: (1, 5, 1, 0, 0, '', '')
            assert np.array_equal(result.element_node[:4], element_node), result.element_node[:4]
            np.testing.assert_allclose(result.data[0, :4, :], expected, rtol=1e-3, err_msg=name)

        for name in ('cquad8_stress', 'ctria6_stress'):
            data = next(iter(getattr(rms, name).values())).data[0]
            fiber1, fiber2 = data[0::2, :3], data[1::2, :3]
            assert np.all(np.abs(fiber1 - fiber2).max(axis=1) > 0.), name

    def test_bdf_op2_other_01(self):
        """checks ofprand1.bdf which tests nonlinear elements"""
        log = get_logger(level=LOG_LEVEL)
        #bdf_filename = MODEL_PATH / 'elements' / 'time_thermal_elements.bdf'
        #f06_filename = MODEL_PATH / 'elements' / 'modes_complex_elements.test_op2.f06'
        #op2_filename = MODEL_PATH / 'elements' / 'time_thermal_elements.op2'

        #bdf_filename = MODEL_PATH / 'other' / 'ofprand1.bdf'
        op2_filename = MODEL_PATH / 'other' / 'ofprand1.op2'
        #fem1, fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        #diff_cards2 = list(set(diff_cards))
        #diff_cards2.sort()
        #assert len(diff_cards2) == 0, diff_cards2

        include_results = None
        #include_results = 'ato.displacements'
        #include_results = 'psd.cquad8_force'
        #include_results = 'ato.cbend_force'
        op2, is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=True, read_bdf=False, xref_safe=True,
            write_f06=True, write_op2=False,
            is_mag_phase=False,
            is_sort2=False, is_nx=None, delete_f06=True,
            subcases=None,
            exclude_results=None,
            include_results=include_results,
            short_stats=False,
            compare=True, debug=False, binary_debug=True,
            quiet=True, stop_on_skip=True,
            stop_on_failure=True, dev=False,
            build_pandas=False, log=log)  # TODO: enable pandas...
        if IS_PANDAS:
            op2.op2_results.stress.cbush_stress[1].build_dataframe()
        #op2 = read_op2_geom(op2_filename, debug=False)
        #op2.write_f06(f06_filename)
        #os.remove(f06_filename)

    def test_random_ctria3(self):
        """runs a random test"""
        log = get_logger(level=LOG_LEVEL)
        folder = MODEL_PATH / 'random'
        op2_filename = folder / 'random_test_bar_plus_tri.op2'
        f06_filename = folder / 'random_test_bar_plus_tri.test_op2.f06'
        op2 = read_op2_geom(op2_filename, debug=False, log=log)

        op2res = op2.op2_results
        assert len(op2res.psd.displacements) == 1
        assert len(op2res.rms.displacements) == 1
        assert len(op2res.crm.displacements) == 1
        assert len(op2res.no.displacements) == 1
        assert len(op2res.psd.accelerations) == 1
        assert len(op2res.rms.accelerations) == 1
        assert len(op2res.crm.accelerations) == 1
        assert len(op2res.no.accelerations) == 1
        assert len(op2res.crm.cbar_force) == 1, len(op2res.crm.cbar_force)
        assert len(op2res.psd.cbar_force) == 1
        assert len(op2res.rms.cbar_force) == 1
        assert len(op2res.no.cbar_force) == 1
        assert len(op2res.crm.cquad4_force) == 1
        assert len(op2res.psd.cquad4_force) == 1
        assert len(op2res.rms.cquad4_force) == 1
        assert len(op2res.no.cquad4_force) == 1
        assert len(op2res.crm.ctria3_force) == 1
        assert len(op2res.psd.ctria3_force) == 1
        assert len(op2res.rms.ctria3_force) == 1
        assert len(op2res.no.ctria3_force) == 1
        assert len(op2res.no.cbar_force) == 1
        assert len(op2res.no.cbar_force) == 1
        assert len(op2res.no.cbar_force) == 1
        assert len(op2.eigenvalues) == 1
        assert 'BHH' in op2.matrices
        assert 'KHH' in op2.matrices

        #psd.displacements_psd[1]
        #rms.displacements[1]
        #crm.displacements[1]
        #no.displacements[1]
        #psd.accelerations[1]
        #rms.accelerations[1]
        #crm.accelerations[1]
        #no.accelerations[1]
        #crm.cbar_force[1]
        #psd.cbar_force[1]
        #rms.cbar_force[1]
        #no.cbar_force[1]
        #eigenvalues[u'RANDOM TEST']
        #crm.cquad4_force[1]
        #psd.cquad4_force[1]
        #rms.cquad4_force[1]
        #no.cquad4_force[1]
        #crm.ctria3_force[1]
        #psd.ctria3_force[1]
        #rms.ctria3_force[1]
        #no.ctria3_force[1]
        #Matrix['BHH'];   shape=(20, 20);
        # type=numpy.matrixlib.defmatrix.matrix; dtype=float64; desc=symmetric
        #Matrix['KHH'];   shape=(20, 20);
        # type=numpy.matrixlib.defmatrix.matrix; dtype=float64; desc=symmetric

        op2.write_f06(f06_filename)
        os.remove(f06_filename)

    def test_random_ctria3_oesrmx1(self):
        """runs a random test"""
        log = get_logger(level=LOG_LEVEL)
        folder = MODEL_PATH / 'random'
        op2_filename = folder / 'rms_tri_oesrmx1.op2'
        #bdf_filename = folder / 'rms_tri_oesrmx1.bdf'
        #unused_op2 = read_op2_geom(op2_filename, debug=False, log=log)
        unused_op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=True, read_bdf=None, write_f06=True,
            write_op2=False, write_hdf5=False, is_mag_phase=False, is_sort2=False,
            is_nx=None, delete_f06=False, build_pandas=False, subcases=None,
            exclude_results=None, short_stats=False, compare=True, debug=False, log=log,
            binary_debug=True, quiet=True, stop_on_failure=True,
            dev=False, xref_safe=False, post=None, load_as_h5=False)


class TestOP2Main(Tester):
    """various OP2 tests"""
    # def _spike(self):
    #     op2 = OP2()
    #     op2.set_results('solidStress.oxx')
    #     op2.read_op2(op2_filename, vectorized=False)

    def test_generalized_tables(self):
        """tests that set_additional_generalized_tables_to_read overwrites the GEOM1S class"""
        log = get_logger(level=LOG_LEVEL)
        op2_filename = MODEL_PATH / 'elements' / 'static_elements.op2'
        model = OP2Geom(log=log)
        model.read_op2(op2_filename=op2_filename, combine=True, build_dataframe=False,
                       skip_undefined_matrices=False,
                       encoding=None)

        def read_some_table(self):
            """crashes"""
            raise NotImplementedError('read_some_table')

        model2 = OP2Geom(log=log)
        tables = {
            b'GEOM1S': read_some_table,
        }
        model2.set_additional_generalized_tables_to_read(tables)
        with self.assertRaises(NotImplementedError):
            model2.read_op2(op2_filename=op2_filename, combine=True, build_dataframe=False,
                            skip_undefined_matrices=False,
                            encoding=None)

    def test_ibulk(self):
        """this test will fail if IBULK talble doesn't work"""
        log = get_logger(level=LOG_LEVEL)
        unused_bdf_filename = os.path.abspath(
            PKG_PATH / 'op2' / 'test' / 'examples' / 'ibulk' / 'model1_sim1-solution_1.op2')
        f06_filename = os.path.abspath(
            PKG_PATH / 'op2' / 'test' / 'examples' / 'ibulk' /
            'model1_sim1-solution_1.test_op2.f06')
        op2_filename = os.path.abspath(
            PKG_PATH / 'op2' / 'test' / 'examples' / 'ibulk' /
            'model1_sim1-solution_1.op2')
        op2 = OP2Geom(log=log, debug=False, debug_file='temp.debug')
        op2.read_op2(op2_filename)
        op2.write_f06(f06_filename)
        os.remove(f06_filename)
        os.remove('temp.debug')

    def test_beam_modes(self):
        """tests the eigenvalue table reading
        nfreq = 10
        CBAR; n=9
        CBEAM; n=1
        """
        log = get_logger(level=LOG_LEVEL)
        dirname = MODEL_PATH / 'beam_modes'
        f06_filename = dirname / 'model1_sim1-solution_1.test_op2.f06'
        op2_filename_m1 = dirname / 'beam_modes_m1.op2'
        op2_filename_m2 = dirname / 'beam_modes_m2.op2'

        op2_filename_m1_out = dirname / 'beam_modes_m1_out.op2'
        op2_filename_m2_out = dirname / 'beam_modes_m2_out.op2'
        op2_1 = read_op2(op2_filename_m1, debug=False, log=log)

        eig = op2_1.eigenvectors[1]
        eig2 = copy.deepcopy(eig)
        nmodes, nnodes, six = eig.data.shape
        #nmodes = len(eig2.modes)
        factors = np.random.rand(nmodes, 1) + 1j * np.random.rand(nmodes, 1)
        eig2.scale(factors)
        #print(eig2)

        op2_2 = OP2Geom(log=log, debug=False, debug_file='temp.debug')
        op2_2.read_op2(op2_filename_m2)
        op2_1.write_f06(f06_filename)

        op2_1.write_op2(op2_filename_m1_out, skips=['grid_point_weight'])  # is_mag_phase=False)
        op2_2.write_op2(op2_filename_m2_out, skips=['grid_point_weight'])  # is_mag_phase=False)
        os.remove(f06_filename)
        os.remove('temp.debug')
        os.remove(op2_filename_m1_out)
        os.remove(op2_filename_m2_out)

    @unittest.skipIf(not (MODEL_PATH / 'beam_modes' / 'beam_modes_rscon.op2').exists(),
                     'beam_modes_rscon.op2 not found')
    def test_beam_modes_rscon(self):
        """tests the constraint/attachment mode tables (RA*CONS, RA*EATC)

        NX 2412 SOL 103 of beam_modes with USET,U2 (3 constraint modes),
        PARAM,RSCON,YES, PARAM,RSATT,YES, PARAM,RSOPT,1 and MEFFMASS.
        CBEAM stress/force in RASCONS/RASEATC/RAFCONS/RAFEATC used to fail
        (RASCONS was not a known OES table; no cbeam slots).
        """
        log = get_logger(level=LOG_LEVEL)
        op2_filename = MODEL_PATH / 'beam_modes' / 'beam_modes_rscon.op2'
        op2 = read_op2(op2_filename, debug=False, log=log)
        results = op2.op2_results
        assert op2.eigenvectors[1].data.shape == (10, 12, 6)
        for res in (results.RASCONS.cbeam_stress, results.RASEATC.cbeam_stress,
                    results.RAFCONS.cbeam_force, results.RAFEATC.cbeam_force):
            obj = res[1]
            assert obj.data.shape == (3, 2, 8), obj.data.shape  # 3 modes, 1 CBEAM (2 stations)
            assert obj.nelements == 1, obj.nelements
            assert np.isfinite(obj.data).all()
        assert results.RASCONS.cbar_stress[1].data.shape[:2] == (3, 9)
        # a unit constraint-mode translation of the clamp is rigid motion: no stress
        assert np.abs(results.RASCONS.cbeam_stress[1].data).max() < 1e-6
        assert 'MEFMASS' in op2.matrices

        run_op2(op2_filename, make_geom=False, write_bdf=False,
                write_f06=True, write_op2=True, write_hdf5=True,
                delete_f06=True, delete_op2=True, delete_hdf5=True,
                compare=True, debug=False, quiet=True,
                stop_on_failure=True, dev=False, log=log)
        # write_f06 also writes the matrices (MEFMASS, ...) to <f06 base>.mat;
        # delete_f06 only removes the .f06
        mat_filename = MODEL_PATH / 'beam_modes' / 'beam_modes_rscon.test_op2.mat'
        if mat_filename.exists():
            os.remove(mat_filename)

    def test_bdf_op2_elements_01(self):
        """tests a large number of elements and results in SOL 101"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'elements' / 'static_elements.bdf'
        #f06_filename = MODEL_PATH / 'elements' / 'static_elements.test_op2.f06'
        op2_filename = MODEL_PATH / 'elements' / 'static_elements.op2'
        csv_filename = MODEL_PATH / 'elements' / 'static_elements.csv'
        unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        #op2 = read_op2_geom(op2_filename, debug=False)
        #op2.write_f06(f06_filename)
        #os.remove(f06_filename)

        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=True,
            write_f06=True, write_op2=False,
            is_mag_phase=False,
            is_sort2=False, is_nx=None, delete_f06=True,
            subcases=None, exclude_results=None, short_stats=False,
            compare=True, debug=False, binary_debug=True,
            quiet=True,
            stop_on_failure=True, dev=False, log=log)
        with self.assertRaises(NotImplementedError):
            op2.save()
        write_csv(op2, csv_filename)

        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=False, write_bdf=False,
            write_f06=True, write_op2=False,
            is_mag_phase=False,
            is_sort2=False, is_nx=None, delete_f06=True,
            subcases=None, exclude_results=None, short_stats=False,
            compare=True, debug=False, binary_debug=True,
            quiet=True,
            stop_on_failure=True, dev=False, log=log)
        write_csv(op2, csv_filename)

    def test_bdf_op2_elements_02(self):
        """tests a large number of elements and results in SOL 103-modes"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'elements' / 'modes_elements.bdf'
        #f06_filename = MODEL_PATH / 'elements' / 'modes_elements.test_op2.f06'
        csv_filename = MODEL_PATH / 'elements' / 'modes_elements.csv'
        op2_filename = MODEL_PATH / 'elements' / 'modes_elements.op2'
        unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        #op2 = read_op2_geom(op2_filename, debug=False)
        #op2.write_f06(f06_filename)
        #os.remove(f06_filename)
        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=True,
            write_f06=True, write_op2=False,
            is_mag_phase=False,
            is_sort2=False, is_nx=None, delete_f06=True,
            subcases=None, exclude_results=None, short_stats=False,
            compare=True, debug=False, binary_debug=True,
            quiet=True,
            stop_on_failure=True, dev=False, log=log)
        write_csv(op2, csv_filename)

    def test_bdf_op2_elements_03(self):
        """tests a large number of elements and results in SOL 108-freq"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'elements' / 'freq_elements.bdf'
        #f06_filename = MODEL_PATH / 'elements' / 'freq_elements.test_op2.f06'
        csv_filename = MODEL_PATH / 'elements' / 'freq_elements.csv'
        op2_filename = MODEL_PATH / 'elements' / 'freq_elements.op2'
        unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=False, read_bdf=False,
            write_f06=True, write_op2=False,
            is_mag_phase=False,
            is_sort2=False, is_nx=None, delete_f06=True,
            subcases=None, exclude_results=None, short_stats=False,
            compare=True, debug=False, binary_debug=True,
            quiet=True,
            stop_on_failure=True, dev=False, log=log)
        write_csv(op2, csv_filename)
        #op2 = read_op2_geom(op2_filename, debug=False)
        #op2.write_f06(f06_filename)
        #os.remove(f06_filename)

    # def test_bdf_op2_elements_04_check(self):
    #     """tests a large number of elements and results in SOL 108-freq"""
    #     log = get_logger(level='warning')
    #     op2_filename = MODEL_PATH / 'elements' / 'freq_elements2.op2'
    #     f06_filename = MODEL_PATH / 'elements' / 'freq_elements2.f06'
    #     oxx = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
    #            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.00028597269556485116, 0.0008526198798790574,
    #            0.00022563249513041228, 0.00011948411702178419, 0.0005898380768485367, 0.0001722846063785255,
    #            0.0005567384650930762, 0.0003608390688896179]
    #     oyy = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
    #            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 61.9969596862793, 61.99601745605469,
    #            241.997314453125, 241.99749755859375, 61.996864318847656, 241.99627685546875, 241.9971160888672,
    #            61.99555206298828]
    #     txy = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
    #            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0024106258060783148, 0.0009041285957209766,
    #            0.0014169737696647644, 0.0021557456348091364, 0.0020250240340828896, 0.0007317662239074707,
    #            0.002361657563596964, 0.002099712146446109]
    #     max_strain = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
    #                   0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0009239906794391572,
    #                   0.0006073954864405096, 0.004239984788000584, 0.0008869086159393191, 0.0009326035506092012,
    #                   0.003618926275521517, 0.004172708373516798, 0.0017178569687530398]
    #     min_strain = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
    #                   0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 241.9969482421875,
    #                   241.9969482421875, 241.9969482421875, 241.99635314941406, 241.99668884277344, 61.996761322021484,
    #                   241.99676513671875, 61.99653625488281]
    #     von_mises_strain = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
    #                         0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0030238297767937183,
    #                         0.0013712472282350063, 0.0075040552765131, 0.002697946270927787, 0.0028726845048367977,
    #                         0.006323062814772129, 0.007709519937634468, 0.0035544950515031815]
    #     model = read_op2(op2_filename, log=log)
    #     model.write_f06(f06_filename)

    def test_bdf_op2_elements_04(self):
        """tests a large number of elements and results in SOL 108-freq"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'elements' / 'freq_elements2.bdf'
        csv_filename = MODEL_PATH / 'elements' / 'freq_elements2.csv'
        #f06_filename = MODEL_PATH / 'elements' / 'freq_elements2.test_op2.f06'
        op2_filename = MODEL_PATH / 'elements' / 'freq_elements2.op2'
        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=False, write_bdf=False, read_bdf=False,
            write_f06=True, write_op2=False,
            is_mag_phase=False,
            is_sort2=False, is_nx=None, delete_f06=True,
            subcases=None, exclude_results=None, short_stats=False,
            compare=False, debug=False, binary_debug=False,
            quiet=True,
            stop_on_failure=True, dev=False, build_pandas=True, log=log)
        return
        unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=False, read_bdf=False,
            write_f06=True, write_op2=False,
            is_mag_phase=False,
            is_sort2=False, is_nx=None, delete_f06=True,
            subcases=None, exclude_results=None, short_stats=False,
            compare=True, debug=False, binary_debug=True,
            quiet=True,
            stop_on_failure=True, dev=False, build_pandas=True, log=log)

        #print(op2.get_op2_stats())
        write_csv(op2, csv_filename)

        exclude_results = ['modal_contribution.cquadr_composite_strain', #'grid_point_forces',
                           'force*', 'load_vectors']
        op2b, unused_is_passed = run_op2(
            op2_filename, make_geom=False, write_bdf=False, read_bdf=False,
            write_f06=False, write_op2=False,
            is_mag_phase=False,
            is_sort2=False, is_nx=None, delete_f06=True,
            subcases=None, exclude_results=exclude_results, short_stats=False,
            compare=True, debug=False, binary_debug=True,
            quiet=True,
            stop_on_failure=True, dev=False, build_pandas=True, log=log)
        #op2 = read_op2_geom(op2_filename, debug=False)
        #op2.write_f06(f06_filename)
        #os.remove(f06_filename)

    def test_bdf_op2_elements_05(self):
        """tests a large number of elements and results in SOL 106-loadstep"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'elements' / 'loadstep_elements.bdf'
        #f06_filename = MODEL_PATH / 'elements' / 'loadstep_elements.test_op2.f06'
        csv_filename = MODEL_PATH / 'elements' / 'loadstep_elements.csv'
        op2_filename = MODEL_PATH / 'elements' / 'loadstep_elements.op2'
        unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=False, read_bdf=False,
            write_f06=True, write_op2=False,
            is_mag_phase=False,
            is_sort2=False, is_nx=None, delete_f06=True,
            subcases=None, exclude_results=None, short_stats=False,
            compare=True, debug=False, binary_debug=True,
            quiet=True,
            stop_on_failure=True, dev=False, build_pandas=True, log=log)
        write_csv(op2, csv_filename)
        #op2 = read_op2_geom(op2_filename, debug=False)
        #op2.write_f06(f06_filename)
        #os.remove(f06_filename)

    def test_bdf_op2_elements_06(self):
        """tests a large number of elements and results in SOL 107-complex modes"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'elements' / 'modes_complex_elements.bdf'
        #f06_filename = MODEL_PATH / 'elements' / 'modes_complex_elements.test_op2.f06'
        #csv_filename = MODEL_PATH / 'elements' / 'modes_complex_elements.csv'
        op2_filename = MODEL_PATH / 'elements' / 'modes_complex_elements.op2'
        unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=False, read_bdf=False,
            write_f06=True, write_op2=False,
            is_mag_phase=False,
            is_sort2=False, is_nx=None, delete_f06=True,
            subcases=None, exclude_results=None, short_stats=False,
            compare=True, debug=False, binary_debug=True,
            quiet=True,
            stop_on_failure=True, dev=False, log=log)
        #write_csv(op2, csv_filename)
        #op2 = read_op2_geom(op2_filename, debug=False)
        #op2.write_f06(f06_filename)
        #os.remove(f06_filename)

    def _test_op2_shock_01(self):  # pragma: no cover
        """tests a large number of elements and results in SOL 103-shock analysis"""
        log = get_logger(level=LOG_LEVEL)
        #bdf_filename = MODEL_PATH / 'shock' / 'shock_analysis.bdf'
        #f06_filename = MODEL_PATH / 'shock' / 'shock_analysis.test_op2.f06'
        csv_filename = MODEL_PATH / 'shock' / 'shock_analysis.csv'
        op2_filename = MODEL_PATH / 'shock' / 'shock_analysis.op2'
        #unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        #diff_cards2 = list(set(diff_cards))
        #diff_cards2.sort()
        #assert len(diff_cards2) == 0, diff_cards2

        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=False, read_bdf=False,
            write_f06=True, write_op2=True,
            is_mag_phase=False,
            is_sort2=False, is_nx=None, delete_f06=True,
            subcases=None, exclude_results=None, short_stats=False,
            compare=True, debug=False, binary_debug=True,
            quiet=True,
            stop_on_failure=True, dev=False, log=log)
        write_csv(op2, csv_filename)
        #op2 = read_op2_geom(op2_filename, debug=False)
        #op2.write_f06(f06_filename)
        #os.remove(f06_filename)

    def test_bdf_op2_post_minus4(self):
        """tests a large number of elements and results in SOL 107-complex modes"""
        log = get_logger(level=LOG_LEVEL)
        unused_bdf_filename = MODEL_PATH / 'elements' / 'modes_elements_post4.op2'
        # f06_filename = MODEL_PATH / 'elements' / 'modes_complex_elements.test_op2.f06'
        csv_filename = MODEL_PATH / 'elements' / 'modes_elements_post4.csv'
        op2_filename = MODEL_PATH / 'elements' / 'modes_elements_post4.op2'
        # fem1, fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        # diff_cards2 = list(set(diff_cards))
        # diff_cards2.sort()
        # assert len(diff_cards2) == 0, diff_cards2

        # read_op2(op2_filename=op2_filename, combine=True, subcases=None,
        #          exclude_results=None, include_results=None,
        #          log=None, debug=True, debug_file=None,
        #          build_dataframe=False,
        #          skip_undefined_matrices=True, mode='msc',
        #          encoding=None)
        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=False, read_bdf=False,
            write_f06=True, write_op2=False,
            is_mag_phase=False,
            is_sort2=False, is_nx=None, delete_f06=True,
            subcases=None, exclude_results=None, short_stats=False,
            compare=True, debug=False, binary_debug=True,
            quiet=True,
            stop_on_failure=True, dev=False, post=-4, log=log)
        write_csv(op2, csv_filename)
        #op2 = read_op2_geom(op2_filename, debug=False)
        #op2.write_f06(f06_filename)
        #os.remove(f06_filename)

    def test_bdf_op2_thermal_01(self):
        """checks time_thermal_elements.bdf"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'elements' / 'time_thermal_elements.bdf'
        #f06_filename = MODEL_PATH, 'elements' / 'modes_complex_elements.test_op2.f06'
        csv_filename = MODEL_PATH / 'elements' / 'time_thermal_elements.csv'
        op2_filename = MODEL_PATH / 'elements' / 'time_thermal_elements.op2'
        unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=True, read_bdf=True,
            write_f06=True, write_op2=False,
            is_mag_phase=False,
            is_sort2=False, is_nx=None, delete_f06=True,
            subcases=None, exclude_results=None, short_stats=False,
            compare=True, debug=False, binary_debug=True,
            quiet=True,
            stop_on_failure=True, dev=False, log=log)
        write_csv(op2, csv_filename)
        #op2 = read_op2_geom(op2_filename, debug=False)
        #op2.write_f06(f06_filename)
        #os.remove(f06_filename)

    def test_bdf_op2_thermal_02(self):
        """checks hd15306.bdf"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'other' / 'hd15306.bdf'
        csv_filename = MODEL_PATH / 'other' / 'hd15306.csv'
        op2_filename = MODEL_PATH / 'other' / 'hd15306.op2'
        unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=True, read_bdf=True,
            write_f06=True, write_op2=False,
            is_mag_phase=False,
            is_sort2=False, is_nx=None, delete_f06=True,
            subcases=None, exclude_results=None, short_stats=False,
            compare=True, debug=False, binary_debug=True,
            quiet=True,
            stop_on_failure=True, dev=False,
            build_pandas=True, log=log)
        write_csv(op2, csv_filename)
        #op2 = read_op2_geom(op2_filename, debug=False)
        #op2.write_f06(f06_filename)
        #os.remove(f06_filename)

    def test_bdf_op2_thermal_03(self):
        """checks time_thermal_elements.bdf"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'elements' / 'time_thermal_elements.bdf'
        csv_filename = MODEL_PATH / 'elements' / 'time_thermal_elements.csv'
        op2_filename = MODEL_PATH / 'elements' / 'time_thermal_elements.op2'
        unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=True, read_bdf=True,
            write_f06=True, write_op2=False,
            is_mag_phase=False,
            is_sort2=False, is_nx=None, delete_f06=True,
            subcases=None, exclude_results=None, short_stats=False,
            compare=True, debug=False, binary_debug=True,
            quiet=True,
            stop_on_failure=True, dev=False,
            build_pandas=True, log=log)
        write_csv(op2, csv_filename)

    def test_bdf_op2_thermal_04(self):
        """checks time_thermal_elements.bdf"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'thermal' / 'thermal_elements2.bdf'
        csv_filename = MODEL_PATH / 'thermal' / 'thermal_elements2.csv'
        op2_filename = MODEL_PATH / 'thermal' / 'thermal_elements2.op2'
        unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        model = read_bdf(bdf_filename, debug=False, log=log)
        save_load_deck(model)

        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=True, read_bdf=True,
            write_f06=True, write_op2=False,
            is_mag_phase=False,
            is_sort2=False, is_nx=None, delete_f06=True,
            subcases=None, exclude_results=None, short_stats=False,
            compare=True, debug=False, binary_debug=True,
            quiet=True,
            stop_on_failure=True, dev=False,
            build_pandas=True, log=log)
        write_csv(op2, csv_filename)

    def test_bdf_op2_thermal_05(self):
        """checks htflw47.bdf"""
        log = get_logger(level=LOG_LEVEL)
        #bdf_filename = MODEL_PATH / 'thermal' / 'htflw47.bdf'
        csv_filename = MODEL_PATH / 'thermal' / 'htflw47.csv'
        op2_filename = MODEL_PATH / 'thermal' / 'htflw47.op2'
        #unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        #diff_cards2 = list(set(diff_cards))
        #diff_cards2.sort()
        #assert len(diff_cards2) == 0, diff_cards2

        #model = read_bdf(bdf_filename, debug=False, log=log)
        #save_load_deck(model)

        # make_geom=False: duplicate ids
        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=False, write_bdf=False, read_bdf=False,
            write_f06=True, write_op2=False,
            is_mag_phase=False,
            is_sort2=False, is_nx=None, delete_f06=True,
            subcases=None, exclude_results=None, short_stats=False,
            compare=True, debug=False, binary_debug=True,
            quiet=True,
            stop_on_failure=True, dev=False,
            build_pandas=True, log=log)
        write_csv(op2, csv_filename)

    def test_cbar100(self):
        """tests a CBAR-100 model"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'unit' / 'bars' / 'pbarl_bar_100.bdf'
        op2_filename = MODEL_PATH / 'unit' / 'bars' / 'pbarl_bar_100.op2'
        unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        model = read_bdf(bdf_filename, debug=False, log=log)
        save_load_deck(model)

        run_op2(op2_filename, make_geom=True, write_bdf=True, read_bdf=True,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=True, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)

    def test_bdf_op2_other_02(self):
        """
        checks ac10707a.bdf, which is an acoustic problem
         - ComplexSolidPressureForceArray
         - ComplexSpringForceArray
         - ComplexDamperForceArray
        """
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'other' / 'ac10707a.bdf'
        op2_filename = MODEL_PATH / 'other' / 'ac10707a.op2'
        unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        model = read_bdf(bdf_filename, debug=False, xref=False, log=log)
        model.safe_cross_reference()
        save_load_deck(model)

        run_op2(op2_filename, make_geom=True, write_bdf=True, read_bdf=False,
                write_f06=True, write_op2=True,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=True, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)

    def test_bdf_op2_other_03(self):
        """checks ac10901a.bdf, which is an acoustic problem"""
        log = get_logger(level=LOG_LEVEL)
        #bdf_filename = MODEL_PATH / 'other' / 'ac10901a.bdf'
        op2_filename = MODEL_PATH / 'other' / 'ac10901a.op2'
        #unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        #diff_cards2 = list(set(diff_cards))
        #diff_cards2.sort()
        #assert len(diff_cards2) == 0, diff_cards2

        #model = read_bdf(bdf_filename, debug=False, xref=False, log=log)
        #model.safe_cross_reference()
        #save_load_deck(model)

        run_op2(op2_filename, make_geom=False, write_bdf=False, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=True, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=False, log=log)  # TODO:enable pandas

    def test_bdf_op2_other_04(self):
        """checks v10111.bdf, which is a conical problem"""
        log = get_logger(level=LOG_LEVEL)
        #bdf_filename = MODEL_PATH / 'other' / 'v10111.bdf'
        op2_filename = MODEL_PATH / 'other' / 'v10111.op2'
        #unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        #diff_cards2 = list(set(diff_cards))
        #diff_cards2.sort()
        #assert len(diff_cards2) == 0, diff_cards2

        #model = read_bdf(bdf_filename, debug=False, log=log)
        #model.safe_cross_reference()
        #save_load_deck(model)

        run_op2(op2_filename, make_geom=True, write_bdf=True, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=True, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=IS_PANDAS, log=log)

    def test_bdf_op2_other_05(self):
        """checks ar29sadl.bdf, which is an CBUSH1D problem"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'other' / 'ar29sadl.bdf'
        op2_filename = MODEL_PATH / 'other' / 'ar29sadl.op2'
        unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        model = read_bdf(bdf_filename, debug=False, log=log)
        model.safe_cross_reference()
        save_load_deck(model, run_renumber=False)  # excite_id

        run_op2(op2_filename, make_geom=True, write_bdf=True, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=True, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=IS_PANDAS, log=log)

    def test_bdf_op2_other_06(self):
        """
        checks randvar2.bdf, which is an CTRIAX problem
        CBEND - 2
        """
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'other' / 'randvar2.bdf'
        op2_filename = MODEL_PATH / 'other' / 'randvar2.op2'
        unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        model = read_bdf(bdf_filename, debug=False, log=log)
        model.safe_cross_reference()
        #save_load_deck(model)

        run_op2(op2_filename, make_geom=True, write_bdf=True, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=True, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=IS_PANDAS, log=log)

    def test_bdf_op2_other_07(self):
        """checks randvar2.bdf, which is an CTRIAX problem"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'other' / 'v12902.bdf'
        op2_filename = MODEL_PATH / 'other' / 'v12902.op2'
        unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        model = read_bdf(bdf_filename, debug=False, log=log)
        model.safe_cross_reference()
        save_load_deck(model)

        run_op2(op2_filename, make_geom=True, write_bdf=True, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=True, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=IS_PANDAS, log=log)

    def test_bdf_op2_other_08(self):
        """checks mne7a.bdf, which is an ??? problem"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'other' / 'mne7a.bdf'
        op2_filename = MODEL_PATH / 'other' / 'mne7a.op2'
        unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        model = read_bdf(bdf_filename, debug=False, log=log)
        model.safe_cross_reference()
        save_load_deck(model, run_convert=False)

        run_op2(op2_filename, make_geom=True, write_bdf=True, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=True, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=IS_PANDAS, log=log)

    def test_bdf_op2_other_09(self):
        """
        checks sdbush10.bdf, which is a ??? problem
         - RealCShearForceArray
         - ComplexCBushForceArray
        """
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'other' / 'sdbush10.bdf'
        op2_filename = MODEL_PATH / 'other' / 'sdbush10.op2'
        unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        model = read_bdf(bdf_filename, debug=False, log=log)
        model.safe_cross_reference()
        save_load_deck(model, run_convert=False, run_renumber=False)  # excite_id

        run_op2(op2_filename, make_geom=True, write_bdf=True, read_bdf=False,
                write_f06=True, write_op2=True,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=True, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=IS_PANDAS, log=log)

    def test_bdf_op2_other_10(self):
        """checks v10112.bdf, which is an ??? problem"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'other' / 'v10112.bdf'
        op2_filename = MODEL_PATH / 'other' / 'v10112.op2'
        unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        model = read_bdf(bdf_filename, debug=False, log=log)
        model.safe_cross_reference()
        save_load_deck(model)

        run_op2(op2_filename, make_geom=True, write_bdf=True, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=True, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=IS_PANDAS, log=log)

    def test_bdf_op2_other_11(self):
        """checks cbus129.bdf, which is an transient real/oes/cbush problem"""
        log = get_logger(level=LOG_LEVEL)
        #bdf_filename = MODEL_PATH / 'other' / 'cbus129.bdf'
        op2_filename = MODEL_PATH / 'other' / 'cbus129.op2'
        #unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        #diff_cards2 = list(set(diff_cards))
        #diff_cards2.sort()
        #assert len(diff_cards2) == 0, diff_cards2

        #model = read_bdf(bdf_filename, debug=False, log=log)
        #model.safe_cross_reference()
        #save_load_deck(model)

        run_op2(op2_filename, make_geom=True, write_bdf=True, read_bdf=False,
                write_f06=True, write_op2=True,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=True, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=IS_PANDAS, log=log)

    def test_bdf_op2_other_12(self):
        """checks api3.bdf, which is a ??? problem"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'other' / 'api3.bdf'
        op2_filename = MODEL_PATH / 'other' / 'api3.op2'
        fem1, unused_fem2, diff_cards = self.run_bdf(
            '', bdf_filename, run_skin_solids=False, log=log)
        expected = {
            'ENDDATA': 1, 'PARAM': 4, 'MAT1': 1, 'RLOAD1': 1, 'TLOAD2': 1, 'TABLED1': 1,
            'FREQ': 1, 'TSTEP': 1, 'RANDPS': 2, 'RANDT1': 1, 'TABRNDG': 1, 'GRID': 144,
            'CBEAM': 2, 'SPC1': 35, 'FORCE': 48, 'MOMENT': 3, 'DAREA': 19,
            'DESVAR': 6, 'DVPREL1': 6, 'PBEAM': 2,
            'CQUAD4': 2, 'PSHELL': 6, 'CBAR': 2, 'PBAR': 2, 'CQUAD8': 4,
            'CHEXA': 3, 'PSOLID': 2, 'CPENTA': 4, 'CBEND': 2, 'PBEND': 2,
            'CTRIAR': 2, 'CTRIA3': 2, 'CTRIA6': 4, 'CQUADR': 2}
        assert fem1.card_count == expected
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        model = read_bdf(bdf_filename, debug=False, log=log)
        model.safe_cross_reference()
        save_load_deck(model, run_test_bdf=False, run_mass_properties=False,
                       run_renumber=False)

        run_op2(op2_filename, make_geom=True, write_bdf=True, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=True, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=IS_PANDAS, log=log)

    def test_bdf_op2_other_13(self):
        """checks v10601s.bdf, which is a superelement complex cgap_force example"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'other' / 'v10601s.bdf'
        op2_filename = MODEL_PATH / 'other' / 'v10601s.op2'
        unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        model = read_bdf(bdf_filename, debug=False, log=log)
        model.safe_cross_reference()
        save_load_deck(model)

        run_op2(op2_filename, make_geom=True, write_bdf=True, read_bdf=False,
                write_f06=True, write_op2=False, write_hdf5=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=True, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=IS_PANDAS, log=log)

    def test_bdf_op2_other_14(self):
        """checks sbuckl2a.bdf, which is a buckling elgenvalues example"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'other' / 'sbuckl2a.bdf'
        op2_filename = MODEL_PATH / 'other' / 'sbuckl2a.op2'
        #unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        #diff_cards2 = list(set(diff_cards))
        #diff_cards2.sort()
        #assert len(diff_cards2) == 0, diff_cards2

        model = read_bdf(bdf_filename, debug=False, log=log)
        model.safe_cross_reference()
        #save_load_deck(model)

        run_op2(op2_filename, make_geom=True, write_bdf=True, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=True, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)

    def test_bdf_op2_other_15(self):
        """checks dbxdra2.bdf, which is an ComplexTriaxStressArray example"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'other' / 'dbxdra2.bdf'
        op2_filename = MODEL_PATH / 'other' / 'dbxdra2.op2'
        unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        unused_model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        #model.safe_cross_reference()
        #save_load_deck(model)

        run_op2(op2_filename, make_geom=True, write_bdf=True, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=True, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=False, log=log)

    def test_bdf_op2_other_16(self):
        """checks phsflux4.bdf, which tests feedge"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'other' / 'phsflux4.bdf'
        op2_filename = MODEL_PATH / 'other' / 'phsflux4.op2'
        unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        #model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        model = BDF(debug=True, log=log, mode='msc')
        model._add_disabled_cards()
        model.read_bdf(bdf_filename=bdf_filename, validate=True, xref=False,
                       punch=False, read_includes=True, save_file_structure=False,
                       encoding=None)
        nid = 1
        sid = 601
        mag = 1.0
        fxyz = [0., 0., 1.]
        model.add_force(sid, nid, mag, fxyz)
        model.log.warning('faking GMLOAD sid=601')
        model.safe_cross_reference()
        save_load_deck(model, run_renumber=False)  # GMSPC

        run_op2(op2_filename, make_geom=True, write_bdf=True, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=True, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=False, log=log)

    def test_bdf_op2_other_17(self):
        """checks cc508a.bdf, which tests feface, gmcurv, gmsurf"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'other' / 'cc508a.bdf'
        op2_filename = MODEL_PATH / 'other' / 'cc508a.op2'
        unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        #model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        model = BDF(debug=True, log=log, mode='msc')
        model._add_disabled_cards()
        model.read_bdf(bdf_filename=bdf_filename, validate=True, xref=False,
                       punch=False, read_includes=True, save_file_structure=False,
                       encoding=None)
        model.safe_cross_reference()
        save_load_deck(model, remove_disabled_cards=False, run_save_load_hdf5=False)

        run_op2(op2_filename, make_geom=True, write_bdf=True, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=True, debug=False, binary_debug=True,
                quiet=True, stop_on_skip=True,
                stop_on_failure=True, dev=False,
                build_pandas=False, log=log)

    def test_bdf_op2_other_18(self):
        """checks see101nd.bdf, which tests superelement cards"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'other' / 'see101nd.bdf'
        op2_filename = MODEL_PATH / 'other' / 'see101nd.op2'
        unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        #model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        #model.safe_cross_reference()
        #save_load_deck(model)

        run_op2(op2_filename, make_geom=True, write_bdf=True, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=True, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=False, log=log)

    def test_bdf_op2_other_19(self):
        """checks see101ta.bdf, which tests superelement cards"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'other' / 'see101ta.bdf'
        op2_filename = MODEL_PATH / 'other' / 'see101ta.op2'
        unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        model.safe_cross_reference()
        save_load_deck(model, run_renumber=False, run_op2_writer=False)

        run_op2(op2_filename, make_geom=False, write_bdf=False, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=True, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=False, log=log)

    def test_bdf_op2_other_20(self):
        """checks gpst17.bdf, which tests GridPointStressesVolumeDirectArray"""
        log = get_logger(level='error')
        # log = get_logger(level='debug')
        bdf_filename = MODEL_PATH / 'other' / 'gpst17.bdf'
        op2_filename = MODEL_PATH / 'other' / 'gpst17.op2'
        unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        model = BDF(debug=True, log=log, mode='msc')
        model._add_disabled_cards()
        model.read_bdf(bdf_filename=bdf_filename, validate=True, xref=False,
                       punch=False, read_includes=True, save_file_structure=False,
                       encoding=None)
        model.safe_cross_reference()

        # run_op2_reader - super strange PLOAD4 bug
        # save_load_deck(model, xref=False, run_renumber=False,
        #                run_op2_reader=False, run_op2_writer=False)

        log = get_logger(level=LOG_LEVEL)
        run_op2(op2_filename, make_geom=True, write_bdf=True, read_bdf=True,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=True, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=False, log=log)

    def test_bdf_op2_other_21(self):
        """checks cqra00366.bdf, which tests RealBush1DStressArray"""
        #log = get_logger(level='error')
        #bdf_filename = MODEL_PATH / 'other' / 'cqra00366.bdf'
        op2_filename = MODEL_PATH / 'other' / 'cqra00366.op2'

        #  can't parse replication
        #unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        #diff_cards2 = list(set(diff_cards))
        #diff_cards2.sort()
        #assert len(diff_cards2) == 0, diff_cards2

        #model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        #model.safe_cross_reference()

        #save_load_deck(model)

        log = get_logger(level=LOG_LEVEL)
        run_op2(op2_filename, make_geom=False, write_bdf=False, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=True, debug=False, binary_debug=True,
                quiet=True, stop_on_skip=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)

    def test_bdf_op2_other_22(self):
        """checks dbxdra7.bdf, which tests RealBush1DStressArray"""
        #log = get_logger(level='error')
        #bdf_filename = MODEL_PATH / 'other' / 'dbxdra7.bdf'
        op2_filename = MODEL_PATH / 'other' / 'dbxdra7.op2'

        #  can't parse replication
        #unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        #diff_cards2 = list(set(diff_cards))
        #diff_cards2.sort()
        #assert len(diff_cards2) == 0, diff_cards2

        #model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        #model.safe_cross_reference()

        #save_load_deck(model)

        log = get_logger(level=LOG_LEVEL)
        run_op2(op2_filename, make_geom=False, write_bdf=False, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=True, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)

    def test_bdf_op2_other_23(self):
        """checks ehbus69.bdf, which tests RealBush1DStressArray"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'other' / 'ehbus69.bdf'
        op2_filename = MODEL_PATH / 'other' / 'ehbus69.op2'

        # can't parse replication
        # unused_fem1, unused_fem2, diff_cards = self.run_bdf(
        #     '', bdf_filename,
        #     run_skin_solids=False, log=log)
        # diff_cards2 = list(set(diff_cards))
        # diff_cards2.sort()
        # assert len(diff_cards2) == 0, diff_cards2

        model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        model.safe_cross_reference()

        save_load_deck(
            model, run_test_bdf=False,
            run_mass_properties=False, run_mirror=False,
            run_renumber=False)

        run_op2(op2_filename, make_geom=True, write_bdf=False, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=False, debug=False, binary_debug=True,
                quiet=True, stop_on_skip=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)

    def test_op2_missed_tables_f06_cross_validation(self):
        """Cross-validates newly enabled OP2 tables against NX 2412 .f06 values
        with stop_on_op2_missed_table=True (vectorized and scalar, 32- and 64-bit).
        """
        import tempfile
        from pyNastran.op2.op2_interface.sort_bits import SortBits
        from pyNastran.op2.tables.oef_forces.oef_thermal_objects import (
            RealChbdyHeatFluxArray, RealHeatFlux_2D_3DArray)
        from pyNastran.op2.tables.oes_stressStrain.random.oes_solids_vm import (
            RandomSolidVMStressArray)

        log = get_logger(level=LOG_LEVEL)

        def _get_sc(d, sc):
            for k, v in d.items():
                if k == sc or (isinstance(k, tuple) and k[0] == sc):
                    return v
            raise KeyError((sc, list(d.keys())))

        with tempfile.TemporaryDirectory() as tmpdir:
            tmpdir_path = Path(tmpdir)

            # 1) OESXRMS1 / OESXNO1 CPENTA-68 (random solid von Mises, 32- and 64-bit)
            rms_row0 = [1.365e-1, 6.553e-1, 1.289e1, 1.366e-1, 8.777, 8.572, 2.466e1]
            rms_row1 = [6.536e1, 3.865, 7.345, 2.953e1, 8.557, 3.779e1, 1.061e2]
            no_row0 = [193.5, 194.4, 193.5, 193.6, 193.5, 194.2, 193.7]
            for size in (4, 8):
                idtype = np.int64 if size == 8 else np.int32
                fdtype = np.float64 if size == 8 else np.float32
                op2_w = OP2(mode='nx', debug=False, log=log)
                for tname, tc, attr, row0, row1 in (
                    ('OESXRMS1', 805, 'rms', rms_row0, rms_row1),
                    ('OESXNO1', 905, 'no', no_row0, no_row0),
                ):
                    dc = {
                        '_encoding': 'utf8', 'size': size, 'is_msc': False,
                        'table_name': tname, 'approach_code': 51, 'isubcase': 1,
                        'table_code': tc, 'tCode': 4000 + tc,
                        'sort_code': 4, 'sort_method': 1,
                        'device_code': 1, 'analysis_code': 5,
                        'sort_bits': SortBits.add_from_sort_code(4, True),
                        'element_type': 68, 'element_name': 'CPENTA',
                        'load_set': 0, 'format_code': 2, 'num_wide': 60, 's_code': 1,
                        'stress_bits': [0, 0, 0, 0, 1],
                        'thermal': 0, 'thermal_bits': [0, 0, 0, 0, 0],
                        'nonlinear_factor': fdtype(0.0), 'name': 'freq', 'freq': 0.0,
                        'data_names': ['freq'],
                        '_times_dtype': 'float64' if size == 8 else 'float32',
                        'title': 'RANDOM SOLID VON MISES', 'subtitle': '', 'label': 'RANDOM  10',
                    }
                    obj = RandomSolidVMStressArray(dc, True, 1, 0.0)
                    obj.apply_data_code()
                    obj._times = np.array([0.0], dtype=fdtype)
                    obj.ntimes = 1
                    obj.nelements = 2
                    obj.ntotal = 14
                    obj.element_cid = np.array([[3, 0], [4, 0]], dtype=idtype)
                    obj.element_node = np.array(
                        [[3, 0], [3, 3], [3, 4], [3, 8], [3, 11], [3, 12], [3, 16],
                         [4, 0], [4, 3], [4, 8], [4, 9], [4, 12], [4, 15], [4, 16]],
                        dtype=idtype)
                    obj.data = np.zeros((1, 14, 7), dtype=fdtype)
                    obj.data[0, 0, :] = row0
                    obj.data[0, 12, :] = row1
                    obj.is_built = True
                    getattr(op2_w.op2_results, attr).cpenta_stress[(1, 5, 1, 0, 0, '', '')] = obj
                op2_filename = tmpdir_path / f'random_solid_vm_{size}.op2'
                op2_w.write_op2(op2_filename, size=size)
                for vec in (True, False):
                    op2 = OP2(debug=False, log=log)
                    op2.use_vector = vec
                    op2.stop_on_op2_missed_table = True
                    op2.read_op2(op2_filename)
                    rms = next(iter(op2.op2_results.rms.cpenta_stress.values()))
                    no = next(iter(op2.op2_results.no.cpenta_stress.values()))
                    en = [tuple(x) for x in rms.element_node]
                    np.testing.assert_allclose(rms.data[0, en.index((3, 0)), :], rms_row0, rtol=1e-3)
                    np.testing.assert_allclose(rms.data[0, en.index((4, 15)), :], rms_row1, rtol=1e-3)
                    np.testing.assert_allclose(no.data[0, en.index((3, 0)), :], no_row0, rtol=1e-3)

            # 2) OEF2 thermal CHBDYE-107 and CHEXA-67 (SORT2, 32- and 64-bit)
            for size in (4, 8):
                idtype = np.int64 if size == 8 else np.int32
                fdtype = np.float64 if size == 8 else np.float32
                times = np.array([0.0, 10.0, 100.0], dtype=fdtype)
                op2_w = OP2(mode='nx', debug=False, log=log)
                dc_chb = {
                    '_encoding': 'utf8', 'size': size, 'is_msc': False,
                    'table_name': 'OEF2', 'approach_code': 63, 'isubcase': 1,
                    'table_code': 4, 'tCode': 2004, 'sort_code': 2, 'sort_method': 2,
                    'device_code': 3, 'analysis_code': 6,
                    'sort_bits': SortBits([0, 0, 0]),
                    'element_type': 107, 'element_name': 'CHBDYE',
                    'format_code': 1, 'num_wide': 8, 'o_code': 0, 'thermal': 1,
                    'thermal_bits': [0, 0, 0, 0, 1],
                    'nonlinear_factor': idtype(10), 'name': 'time', 'element_id': 10,
                    'data_names': ['time'], 'analysis_method': 'time',
                    '_times_dtype': 'float64' if size == 8 else 'float32',
                    'title': 'THERMAL SORT2', 'subtitle': '', 'label': 'SUBCASE 1',
                }
                chb = RealChbdyHeatFluxArray(dc_chb, True, 1, 10)
                chb.apply_data_code()
                chb.sort_code = 0
                chb.sort_method = 1
                chb._times = times
                chb.ntimes = len(times)
                chb.nelements = 6
                chb.ntotal = 6
                chb.element = np.array([10, 20, 30, 40, 50, 60], dtype=idtype)
                chb.element_type = np.array(['AREA4'] * 6)
                chb.data = np.zeros((3, 6, 5), dtype=fdtype)
                chb.data[1, 0, :] = [0., 499.3761, 0., 0., 499.3761]
                chb.data[2, 0, :] = [0., 4938.562, 0., 0., 4938.562]
                chb.is_built = True
                op2_w.op2_results.thermal_load.chbdye_thermal_load[(1, 6, 2, 0, 0, '', '')] = chb

                dc_hex = dict(dc_chb, element_type=67, element_name='CHEXA', num_wide=10,
                              nonlinear_factor=idtype(1), element_id=1)
                hx = RealHeatFlux_2D_3DArray(dc_hex, True, 1, 1)
                hx.apply_data_code()
                hx.sort_code = 0
                hx.sort_method = 1
                hx._times = times
                hx.ntimes = len(times)
                hx.nelements = 1
                hx.ntotal = 1
                hx.element = np.array([1], dtype=idtype)
                hx.element_data_type = np.array(['HEXA'])
                hx.data = np.zeros((3, 1, 6), dtype=fdtype)
                hx.is_built = True
                op2_w.op2_results.thermal_load.chexa_thermal_load[(1, 6, 2, 0, 0, '', '')] = hx

                op2_filename = tmpdir_path / f'thermal_sort2_{size}.op2'
                op2_w.write_op2(op2_filename, size=size)
                for vec in (True, False):
                    op2 = OP2(debug=False, log=log)
                    op2.use_vector = vec
                    op2.stop_on_op2_missed_table = True
                    op2.read_op2(op2_filename)
                    chbdy = next(iter(op2.op2_results.thermal_load.chbdye_thermal_load.values()))
                    chexa = next(iter(op2.op2_results.thermal_load.chexa_thermal_load.values()))
                    self.assertEqual(chbdy.data_code['sort_method'], 2)
                    self.assertEqual(chexa.data_code['sort_method'], 2)
                    self.assertEqual(list(chbdy.element), [10, 20, 30, 40, 50, 60])
                    it10 = int(np.where(np.isclose(chbdy._times, 10.0))[0][0])
                    it100 = int(np.where(np.isclose(chbdy._times, 100.0))[0][0])
                    np.testing.assert_allclose(chbdy.data[it10, 0, :], [0., 499.3761, 0., 0., 499.3761], rtol=1e-4)
                    np.testing.assert_allclose(chbdy.data[it100, 0, :], [0., 4938.562, 0., 0., 4938.562], rtol=1e-4)
                    self.assertEqual(list(chexa.element), [1])
                    np.testing.assert_allclose(chexa.data[0, 0, :], np.zeros(6), atol=1e-12)

        # 3) OSTR2 CTRIAR-227 (SORT2 strain)
        for vec in (True, False):
            op2 = OP2(debug=False, log=log)
            op2.use_vector = vec
            op2.stop_on_op2_missed_table = True
            op2.read_op2(MODEL_PATH / 'other' / 'cqrcc128a.op2')
            res = next(iter(op2.op2_results.strain.ctriar_strain.values()))
            en = [tuple(x) for x in res.element_node]
            idx7451 = [i for i, (e, _) in enumerate(en) if e == 7451]
            np.testing.assert_allclose(res.data[0, idx7451[0], :], np.zeros(8), atol=1e-7)
            np.testing.assert_allclose(
                res.data[0, idx7451[1], :],
                [-1.0, 0., 1.188e-3, 0., 90.0, 1.188e-3, 0., 7.92e-4], rtol=1e-4, atol=1e-7)

        # 4) ehbus69 hyperelastic OES1X1 2D/3D and OESNLXR 2D
        for vec in (True, False):
            op2 = OP2(debug=False, log=log)
            op2.use_vector = vec
            op2.stop_on_op2_missed_table = True
            op2.read_op2(MODEL_PATH / 'other' / 'ehbus69.op2')
            tria3 = _get_sc(op2.op2_results.stress.hyperelastic_ctria3_stress, 20)
            np.testing.assert_allclose(
                tria3.data[0, 0, :],
                [149.9404, 97.64967, 99.41133, 37.6324, 226.5870, 21.00303], rtol=1e-4)
            tet4 = _get_sc(op2.op2_results.stress.hyperelastic_ctetra4_stress, 20)
            np.testing.assert_allclose(
                tet4.data[0, 0, :],
                [148.4721, 97.36478, 107.0874, 98.24176, -0.08655052, 0.8744769,
                 224.4327, 21.40346, 107.0882, -117.6414], rtol=1e-4)
            qnl = _get_sc(op2.op2_results.nonlinear.hyperelastic_cquad_stress, 10)
            np.testing.assert_allclose(
                qnl.data[0, 0, :],
                [99.99423, 98.03422, 98.03422, 0.0, 98.68755,
                 4.934378e-3, 4.919315e-3, 0.0, 0.0, 0.0], rtol=1e-4, atol=1e-7)
            t3nl = _get_sc(op2.op2_results.nonlinear.hyperelastic_ctria3_stress, 20)
            np.testing.assert_allclose(
                t3nl.data[0, 0, :],
                [149.9404, 97.64967, 107.6064, 99.41133, 118.3988,
                 5.919941e-3, -5.443834e-2, 6.034082e-2, 0.0, 4.823568e-1], rtol=1e-4, atol=1e-7)

    def test_bdf_op2_other_24(self):
        """checks tst1d3.bdf, which tests RealBar10NodesStrainArray"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'other' / 'tst1d3.bdf'
        op2_filename = MODEL_PATH / 'other' / 'tst1d3.op2'

        # can't parse replication
        unused_fem1, unused_fem2, diff_cards = self.run_bdf(
            '', bdf_filename,
            run_skin_solids=False, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        model.safe_cross_reference()

        save_load_deck(model, run_test_bdf=False, run_convert=False)

        log = get_logger(level=LOG_LEVEL)
        run_op2(op2_filename, make_geom=True, write_bdf=True, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=False, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)

    def test_bdf_op2_other_25(self):
        """checks trncomp12.bdf, which tests FailureIndicesArray"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'other' / 'trncomp12.bdf'
        op2_filename = MODEL_PATH / 'other' / 'trncomp12.op2'

        # can't parse replication
        unused_fem1, unused_fem2, diff_cards = self.run_bdf(
            '', bdf_filename,
            run_skin_solids=False, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        model.safe_cross_reference()

        save_load_deck(model, run_renumber=False)

        log = get_logger(level=LOG_LEVEL)
        run_op2(op2_filename, make_geom=True, write_bdf=True, read_bdf=True,
                write_f06=False, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=False, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=False, log=log)

    def test_bdf_op2_other_26(self):
        """checks tr1091x.bdf, which tests RealBendForceArray"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'other' / 'tr1091x.bdf'
        op2_filename = MODEL_PATH / 'other' / 'tr1091x.op2'

        # can't parse replication
        # unused_fem1, unused_fem2, diff_cards = self.run_bdf(
        #     '', bdf_filename,
        #     run_skin_solids=False, log=log)
        # diff_cards2 = list(set(diff_cards))
        # diff_cards2.sort()
        # assert len(diff_cards2) == 0, diff_cards2

        # unused_model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        model = BDF(debug=True, log=log, mode='msc')
        model._add_disabled_cards()
        model.read_bdf(bdf_filename=bdf_filename, validate=True, xref=False,
                       punch=False, read_includes=True, save_file_structure=False,
                       encoding=None)
        assert model.card_count['CBEAM'] == 2, model.card_count
        assert model.card_count['CBEND'] == 2, model.card_count
        #model.safe_cross_reference()

        #save_load_deck(model, run_renumber=False)

        log = get_logger(level=LOG_LEVEL)
        exclude_results = '*cbend_stress'
        run_op2(op2_filename, make_geom=True, write_bdf=True, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=exclude_results, short_stats=False,
                compare=False, debug=False, binary_debug=True,
                quiet=True, stop_on_skip=True,
                stop_on_failure=True, dev=False,
                build_pandas=False, log=log)

    def test_bdf_op2_other_27(self):
        """checks ac10804.bdf, which tests ComplexPlateStressArray"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'other' / 'ac10804.bdf'
        op2_filename = MODEL_PATH / 'other' / 'ac10804.op2'

        # can't parse replication
        # unused_fem1, unused_fem2, diff_cards = self.run_bdf(
        #     '', bdf_filename,
        #     run_skin_solids=False, log=log)
        # diff_cards2 = list(set(diff_cards))
        # diff_cards2.sort()
        # assert len(diff_cards2) == 0, diff_cards2

        # unused_model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        model = BDF(debug=True, log=log, mode='msc')
        model._add_disabled_cards()
        model.read_bdf(bdf_filename=bdf_filename, validate=True, xref=False,
                       punch=False, read_includes=True, save_file_structure=False,
                       encoding=None)
        #assert model.card_count['CBEND'] == 2, model.card_count
        #model.safe_cross_reference()

        #save_load_deck(model, run_renumber=False)

        log = get_logger(level=LOG_LEVEL)
        run_op2(op2_filename, make_geom=True, write_bdf=True, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=False, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=False, log=log)

    def test_bdf_op2_other_28(self):
        """checks sdr11se_s2dc.bdf, which tests ComplexCBushStressArray"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'other' / 'sdr11se_s2dclg.bdf'
        op2_filename = MODEL_PATH / 'other' / 'sdr11se_s2dclg.op2'

        #  can't parse replication
        #unused_fem1, unused_fem2, diff_cards = self.run_bdf(
            #'', bdf_filename, log=log)
        #diff_cards2 = list(set(diff_cards))
        #diff_cards2.sort()
        #assert len(diff_cards2) == 0, diff_cards2

        model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        model.safe_cross_reference()

        #save_load_deck(model, run_save_load=False)

        log = get_logger(level=LOG_LEVEL)
        run_op2(op2_filename, make_geom=False, write_bdf=False, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=False, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=False, log=log)

    def test_bdf_op2_other_30(self):
        """checks rot063akd2s_107.bdf, which tests CampbellDiagram"""
        log = get_logger(level=LOG_LEVEL)
        #bdf_filename = MODEL_PATH / 'other' / 'rot063akd2s_107.bdf'
        op2_filename = MODEL_PATH / 'other' / 'rot063akd2s_107.op2'

        #  can't parse replication
        #unused_fem1, unused_fem2, diff_cards = self.run_bdf(
            #'', bdf_filename, log=log)
        #diff_cards2 = list(set(diff_cards))
        #diff_cards2.sort()
        #assert len(diff_cards2) == 0, diff_cards2

        #model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        #model.safe_cross_reference()

        #save_load_deck(model, run_save_load=False)

        log = get_logger(level=LOG_LEVEL)
        run_op2(op2_filename, make_geom=True, write_bdf=False, read_bdf=False,
                write_f06=True, write_op2=True,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=False, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)

    def test_bdf_op2_other_31(self):
        """checks htrussx.bdf, which tests getting rid of the Panel"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'other' / 'htrussx.bdf'
        op2_filename = MODEL_PATH / 'other' / 'htrussx.op2'

        # can't parse replication
        # unused_fem1, unused_fem2, diff_cards = self.run_bdf(
        #     '', bdf_filename, log=log)
        # diff_cards2 = list(set(diff_cards))
        # diff_cards2.sort()
        # assert len(diff_cards2) == 0, diff_cards2

        unused_model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        # model.safe_cross_reference()

        # save_load_deck(model, run_save_load=False)

        log = get_logger(level=LOG_LEVEL)
        run_op2(op2_filename, make_geom=True, write_bdf=False, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=False, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)

    def test_bdf_op2_other_32(self):
        """checks 1-elm--pcomp-mat2-pdistb.op2, which tests ComplexLayeredCompositeStressArray12"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'other' / '1-elm--pcomp-mat2-pdistb.bdf'
        op2_filename = MODEL_PATH / 'other' / '1-elm--pcomp-mat2-pdistb.op2'

        # can't parse replication
        # unused_fem1, unused_fem2, diff_cards = self.run_bdf(
        #     '', bdf_filename, log=log)
        # diff_cards2 = list(set(diff_cards))
        # diff_cards2.sort()
        # assert len(diff_cards2) == 0, diff_cards2

        # unused_model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        # model.safe_cross_reference()

        # save_load_deck(model, run_save_load=False)

        log = get_logger(level=LOG_LEVEL)
        run_op2(op2_filename, make_geom=True, write_bdf=False, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=False, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)

    def test_bdf_op2_other_33(self):
        """checks real_strain_energy_4"""
        log = get_logger(level=LOG_LEVEL)
        # bdf_filename = MODEL_PATH / 'other' / 'rs321h.bdf'
        op2_filename = MODEL_PATH / 'other' / 'rs321h.op2'

        # can't parse replication
        # unused_fem1, unused_fem2, diff_cards = self.run_bdf(
        #     '', bdf_filename, log=log)
        # diff_cards2 = list(set(diff_cards))
        # diff_cards2.sort()
        # assert len(diff_cards2) == 0, diff_cards2

        # unused_model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        # model.safe_cross_reference()

        # save_load_deck(model, run_save_load=False)

        log = get_logger(level=LOG_LEVEL)
        run_op2(op2_filename, make_geom=False, write_bdf=False, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=True, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)

    def test_bdf_op2_other_34(self):
        """checks oes_weldp_msc_real_8"""
        log = get_logger(level=LOG_LEVEL)
        # bdf_filename = MODEL_PATH / 'other' / 'swelpt26.bdf'
        op2_filename = MODEL_PATH / 'other' / 'swelpt26.op2'

        # can't parse replication
        # unused_fem1, unused_fem2, diff_cards = self.run_bdf(
        #     '', bdf_filename, log=log)
        # diff_cards2 = list(set(diff_cards))
        # diff_cards2.sort()
        # assert len(diff_cards2) == 0, diff_cards2

        # unused_model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        # model.safe_cross_reference()

        # save_load_deck(model, run_save_load=False)

        log = get_logger(level=LOG_LEVEL)
        run_op2(op2_filename, make_geom=True, write_bdf=False, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=True, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)

    def test_bdf_op2_other_35(self):
        """checks ??"""
        log = get_logger(level=LOG_LEVEL)
        # bdf_filename = MODEL_PATH / 'other' / 'tb5pfstt.bdf'
        op2_filename = MODEL_PATH / 'other' / 'tb5pfstt.op2'

        # can't parse replication
        # unused_fem1, unused_fem2, diff_cards = self.run_bdf(
        #     '', bdf_filename, log=log)
        # diff_cards2 = list(set(diff_cards))
        # diff_cards2.sort()
        # assert len(diff_cards2) == 0, diff_cards2

        # unused_model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        # model.safe_cross_reference()

        # save_load_deck(model, run_save_load=False)

        log = get_logger(level=LOG_LEVEL)
        run_op2(op2_filename, make_geom=True, write_bdf=False, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=True, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)

    def test_bdf_op2_other_36(self):
        """ComplexStrainEnergyArray"""
        log = get_logger(level=LOG_LEVEL)
        # bdf_filename = MODEL_PATH / 'other' / 'ab4.bdf'
        op2_filename = MODEL_PATH / 'other' / 'ab4.op2'

        # can't parse replication
        # unused_fem1, unused_fem2, diff_cards = self.run_bdf(
        #     '', bdf_filename, log=log)
        # diff_cards2 = list(set(diff_cards))
        # diff_cards2.sort()
        # assert len(diff_cards2) == 0, diff_cards2

        # unused_model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        # model.safe_cross_reference()

        # save_load_deck(model, run_save_load=False)

        log = get_logger(level=LOG_LEVEL)
        run_op2(op2_filename, make_geom=True, write_bdf=False, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=True, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)

    def test_bdf_op2_other_37(self):
        """tests oes_weldp_msc_complex_15"""
        log = get_logger(level=LOG_LEVEL)
        # bdf_filename = MODEL_PATH / 'other' / 'r4_conn_exa.bdf'
        op2_filename = MODEL_PATH / 'other' / 'r4_conn_exa.op2'

        # can't parse replication
        # unused_fem1, unused_fem2, diff_cards = self.run_bdf(
        #     '', bdf_filename, log=log)
        # diff_cards2 = list(set(diff_cards))
        # diff_cards2.sort()
        # assert len(diff_cards2) == 0, diff_cards2

        # unused_model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        # model.safe_cross_reference()

        # save_load_deck(model, run_save_load=False)

        log = get_logger(level=LOG_LEVEL)
        run_op2(op2_filename, make_geom=True, write_bdf=False, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=True, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)

    def test_bdf_op2_other_38(self):
        """tests oes_csolid_composite_real"""
        log = get_logger(level=LOG_LEVEL)
        # bdf_filename = MODEL_PATH / 'other' / 'dmg401ns.bdf'
        op2_filename = MODEL_PATH / 'other' / 'dmg401ns.op2'

        # can't parse replication
        # unused_fem1, unused_fem2, diff_cards = self.run_bdf(
        #     '', bdf_filename, log=log)
        # diff_cards2 = list(set(diff_cards))
        # diff_cards2.sort()
        # assert len(diff_cards2) == 0, diff_cards2

        # unused_model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        # model.safe_cross_reference()

        # save_load_deck(model, run_save_load=False)

        log = get_logger(level=LOG_LEVEL)
        run_op2(op2_filename, make_geom=True, write_bdf=False, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=True, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)

    def test_bdf_op2_other_39(self):
        """tests oef_shells_composite_complex_9 OESRT"""
        log = get_logger(level=LOG_LEVEL)
        # bdf_filename = MODEL_PATH / 'other' / 'extfib_fr1.bdf'
        op2_filename = MODEL_PATH / 'other' / 'extfib_fr1.op2'

        # can't parse replication
        # unused_fem1, unused_fem2, diff_cards = self.run_bdf(
        #     '', bdf_filename, log=log)
        # diff_cards2 = list(set(diff_cards))
        # diff_cards2.sort()
        # assert len(diff_cards2) == 0, diff_cards2

        # unused_model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        # model.safe_cross_reference()

        # save_load_deck(model, run_save_load=False)

        # log = get_logger(level='warning')
        run_op2(op2_filename, make_geom=True, write_bdf=False, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=True, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)

    def test_bdf_op2_other_40(self):
        """tests:
        - ComplexLayeredCompositeStressArray12
        - ComplexLayeredCompositeStrainArray12
        """
        log = get_logger(level=LOG_LEVEL)
        # bdf_filename = MODEL_PATH / 'other' / 'ranco07a.bdf'
        op2_filename = MODEL_PATH / 'other' / 'ranco07a.op2'

        # can't parse replication
        # unused_fem1, unused_fem2, diff_cards = self.run_bdf(
        #     '', bdf_filename, log=log)
        # diff_cards2 = list(set(diff_cards))
        # diff_cards2.sort()
        # assert len(diff_cards2) == 0, diff_cards2

        # unused_model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        # model.safe_cross_reference()

        # save_load_deck(model, run_save_load=False)

        # log = get_logger(level='warning')
        run_op2(op2_filename, make_geom=True, write_bdf=False, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=True, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)

    def test_bdf_op2_other_41(self):
        """tests:
        - force.ctria3_force
        - force.ctria6_force
        - force.ctriar_force
        - stress.cquadr_stress
        - stress.ctria3_composite_stress
        - stress.ctriar_composite_stress
        - ato.cquadr_stress
        - psd.cquadr_stress
        - rms.cquadr_stress
        - no.cquadr_stress
        - crm.cquadr_stress
        """
        log = get_logger(level=LOG_LEVEL)
        # bdf_filename = MODEL_PATH / 'other' / 'pmultrand.bdf'
        op2_filename = MODEL_PATH / 'other' / 'pmultrand.op2'

        # can't parse replication
        # unused_fem1, unused_fem2, diff_cards = self.run_bdf(
        #     '', bdf_filename, log=log)
        # diff_cards2 = list(set(diff_cards))
        # diff_cards2.sort()
        # assert len(diff_cards2) == 0, diff_cards2

        # unused_model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        # model.safe_cross_reference()

        # save_load_deck(model, run_save_load=False)

        # log = get_logger(level='warning')
        run_op2(op2_filename, make_geom=True, write_bdf=False, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=True, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)


    def test_bdf_op2_64_bit(self):
        """
        checks d173.bdf, which tests MSC Nastran 64-bit without the
        op2.is_interlaced flag
        """
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'msc' / '64_bit' / 'd173.bdf'
        op2_filename = MODEL_PATH / 'msc' / '64_bit' / 'd173.op2'

        unused_fem1, unused_fem2, diff_cards = self.run_bdf(
            '', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        unused_model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        #model.safe_cross_reference()

        #save_load_deck(model, run_save_load=False)

        log = get_logger(level=LOG_LEVEL)
        run_op2(op2_filename, make_geom=True, write_bdf=False, read_bdf=False,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=False, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)

    def test_vibroacoustics1(self):
        """
        checks test_vba.bdf, which tests NX Nastran vibroacoustics
        """
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'nx' / 'test_vba' / 'test_vba.bdf'
        op2_filename = MODEL_PATH / 'nx' / 'test_vba' / 'test_vba.op2'

        unused_fem1, unused_fem2, diff_cards = self.run_bdf(
            '', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        unused_model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        #model.safe_cross_reference()

        #save_load_deck(model, run_save_load=False)

        log = get_logger(level=LOG_LEVEL)
        #log = get_logger(level='debug')
        run_op2(op2_filename, make_geom=True, write_bdf=True, read_bdf=True,
                write_f06=True, write_op2=True,
                is_mag_phase=False,
                is_sort2=False, is_nx=True, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=False, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log, xref_safe=True)

    def test_op2_superelement_1(self):
        """
        extse04c
        EXTRN
        """
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'superelements' / 'extse04c.bdf'
        op2_filename = MODEL_PATH / 'superelements' / 'extse04c.op2'

        #  can't parse replication
        unused_fem1, unused_fem2, diff_cards = self.run_bdf(
            '', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        unused_model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        #model.safe_cross_reference()

        #save_load_deck(model, run_save_load=False)

        log = get_logger(level=LOG_LEVEL)
        run_op2(op2_filename, make_geom=True, write_bdf=False, read_bdf=True,
                write_f06=True, write_op2=True,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=False, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, xref_safe=True, log=log)

    def test_set_results(self):
        """tests setting only a subset of results"""
        log = get_logger(level=LOG_LEVEL)
        op2_filename = MODEL_PATH / 'solid_bending' / 'solid_bending.op2'
        f06_filename = MODEL_PATH / 'solid_bending' / 'solid_bending.test_op2.f06'

        op2 = OP2(debug=False, log=log)
        op2.set_results('stress')
        op2.read_op2(op2_filename)
        stress = op2.op2_results.stress
        self.assertEqual(len(stress.cpenta_stress), 0, len(stress.cpenta_stress))
        self.assertEqual(len(stress.chexa_stress), 0, len(stress.chexa_stress))
        self.assertEqual(len(stress.ctetra_stress), 1, len(stress.ctetra_stress))
        self.assertEqual(len(op2.displacements), 0, len(op2.displacements))

        op2 = OP2(debug=False, log=log)
        op2.set_results(['stress', 'displacements'])
        op2.read_op2(op2_filename)
        stress = op2.op2_results.stress
        self.assertEqual(len(stress.cpenta_stress), 0, len(stress.cpenta_stress))
        self.assertEqual(len(stress.chexa_stress), 0, len(stress.chexa_stress))
        self.assertEqual(len(stress.ctetra_stress), 1, len(stress.ctetra_stress))
        self.assertEqual(len(op2.displacements), 1, len(op2.displacements))
        op2.write_f06(f06_filename)
        os.remove(f06_filename)

    def test_set_results_prefixed(self):
        """A prefixed result (psd.cquad4_stress) also saves its container, so only that
        table is read (the OES reader skips a 'psd.' table unless 'psd' is saved)."""
        log = get_logger(level=LOG_LEVEL)
        op2_filename = MODEL_PATH / 'elements' / 'modal_random_elements_nx.op2'
        op2 = OP2(debug=False, log=log)
        op2.set_results(['psd.cquad4_stress'])
        self.assertIn('psd', op2._results.saved)
        op2.read_op2(op2_filename, build_dataframe=False)
        self.assertEqual(len(op2.op2_results.psd.cquad4_stress), 1)
        self.assertEqual(len(op2.op2_results.psd.ctria3_stress), 0)
        self.assertEqual(len(op2.op2_results.rms.cquad4_stress), 0)
        self.assertEqual(len(op2.op2_results.psd.displacements), 0)

    def test_complex_plate_vm_vectorized(self):
        """The vectorized OESVM1/OSTRVM1 CQUAD4-33 (numwide 17) SORT1 reader equals the
        scalar reader exactly (data, element_node, fiber_distance, times) for 32- and
        64-bit OP2s."""
        log = get_logger(level=LOG_LEVEL)
        filenames = [
            MODEL_PATH / 'elements' / 'freq_elements2.op2',
            MODEL_PATH / 'op2fmt64' / 'freq_elements.op2',
        ]
        for op2_filename in filenames:
            if not op2_filename.exists():
                continue
            models = []
            for use_vector in (True, False):
                op2 = OP2(debug=False, log=log)
                op2.use_vector = use_vector
                op2.set_results(['modal_contribution.cquad4_stress',
                                 'modal_contribution.cquad4_strain'])
                op2.read_op2(op2_filename, build_dataframe=False)
                models.append(op2.op2_results.modal_contribution)
            for name in ('cquad4_stress', 'cquad4_strain'):
                vec, scalar = getattr(models[0], name), getattr(models[1], name)
                self.assertEqual(list(vec), list(scalar), msg=name)
                self.assertGreater(len(vec), 0, msg=name)
                for key, obj in vec.items():
                    obj2 = scalar[key]
                    for attr in ('data', 'element_node', 'fiber_distance', '_times'):
                        np.testing.assert_array_equal(
                            getattr(obj, attr), getattr(obj2, attr),
                            err_msg=f'{op2_filename.name} {name} {attr}')

    def test_op2_solid_bending_skip(self):
        log = get_logger(level=LOG_LEVEL)
        op2_filename = MODEL_PATH / 'solid_bending' / 'solid_bending.op2'
        model = OP2(log=log)
        model.is_nx = False

        tables_to_skip = {
            b'OQG1': False,
            b'OES1X1': False,
            b'OUGV1': False,
        }
        model.set_additional_result_tables_to_read(tables_to_skip)
        model.read_op2(op2_filename)

    def test_op2_solid_bending_01(self):
        # log = SimpleLogger(level='debug')
        log = SimpleLogger(level=LOG_LEVEL)
        folder = MODEL_PATH / 'solid_bending'
        op2_filename = folder / 'solid_bending.op2'
        f06_filename = folder / 'solid_bending.test_op2.f06'
        debug = False
        #debug_file = 'solid_bending.debug.out'
        model = os.path.splitext(op2_filename)[0]
        debug_file = f'{model}.debug.out'

        if os.path.exists(debug_file):
            os.remove(debug_file)

        op2 = read_op2(op2_filename, debug=False, log=log, combine=False)
        run_op2(op2_filename, write_bdf=False, write_f06=True,
                debug=debug, stop_on_failure=True, binary_debug=True, quiet=True,
                build_pandas=True,
                load_as_h5=False, log=log)
        run_op2(op2_filename, write_bdf=False, write_f06=False, make_geom=False,
                debug=False, stop_on_failure=True, binary_debug=True, quiet=True,
                slice_nodes=[1, 2, 3],
                slice_elements=[4, 5, 6],
                load_as_h5=False, log=log)
        run_op2(op2_filename, write_bdf=False, write_f06=False, make_geom=False,
                debug=False, stop_on_failure=True, binary_debug=True, quiet=True,
                slice_nodes=[1, 2, 3],
                load_as_h5=False, log=log)
        run_op2(op2_filename, make_geom=False, write_bdf=False, write_f06=False,
                debug=False, stop_on_failure=True, binary_debug=True, quiet=True,
                slice_elements=[4, 5, 6],
                load_as_h5=False, log=log)
        assert os.path.exists(debug_file), os.listdir(folder)

        subcase = op2.case_control_deck.subcases[1]
        value, options = subcase['TITLE']
        assert options == [], subcase
        value, options = subcase['SUBTITLE']
        assert options == [], subcase
        value, options = subcase['LABEL']
        assert options == [], subcase

        op2.save('op2_model.pik')
        op2_load = OP2()
        op2_load.load('op2_model.pik')
        os.remove('op2_model.pik')
        os.remove(debug_file)
        op2.write_f06(f06_filename)
        os.remove(f06_filename)

    @unittest.skipIf(not IS_TABLES, "No tables")
    def test_op2_solid_bending_02(self):
        log = get_logger(level=LOG_LEVEL)
        op2_filename = MODEL_PATH / 'solid_bending' / 'solid_bending.op2'
        op2 = OP2(debug=False, log=log, debug_file=None, mode=None)
        op2.load_as_h5 = True
        op2.read_op2(op2_filename=op2_filename, combine=True,
                     build_dataframe=False, skip_undefined_matrices=False,
                     encoding=None)
        #op2 = read_op2(op2_filename, debug=False)
        del op2

    def test_op2_solid_bending_02_geom(self):
        log = get_logger(level=LOG_LEVEL)
        #log = get_logger(level='warning')
        folder = MODEL_PATH / 'solid_bending'
        op2_filename = folder / 'solid_bending.op2'
        hdf5_filename = folder / 'solid_bending.test_op2_solid_bending_02_geom.h5'
        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=False,
            write_f06=True, write_op2=False, write_hdf5=False,
            is_mag_phase=False, is_sort2=False, delete_f06=False,
            subcases=None, exclude_results=None, short_stats=False,
            compare=True, debug=False, binary_debug=False,
            quiet=True, stop_on_failure=True,
            dev=False, build_pandas=True, log=log,
            name='_02_geom')
        if IS_PANDAS:
            assert op2.displacements[1].data_frame is not None

        op2.print_subcase_key()

        if IS_TABLES:  # TODO: broken on old packages test only...
            op2.export_hdf5_filename(hdf5_filename)  # fails...
            op2b = OP2(debug=False, log=log)
            op2b.load_hdf5_filename(hdf5_filename, combine=True)
            op2b.print_subcase_key()

    def test_op2_solid_shell_bar_01_geom(self):
        """tests reading op2 geometry"""
        log = get_logger(level=LOG_LEVEL)
        folder = MODEL_PATH / 'sol_101_elements'
        op2_filename = folder / 'static_solid_shell_bar.op2'
        f06_filename = folder / 'static_solid_shell_bar.test_op2.f06'
        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=True,
            write_f06=True, write_op2=False,
            is_mag_phase=False, is_sort2=False, delete_f06=False,
            subcases=None, exclude_results=None, short_stats=False,
            compare=True, debug=False, binary_debug=False,
            quiet=True, stop_on_failure=True,
            dev=False, build_pandas=True, log=log,
            name='_01_geom')
        op2.write_f06(f06_filename)
        os.remove(f06_filename)

    def test_op2_mode_solid_shell_bar_01_geom(self):
        """tests reading op2 geometry"""
        log = get_logger(level=LOG_LEVEL)
        op2_filename = MODEL_PATH / 'sol_101_elements' / 'mode_solid_shell_bar.op2'
        subcases = [1]
        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=False,
            write_f06=True, write_op2=False,
            is_mag_phase=False, is_sort2=False, delete_f06=False,
            subcases=subcases, exclude_results=None, short_stats=False,
            compare=True, debug=False, binary_debug=False,
            quiet=True, stop_on_failure=True,
            dev=False, log=log)
        op2.get_op2_stats(short=False)
        op2.get_op2_stats(short=True)
        assert len(op2.eigenvectors) == 1, len(op2.eigenvectors)

    def test_op2_buckling_solid_shell_bar_01_geom(self):
        """single subcase buckling"""
        log = SimpleLogger(level=LOG_LEVEL)
        folder = MODEL_PATH / 'sol_101_elements'
        op2_filename = folder / 'buckling_solid_shell_bar.op2'
        subcases = 1
        op2 = read_op2_geom(op2_filename, debug=False, subcases=subcases)
        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=False,
            write_f06=True, write_op2=False,
            is_mag_phase=False, is_sort2=False, delete_f06=False,
            subcases=subcases, exclude_results=None, short_stats=False,
            compare=True, debug=False, binary_debug=False,
            quiet=True, stop_on_failure=True,
            dev=False, log=log)

        f06_filename = folder / 'buckling_solid_shell_bar.test_op2_sort2.f06'
        op2.write_f06(f06_filename, is_mag_phase=False, is_sort1=False,
                      #delete_objects=True,
                      end_flag=False, quiet=True,
                      repr_check=False, close=True)

        assert len(op2.displacements) == 1, len(op2.displacements)
        assert len(op2.eigenvectors) == 1, len(op2.eigenvectors)

    def test_op2_buckling_solid_shell_bar_02_geom(self):
        """multi subcase buckling"""
        log = SimpleLogger(level=LOG_LEVEL)
        op2_filename = MODEL_PATH / 'sol_101_elements' / 'buckling2_solid_shell_bar.op2'
        unused_op2 = read_op2_geom(op2_filename, debug=False, log=log)
        subcases = 1
        op2 = read_op2_geom(op2_filename, debug=False, subcases=subcases, log=log)
        assert len(op2.displacements) == 1, len(op2.displacements)
        assert len(op2.eigenvectors) == 0, len(op2.eigenvectors)
        str(op2.isubcase_name_map)
        str(op2.displacements[1].subtitle)
        str(op2.displacements[1].label)

        subcases = 2
        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=False,
            write_f06=True, write_op2=False,
            is_mag_phase=False, is_sort2=False, delete_f06=False,
            subcases=subcases, exclude_results=None, short_stats=False,
            compare=True, debug=False, binary_debug=False,
            quiet=True, stop_on_failure=True,
            dev=True, log=log)
        assert len(op2.displacements) == 0, len(op2.displacements)
        assert len(op2.eigenvectors) == 1, len(op2.eigenvectors)

        subcases = 2
        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=False, write_bdf=False,
            write_f06=True, write_op2=False,
            is_mag_phase=False, is_sort2=False, delete_f06=False,
            subcases=subcases, exclude_results=None, short_stats=False,
            compare=True, debug=False, binary_debug=False,
            quiet=True, stop_on_failure=True,
            dev=False, log=log)
        assert len(op2.displacements) == 0, len(op2.displacements)
        assert len(op2.eigenvectors) == 1, len(op2.eigenvectors)

        subcases = [1, 2]
        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=False, write_bdf=False,
            write_f06=True, write_op2=False,
            is_mag_phase=False, is_sort2=False, delete_f06=False,
            subcases=subcases, exclude_results=None, short_stats=False,
            compare=True, debug=False, binary_debug=False,
            quiet=True, stop_on_failure=True,
            dev=False, log=log)
        assert len(op2.displacements) == 1, len(op2.displacements)
        assert len(op2.eigenvectors) == 1, len(op2.eigenvectors)

    def test_op2_transient_solid_shell_bar_01_geom(self):
        """transient test"""
        log = SimpleLogger(level=LOG_LEVEL)
        folder = MODEL_PATH / 'sol_101_elements'
        op2_filename = folder / 'transient_solid_shell_bar.op2'
        f06_filename = folder / 'transient_solid_shell_bar.test_op2.f06'
        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=False,
            write_f06=False, write_op2=False,
            is_mag_phase=False, is_sort2=False, delete_f06=False,
            subcases=None, exclude_results=None, short_stats=False,
            compare=True, debug=False, binary_debug=False,
            quiet=True, stop_on_failure=True,
            dev=False, build_pandas=True, log=log)
        op2.write_f06(f06_filename)
        os.remove(f06_filename)

    def test_op2_frequency_solid_shell_bar_01_geom(self):
        """
        frequency test
         - ComplexRodForceArray
         - ComplexCBarWeldForceArray
         - ComplexPlateForceArray
         - ComplexPlate2ForceArray (not enabled)
        """
        log = SimpleLogger(level=LOG_LEVEL)
        folder = MODEL_PATH / 'sol_101_elements'
        op2_filename = folder / 'freq_solid_shell_bar.op2'
        f06_filename = folder / 'freq_solid_shell_bar.test_op2.f06'
        unused_op2 = read_op2_geom(op2_filename, debug=False, log=log)
        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=True,
            write_f06=False, write_op2=True,
            is_mag_phase=False, is_sort2=False, delete_f06=False,
            subcases=None, exclude_results=None, short_stats=False,
            compare=True, debug=False, binary_debug=False,
            quiet=True, stop_on_failure=True,
            dev=False, log=log)
        op2.write_f06(f06_filename)
        os.remove(f06_filename)

    def test_op2_transfer_function_01(self):
        """tests the transfer function cards work"""
        log = SimpleLogger(level=LOG_LEVEL)
        folder = MODEL_PATH / 'transfer_function'
        #bdf_filename = folder / 'actuator_tf_modeling.bdf'
        op2_filename = folder / 'actuator_tf_modeling.op2'
        f06_filename = folder / 'freq_solid_shell_bar.test_op2.f06'

        unused_op2 = read_op2_geom(op2_filename, debug=False, log=log)

        debug = False
        write_bdf = True
        write_f06 = True
        make_geom = True
        op2, unused_is_passed = run_op2(
            op2_filename, write_bdf=write_bdf, make_geom=make_geom,
            write_f06=write_f06,
            debug=debug, stop_on_failure=True, binary_debug=True, quiet=True, log=log)
        op2.write_f06(f06_filename)
        os.remove(f06_filename)

        # fem1, fem2, diff_cards = self.run_bdf(folder, bdf_filename, log=log)
        # diff_cards2 = list(set(diff_cards))
        # diff_cards2.sort()
        # assert len(diff_cards2) == 0, diff_cards2

        # for fem in [fem1, fem2]:
        #     assert fem.card_count['CONM2'] == 3, fem.card_count
        #     assert fem.card_count['SPOINT'] == 1, fem.card_count
        #     assert fem.card_count['EPOINT'] == 1, fem.card_count
        #     assert fem.card_count['PARAM'] == 1, fem.card_count
        #     assert fem.card_count['CELAS2'] == 2, fem.card_count
        #     assert fem.card_count['GRID'] == 3, fem.card_count
        #     assert fem.card_count['EIGR'] == 1, fem.card_count
        #     assert fem.card_count['EIGC'] == 1, fem.card_count
        #     assert fem.card_count['MPC'] == 1, fem.card_count
        #     assert fem.card_count['TF'] == 2, fem.card_count

    def test_monpnt3(self):
        """creates the MONPNT3 table"""
        log = SimpleLogger(level=LOG_LEVEL)
        folder = MODEL_PATH / 'aero' / 'monpnt3'
        op2_filename = folder / 'Monitor_Points_data_LINE5000000_10FREQs.op2'
        f06_filename = folder / 'Monitor_Points_data_LINE5000000_10FREQs.test_op2.f06'
        op2 = OP2Geom(log=log, debug=False, debug_file='temp.debug')
        op2.read_op2(op2_filename)
        monitor3 = op2.op2_results.monitor3
        assert len(monitor3.frequencies) == 11, monitor3
        str(monitor3)
        op2.write_f06(f06_filename)
        os.remove(f06_filename)
        os.remove('temp.debug')

    def test_op2_solid_shell_bar_01(self):
        """tests sol_101_elements/static_solid_shell_bar.op2"""
        log = SimpleLogger(level=LOG_LEVEL)
        folder = MODEL_PATH / 'sol_101_elements'
        op2_filename = folder / 'static_solid_shell_bar.op2'
        make_geom = False
        write_bdf = False
        write_f06 = True
        debug = False
        #debug_file = 'solid_bending.debug.out'
        model = os.path.splitext(op2_filename)[0]
        debug_file = model + '.debug.out'

        if os.path.exists(debug_file):
            os.remove(debug_file)
        read_op2_geom(op2_filename, debug=False, log=log)
        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=make_geom, write_bdf=write_bdf,
            write_f06=write_f06,
            debug=debug, stop_on_failure=True, binary_debug=True, quiet=True,
            load_as_h5=False, log=log)

        force = op2.op2_results.force
        stress = op2.op2_results.stress
        #strain = op2.op2_results.strain

        isubcase = 1
        rod_force = force.crod_force[isubcase]
        assert rod_force.nelements == 2, rod_force.nelements
        assert rod_force.data.shape == (1, 2, 2), rod_force.data.shape

        rod_stress = stress.crod_stress[isubcase]
        assert rod_stress.nelements == 2, rod_stress.nelements
        assert rod_stress.data.shape == (1, 2, 4), rod_stress.data.shape

        cbar_force = force.cbar_force[isubcase]
        assert cbar_force.nelements == 1, cbar_force.nelements
        assert cbar_force.data.shape == (1, 1, 8), cbar_force.data.shape

        cbar_stress = stress.cbar_stress[isubcase]
        assert cbar_stress.nelements == 1, cbar_stress.nelements
        assert cbar_stress.data.shape == (1, 1, 15), cbar_stress.data.shape

        cbeam_force = force.cbeam_force[isubcase]
        assert cbeam_force.nelements == 1, cbeam_force.nelements
        assert cbeam_force.data.shape == (1, 2, 8), cbeam_force.data.shape

        cbeam_stress = stress.cbeam_stress[isubcase]
        assert cbeam_stress.nelements == 1, cbeam_stress.nelements  # wrong
        assert cbeam_stress.data.shape == (1, 2, 8), cbeam_stress.data.shape

        cquad4_force = force.cquad4_force[isubcase]
        assert cquad4_force.nelements == 4, cquad4_force.nelements
        assert cquad4_force.data.shape == (1, 20, 8), cquad4_force.data.shape

        cquad4_stress = stress.cquad4_stress[isubcase]
        assert cquad4_stress.nelements == 2, cquad4_stress.nelements
        assert cquad4_stress.data.shape == (1, 20, 8), cquad4_stress.data.shape
        assert cquad4_stress.is_fiber_distance, cquad4_stress
        assert cquad4_stress.is_von_mises, cquad4_stress

        ctria3_force = force.ctria3_force[isubcase]
        assert ctria3_force.nelements == 8, ctria3_force.nelements
        assert ctria3_force.data.shape == (1, 8, 8), ctria3_force.data.shape

        ctria3_stress = stress.ctria3_stress[isubcase]
        assert ctria3_stress.nelements == 4, ctria3_stress.nelements
        assert ctria3_stress.data.shape == (1, 8, 8), ctria3_stress.data.shape
        assert ctria3_stress.is_fiber_distance, ctria3_stress
        assert ctria3_stress.is_von_mises, ctria3_stress

        ctetra_stress = stress.ctetra_stress[isubcase]
        assert ctetra_stress.nelements == 2, ctetra_stress.nelements
        assert ctetra_stress.data.shape == (1, 10, 10), ctetra_stress.data.shape
        assert ctetra_stress.is_von_mises, ctetra_stress

        cpenta_stress = stress.cpenta_stress[isubcase]
        assert cpenta_stress.nelements == 2, cpenta_stress.nelements
        assert cpenta_stress.data.shape == (1, 14, 10), cpenta_stress.data.shape
        assert cpenta_stress.is_von_mises, cpenta_stress

        chexa_stress = stress.chexa_stress[isubcase]
        assert chexa_stress.nelements == 1, chexa_stress.nelements
        assert chexa_stress.data.shape == (1, 9, 10), chexa_stress.data.shape
        assert chexa_stress.is_von_mises, chexa_stress

        if IS_PANDAS:
            rod_force.build_dataframe()
            rod_stress.build_dataframe()
            cbar_force.build_dataframe()
            cbar_stress.build_dataframe()
            cbeam_force.build_dataframe()
            cbeam_stress.build_dataframe()
            cquad4_force.build_dataframe()
            cquad4_stress.build_dataframe()
            ctria3_force.build_dataframe()
            ctria3_stress.build_dataframe()
            ctetra_stress.build_dataframe()
            cpenta_stress.build_dataframe()
            chexa_stress.build_dataframe()

        assert os.path.exists(debug_file), os.listdir(folder)
        os.remove(debug_file)

    def test_op2_solid_shell_bar_01_straincurvature(self):
        """tests sol_101_elements/static_solid_shell_bar_straincurve.op2"""
        log = SimpleLogger(level=LOG_LEVEL)
        folder = MODEL_PATH / 'sol_101_elements'
        # unused_bdf_filename = folder / 'static_solid_shell_bar_straincurve.bdf'
        op2_filename = folder / 'static_solid_shell_bar_straincurve.op2'
        make_geom = False
        write_bdf = False
        write_f06 = False
        debug = False
        #debug_file = 'solid_bending.debug.out'
        model = os.path.splitext(op2_filename)[0]
        debug_file = model + '.debug.out'

        if os.path.exists(debug_file):
            os.remove(debug_file)
        read_op2_geom(op2_filename, debug=False, log=log)
        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=make_geom, write_bdf=write_bdf,
            write_f06=write_f06,
            debug=debug, stop_on_failure=True, binary_debug=True, quiet=True, log=log)

        isubcase = 1
        stress = op2.op2_results.stress
        strain = op2.op2_results.strain
        ctria3_stress = stress.ctria3_stress[isubcase]
        assert ctria3_stress.nelements == 4, ctria3_stress.nelements
        assert ctria3_stress.data.shape == (1, 8, 8), ctria3_stress.data.shape
        assert ctria3_stress.is_fiber_distance, ctria3_stress
        assert ctria3_stress.is_von_mises, ctria3_stress

        cquad4_stress = stress.cquad4_stress[isubcase]
        assert cquad4_stress.nelements == 2, cquad4_stress.nelements
        assert cquad4_stress.data.shape == (1, 4, 8), cquad4_stress.data.shape
        assert cquad4_stress.is_fiber_distance, cquad4_stress
        assert cquad4_stress.is_von_mises, cquad4_stress

        ctria3_strain = strain.ctria3_strain[isubcase]
        sword = get_scode_word(ctria3_strain.s_code, ctria3_strain.stress_bits)
        assert ctria3_strain.nelements == 4, ctria3_strain.nelements
        assert ctria3_strain.data.shape == (1, 8, 8), ctria3_strain.data.shape
        assert not ctria3_strain.is_fiber_distance, '%s\n%s' % (ctria3_strain, sword)
        assert ctria3_strain.is_von_mises, '%s\n%s' % (ctria3_strain, sword)

        cquad4_strain = strain.cquad4_strain[isubcase]
        sword = get_scode_word(cquad4_strain.s_code, cquad4_strain.stress_bits)
        assert cquad4_strain.nelements == 2, cquad4_strain.nelements
        assert cquad4_strain.data.shape == (1, 4, 8), cquad4_strain.data.shape
        assert not cquad4_strain.is_fiber_distance, cquad4_strain
        assert cquad4_strain.is_von_mises, cquad4_strain

    def test_op2_solid_shell_bar_01_fiberdistance(self):
        """tests sol_101_elements/static_solid_shell_bar_fiberdist.op2"""
        log = get_logger(level=LOG_LEVEL)
        folder = MODEL_PATH / 'sol_101_elements'
        #bdf_filename = folder / 'static_solid_shell_bar_fiberdist.bdf'
        op2_filename = folder / 'static_solid_shell_bar_fiberdist.op2'
        make_geom = False
        write_bdf = False
        write_f06 = False
        debug = False
        #debug_file = 'solid_bending.debug.out'
        model = os.path.splitext(op2_filename)[0]
        debug_file = model + '.debug.out'

        if os.path.exists(debug_file):
            os.remove(debug_file)
        read_op2_geom(op2_filename, debug=False, log=log)
        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=make_geom, write_bdf=write_bdf,
            write_f06=write_f06,
            debug=debug, stop_on_failure=True, binary_debug=True, quiet=True, log=log)

        isubcase = 1
        stress = op2.op2_results.stress
        strain = op2.op2_results.strain
        ctria3_stress = stress.ctria3_stress[isubcase]
        assert ctria3_stress.nelements == 4, ctria3_stress.nelements
        assert ctria3_stress.data.shape == (1, 8, 8), ctria3_stress.data.shape
        assert ctria3_stress.is_fiber_distance, ctria3_stress
        assert ctria3_stress.is_von_mises, ctria3_stress

        cquad4_stress = stress.cquad4_stress[isubcase]
        assert cquad4_stress.nelements == 2, cquad4_stress.nelements
        assert cquad4_stress.data.shape == (1, 4, 8), cquad4_stress.data.shape
        assert cquad4_stress.is_fiber_distance, cquad4_stress
        assert cquad4_stress.is_von_mises, cquad4_stress

        ctria3_strain = strain.ctria3_strain[isubcase]
        assert ctria3_strain.nelements == 4, ctria3_strain.nelements
        assert ctria3_strain.data.shape == (1, 8, 8), ctria3_strain.data.shape
        assert ctria3_strain.is_fiber_distance, ctria3_strain
        assert ctria3_strain.is_von_mises, ctria3_strain

        cquad4_strain = strain.cquad4_strain[isubcase]
        sword = get_scode_word(cquad4_strain.s_code, cquad4_strain.stress_bits)
        assert cquad4_strain.nelements == 2, cquad4_strain.nelements
        assert cquad4_strain.data.shape == (1, 4, 8), '%s\n%s' % (cquad4_strain.data.shape, sword)
        assert cquad4_strain.is_fiber_distance, '%s\n%s' % (cquad4_strain, sword)
        assert cquad4_strain.is_von_mises, '%s\n%s' % (cquad4_strain, sword)

    def test_op2_solid_shell_bar_01_straincurvature_shear(self):
        """tests sol_101_elements/static_solid_shell_bar_straincurve_shear.op2"""
        log = get_logger(level=LOG_LEVEL)
        folder = MODEL_PATH / 'sol_101_elements'
        #bdf_filename = folder / 'static_solid_shell_bar_straincurve_shear.bdf'
        op2_filename = folder / 'static_solid_shell_bar_straincurve_shear.op2'
        make_geom = False
        write_bdf = False
        write_f06 = False
        debug = False
        #debug_file = 'solid_bending.debug.out'
        model = os.path.splitext(op2_filename)[0]
        debug_file = model + '.debug.out'

        if os.path.exists(debug_file):
            os.remove(debug_file)
        read_op2_geom(op2_filename, debug=False, log=log)
        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=make_geom, write_bdf=write_bdf,
            write_f06=write_f06,
            debug=debug, stop_on_failure=True, binary_debug=True, quiet=True, log=log)

        isubcase = 1
        stress = op2.op2_results.stress
        strain = op2.op2_results.strain
        ctria3_stress = stress.ctria3_stress[isubcase]
        assert ctria3_stress.nelements == 4, ctria3_stress.nelements
        assert ctria3_stress.data.shape == (1, 8, 8), ctria3_stress.data.shape
        assert ctria3_stress.is_fiber_distance, ctria3_stress
        assert not ctria3_stress.is_von_mises, ctria3_stress

        cquad4_stress = stress.cquad4_stress[isubcase]
        assert cquad4_stress.nelements == 2, cquad4_stress.nelements
        assert cquad4_stress.data.shape == (1, 4, 8), cquad4_stress.data.shape
        assert cquad4_stress.is_fiber_distance, cquad4_stress
        assert not cquad4_stress.is_von_mises, cquad4_stress

        ctria3_strain = strain.ctria3_strain[isubcase]
        assert ctria3_strain.nelements == 4, ctria3_strain.nelements
        assert ctria3_strain.data.shape == (1, 8, 8), ctria3_strain.data.shape
        assert not ctria3_strain.is_fiber_distance, ctria3_strain
        assert not ctria3_strain.is_von_mises, ctria3_strain

        cquad4_strain = strain.cquad4_strain[isubcase]
        assert cquad4_strain.nelements == 2, cquad4_strain.nelements
        assert cquad4_strain.data.shape == (1, 4, 8), cquad4_strain.data.shape
        assert not cquad4_strain.is_fiber_distance, cquad4_strain
        assert not cquad4_strain.is_von_mises, cquad4_strain

    def test_op2_solid_shell_bar_01_fiberdistance_shear(self):
        """tests sol_101_elements/static_solid_shell_bar_fiberdist_shear.op2"""
        log = get_logger(level=LOG_LEVEL)
        folder = MODEL_PATH / 'sol_101_elements'
        #bdf_filename = folder / 'static_solid_shell_bar_fiberdist_shear.bdf'
        op2_filename = folder / 'static_solid_shell_bar_fiberdist_shear.op2'
        make_geom = False
        write_bdf = False
        write_f06 = False
        debug = False
        #debug_file = 'solid_bending.debug.out'
        model = os.path.splitext(op2_filename)[0]
        debug_file = model + '.debug.out'

        if os.path.exists(debug_file):
            os.remove(debug_file)
        read_op2_geom(op2_filename, debug=False, log=log)
        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=make_geom, write_bdf=write_bdf,
            write_f06=write_f06,
            debug=debug, stop_on_failure=True, binary_debug=True, quiet=True, log=log)

        isubcase = 1
        stress = op2.op2_results.stress
        strain = op2.op2_results.strain
        ctria3_stress = stress.ctria3_stress[isubcase]
        assert ctria3_stress.nelements == 4, ctria3_stress.nelements
        assert ctria3_stress.data.shape == (1, 8, 8), ctria3_stress.data.shape
        assert ctria3_stress.is_fiber_distance, ctria3_stress
        assert ctria3_stress.is_von_mises is False, ctria3_stress

        cquad4_stress = stress.cquad4_stress[isubcase]
        assert cquad4_stress.nelements == 2, cquad4_stress.nelements
        assert cquad4_stress.data.shape == (1, 4, 8), cquad4_stress.data.shape
        assert cquad4_stress.is_fiber_distance, cquad4_stress
        assert cquad4_stress.is_von_mises is False, cquad4_stress

        ctria3_strain = strain.ctria3_strain[isubcase]
        assert ctria3_strain.nelements == 4, ctria3_strain.nelements
        assert ctria3_strain.data.shape == (1, 8, 8), ctria3_strain.data.shape
        assert ctria3_strain.is_fiber_distance, ctria3_strain
        assert ctria3_strain.is_von_mises is False, ctria3_strain

        cquad4_strain = strain.cquad4_strain[isubcase]
        assert cquad4_strain.nelements == 2, cquad4_strain.nelements
        assert cquad4_strain.data.shape == (1, 4, 8), cquad4_strain.data.shape
        assert cquad4_strain.is_fiber_distance, cquad4_strain
        assert cquad4_strain.is_von_mises is False, cquad4_strain

    def test_op2_solid_shell_bar_mode(self):
        """tests sol_101_elements/mode_solid_shell_bar.op2"""
        log = get_logger(level=LOG_LEVEL)
        folder = MODEL_PATH / 'sol_101_elements'
        op2_filename = folder / 'mode_solid_shell_bar.op2'
        make_geom = False
        write_bdf = False
        write_f06 = True
        debug = False
        #debug_file = 'solid_bending.debug.out'
        model = os.path.splitext(op2_filename)[0]
        debug_file = model + '.debug.out'

        if os.path.exists(debug_file):
            os.remove(debug_file)
        read_op2_geom(op2_filename, debug=False, log=log)
        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=make_geom, write_bdf=write_bdf,
            write_f06=write_f06,
            debug=debug, stop_on_failure=True, binary_debug=True, quiet=True, log=log)

        stress = op2.op2_results.stress
        force = op2.op2_results.force
        isubcase = 1
        rod_force = force.crod_force[isubcase]
        assert rod_force.nelements == 2, rod_force.nelements
        assert rod_force.data.shape == (3, 2, 2), rod_force.data.shape

        rod_stress = stress.crod_stress[isubcase]
        assert rod_stress.nelements == 2, rod_stress.nelements
        assert rod_stress.data.shape == (3, 2, 4), rod_stress.data.shape

        cbar_force = force.cbar_force[isubcase]
        str(cbar_force.data_frame)
        assert cbar_force.nelements == 1, cbar_force.nelements
        assert cbar_force.data.shape == (3, 1, 8), cbar_force.data.shape

        cbar_stress = stress.cbar_stress[isubcase]
        assert cbar_stress.nelements == 1, cbar_stress.nelements
        assert cbar_stress.data.shape == (3, 1, 15), cbar_stress.data.shape

        cbeam_stress = stress.cbeam_stress[isubcase]
        assert cbeam_stress.nelements == 1, cbeam_stress.nelements
        assert cbeam_stress.data.shape == (3, 2, 8), cbeam_stress.data.shape

        cquad4_stress = stress.cquad4_stress[isubcase]
        assert cquad4_stress.nelements == 2, cquad4_stress.nelements
        assert cquad4_stress.data.shape == (3, 20, 8), cquad4_stress.data.shape

        ctria3_stress = stress.ctria3_stress[isubcase]
        assert ctria3_stress.nelements == 4, ctria3_stress.nelements
        assert ctria3_stress.data.shape == (3, 8, 8), ctria3_stress.data.shape

        ctetra_stress = stress.ctetra_stress[isubcase]
        assert ctetra_stress.nelements == 2, ctetra_stress.nelements
        assert ctetra_stress.data.shape == (3, 10, 10), ctetra_stress.data.shape

        cpenta_stress = stress.cpenta_stress[isubcase]
        assert cpenta_stress.nelements == 2, cpenta_stress.nelements
        assert cpenta_stress.data.shape == (3, 14, 10), cpenta_stress.data.shape

        chexa_stress = stress.chexa_stress[isubcase]
        assert chexa_stress.nelements == 1, chexa_stress.nelements
        assert chexa_stress.data.shape == (3, 9, 10), chexa_stress.data.shape

        if IS_PANDAS:
            cbar_force.build_dataframe()
        assert os.path.exists(debug_file), os.listdir(folder)
        os.remove(debug_file)

    def test_op2_solid_shell_bar_buckling(self):
        """tests sol_101_elements/buckling_solid_shell_bar.op2"""
        log = get_logger(level=LOG_LEVEL)
        folder = MODEL_PATH / 'sol_101_elements'
        op2_filename = folder / 'buckling_solid_shell_bar.op2'
        make_geom = False
        write_bdf = False
        write_f06 = True
        debug = False
        #debug_file = 'solid_bending.debug.out'
        model = os.path.splitext(op2_filename)[0]
        debug_file = model + '.debug.out'

        if os.path.exists(debug_file):
            os.remove(debug_file)
        read_op2_geom(op2_filename, debug=False, log=log)
        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=make_geom, write_bdf=write_bdf,
            write_f06=write_f06,
            debug=debug, stop_on_failure=True, binary_debug=True, quiet=True, log=log)

        isubcases = [(1, 1, 1, 0, 0, '', ''), (1, 8, 1, 0, 0, '', '')]
        isubcase = isubcases[1]

        force = op2.op2_results.force
        stress = op2.op2_results.stress

        try:
            rod_force = force.crod_force[isubcase]
        except KeyError:
            msg = 'isubcase=%s was not found\nkeys=%s' % (isubcase, force.crod_force.keys())
            raise KeyError(msg)
        assert rod_force.nelements == 2, rod_force.nelements
        assert rod_force.data.shape == (4, 2, 2), rod_force.data.shape

        rod_stress = stress.crod_stress[isubcase]
        assert rod_stress.nelements == 2, rod_stress.nelements
        assert rod_stress.data.shape == (4, 2, 4), rod_stress.data.shape

        cbar_force = force.cbar_force[isubcase]
        assert cbar_force.nelements == 1, cbar_force.nelements
        assert cbar_force.data.shape == (4, 1, 8), cbar_force.data.shape

        cbar_stress = stress.cbar_stress[isubcase]
        assert cbar_stress.nelements == 1, cbar_stress.nelements
        assert cbar_stress.data.shape == (4, 1, 15), cbar_stress.data.shape

        cbeam_stress = stress.cbeam_stress[isubcase]
        assert cbeam_stress.nelements == 1, cbeam_stress.nelements
        assert cbeam_stress.data.shape == (4, 2, 8), cbeam_stress.data.shape

        cquad4_stress = stress.cquad4_stress[isubcase]
        assert cquad4_stress.nelements == 2, cquad4_stress.nelements
        assert cquad4_stress.data.shape == (4, 20, 8), cquad4_stress.data.shape

        ctria3_stress = stress.ctria3_stress[isubcase]
        assert ctria3_stress.nelements == 4, ctria3_stress.nelements
        assert ctria3_stress.data.shape == (4, 8, 8), ctria3_stress.data.shape

        ctetra_stress = stress.ctetra_stress[isubcase]
        assert ctetra_stress.nelements == 2, ctetra_stress.nelements
        assert ctetra_stress.data.shape == (4, 10, 10), ctetra_stress.data.shape

        cpenta_stress = stress.cpenta_stress[isubcase]
        assert cpenta_stress.nelements == 2, cpenta_stress.nelements
        assert cpenta_stress.data.shape == (4, 14, 10), cpenta_stress.data.shape

        chexa_stress = stress.chexa_stress[isubcase]
        assert chexa_stress.nelements == 1, chexa_stress.nelements
        assert chexa_stress.data.shape == (4, 9, 10), chexa_stress.data.shape

        if IS_PANDAS:
            cbar_force.build_dataframe()
            str(cbar_force.data_frame)

        assert os.path.exists(debug_file), os.listdir(folder)
        os.remove(debug_file)

    def test_op2_solid_shell_bar_freq(self):
        """tests sol_101_elements/freq_solid_shell_bar.op2"""
        log = get_logger(level=LOG_LEVEL)
        folder = MODEL_PATH / 'sol_101_elements'
        op2_filename = folder / 'freq_solid_shell_bar.op2'
        make_geom = False
        write_bdf = False
        write_f06 = True
        debug = False
        #debug_file = 'solid_bending.debug.out'
        model = os.path.splitext(op2_filename)[0]
        debug_file = model + '.debug.out'

        if os.path.exists(debug_file):
            os.remove(debug_file)
        read_op2(op2_filename, debug=False, log=log)
        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=make_geom, write_bdf=write_bdf,
            write_f06=write_f06,
            debug=debug, stop_on_failure=True, binary_debug=True, quiet=True, log=log)
        isubcase = 1

        force = op2.op2_results.force
        stress = op2.op2_results.stress

        # rod_force = op2.crod_force[isubcase]
        # assert rod_force.nelements == 2, rod_force.nelements
        # assert rod_force.data.shape == (7, 2, 2), rod_force.data.shape

        # isubcases = [(1, 1, 1, 0, 'DEFAULT'), (1, 8, 1, 0, 'DEFAULT')]
        # isubcase = isubcases[1]

        rod_force = force.crod_force[isubcase]
        assert rod_force.nelements == 2, rod_force.nelements
        assert rod_force.data.shape == (7, 2, 2), rod_force.data.shape

        #if op2.is_nx:
            #return
        rod_stress = stress.crod_stress[isubcase]
        assert rod_stress.nelements == 2, rod_stress.nelements
        assert rod_stress.data.shape == (7, 2, 2), rod_stress.data.shape

        cbar_force = force.cbar_force[isubcase]
        assert cbar_force.nelements == 1, cbar_force.nelements
        assert cbar_force.data.shape == (7, 1, 8), cbar_force.data.shape

        cbar_stress = stress.cbar_stress[isubcase]
        assert cbar_stress.nelements == 1, cbar_stress.nelements
        assert cbar_stress.data.shape == (7, 1, 9), cbar_stress.data.shape

        #print(stress.cbeam_stress.keys())
        #cbeam_stress = op2.cbeam_stress[isubcase]
        #assert cbeam_stress.nelements == 2, cbeam_stress.nelements
        #assert cbeam_stress.data.shape == (7, 2, 8), cbeam_stress.data.shape

        cquad4_stress = stress.cquad4_stress[isubcase]
        assert cquad4_stress.data.shape == (7, 40, 3), cquad4_stress.data.shape
        assert cquad4_stress.nelements == 4, cquad4_stress.nelements  # unique elements

        #print(stress.ctria3_stress.keys())
        ctria3_stress = stress.ctria3_stress[isubcase]
        assert ctria3_stress.data.shape == (7, 16, 3), ctria3_stress.data.shape
        assert ctria3_stress.nelements == 8, ctria3_stress.nelements  # TODO: wrong

        ctetra_stress = stress.ctetra_stress[isubcase]
        assert ctetra_stress.nelements == 2, ctetra_stress.nelements
        assert ctetra_stress.data.shape == (7, 10, 6), ctetra_stress.data.shape

        cpenta_stress = stress.cpenta_stress[isubcase]
        assert cpenta_stress.nelements == 2, cpenta_stress.nelements
        assert cpenta_stress.data.shape == (7, 14, 6), cpenta_stress.data.shape

        chexa_stress = stress.chexa_stress[isubcase]
        assert chexa_stress.nelements == 1, chexa_stress.nelements
        assert chexa_stress.data.shape == (7, 9, 6), chexa_stress.data.shape

        grid_point_forces = op2.grid_point_forces[isubcase]
        #print(grid_point_forces._ntotals)
        assert grid_point_forces.ntotal == 106, grid_point_forces.ntotal
        assert grid_point_forces.data.shape == (7, 106, 6), grid_point_forces.data.shape

        if IS_PANDAS:
            rod_force.build_dataframe()
            rod_stress.build_dataframe()
            cbar_force.build_dataframe()
            cbar_stress.build_dataframe()
            #cquad4_stress.build_dataframe()
            ctria3_stress.build_dataframe()
            ctetra_stress.build_dataframe()
            cpenta_stress.build_dataframe()
            chexa_stress.build_dataframe()
            grid_point_forces.build_dataframe()

        assert os.path.exists(debug_file), os.listdir(folder)
        os.remove(debug_file)

    @unittest.skipIf(not IS_PANDAS, 'requires pandas')
    def test_op2_solid_shell_bar_transient_dataframe(self):
        """checks the transient plate dataframe index lines up with the data; see #845"""
        log = get_logger(level='warning')
        op2_filename = MODEL_PATH / 'sol_101_elements' / 'transient_solid_shell_bar.op2'
        op2 = read_op2(op2_filename, build_dataframe=True, debug=None, log=log)
        stress = op2.op2_results.stress
        for res_dict in [stress.cquad4_stress, stress.ctria3_stress]:
            res = res_dict[1]
            data_frame = res.data_frame
            headers = res.get_headers()
            ntimes, nrows, nheaders = res.data.shape
            assert data_frame.shape == (nrows * nheaders, ntimes), data_frame.shape
            assert data_frame.index.is_unique

            eids = data_frame.index.get_level_values('ElementID').to_numpy()
            items = data_frame.index.get_level_values('Item').to_numpy()
            assert np.array_equal(eids, np.repeat(res.element_node[:, 0], nheaders))
            assert np.array_equal(items, np.tile(headers, nrows))

            # bottom layer of the last element
            irow = nrows - 1
            eid, nid = res.element_node[irow, :]
            nid = 'CEN' if nid == 0 else nid
            location = 'Bottom' if res.is_fiber_distance else 'Curvature'
            for iheader, header in enumerate(headers):
                values = data_frame.loc[(eid, nid, location, header)].to_numpy()
                assert np.array_equal(values, res.data[:, irow, iheader]), (eid, header)

    def test_op2_solid_shell_bar_transient(self):
        """
        MSC 2005r2 Tables : GEOM1, GEOM2, GEOM3, GEOM4, EPT, MPTS, DYNAMICS, DIT
                            OQG1, OUGV1, OGPFB1, OEF1X, OES1X1, OSTR1X, OPG1
        NX 10 Tables : PVT0, CASECC, GEOM1S, GEOM2S, GEOM3S, GEOM4S, EPTS, MPTS,
                       DYNAMICS, BGPDTS, EQEXINS, DIT,
                       OQG1, OUGV1, OGPFB1, OEF1X, OES1X1, OSTR1X, OPG1
        """
        log = get_logger(level=LOG_LEVEL)
        folder = MODEL_PATH / 'sol_101_elements'
        op2_filename = folder / 'transient_solid_shell_bar.op2'
        make_geom = False
        write_bdf = False
        write_f06 = True
        debug = False
        #debug_file = 'solid_bending.debug.out'
        model = os.path.splitext(op2_filename)[0]
        debug_file = model + '.debug.out'

        if os.path.exists(debug_file):
            os.remove(debug_file)

        op2 = OP2()
        #result_set = op2._result_set
        assert op2._results.is_not_saved('stress.ctetra_stress') is False

        read_op2(op2_filename, debug=debug, log=log)

        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=make_geom, write_bdf=write_bdf,
            write_f06=write_f06,
            debug=debug, stop_on_failure=True, binary_debug=True, quiet=True,
            build_pandas=True, log=log)
        isubcase = 1

        # rod_force = op2.crod_force[isubcase]
        # assert rod_force.nelements == 2, rod_force.nelements
        # assert rod_force.data.shape == (7, 2, 2), rod_force.data.shape

        # isubcases = [(1, 1, 1, 0, 'DEFAULT'), (1, 8, 1, 0, 'DEFAULT')]
        # isubcase = isubcases[1]

        force = op2.op2_results.force
        stress = op2.op2_results.stress
        #strain = op2.op2_results.strain

        rod_force = force.crod_force[isubcase]
        assert rod_force.nelements == 2, rod_force.nelements
        assert rod_force.data.shape == (21, 2, 2), rod_force.data.shape

        rod_stress = stress.crod_stress[isubcase]
        assert rod_stress.nelements == 2, rod_stress.nelements
        assert rod_stress.data.shape == (21, 2, 4), rod_stress.data.shape

        cbar_force = force.cbar_force[isubcase]
        assert cbar_force.nelements == 1, cbar_force.nelements
        assert cbar_force.data.shape == (21, 1, 8), cbar_force.data.shape

        cbar_stress = stress.cbar_stress[isubcase]
        assert cbar_stress.nelements == 1, cbar_stress.nelements
        assert cbar_stress.data.shape == (21, 1, 15), cbar_stress.data.shape

        #print(op2.cbeam_stress.keys())
        # cbeam_stress = op2.cbeam_stress[isubcase]
        # assert cbeam_stress.nelements == 11, cbeam_stress.nelements  # TODO: wrong
        # assert cbeam_stress.data.shape == (7, 11, 8), cbeam_stress.data.shape

        cquad4_stress = stress.cquad4_stress[isubcase]
        assert cquad4_stress.nelements == 4, cquad4_stress.nelements
        assert cquad4_stress.data.shape == (21, 40, 8), cquad4_stress.data.shape

        #print(op2.ctria3_stress.keys())
        ctria3_stress = stress.ctria3_stress[isubcase]
        assert ctria3_stress.nelements == 8, ctria3_stress.nelements
        assert ctria3_stress.data.shape == (21, 16, 8), ctria3_stress.data.shape

        assert len(stress.ctetra_stress) == 1, stress.ctetra_stress
        ctetra_stress = stress.ctetra_stress[isubcase]
        assert ctetra_stress.nelements == 2, ctetra_stress.nelements
        assert ctetra_stress.data.shape == (21, 10, 10), ctetra_stress.data.shape

        cpenta_stress = stress.cpenta_stress[isubcase]
        assert cpenta_stress.nelements == 2, cpenta_stress.nelements
        assert cpenta_stress.data.shape == (21, 14, 10), cpenta_stress.data.shape

        chexa_stress = stress.chexa_stress[isubcase]
        assert chexa_stress.nelements == 1, chexa_stress.nelements
        assert chexa_stress.data.shape == (21, 9, 10), chexa_stress.data.shape

        grid_point_forces = op2.grid_point_forces[isubcase]
        #print(grid_point_forces._ntotals)
        assert grid_point_forces.ntotal == 130, grid_point_forces.ntotal
        assert grid_point_forces.data.shape == (21, 130, 6), grid_point_forces.data.shape

        if IS_PANDAS:
            rod_force.build_dataframe()
            rod_stress.build_dataframe()
            cbar_force.build_dataframe()
            cbar_stress.build_dataframe()
            #cquad4_stress.build_dataframe()
            ctria3_stress.build_dataframe()
            ctetra_stress.build_dataframe()
            cpenta_stress.build_dataframe()
            chexa_stress.build_dataframe()
            grid_point_forces.build_dataframe()

        assert os.path.exists(debug_file), os.listdir(folder)
        os.remove(debug_file)

    def test_op2_plate_py_01(self):
        """tests plate_py/plate_py.op2"""
        make_geom = False
        write_bdf = False
        write_f06 = False
        log = get_logger(level=LOG_LEVEL)
        op2_filename = MODEL_PATH / 'plate_py' / 'plate_py.op2'

        argv = ['test_op2', str(op2_filename), '-tgc', '--quiet', '--safe']
        test_op2(argv, show_args=False)

        read_op2(op2_filename, log=log)
        run_op2(op2_filename, make_geom=make_geom, write_bdf=write_bdf,
                write_f06=write_f06,
                log=log, stop_on_failure=True, quiet=True)

        make_geom = False
        write_bdf = False
        write_f06 = True
        run_op2(op2_filename, make_geom=make_geom, write_bdf=write_bdf,
                write_f06=write_f06,
                log=log, stop_on_failure=True, quiet=True)

    def test_op2_good_sine_01(self):
        """tests freq_sine/good_sine.op2"""
        op2_filename = MODEL_PATH / 'freq_sine' / 'good_sine.op2'
        make_geom = False
        write_bdf = False
        write_f06 = False
        log = get_logger(level=LOG_LEVEL)
        read_op2(op2_filename, log=log)
        build_pandas = False  # IS_TRANSIENT_PANDAS
        op2i, unused_is_passed = run_op2(
            op2_filename, make_geom=make_geom, write_bdf=write_bdf,
            write_f06=write_f06,
            log=log, stop_on_failure=True,
            quiet=True, build_pandas=build_pandas)

        nids = [5]
        isubcase = 103
        try:
            acc = op2i.accelerations[isubcase]
        except KeyError:
            raise KeyError('getting accelerations; isubcase=%s; keys=%s' % (
                isubcase, op2i.accelerations.keys()))

        with self.assertRaises(AssertionError):
            # no index 0; fortran 1-based
            acc.extract_xyplot(nids, 0, 'real')

        # if IS_PANDAS:
        #     acc.build_dataframe()
        unused_accx = acc.extract_xyplot(nids, 1, 'real')
        unused_accxi = acc.extract_xyplot(nids, 1, 'imag')
        # print(accx)
        # print(accxi)
        # make_geom = False
        # write_bdf = False
        # write_f06 = True
        # run_op2(op2file, make_geom=make_geom, write_bdf=write_bdf,
        #         write_f06=write_f06,
        #         debug=debug, stopOnFailure=True)

    def test_op2_good_sine_02(self):
        """tests freq_sine/good_sine.op2"""
        bdf_filename = MODEL_PATH / 'freq_sine' / 'good_sine.dat'
        op2_filename = MODEL_PATH / 'freq_sine' / 'good_sine.op2'
        #make_geom = False
        #write_bdf = False
        #write_f06 = True
        log = get_logger(level=LOG_LEVEL)
        bdf = BDF(log=log)
        bdf.read_bdf(bdf_filename)

        debug = False
        debug_file = 'debug.out'

        read_op2(op2_filename, log=log)
        op2 = OP2(debug=debug, debug_file=debug_file)
        op2.read_op2(op2_filename)
        assert os.path.exists(debug_file), os.listdir('.')

        _verify_ids(bdf, op2, isubcase=1)
        os.remove(debug_file)

    def test_op2_bcell_01(self):
        """tests other/bcell9p0.op2"""
        bdf_filename = MODEL_PATH / 'other' / 'bcell9p0.bdf'
        op2_filename = MODEL_PATH / 'other' / 'bcell9p0.op2'
        #make_geom = False
        #write_bdf = False
        #write_f06 = True
        log = get_logger(level=LOG_LEVEL)
        bdf = BDF(log=log)
        bdf._add_disabled_cards()
        bdf.read_bdf(bdf_filename, xref=False)

        debug = False
        debug_file = 'debug.out'
        read_op2(op2_filename, debug=False, log=log)
        op2 = OP2(debug=debug, debug_file=debug_file, log=log)
        op2.read_op2(op2_filename)
        assert os.path.exists(debug_file), os.listdir('.')
        os.remove(debug_file)

        _verify_ids(bdf, op2, isubcase=1)

        msg = ''
        #op2.subcase_key = {1: [1], 2: [2], 3: [3], 4: [4], 5: [5], 6: [6], 7: [7], 8: [8], 9: [9], 10: [10], 11: [11], 12: [12], 13: [13], 14: [14], 15: [15], 16: [16], 17: [17], 18: [18], 19: [19], 20: [20], 21: [21], 22: [22], 23: [23], 24: [24], 25: [25], 26: [26], 27: [27], 28: [28], 29: [29], 30: [30], 31: [31], 32: [32], 33: [33], 34: [34], 35: [35], 36: [36], 37: [37], 38: [38], 39: [39], 40: [40], 41: [41], 42: [42], 43: [43], 44: [44], 45: [45], 46: [46], 47: [47], 48: [48], 49: [49], 50: [50], 51: [51], 52: [52], 53: [53], 54: [54], 55: [55], 56: [56], 57: [57], 58: [58], 59: [59], 60: [60], 61: [61], 62: [62], 63: [63], 64: [64], 65: [65], 66: [66], 67: [67], 68: [68], 69: [69], 70: [70], 71: [71], 72: [72], 73: [73], 74: [74], 75: [75], 76: [76], 77: [77], 78: [78], 79: [79], 80: [80], 81: [81], 82: [82], 83: [83], 84: [84], 85: [85], 86: [86], 87: [87], 88: [88], 89: [89], 90: [90], 91: [91], 92: [92], 93: [93], 94: [94], 95: [95], 96: [96], 97: [97], 98: [98], 99: [99], 100: [100], 101: [101], 102: [102], 103: [103], 104: [104], 105: [105], 106: [106], 107: [107], 108: [108], 109: [109], 110: [110], 111: [111], 112: [112], 113: [113], 114: [114], 115: [115], 116: [116], 117: [117], 118: [118], 119: [119], 120: [120]}
        for isubcase, keys in sorted(op2.subcase_key.items()):
            if len(keys) != 1:
                msg += 'isubcase=%s keys=%s len(keys) != 1\n' % (isubcase, keys)
                if len(keys) == 0:
                    continue
            if isubcase != keys[0]:
                msg += 'isubcase=%s != key0=%s keys=%s\n' % (isubcase, keys[0], keys)
        if msg:
            assert msg == '', msg
        op2.write_f06('junk.f06', quiet=True)
        os.remove('junk.f06')

    def test_cbar_orientation(self):
        """tests cbar_orientation.op2"""
        bdf_filename = MODEL_PATH / 'unit' / 'bars' / 'cbar_orientation.bdf'
        op2_filename = MODEL_PATH / 'unit' / 'bars' / 'cbar_orientation.op2'
        make_geom = True
        write_bdf = True
        write_f06 = True
        log = get_logger(level=LOG_LEVEL)
        #debug_file = 'solid_bending.debug.out'
        model = os.path.splitext(op2_filename)[0]
        debug_file = model + '.debug.out'

        fem1, unused_fem2, diff_cards = self.run_bdf(
            '', bdf_filename,
            run_skin_solids=False, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        model = read_bdf(bdf_filename, debug=False, log=log)
        save_load_deck(model)

        if os.path.exists(debug_file):
            os.remove(debug_file)
        read_op2(op2_filename, log=log)

        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=make_geom,
            write_bdf=write_bdf, read_bdf=True,
            write_f06=write_f06, write_op2=True, write_hdf5=True,
            is_mag_phase=False, is_sort2=False, is_nx=None, delete_f06=False,
            build_pandas=False, subcases=None, exclude_results=None, short_stats=False,
            compare=True, debug=False, log=log, binary_debug=True,
            quiet=True, stop_on_failure=True, dev=False, xref_safe=False,
            post=None, load_as_h5=True)
        #compare_elements(fem1, op2)

        assert os.path.exists(debug_file), os.listdir(os.path.dirname(op2_filename))
        os.remove(debug_file)

    def test_op2_cbush_01(self):
        """tests cbush/cbush.op2"""
        op2_filename = MODEL_PATH / 'unit' / 'cbush' / 'cbush.op2'
        make_geom = True
        write_bdf = True
        write_f06 = True
        log = get_logger(level=LOG_LEVEL)
        #debug_file = 'solid_bending.debug.out'
        model = os.path.splitext(op2_filename)[0]
        debug_file = model + '.debug.out'

        if os.path.exists(debug_file):
            os.remove(debug_file)
        read_op2(op2_filename, log=log)

        op2, unused_is_passed = run_op2(
            op2_filename, make_geom=make_geom,
            write_bdf=write_bdf, read_bdf=None,
            write_f06=write_f06, write_op2=True, write_hdf5=True,
            is_mag_phase=False, is_sort2=False, is_nx=None, delete_f06=True,
            build_pandas=True, subcases=None, exclude_results=None, short_stats=False,
            compare=True, debug=False, log=log, binary_debug=True,
            quiet=True, stop_on_failure=True, dev=False, xref_safe=False,
            post=None, load_as_h5=True)
        isubcase = 1
        stress = op2.op2_results.stress
        strain = op2.op2_results.strain
        force = op2.op2_results.force

        cbush_stress = stress.cbush_stress[isubcase]
        assert cbush_stress.nelements == 1, cbush_stress.nelements
        assert cbush_stress.data.shape == (1, 1, 6), cbush_stress.data.shape

        cbush_strain = strain.cbush_strain[isubcase]
        assert cbush_strain.nelements == 1, cbush_strain.nelements
        assert cbush_strain.data.shape == (1, 1, 6), cbush_strain.data.shape

        cbush_force = force.cbush_force[isubcase]
        assert cbush_force.nelements == 1, cbush_force.nelements
        assert cbush_force.data.shape == (1, 1, 6), cbush_force.data.shape
        if IS_PANDAS:
            op2.build_dataframe()

        assert os.path.exists(debug_file), os.listdir(os.path.dirname(op2_filename))
        os.remove(debug_file)

    def test_op2_cgap_01(self):
        """checks cc188b.bdf"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'other' / 'cc188b.bdf'
        op2_filename = MODEL_PATH / 'other' / 'cc188b.op2'
        unused_fem1, unused_fem2, diff_cards = self.run_bdf('', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        run_op2(op2_filename, make_geom=True, write_bdf=True, read_bdf=True,
                write_f06=True, write_op2=False,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=True, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)

        model = read_bdf(bdf_filename, debug=False, log=log)
        save_load_deck(model, run_op2_reader=False)

    def test_op2_sort2_transient_solid(self):
        """
        checks tr1091x.op2, which has the same transient CHEXA/CPENTA stress
        in SORT1 (OES1) and SORT2 (OES2)

        Tests:
         - the SORT2 element_node, element_cid, times, and data
           exactly match the SORT1 result (no tolerance)
        """
        log = get_logger(level=LOG_LEVEL)
        op2_filename = MODEL_PATH / 'other' / 'tr1091x.op2'
        model = read_op2(op2_filename, log=log)
        stress = model.op2_results.stress
        for res_dict in [stress.chexa_stress, stress.cpenta_stress]:
            sort1 = {key[1:]: res for key, res in res_dict.items() if key[2] == 1}
            sort2 = {key[1:]: res for key, res in res_dict.items() if key[2] == 2}
            assert len(sort1) == 1 and len(sort2) == 1, list(res_dict)
            res1 = list(sort1.values())[0]
            res2 = list(sort2.values())[0]
            assert res2.data_code['sort_method'] == 2
            assert np.array_equal(res1._times, res2._times)
            assert np.array_equal(res1.element_cid, res2.element_cid)
            assert np.array_equal(res1.element_node, res2.element_node)
            assert np.array_equal(res1.data, res2.data)

    def test_bdf_op2_cbush_nonlinear(self):
        """checks tr1091x.bdf, which tests RealBendForceArray"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = OP2_TEST_PATH / 'cbush_nonlinear' / 'cbush_106_large_disp.bdf'
        op2_filename = OP2_TEST_PATH / 'cbush_nonlinear' / 'cbush_106_large_disp.op2'

        unused_fem1, unused_fem2, diff_cards = self.run_bdf(
            '', bdf_filename, log=log)
        diff_cards2 = list(set(diff_cards))
        diff_cards2.sort()
        assert len(diff_cards2) == 0, diff_cards2

        model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
        model.safe_cross_reference()

        save_load_deck(model, run_test_bdf=False)

        log = get_logger(level=LOG_LEVEL)
        run_op2(op2_filename, make_geom=True, write_bdf=True, read_bdf=True,
                write_f06=True, write_op2=True,
                is_mag_phase=False,
                is_sort2=False, is_nx=None, delete_f06=True,
                subcases=None, exclude_results=None, short_stats=False,
                compare=False, debug=False, binary_debug=True,
                quiet=True,
                stop_on_failure=True, dev=False,
                build_pandas=True, log=log)

    def test_set_times_01(self):
        """specify the modes to extract"""
        log = get_logger(level=LOG_LEVEL)
        model = OP2(debug=False, log=log, debug_file=None, mode='msc')

        # subcase : times
        times = {1: [2, 3]}
        model.set_transient_times(times)
        op2_filename = MODEL_PATH / 'sol_101_elements' / 'mode_solid_shell_bar.op2'
        model.read_op2(op2_filename, combine=True, build_dataframe=False,
                       skip_undefined_matrices=False,
                       encoding=None)
        isubcase = 1
        #print(model.get_op2_stats(short=False))
        eigenvector = model.eigenvectors[isubcase]
        #print(eigenvector)
        assert len(eigenvector.modes) == 2, eigenvector.modes

    def test_op2_sol144_aero_tables_first(self):
        """builds the SOL 144 aero tables in memory, writes them and reads them back

        The aero readers parse their own table 3; they used to need a data_code
        left over from an earlier result table and raised
        AttributeError: 'OP2' object has no attribute 'data_code'.
        NX SOL 144 runs without PARAM,GRDPNT have no OGPWG before the aero
        tables, so the model here has only the trim tables (no input files).
        A 2nd OAEROP subcase (cp, pressure x2) checks the multi-subcase records.
        Values are float32-exact, so the round trip is exact.

        Tests (atol=0):
         - OAEROP, OAEROF, OAEROTV, OAERCSHM, OAEROSCD, OAEROHMD round trip
         - every attribute of every trim object round-trips
         - (symxy, symxz) = (0, 1) and (-1, 0), like AEROS on a half/full model
         - OAEROHMD CREFC/CREFS 0/1 flags (1, 1) and (0, 1)
        """
        log = SimpleLogger(level=LOG_LEVEL)
        trim_names = ['aero_pressure', 'aero_force', 'variables',
                      'control_surface_position_hinge_moment', 'derivatives',
                      'hinge_moment_derivatives']
        # OAEROHMD CREFC/CREFS flags: (1, 1) = blank AESURF; (0, 1) = CREFC=12.7, CREFS=1.5
        for symxy, symxz, crefc_flag, crefs_flag in [(0, 1, 1, 1), (-1, 0, 0, 1)]:
            ref = _make_sol144_trim_model(symxy, symxz, crefc_flag, crefs_flag, log)
            trim_ref = ref.op2_results.trim
            with tempfile.TemporaryDirectory() as dirname:
                op2_filename_out = Path(dirname) / 'tmp_aero_tables.op2'
                ref.write_op2(op2_filename_out)
                model = read_op2(op2_filename_out, log=log)

            trim = model.op2_results.trim
            for name in trim_names:
                results_ref = getattr(trim_ref, name)
                results = getattr(trim, name)
                assert len(results) == len(results_ref), (name, list(results))
                # hinge moment derivative keys come from the OP2 subcase header
                for actual, expected in zip(results.values(), results_ref.values()):
                    assert type(actual) is type(expected), (name, type(actual))
                    attrs = vars(expected)
                    assert sorted(vars(actual)) == sorted(attrs), name
                    for attr, value in attrs.items():
                        value2 = getattr(actual, attr)
                        if isinstance(value, np.ndarray):
                            assert np.array_equal(value2, value), (name, attr, value2, value)
                        else:
                            assert value2 == value, (name, attr, value2, value)
            model.get_op2_stats(short=True)

    def test_aero_cpmopt(self):
        """test optimization with multiple GEOM1 tables and multiple CSTM tables"""
        log = get_logger(level=LOG_LEVEL)
        folder = MODEL_PATH / 'aero'
        op2_filename = folder / 'cpmopt.op2'
        bdf_filename = folder / 'cpmopt.bdf'
        #unused_op2 = read_op2_geom(op2_filename, debug=False)
        read_bdf(bdf_filename, debug=False)

        unused_op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=True, read_bdf=None, write_f06=True,
            write_op2=True, write_hdf5=False, is_mag_phase=False, is_sort2=False,
            is_nx=None, delete_f06=False, build_pandas=True, subcases=None,
            exclude_results=None, short_stats=False, compare=True, debug=False, log=log,
            binary_debug=True, quiet=True, stop_on_failure=True,
            dev=False, xref_safe=False, post=None, load_as_h5=False)

    def test_ogs(self):
        """test grid_point_stresses"""
        log = get_logger(level=LOG_LEVEL)
        op2_filename = MODEL_PATH / 'ogs' / 'ogs.op2'
        #bdf_filename = folder / 'rms_tri_oesrmx1.bdf'
        #unused_op2 = read_op2_geom(op2_filename, xref=False, log=log)

        unused_op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=False, read_bdf=None, write_f06=True,
            write_op2=False, write_hdf5=True, is_mag_phase=False, is_sort2=False,
            is_nx=None, delete_f06=False, build_pandas=True, subcases=None,
            exclude_results=None, short_stats=False, compare=True, debug=False, log=log,
            binary_debug=True, quiet=True, stop_on_failure=True,
            dev=False, xref_safe=False, post=None, load_as_h5=False)

    def test_ogs_volume_principal(self):
        """
        Tests OGS1/OGSTR1 tCode=27 (volume direct) and tCode=28 (volume principal)

        For every (OP2, use_vector) the principal record is checked against the
        direct record at each grid:
         - sorted(sa, sb, sc) == sorted(eig(T)); rtol=1e-5 of max|T|
         - T @ L[:, j] == s_j * L[:, j], with L = [lxa..lzc].reshape(3, 3);
           atol=1e-5 of max|T|
         - mean pressure/von Mises equal the direct values; rtol=1e-4
         - vectorized and non-vectorized reads are identical
         - slice_by_node_id keeps the shape
        T uses tensor shear (engineering shear / 2 for strains).
        """
        log = get_logger(level=LOG_LEVEL)
        op2_filenames = [
            MODEL_PATH / 'ogs' / 'nx_ogstr.op2',
            MODEL_PATH / 'other' / 'gpst17.op2',
            MODEL_PATH / 'solid_bending' / 'solid_bending_ogs.op2',
        ]
        for op2_filename in op2_filenames:
            datas = []
            for use_vector in (True, False):
                model = OP2(debug=False, log=log)
                model.use_vector = use_vector
                model.read_op2(op2_filename, build_dataframe=False)
                nprincipal = 0
                for word in ('grid_point_stress', 'grid_point_strain'):
                    gp = getattr(model.op2_results, word)
                    for key, principal in gp.volume_principal.items():
                        nprincipal += 1
                        direct = gp.volume_direct[key]
                        assert np.array_equal(principal.node, direct.node)
                        datas.append(principal.data)
                        oxx, oyy, ozz, txy, tyz, txz = direct.data[0, :, :6].T
                        if word == 'grid_point_strain':
                            txy, tyz, txz = txy / 2, tyz / 2, txz / 2
                        tensor = np.array([
                            [oxx, txy, txz],
                            [txy, oyy, tyz],
                            [txz, tyz, ozz]]).transpose(2, 0, 1)
                        scale = np.abs(tensor).max()
                        sabc = principal.data[0, :, :3].astype('float64')
                        eig = np.sort(np.linalg.eigvalsh(tensor), axis=1)
                        assert np.allclose(np.sort(sabc, axis=1), eig, atol=1e-5 * scale)

                        cosines = principal.data[0, :, 3:12].reshape(-1, 3, 3)
                        for j in range(3):
                            vec = cosines[:, :, j]
                            lhs = np.einsum('nij,nj->ni', tensor, vec)
                            assert np.allclose(lhs, sabc[:, [j]] * vec, atol=1e-5 * scale)
                        assert np.allclose(principal.data[0, :, 12:], direct.data[0, :, 6:],
                                           rtol=1e-4, atol=1e-6 * scale)
                        principal.get_stats()
                        obj = principal.slice_by_node_id(principal.node)
                        assert obj.data.shape == principal.data.shape
                assert nprincipal > 0, op2_filename
            nhalf = len(datas) // 2
            for data_vector, data_loop in zip(datas[:nhalf], datas[nhalf:]):
                assert np.array_equal(data_vector, data_loop)

    def test_ogstr(self):
        """test grid_point_strains"""
        log = get_logger(level=LOG_LEVEL)
        op2_filename = MODEL_PATH / 'ogs' / 'nx_ogstr.op2'
        #bdf_filename = folder / 'rms_tri_oesrmx1.bdf'
        #unused_op2 = read_op2_geom(op2_filename, xref=False, log=log)

        unused_op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=False, read_bdf=None, write_f06=True,
            write_op2=False, write_hdf5=True, is_mag_phase=False, is_sort2=False,
            is_nx=None, delete_f06=False, build_pandas=True, subcases=None,
            exclude_results=None, short_stats=False, compare=True, debug=False, log=log,
            binary_debug=True, quiet=True, stop_on_failure=True,
            dev=False, xref_safe=False, post=None, load_as_h5=False)

    def test_cbeam3_cbend(self):
        """test CBEAM3/CBEND"""
        log = get_logger(level=LOG_LEVEL)
        bdf_filename = MODEL_PATH / 'other' / 'b3bend.bdf'
        op2_filename = MODEL_PATH / 'other' / 'b3bend.op2'
        model = read_bdf(bdf_filename, debug=False, log=log)
        save_load_deck(model)

        #bdf_filename = folder / 'rms_tri_oesrmx1.bdf'
        #unused_op2 = read_op2_geom(op2_filename, xref=False, log=log)

        unused_op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=True, read_bdf=None, write_f06=True,
            write_op2=False, write_hdf5=True, is_mag_phase=False, is_sort2=False,
            is_nx=None, delete_f06=True, build_pandas=True, subcases=None,
            exclude_results=None, short_stats=False, compare=True, debug=False, log=log,
            binary_debug=True, quiet=True, stop_on_failure=True,
            dev=False, xref_safe=False, post=None, load_as_h5=False)

    def test_ougv1pat(self):
        """test OUGV1PAT table"""
        log = get_logger(level=LOG_LEVEL)
        op2_filename1 = OP2_TEST_PATH / 'ougv1pat' / 'winkel_2005r3_ougcord_basic.op2'
        op2_filename2 = OP2_TEST_PATH / 'ougv1pat' / 'winkel_2013.1_ougcord_basic.op2'
        #bdf_filename = folder / 'rms_tri_oesrmx1.bdf'
        #unused_op2 = read_op2_geom(op2_filename, xref=False, log=log)

        unused_op2, unused_is_passed = run_op2(
            op2_filename1, make_geom=True, write_bdf=False, read_bdf=None, write_f06=True,
            write_op2=True, write_hdf5=IS_TABLES, is_mag_phase=False, is_sort2=False,
            is_nx=None, delete_f06=True, build_pandas=True, subcases=None,
            exclude_results=None, short_stats=False, compare=True, debug=False, log=log,
            binary_debug=True, quiet=True, stop_on_failure=True,
            dev=False, xref_safe=False, post=None, load_as_h5=False)

        unused_op2, unused_is_passed = run_op2(
            op2_filename2, make_geom=True, write_bdf=False, read_bdf=None, write_f06=True,
            write_op2=True, write_hdf5=IS_TABLES, is_mag_phase=False, is_sort2=False,
            is_nx=None, delete_f06=True, build_pandas=True, subcases=None,
            exclude_results=None, short_stats=False, compare=True, debug=False, log=log,
            binary_debug=True, quiet=True, stop_on_failure=True,
            dev=False, xref_safe=False, post=None, load_as_h5=False)

    def test_xsop2dir(self):
        """
        Tests EXTSEOUT(DMIGOP2) OP2s (XSOP2DIR + EXTDB tables) against the
        MATOP4 (.op4 + .pch) output of the same superelement (extse04c).

        OP2s:
         - other/extse04c_cnv2_0.op2: NX 2019, 32-bit, SPOINT columns
           written with component 1
         - superelements/extse04c_xsop2dir.op2: NX 2412, 64-bit

        Tests:
         - MUG1/MES1 OTMs, MATK/MATM/MATV vs the .op4 (KXX/MXX/VX are in
           the same sorted a-set order); rel tol 1e-12
         - MATK/MATM labels are the a-set (4 grids x 6 + 4 SPOINTs)
         - TUG1/TES1 DTIs == the .pch DTIs (abs tol 1e-6 on reals)
         - geometry: 169 GRIDs, 500 SPOINTs
         - read_op2 (no geometry) still reads the matrices
         - NX 2412 PVT0 string params (SLOSHXY, WTMASALL, ...) are read
        """
        log = get_logger(level=LOG_LEVEL)
        se_path = MODEL_PATH / 'superelements'
        op4 = read_op4(se_path / 'extse04c_matop4.op4', log=log)
        # pyNastran rejects the BEGIN SUPER line in a .pch
        with open(se_path / 'extse04c_matop4.pch', 'r') as pch_file:
            lines = [line for line in pch_file if not line.startswith('BEGIN SUPER')]
        pch = read_bdf(StringIO(''.join(lines)), punch=True, xref=False, log=log)

        aset = [(nid, comp) for nid in (1, 2, 3, 4) for comp in range(1, 7)]
        aset += [(nid, 0) for nid in (100001, 100002, 100003, 100004)]
        op2_filenames = [
            MODEL_PATH / 'other' / 'extse04c_cnv2_0.op2',
            se_path / 'extse04c_xsop2dir.op2',
        ]
        for op2_filename in op2_filenames:
            model = read_op2_geom(op2_filename, xref=False, log=log)
            assert len(model.nodes) == 169, len(model.nodes)
            assert len(model.spoints) == 500, len(model.spoints)
            for name, op4_name in [('MUG1', 'MUG1'), ('MES1', 'MES1'),
                                   ('MATK', 'KXX'), ('MATM', 'MXX'), ('MATV', 'VX')]:
                actual = model.matrices[name].data.toarray()
                expected = op4[op4_name].data
                expected = expected.toarray() if hasattr(expected, 'toarray') else expected
                assert actual.shape == expected.shape, (name, actual.shape, expected.shape)
                assert np.allclose(actual, expected, rtol=1e-12,
                                   atol=1e-12 * np.abs(expected).max()), name

            for name in ['MATK', 'MATM']:
                matrix = model.matrices[name]
                labels = sorted(set(zip(matrix.row_nid.tolist(), matrix.row_dof.tolist())) |
                                set(zip(matrix.col_nid.tolist(), matrix.col_dof.tolist())))
                assert labels == aset, (name, labels)

            for name in ['TUG1', 'TES1']:
                expected_fields = pch.dti[name].fields
                actual_fields = model.dti[name].fields
                assert sorted(actual_fields) == sorted(expected_fields), name
                for irecord, expected in expected_fields.items():
                    actual = actual_fields[irecord]
                    assert len(actual) == len(expected), (name, irecord)
                    for value, expected_value in zip(actual, expected):
                        if isinstance(expected_value, float):
                            assert abs(value - expected_value) < 1e-6, (name, irecord)
                        else:
                            assert value == expected_value, (name, irecord, value, expected_value)

            model2 = read_op2(op2_filename, log=log)
            assert sorted(model2.matrices) == ['MATK', 'MATM', 'MATV', 'MES1', 'MUG1'], list(model2.matrices)
        # NX 2412 PVT0 string parameters
        assert model2.params['SLOSHXY'].values == ['RBM'], model2.params['SLOSHXY']
        assert model2.params['WTMASALL'].values == ['YES'], model2.params['WTMASALL']

        op2_filename = MODEL_PATH / 'other' / 'extse04c_cnv2_0.op2'
        unused_op2, unused_is_passed = run_op2(
            op2_filename, make_geom=True, write_bdf=False, read_bdf=False, write_f06=True,
            write_op2=False, write_hdf5=IS_TABLES, is_mag_phase=False, is_sort2=False,
            is_nx=None, delete_f06=True, build_pandas=True, subcases=None,
            exclude_results=None, short_stats=False, compare=True, debug=False, log=log,
            binary_debug=True, quiet=True, stop_on_failure=True,
            dev=False, xref_safe=False, post=None, load_as_h5=True)

    def test_sol_106(self):
        """tests SOL 106 pandas bug"""
        log = get_logger(level=LOG_LEVEL)
        op2_filename1 = MODEL_PATH / 'bugs' / 'sol_106_pandas' / 'test.op2'
        #bdf_filename = folder / 'rms_tri_oesrmx1.bdf'
        #unused_op2 = read_op2_geom(op2_filename, xref=False, log=log)

        WRITE_OP2 = False
        unused_op2, unused_is_passed = run_op2(
            op2_filename1, make_geom=True, write_bdf=False, read_bdf=None, write_f06=True,
            write_op2=WRITE_OP2, write_hdf5=IS_TABLES, is_mag_phase=False, is_sort2=False,
            is_nx=None, delete_f06=True, build_pandas=True, subcases=None,
            exclude_results=None, short_stats=False, compare=True, debug=False, log=log,
            binary_debug=True, quiet=True, stop_on_failure=True,
            dev=False, xref_safe=False, post=None, load_as_h5=False)

    # def test_bdf_op2_random_small_plate(self):
    #     """checks small_plate.op2, which tests PSD tables"""
    #     log = get_logger(level='info')
    #     #bdf_filename = MODEL_PATH / 'small_plate' / 'small_plate.dat'
    #     op2_filename = MODEL_PATH / 'small_plate' / 'small_plate.op2'
    #
    #     can't parse replication
    #     unused_fem1, unused_fem2, diff_cards = self.run_bdf(
    #         '', bdf_filename, log=log)
    #     diff_cards2 = list(set(diff_cards))
    #     diff_cards2.sort()
    #     assert len(diff_cards2) == 0, diff_cards2
    #
    #     model = read_bdf(bdf_filename, debug=False, log=log, xref=False)
    #     model.safe_cross_reference()
    #
    #     save_load_deck(model, run_save_load=True, run_renumber=False)
    #
    #     log = get_logger(level='warning')
    #     run_op2(op2_filename, make_geom=True, write_bdf=False, read_bdf=False,
    #             write_f06=True, write_op2=False,
    #             is_mag_phase=False,
    #             is_sort2=False, is_nx=None, delete_f06=True,
    #             subcases=None, exclude_results=None, short_stats=False,
    #             compare=False, debug=False, binary_debug=True,
    #             quiet=True,
    #             stop_on_failure=True, dev=False,
    #             build_pandas=True, log=log)


def _make_sol144_trim_model(symxy: int, symxz: int,
                            crefc_flag: int, crefs_flag: int,
                            log: SimpleLogger) -> OP2:
    """
    Makes an OP2 with only SOL 144 trim results (no input files).

    Values are float32-exact and match the reader's types (e.g., OAEROSCD
    writes cref/bref/sref as ints; OAEROHMD has no SYMXZ word).

    Notes
    -----
    crefc_flag / crefs_flag are OAEROHMD words 15/16: NX 2412 writes 1 if
    1 <= AESURF CREFC (CREFS) < 2, else 0 (found from NX runs; not the values).
    """
    mach, q = 0.75, 1.5
    cref, bref, sref = 128.0, 2048.0, 65536.0
    title = 'SOL 144 AERO TABLES'
    kwargs = dict(title=title, subtitle='', label='SUBCASE 1')
    configuration = 'AEROSG2D'
    nboxes = 4
    nodes = np.arange(1000, 1000 + nboxes, dtype='int32')
    cp = np.array([-1.5, -0.5, 0.25, 0.125])

    model = OP2(log=log)
    model.set_as_nx()
    model.title = title
    trim = model.op2_results.trim
    for subcase, scale in [(1, 1.), (2, 2.)]:
        trim.aero_pressure[subcase] = AeroPressure(
            subcase, mach, q, cref, bref, sref,
            nodes, np.full(nboxes, -1, dtype='int32'),
            cp * scale, cp * q * scale,
            title=title, subtitle='', label=f'SUBCASE {subcase}',
            symxy=symxy, symxz=symxz,
            box_labels=np.full(nboxes, 'LS'), configuration=configuration)

    force = np.zeros((nboxes, 6))
    force[:, 2] = [-8.0, -4.0, 2.0, 1.0]
    trim.aero_force[1] = AeroForce(
        1, mach, q, cref, bref, sref, nodes + 10000, force,
        np.full(nboxes, 'LS'), **kwargs,
        symxy=symxy, symxz=symxz, configuration=configuration)

    names = ['INTERCEPT', 'ANGLEA', 'URDD3', 'ELEV']
    trim.variables[1] = TrimVariables(
        mach, q, cref, bref, sref, names,
        ['Rigid body', 'Rigid body', 'Rigid body', 'Control surface'],
        ['Fixed', 'Free', 'Fixed', 'Free'],
        ['', 'RADIANS', 'LOAD FACTOR', 'RADIANS'],
        np.array([1.0, 0.125, 2.5, -0.25]),
        ids=np.full(len(names), -1, dtype='int32'),
        subcase=1, **kwargs, symxy=symxy, symxz=symxz,
        configuration=configuration,
        trim_type_int=np.array([1, 1, 1, 2], dtype='int32'),
        trim_status_int=np.array([3, 1, 3, 1], dtype='int32'))

    trim.control_surface_position_hinge_moment[1] = ControlSurfacePositionHingeMoment(
        mach, q, cref, bref, sref, np.array(['ELEV']), np.array([-0.25]),
        np.array([[-0.5, 0.5, 1024.0, -2048.0, 2048.0]]),
        subcase=1, **kwargs, symxy=symxy, symxz=symxz,
        configuration=configuration)

    deriv_names = np.array(['REFCOEFF', 'ANGLEA', 'URDD3', 'ELEV'])
    derivatives = np.arange(len(deriv_names) * 36, dtype='float32').reshape(
        len(deriv_names), 6, 6) / 8
    trim.derivatives[1] = TrimDerivatives(
        mach, q, int(cref), 0, 0, deriv_names, derivatives,
        subcase=1, **kwargs, symxy=symxy, configuration=configuration)

    hmd_names = np.array(['INTERCEPT', 'ANGLEA', 'URDD3', 'ELEV'])
    hmd = np.arange(len(hmd_names) * 5, dtype='float64').reshape(len(hmd_names), 5) / 4
    trim.hinge_moment_derivatives[1] = HingeMomentDerivatives(
        mach, q, crefc_flag, 0, crefs_flag, 'ELEV', hmd_names, hmd,
        subcase=1, **kwargs, symxy=symxy, aeros_chord=int(cref),
        configuration=configuration)
    return model


def _verify_ids(bdf, op2: OP2, isubcase=1):
    """helper function for tests"""
    types = ['CQUAD4', 'CTRIA3', 'CHEXA', 'CPENTA', 'CTETRA', 'CROD', 'CONROD', 'CTUBE']
    out = bdf.get_card_ids_by_card_types(types)

    stress = op2.op2_results.stress
    strain = op2.op2_results.strain
    force = op2.op2_results.force

    card_type = 'CQUAD4'
    if stress.cquad4_stress:
        try:
            case = stress.cquad4_stress[isubcase]
        except KeyError:
            raise KeyError('getting cquad4_stress; isubcase=%s; keys=%s' % (
                isubcase, stress.cquad4_stress.keys()))
        eids = np.unique(case.element_node[:, 0])
        for eid in eids:
            assert eid in out[card_type], 'eid=%s eids=%s card_type=%s' % (eid, out[card_type], card_type)
    if strain.cquad4_strain:
        try:
            case = strain.cquad4_strain[isubcase]
        except KeyError:
            raise KeyError('getting cquad4_strain; isubcase=%s; keys=%s' % (
                isubcase, strain.cquad4_strain.keys()))
        eids = np.unique(case.element_node[:, 0])
        for eid in eids:
            assert eid in out[card_type], 'eid=%s eids=%s card_type=%s' % (eid, out[card_type], card_type)
    if strain.cquad4_composite_strain:
        try:
            case = strain.cquad4_composite_strain[isubcase]
        except KeyError:
            raise KeyError('getting cquad4_composite_strain; isubcase=%s; keys=%s' % (
                isubcase, strain.cquad4_composite_strain.keys()))
        eids = np.unique(case.element_layer[:, 0])
        for eid in eids:
            assert eid in out[card_type], 'eid=%s eids=%s card_type=%s' % (eid, out[card_type], card_type)
    if stress.cquad4_composite_stress:
        try:
            case = stress.cquad4_composite_stress[isubcase]
        except KeyError:
            raise KeyError('getting cquad4_composite_stress; isubcase=%s; keys=%s' % (
                isubcase, stress.cquad4_composite_stress.keys()))

        eids = np.unique(case.element_layer[:, 0])
        for eid in eids:
            assert eid in out[card_type], 'eid=%s eids=%s card_type=%s' % (eid, out[card_type], card_type)
    if force.cquad4_force:
        try:
            case = force.cquad4_force[isubcase]
        except KeyError:
            raise KeyError('getting cquad4_force; isubcase=%s; keys=%s' % (
                isubcase, op2.cquad4_force.keys()))

        eids = np.unique(case.element)
        for eid in eids:
            assert eid in out[card_type], 'eid=%s eids=%s card_type=%s' % (eid, out[card_type], card_type)

    card_type = 'CTRIA3'
    if stress.ctria3_stress:
        case = stress.ctria3_stress[isubcase]
        eids = np.unique(case.element_node[:, 0])
        for eid in eids:
            assert eid in out[card_type], 'eid=%s eids=%s card_type=%s' % (eid, out[card_type], card_type)
    if strain.ctria3_strain:
        case = strain.ctria3_strain[isubcase]
        eids = np.unique(case.element_node[:, 0])
        for eid in eids:
            assert eid in out[card_type], 'eid=%s eids=%s card_type=%s' % (eid, out[card_type], card_type)
    if strain.ctria3_composite_strain:
        case = strain.ctria3_composite_strain[isubcase]
        eids = np.unique(case.element_layer[:, 0])
        for eid in eids:
            assert eid in out[card_type], 'eid=%s eids=%s card_type=%s' % (eid, out[card_type], card_type)
    if stress.ctria3_composite_stress:
        case = stress.ctria3_composite_stress[isubcase]
        eids = np.unique(case.element_layer[:, 0])
        for eid in eids:
            assert eid in out[card_type], 'eid=%s eids=%s card_type=%s' % (eid, out[card_type], card_type)
    if force.ctria3_force:
        case = force.ctria3_force[isubcase]
        eids = np.unique(case.element)
        for eid in eids:
            assert eid in out[card_type], 'eid=%s eids=%s card_type=%s' % (eid, out[card_type], card_type)


if __name__ == '__main__':  # pragma: no cover
    ON_RTD = os.environ.get('READTHEDOCS', None) == 'True'
    if not ON_RTD:
        unittest.main()
