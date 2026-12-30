"""Unit tests for SORT2 binary OP2 writing (32-bit and 64-bit) via OP2.write_op2 and OP2StreamWriter."""
from __future__ import annotations
import os
import tempfile
import unittest

import numpy as np

from pyNastran.op2.op2 import OP2, read_op2
from pyNastran.op2.writer.op2_stream_writer import OP2StreamWriter
from pyNastran.op2.tables.oug.oug_displacements import (
    RealDisplacementArray, ComplexDisplacementArray)
from pyNastran.op2.tables.oqg_constraintForces.oqg_spc_forces import (
    RealSPCForcesArray, ComplexSPCForcesArray)
from pyNastran.op2.tables.opg_appliedLoads.opg_load_vector import (
    RealLoadVectorArray, ComplexLoadVectorArray)
from pyNastran.op2.tables.oes_stressStrain.real.oes_springs import RealSpringStressArray
from pyNastran.op2.tables.oes_stressStrain.real.oes_rods import RealRodStressArray
from pyNastran.op2.tables.oes_stressStrain.real.oes_bars import RealBarStressArray
from pyNastran.op2.tables.oes_stressStrain.real.oes_bush import RealBushStressArray
from pyNastran.op2.tables.oes_stressStrain.real.oes_shear import RealShearStressArray
from pyNastran.op2.tables.oes_stressStrain.real.oes_plates import RealPlateStressArray
from pyNastran.op2.tables.oes_stressStrain.complex.oes_springs import ComplexSpringStressArray
from pyNastran.op2.tables.oes_stressStrain.complex.oes_rods import ComplexRodStressArray
from pyNastran.op2.tables.oes_stressStrain.complex.oes_bars import ComplexBarStressArray
from pyNastran.op2.tables.oes_stressStrain.complex.oes_bush import ComplexCBushStressArray
from pyNastran.op2.tables.oes_stressStrain.complex.oes_shear import ComplexShearStressArray
from pyNastran.op2.tables.oes_stressStrain.complex.oes_plates import ComplexPlateStressArray
from pyNastran.op2.tables.oef_forces.oef_force_objects import (
    RealSpringForceArray, RealRodForceArray, RealCBarForceArray,
    RealCShearForceArray, RealPlateForceArray, RealCBushForceArray,
)
from pyNastran.op2.tables.oef_forces.oef_complex_force_objects import (
    ComplexSpringForceArray, ComplexRodForceArray, ComplexCBarForceArray,
    ComplexCShearForceArray, ComplexPlateForceArray, ComplexCBushForceArray,
)


from pyNastran.op2.tables.oes_stressStrain.real.oes_objects import (
    oes_real_data_code, oes_complex_data_code,
    set_transient_case, set_freq_case, set_element_case,
)
from pyNastran.op2.tables.oef_forces.oef_force_objects import (
    oef_real_data_code, oef_complex_data_code,
)


def _make_elem_oes(cls, table_name, element_name, element_type, num_wide,
                   eids, data, times, is_sort1, is_complex):
    fn = oes_complex_data_code if is_complex else oes_real_data_code
    dc = fn(table_name, element_name, num_wide, is_sort1=is_sort1, is_msc=False)
    dc['element_type'] = element_type
    dc['s_code'] = 0
    dc['stress_bits'] = [0, 0, 0, 0, 0]
    if is_complex:
        return set_freq_case(cls, is_sort1, 1, dc, set_element_case, (eids, data), times)
    return set_transient_case(cls, is_sort1, 1, dc, set_element_case, (eids, data), times)


def _make_elem_oef(cls, table_name, element_name, element_type, num_wide,
                   eids, data, times, is_sort1, is_complex):
    fn = oef_complex_data_code if is_complex else oef_real_data_code
    dc = fn(table_name, element_name, num_wide, is_sort1=is_sort1, is_msc=False)
    dc['element_type'] = element_type
    if is_complex:
        return set_freq_case(cls, is_sort1, 1, dc, set_element_case, (eids, data), times)
    return set_transient_case(cls, is_sort1, 1, dc, set_element_case, (eids, data), times)


class TestOP2Sort2Writer(unittest.TestCase):
    def _build_real_transient_op2(self, is_sort1: bool=False) -> OP2:
        times = np.array([0.0, 0.1, 0.25], dtype='float32')
        ntimes = len(times)
        node_gridtype = np.array([[10, 1], [20, 1]], dtype='int32')
        rng = np.random.default_rng(42)

        model = OP2(debug=False, mode='nx')
        disp_data = rng.standard_normal((ntimes, 2, 6)).astype('float32')
        spc_data = rng.standard_normal((ntimes, 2, 6)).astype('float32')
        load_data = rng.standard_normal((ntimes, 2, 6)).astype('float32')

        # Deliberately pass SORT1 table names with is_sort1=False to verify
        # automatic SORT1 -> SORT2 table name mapping (OUGV1 -> OUGV2, etc.)
        model.displacements[1] = RealDisplacementArray.add_transient_case(
            'OUGV1', node_gridtype, disp_data, isubcase=1, times=times,
            is_sort1=is_sort1, is_msc=False)
        model.spc_forces[1] = RealSPCForcesArray.add_transient_case(
            'OQG1', node_gridtype, spc_data, isubcase=1, times=times,
            is_sort1=is_sort1, is_msc=False)
        model.load_vectors[1] = RealLoadVectorArray.add_transient_case(
            'OPG1', node_gridtype, load_data, isubcase=1, times=times,
            is_sort1=is_sort1, is_msc=False)

        eids = np.array([101, 102], dtype='int32')
        # Real OES
        stress = model.op2_results.stress
        stress.celas1_stress[1] = RealSpringStressArray.add_transient_case(
            'OES1X', 'CELAS1', eids, rng.standard_normal((ntimes, 2, 1)).astype('float32'),
            isubcase=1, times=times, is_sort1=is_sort1, is_msc=False)
        stress.crod_stress[1] = RealRodStressArray.add_transient_case(
            'OES1X', 'CROD', eids, rng.standard_normal((ntimes, 2, 4)).astype('float32'),
            isubcase=1, times=times, is_sort1=is_sort1, is_msc=False)
        stress.cbar_stress[1] = RealBarStressArray.add_transient_case(
            'OES1X', 'CBAR', eids, rng.standard_normal((ntimes, 2, 15)).astype('float32'),
            isubcase=1, times=times, is_sort1=is_sort1, is_msc=False)
        stress.cbush_stress[1] = _make_elem_oes(
            RealBushStressArray, 'OES1X', 'CBUSH', 102, 7,
            eids, rng.standard_normal((ntimes, 2, 6)).astype('float32'),
            times, is_sort1, is_complex=False)
        stress.cshear_stress[1] = _make_elem_oes(
            RealShearStressArray, 'OES1X', 'CSHEAR', 4, 4,
            eids, rng.standard_normal((ntimes, 2, 3)).astype('float32'),
            times, is_sort1, is_complex=False)

        # Centroidal CQUAD4 stress (2 layers per element)
        en_plate = np.array([[201, 0], [201, 0], [202, 0], [202, 0]], dtype='int32')
        fd_plate = np.array([-0.5, 0.5, -0.5, 0.5], dtype='float32')
        plate_data = rng.standard_normal((ntimes, 4, 8)).astype('float32')
        plate_data[:, :, 0] = fd_plate[np.newaxis, :]
        stress.cquad4_stress[1] = RealPlateStressArray.add_transient_case(
            'OES1X', 'CQUAD4', 1, en_plate, fd_plate, plate_data,
            isubcase=1, times=times, is_sort1=is_sort1, is_msc=False)

        # Real OEF
        force = model.op2_results.force
        force.celas1_force[1] = RealSpringForceArray.add_transient_case(
            'OEF1X', 'CELAS1', eids, rng.standard_normal((ntimes, 2, 1)).astype('float32'),
            isubcase=1, times=times, is_sort1=is_sort1, is_msc=False)
        force.crod_force[1] = RealRodForceArray.add_transient_case(
            'OEF1X', 'CROD', eids, rng.standard_normal((ntimes, 2, 2)).astype('float32'),
            isubcase=1, times=times, is_sort1=is_sort1, is_msc=False)
        force.cbar_force[1] = RealCBarForceArray.add_transient_case(
            'OEF1X', 'CBAR', eids, rng.standard_normal((ntimes, 2, 8)).astype('float32'),
            isubcase=1, times=times, is_sort1=is_sort1, is_msc=False)
        force.cshear_force[1] = _make_elem_oef(
            RealCShearForceArray, 'OEF1X', 'CSHEAR', 4, 17,
            eids, rng.standard_normal((ntimes, 2, 16)).astype('float32'),
            times, is_sort1, is_complex=False)
        force.cquad4_force[1] = RealPlateForceArray.add_transient_case(
            'OEF1X', 'CQUAD4', eids, rng.standard_normal((ntimes, 2, 8)).astype('float32'),
            isubcase=1, times=times, is_sort1=is_sort1, is_msc=False)
        force.cbush_force[1] = _make_elem_oef(
            RealCBushForceArray, 'OEF1X', 'CBUSH', 102, 7,
            eids, rng.standard_normal((ntimes, 2, 6)).astype('float32'),
            times, is_sort1, is_complex=False)
        return model

    def _build_complex_freq_op2(self, is_sort1: bool=False) -> OP2:
        freqs = np.array([10.0, 20.0, 35.0], dtype='float32')
        nfreq = len(freqs)
        node_gridtype = np.array([[10, 1], [20, 1]], dtype='int32')
        rng = np.random.default_rng(123)

        def crand(shape):
            return (rng.standard_normal(shape) + 1j * rng.standard_normal(shape)).astype('complex64')

        model = OP2(debug=False, mode='nx')
        model.displacements[1] = ComplexDisplacementArray.add_freq_case(
            'OUGV1', node_gridtype, crand((nfreq, 2, 6)), isubcase=1, freqs=freqs,
            is_sort1=is_sort1, is_msc=False)
        model.spc_forces[1] = ComplexSPCForcesArray.add_freq_case(
            'OQG1', node_gridtype, crand((nfreq, 2, 6)), isubcase=1, freqs=freqs,
            is_sort1=is_sort1, is_msc=False)
        model.load_vectors[1] = ComplexLoadVectorArray.add_freq_case(
            'OPG1', node_gridtype, crand((nfreq, 2, 6)), isubcase=1, freqs=freqs,
            is_sort1=is_sort1, is_msc=False)

        eids = np.array([101, 102], dtype='int32')
        # Complex OES
        stress = model.op2_results.stress
        stress.celas1_stress[1] = ComplexSpringStressArray.add_freq_case(
            'OES1X', 'CELAS1', eids, crand((nfreq, 2, 1)),
            isubcase=1, freqs=freqs, is_sort1=is_sort1, is_msc=False)
        stress.crod_stress[1] = ComplexRodStressArray.add_freq_case(
            'OES1X', 'CROD', eids, crand((nfreq, 2, 2)),
            isubcase=1, freqs=freqs, is_sort1=is_sort1, is_msc=False)
        stress.cbar_stress[1] = _make_elem_oes(
            ComplexBarStressArray, 'OES1X', 'CBAR', 34, 19,
            eids, crand((nfreq, 2, 9)), freqs, is_sort1, is_complex=True)
        stress.cbush_stress[1] = _make_elem_oes(
            ComplexCBushStressArray, 'OES1X', 'CBUSH', 102, 13,
            eids, crand((nfreq, 2, 6)), freqs, is_sort1, is_complex=True)
        stress.cshear_stress[1] = _make_elem_oes(
            ComplexShearStressArray, 'OES1X', 'CSHEAR', 4, 5,
            eids, crand((nfreq, 2, 2)), freqs, is_sort1, is_complex=True)

        # Complex centroidal CQUAD4 stress
        en_plate = np.array([[201, 0], [201, 0], [202, 0], [202, 0]], dtype='int32')
        fd_plate = np.array([-0.5, 0.5, -0.5, 0.5], dtype='float32')
        stress.cquad4_stress[1] = ComplexPlateStressArray.add_freq_case(
            'OES1X', 'CQUAD4', en_plate, fd_plate, crand((nfreq, 4, 3)),
            isubcase=1, freqs=freqs, is_sort1=is_sort1, is_msc=False)

        # Complex OEF
        force = model.op2_results.force
        force.celas1_force[1] = ComplexSpringForceArray.add_freq_case(
            'OEF1X', 'CELAS1', eids, crand((nfreq, 2, 1)),
            isubcase=1, freqs=freqs, is_sort1=is_sort1, is_msc=False)
        force.crod_force[1] = ComplexRodForceArray.add_freq_case(
            'OEF1X', 'CROD', eids, crand((nfreq, 2, 2)),
            isubcase=1, freqs=freqs, is_sort1=is_sort1, is_msc=False)
        force.cbar_force[1] = ComplexCBarForceArray.add_freq_case(
            'OEF1X', 'CBAR', eids, crand((nfreq, 2, 8)),
            isubcase=1, freqs=freqs, is_sort1=is_sort1, is_msc=False)
        force.cshear_force[1] = _make_elem_oef(
            ComplexCShearForceArray, 'OEF1X', 'CSHEAR', 4, 33,
            eids, crand((nfreq, 2, 16)), freqs, is_sort1, is_complex=True)
        force.cquad4_force[1] = _make_elem_oef(
            ComplexPlateForceArray, 'OEF1X', 'CQUAD4', 33, 17,
            eids, crand((nfreq, 2, 8)), freqs, is_sort1, is_complex=True)
        force.cbush_force[1] = ComplexCBushForceArray.add_freq_case(
            'OEF1X', 'CBUSH', eids, crand((nfreq, 2, 6)),
            isubcase=1, freqs=freqs, is_sort1=is_sort1, is_msc=False)
        return model

    def _assert_roundtrip(self, orig: OP2, reread: OP2, attrs: list[str],
                          expected_tables: set[bytes]) -> None:
        raw_tables = set(reread.table_count.keys())
        for tbl in expected_tables:
            self.assertIn(tbl, raw_tables, f'Expected SORT2 table {tbl!r} in {raw_tables}')
        for attr in attrs:
            orig_dict = orig.get_result(attr)
            new_dict = reread.get_result(attr)
            self.assertIn(1, new_dict, f'Missing subcase 1 for {attr}')
            res_orig = orig_dict[1]
            res_new = new_dict[1]
            self.assertEqual(res_new.data_code['sort_method'], 2, f'{attr} was not read as SORT2')
            self.assertEqual(res_orig.data.shape, res_new.data.shape, f'{attr} shape mismatch')
            np.testing.assert_allclose(res_new.data, res_orig.data, rtol=1e-5, atol=1e-6,
                                       err_msg=f'{attr} data mismatch')
            np.testing.assert_allclose(res_new._times, res_orig._times, rtol=1e-5, atol=1e-6,
                                       err_msg=f'{attr} times mismatch')

    def test_real_transient_sort2_32_and_64(self):
        attrs = [
            'displacements', 'spc_forces', 'load_vectors',
            'stress.celas1_stress', 'stress.crod_stress', 'stress.cbar_stress',
            'stress.cbush_stress', 'stress.cshear_stress', 'stress.cquad4_stress',
            'force.celas1_force', 'force.crod_force', 'force.cbar_force',
            'force.cshear_force', 'force.cquad4_force', 'force.cbush_force',
        ]
        expected_tables = {b'OUGV2', b'OQG2', b'OPG2', b'OES2', b'OEF2'}
        for size in (4, 8):
            with self.subTest(size=size):
                model = self._build_real_transient_op2(is_sort1=False)
                with tempfile.TemporaryDirectory() as tmpdir:
                    op2_path = os.path.join(tmpdir, f'real_sort2_{size}.op2')
                    model.write_op2(op2_path, nastran_format='nx', size=size)
                    reread = read_op2(op2_path, debug=False)
                    self._assert_roundtrip(model, reread, attrs, expected_tables)

    def test_complex_freq_sort2_32_and_64(self):
        attrs = [
            'displacements', 'spc_forces', 'load_vectors',
            'stress.celas1_stress', 'stress.crod_stress', 'stress.cbar_stress',
            'stress.cbush_stress', 'stress.cshear_stress', 'stress.cquad4_stress',
            'force.celas1_force', 'force.crod_force', 'force.cbar_force',
            'force.cshear_force', 'force.cquad4_force', 'force.cbush_force',
        ]
        expected_tables = {b'OUGV2', b'OQG2', b'OPG2', b'OES2', b'OEF2'}
        for size in (4, 8):
            with self.subTest(size=size):
                model = self._build_complex_freq_op2(is_sort1=False)
                with tempfile.TemporaryDirectory() as tmpdir:
                    op2_path = os.path.join(tmpdir, f'complex_sort2_{size}.op2')
                    model.write_op2(op2_path, nastran_format='nx', size=size)
                    reread = read_op2(op2_path, debug=False)
                    self._assert_roundtrip(model, reread, attrs, expected_tables)

    def test_stream_writer_sort2_and_flip_flag(self):
        """Flipping sort_method=2 on a SORT1 object writes SORT2 via OP2StreamWriter."""
        model = self._build_real_transient_op2(is_sort1=True)
        disp = model.displacements[1]
        rod_s = model.op2_results.stress.crod_stress[1]
        rod_f = model.op2_results.force.crod_force[1]
        for res in (disp, rod_s, rod_f):
            res.sort_method = 2
            self.assertTrue(res.is_op2_sort2)
        self.assertEqual(disp.op2_table_name, 'OUGV2')
        self.assertEqual(rod_s.op2_table_name, 'OES2')
        self.assertEqual(rod_f.op2_table_name, 'OEF2')

        with tempfile.TemporaryDirectory() as tmpdir:
            op2_path = os.path.join(tmpdir, 'stream_sort2.op2')
            with OP2StreamWriter(op2_path, nastran_format='nx', size=4) as writer:
                writer.write_result(disp)
                with writer.open_table(rod_s.op2_table_name) as tbl:
                    tbl.write_result(rod_s)
                with writer.open_table(rod_f.op2_table_name) as tbl:
                    tbl.write_result(rod_f)
            reread = read_op2(op2_path, debug=False)
            self._assert_roundtrip(
                model, reread,
                ['displacements', 'stress.crod_stress', 'force.crod_force'],
                {b'OUGV2', b'OES2', b'OEF2'},
            )

    def test_static_ignores_sort2(self):
        """Static (SOL 101 / SOL 144, analysis_code=1, nonlinear_factor=None) ignores SORT2."""
        node_gridtype = np.array([[10, 1], [20, 1]], dtype='int32')
        disp_data = np.ones((1, 2, 6), dtype='float32')
        disp = RealDisplacementArray.add_static_case(
            'OUGV1', node_gridtype, disp_data, isubcase=1, is_sort1=False, is_msc=False)
        self.assertFalse(disp.is_op2_sort2)
        self.assertEqual(disp.op2_table_name, 'OUGV1')
        # Even if sort_method is manually flipped on a static result, SORT2 is ignored
        disp.sort_method = 2
        self.assertFalse(disp.is_op2_sort2)
        self.assertEqual(disp.op2_table_name, 'OUGV1')

        model = OP2(debug=False, mode='nx')
        model.displacements[1] = disp
        with tempfile.TemporaryDirectory() as tmpdir:
            op2_path = os.path.join(tmpdir, 'static_sort2_ignored.op2')
            model.write_op2(op2_path, nastran_format='nx', size=4)
            reread = read_op2(op2_path, debug=False)
            self.assertIn(b'OUGV1', reread.table_count)
            self.assertNotIn(b'OUGV2', reread.table_count)
            np.testing.assert_allclose(reread.displacements[1].data, disp_data)

    def test_composite_complex_and_random_constructors_roundtrip(self):
        """Tests add_freq_case constructors and 32/64-bit OP2 round-trip for complex & random composites."""
        from pyNastran.op2.tables.oes_stressStrain.complex.oes_composite_plates import (
            ComplexLayeredCompositeStressVMArray, ComplexLayeredCompositeStrainVMArray,
            ComplexLayeredCompositeStressArray, ComplexLayeredCompositeStrainArray,
        )
        from pyNastran.op2.tables.oes_stressStrain.random.oes_composite_plates import (
            RandomCompositePlateStressArray, RandomCompositePlateStrainArray,
            RandomCompositePlateStressVMArray, RandomCompositePlateStrainVMArray,
        )

        freqs = np.array([10.0, 25.0, 50.0], dtype='float32')
        nfreq = len(freqs)
        element_layer = np.array([[101, 1], [101, 2], [102, 1], [102, 2]], dtype='int32')
        nlayers = len(element_layer)
        rng = np.random.default_rng(77)

        def crand(shape):
            return (rng.standard_normal(shape) + 1j * rng.standard_normal(shape)).astype('complex64')

        cvm_stress_data = crand((nfreq, nlayers, 6))
        cvm_stress_data[:, :, 5] = np.abs(cvm_stress_data[:, :, 5].real)
        cvm_strain_data = crand((nfreq, nlayers, 6))
        cvm_strain_data[:, :, 5] = np.abs(cvm_strain_data[:, :, 5].real)

        c12_stress_data = crand((nfreq, nlayers, 5))
        c12_strain_data = crand((nfreq, nlayers, 5))

        psd_stress_data = np.abs(rng.standard_normal((nfreq, nlayers, 5))).astype('float32')
        psd_strain_data = np.abs(rng.standard_normal((nfreq, nlayers, 5))).astype('float32')

        rms_freqs = np.array([0.0], dtype='float32')
        rms_vm_stress_data = np.abs(rng.standard_normal((1, nlayers, 6))).astype('float32')
        rms_vm_strain_data = np.abs(rng.standard_normal((1, nlayers, 6))).astype('float32')

        # 1. NX complex VM (OESVM1C/OSTRVM1C) + 7-word random PSD (OESPSD1/OSTRPSD1)
        #    + 8-word random VM (OESXRMS1/OSTRXRMS1), 32-bit and 64-bit
        for size in (4, 8):
            with self.subTest(case='nx_sort1', size=size):
                model = OP2(debug=False, mode='nx')
                model.op2_results.modal_contribution.cquad4_composite_stress[1] = (
                    ComplexLayeredCompositeStressVMArray.add_freq_case(
                        'OESVM1C', 'CQUAD4', element_layer, cvm_stress_data,
                        isubcase=1, freqs=freqs, is_sort1=True, is_msc=False))
                model.op2_results.modal_contribution.cquad4_composite_strain[1] = (
                    ComplexLayeredCompositeStrainVMArray.add_freq_case(
                        'OSTRVM1C', 'CQUAD4', element_layer, cvm_strain_data,
                        isubcase=1, freqs=freqs, is_sort1=True, is_msc=False))
                model.op2_results.psd.cquad4_composite_stress[1] = (
                    RandomCompositePlateStressArray.add_freq_case(
                        'OESPSD1', 'CQUAD4', element_layer, psd_stress_data,
                        isubcase=1, freqs=freqs, is_sort1=True, is_msc=False))
                model.op2_results.psd.cquad4_composite_strain[1] = (
                    RandomCompositePlateStrainArray.add_freq_case(
                        'OSTRPSD1', 'CQUAD4', element_layer, psd_strain_data,
                        isubcase=1, freqs=freqs, is_sort1=True, is_msc=False))
                model.op2_results.rms.cquad4_composite_stress[1] = (
                    RandomCompositePlateStressVMArray.add_freq_case(
                        'OESXRMS1', 'CQUAD4', element_layer, rms_vm_stress_data,
                        isubcase=1, freqs=rms_freqs, is_sort1=True, is_msc=False))
                model.op2_results.rms.cquad4_composite_strain[1] = (
                    RandomCompositePlateStrainVMArray.add_freq_case(
                        'OSTRRMS1', 'CQUAD4', element_layer, rms_vm_strain_data,
                        isubcase=1, freqs=rms_freqs, is_sort1=True, is_msc=False))

                with tempfile.TemporaryDirectory() as tmpdir:
                    op2_path = os.path.join(tmpdir, f'comp_nx_{size}.op2')
                    model.write_op2(op2_path, nastran_format='nx', size=size)
                    reread = read_op2(op2_path, debug=False)
                    for attr, expected in [
                        ('modal_contribution.cquad4_composite_stress', cvm_stress_data),
                        ('modal_contribution.cquad4_composite_strain', cvm_strain_data),
                        ('psd.cquad4_composite_stress', psd_stress_data),
                        ('psd.cquad4_composite_strain', psd_strain_data),
                        ('rms.cquad4_composite_stress', rms_vm_stress_data),
                        ('rms.cquad4_composite_strain', rms_vm_strain_data),
                    ]:
                        res = reread.get_result(attr)[1]
                        np.testing.assert_array_equal(res.element_layer, element_layer)
                        np.testing.assert_allclose(res.data, expected, rtol=1e-5, atol=1e-6, err_msg=attr)

        # 2. MSC 12-word complex composite (OES1C/OSTR1C)
        with self.subTest(case='msc_12word'):
            model = OP2(debug=False, mode='msc')
            model.op2_results.stress.cquad4_composite_stress[1] = (
                ComplexLayeredCompositeStressArray.add_freq_case(
                    'OES1C', 'CQUAD4', element_layer, c12_stress_data,
                    isubcase=1, freqs=freqs, is_sort1=True, is_msc=True))
            model.op2_results.strain.cquad4_composite_strain[1] = (
                ComplexLayeredCompositeStrainArray.add_freq_case(
                    'OSTR1C', 'CQUAD4', element_layer, c12_strain_data,
                    isubcase=1, freqs=freqs, is_sort1=True, is_msc=True))
            with tempfile.TemporaryDirectory() as tmpdir:
                op2_path = os.path.join(tmpdir, 'comp_msc.op2')
                model.write_op2(op2_path, nastran_format='msc', size=4)
                reread = read_op2(op2_path, debug=False)
                for attr, expected in [
                    ('stress.cquad4_composite_stress', c12_stress_data),
                    ('strain.cquad4_composite_strain', c12_strain_data),
                ]:
                    res = reread.get_result(attr)[1]
                    np.testing.assert_array_equal(res.element_layer, element_layer)
                    np.testing.assert_allclose(res.data, expected, rtol=1e-5, atol=1e-6, err_msg=attr)

        # 3. ATO autocorrelation (analysis_code=6): SORT1 (OESATO1/OSTRATO1) & SORT2 (OESATO2/OSTRATO2)
        taus = np.array([0.0, 0.01, 0.02], dtype='float32')
        ato_stress_data = rng.standard_normal((len(taus), nlayers, 5)).astype('float32')
        ato_strain_data = rng.standard_normal((len(taus), nlayers, 5)).astype('float32')
        for is_sort1, suffix in ((True, '1'), (False, '2')):
            for size in (4, 8):
                with self.subTest(case=f'ato_sort{suffix}', size=size):
                    model = OP2(debug=False, mode='nx')
                    model.op2_results.ato.cquad4_composite_stress[1] = (
                        RandomCompositePlateStressArray.add_transient_case(
                            f'OESATO{suffix}', 'CQUAD4', element_layer, ato_stress_data,
                            isubcase=1, times=taus, is_sort1=is_sort1, is_msc=False))
                    model.op2_results.ato.cquad4_composite_strain[1] = (
                        RandomCompositePlateStrainArray.add_transient_case(
                            f'OSTRATO{suffix}', 'CQUAD4', element_layer, ato_strain_data,
                            isubcase=1, times=taus, is_sort1=is_sort1, is_msc=False))
                    with tempfile.TemporaryDirectory() as tmpdir:
                        op2_path = os.path.join(tmpdir, f'comp_ato_sort{suffix}_{size}.op2')
                        model.write_op2(op2_path, nastran_format='nx', size=size)
                        reread = read_op2(op2_path, debug=False)
                        for attr, expected in [
                            ('ato.cquad4_composite_stress', ato_stress_data),
                            ('ato.cquad4_composite_strain', ato_strain_data),
                        ]:
                            res = reread.get_result(attr)[1]
                            np.testing.assert_array_equal(res.element_layer, element_layer)
                            np.testing.assert_allclose(res._times, taus, rtol=1e-5, atol=1e-6, err_msg=attr)
                            np.testing.assert_allclose(res.data, expected, rtol=1e-5, atol=1e-6, err_msg=attr)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
