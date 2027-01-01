"""Unit tests and OP2 round-trip verification for add_*_case classmethods."""

from __future__ import annotations

import os
import tempfile
import unittest

import numpy as np

from pyNastran.op2.op2 import read_op2
from pyNastran.op2.writer.op2_stream_writer import OP2StreamWriter
from pyNastran.op2.tables.oes_stressStrain.real.oes_bush import (
    RealBushStressArray,
    RealBushStrainArray,
)
from pyNastran.op2.tables.oes_stressStrain.complex.oes_bush import (
    ComplexCBushStressArray,
    ComplexCBushStrainArray,
)
from pyNastran.op2.tables.oef_forces.oef_force_objects import (
    RealCBushForceArray,
    RealPlateBilinearForceArray,
)
from pyNastran.op2.tables.oef_forces.oef_complex_force_objects import (
    ComplexPlateForceArray,
    ComplexPlate2ForceArray,
)
from pyNastran.op2.tables.oee_energy.oee_objects import RealStrainEnergyArray
from pyNastran.op2.tables.oes_stressStrain.real.oes_composite_plates_strength_ratio import (
    RealCompositePlateStressStrengthRatioArray,
)


class TestAddCases(unittest.TestCase):
    def _roundtrip(self, obj, table_name: str, size: int = 4):
        with tempfile.TemporaryDirectory() as tmpdir:
            op2_path = os.path.join(tmpdir, 'test.op2')
            nastran_format = 'nx' if size == 8 else 'msc'
            with OP2StreamWriter(op2_path, nastran_format=nastran_format, size=size, debug=False) as w:
                w.write(obj)
            model = read_op2(op2_path, debug=False)
            return model

    def test_real_bush_stress_and_strain_cases(self):
        eids = np.array([10, 20], dtype='int32')
        data_s = np.arange(12, dtype='float32').reshape(1, 2, 6) + 1.0
        data_t = np.arange(24, dtype='float32').reshape(2, 2, 6) + 1.0
        times = np.array([0.0, 0.5], dtype='float32')
        modes = np.array([1, 2], dtype='int32')
        eigns = np.array([100.0, 400.0], dtype='float32')
        cycles = np.sqrt(eigns) / (2.0 * np.pi)

        for cls, tname, attr_group, attr_name in (
            (RealBushStressArray, 'OES1X', 'stress', 'cbush_stress'),
            (RealBushStrainArray, 'OSTR1X', 'strain', 'cbush_strain'),
        ):
            s_obj = cls.add_static_case(tname, 'CBUSH', eids, data_s, isubcase=1)
            for size in (4, 8):
                m = self._roundtrip(s_obj, tname, size=size)
                got = getattr(getattr(m.op2_results, attr_group), attr_name)[1]
                np.testing.assert_allclose(got.data, data_s, rtol=1e-5)
                np.testing.assert_array_equal(got.element, eids)

            tr_obj = cls.add_transient_case(tname, 'CBUSH', eids, data_t, isubcase=2, times=times)
            m = self._roundtrip(tr_obj, tname, size=4)
            got = getattr(getattr(m.op2_results, attr_group), attr_name)[2]
            np.testing.assert_allclose(got.data, data_t, rtol=1e-5)
            np.testing.assert_allclose(got._times, times, rtol=1e-5)

            md_obj = cls.add_modal_case(tname, 'CBUSH', eids, data_t, isubcase=3,
                                        modes=modes, eigns=eigns, cycles=cycles)
            m = self._roundtrip(md_obj, tname, size=4)
            got = getattr(getattr(m.op2_results, attr_group), attr_name)[3]
            np.testing.assert_allclose(got.data, data_t, rtol=1e-5)
            np.testing.assert_array_equal(got.modes, modes)

    def test_real_cbush_force_cases(self):
        eids = np.array([101, 102], dtype='int32')
        data_s = np.arange(12, dtype='float32').reshape(1, 2, 6) + 1.0
        data_t = np.arange(24, dtype='float32').reshape(2, 2, 6) + 1.0
        times = np.array([0.0, 1.0], dtype='float32')
        modes = np.array([1, 2], dtype='int32')
        eigns = np.array([50.0, 200.0], dtype='float32')
        freqs = np.sqrt(eigns) / (2.0 * np.pi)

        s_obj = RealCBushForceArray.add_static_case('OEF1X', 'CBUSH', eids, data_s, isubcase=1)
        for size in (4, 8):
            m = self._roundtrip(s_obj, 'OEF1X', size=size)
            got = m.op2_results.force.cbush_force[1]
            np.testing.assert_allclose(got.data, data_s, rtol=1e-5)

        t_obj = RealCBushForceArray.add_transient_case('OEF1X', 'CBUSH', eids, data_t, isubcase=2, times=times)
        m = self._roundtrip(t_obj, 'OEF1X', size=4)
        np.testing.assert_allclose(m.op2_results.force.cbush_force[2].data, data_t, rtol=1e-5)

        md_obj = RealCBushForceArray.add_modal_case('OEF1X', 'CBUSH', eids, data_t, isubcase=3,
                                                    modes=modes, eigns=eigns, freqs=freqs)
        m = self._roundtrip(md_obj, 'OEF1X', size=4)
        np.testing.assert_allclose(m.op2_results.force.cbush_force[3].data, data_t, rtol=1e-5)

    def test_real_plate_bilinear_force_cases(self):
        element_node = np.array(
            [[10, 0], [10, 1], [10, 2], [10, 3], [10, 4]], dtype='int32'
        )
        data_s = np.arange(40, dtype='float32').reshape(1, 5, 8) + 1.0
        data_t = np.arange(80, dtype='float32').reshape(2, 5, 8) + 1.0
        times = np.array([0.0, 0.25], dtype='float32')
        modes = np.array([1, 2], dtype='int32')
        eigns = np.array([10.0, 40.0], dtype='float32')
        freqs = np.sqrt(eigns) / (2.0 * np.pi)

        s_obj = RealPlateBilinearForceArray.add_static_case(
            'OEF1X', 'CQUAD4-144', element_node, data_s, isubcase=1
        )
        for size in (4, 8):
            m = self._roundtrip(s_obj, 'OEF1X', size=size)
            np.testing.assert_allclose(m.op2_results.force.cquad4_force[1].data, data_s, rtol=1e-5)

        t_obj = RealPlateBilinearForceArray.add_transient_case(
            'OEF1X', 'CQUAD4-144', element_node, data_t, isubcase=2, times=times
        )
        m = self._roundtrip(t_obj, 'OEF1X', size=4)
        np.testing.assert_allclose(m.op2_results.force.cquad4_force[2].data, data_t, rtol=1e-5)

        md_obj = RealPlateBilinearForceArray.add_modal_case(
            'OEF1X', 'CQUAD4-144', element_node, data_t, isubcase=3,
            modes=modes, eigns=eigns, freqs=freqs
        )
        m = self._roundtrip(md_obj, 'OEF1X', size=4)
        np.testing.assert_allclose(m.op2_results.force.cquad4_force[3].data, data_t, rtol=1e-5)

    def test_complex_plate_and_bush_cases(self):
        freqs = np.array([10.0, 20.0], dtype='float32')
        modes = np.array([1, 2], dtype='int32')
        eigrs = np.array([-0.1, -0.2], dtype='float32')
        eigis = np.array([62.8, 125.6], dtype='float32')

        # ComplexPlateForceArray
        eids = np.array([1, 2], dtype='int32')
        pf_data = (np.arange(32, dtype='float32') + 1j * np.arange(32, dtype='float32')).reshape(2, 2, 8)
        pf_obj = ComplexPlateForceArray.add_freq_case('OEF1X', 'CQUAD4-33', eids, pf_data, isubcase=1, freqs=freqs)
        for size in (4, 8):
            m = self._roundtrip(pf_obj, 'OEF1X', size=size)
            np.testing.assert_allclose(m.op2_results.force.cquad4_force[1].data, pf_data, rtol=1e-5)
        pf_cm = ComplexPlateForceArray.add_complex_modes_case(
            'OEF1X', 'CQUAD4-33', eids, pf_data, isubcase=2, modes=modes, eigrs=eigrs, eigis=eigis
        )
        m = self._roundtrip(pf_cm, 'OEF1X', size=4)
        np.testing.assert_allclose(m.op2_results.force.cquad4_force[2].data, pf_data, rtol=1e-5)

        # ComplexPlate2ForceArray
        en = np.array([[10, 0], [10, 1], [10, 2], [10, 3], [10, 4]], dtype='int32')
        pf2_data = (np.arange(80, dtype='float32') + 0.5j * np.arange(80, dtype='float32')).reshape(2, 5, 8)
        pf2_obj = ComplexPlate2ForceArray.add_freq_case('OEF1X', 'CQUAD4-144', en, pf2_data, isubcase=1, freqs=freqs)
        m = self._roundtrip(pf2_obj, 'OEF1X', size=4)
        np.testing.assert_allclose(m.op2_results.force.cquad4_force[1].data, pf2_data, rtol=1e-5)

        # ComplexCBushStressArray / ComplexCBushStrainArray
        b_data = (np.arange(24, dtype='float32') + 2j * np.arange(24, dtype='float32')).reshape(2, 2, 6)
        for cls, tname, attr_group, attr_name in (
            (ComplexCBushStressArray, 'OES1C', 'stress', 'cbush_stress'),
            (ComplexCBushStrainArray, 'OSTR1C', 'strain', 'cbush_strain'),
        ):
            b_obj = cls.add_freq_case(tname, 'CBUSH', eids, b_data, isubcase=1, freqs=freqs)
            for size in (4, 8):
                m = self._roundtrip(b_obj, tname, size=size)
                got = getattr(getattr(m.op2_results, attr_group), attr_name)[1]
                np.testing.assert_allclose(got.data, b_data, rtol=1e-5)

    def test_strain_energy_modal_transient_freq_cases(self):
        eids = np.array([1, 2], dtype='int32')
        data = np.array([[[10.0], [30.0]], [[20.0], [80.0]]], dtype='float32')
        modes = np.array([1, 2], dtype='int32')
        eigns = np.array([100.0, 400.0], dtype='float32')
        cycles = np.sqrt(eigns) / (2.0 * np.pi)
        times = np.array([0.0, 0.1], dtype='float32')
        freqs = np.array([10.0, 20.0], dtype='float32')

        md = RealStrainEnergyArray.add_modal_case(
            'ONRGY1', 'CBUSH', eids, data, isubcase=1, modes=modes, eigns=eigns, cycles=cycles
        )
        for size in (4, 8):
            m = self._roundtrip(md, 'ONRGY1', size=size)
            got = m.op2_results.strain_energy.cbush_strain_energy[1]
            np.testing.assert_allclose(got.data[:, :2, 0], data[:, :, 0], rtol=1e-5)

        tr = RealStrainEnergyArray.add_transient_case(
            'ONRGY1', 'CQUAD4', eids, data, isubcase=2, times=times
        )
        m = self._roundtrip(tr, 'ONRGY1', size=4)
        np.testing.assert_allclose(m.op2_results.strain_energy.cquad4_strain_energy[2].data[:, :2, 0], data[:, :, 0], rtol=1e-5)

        fr = RealStrainEnergyArray.add_freq_case(
            'ONRGY1', 'CTETRA', eids, data, isubcase=3, freqs=freqs
        )
        m = self._roundtrip(fr, 'ONRGY1', size=4)
        np.testing.assert_allclose(m.op2_results.strain_energy.ctetra_strain_energy[3].data[:, :2, 0], data[:, :, 0], rtol=1e-5)

    def test_composite_strength_ratio_cases(self):
        el = np.array([[100, 1], [100, 2]], dtype='int32')
        ftf = np.array([['HILL', ''], ['HILL', '']], dtype='U8')
        data_s = np.array([[[2.5, 0.1, 10.0], [1.8, 0.2, 5.0]]], dtype='float32')
        obj = RealCompositePlateStressStrengthRatioArray.add_static_case(
            'OEFIT', 'CQUAD4', el, ftf, data_s, isubcase=1
        )
        self.assertEqual(obj.element_type, 95)
        self.assertEqual(obj.nelements, 1)
        np.testing.assert_allclose(obj.data, data_s)

    def test_stream_writer_auto_table_grouping(self):
        eids = np.array([10, 20], dtype='int32')
        bush_f1 = RealCBushForceArray.add_static_case(
            'OEF1X', 'CBUSH', eids, np.ones((1, 2, 6), dtype='float32'), isubcase=1
        )
        en = np.array([[10, 0], [10, 1], [10, 2], [10, 3], [10, 4]], dtype='int32')
        plate_f1 = RealPlateBilinearForceArray.add_static_case(
            'OEF1X', 'CQUAD4-144', en, np.full((1, 5, 8), 2.0, dtype='float32'), isubcase=1
        )
        bush_f2 = RealCBushForceArray.add_static_case(
            'OEF1X', 'CBUSH', eids, np.full((1, 2, 6), 3.0, dtype='float32'), isubcase=2
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            op2_path = os.path.join(tmpdir, 'grouped.op2')
            with OP2StreamWriter(op2_path, nastran_format='nx', size=8, debug=False) as w:
                w.write(bush_f1)
                w.write(plate_f1)  # same (subcase=1, 'OEF1X') -> merged into 1 table
                w.write(bush_f2)   # new subcase=2 -> closes SC1 OEF1X, opens SC2 OEF1X
            self.assertEqual(w.table_names, ['OEF1X', 'OEF1X'])
            self.assertEqual(w.total_case_count, 3)
            m = read_op2(op2_path, debug=False)
            np.testing.assert_allclose(m.op2_results.force.cbush_force[1].data, 1.0)
            np.testing.assert_allclose(m.op2_results.force.cquad4_force[1].data, 2.0)
            np.testing.assert_allclose(m.op2_results.force.cbush_force[2].data, 3.0)

    def test_stream_writer_variadic_write_prunes_within_subcase_only(self):
        eids = np.array([10, 20], dtype='int32')
        en = np.array([[10, 0], [10, 1], [10, 2], [10, 3], [10, 4]], dtype='int32')
        # SC1: [OEF1X, OSTR1X, OES1X, OES1X, OEF1X] -> pruned to [OEF1X, OSTR1X, OES1X]
        oef1_a = RealCBushForceArray.add_static_case(
            'OEF1X', 'CBUSH', eids, np.full((1, 2, 6), 1.0, dtype='float32'), isubcase=1
        )
        ostr1 = RealBushStrainArray.add_static_case(
            'OSTR1X', 'CBUSH', eids, np.full((1, 2, 6), 2.0, dtype='float32'), isubcase=1
        )
        oes1_a = RealBushStressArray.add_static_case(
            'OES1X', 'CBUSH', eids, np.full((1, 2, 6), 3.0, dtype='float32'), isubcase=1
        )
        oef1_b = RealPlateBilinearForceArray.add_static_case(
            'OEF1X', 'CQUAD4-144', en, np.full((1, 5, 8), 4.0, dtype='float32'), isubcase=1
        )
        # SC2: [OEF1X] -> must NOT compress into SC1's OEF1X
        oef2 = RealCBushForceArray.add_static_case(
            'OEF1X', 'CBUSH', eids, np.full((1, 2, 6), 5.0, dtype='float32'), isubcase=2
        )

        with tempfile.TemporaryDirectory() as tmpdir:
            op2_path = os.path.join(tmpdir, 'pruned.op2')
            with OP2StreamWriter(op2_path, nastran_format='nx', size=8, debug=False) as w:
                # Pass SC2 before SC1 to verify ascending subcase ordering + pruning within SC1
                n = w.write_results(oef2, oef1_a, ostr1, oes1_a, oef1_b)
            self.assertEqual(n, 5)
            self.assertEqual(w.table_names, ['OEF1X', 'OSTR1X', 'OES1X', 'OEF1X'])
            self.assertEqual(w.total_case_count, 5)
            m = read_op2(op2_path, debug=False)
            np.testing.assert_allclose(m.op2_results.force.cbush_force[1].data, 1.0)
            np.testing.assert_allclose(m.op2_results.strain.cbush_strain[1].data, 2.0)
            np.testing.assert_allclose(m.op2_results.stress.cbush_stress[1].data, 3.0)
            np.testing.assert_allclose(m.op2_results.force.cquad4_force[1].data, 4.0)
            np.testing.assert_allclose(m.op2_results.force.cbush_force[2].data, 5.0)

        # Objects without isubcase (e.g. LAMA with isubcase=None) default to 0 and move to front
        from pyNastran.op2.tables.lama_eigenvalues.lama_objects import RealEigenvalues
        lama = RealEigenvalues('MODE', table_name='LAMA', nmodes=1)
        lama.mode = np.array([1], dtype='int32')
        lama.extraction_order = np.array([1], dtype='int32')
        lama.eigenvalues = np.array([100.0], dtype='float32')
        lama.radians = np.array([10.0], dtype='float32')
        lama.cycles = np.array([10.0 / (2.0 * np.pi)], dtype='float32')
        lama.generalized_mass = np.array([1.0], dtype='float32')
        lama.generalized_stiffness = np.array([100.0], dtype='float32')
        with tempfile.TemporaryDirectory() as tmpdir:
            op2_path = os.path.join(tmpdir, 'lama_first.op2')
            with OP2StreamWriter(op2_path, nastran_format='msc', size=4, debug=False) as w:
                w.write_results(oef2, oef1_a, lama)
            self.assertEqual(w.table_names, ['LAMA', 'OEF1X', 'OEF1X'])

    def test_matrix_write_op2_and_stream_writer(self):
        from pyNastran.op2.result_objects.matrix import Matrix
        arr = np.array([[2.0, -1.0, 0.0], [-1.0, 2.0, -1.0], [0.0, -1.0, 2.0]], dtype='float64')
        mat = Matrix('KGG', form=6, data=arr)
        eids = np.array([10, 20], dtype='int32')
        oef1 = RealCBushForceArray.add_static_case(
            'OEF1X', 'CBUSH', eids, np.ones((1, 2, 6), dtype='float32'), isubcase=1
        )
        for size in (4, 8):
            fmt = 'nx' if size == 8 else 'msc'
            with tempfile.TemporaryDirectory() as tmpdir:
                op2_path = os.path.join(tmpdir, f'mat_{size}.op2')
                with OP2StreamWriter(op2_path, nastran_format=fmt, size=size, debug=False) as w:
                    w.write_results(oef1, mat)  # Matrix has no isubcase -> sid=0 -> written first
                    w.write(Matrix('MGG', form=6, data=arr * 2.0))
                self.assertEqual(w.table_names, ['KGG', 'OEF1X', 'MGG'])
                m = read_op2(op2_path, debug=False)
                np.testing.assert_allclose(m.matrices['KGG'].data.toarray(), arr)
                np.testing.assert_allclose(m.matrices['MGG'].data.toarray(), arr * 2.0)
                np.testing.assert_allclose(m.op2_results.force.cbush_force[1].data, 1.0)


if __name__ == '__main__':
    unittest.main()
