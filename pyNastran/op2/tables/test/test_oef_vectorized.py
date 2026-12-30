"""Unit tests for vectorized OEF OP2 readers and writers (SORT1 & SORT2, 32-bit & 64-bit)."""
from __future__ import annotations
import io
import os
import tempfile
import unittest
from types import SimpleNamespace

import numpy as np

from pyNastran.op2.op2 import OP2, read_op2
from pyNastran.op2.op2_interface.sort_bits import SortBits
from pyNastran.op2.tables.oes_stressStrain.real.oes_objects import (
    set_transient_case, set_freq_case, set_element_case,
)
from pyNastran.op2.tables.oef_forces.oef_force_objects import (
    oef_real_data_code, oef_complex_data_code,
    RealSpringForceArray, RealDamperForceArray,
    RealRodForceArray, RealCShearForceArray,
    RealCBarForceArray, RealCBar100ForceArray,
    RealCBeamForceArray, RealPlateBilinearForceArray,
    RealCBushForceArray, RealSolidPressureForceArray,
    FailureIndicesArray,
)
from pyNastran.op2.tables.oef_forces.oef_complex_force_objects import (
    ComplexCBeamForceArray, ComplexCBushForceArray,
    ComplexCBendForceArray, ComplexSolidPressureForceArray,
)
from pyNastran.op2.tables.oef_forces.oef_thermal_objects import (
    Real1DHeatFluxArray, RealHeatFlux_2D_3DArray, RealChbdyHeatFluxArray,
)
from pyNastran.op2.tables.oef_forces.utils_cbush import oef_cbush
from pyNastran.op2.tables.oef_forces.utils_shells_nodal import oef_shells_nodal


def _make_real_oef(cls, element_name: str, element_type: int, num_wide: int,
                   eids: np.ndarray, data: np.ndarray, times: np.ndarray,
                   is_sort1: bool, thermal: int = 0):
    table_name = 'OEF1X' if is_sort1 else 'OEF2'
    dc = oef_real_data_code(table_name, element_name, num_wide,
                            is_sort1=is_sort1, is_msc=False)
    dc['element_type'] = element_type
    dc['thermal'] = thermal
    return set_transient_case(cls, is_sort1, 1, dc, set_element_case, (eids, data), times)


def _make_complex_oef(cls, element_name: str, element_type: int, num_wide: int,
                      eids: np.ndarray, data: np.ndarray, freqs: np.ndarray,
                      is_sort1: bool):
    table_name = 'OEF1X' if is_sort1 else 'OEF2'
    dc = oef_complex_data_code(table_name, element_name, num_wide,
                               is_sort1=is_sort1, is_msc=False)
    dc['element_type'] = element_type
    dc['format_code'] = 2
    return set_freq_case(cls, is_sort1, 1, dc, set_element_case, (eids, data), freqs)


def _make_cbeam_data_code(is_sort1: bool, is_complex: bool) -> dict:
    table_name = 'OEF1X' if is_sort1 else 'OEF2'
    num_wide = 177 if is_complex else 100
    fn = oef_complex_data_code if is_complex else oef_real_data_code
    dc = fn(table_name, 'CBEAM', num_wide, is_sort1=is_sort1, is_msc=False)
    dc['element_type'] = 2
    dc['format_code'] = 2 if is_complex else 1
    dc['analysis_code'] = 5 if is_complex else 6
    dc['approach_code'] = (52 if is_complex else 62)
    dc['nonlinear_factor'] = 10.0 if is_complex else 0.0
    dc['data_names'] = ['freq'] if is_complex else ['time']
    dc['name'] = 'freq' if is_complex else 'time'
    dc['analysis_method'] = 'freq' if is_complex else 'time'
    dc['sort_bits'] = SortBits.add_from_sort_code(dc['sort_code'], is_table_1=is_sort1)
    return dc


def _build_real_cbeam(times: np.ndarray, element_node: np.ndarray,
                      data: np.ndarray, is_sort1: bool) -> RealCBeamForceArray:
    dc = _make_cbeam_data_code(is_sort1=is_sort1, is_complex=False)
    obj = RealCBeamForceArray(dc, is_sort1=True, isubcase=1, dt=times[0])
    obj.apply_data_code()
    obj.is_built = True
    obj.ntimes = len(times)
    obj.nelements = len(np.unique(element_node[:, 0]))
    obj.ntotal = len(element_node)
    obj._times = times.copy()
    obj.times = times.copy()
    obj.element = element_node[:, 0].copy()
    obj.element_node = element_node.copy()
    obj.data = data.copy()
    return obj


def _build_complex_cbeam(freqs: np.ndarray, element_node: np.ndarray,
                         data: np.ndarray, is_sort1: bool) -> ComplexCBeamForceArray:
    dc = _make_cbeam_data_code(is_sort1=is_sort1, is_complex=True)
    obj = ComplexCBeamForceArray(dc, is_sort1=True, isubcase=1, dt=freqs[0])
    obj.apply_data_code()
    obj.is_built = True
    obj.ntimes = len(freqs)
    obj.nelements = len(np.unique(element_node[:, 0]))
    obj.ntotal = len(element_node)
    obj._times = freqs.copy()
    obj.freqs = freqs.copy()
    obj.element = element_node[:, 0].copy()
    obj.element_node = element_node.copy()
    obj.data = data.copy()
    return obj


def _roundtrip(model: OP2, size: int, use_vector: bool = True) -> OP2:
    with tempfile.TemporaryDirectory() as tmpdir:
        path = os.path.join(tmpdir, f'test_{size}.op2')
        model.write_op2(path, size=size)
        op2 = OP2(debug=False)
        op2.use_vector = use_vector
        op2.read_op2(path)
        return op2


class TestOEFVectorized(unittest.TestCase):
    """Comprehensive tests for vectorized OEF readers and writers."""

    def test_real_simple_element_forces_sort1_and_sort2(self):
        """Tests enabled vectorized SORT1 & SORT2 write_op2 for spring/damper, rod, shear, cbar, cbar100, cbush."""
        rng = np.random.default_rng(101)
        times = np.array([0.0, 0.2, 0.5], dtype='float32')
        ntimes = len(times)
        eids = np.array([10, 20, 30], dtype='int32')

        for is_sort1 in (True, False):
            for size in (4, 8):
                model = OP2(debug=False, mode='nx')
                force = model.op2_results.force
                force.celas1_force[1] = _make_real_oef(
                    RealSpringForceArray, 'CELAS1', 11, 2, eids,
                    rng.standard_normal((ntimes, 3, 1)).astype('float32'), times, is_sort1)
                force.cdamp1_force[1] = _make_real_oef(
                    RealDamperForceArray, 'CDAMP1', 20, 2, eids,
                    rng.standard_normal((ntimes, 3, 1)).astype('float32'), times, is_sort1)
                force.crod_force[1] = _make_real_oef(
                    RealRodForceArray, 'CROD', 1, 3, eids,
                    rng.standard_normal((ntimes, 3, 2)).astype('float32'), times, is_sort1)
                force.cshear_force[1] = _make_real_oef(
                    RealCShearForceArray, 'CSHEAR', 4, 17, eids,
                    rng.standard_normal((ntimes, 3, 16)).astype('float32'), times, is_sort1)
                force.cbar_force[1] = _make_real_oef(
                    RealCBarForceArray, 'CBAR', 34, 9, eids,
                    rng.standard_normal((ntimes, 3, 8)).astype('float32'), times, is_sort1)
                force.cbush_force[1] = _make_real_oef(
                    RealCBushForceArray, 'CBUSH', 102, 7, eids,
                    rng.standard_normal((ntimes, 3, 6)).astype('float32'), times, is_sort1)

                # RealCBar100ForceArray (etype=100, num_wide=8, 7 components; SORT1 only)
                if is_sort1:
                    model_bar100 = OP2(debug=False, mode='nx')
                    bar100_eids = np.array([101, 102], dtype='int32')
                    bar100_data = rng.standard_normal((ntimes, 2, 7)).astype('float32')
                    bar100_data[:, :, 0] = np.array([0.0, 0.5], dtype='float32')
                    model_bar100.op2_results.force.cbar_force[1] = _make_real_oef(
                        RealCBar100ForceArray, 'CBAR', 100, 8, bar100_eids,
                        bar100_data, times, is_sort1=True)

                    op2_b100 = _roundtrip(model_bar100, size=size)
                    res_b100 = op2_b100.op2_results.force.cbar_force[1]
                    orig_b100 = model_bar100.op2_results.force.cbar_force[1]
                    np.testing.assert_array_equal(res_b100.element, orig_b100.element)
                    np.testing.assert_allclose(res_b100._times, orig_b100._times, rtol=1e-6)
                    np.testing.assert_allclose(res_b100.data, orig_b100.data, rtol=1e-5, atol=1e-6)

                op2_out = _roundtrip(model, size=size)
                for attr in ('celas1_force', 'cdamp1_force', 'crod_force',
                             'cshear_force', 'cbar_force', 'cbush_force'):
                    orig = getattr(force, attr)[1]
                    res = getattr(op2_out.op2_results.force, attr)[1]
                    np.testing.assert_array_equal(res.element, orig.element)
                    np.testing.assert_allclose(res._times, orig._times, rtol=1e-6)
                    np.testing.assert_allclose(res.data, orig.data, rtol=1e-5, atol=1e-6)

    def test_real_and_complex_cbeam_arbitrary_stations(self):
        """Tests RealCBeamForceArray and ComplexCBeamForceArray with 2, 5, and 11 stations."""
        rng = np.random.default_rng(202)
        times = np.array([0.0, 0.25], dtype='float32')
        freqs = np.array([10.0, 25.0], dtype='float32')

        # Element 10: 2 stations; Element 20: 5 stations; Element 30: 11 stations
        rows = [
            (10, 101, 0.0), (10, 102, 1.0),
            (20, 201, 0.0), (20, 0, 0.25), (20, 0, 0.5), (20, 0, 0.75), (20, 202, 1.0),
            (30, 301, 0.0),
            (30, 0, 0.1), (30, 0, 0.2), (30, 0, 0.3), (30, 0, 0.4), (30, 0, 0.5),
            (30, 0, 0.6), (30, 0, 0.7), (30, 0, 0.8), (30, 0, 0.9),
            (30, 302, 1.0),
        ]
        en = np.array([(r[0], r[1]) for r in rows], dtype='int32')
        sd = np.array([r[2] for r in rows], dtype='float32')
        nrows = len(rows)

        real_data = rng.standard_normal((len(times), nrows, 8)).astype('float32')
        real_data[:, :, 0] = sd[np.newaxis, :]

        cplx_data = (rng.standard_normal((len(freqs), nrows, 8)) +
                     1j * rng.standard_normal((len(freqs), nrows, 8))).astype('complex64')
        cplx_data[:, :, 0] = sd[np.newaxis, :]  # sd is real

        for is_sort1 in (True, False):
            for size in (4, 8):
                # Real CBEAM
                m_real = OP2(debug=False, mode='nx')
                m_real.op2_results.force.cbeam_force[1] = _build_real_cbeam(
                    times, en, real_data, is_sort1=is_sort1)
                out_real = _roundtrip(m_real, size=size)
                res_r = out_real.op2_results.force.cbeam_force[1]
                np.testing.assert_array_equal(res_r.element_node, en)
                np.testing.assert_allclose(res_r._times, times, rtol=1e-6)
                np.testing.assert_allclose(res_r.data, real_data, rtol=1e-5, atol=1e-6)

                # Complex CBEAM
                m_cplx = OP2(debug=False, mode='nx')
                m_cplx.op2_results.force.cbeam_force[1] = _build_complex_cbeam(
                    freqs, en, cplx_data, is_sort1=is_sort1)
                out_cplx = _roundtrip(m_cplx, size=size)
                res_c = out_cplx.op2_results.force.cbeam_force[1]
                self.assertTrue(res_c.is_sort1)
                self.assertEqual(res_c.nelements, 3)
                np.testing.assert_array_equal(res_c.element_node, en)
                np.testing.assert_allclose(res_c._times, freqs, rtol=1e-6)
                np.testing.assert_allclose(res_c.data, cplx_data, rtol=1e-5, atol=1e-6)

    def test_complex_cbeam_finalize_sets_sort1(self):
        """Verifies ComplexCBeamForceArray.finalize() calls set_as_sort1()."""
        dc = _make_cbeam_data_code(is_sort1=False, is_complex=True)
        obj = ComplexCBeamForceArray(dc, is_sort1=False, isubcase=1, dt=10)
        obj.apply_data_code()
        obj.ntimes = 1
        obj.ntotal = 2 * 11
        obj.nelements = 2 * 11
        obj.build()
        self.assertTrue(obj.is_sort2)
        obj.element[:] = 10
        obj.element_node[0] = [10, 101]
        obj.element_node[10] = [10, 102]
        obj.data[:, 0, 0] = 0.0
        obj.data[:, 10, 0] = 1.0
        obj.finalize()
        self.assertTrue(obj.is_sort1)
        self.assertEqual(obj.nelements, 1)
        self.assertEqual(obj.data.shape[1], 2)

    def test_real_plate_bilinear_sort1_and_sort2(self):
        """Tests RealPlateBilinearForceArray SORT1 & SORT2 roundtrip with is_op2_sort2."""
        rng = np.random.default_rng(303)
        times = np.array([0.0, 0.1, 0.2], dtype='float32')
        en = np.array([
            [100, 0], [100, 1], [100, 2], [100, 3], [100, 4],
            [200, 0], [200, 5], [200, 6], [200, 7], [200, 8],
        ], dtype='int32')
        data = rng.standard_normal((len(times), len(en), 8)).astype('float32')

        for is_sort1 in (True, False):
            for size in (4, 8):
                table_name = 'OEF1X' if is_sort1 else 'OEF2'
                dc = oef_real_data_code(table_name, 'CQUAD4', 47,
                                        is_sort1=is_sort1, is_msc=False)
                dc['element_type'] = 144
                dc['analysis_code'] = 6
                dc['approach_code'] = 62
                dc['nonlinear_factor'] = 0.0
                dc['data_names'] = ['time']
                dc['name'] = 'time'
                dc['sort_bits'] = SortBits.add_from_sort_code(dc['sort_code'], is_table_1=is_sort1)

                obj = RealPlateBilinearForceArray(dc, is_sort1=True, isubcase=1, dt=0.0)
                obj.apply_data_code()
                obj.is_built = True
                obj.ntimes = len(times)
                obj.nelements = 2
                obj.ntotal = len(en)
                obj._times = times.copy()
                obj.times = times.copy()
                obj.element_node = en.copy()
                obj.data = data.copy()

                model = OP2(debug=False, mode='nx')
                model.op2_results.force.cquad4_force[1] = obj
                out = _roundtrip(model, size=size)
                res = out.op2_results.force.cquad4_force[1]
                np.testing.assert_array_equal(res.element_node, en)
                np.testing.assert_allclose(res._times, times, rtol=1e-6)
                np.testing.assert_allclose(res.data, data, rtol=1e-5, atol=1e-6)

    def test_complex_force_moment_build_and_roundtrip(self):
        """Tests ComplexForceMomentArray.build() integer division and SORT2 swap + OP2 roundtrip."""
        dc = oef_complex_data_code('OEF2', 'CBUSH', 13, is_sort1=False, is_msc=False)
        dc['element_type'] = 102
        dc['format_code'] = 2
        dc['analysis_code'] = 5
        dc['nonlinear_factor'] = 10
        dc['data_names'] = ['element_id']
        dc['element_id'] = 10
        dc['name'] = 'element_id'
        dc['analysis_method'] = 'freq'
        dc['sort_bits'] = SortBits.add_from_sort_code(dc['sort_code'], is_table_1=False)
        obj = ComplexCBushForceArray(dc, is_sort1=False, isubcase=1, dt=10)
        obj.apply_data_code()
        obj.ntimes = 2      # 2 elements in SORT2 pass 1
        obj.ntotal = 3      # 3 frequencies
        obj.nelements = 6
        obj.build()
        self.assertIsInstance(obj.nelements, int)
        self.assertEqual(obj.ntimes, 3)
        self.assertEqual(obj.nelements, 2)
        self.assertEqual(obj.data.shape, (3, 2, 6))

        rng = np.random.default_rng(404)
        freqs = np.array([10.0, 20.0, 30.0], dtype='float32')
        eids = np.array([501, 502], dtype='int32')
        cdata = (rng.standard_normal((3, 2, 6)) + 1j * rng.standard_normal((3, 2, 6))).astype('complex64')
        for is_sort1 in (True, False):
            for size in (4, 8):
                model = OP2(debug=False, mode='nx')
                model.op2_results.force.cbush_force[1] = _make_complex_oef(
                    ComplexCBushForceArray, 'CBUSH', 102, 13, eids, cdata, freqs, is_sort1)
                out = _roundtrip(model, size=size)
                res = out.op2_results.force.cbush_force[1]
                np.testing.assert_array_equal(res.element, eids)
                np.testing.assert_allclose(res._times, freqs, rtol=1e-6)
                np.testing.assert_allclose(res.data, cdata, rtol=1e-5, atol=1e-6)

    def test_complex_cbend_write_op2_sort1_and_sort2(self):
        """Tests ComplexCBendForceArray vectorized write_op2 (SORT1 & SORT2, 32-bit & 64-bit)."""
        rng = np.random.default_rng(505)
        freqs = np.array([5.0, 15.0, 25.0], dtype='float32')
        en = np.array([[6901, 10, 11], [6902, 11, 12]], dtype='int32')
        cdata = (rng.standard_normal((3, 2, 12)) + 1j * rng.standard_normal((3, 2, 12))).astype('complex64')

        for is_sort1 in (True, False):
            for size in (4, 8):
                table_name = 'OEF1X' if is_sort1 else 'OEF2'
                dc = oef_complex_data_code(table_name, 'CBEND', 27,
                                           is_sort1=is_sort1, is_msc=False)
                dc['element_type'] = 69
                dc['format_code'] = 2
                dc['analysis_code'] = 5
                dc['approach_code'] = 52
                dc['nonlinear_factor'] = 5.0
                dc['data_names'] = ['freq']
                dc['name'] = 'freq'
                dc['sort_bits'] = SortBits.add_from_sort_code(dc['sort_code'], is_table_1=is_sort1)

                obj = ComplexCBendForceArray(dc, is_sort1=True, isubcase=1, dt=5.0)
                obj.apply_data_code()
                obj.is_built = True
                obj.ntimes = len(freqs)
                obj.nelements = 2
                obj.ntotal = 2
                obj._times = freqs.copy()
                obj.freqs = freqs.copy()
                obj.element_node = en.copy()
                obj.data = cdata.copy()

                model = OP2(debug=False, mode='nx')
                model.op2_results.force.cbend_force[1] = obj
                out = _roundtrip(model, size=size)
                res = out.op2_results.force.cbend_force[1]
                np.testing.assert_array_equal(res.element_node, en)
                np.testing.assert_allclose(res._times, freqs, rtol=1e-6)
                np.testing.assert_allclose(res.data, cdata, rtol=1e-5, atol=1e-6)

    def test_solid_pressure_real_and_complex_including_etype_79(self):
        """Tests RealSolidPressureForceArray & ComplexSolidPressureForceArray SORT1 & SORT2, 32/64-bit, etype 76-79."""
        rng = np.random.default_rng(606)
        times = np.array([0.0, 0.1, 0.2], dtype='float32')
        freqs = np.array([10.0, 20.0, 30.0], dtype='float32')
        eids = np.array([701, 702], dtype='int32')
        rdata = rng.standard_normal((3, 2, 7)).astype('float32')
        cdata = (rng.standard_normal((3, 2, 7)) + 1j * rng.standard_normal((3, 2, 7))).astype('complex64')
        cdata[:, :, 6] = cdata[:, :, 6].real  # pressure has zero imaginary part in OP2

        for etype, ename, attr in (
            (76, 'CHEXPR', 'chexa_pressure_force'),
            (79, 'CPYRAM', 'cpyram_pressure_force'),
        ):
            for is_sort1 in (True, False):
                for size in (4, 8):
                    # Real
                    m_r = OP2(debug=False, mode='nx')
                    getattr(m_r.op2_results.force, attr)[1] = _make_real_oef(
                        RealSolidPressureForceArray, ename, etype, 10, eids, rdata, times, is_sort1)
                    out_r_vec = _roundtrip(m_r, size=size, use_vector=True)
                    out_r_sca = _roundtrip(m_r, size=size, use_vector=False)
                    for out_r in (out_r_vec, out_r_sca):
                        res_r = getattr(out_r.op2_results.force, attr)[1]
                        np.testing.assert_array_equal(res_r.element, eids)
                        np.testing.assert_allclose(res_r._times, times, rtol=1e-6)
                        np.testing.assert_allclose(res_r.data, rdata, rtol=1e-5, atol=1e-6)

                    # Complex
                    m_c = OP2(debug=False, mode='nx')
                    getattr(m_c.op2_results.force, attr)[1] = _make_complex_oef(
                        ComplexSolidPressureForceArray, ename, etype, 16, eids, cdata, freqs, is_sort1)
                    out_c_vec = _roundtrip(m_c, size=size, use_vector=True)
                    out_c_sca = _roundtrip(m_c, size=size, use_vector=False)
                    for out_c in (out_c_vec, out_c_sca):
                        res_c = getattr(out_c.op2_results.force, attr)[1]
                        np.testing.assert_array_equal(res_c.element, eids)
                        np.testing.assert_allclose(res_c._times, freqs, rtol=1e-6)
                        np.testing.assert_allclose(res_c.data, cdata, rtol=1e-5, atol=1e-6)

    def test_failure_indices_32bit_and_64bit_vectorized_read(self):
        """Tests FailureIndicesArray 32-bit and 64-bit vectorized SORT1 read vs scalar read."""
        times = np.array([0.0, 1.0], dtype='float32')
        elayer = np.array([[10, 1], [10, 2], [10, 3], [20, 1], [20, 2]], dtype='int32')
        ft = np.array(['TSAI-WU', 'TSAI-WU', 'TSAI-WU', 'HOFFMAN', 'HILL'], dtype='U8')
        data = np.array([
            [[0.1, 0.01, np.nan], [0.2, 0.02, np.nan], [0.3, 0.03, 0.3],
             [0.4, 0.04, np.nan], [0.5, 0.05, 0.5]],
            [[0.15, 0.015, np.nan], [0.25, 0.025, np.nan], [0.35, 0.035, 0.35],
             [0.45, 0.045, np.nan], [0.55, 0.055, 0.55]],
        ], dtype='float32')

        dc = oef_real_data_code('OEF1X', 'QUAD4LC', 9, is_sort1=True, is_msc=False)
        dc['table_name'] = 'OEFIT'
        dc['table_code'] = 25
        dc['tCode'] = 25
        dc['element_type'] = 95
        dc['analysis_code'] = 6
        dc['approach_code'] = 62
        dc['nonlinear_factor'] = 0.0
        dc['data_names'] = ['time']
        dc['name'] = 'time'
        dc['sort_bits'] = SortBits.add_from_sort_code(dc['sort_code'], is_table_1=True)

        obj = FailureIndicesArray(dc, is_sort1=True, isubcase=1, dt=0.0)
        obj.apply_data_code()
        obj.is_built = True
        obj.ntimes = 2
        obj.nelements = 5
        obj.ntotal = 5
        obj._times = times.copy()
        obj.times = times.copy()
        obj.element_layer = elayer.copy()
        obj.failure_theory = ft.copy()
        obj.data = data.copy()

        model = OP2(debug=False, mode='nx')
        model.op2_results.failure_indices.cquad4_composite_force[1] = obj

        for size in (4, 8):
            out_vec = _roundtrip(model, size=size, use_vector=True)
            out_sca = _roundtrip(model, size=size, use_vector=False)
            res_v = out_vec.op2_results.failure_indices.cquad4_composite_force[1]
            res_s = out_sca.op2_results.failure_indices.cquad4_composite_force[1]
            np.testing.assert_array_equal(res_v.element_layer, elayer)
            np.testing.assert_array_equal(res_v.failure_theory, ft)
            np.testing.assert_array_equal(res_v.failure_theory, res_s.failure_theory)
            np.testing.assert_allclose(res_v.data, data, rtol=1e-5, equal_nan=True)
            np.testing.assert_allclose(res_v.data, res_s.data, rtol=1e-5, equal_nan=True)

    def test_thermal_2d_3d_and_chbdy_sort2_vectorized_read(self):
        """Tests vectorized SORT2 read for RealHeatFlux_2D_3DArray (2D & 3D) and RealChbdyHeatFluxArray."""
        rng = np.random.default_rng(707)
        times = np.array([0.0, 5.0, 10.0], dtype='float32')
        eids = np.array([101, 102], dtype='int32')
        data_2d = rng.standard_normal((3, 2, 6)).astype('float32')
        data_3d = rng.standard_normal((3, 2, 6)).astype('float32')
        data_chbdy = rng.standard_normal((3, 2, 5)).astype('float32')

        for size in (4, 8):
            model = OP2(debug=False, mode='nx')
            tl = model.op2_results.thermal_load

            obj_2d = _make_real_oef(RealHeatFlux_2D_3DArray, 'CQUAD4', 33, 9,
                                    eids, data_2d, times, is_sort1=False, thermal=1)
            obj_2d.element_data_type = np.array(['QUAD4', 'QUAD4'], dtype='U8')
            tl.cquad4_thermal_load[1] = obj_2d

            obj_3d = _make_real_oef(RealHeatFlux_2D_3DArray, 'CHEXA', 67, 10,
                                    eids, data_3d, times, is_sort1=False, thermal=1)
            obj_3d.element_data_type = np.array(['HEXA', 'HEXA'], dtype='U8')
            tl.chexa_thermal_load[1] = obj_3d

            obj_chbdy = _make_real_oef(RealChbdyHeatFluxArray, 'CHBDYE', 107, 8,
                                       eids, data_chbdy, times, is_sort1=False, thermal=1)
            obj_chbdy.element_type = np.array(['CHBDYE', 'CHBDYE'], dtype='U8')
            tl.chbdye_thermal_load[1] = obj_chbdy

            out_vec = _roundtrip(model, size=size, use_vector=True)
            out_sca = _roundtrip(model, size=size, use_vector=False)

            for attr, orig_data, expected_etype, etype_attr in (
                ('cquad4_thermal_load', data_2d, ['QUAD4', 'QUAD4'], 'element_data_type'),
                ('chexa_thermal_load', data_3d, ['HEXA', 'HEXA'], 'element_data_type'),
                ('chbdye_thermal_load', data_chbdy, ['CHBDYE', 'CHBDYE'], 'element_type'),
            ):
                res_v = getattr(out_vec.op2_results.thermal_load, attr)[1]
                res_s = getattr(out_sca.op2_results.thermal_load, attr)[1]
                np.testing.assert_array_equal(res_v.element, eids)
                np.testing.assert_array_equal(getattr(res_v, etype_attr), expected_etype)
                np.testing.assert_array_equal(getattr(res_v, etype_attr), getattr(res_s, etype_attr))
                np.testing.assert_allclose(res_v._times, times, rtol=1e-6)
                np.testing.assert_allclose(res_v.data, orig_data, rtol=1e-5, atol=1e-6)
                np.testing.assert_allclose(res_v.data, res_s.data, rtol=1e-5, atol=1e-6)

    def test_multichunk_sort1_cbush_and_shells_nodal_do_not_overwrite(self):
        """Verifies utils_cbush and utils_shells_nodal increment obj.itotal & obj.ielement across chunks."""
        # 1. RealCBushForceArray (num_wide=7) split into 2 chunks of 2 elements each
        dc_bush = oef_real_data_code('OEF1X', 'CBUSH', 7, is_sort1=True, is_msc=False)
        dc_bush['element_type'] = 102
        dc_bush['analysis_code'] = 6
        dc_bush['nonlinear_factor'] = 0.0
        dc_bush['data_names'] = ['time']
        dc_bush['name'] = 'time'
        dc_bush['sort_bits'] = SortBits.add_from_sort_code(dc_bush['sort_code'], is_table_1=True)
        obj_bush = RealCBushForceArray(dc_bush, is_sort1=True, isubcase=1, dt=0.0)
        obj_bush.apply_data_code()
        obj_bush.ntimes = 1
        obj_bush.nelements = 4
        obj_bush.ntotal = 4
        obj_bush.build()

        def _make_bush_chunk(eids_list, vals):
            arr = np.zeros((len(eids_list), 7), dtype='<f4')
            arr[:, 0] = np.array([e * 10 + 2 for e in eids_list], dtype='<i4').view('<f4')
            arr[:, 1:] = vals
            return arr.tobytes()

        vals1 = np.arange(1, 13, dtype='<f4').reshape(2, 6)
        vals2 = np.arange(101, 113, dtype='<f4').reshape(2, 6)
        chunk1 = _make_bush_chunk([11, 12], vals1)
        chunk2 = _make_bush_chunk([13, 14], vals2)

        fake_op2_bush = SimpleNamespace(
            element_type=102, num_wide=7, factor=1, size=4,
            use_vector=True, sort_method=1,
            idtype8=np.dtype('<i4'), fdtype8=np.dtype('<f4'),
            obj=obj_bush,
            _results=SimpleNamespace(is_not_saved=lambda name: False, _found_result=lambda name: None),
            get_result=lambda name: {},
            _create_oes_object4=lambda ne, rn, sl, cls: (False, True),
        )
        oef_cbush(fake_op2_bush, chunk1, len(chunk1), 0.0, False, 0, 'force.', '')
        self.assertEqual(obj_bush.itotal, 2)
        self.assertEqual(obj_bush.ielement, 2)
        oef_cbush(fake_op2_bush, chunk2, len(chunk2), 0.0, False, 0, 'force.', '')
        self.assertEqual(obj_bush.itotal, 4)
        self.assertEqual(obj_bush.ielement, 4)
        np.testing.assert_array_equal(obj_bush.element, [11, 12, 13, 14])
        np.testing.assert_allclose(obj_bush.data[0, :2, :], vals1)
        np.testing.assert_allclose(obj_bush.data[0, 2:, :], vals2)

        # 2. RealPlateBilinearForceArray (CQUAD4-144, num_wide=47) split into 2 chunks of 1 element each
        dc_q4 = oef_real_data_code('OEF1X', 'CQUAD4', 47, is_sort1=True, is_msc=False)
        dc_q4['element_type'] = 144
        dc_q4['analysis_code'] = 6
        dc_q4['nonlinear_factor'] = 0.0
        dc_q4['data_names'] = ['time']
        dc_q4['name'] = 'time'
        dc_q4['sort_bits'] = SortBits.add_from_sort_code(dc_q4['sort_code'], is_table_1=True)
        obj_q4 = RealPlateBilinearForceArray(dc_q4, is_sort1=True, isubcase=1, dt=0.0)
        obj_q4.apply_data_code()
        obj_q4.ntimes = 1
        obj_q4.nelements = 2
        obj_q4.ntotal = 10
        obj_q4.build()

        def _make_q4_chunk(eid, corner_nids, vals):
            arr = np.zeros((1, 47), dtype='<f4')
            arr[0, 0] = np.int32(eid * 10 + 2).view('<f4')
            arr[0, 1] = np.frombuffer(b'CEN/', dtype='<f4')[0]
            all_nids = [4] + list(corner_nids)
            for k, nid in enumerate(all_nids):
                arr[0, 2 + k * 9] = np.int32(nid).view('<f4')
                arr[0, 2 + k * 9 + 1: 2 + (k + 1) * 9] = vals[k]
            return arr.tobytes()

        qvals1 = np.arange(1, 41, dtype='<f4').reshape(5, 8)
        qvals2 = np.arange(101, 141, dtype='<f4').reshape(5, 8)
        qchunk1 = _make_q4_chunk(100, [1, 2, 3, 4], qvals1)
        qchunk2 = _make_q4_chunk(200, [5, 6, 7, 8], qvals2)

        fake_op2_q4 = SimpleNamespace(
            element_type=144, format_code=1, num_wide=47, factor=1, size=4,
            use_vector=True, sort_method=1,
            idtype8=np.dtype('<i4'), fdtype8=np.dtype('<f4'),
            obj=obj_q4,
            _results=SimpleNamespace(is_not_saved=lambda name: False, _found_result=lambda name: None),
            get_result=lambda name: {},
            _create_oes_object4=lambda ne, rn, sl, cls: (False, True),
        )
        oef_shells_nodal(fake_op2_q4, qchunk1, len(qchunk1), 0.0, False, 0, 'force.', '')
        self.assertEqual(obj_q4.itotal, 5)
        self.assertEqual(obj_q4.ielement, 1)
        oef_shells_nodal(fake_op2_q4, qchunk2, len(qchunk2), 0.0, False, 0, 'force.', '')
        self.assertEqual(obj_q4.itotal, 10)
        self.assertEqual(obj_q4.ielement, 2)
        np.testing.assert_array_equal(obj_q4.element_node[:, 0], [100]*5 + [200]*5)
        np.testing.assert_array_equal(obj_q4.element_node[:, 1], [0, 1, 2, 3, 4, 0, 5, 6, 7, 8])
        np.testing.assert_allclose(obj_q4.data[0, :5, :], qvals1)
        np.testing.assert_allclose(obj_q4.data[0, 5:, :], qvals2)

    def test_big_endian_vectorized_sort1_write(self):
        """Verifies big-endian (endian=b'>') 32-bit vectorized SORT1 write_op2 byte layout."""
        times = np.array([0.0], dtype='float32')
        eids = np.array([10, 20], dtype='int32')
        rod_data = np.array([[[1.5, -2.5], [3.25, 4.75]]], dtype='float32')
        obj = _make_real_oef(RealRodForceArray, 'CROD', 1, 3, eids, rod_data, times, is_sort1=True)

        buf = io.BytesIO()
        ascii_buf = io.StringIO()
        obj.write_op2(buf, ascii_buf, itable=-3, new_result=True, date=(1, 1, 2026),
                      endian=b'>', size=4)
        raw = buf.getvalue()
        # Last 4 bytes = big-endian footer (4 * 6 = 24); preceding 24 bytes = 2 rows x (eid_device, axial, torsion)
        footer = np.frombuffer(raw[-4:], dtype='>i4')[0]
        self.assertEqual(footer, 24)
        payload = raw[-28:-4]
        ints = np.frombuffer(payload, dtype='>i4').reshape(2, 3)
        floats = np.frombuffer(payload, dtype='>f4').reshape(2, 3)
        np.testing.assert_array_equal(ints[:, 0], [102, 202])
        np.testing.assert_allclose(floats[:, 1:], rod_data[0])

    def test_thermal_1d_sort2_and_cpyram_255_and_case_constructors(self):
        """Tests thermal flux add_static_case/add_transient_case, Real1DHeatFluxArray SORT2, and CPYRAM-255."""
        rng = np.random.default_rng(42)
        times = np.array([0.0, 0.5, 1.0], dtype='float32')
        eids_1d = np.array([101, 102, 103], dtype='int32')
        eids_2d = np.array([201, 202], dtype='int32')
        eids_3d = np.array([301, 302], dtype='int32')
        eids_hb = np.array([401, 402], dtype='int32')

        d1_st = rng.standard_normal((1, 3, 6)).astype('float32')
        d2_st = rng.standard_normal((1, 2, 6)).astype('float32')
        d3_st = rng.standard_normal((1, 2, 6)).astype('float32')
        dh_st = rng.standard_normal((1, 2, 5)).astype('float32')

        d1_tr = rng.standard_normal((3, 3, 6)).astype('float32')
        d2_tr = rng.standard_normal((3, 2, 6)).astype('float32')
        d3_tr = rng.standard_normal((3, 2, 6)).astype('float32')
        dh_tr = rng.standard_normal((3, 2, 5)).astype('float32')

        with tempfile.TemporaryDirectory() as tmpdir:
            # 1) Static case constructors (including CPYRAM-255)
            for size in (4, 8):
                with self.subTest(case='static', size=size):
                    model = OP2(debug=False, mode='nx')
                    model.op2_results.thermal_load.crod_thermal_load[1] = (
                        Real1DHeatFluxArray.add_static_case('OEF1X', 'CROD', eids_1d, d1_st, 1, is_msc=False))
                    model.op2_results.thermal_load.cquad4_thermal_load[1] = (
                        RealHeatFlux_2D_3DArray.add_static_case('OEF1X', 'CQUAD4', eids_2d, d2_st, 1, is_msc=False))
                    model.op2_results.thermal_load.cpyram_thermal_load[1] = (
                        RealHeatFlux_2D_3DArray.add_static_case('OEF1X', 'CPYRAM', eids_3d, d3_st, 1, is_msc=False))
                    model.op2_results.thermal_load.chbdye_thermal_load[1] = (
                        RealChbdyHeatFluxArray.add_static_case('OEF1X', 'CHBDYE', eids_hb, dh_st, 1, is_msc=False))

                    op2_path = os.path.join(tmpdir, f'thermal_static_{size}.op2')
                    model.write_op2(op2_path, post=-1, endian=b'<', size=size)

                    for use_vector in (True, False):
                        r = OP2(debug=False, mode='nx')
                        r.use_vector = use_vector
                        r.read_op2(op2_path)
                        tl = r.op2_results.thermal_load
                        np.testing.assert_array_equal(tl.crod_thermal_load[1].element, eids_1d)
                        np.testing.assert_allclose(tl.crod_thermal_load[1].data, d1_st, rtol=1e-6)
                        np.testing.assert_array_equal(tl.cquad4_thermal_load[1].element, eids_2d)
                        np.testing.assert_allclose(tl.cquad4_thermal_load[1].data, d2_st, rtol=1e-6)
                        np.testing.assert_array_equal(tl.cpyram_thermal_load[1].element, eids_3d)
                        np.testing.assert_allclose(tl.cpyram_thermal_load[1].data, d3_st, rtol=1e-6)
                        np.testing.assert_array_equal(tl.chbdye_thermal_load[1].element, eids_hb)
                        np.testing.assert_allclose(tl.chbdye_thermal_load[1].data, dh_st, rtol=1e-6)

            # 2) Transient case constructors: SORT1 (OEF1X) and SORT2 (OEF2), 32-bit and 64-bit
            for is_sort1 in (True, False):
                tname = 'OEF1X' if is_sort1 else 'OEF2'
                for size in (4, 8):
                    with self.subTest(case='transient', is_sort1=is_sort1, size=size):
                        model = OP2(debug=False, mode='nx')
                        model.op2_results.thermal_load.crod_thermal_load[1] = (
                            Real1DHeatFluxArray.add_transient_case(
                                tname, 'CROD', eids_1d, d1_tr, 1, times, is_sort1=is_sort1, is_msc=False))
                        model.op2_results.thermal_load.cquad4_thermal_load[1] = (
                            RealHeatFlux_2D_3DArray.add_transient_case(
                                tname, 'CQUAD4', eids_2d, d2_tr, 1, times, is_sort1=is_sort1, is_msc=False))
                        model.op2_results.thermal_load.cpyram_thermal_load[1] = (
                            RealHeatFlux_2D_3DArray.add_transient_case(
                                tname, 'CPYRAM', eids_3d, d3_tr, 1, times, is_sort1=is_sort1, is_msc=False))
                        model.op2_results.thermal_load.chbdye_thermal_load[1] = (
                            RealChbdyHeatFluxArray.add_transient_case(
                                tname, 'CHBDYE', eids_hb, dh_tr, 1, times, is_sort1=is_sort1, is_msc=False))

                        op2_path = os.path.join(tmpdir, f'thermal_tr_s{1 if is_sort1 else 2}_{size}.op2')
                        model.write_op2(op2_path, post=-1, endian=b'<', size=size)

                        # Compare vectorized vs unvectorized (add_sort1 / add_sort2)
                        r_vec = OP2(debug=False, mode='nx')
                        r_vec.use_vector = True
                        r_vec.read_op2(op2_path)

                        r_scl = OP2(debug=False, mode='nx')
                        r_scl.use_vector = False
                        r_scl.read_op2(op2_path)

                        for attr, eids_exp, data_exp in [
                            ('crod_thermal_load', eids_1d, d1_tr),
                            ('cquad4_thermal_load', eids_2d, d2_tr),
                            ('cpyram_thermal_load', eids_3d, d3_tr),
                            ('chbdye_thermal_load', eids_hb, dh_tr),
                        ]:
                            ov = getattr(r_vec.op2_results.thermal_load, attr)[1]
                            os_ = getattr(r_scl.op2_results.thermal_load, attr)[1]
                            np.testing.assert_array_equal(ov.element, eids_exp)
                            np.testing.assert_array_equal(os_.element, eids_exp)
                            np.testing.assert_allclose(ov._times, times, rtol=1e-6)
                            np.testing.assert_allclose(os_._times, times, rtol=1e-6)
                            np.testing.assert_allclose(ov.data, data_exp, rtol=1e-6)
                            np.testing.assert_allclose(os_.data, data_exp, rtol=1e-6)
                            np.testing.assert_array_equal(ov.data, os_.data)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
