"""
Unit tests for vectorized OP2 WRITE (32-bit and 64-bit, SORT1 and SORT2)
for complex OES stress/strain arrays:
 - ComplexBarArray (ComplexBarStressArray, ComplexBarStrainArray)
 - ComplexRodArray (ComplexRodStressArray, ComplexRodStrainArray)
 - ComplexBeamArray (ComplexBeamStressArray, ComplexBeamStrainArray)
 - ComplexCBushArray (ComplexCBushStressArray)
 - ComplexPlateArray (centroidal & bilinear)
 - ComplexPlateVMArray (centroidal & bilinear)
 - ComplexSpringDamperArray (ComplexSpringStressArray)
 - ComplexTriaxArray (ComplexTriaxStressArray)
 - ComplexBendArray (ComplexBendStressArray)
"""
from __future__ import annotations
import os
import tempfile
import unittest

import numpy as np
from cpylog import SimpleLogger

from pyNastran.op2.op2 import OP2, read_op2
from pyNastran.op2.tables.oes_stressStrain.real.oes_objects import (
    oes_complex_data_code, get_scode, set_freq_case, set_element_case,
)
from pyNastran.op2.tables.oes_stressStrain.real.oes_plates import set_element_node_fiber_case
from pyNastran.op2.tables.oes_stressStrain.complex.oes_bars import (
    ComplexBarStressArray, ComplexBarStrainArray,
)
from pyNastran.op2.tables.oes_stressStrain.complex.oes_rods import (
    ComplexRodStressArray, ComplexRodStrainArray,
)
from pyNastran.op2.tables.oes_stressStrain.complex.oes_beams import (
    ComplexBeamStressArray, ComplexBeamStrainArray,
)
from pyNastran.op2.tables.oes_stressStrain.complex.oes_bush import (
    ComplexCBushStressArray,
)
from pyNastran.op2.tables.oes_stressStrain.complex.oes_plates import (
    ComplexPlateStressArray,
)
from pyNastran.op2.tables.oes_stressStrain.complex.oes_plates_vm import (
    ComplexPlateVMStressArray,
)
from pyNastran.op2.tables.oes_stressStrain.complex.oes_springs import (
    ComplexSpringStressArray,
)
from pyNastran.op2.tables.oes_stressStrain.complex.oes_triax import (
    ComplexTriaxStressArray,
)
from pyNastran.op2.tables.oes_stressStrain.complex.oes_bend import (
    ComplexBendStressArray,
)


def _crand(rng: np.random.Generator, shape: tuple[int, ...],
           dtype: str = 'complex64') -> np.ndarray:
    """Distinct non-zero real and imaginary parts so field-swapping bugs are caught."""
    real = rng.uniform(1.0, 50.0, size=shape)
    imag = rng.uniform(-50.0, -1.0, size=shape)
    return (real + 1j * imag).astype(dtype)


def _make_simple_elem_oes(cls, table_name: str, element_name: str,
                          element_type: int, num_wide: int,
                          eids: np.ndarray, data: np.ndarray,
                          freqs: np.ndarray, is_sort1: bool,
                          is_strain: bool = False):
    dc = oes_complex_data_code(
        table_name, element_name, num_wide, is_sort1=is_sort1, is_msc=False)
    dc['element_type'] = element_type
    stress_bits = [1, 1, 0, 1, 0] if is_strain else [0, 0, 0, 0, 0]
    dc['stress_bits'] = stress_bits
    dc['s_code'] = get_scode(stress_bits)
    return set_freq_case(cls, is_sort1, 1, dc, set_element_case, (eids, data), freqs)


def _make_cbeam_oes(cls, table_name: str, element_node: np.ndarray,
                    sd: np.ndarray, data: np.ndarray, freqs: np.ndarray,
                    is_sort1: bool, is_strain: bool = False):
    dc = oes_complex_data_code(
        table_name, 'CBEAM', 111, is_sort1=is_sort1, is_msc=False)
    dc['element_type'] = 2
    stress_bits = [1, 1, 0, 1, 0] if is_strain else [0, 0, 0, 0, 0]
    dc['stress_bits'] = stress_bits
    dc['s_code'] = get_scode(stress_bits)

    def _set_beam(c, data_code, is_s1, isubcase, en, sdi, d, times):
        obj = c(data_code, is_s1, isubcase, times[0])
        obj.element_node = en
        obj.sd = sdi
        obj.data = d
        obj.ntimes = d.shape[0]
        obj.ntotal = d.shape[1]
        obj.nelements = len(np.unique(en[:, 0]))
        obj._times = times
        return obj

    return set_freq_case(cls, is_sort1, 1, dc, _set_beam, (element_node, sd, data), freqs)


def _make_ctriax_oes(cls, table_name: str, element_node: np.ndarray,
                     data: np.ndarray, freqs: np.ndarray, is_sort1: bool):
    dc = oes_complex_data_code(
        table_name, 'CTRIAX6', 37, is_sort1=is_sort1, is_msc=False)
    dc['element_type'] = 53
    dc['stress_bits'] = [0, 0, 0, 0, 0]
    dc['s_code'] = 0

    def _set_triax(c, data_code, is_s1, isubcase, en, d, times):
        obj = c(data_code, is_s1, isubcase, times[0])
        obj.element_node = en
        obj.eids = en[::4, 0]
        obj.data = d
        obj.ntimes = d.shape[0]
        obj.ntotal = d.shape[1]
        obj.nelements = len(en) // 4
        obj._times = times
        return obj

    return set_freq_case(cls, is_sort1, 1, dc, _set_triax, (element_node, data), freqs)


def _make_cbend_oes(cls, table_name: str, element_node: np.ndarray,
                    data: np.ndarray, freqs: np.ndarray, is_sort1: bool):
    dc = oes_complex_data_code(
        table_name, 'CBEND', 21, is_sort1=is_sort1, is_msc=False)
    dc['element_type'] = 69
    dc['stress_bits'] = [0, 0, 0, 0, 0]
    dc['s_code'] = 0

    def _set_bend(c, data_code, is_s1, isubcase, en, d, times):
        obj = c(data_code, is_s1, isubcase, times[0])
        obj.element_node = en
        obj.data = d
        obj.ntimes = d.shape[0]
        obj.ntotal = d.shape[1]
        obj.nelements = len(en) // 2
        obj._times = times
        return obj

    return set_freq_case(cls, is_sort1, 1, dc, _set_bend, (element_node, data), freqs)


class TestOESComplexVectorized(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp_dir = tempfile.TemporaryDirectory()

    def tearDown(self) -> None:
        self.tmp_dir.cleanup()

    def _roundtrip(self, model: OP2, name: str, size: int) -> OP2:
        op2_path = os.path.join(self.tmp_dir.name, f'{name}_{size}.op2')
        model.write_op2(op2_path, nastran_format='nx', size=size)
        return read_op2(op2_path, debug=False, log=SimpleLogger('error'))

    def test_complex_bar_sort1_and_sort2(self) -> None:
        """CBAR-34 complex stress & strain: verifies field-ordering fix in SORT1 & SORT2, 32/64-bit."""
        rng = np.random.default_rng(101)
        freqs = np.array([10.0, 25.0, 50.0], dtype='float32')
        eids = np.array([11, 22, 33, 44], dtype='int32')
        stress_data = _crand(rng, (3, 4, 9))
        strain_data = _crand(rng, (3, 4, 9))

        for is_sort1 in (True, False):
            for size in (4, 8):
                with self.subTest(is_sort1=is_sort1, size=size):
                    model = OP2(debug=False, mode='nx', log=SimpleLogger('error'))
                    model.op2_results.stress.cbar_stress[1] = _make_simple_elem_oes(
                        ComplexBarStressArray, 'OES1X', 'CBAR', 34, 19,
                        eids, stress_data, freqs, is_sort1, is_strain=False)
                    model.op2_results.strain.cbar_strain[1] = _make_simple_elem_oes(
                        ComplexBarStrainArray, 'OSTR1X', 'CBAR', 34, 19,
                        eids, strain_data, freqs, is_sort1, is_strain=True)

                    reread = self._roundtrip(model, f'cbar_s{1 if is_sort1 else 2}', size)
                    rs = reread.op2_results.stress.cbar_stress[1]
                    re = reread.op2_results.strain.cbar_strain[1]
                    expected_sort = 1 if is_sort1 else 2
                    self.assertEqual(rs.data_code['sort_method'], expected_sort)
                    self.assertEqual(re.data_code['sort_method'], expected_sort)
                    np.testing.assert_array_equal(rs.element, eids)
                    np.testing.assert_allclose(rs._times, freqs, rtol=1e-6)
                    np.testing.assert_allclose(rs.data, stress_data, rtol=1e-6)
                    np.testing.assert_allclose(re.data, strain_data, rtol=1e-6)

    def test_complex_rod_sort1_and_sort2(self) -> None:
        """CROD-1 complex stress & strain: verifies interleaved field-ordering fix in SORT1 & SORT2."""
        rng = np.random.default_rng(102)
        freqs = np.array([5.0, 15.0, 30.0], dtype='float32')
        eids = np.array([101, 102, 103, 104, 105], dtype='int32')
        stress_data = _crand(rng, (3, 5, 2))
        strain_data = _crand(rng, (3, 5, 2))

        for is_sort1 in (True, False):
            for size in (4, 8):
                with self.subTest(is_sort1=is_sort1, size=size):
                    model = OP2(debug=False, mode='nx', log=SimpleLogger('error'))
                    model.op2_results.stress.crod_stress[1] = ComplexRodStressArray.add_freq_case(
                        'OES1X', 'CROD', eids, stress_data, 1, freqs,
                        is_sort1=is_sort1, is_msc=False)
                    model.op2_results.strain.crod_strain[1] = ComplexRodStrainArray.add_freq_case(
                        'OSTR1X', 'CROD', eids, strain_data, 1, freqs,
                        is_sort1=is_sort1, is_msc=False)

                    reread = self._roundtrip(model, f'crod_s{1 if is_sort1 else 2}', size)
                    rs = reread.op2_results.stress.crod_stress[1]
                    re = reread.op2_results.strain.crod_strain[1]
                    expected_sort = 1 if is_sort1 else 2
                    self.assertEqual(rs.data_code['sort_method'], expected_sort)
                    self.assertEqual(re.data_code['sort_method'], expected_sort)
                    np.testing.assert_array_equal(rs.element, eids)
                    np.testing.assert_allclose(rs._times, freqs, rtol=1e-6)
                    np.testing.assert_allclose(rs.data, stress_data, rtol=1e-6)
                    np.testing.assert_allclose(re.data, strain_data, rtol=1e-6)

    def test_complex_beam_sort1_and_sort2_mixed_stations(self) -> None:
        """CBEAM-2 complex stress & strain with mixed station counts (2, 3, 5, and 11 stations)."""
        rng = np.random.default_rng(103)
        freqs = np.array([1.0, 10.0, 100.0], dtype='float32')

        # Build 4 elements with 2, 3, 5, and 11 stations respectively
        rows_en = []
        rows_sd = []
        specs = [
            (201, 1001, 1002, [0.0, 1.0]),
            (202, 1002, 1003, [0.0, 0.5, 1.0]),
            (203, 1003, 1004, [0.0, 0.25, 0.5, 0.75, 1.0]),
            (204, 1004, 1005, [i / 10.0 for i in range(11)]),
        ]
        for eid, nid_a, nid_b, sds in specs:
            for k, sd_val in enumerate(sds):
                nid = nid_a if k == 0 else (nid_b if k == len(sds) - 1 else 0)
                rows_en.append([eid, nid])
                rows_sd.append(sd_val)

        element_node = np.array(rows_en, dtype='int32')
        sd = np.array(rows_sd, dtype='float32')
        nstations = len(sd)
        stress_data = _crand(rng, (3, nstations, 4))
        strain_data = _crand(rng, (3, nstations, 4))

        for is_sort1 in (True, False):
            for size in (4, 8):
                with self.subTest(is_sort1=is_sort1, size=size):
                    model = OP2(debug=False, mode='nx', log=SimpleLogger('error'))
                    model.op2_results.stress.cbeam_stress[1] = _make_cbeam_oes(
                        ComplexBeamStressArray, 'OES1X', element_node, sd,
                        stress_data, freqs, is_sort1, is_strain=False)
                    model.op2_results.strain.cbeam_strain[1] = _make_cbeam_oes(
                        ComplexBeamStrainArray, 'OSTR1X', element_node, sd,
                        strain_data, freqs, is_sort1, is_strain=True)

                    reread = self._roundtrip(model, f'cbeam_s{1 if is_sort1 else 2}', size)
                    rs = reread.op2_results.stress.cbeam_stress[1]
                    re = reread.op2_results.strain.cbeam_strain[1]
                    expected_sort = 1 if is_sort1 else 2
                    self.assertEqual(rs.data_code['sort_method'], expected_sort)
                    self.assertEqual(re.data_code['sort_method'], expected_sort)
                    np.testing.assert_array_equal(rs.element_node, element_node)
                    np.testing.assert_allclose(rs.sd, sd, rtol=1e-6)
                    np.testing.assert_allclose(rs._times, freqs, rtol=1e-6)
                    np.testing.assert_allclose(rs.data, stress_data, rtol=1e-6)
                    np.testing.assert_allclose(re.data, strain_data, rtol=1e-6)

    def test_complex_bush_and_spring_sort1_and_sort2(self) -> None:
        """CBUSH-102 and CELAS1-11 complex stress: SORT1 & SORT2, 32/64-bit."""
        rng = np.random.default_rng(104)
        freqs = np.array([2.0, 20.0, 200.0], dtype='float32')
        eids = np.array([301, 302, 303], dtype='int32')
        bush_data = _crand(rng, (3, 3, 6))
        spring_data = _crand(rng, (3, 3, 1))

        for is_sort1 in (True, False):
            for size in (4, 8):
                with self.subTest(is_sort1=is_sort1, size=size):
                    model = OP2(debug=False, mode='nx', log=SimpleLogger('error'))
                    model.op2_results.stress.cbush_stress[1] = _make_simple_elem_oes(
                        ComplexCBushStressArray, 'OES1X', 'CBUSH', 102, 13,
                        eids, bush_data, freqs, is_sort1)
                    model.op2_results.stress.celas1_stress[1] = ComplexSpringStressArray.add_freq_case(
                        'OES1X', 'CELAS1', eids, spring_data, 1, freqs,
                        is_sort1=is_sort1, is_msc=False)

                    reread = self._roundtrip(model, f'bush_spring_s{1 if is_sort1 else 2}', size)
                    rb = reread.op2_results.stress.cbush_stress[1]
                    rsp = reread.op2_results.stress.celas1_stress[1]
                    expected_sort = 1 if is_sort1 else 2
                    self.assertEqual(rb.data_code['sort_method'], expected_sort)
                    self.assertEqual(rsp.data_code['sort_method'], expected_sort)
                    np.testing.assert_array_equal(rb.element, eids)
                    np.testing.assert_allclose(rb.data, bush_data, rtol=1e-6)
                    np.testing.assert_array_equal(rsp.element, eids)
                    np.testing.assert_allclose(rsp.data, spring_data, rtol=1e-6)

    def test_complex_plate_centroidal_and_bilinear(self) -> None:
        """ComplexPlateStressArray: centroidal (CTRIA3) & bilinear (CQUAD4-144), SORT1 & SORT2, 32/64-bit."""
        rng = np.random.default_rng(105)
        freqs = np.array([10.0, 20.0, 40.0], dtype='float32')
        nelements = 4

        # Centroidal CTRIA3 (nnodes=1)
        eids_tri = np.array([401, 402, 403, 404], dtype='int32')
        en_tri = np.column_stack([np.repeat(eids_tri, 2), np.zeros(2 * nelements, dtype='int32')])
        fd_tri = np.tile(np.array([-0.5, 0.5], dtype='float32'), nelements)
        data_tri = _crand(rng, (3, 2 * nelements, 3))

        # Bilinear CQUAD4-144 (nnodes=5)
        nnodes_quad = 5
        eids_quad = np.array([501, 502, 503, 504], dtype='int32')
        nids_quad = np.zeros((nelements, nnodes_quad), dtype='int32')
        nids_quad[:, 1:] = np.arange(nelements * 4, dtype='int32').reshape(nelements, 4) + 2000
        en_quad = np.column_stack([
            np.repeat(eids_quad, 2 * nnodes_quad),
            np.repeat(nids_quad.ravel(), 2),
        ])
        fd_quad = np.tile(np.array([-0.25, 0.25], dtype='float32'), nelements * nnodes_quad)
        data_quad = _crand(rng, (3, len(en_quad), 3))

        for is_sort1 in (True, False):
            for size in (4, 8):
                with self.subTest(is_sort1=is_sort1, size=size):
                    model = OP2(debug=False, mode='nx', log=SimpleLogger('error'))
                    model.op2_results.stress.ctria3_stress[1] = ComplexPlateStressArray.add_freq_case(
                        'OES1X', 'CTRIA3', en_tri, fd_tri, data_tri, 1, freqs,
                        is_sort1=is_sort1, is_msc=False)
                    # Build bilinear CQUAD4-144 (nnodes=5, num_wide=2 + 15*5 = 77)
                    dc_quad = oes_complex_data_code(
                        'OES1X', 'CQUAD4', 2 + 15 * nnodes_quad,
                        is_sort1=is_sort1, is_msc=False)
                    dc_quad['element_type'] = 144
                    dc_quad['stress_bits'] = [0, 0, 0, 0, 0]
                    dc_quad['s_code'] = 0
                    model.op2_results.stress.cquad4_stress[1] = set_freq_case(
                        ComplexPlateStressArray, is_sort1, 1, dc_quad,
                        set_element_node_fiber_case,
                        (nnodes_quad, en_quad, fd_quad, data_quad), freqs)

                    reread = self._roundtrip(model, f'plate_s{1 if is_sort1 else 2}', size)
                    rtri = reread.op2_results.stress.ctria3_stress[1]
                    rquad = reread.op2_results.stress.cquad4_stress[1]
                    expected_sort = 1 if is_sort1 else 2
                    self.assertEqual(rtri.data_code['sort_method'], expected_sort)
                    self.assertEqual(rquad.data_code['sort_method'], expected_sort)
                    np.testing.assert_array_equal(rtri.element_node, en_tri)
                    np.testing.assert_allclose(rtri.fiber_distance, fd_tri, rtol=1e-6)
                    np.testing.assert_allclose(rtri.data, data_tri, rtol=1e-6)
                    np.testing.assert_array_equal(rquad.element_node, en_quad)
                    np.testing.assert_allclose(rquad.fiber_distance, fd_quad, rtol=1e-6)
                    np.testing.assert_allclose(rquad.data, data_quad, rtol=1e-6)

    def test_complex_plate_vm_centroidal_and_bilinear(self) -> None:
        """ComplexPlateVMStressArray: centroidal (CTRIA3) & bilinear (CQUAD4-144), SORT1 & SORT2, 32/64-bit."""
        rng = np.random.default_rng(106)
        freqs = np.array([10.0, 20.0, 40.0], dtype='float32')
        nelements = 4

        eids_tri = np.array([601, 602, 603, 604], dtype='int32')
        en_tri = np.column_stack([np.repeat(eids_tri, 2), np.zeros(2 * nelements, dtype='int32')])
        fd_tri = np.tile(np.array([-0.1, 0.1], dtype='float32'), nelements)
        data_tri = _crand(rng, (3, 2 * nelements, 4))
        data_tri[:, :, 3] = data_tri[:, :, 3].real  # von Mises is real

        nnodes_quad = 5
        eids_quad = np.array([701, 702, 703, 704], dtype='int32')
        nids_quad = np.zeros((nelements, nnodes_quad), dtype='int32')
        nids_quad[:, 1:] = np.arange(nelements * 4, dtype='int32').reshape(nelements, 4) + 3000
        en_quad = np.column_stack([
            np.repeat(eids_quad, 2 * nnodes_quad),
            np.repeat(nids_quad.ravel(), 2),
        ])
        fd_quad = np.tile(np.array([-0.2, 0.2], dtype='float32'), nelements * nnodes_quad)
        data_quad = _crand(rng, (3, len(en_quad), 4))
        data_quad[:, :, 3] = data_quad[:, :, 3].real

        for is_sort1 in (True, False):
            for size in (4, 8):
                with self.subTest(is_sort1=is_sort1, size=size):
                    model = OP2(debug=False, mode='nx', log=SimpleLogger('error'))
                    model.op2_results.stress.ctria3_stress[1] = ComplexPlateVMStressArray.add_freq_case(
                        'OESVM1', 'CTRIA3', en_tri, fd_tri, data_tri, 1, freqs,
                        is_sort1=is_sort1, is_msc=False)
                    model.op2_results.stress.cquad4_stress[1] = ComplexPlateVMStressArray.add_freq_case(
                        'OESVM1', 'CQUAD4', en_quad, fd_quad, data_quad, 1, freqs,
                        is_sort1=is_sort1, is_msc=False)

                    reread = self._roundtrip(model, f'plate_vm_s{1 if is_sort1 else 2}', size)
                    # OESVM1/OESVM2 is read into op2_results.modal_contribution
                    rtri = reread.op2_results.modal_contribution.ctria3_stress[1]
                    rquad = reread.op2_results.modal_contribution.cquad4_stress[1]
                    expected_sort = 1 if is_sort1 else 2
                    self.assertEqual(rtri.data_code['sort_method'], expected_sort)
                    self.assertEqual(rquad.data_code['sort_method'], expected_sort)
                    np.testing.assert_array_equal(rtri.element_node, en_tri)
                    np.testing.assert_allclose(rtri.fiber_distance, fd_tri, rtol=1e-6)
                    np.testing.assert_allclose(rtri.data, data_tri, rtol=1e-6)
                    np.testing.assert_array_equal(rquad.element_node, en_quad)
                    np.testing.assert_allclose(rquad.fiber_distance, fd_quad, rtol=1e-6)
                    np.testing.assert_allclose(rquad.data, data_quad, rtol=1e-6)

    def test_complex_triax_sort1_and_sort2(self) -> None:
        """CTRIAX6-53 complex stress: SORT1 & SORT2, 32/64-bit."""
        rng = np.random.default_rng(107)
        freqs = np.array([12.0, 24.0, 48.0], dtype='float32')
        nelements = 3
        eids = np.array([801, 802, 803], dtype='int32')
        nids = np.array([
            [0, 8101, 8102, 8103],
            [0, 8201, 8202, 8203],
            [0, 8301, 8302, 8303],
        ], dtype='int32')
        en = np.column_stack([np.repeat(eids, 4), nids.ravel()])
        data = _crand(rng, (3, nelements * 4, 4))

        for is_sort1 in (True, False):
            for size in (4, 8):
                with self.subTest(is_sort1=is_sort1, size=size):
                    model = OP2(debug=False, mode='nx', log=SimpleLogger('error'))
                    triax_obj = _make_ctriax_oes(
                        ComplexTriaxStressArray, 'OES1X', en, data, freqs, is_sort1)
                    model.op2_results.stress.ctriax_stress[1] = triax_obj

                    op2_path = os.path.join(
                        self.tmp_dir.name, f'ctriax_s{1 if is_sort1 else 2}_{size}.op2')
                    model.write_op2(op2_path, nastran_format='nx', size=size)
                    if is_sort1:
                        reread = read_op2(op2_path, debug=False, log=SimpleLogger('error'))
                    else:
                        reread = OP2(debug=False, log=SimpleLogger('error'))
                        reread.stop_on_op2_missed_table = False
                        reread.read_op2(op2_path)
                    if is_sort1:
                        rt = reread.op2_results.stress.ctriax_stress[1]
                        self.assertEqual(rt.data_code['sort_method'], 1)
                        np.testing.assert_array_equal(rt.element_node, en)
                        np.testing.assert_allclose(rt._times, freqs, rtol=1e-6)
                        np.testing.assert_allclose(rt.data, data, rtol=1e-6)
                    else:
                        # OES2 reader's elements_to_read whitelist in oes.py does not yet
                        # include 53 (CTRIAX6); verify the written OES2 binary records directly
                        self.assertIn(b'OES2', reread.table_count)
                        # Verify write_op2 produced the exact SORT2 data layout via _write_sort2
                        captured = []
                        orig_ws2 = triax_obj._write_sort2
                        def _capture(op2_file, op2_ascii, itable, new_result, date,
                                     element_ids, sort2_data, size=4):
                            captured.append((element_ids.copy(), sort2_data.copy()))
                            return orig_ws2(op2_file, op2_ascii, itable, new_result, date,
                                            element_ids, sort2_data, size=size)
                        triax_obj._write_sort2 = _capture
                        op2_path2 = os.path.join(self.tmp_dir.name, f'ctriax_s2_chk_{size}.op2')
                        model.write_op2(op2_path2, nastran_format='nx', size=size)
                        self.assertEqual(len(captured), 1)
                        c_eids, c_s2 = captured[0]
                        np.testing.assert_array_equal(c_eids, eids)
                        self.assertEqual(c_s2.shape, (len(freqs), nelements, 37))
                        idtype = np.dtype('<i4') if size == 4 else np.dtype('<i8')
                        per_node = c_s2[:, :, 1:].reshape(len(freqs), nelements, 4, 9)
                        np.testing.assert_array_equal(
                            per_node[0, :, :, 0].view(idtype), nids)
                        expected_d = data.reshape(len(freqs), nelements, 4, 4)
                        np.testing.assert_allclose(
                            per_node[:, :, :, 1::2], expected_d.real, rtol=1e-6)
                        np.testing.assert_allclose(
                            per_node[:, :, :, 2::2], expected_d.imag, rtol=1e-6)

    def test_complex_bend_sort1_and_sort2(self) -> None:
        """CBEND-69 complex stress: SORT1 & SORT2, 32/64-bit."""
        rng = np.random.default_rng(108)
        freqs = np.array([5.0, 50.0, 500.0], dtype='float32')
        nelements = 3
        eids = np.array([901, 902, 903], dtype='int32')
        nids = np.array([[9101, 9102], [9201, 9202], [9301, 9302]], dtype='int32')
        en = np.column_stack([np.repeat(eids, 2), nids.ravel()])
        data = _crand(rng, (3, nelements * 2, 5))
        # angle (col 0) is a real float in OP2
        data[:, :, 0] = rng.uniform(0.0, 90.0, size=(3, nelements * 2)).astype('float32')

        for is_sort1 in (True, False):
            for size in (4, 8):
                with self.subTest(is_sort1=is_sort1, size=size):
                    model = OP2(debug=False, mode='nx', log=SimpleLogger('error'))
                    model.op2_results.stress.cbend_stress[1] = _make_cbend_oes(
                        ComplexBendStressArray, 'OES1X', en, data, freqs, is_sort1)

                    reread = self._roundtrip(model, f'cbend_s{1 if is_sort1 else 2}', size)
                    rb = reread.op2_results.stress.cbend_stress[1]
                    expected_sort = 1 if is_sort1 else 2
                    self.assertEqual(rb.data_code['sort_method'], expected_sort)
                    np.testing.assert_array_equal(rb.element_node, en)
                    np.testing.assert_allclose(rb._times, freqs, rtol=1e-6)
                    np.testing.assert_allclose(rb.data, data, rtol=1e-6)

    def test_complex_composite_13word_and_12word_roundtrip(self) -> None:
        """Complex composite ply stress/strain: NX 13-word (OESVM1C/OSTRVM1C) and MSC 12-word (OES1C/OSTR1C)."""
        from pyNastran.op2.op2_interface.sort_bits import SortBits
        from pyNastran.op2.tables.oes_stressStrain.complex.oes_composite_plates import (
            ComplexLayeredCompositeStressVMArray,
            ComplexLayeredCompositeStrainVMArray,
            ComplexLayeredCompositeStressArray,
            ComplexLayeredCompositeStrainArray,
        )
        rng = np.random.default_rng(108)
        freqs = np.array([15.0, 30.0, 60.0], dtype='float32')
        elayer = np.array([[10, 1], [10, 2], [20, 1], [20, 2]], dtype='int32')
        data_vm = _crand(rng, (3, 4, 6))
        data_vm[:, :, 5] = np.abs(data_vm[:, :, 5].real)  # von Mises is real
        data_12 = _crand(rng, (3, 4, 5))

        def _make_comp_dc(tname: str, num_wide: int, is_strain: bool, is_msc: bool, is_sort1: bool) -> dict:
            sort_code = 1
            return {
                '_encoding': 'utf8',
                'is_msc': is_msc,
                'table_name': tname,
                'approach_code': 52,
                'device_code': 2,
                'analysis_code': 5,
                'table_code': 5,
                'tCode': (5000 + 1) if is_sort1 else (5000 + 3),
                'sort_code': sort_code,
                'sort_method': 1 if is_sort1 else 2,
                'sort_bits': SortBits.add_from_sort_code(sort_code, is_table_1=True),
                'element_type': 95,
                'element_name': 'QUAD4LC',
                'format_code': 2,
                'num_wide': num_wide,
                's_code': 11 if is_strain else 1,
                'stress_bits': [0, 1, 0, 1, 1] if is_strain else [0, 0, 0, 0, 1],
                'load_set': 1,
                'thermal': 0,
                'thermal_bits': [0, 0, 0, 0, 0],
                'data_names': ['freq'],
                'name': 'freq',
                'nonlinear_factor': float(freqs[0]),
                'freq': float(freqs[0]),
                'isubcase': 1,
                'title': '',
                'subtitle': '',
                'label': '',
            }

        # 1) NX 13-word OESVM1C / OSTRVM1C (32-bit & 64-bit)
        for size in (4, 8):
            with self.subTest(kind='nx_13', size=size):
                model = OP2(debug=False, mode='nx', log=SimpleLogger('error'))
                obj_s = ComplexLayeredCompositeStressVMArray(
                    _make_comp_dc('OESVM1C', 13, False, False, True), is_sort1=True, isubcase=1, dt=freqs[0])
                obj_s.element_layer = elayer.copy()
                obj_s.data = data_vm.copy()
                obj_s._times = freqs.copy()
                obj_s.freqs = freqs.copy()
                obj_s.ntimes = len(freqs)
                obj_s.nelements = 2
                obj_s.ntotal = 4
                obj_s.is_built = True

                obj_e = ComplexLayeredCompositeStrainVMArray(
                    _make_comp_dc('OSTRVM1C', 13, True, False, True), is_sort1=True, isubcase=1, dt=freqs[0])
                obj_e.element_layer = elayer.copy()
                obj_e.data = data_vm.copy()
                obj_e._times = freqs.copy()
                obj_e.freqs = freqs.copy()
                obj_e.ntimes = len(freqs)
                obj_e.nelements = 2
                obj_e.ntotal = 4
                obj_e.is_built = True

                model.op2_results.stress.cquad4_composite_stress[1] = obj_s
                model.op2_results.strain.cquad4_composite_strain[1] = obj_e

                reread = self._roundtrip(model, 'comp_nx13', size)
                rs = reread.op2_results.modal_contribution.cquad4_composite_stress[1]
                re = reread.op2_results.modal_contribution.cquad4_composite_strain[1]
                np.testing.assert_array_equal(rs.element_layer, elayer)
                np.testing.assert_allclose(rs.data, data_vm, rtol=1e-6)
                np.testing.assert_array_equal(re.element_layer, elayer)
                np.testing.assert_allclose(re.data, data_vm, rtol=1e-6)

        # 2) MSC 12-word OES1C / OSTR1C (32-bit; MSC OP2 is 32-bit only)
        with self.subTest(kind='msc_12', size=4):
            model = OP2(debug=False, mode='msc', log=SimpleLogger('error'))
            obj_s = ComplexLayeredCompositeStressArray(
                _make_comp_dc('OES1C', 12, False, True, True), is_sort1=True, isubcase=1, dt=freqs[0])
            obj_s.element_layer = elayer.copy()
            obj_s.data = data_12.copy()
            obj_s._times = freqs.copy()
            obj_s.freqs = freqs.copy()
            obj_s.ntimes = len(freqs)
            obj_s.nelements = 2
            obj_s.ntotal = 4
            obj_s.is_built = True

            obj_e = ComplexLayeredCompositeStrainArray(
                _make_comp_dc('OSTR1C', 12, True, True, True), is_sort1=True, isubcase=1, dt=freqs[0])
            obj_e.element_layer = elayer.copy()
            obj_e.data = data_12.copy()
            obj_e._times = freqs.copy()
            obj_e.freqs = freqs.copy()
            obj_e.ntimes = len(freqs)
            obj_e.nelements = 2
            obj_e.ntotal = 4
            obj_e.is_built = True

            model.op2_results.stress.cquad4_composite_stress[1] = obj_s
            model.op2_results.strain.cquad4_composite_strain[1] = obj_e

            reread = self._roundtrip(model, 'comp_msc12', 4)
            rs = reread.op2_results.stress.cquad4_composite_stress[1]
            re = reread.op2_results.strain.cquad4_composite_strain[1]
            np.testing.assert_array_equal(rs.element_layer, elayer)
            np.testing.assert_allclose(rs.data, data_12, rtol=1e-6)
            np.testing.assert_array_equal(re.element_layer, elayer)
            np.testing.assert_allclose(re.data, data_12, rtol=1e-6)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
