"""Unit tests for vectorized OP2 READ/WRITE of nodal scalar tables, core writers, and other result tables."""
from __future__ import annotations
import os
import tempfile
import unittest

import numpy as np

from pyNastran.op2.op2 import OP2
from pyNastran.op2.op2_interface.write_utils import interlace_bytes
from pyNastran.op2.writer.op2_writer import TABLE_ORDER
from pyNastran.op2.writer.op2_stream_writer import OP2StreamWriter
from pyNastran.op2.tables.oug.oug_temperatures import RealTemperatureArray
from pyNastran.op2.tables.oqg_constraintForces.separation_distance import SeparationDistanceArray
from pyNastran.op2.result_objects.contact_traction_and_pressure import RealContactTractionAndPressureArray
from pyNastran.op2.tables.oee_energy.oee_objects import (
    RealStrainEnergyArray, ComplexStrainEnergyArray)
from pyNastran.op2.tables.ogf_gridPointForces.ogf_objects import (
    RealGridPointForcesArray, ComplexGridPointForcesArray, _pack_element_names)
from pyNastran.op2.tables.lama_eigenvalues.lama_objects import (
    RealEigenvalues, ComplexEigenvalues, BucklingEigenvalues)
from pyNastran.op2.tables.acoustic.acoustic_objects import (
    AcousticResultArray, ContributionArray)


def _base_data_code(table_name: str, table_code: int, num_wide: int,
                    analysis_code: int=1, is_sort1: bool=True,
                    is_complex: bool=False, thermal: int=0) -> dict:
    sort_method = 1 if is_sort1 else 2
    if is_sort1:
        sort_code = 1 if is_complex else 0
        sort_bits = [0, 0, 1 if is_complex else 0]
    else:
        sort_code = 3 if is_complex else 2
        sort_bits = [0, 1, 1 if is_complex else 0]
    tCode = sort_code * 1000 + table_code
    dc = {
        'log': None,
        'analysis_code': analysis_code,
        'device_code': 1,
        'approach_code': analysis_code * 10 + 1,
        'table_code': table_code,
        'tCode': tCode,
        'sort_code': sort_code,
        'sort_bits': sort_bits,
        'sort_method': sort_method,
        'format_code': 2 if is_complex else 1,
        'num_wide': num_wide,
        'random_code': 0,
        'acoustic_flag': 0,
        'thermal': thermal,
        'title': 'TEST TITLE',
        'subtitle': 'TEST SUBTITLE',
        'label': 'TEST LABEL',
        'superelement_adaptivity_index': '',
        'table_name': table_name,
        'is_msc': False,
        'size': 4,
    }
    if analysis_code == 1:
        dc['nonlinear_factor'] = None
        dc['data_names'] = ['lsdvmn']
        dc['lsdvmn'] = 1
    elif analysis_code == 5:
        dc['nonlinear_factor'] = 1.0
        dc['data_names'] = ['freq']
    elif analysis_code == 6:
        dc['nonlinear_factor'] = 0.0
        dc['data_names'] = ['time']
    return dc


class TestNodalOtherVectorized(unittest.TestCase):
    def test_table_order_sort2_entries(self):
        expected = [
            'OQGCF2', 'OQGGF2', 'OPNL2', 'TOUGV2',
            'OPRATO2', 'OPRCRM2', 'OPRNO2', 'OPRPSD2', 'OPRRMS2',
        ]
        for name in expected:
            self.assertIn(name, TABLE_ORDER, f'{name} missing from TABLE_ORDER')

    def test_real_temperature_sort1_and_sort2_roundtrip(self):
        times = np.array([0.0, 0.5, 1.25], dtype='float64')
        node_gridtype = np.array([[10, 1], [20, 1], [30, 1]], dtype='int32')
        values = np.array([
            [[100.25], [200.5], [300.75]],
            [[110.125], [210.25], [310.5]],
            [[120.0], [220.75], [320.25]],
        ], dtype='float64')

        for is_sort1 in (True, False):
            for size in (4, 8):
                with self.subTest(is_sort1=is_sort1, size=size):
                    table_name = 'OUGV1' if is_sort1 else 'OUGV2'
                    dc = _base_data_code(
                        table_name, table_code=1, num_wide=8,
                        analysis_code=6, is_sort1=is_sort1, thermal=1)
                    dc['size'] = size
                    obj = RealTemperatureArray(dc, is_sort1=is_sort1, isubcase=1, dt=0.0)
                    obj.ntimes = len(times)
                    obj.ntotal = len(node_gridtype)
                    obj.node_gridtype = node_gridtype.copy()
                    obj._times = times.astype('float64' if size == 8 else 'float32')
                    obj.times = obj._times
                    obj.data = values.astype('float64' if size == 8 else 'float32')
                    obj.is_built = True

                    model = OP2(debug=False, mode='nx')
                    model.temperatures[1] = obj

                    with tempfile.TemporaryDirectory() as tmpdir:
                        op2_path = os.path.join(tmpdir, f'temp_{is_sort1}_{size}.op2')
                        model.write_op2(op2_path, size=size)

                        # Vectorized read
                        m_vec = OP2(debug=False, mode='nx')
                        m_vec.use_vector = True
                        m_vec.read_op2(op2_path)
                        res_vec = m_vec.temperatures[1]

                        # Scalar read
                        m_sca = OP2(debug=False, mode='nx')
                        m_sca.use_vector = False
                        m_sca.read_op2(op2_path)
                        res_sca = m_sca.temperatures[1]

                        rtol = 1e-12 if size == 8 else 1e-6
                        np.testing.assert_array_equal(res_vec.node_gridtype, node_gridtype)
                        np.testing.assert_allclose(res_vec._times, times, rtol=rtol)
                        np.testing.assert_allclose(res_vec.data, values, rtol=rtol)
                        np.testing.assert_array_equal(res_vec.node_gridtype, res_sca.node_gridtype)
                        np.testing.assert_allclose(res_vec._times, res_sca._times, rtol=rtol)
                        np.testing.assert_allclose(res_vec.data, res_sca.data, rtol=rtol)

    def test_separation_distance_roundtrip(self):
        times = np.array([0.1, 0.2, 0.3], dtype='float64')
        nodes = np.array([101, 102, 103, 104], dtype='int32')
        values = np.array([
            [[0.01], [0.02], [0.03], [0.04]],
            [[0.11], [0.12], [0.13], [0.14]],
            [[0.21], [0.22], [0.23], [0.24]],
        ], dtype='float64')

        for size in (4, 8):
            with self.subTest(size=size):
                dc = _base_data_code(
                    'OSPDS1', table_code=20, num_wide=2,
                    analysis_code=6, is_sort1=True, thermal=0)
                dc['size'] = size
                obj = SeparationDistanceArray(dc, is_sort1=True, isubcase=1, dt=0.1)
                obj.ntimes = len(times)
                obj.ntotal = len(nodes)
                obj.node = nodes.copy()
                obj._times = times.astype('float64' if size == 8 else 'float32')
                obj.times = obj._times
                obj.data = values.astype('float64' if size == 8 else 'float32')
                obj.is_built = True

                model = OP2(debug=False, mode='nx')
                model.op2_results.separation_final[1] = obj

                with tempfile.TemporaryDirectory() as tmpdir:
                    op2_path = os.path.join(tmpdir, f'ospds1_{size}.op2')
                    model.write_op2(op2_path, size=size)

                    m_vec = OP2(debug=False, mode='nx')
                    m_vec.use_vector = True
                    m_vec.read_op2(op2_path)
                    res_vec = m_vec.op2_results.separation_final[1]

                    m_sca = OP2(debug=False, mode='nx')
                    m_sca.use_vector = False
                    m_sca.read_op2(op2_path)
                    res_sca = m_sca.op2_results.separation_final[1]

                    rtol = 1e-12 if size == 8 else 1e-6
                    np.testing.assert_array_equal(res_vec.node, nodes)
                    np.testing.assert_allclose(res_vec._times, times, rtol=1e-6)
                    np.testing.assert_allclose(res_vec.data, values, rtol=rtol)
                    np.testing.assert_array_equal(res_vec.node, res_sca.node)
                    np.testing.assert_allclose(res_vec._times, res_sca._times, rtol=1e-6)
                    np.testing.assert_allclose(res_vec.data, res_sca.data, rtol=rtol)

    def test_contact_traction_and_pressure_roundtrip(self):
        times = np.array([0.0, 1.0], dtype='float64')
        node_gridtype = np.array([[5, 0], [15, 0], [25, 0]], dtype='int32')
        values = np.array([
            [[1.0, 2.0, 3.0, 4.0], [5.0, 6.0, 7.0, 8.0], [9.0, 10.0, 11.0, 12.0]],
            [[1.5, 2.5, 3.5, 4.5], [5.5, 6.5, 7.5, 8.5], [9.5, 10.5, 11.5, 12.5]],
        ], dtype='float64')

        for size in (4, 8):
            with self.subTest(size=size):
                dc = _base_data_code(
                    'OBC1', table_code=20, num_wide=5,
                    analysis_code=6, is_sort1=True, thermal=0)
                dc['size'] = size
                obj = RealContactTractionAndPressureArray(dc, is_sort1=True, isubcase=1, dt=0.0)
                obj.ntimes = len(times)
                obj.ntotal = len(node_gridtype)
                obj.node_gridtype = node_gridtype.copy()
                obj._times = times.astype('float64' if size == 8 else 'float32')
                obj.times = obj._times
                obj.data = values.astype('float64' if size == 8 else 'float32')
                obj.is_built = True

                model = OP2(debug=False, mode='nx')
                model.contact_tractions_and_pressure[1] = obj

                with tempfile.TemporaryDirectory() as tmpdir:
                    op2_path = os.path.join(tmpdir, f'obc1_{size}.op2')
                    model.write_op2(op2_path, size=size)

                    m2 = OP2(debug=False, mode='nx')
                    m2.read_op2(op2_path)
                    res = m2.contact_tractions_and_pressure[1]

                    rtol = 1e-12 if size == 8 else 1e-6
                    np.testing.assert_array_equal(res.node_gridtype[:, 0], node_gridtype[:, 0])
                    np.testing.assert_allclose(res._times, times, rtol=1e-6)
                    np.testing.assert_allclose(res.data, values, rtol=rtol)

    def test_write_matpool_vectorized(self):
        from pyNastran.bdf.cards.dmig import DMIG
        # Construct a value whose float64 bits contain 0xFFFFFFFF in a 32-bit half
        bad_32 = np.array([-1, 0x3FF00000], dtype=np.int32).view(np.float64)[0]
        gcj = np.array([[1, 1], [1, 1], [2, 3], [5, 2], [5, 2]], dtype='int64')
        gci = np.array([[1, 1], [2, 1], [2, 3], [1, 2], [5, 2]], dtype='int64')
        values = np.array([1.25, bad_32, -4.5, 0.0, 9.75], dtype='float64')
        dmig = DMIG(
            name='KAAX', ifo=6, tin=2, tout=2, polar=0, ncols=3,
            GCj=gcj, GCi=gci, Real=values, Complex=None, finalize=True,
        )

        for size in (4, 8):
            with self.subTest(size=size):
                with tempfile.TemporaryDirectory() as tmpdir:
                    op2_path = os.path.join(tmpdir, f'matpool_{size}.op2')
                    with OP2StreamWriter(op2_path, nastran_format='nx', size=size) as writer:
                        writer.write(dmig)

                    m = OP2(debug=False, mode='nx')
                    m.read_op2(op2_path)
                    self.assertIn('KAAX', m.matrices)
                    mat = m.matrices['KAAX']
                    # Verify non-zero entries match (accounting for symmetric fill and -1 sentinel)
                    expected_vals = values.copy()
                    if size == 4:
                        expected_vals[1] = np.nextafter(bad_32, np.inf)
                    dense = mat.data.toarray()
                    # Check all written non-zero values appear in the matrix
                    for v in expected_vals:
                        if v != 0.0:
                            self.assertTrue(
                                np.any(np.isclose(dense, v, rtol=1e-14, atol=0.0)),
                                f'value {v} not found in MATPOOL matrix')

    def test_energy_real_and_complex_roundtrip(self):
        # RealStrainEnergyArray
        times = np.array([0.0, 1.0], dtype='float64')
        eids = np.array([[10, 20, 30], [10, 20, 0]], dtype='int32')
        rdata = np.array([
            [[1.1, 20.0, 0.5], [2.2, 40.0, 1.0], [3.3, 40.0, 1.5]],
            [[4.4, 50.0, 2.0], [5.5, 50.0, 2.5], [0.0, 0.0, 0.0]],
        ], dtype='float64')

        for size in (4, 8):
            with self.subTest(kind='real', size=size):
                dc = _base_data_code(
                    'ONRGY1', table_code=18, num_wide=4,
                    analysis_code=6, is_sort1=True, is_complex=False)
                dc['size'] = size
                dc['element_name'] = 'QUAD4'
                dc['element_type'] = 33
                obj = RealStrainEnergyArray(dc, is_sort1=True, isubcase=1, dt=0.0)
                obj.ntimes = 2
                obj.ntotal = 3
                obj.element = eids.copy()
                obj._times = times.astype('float64' if size == 8 else 'float32')
                obj.times = obj._times
                obj.data = rdata.astype('float64' if size == 8 else 'float32')
                obj.etotpos = np.array([10.0, 10.0], dtype='float32')
                obj.etotneg = np.array([0.0, 0.0], dtype='float32')
                obj.etot = np.array([10.0, 10.0], dtype='float32')
                obj.is_built = True

                model = OP2(debug=False, mode='nx')
                model.op2_results.strain_energy.cquad4_strain_energy[1] = obj

                with tempfile.TemporaryDirectory() as tmpdir:
                    op2_path = os.path.join(tmpdir, f'onrgy_real_{size}.op2')
                    model.write_op2(op2_path, size=size)

                    m2 = OP2(debug=False, mode='nx')
                    m2.read_op2(op2_path)
                    res = m2.op2_results.strain_energy.cquad4_strain_energy[1]
                    rtol = 1e-12 if size == 8 else 1e-6
                    np.testing.assert_array_equal(res.element, eids)
                    np.testing.assert_allclose(res.data[0], rdata[0], rtol=rtol)
                    np.testing.assert_allclose(res.data[1, :2], rdata[1, :2], rtol=rtol)

        # ComplexStrainEnergyArray
        freqs = np.array([10.0, 20.0], dtype='float64')
        ceids = np.array([[10, 20, 30], [10, 20, 30]], dtype='int32')
        cdata = np.array([
            [[1.1, 0.1, 20.0, 0.5], [2.2, 0.2, 40.0, 1.0], [3.3, 0.3, 40.0, 1.5]],
            [[4.4, 0.4, 30.0, 2.0], [5.5, 0.5, 30.0, 2.5], [6.6, 0.6, 40.0, 3.0]],
        ], dtype='float64')

        for size in (4, 8):
            with self.subTest(kind='complex', size=size):
                dc = _base_data_code(
                    'ONRGY1', table_code=18, num_wide=5,
                    analysis_code=5, is_sort1=True, is_complex=True)
                dc['size'] = size
                dc['element_name'] = 'QUAD4'
                dc['element_type'] = 33
                obj = ComplexStrainEnergyArray(dc, is_sort1=True, isubcase=1, dt=10.0)
                obj.ntimes = 2
                obj.ntotal = 3
                obj.element = ceids.copy()
                obj._times = freqs.astype('float64' if size == 8 else 'float32')
                obj.freqs = obj._times
                obj.data = cdata.astype('float64' if size == 8 else 'float32')
                obj.etotpos = np.array([10.0, 10.0], dtype='float32')
                obj.etotneg = np.array([0.0, 0.0], dtype='float32')
                obj.etot = np.array([10.0, 10.0], dtype='float32')
                obj.is_built = True

                model = OP2(debug=False, mode='nx')
                model.op2_results.strain_energy.cquad4_strain_energy[1] = obj

                with tempfile.TemporaryDirectory() as tmpdir:
                    op2_path = os.path.join(tmpdir, f'onrgy_complex_{size}.op2')
                    model.write_op2(op2_path, size=size)

                    m2 = OP2(debug=False, mode='nx')
                    m2.read_op2(op2_path)
                    res = m2.op2_results.strain_energy.cquad4_strain_energy[1]
                    rtol = 1e-12 if size == 8 else 1e-6
                    np.testing.assert_array_equal(res.element, ceids)
                    np.testing.assert_allclose(res.data, cdata, rtol=rtol)

    def test_grid_point_forces_real_and_complex_roundtrip(self):
        # Verify _pack_element_names matches interlace_bytes for 64-bit
        enames = np.array(['QUAD4', 'F-OF-SPC', '*TOTALS*'], dtype='U8')
        packed8 = _pack_element_names(enames, size=8)
        for i, ename in enumerate(enames.tolist()):
            expected = interlace_bytes(b'%-8s' % ename.encode('ascii'))
            self.assertEqual(packed8[i].tobytes(), expected)

        node_element = np.array([
            [[1, 101], [1, 0], [1, 0]],
            [[1, 101], [1, 0], [1, 0]],
        ], dtype='int32')
        element_names = np.array([
            ['QUAD4', 'F-OF-SPC', '*TOTALS*'],
            ['QUAD4', 'F-OF-SPC', '*TOTALS*'],
        ], dtype='U8')

        # RealGridPointForcesArray
        times = np.array([0.0, 0.5], dtype='float64')
        rdata = np.arange(2 * 3 * 6, dtype='float64').reshape(2, 3, 6) * 0.25
        for size in (4, 8):
            with self.subTest(kind='real', size=size):
                dc = _base_data_code(
                    'OGPFB1', table_code=19, num_wide=10,
                    analysis_code=6, is_sort1=True, is_complex=False)
                dc['size'] = size
                obj = RealGridPointForcesArray(dc, is_sort1=True, isubcase=1, dt=0.0)
                obj.ntimes = 2
                obj.ntotal = 3
                obj._ntotals = [3, 3]
                obj.node_element = node_element.copy()
                obj.element_names = element_names.copy()
                obj._times = times.astype('float64' if size == 8 else 'float32')
                obj.times = obj._times
                obj.data = rdata.astype('float64' if size == 8 else 'float32')
                obj.etotpos = np.array([10.0, 10.0], dtype='float32')
                obj.etotneg = np.array([0.0, 0.0], dtype='float32')
                obj.etot = np.array([10.0, 10.0], dtype='float32')
                obj.is_built = True

                model = OP2(debug=False, mode='nx')
                model.grid_point_forces[1] = obj

                with tempfile.TemporaryDirectory() as tmpdir:
                    op2_path = os.path.join(tmpdir, f'ogf_real_{size}.op2')
                    model.write_op2(op2_path, size=size)

                    m2 = OP2(debug=False, mode='nx')
                    m2.read_op2(op2_path)
                    res = m2.grid_point_forces[1]
                    rtol = 1e-12 if size == 8 else 1e-6
                    np.testing.assert_array_equal(res.node_element, node_element)
                    self.assertEqual(
                        [s.strip() for s in res.element_names.ravel().tolist()],
                        [s.strip() for s in element_names.ravel().tolist()])
                    np.testing.assert_allclose(res.data, rdata, rtol=rtol)

        # ComplexGridPointForcesArray
        freqs = np.array([10.0, 20.0], dtype='float64')
        cdata = (rdata + 1j * (rdata + 0.5)).astype('complex128')
        for size in (4, 8):
            with self.subTest(kind='complex', size=size):
                dc = _base_data_code(
                    'OGPFB1', table_code=19, num_wide=16,
                    analysis_code=5, is_sort1=True, is_complex=True)
                dc['size'] = size
                obj = ComplexGridPointForcesArray(dc, is_sort1=True, isubcase=1, dt=10.0)
                obj.ntimes = 2
                obj.ntotal = 3
                obj._ntotals = [3, 3]
                obj.node_element = node_element.copy()
                obj.element_names = element_names.copy()
                obj._times = freqs.astype('float64' if size == 8 else 'float32')
                obj.freqs = obj._times
                obj.data = cdata.astype('complex128' if size == 8 else 'complex64')
                obj.is_built = True

                model = OP2(debug=False, mode='nx')
                model.grid_point_forces[1] = obj

                with tempfile.TemporaryDirectory() as tmpdir:
                    op2_path = os.path.join(tmpdir, f'ogf_complex_{size}.op2')
                    model.write_op2(op2_path, size=size)

                    m2 = OP2(debug=False, mode='nx')
                    m2.read_op2(op2_path)
                    res = m2.grid_point_forces[1]
                    rtol = 1e-12 if size == 8 else 1e-6
                    np.testing.assert_array_equal(res.node_element, node_element)
                    self.assertEqual(
                        [s.strip() for s in res.element_names.ravel().tolist()],
                        [s.strip() for s in element_names.ravel().tolist()])
                    np.testing.assert_allclose(res.data, cdata, rtol=rtol)

    def test_lama_real_complex_buckling_roundtrip(self):
        nmodes = 4
        mode = np.array([1, 2, 3, 4], dtype='int32')
        order = np.array([4, 2, 1, 3], dtype='int32')

        # RealEigenvalues (LAMA)
        for size in (4, 8):
            with self.subTest(kind='LAMA', size=size):
                lama = RealEigenvalues('REAL MODES', 'LAMA', nmodes=nmodes)
                lama.mode[:] = mode
                lama.extraction_order[:] = order
                lama.eigenvalues[:] = [100.0, 400.0, 900.0, 1600.0]
                lama.radians[:] = [10.0, 20.0, 30.0, 40.0]
                lama.cycles[:] = lama.radians / (2.0 * np.pi)
                lama.generalized_mass[:] = [1.0, 1.5, 2.0, 2.5]
                lama.generalized_stiffness[:] = lama.eigenvalues * lama.generalized_mass

                model = OP2(debug=False, mode='nx')
                model.eigenvalues['REAL MODES'] = lama

                with tempfile.TemporaryDirectory() as tmpdir:
                    op2_path = os.path.join(tmpdir, f'lama_{size}.op2')
                    model.write_op2(op2_path, size=size)

                    m_vec = OP2(debug=False, mode='nx')
                    m_vec.use_vector = True
                    m_vec.read_op2(op2_path)
                    r_vec = m_vec.eigenvalues['REAL MODES']

                    m_sca = OP2(debug=False, mode='nx')
                    m_sca.use_vector = False
                    m_sca.read_op2(op2_path)
                    r_sca = m_sca.eigenvalues['REAL MODES']

                    rtol = 1e-12 if size == 8 else 1e-6
                    for attr in ('mode', 'extraction_order'):
                        np.testing.assert_array_equal(getattr(r_vec, attr), getattr(lama, attr))
                        np.testing.assert_array_equal(getattr(r_vec, attr), getattr(r_sca, attr))
                    for attr in ('eigenvalues', 'radians', 'cycles', 'generalized_mass', 'generalized_stiffness'):
                        np.testing.assert_allclose(getattr(r_vec, attr), getattr(lama, attr), rtol=rtol)
                        np.testing.assert_allclose(getattr(r_vec, attr), getattr(r_sca, attr), rtol=rtol)

        # ComplexEigenvalues (CLAMA)
        for size in (4, 8):
            with self.subTest(kind='CLAMA', size=size):
                clama = ComplexEigenvalues('COMPLEX MODES', 'CLAMA', nmodes=nmodes)
                clama.mode[:] = mode
                clama.extraction_order[:] = order
                clama.eigenvalues[:] = [-0.5 + 10.0j, -1.0 + 20.0j, -1.5 + 30.0j, -2.0 + 40.0j]
                clama.cycles[:] = clama.eigenvalues.imag / (2.0 * np.pi)
                clama.damping[:] = [0.01, 0.02, 0.03, 0.04]

                model = OP2(debug=False, mode='nx')
                model.eigenvalues['COMPLEX MODES'] = clama

                with tempfile.TemporaryDirectory() as tmpdir:
                    op2_path = os.path.join(tmpdir, f'clama_{size}.op2')
                    model.write_op2(op2_path, size=size)

                    m_vec = OP2(debug=False, mode='nx')
                    m_vec.use_vector = True
                    m_vec.read_op2(op2_path)
                    r_vec = m_vec.eigenvalues['COMPLEX MODES']

                    m_sca = OP2(debug=False, mode='nx')
                    m_sca.use_vector = False
                    m_sca.read_op2(op2_path)
                    r_sca = m_sca.eigenvalues['COMPLEX MODES']

                    rtol = 1e-12 if size == 8 else 1e-6
                    np.testing.assert_array_equal(r_vec.mode, clama.mode)
                    np.testing.assert_array_equal(r_vec.extraction_order, clama.extraction_order)
                    np.testing.assert_allclose(r_vec.eigenvalues, clama.eigenvalues, rtol=rtol)
                    np.testing.assert_allclose(r_vec.cycles, clama.cycles, rtol=rtol)
                    np.testing.assert_allclose(r_vec.damping, clama.damping, rtol=rtol)
                    np.testing.assert_allclose(r_vec.eigenvalues, r_sca.eigenvalues, rtol=rtol)
                    np.testing.assert_allclose(r_vec.cycles, r_sca.cycles, rtol=rtol)
                    np.testing.assert_allclose(r_vec.damping, r_sca.damping, rtol=rtol)

        # BucklingEigenvalues (BLAMA)
        for size in (4, 8):
            with self.subTest(kind='BLAMA', size=size):
                blama = BucklingEigenvalues('BUCKLING MODES', 'BLAMA', nmodes=nmodes)
                blama.mode[:] = mode
                blama.extraction_order[:] = order
                blama.eigenvalues[:] = [1.5, 2.5, 3.5, 4.5]
                blama.omegas[:] = [11.0, 22.0, 33.0, 44.0]
                blama.freqs[:] = [1.1, 2.2, 3.3, 4.4]
                blama.generalized_mass[:] = [1.0, 1.0, 1.0, 1.0]
                blama.generalized_stiffness[:] = [1.5, 2.5, 3.5, 4.5]

                model = OP2(debug=False, mode='nx')
                model.eigenvalues['BUCKLING MODES'] = blama

                with tempfile.TemporaryDirectory() as tmpdir:
                    op2_path = os.path.join(tmpdir, f'blama_{size}.op2')
                    model.write_op2(op2_path, size=size)

                    m_vec = OP2(debug=False, mode='nx')
                    m_vec.use_vector = True
                    m_vec.read_op2(op2_path)
                    r_vec = m_vec.eigenvalues['BUCKLING MODES']

                    m_sca = OP2(debug=False, mode='nx')
                    m_sca.use_vector = False
                    m_sca.read_op2(op2_path)
                    r_sca = m_sca.eigenvalues['BUCKLING MODES']

                    rtol = 1e-12 if size == 8 else 1e-6
                    for attr in ('mode', 'extraction_order'):
                        np.testing.assert_array_equal(getattr(r_vec, attr), getattr(blama, attr))
                        np.testing.assert_array_equal(getattr(r_vec, attr), getattr(r_sca, attr))
                    for attr in ('eigenvalues', 'omegas', 'freqs', 'generalized_mass', 'generalized_stiffness'):
                        np.testing.assert_allclose(getattr(r_vec, attr), getattr(blama, attr), rtol=rtol)
                        np.testing.assert_allclose(getattr(r_vec, attr), getattr(r_sca, attr), rtol=rtol)

    def test_acoustic_sort2_vectorized(self):
        # AcousticResultArray SORT2 with ragged frequencies + 32/64-bit roundtrip
        for size in (4, 8):
            with self.subTest(cls='AcousticResultArray', size=size):
                fdtype = np.float64 if size == 8 else np.float32
                cdtype = np.complex128 if size == 8 else np.complex64
                dc = _base_data_code(
                    'OACVELO2', table_code=53, num_wide=7,
                    analysis_code=5, is_sort1=False, is_complex=True)
                dc['size'] = size
                arr = AcousticResultArray(dc, is_sort1=False, isubcase=1, dt=10.0)
                f1 = np.array([100.0, 200.0, 300.0], dtype=fdtype)
                v1 = (np.arange(9, dtype=fdtype).reshape(3, 3) + 1j * np.ones((3, 3), dtype=fdtype)).astype(cdtype)
                f2 = np.array([100.0, 300.0], dtype=fdtype)
                v2 = (np.arange(6, dtype=fdtype).reshape(2, 3) * 2.0 + 2j * np.ones((2, 3), dtype=fdtype)).astype(cdtype)
                arr.add_sort2(101, f1, v1)
                arr.add_sort2(202, f2, v2)
                self.assertEqual(len(arr._sort2_records), 2)
                arr.finalize()

                np.testing.assert_array_equal(arr.ids, np.array([101, 202], dtype='int32'))
                np.testing.assert_allclose(arr.freqs, f1)
                np.testing.assert_allclose(arr.data[:, 0, :], v1)
                np.testing.assert_allclose(arr.data[[0, 2], 1, :], v2)
                self.assertTrue(np.all(np.isnan(arr.data[1, 1, :])))

                model = OP2(debug=False, mode='nx')
                model.op2_results.acoustic.velocity[1] = arr
                with tempfile.TemporaryDirectory() as tmpdir:
                    op2_path = os.path.join(tmpdir, f'oacvelo2_{size}.op2')
                    model.write_op2(op2_path, size=size)
                    m2 = OP2(debug=False, mode='nx')
                    m2.read_op2(op2_path)
                    res = m2.op2_results.acoustic.velocity[1]
                    self.assertEqual(arr, res)

        # ContributionArray SORT2 with bytes panel names + ragged frequencies + 32/64-bit roundtrip
        for size in (4, 8):
            with self.subTest(cls='ContributionArray', size=size):
                fdtype = np.float64 if size == 8 else np.float32
                cdtype = np.complex128 if size == 8 else np.complex64
                dc = _base_data_code(
                    'OUGPC2', table_code=49, num_wide=3,
                    analysis_code=5, is_sort1=False, is_complex=True)
                dc['size'] = size
                arr = ContributionArray(dc, is_sort1=False, isubcase=1, dt=10.0)
                f1 = np.array([100.0, 200.0, 300.0], dtype=fdtype)
                f2 = np.array([200.0, 300.0], dtype=fdtype)
                v1 = np.array([1 + 2j, 3 + 4j, 5 + 6j], dtype=cdtype)
                v2 = np.array([7 + 8j, 9 + 10j], dtype=cdtype)
                arr.add_sort2((10, 1), b'PANEL1', f1, v1)
                arr.add_sort2((10, 1), b'PANEL2', f2, v2)
                arr.add_sort2((20, 2), b'PANEL1', f1, v1 * 2.0)
                self.assertEqual(len(arr._sort2_records), 3)
                arr.finalize()

                self.assertEqual(arr.data.shape, (2, 3, 2))
                np.testing.assert_array_equal(arr.ids, np.array([b'PANEL1', b'PANEL2'], dtype='|S8'))
                np.testing.assert_allclose(arr.data[0, :, 0], v1)
                np.testing.assert_allclose(arr.data[0, 1:, 1], v2)
                self.assertTrue(np.isnan(arr.data[0, 0, 1]))
                np.testing.assert_allclose(arr.data[1, :, 0], v1 * 2.0)
                self.assertTrue(np.all(np.isnan(arr.data[1, :, 1])))

                model = OP2(debug=False, mode='nx')
                model.op2_results.acoustic.panel_contributions[1] = arr
                with tempfile.TemporaryDirectory() as tmpdir:
                    op2_path = os.path.join(tmpdir, f'ougpc2_{size}.op2')
                    model.write_op2(op2_path, size=size)
                    m2 = OP2(debug=False, mode='nx')
                    m2.read_op2(op2_path)
                    res = m2.op2_results.acoustic.panel_contributions[1]
                    self.assertEqual(arr, res)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
