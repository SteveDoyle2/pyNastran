import os
import unittest
import numpy as np

from pyNastran.op2.tables.oug.oug_displacements import (
    RealDisplacementArray, ComplexDisplacementArray)

#from pyNastran.op2.tables.oug.oug_velocities import (
    #RealVelocityArray, ComplexVelocityArray)

#from pyNastran.op2.tables.oug.oug_accelerations import (
    #RealAccelerationArray, ComplexAccelerationArray)

#from pyNastran.op2.tables.oug.oug_temperatures import (
    #RealTemperatureArray)

from pyNastran.op2.tables.oug.oug_eigenvectors import (
    RealEigenvectorArray, ComplexEigenvectorArray,
)

#from pyNastran.op2.tables.opg_appliedLoads.opg_load_vector import RealThermalVelocityVectorArray


class TestOUG(unittest.TestCase):
    def test_real(self):
        """tests real displacements"""
        table_name = 'OUGV1'
        node_gridtype = np.zeros((10, 2), dtype='int32')
        node_gridtype[:, 0] = np.arange(1, 11)
        data = np.zeros((1, 10, 6), dtype='float32')
        isubcase = 1
        disp = RealDisplacementArray.add_static_case(
            table_name, node_gridtype, data, isubcase, is_sort1=True)
        disp.code_information()
        with open('disp.f06', 'w') as f06_file:
            disp.write_f06(f06_file, header=None, page_stamp='PAGE %s',
                           page_num=1, is_mag_phase=False, is_sort1=True)

        itable = 1
        new_result = False
        date = None
        with open('disp.op2', 'wb') as op2_file, open('disp.txt', 'w') as fascii:
            disp.write_op2(op2_file, fascii, itable, new_result,
                  date, is_mag_phase=False, endian=b'<')
        os.remove('disp.f06')
        os.remove('disp.op2')
        os.remove('disp.txt')

    def test_eigenvectors(self):
        """tests real displacements"""
        table_name = 'OUGV1'
        node_gridtype = np.zeros((10, 2), dtype='int32')
        node_gridtype[:, 0] = np.arange(1, 11)
        isubcase = 1

        nmodes = 3
        data = np.zeros((nmodes, 10, 6), dtype='float32')

        modes = np.arange(nmodes, dtype='int32')
        eigenvalues = np.zeros(nmodes, dtype='float32')
        mode_cycles = np.zeros(nmodes, dtype='float32')
        eig = RealEigenvectorArray.add_modal_case(
            table_name, node_gridtype, data, isubcase,
            modes, eigenvalues, mode_cycles, is_sort1=True)
        eig.code_information()
        with open('eig.f06', 'w') as f06_file:
            eig.write_f06(f06_file, header=None, page_stamp='PAGE %s',
                           page_num=1, is_mag_phase=False, is_sort1=True)

        itable = 1
        new_result = False
        date = None
        with open('eig.op2', 'wb') as op2_file, open('eig.txt', 'w') as fascii:
            eig.write_op2(op2_file, fascii, itable, new_result,
                  date, is_mag_phase=False, endian=b'>')
        os.remove('eig.f06')
        os.remove('eig.op2')
        os.remove('eig.txt')

    def test_eigenvector_mac(self):
        """
        RealEigenvectorArray.mac (rtol 1e-12 vs a per-pair loop with np.vdot):
        - real: auto-MAC diagonal is 1 and symmetric; scaling/sign of the modes
          does not change it; common_nodes subset
        - complex: a mode times exp(i*theta) has MAC=1 with itself (needs the
          conjugate transpose); the result is real and in [0, 1]
        """
        rng = np.random.default_rng(42)
        nnodes, nmodes = 10, 4
        node_gridtype = np.ones((nnodes, 2), dtype='int32')
        node_gridtype[:, 0] = np.arange(1, nnodes + 1)
        modes = np.arange(1, nmodes + 1, dtype='int32')
        zeros = np.zeros(nmodes, dtype='float32')

        def make(data: np.ndarray) -> RealEigenvectorArray:
            return RealEigenvectorArray.add_modal_case(
                'OUGV1', node_gridtype, data, 1, modes, zeros, zeros, is_sort1=True)

        def reference(phi1: np.ndarray, phi2: np.ndarray) -> np.ndarray:
            out = np.zeros((phi1.shape[1], phi2.shape[1]))
            for i in range(phi1.shape[1]):
                for j in range(phi2.shape[1]):
                    out[i, j] = (np.abs(np.vdot(phi1[:, i], phi2[:, j]))**2 /
                                 (np.vdot(phi1[:, i], phi1[:, i]).real *
                                  np.vdot(phi2[:, j], phi2[:, j]).real))
            return out

        data = rng.standard_normal((nmodes, nnodes, 6))
        eig = make(data)
        auto = eig.mac(eig)
        assert auto.shape == (nmodes, nmodes), auto.shape
        np.testing.assert_allclose(np.diag(auto), 1.0, rtol=1e-12)
        np.testing.assert_allclose(auto, auto.T, rtol=1e-12)
        np.testing.assert_allclose(auto, reference(eig.get_phi(), eig.get_phi()), rtol=1e-12)

        scale = np.array([2.0, -0.5, 1e3, -1.0])[:, None, None]
        np.testing.assert_allclose(eig.mac(make(data * scale)), auto, rtol=1e-12)

        common = np.array([2, 5, 7])
        data2 = rng.standard_normal((3, nnodes, 6))
        eig2 = RealEigenvectorArray.add_modal_case(
            'OUGV1', node_gridtype, data2, 1, modes[:3], zeros[:3], zeros[:3], is_sort1=True)
        cross = eig.mac(eig2, common_nodes=common)
        assert cross.shape == (nmodes, 3), cross.shape
        np.testing.assert_allclose(
            cross, reference(eig.get_phi(common), eig2.get_phi(common)), rtol=1e-12)

        cdata = data + 1j * rng.standard_normal((nmodes, nnodes, 6))
        ceig = make(cdata)
        rotated = make(cdata * np.exp(1j * np.array([0.3, 1.0, 2.0, -2.5]))[:, None, None])
        cmac = ceig.mac(rotated)
        assert not np.iscomplexobj(cmac)
        np.testing.assert_allclose(np.diag(cmac), 1.0, rtol=1e-12)
        np.testing.assert_allclose(cmac, reference(ceig.get_phi(), rotated.get_phi()),
                                   rtol=1e-12)
        assert cmac.min() >= 0.0 and cmac.max() <= 1.0 + 1e-12

    def test_transient(self):
        """tests transient displacements"""
        table_name = 'OUGV1'
        node_gridtype = np.zeros((10, 2), dtype='int32')
        node_gridtype[:, 0] = np.arange(1, 11, dtype='int32')
        isubcase = 1

        ntimes = 3
        data = np.zeros((ntimes, 10, 6), dtype='float32')

        times = np.linspace(0., 1., num=ntimes, dtype='float32')
        tdisp = RealDisplacementArray.add_transient_case(
            table_name, node_gridtype, data, isubcase,
            times, is_sort1=True)
        tdisp.code_information()
        header = []
        with open('tdisp.f06', 'w') as f06_file:
            tdisp.write_f06(f06_file, header=header, page_stamp='PAGE %s',
                           page_num=1, is_mag_phase=False, is_sort1=True)

        itable = 1
        new_result = False
        date = None
        with open('tdisp.op2', 'wb') as op2_file, open('tdisp.txt', 'w') as fascii:
            tdisp.write_op2(op2_file, fascii, itable, new_result,
                  date, is_mag_phase=False, endian=b'<')
        os.remove('tdisp.f06')
        os.remove('tdisp.op2')
        os.remove('tdisp.txt')

    def test_freq(self):
        """tests complex displacements"""
        table_name = 'OUGV1'
        node_gridtype = np.zeros((10, 2), dtype='int32')
        node_gridtype[:, 0] = np.arange(1, 11)
        isubcase = 1

        nfreqs = 3
        data = np.zeros((nfreqs, 10, 6), dtype='float32')

        freqs = np.zeros(nfreqs, dtype='float32')
        cdisp = ComplexDisplacementArray.add_freq_case(
            table_name, node_gridtype, data, isubcase,
            freqs, is_sort1=True)
        cdisp.code_information()
        header = ['', '', '',]
        with open('cdisp.f06', 'w') as f06_file:
            cdisp.write_f06(f06_file, header=header, page_stamp='PAGE %s',
                           page_num=1, is_mag_phase=False, is_sort1=True)

        itable = 1
        new_result = False
        date = None
        with open('cdisp.op2', 'wb') as op2_file, open('cdisp.txt', 'w') as fascii:
            cdisp.write_op2(op2_file, fascii, itable, new_result,
                  date, is_mag_phase=False, endian=b'<')
        os.remove('cdisp.f06')
        os.remove('cdisp.op2')
        os.remove('cdisp.txt')

if __name__ == '__main__':   # pragma: no cover
    unittest.main()
