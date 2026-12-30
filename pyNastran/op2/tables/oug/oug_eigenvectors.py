from __future__ import annotations
from typing import Optional
import numpy as np

from pyNastran.op2.result_objects.scalar6_table_object import float_types
from pyNastran.op2.result_objects.table_object import RealTableArray, ComplexTableArray
from pyNastran.f06.f06_formatting import write_floats_13e


def _column_scale(phi: np.ndarray) -> np.ndarray:
    """max |phi| per mode (column); 1.0 for an all-zero mode"""
    scale = np.abs(phi).max(axis=0)
    scale[scale == 0.] = 1.
    return scale


class ComplexEigenvectorArray(ComplexTableArray):
    table_code: int = 7

    def __init__(self, data_code, is_sort1: bool, isubcase: int, dt: int):
        ComplexTableArray.__init__(self, data_code, is_sort1, isubcase, dt)

    def get_phi(self, common_nodes: Optional[np.ndarray]=None) -> np.ndarray:
        """
        gets the eigenvector matrix

        Returns
        -------
        phi : (ndof, nmodes)
            the eigenvector matrix

        TODO: doesn't consider SPOINTs/EPOINTs
        """
        if common_nodes is not None:
            missing_nodes = np.setdiff1d(common_nodes, self.node_gridtype[:, 0])
            if len(missing_nodes):
                raise RuntimeError(f'missing_nodes = {missing_nodes}')
            inode = np.searchsorted(self.node_gridtype[:, 0], common_nodes)
            assert np.array_equal(self.node_gridtype[inode, 0], common_nodes)
            data = self.data[:, inode, :]
        else:
            data = self.data
        nmodes, nnodes = data.shape[:2]
        ndof = nnodes * 6
        phi_transpose = data.reshape(nmodes, ndof)
        return phi_transpose.T

    @classmethod
    def phi_to_data(cls, phi: np.ndarray) -> np.ndarray:
        """(ndof, nmodes) -> (nmodes, nnodes, 6)"""
        ndof, nmodes = phi.shape
        nnodes = ndof // 6
        assert ndof % 6 == 0, phi.shape
        phi2 = phi.T  # nmodes, ndof
        data = phi2.reshape(nmodes, nnodes, 6)
        return data

    def set_phi(self, phi: np.ndarray) -> None:
        """(ndof, nmodes) -> (nmodes, nnodes, 6)"""
        self.data = self.phi_to_data(phi)

    def write_f06(self, f06_file, header=None, page_stamp: str='PAGE %s',
                  page_num: int=1, is_mag_phase: bool=False, is_sort1: bool=True):
        if header is None:
            header = []

        words = []
        #freq = self.eigrs[i]
        #freq = 0.0
        #words.append('%16s = %12E\n' % ('EIGENVALUE', freq))
        #words.append('%%16s = %%12E\n')
        has_cycle = False
        if hasattr(self, 'cycles'):
            has_cycle = True
        #if has_cycle:
        #words.append('%s = %s          C O M P L E X   E I G E N V E C T O R   N O. %s\n' % ('%16s', '%12E', '%10i'))
            #msg.append('%16s = %12E          C O M P L E X   E I G E N V E C T O R   N O . %10i\n \n' % ('CYCLES', self.mode_cycle, imode))
        #else:
        words.append('      COMPLEX EIGENVALUE = %s, %s\n' % ('%12E', '%12E'))
        words.append('                                       C O M P L E X   E I G E N V E C T O R   NO. %s\n' % '%10i')
        #msg.append('                                         C O M P L E X   E I G E N V E C T O R   N O . %10i\n \n' % (imode))

        #msg.append('      POINT ID.   TYPE          T1             T2             T3             R1             R2             R3\n')
        #words += self.get_table_marker()
        return self._write_f06_transient_block(words, header, page_stamp, page_num, f06_file, is_mag_phase, is_sort1)


class RealEigenvectorArray(RealTableArray):
    table_code: int = 7

    def __init__(self, data_code, is_sort1: bool,
                 isubcase: int, dt, f06_flag: bool=False):
        RealTableArray.__init__(self, data_code, is_sort1, isubcase, dt)
        # assert self.data_code['name'] == 'mode', self.data_code

    def scale(self, factors: np.ndarray) -> None:
        """
        generic scaling of a mode by a series of factors.
        Can generate a series of modes with a single call.
        """
        assert factors.dtype.name in ['complex64', 'complex128', 'float64', 'float32'], factors.dtype.name
        assert factors.ndim == 2, factors.shape
        nold_modes, nnew_modes = factors.shape
        self.modes = np.array(nnew_modes, dtype='int32')

        nold_modes_og, nnodes, six = self.data.shape
        assert nold_modes == nold_modes_og, (nold_modes, nold_modes_og)

        # checking the einsum
        data2 = np.zeros((nnew_modes, nnodes, 6), dtype=factors.dtype)
        for nmode in range(nnew_modes):
            for omode in range(nold_modes):
                tempi = factors[omode, nmode] * self.data[omode, :, :]
                data2[nmode, :, :] += tempi

        # new = factors * modes
        data = np.einsum('ij,ilm->jlm', factors, self.data)
        assert data.shape == (nnew_modes, nnodes, 6), data.shape
        assert np.allclose(data, data2)
        self.data = data

    def get_phi(self, common_nodes: Optional[np.ndarray]=None) -> np.ndarray:
        """
        gets the eigenvector matrix

        Returns
        -------
        phi : (ndof, nmodes)
            the eigenvector matrix

        TODO: doesn't consider SPOINTs/EPOINTs
        """
        if common_nodes is not None:
            missing_nodes = np.setdiff1d(common_nodes, self.node_gridtype[:, 0])
            if len(missing_nodes):
                raise RuntimeError(f'missing_nodes = {missing_nodes}')
            inode = np.searchsorted(self.node_gridtype[:, 0], common_nodes)
            assert np.array_equal(self.node_gridtype[inode, 0], common_nodes)
            data = self.data[:, inode, :]
        else:
            data = self.data
        nmodes, nnodes = data.shape[:2]
        ndof = nnodes * 6
        phi_transpose = data.reshape(nmodes, ndof)
        return phi_transpose.T

    @classmethod
    def phi_to_data(cls, phi: np.ndarray) -> np.ndarray:
        """(ndof, nmodes) -> (nmodes, nnodes, 6)"""
        ndof, nmodes = phi.shape
        nnodes = ndof // 6
        assert ndof % 6 == 0, phi.shape
        phi2 = phi.T  # nmodes, ndof
        data = phi2.reshape(nmodes, nnodes, 6)
        return data

    def set_phi(self, phi: np.ndarray) -> None:
        """(ndof, nmodes) -> (nmodes, nnodes, 6)"""
        self.data = self.phi_to_data(phi)

    def mac(self, obj: RealEigenvectorArray | ComplexEigenvectorArray,
            common_nodes: Optional[np.ndarray]=None) -> np.ndarray:
        """
        Gets the modal assurance criterion (MAC)

        MAC[i, j] = |phi1_i^H phi2_j|^2 / ((phi1_i^H phi1_i) (phi2_j^H phi2_j))

        Parameters
        ----------
        obj : RealEigenvectorArray | ComplexEigenvectorArray
            defines the phi2 matrix
        common_nodes : (nnodes,) int array; default=None
            sorted node ids to compare (both objects must have them);
            None: all nodes (both objects must have the same nodes)

        Returns
        -------
        mac_matrix: (nmodes1, nmodes2) float array
            the MAC matrix; 1.0 for parallel shapes, 0.0 for orthogonal ones

        Notes
        -----
        The MAC does not depend on how the modes are scaled (mass, max, or
        unit normalized) or on their sign, so no normalization is needed.
        The number of degrees of freedom (rows) in both mode shape matrices
        must be the same.  For complex modes, phi^H is the conjugate
        transpose, so the MAC stays real and in [0, 1].
        """
        phi1 = self.get_phi(common_nodes)
        phi2 = obj.get_phi(common_nodes)
        ndof1, nmodes1 = phi1.shape
        ndof2, nmodes2 = phi2.shape
        assert ndof1 == ndof2, (ndof1, ndof2)
        # The MAC is scale invariant, so scale each mode to max|phi| = 1
        # (stays float32).  Squaring tiny float32 components underflows; after
        # scaling, any term that underflows is < ~1e-38 of the largest one
        # and doesn't change the MAC, so the underflow is ignored.
        with np.errstate(under='ignore'):
            phi1 = phi1 / _column_scale(phi1)
            phi2 = phi2 / _column_scale(phi2)
            cross = phi1.conj().T @ phi2  # (nmodes1, nmodes2)
            norm1 = np.einsum('ij,ij->j', phi1.conj(), phi1).real  # |phi1_i|^2
            norm2 = np.einsum('ij,ij->j', phi2.conj(), phi2).real
            mac_matrix = np.abs(cross)**2 / np.outer(norm1, norm2)
        return mac_matrix

    def write_f06(self, f06_file, header=None, page_stamp='PAGE %s',
                  page_num: int=1, is_mag_phase: bool=False, is_sort1: bool=True):
        if header is None:
            header = []
        #if self.nonlinear_factor not in (None, np.nan):
            #return self._write_f06_transient(header, page_stamp, page_num, f06_file,
                                             #is_mag_phase=is_mag_phase, is_sort1=is_sort1)
        # modes get added
        # should be 22s
        words = (
            '      EIGENVALUE = %11.6E\n'
            '          CYCLES = %11.6E           R E A L   E I G E N V E C T O R   N O . %10d\n \n' \
            '      POINT ID.   TYPE          T1             T2             T3             R1             R2             R3\n' \
            # '                                         R E A L   E I G E N V E C T O R   N O .\n'
        )

        #if not len(header) >= 3:
            #header.append('')

        # no self.cycles
        # cycle = freq = eign / (2*pi)
        if hasattr(self, 'eigns'):
            # modes
            eigns = self.eigns
        else:
            assert hasattr(self, 'eigrs'), self.data_code
            eigns = self.eigrs
        omegas = np.sqrt(np.abs(eigns))
        freqs = omegas / (2 * np.pi)
        for itime in range(self.ntimes):
            node = self.node_gridtype[:, 0]
            gridtype = self.node_gridtype[:, 1]
            t1 = self.data[itime, :, 0]
            t2 = self.data[itime, :, 1]
            t3 = self.data[itime, :, 2]
            r1 = self.data[itime, :, 3]
            r2 = self.data[itime, :, 4]
            r3 = self.data[itime, :, 5]

            dt = self._times[itime]
            # '      EIGENVALUE = -4.811883E-04'
            # '          CYCLES =  3.491224E-03         R E A L   E I G E N V E C T O R   N O .          1'
            # assert self.data_code['name'] == 'mode', self.data_code
            # 'data_names': ['mode', 'eign', 'mode_cycle']
            eign = eigns[itime]
            freq = freqs[itime]
            # header[0] = f'      EIGENVALUE = {eign:10.4E}\n'
            # if isinstance(dt, float_types):
            #     header[1] = ' %s = %10.4E\n' % (self.data_code['name'], dt)
            # else:
            #     header[1] = ' %s = %10d\n' % (self.data_code['name'], dt)
            f06_file.write(''.join(header + [words % (eign, freq, dt)]))
            for node_id, gridtypei, t1i, t2i, t3i, r1i, r2i, r3i in zip(node, gridtype, t1, t2, t3, r1, r2, r3):
                sgridtype = self.recast_gridtype_as_string(gridtypei)
                vals = [t1i, t2i, t3i, r1i, r2i, r3i]
                vals2 = write_floats_13e(vals)
                (dx, dy, dz, rx, ry, rz) = vals2
                f06_file.write(
                    '%14d %6s     %-13s  %-13s  %-13s  %-13s  %-13s  %s\n' % (
                        node_id, sgridtype, dx, dy, dz, rx, ry, rz))

            f06_file.write(page_stamp % page_num)
            page_num += 1
        return page_num - 1
