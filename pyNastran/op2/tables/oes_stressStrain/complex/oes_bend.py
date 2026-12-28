import copy
from itertools import cycle

from struct import pack
import numpy as np

from pyNastran.utils.numpy_utils import integer_types
from pyNastran.op2.op2_interface.write_utils import (
    write_caller, pack_table4_header, view_ints_as_fdtype, FDTYPE8)
from pyNastran.op2.result_objects.op2_objects import get_complex_times_dtype
from pyNastran.op2.result_objects.utils_pandas import build_dataframe_transient_header, build_pandas_transient_element_node
from pyNastran.op2.tables.oes_stressStrain.real.oes_objects import (
    StressObject, StrainObject, OES_Object,
    slice_eids_by_index)
from pyNastran.f06.f06_formatting import write_imag_floats_13e


class ComplexBendArray(OES_Object):
    """
    Common class for:
     - ComplexBendStressArray
     - ComplexBendStrainArray
    """
    def __init__(self, data_code, is_sort1, isubcase, dt):
        OES_Object.__init__(self, data_code, isubcase, apply_data_code=False)   ## why???
        self.element_node = None
        #self.code = [self.format_code, self.sort_code, self.s_code]

        #self.ntimes = 0  # or frequency/mode
        #self.ntotal = 0
        #self.itime = 0
        self.nelements = 0  # result specific

        #if is_sort1:
            #pass
        #else:
            #raise NotImplementedError('SORT2')

    def slice_by_element_id(self, eids: np.ndarray,
                            assume_exists: bool=False, inplace: bool=False):
        element = self.element_node[:, 0]
        eids, ieid, neid2 = slice_eids_by_index(np.unique(element), eids, assume_exists)
        irow = np.where(np.isin(element, eids))[0]
        obj = self if inplace else copy.deepcopy(self)
        obj.element_node = obj.element_node[irow, :]
        obj.data = obj.data[:, irow, :]
        obj.nelements = neid2
        return obj

    @property
    def is_real(self) -> bool:
        return False

    @property
    def is_complex(self) -> bool:
        return True

    def _reset_indices(self) -> None:
        self.itotal = 0
        self.ielement = 0

    #def get_nnodes(self):
        #return get_nnodes(self)

    def build(self):
        """sizes the vectorized attributes of the ComplexBendArray"""
        if not hasattr(self, 'subtitle'):
            self.subtitle = self.data_code['subtitle']
        #print('ntimes=%s nelements=%s ntotal=%s subtitle=%s' % (
            #self.ntimes, self.nelements, self.ntotal, self.subtitle))
        if self.is_built:
            return
        nnodes = 1

        #self.names = []
        #self.nelements //= nnodes
        if self.is_sort1:
            self.nelements //= self.ntimes
        self.ntotal = self.nelements * nnodes * 2
        #self.ntotal
        self.itime = 0
        self.ielement = 0
        self.itotal = 0
        #print('ntotal=%s ntimes=%s nelements=%s' % (self.ntotal, self.ntimes, self.nelements))

        if self.is_sort1:
            ntimes = self.ntimes
            ntotal = self.ntotal
        else:
            #print("ComplexBendArray: ntimes=%s nelements=%s ntotal=%s" % (self.ntimes, self.nelements, self.ntotal))
            nelements = self.ntimes
            ntotal = nelements * 2
            ntimes = self.ntotal // ntotal
            #print("-> ntimes=%s nelements=%s ntotal=%s" % (ntimes, nelements, ntotal))
            #aaa
            self.ntimes = ntimes
            self.nelements = nelements
        idtype, cfdtype = get_complex_times_dtype(self.size)
        self._times = np.zeros(ntimes, dtype=self.analysis_fmt)
        #self.ntotal = self.nelements * nnodes

        self.element_node = np.zeros((ntotal, 2), dtype=idtype)

        # the number is messed up because of the offset for the element's properties
        #if not self.nelements * nnodes * 2 == self.ntotal:
            #msg = 'ntimes=%s nelements=%s nnodes=%s ne*nn=%s ntotal=%s' % (
                #self.ntimes, self.nelements, nnodes, self.nelements * nnodes,
                #self.ntotal)
            #raise RuntimeError(msg)

        # [angle, sc, sd, se, sf]
        self.data = np.full((ntimes, ntotal, 5), np.nan, cfdtype)

    def build_dataframe(self):
        """creates a pandas dataframe"""
        #Freq                                   0.0                  2.5
        #ElementID NodeID Item
        #6901      6901   angle   0.000000+0.000000j   0.000000+0.000000j
        #                 sc     13.847674-0.461543j  13.855294-0.462052j
        #                 sd      0.625892-0.020861j   0.623742-0.020717j
        #                 se    -12.178029+0.405894j -12.185331+0.406381j
        #                 sf      1.043753-0.034788j   1.046222-0.034953j
        #          6904   angle   0.000000+0.000000j   0.000000+0.000000j
        #                 sc     -1.660571-0.416504j  -1.663256-0.416978j
        #                 sd     -2.790551+0.024178j  -2.789738+0.024356j
        #                 se      0.627616+0.450933j   0.629571+0.451455j
        #                 sf      1.757596+0.010251j   1.756053+0.010121j
        #6902      6901   angle   0.000000+0.000000j   0.000000+0.000000j
        headers = self.headers
        column_names, column_values = build_dataframe_transient_header(self)
        self.data_frame = build_pandas_transient_element_node(
            self, column_values, column_names,
            headers, self.element_node, self.data)

    def __eq__(self, table):  # pragma: no cover
        assert self.is_sort1 == table.is_sort1
        self._eq_header(table)
        if not np.array_equal(self.data, table.data):
            msg = 'table_name=%r class_name=%s\n' % (self.table_name, self.__class__.__name__)
            msg += '%s\n' % str(self.code_information())
            ntimes = self.data.shape[0]

            i = 0
            if self.is_sort1:
                for itime in range(ntimes):
                    for ieid, (eid, nid) in enumerate(self.element_node):
                        t1 = self.data[itime, ieid, :]
                        t2 = table.data[itime, ieid, :]
                        (angle1, sc1, sd1, se1, sf1) = t1
                        (angle2, sc2, sd2, se2, sf2) = t2
                        d = t1 - t2
                        if not np.allclose([angle1.real, sc1.real, sc1.imag, sd1.real, sd1.imag, se1.real, se1.imag, sf1.real, sf1.imag, ],
                                           [angle2.real, sc2.real, sc2.imag, sd2.real, sd2.imag, se2.real, se2.imag, sf2.real, sf2.imag, ], atol=0.0001):
                        #if not np.array_equal(t1, t2):
                            msg += '%-4s  (%s, %sj, %s, %sj)\n      (%s, %sj, %s, %sj)\n  dt12=(%s, %sj, %s, %sj)\n' % (
                                eid,
                                sc1.real, sc1.imag, sd1.real, sd1.imag,
                                sc2.real, sc2.imag, sd2.real, sd2.imag,
                                d[0].real, d[0].imag, d[1].real, d[1].imag,)
                            i += 1
                        if i > 10:
                            print(msg)
                            raise ValueError(msg)
            else:
                raise NotImplementedError(self.is_sort2)
            if i > 0:
                print(msg)
                raise ValueError(msg)
        return True

    def add_sort1(self, dt, eid, grid, angle, sc, sd, se, sf):
        """unvectorized method for adding SORT1 transient data"""
        assert self.sort_method == 1, self
        assert isinstance(eid, integer_types) and eid > 0, 'dt=%s eid=%s' % (dt, eid)
        self._times[self.itime] = dt
        self.data[self.itime, self.itotal] = [angle, sc, sd, se, sf]
        self.element_node[self.itotal] = [eid, grid]
        #self.ielement += 1
        self.itotal += 1

    def add_sort2(self, dt, eid, grid, angle, sc, sd, se, sf):
        """unvectorized method for adding SORT2 transient data"""
        assert self.sort_method == 2, self
        assert isinstance(eid, integer_types) and eid > 0, 'dt=%s eid=%s' % (dt, eid)
        inode = self.itotal % 2
        itime = self.itotal // 2
        itotal = self.itime * 2 + inode

        self._times[itime] = dt
        self.data[itime, itotal] = [angle, sc, sd, se, sf]
        self.element_node[itotal] = [eid, grid]
        #self.ielement += 1
        self.itotal += 1

    def get_stats(self, short: bool=False) -> list[str]:
        if not self.is_built:
            return [
                f'<{self.__class__.__name__}>; table_name={self.table_name!r}\n',
                f'  ntimes: {self.ntimes:d}\n',
                f'  ntotal: {self.ntotal:d}\n',
            ]

        nelements = self.nelements
        ntimes = self.ntimes
        nnodes = self.element_node.shape[0]
        #ntotal = self.ntotal
        msg = []
        if self.nonlinear_factor not in (None, np.nan):  # transient
            msg.append('  type=%s ntimes=%i nelements=%i nnodes=%i; table_name=%r\n' % (
                self.__class__.__name__, ntimes, nelements, nnodes, self.table_name))
        else:
            msg.append('  type=%s nelements=%i nnodes=%i; table_name=%r\n' % (
                self.__class__.__name__, nelements, nnodes, self.table_name))
        msg.append('  data: [ntimes, nnodes, 5] where 5=[%s]\n' % str(', '.join(self._get_headers())))
        msg.append(f'  element_node.shape = {self.element_node.shape}\n')
        msg.append(f'  data.shape = {self.data.shape}\n')
        msg.append('  %s\n' % self.element_name)
        msg += self.get_data_code()
        return msg

    def write_f06(self, f06_file, header=None, page_stamp='PAGE %s',
                  page_num: int=1, is_mag_phase: bool=False, is_sort1: bool=True):
        """
              ELEMENT-ID =    6901'
                                 C O M P L E X   S T R E S S E S   I N   B E N D   E L E M E N T S   ( C B E N D )
                                                                  (REAL/IMAGINARY)
                                CIRC.      LOCATION         LOCATION         LOCATION         LOCATION
           FREQUENCY   GRID END  ANG.         C                D                E                F
        '0 0.0          6901   A    0     1.384767E+01     6.258920E-01    -1.217803E+01     1.043753E+00
        '                                -4.615430E-01    -2.086098E-02     4.058937E-01    -3.478828E-02
        """
        msg_temp = _get_cbend_msg(is_mag_phase, is_sort1)
        ntimes = self.data.shape[0]
        eids = self.element_node[:, 0]
        nids = self.element_node[:, 1]
        counter = cycle([0, 1])
        if self.is_sort1:
            if is_sort1:
                for itime in range(ntimes):
                    dt = self._times[itime]

                    dt_line = ' %14s = %12.5E\n' % (self.data_code['name'], dt)
                    header[1] = dt_line
                    msg = header + msg_temp
                    f06_file.write('\n'.join(msg))

                    # [angle, sc, sd, se, sf]
                    angles = self.data[itime, :, 0]
                    scs = self.data[itime, :, 1]
                    sds = self.data[itime, :, 2]
                    ses = self.data[itime, :, 3]
                    sfs = self.data[itime, :, 4]
                    assert len(eids) == len(angles)
                    assert len(angles) > 0, angles
                    for i, eid, nid, anglei, sci, sdi, sei, sfi in zip(counter, eids, nids, angles, scs, sds, ses, sfs):
                        assert isinstance(eid, integer_types), 'eid=%s type=%s' % (eid, type(eid))
                        [sc_real, sc_imag,
                         sd_real, sd_imag,
                         se_real, se_imag,
                         sf_real, sf_imag,] = write_imag_floats_13e([sci, sdi, sei, sfi], is_mag_phase)

                        #f.write('                      28                  0.0          /  0.0                           0.0          /  0.0\n')

                        #'      ELEMENT-ID =    6901'
                        #'                         C O M P L E X   S T R E S S E S   I N   B E N D   E L E M E N T S   ( C B E N D ) '
                        #'                                                          (REAL/IMAGINARY)'
                        #'                        CIRC.      LOCATION         LOCATION         LOCATION         LOCATION'
                        #'   FREQUENCY   GRID END  ANG.         C                D                E                F'
                        #'0 0.0          6901   A    0     1.384767E+01     6.258920E-01    -1.217803E+01     1.043753E+00'
                        #'                                -4.615430E-01    -2.086098E-02     4.058937E-01    -3.478828E-02'
                        if i == 0:
                            f06_file.write(
                                '0%12i %8i  A  %.2f %-13s    %-13s    %-13s    %s\n'
                                ' %12s %8s          %-13s    %-13s    %-13s    %s\n'% (
                                    eid, nid, anglei.real,
                                    sc_real, sd_real, se_real, sf_real,
                                    '', '',
                                    sc_imag, sd_imag, se_imag, sf_imag,
                                ))
                        else:
                            f06_file.write(
                                '0%12s %8i  B  %.2f %-13s    %-13s    %-13s    %s\n'
                                ' %12s %8s          %-13s    %-13s    %-13s    %s\n'% (
                                    '', nid, anglei.real,
                                    sc_real, sd_real, se_real, sf_real,
                                    '', '',
                                    sc_imag, sd_imag, se_imag, sf_imag,
                                ))
                    f06_file.write(page_stamp % page_num)
                    page_num += 1
            else:
                raise NotImplementedError('ComplexBendArray-sort2')
        else:
            raise NotImplementedError('ComplexBendArray-sort2')
        return page_num - 1

    def write_op2(self, op2_file, op2_ascii, itable: int, new_result: bool,
                  date, is_mag_phase: bool=False, endian: bytes=b'<',
                  size: int=4) -> int:
        """
        writes an OP2 (CBEND-69; SORT1 & SORT2)

        record = [eid_device] + 2 * [grid, angle, scr, sdr, ser, sfr, sci, sdi, sei, sfi]
        (num_wide=21; see oes_cbend_complex_21)
        """
        write_caller(op2_ascii, self, 'write_op2')

        ntotal_nodes = self.element_node.shape[0]
        assert ntotal_nodes % 2 == 0, ntotal_nodes
        nelements = ntotal_nodes // 2
        ntotali = self.num_wide
        assert ntotali == 21, ntotali
        ntotal = ntotali * nelements

        fdtype = np.dtype('float32') if size == 4 else FDTYPE8
        element_ids = self.element_node[::2, 0]
        nids_floats = view_ints_as_fdtype(
            np.ascontiguousarray(self.element_node[:, 1]).reshape(nelements, 2),
            fdtype, size)

        if self.is_op2_sort2:
            data_reshaped = self.data.reshape(self.ntimes, nelements, 2, 5)
            per_end = np.empty((self.ntimes, nelements, 2, 10), dtype=fdtype)
            per_end[:, :, :, 0] = nids_floats
            per_end[:, :, :, 1] = data_reshaped[:, :, :, 0].real
            per_end[:, :, :, 2:6] = data_reshaped[:, :, :, 1:5].real
            per_end[:, :, :, 6:10] = data_reshaped[:, :, :, 1:5].imag
            sort2_data = np.empty((self.ntimes, nelements, ntotali), dtype=fdtype)
            sort2_data[:, :, 1:] = per_end.reshape(self.ntimes, nelements, 20)
            return self._write_sort2(op2_file, op2_ascii, itable, new_result, date,
                                     element_ids, sort2_data, size=size)

        if not self.is_sort1:
            raise NotImplementedError('SORT2')

        if itable == -1:
            self._write_table_header(op2_file, op2_ascii, date, size=size)
            itable = -3

        op2_ascii.write(f'  ntimes = {self.ntimes}\n')
        op2_ascii.write(f'nelements={nelements:d}\n')

        eids_device = element_ids * 10 + self.device_code
        data_out = np.empty((nelements, ntotali), dtype=fdtype)
        data_out[:, 0] = view_ints_as_fdtype(eids_device, fdtype, size)
        per_end = np.empty((nelements, 2, 10), dtype=fdtype)
        per_end[:, :, 0] = nids_floats

        for itime in range(self.ntimes):
            self._write_table_3(op2_file, op2_ascii, new_result, itable, itime, size=size)

            # record 4
            itable -= 1
            header = [4, itable, 4,
                      4, 1, 4,
                      4, 0, 4,
                      4, ntotal, 4,
                      4 * ntotal]
            if size == 4:
                op2_file.write(pack('%ii' % len(header), *header))
            else:
                op2_file.write(pack_table4_header(itable, ntotal, size))
            op2_ascii.write('r4 [4, 0, 4]\n')
            op2_ascii.write(f'r4 [4, {itable:d}, 4]\n')
            op2_ascii.write(f'r4 [4, {4 * ntotal:d}, 4]\n')

            datai = self.data[itime].reshape(nelements, 2, 5)
            per_end[:, :, 1] = datai[:, :, 0].real
            per_end[:, :, 2:6] = datai[:, :, 1:5].real
            per_end[:, :, 6:10] = datai[:, :, 1:5].imag
            data_out[:, 1:] = per_end.reshape(nelements, 20)
            assert data_out.size == ntotal, (data_out.shape, ntotal)
            op2_file.write(data_out.tobytes())

            itable -= 1
            header = [size * ntotal,]
            op2_file.write(pack('i', *header))
            op2_ascii.write('footer = %s\n' % header)
            new_result = False
        return itable

def _get_cbend_msg(is_mag_phase, is_sort1):
    """get the header for the CBEND result"""
    if is_mag_phase:
        raise NotImplementedError()
    else:
        realimag_magphase = '                                                          (REAL/IMAGINARY)'

    msg = [
        '                         C O M P L E X   S T R E S S E S   I N   B E N D   E L E M E N T S   ( C B E N D ) ',
        realimag_magphase,
        '                        CIRC.      LOCATION         LOCATION         LOCATION         LOCATION',
    ]
    if is_sort1:
        msg.append('   ELEMENT-ID  GRID END  ANG.         C                D                E                F\n')
    else:
        msg.append('   FREQUENCY   GRID END  ANG.         C                D                E                F\n')
    return msg

class ComplexBendStressArray(ComplexBendArray, StressObject):
    def __init__(self, data_code, is_sort1, isubcase, dt):
        ComplexBendArray.__init__(self, data_code, is_sort1, isubcase, dt)
        StressObject.__init__(self, data_code, isubcase)

    @property
    def headers(self) -> list[str]:
        return ['angle', 'sc', 'sd', 'se', 'sf']

class ComplexBendStrainArray(ComplexBendArray, StrainObject):
    def __init__(self, data_code, is_sort1, isubcase, dt):
        ComplexBendArray.__init__(self, data_code, is_sort1, isubcase, dt)
        StrainObject.__init__(self, data_code, isubcase)
        assert self.is_strain, self.stress_bits

    @property
    def headers(self) -> list[str]:
        return ['angle', 'sc', 'sd', 'se', 'sf']
