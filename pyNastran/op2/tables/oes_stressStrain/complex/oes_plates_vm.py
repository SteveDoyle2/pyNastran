import copy
import warnings
from struct import Struct, pack

import numpy as np
from numpy import zeros

from pyNastran.utils.numpy_utils import integer_types
from pyNastran.op2.op2_interface.write_utils import write_caller
from pyNastran.op2.op2_interface.write_utils import (
    struct_size, pack_table4_header, view_ints_as_fdtype, strings_as_float64, FDTYPE8)
from pyNastran.op2.result_objects.op2_objects import get_complex_times_dtype
from pyNastran.op2.result_objects.utils_pandas import build_dataframe_transient_header, build_pandas_transient_element_node
from pyNastran.op2.tables.oes_stressStrain.real.oes_objects import (
    StressObject, StrainObject, OES_Object, slice_eids_by_index,
    oes_complex_data_code, get_scode, set_freq_case)
from pyNastran.op2.tables.oes_stressStrain.real.oes_plates import set_element_node_fiber_case
from pyNastran.f06.f06_formatting import write_imag_floats_13e, write_float_13e

#BASIC_TABLES = {
    #'OES1X', 'OES1',
    #'OES2',
    #'OSTR1X',
#}
#VM_TABLES = {'OESVM1', 'OESVM2',
             #'OSTRVM1', 'OSTRVM2'}


class ComplexPlateVMArray(OES_Object):
    r"""
       ELEMENT      FIBER                                     - STRESSES IN ELEMENT  COORDINATE SYSTEM -
          ID.       DISTANCE              NORMAL-X                       NORMAL-Y                      SHEAR-XY               VON MISES
    0     101  -5.000000E-01  -8.152692E-01 /  0.0           -1.321875E+00 /  0.0           -3.158517E+00 /  0.0            5.591334E+00
                5.000000E-01   1.728573E+00 /  0.0           -7.103837E+00 /  0.0            2.856040E+00 /  0.0            9.497519E+00

    floats = (1011,
              -0.5, -0.8152692, 0.0, -1.321874, 0.0, -3.158516, 0.0, 5.591334,
               0.5,  1.7285730, 0.0, -7.103837, 0.0,  2.856039, 0.0, 9.497518)
    """
    def __init__(self, data_code, is_sort1: bool, isubcase: int, dt):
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

    @property
    def is_real(self) -> bool:
        return False

    @property
    def is_complex(self) -> bool:
        return True

    def _reset_indices(self) -> None:
        self.itotal = 0
        self.ielement = 0

    @property
    def nnodes_per_element(self) -> int:
        return get_nnodes(self)

    #@property
    #def nnodes(self):
        #return self.nnodes_per_element()

    def build(self) -> None:
        r"""sizes the vectorized attributes of the ComplexPlateArray

        SORT1:
         - etype   SORT ndata numwide size  -> nelements     ntimes                 nnodes ntotal_layers
         - CQUAD8  1    1044  87      4        1044/(4*87)=3 xxx                    5      3*5=15        C:\MSC.Software\simcenter_nastran_2019.2\tpl_post2\tr1081x.op2
         - QUADR   2    3828  87               1             3828/(4*87)=11         10     2*1*10=20     C:\MSC.Software\simcenter_nastran_2019.2\tpl_post2\cqromids111.op2

        """
        if not hasattr(self, 'subtitle'):
            self.subtitle = self.data_code['subtitle']
        nnodes = self.nnodes_per_element
        #print(self._ntotals, self.ntotal)
        #print(self.code_information())

        #self.names = []
        #self.nelements //= nnodes
        self.nelements //= self.ntimes
        #print('element_type=%r ntimes=%s nelements=%s nnodes=%s ntotal=%s subtitle=%s' % (
            #self.element_type, self.ntimes, self.nelements, nnodes, self.ntotal, self.subtitle))

        #self.ntotal = self.nelements * nnodes * 2
        #self.ntotal
        self.itime = 0
        self.ielement = 0
        self.itotal = 0
        #print('ntotal=%s ntimes=%s nelements=%s' % (self.ntotal, self.ntimes, self.nelements))

        #print("ntimes=%s nelements=%s ntotal=%s" % (self.ntimes, self.nelements, self.ntotal))
        idtype, cfdtype = get_complex_times_dtype(self.size)

        # nelements is the actual number of elements
        if self.is_sort1:
            ntimes = self.ntimes
            nelements = self.ntotal // 2
            nlayers = self.ntotal
            #print(f'  SORT1: ntimes={ntimes} nelements={nelements} nlayers={nlayers} {self.element_name}-{self.element_type}')
        elif self.is_sort2:
            #print(self._ntotals)
            nelements = self.ntimes
            nlayers = nelements * 2 * nnodes
            ntimes = self.ntotal // (2 * nnodes)
            #print(f'  SORT2: ntimes={ntimes} nelements={nelements} nnodes={nnodes} nlayers={nlayers} {self.element_name}-{self.element_type}')
        #print(f'{self.element_name}-{self.element_type} nelements={nelements} nlayers={nlayers} ntimes={ntimes}')

        self._times = np.zeros(ntimes, dtype=self.analysis_fmt)
        #self.ntotal = self.nelements * nnodes

        # the number is messed up because of the offset for the element's properties

        #if not self.nelements * nnodes * 2 == self.ntotal:
            #msg = 'ntimes=%s nelements=%s nnodes=%s ne*nn=%s ntotal=%s' % (
                #self.ntimes, self.nelements, nnodes,
                #self.nelements * nnodes, self.ntotal)
            #raise RuntimeError(msg)

        self.fiber_distance = np.zeros(nlayers, ('float64' if self.size == 8 else 'float32'))

        # [oxx, oyy, txy, ovm]
        self.data = np.zeros((ntimes, nlayers, 4), dtype=cfdtype)

        # we could use nelements*2 to make it smaller, but it'd be harder
        self.element_node = np.zeros((nlayers, 2), dtype=idtype)

        # TODO: could be more efficient by using nelements for cid
        #self.element_cid = np.zeros((self.nelements, 2), 'int32')
        #print(self.data.shape, self.element_node.shape)

    def build_dataframe(self) -> None:
        """creates a pandas dataframe"""
        headers = self.get_headers()
        column_names, column_values = build_dataframe_transient_header(self)
        data_frame = build_pandas_transient_element_node(
            self, column_values, column_names,
            headers, self.element_node, self.data)
        #print(data_frame)
        self.data_frame = data_frame

    @classmethod
    def add_freq_case(cls, table_name: str, element_name: str,
                      element_node: np.ndarray, fiber: np.ndarray,
                      data: np.ndarray, isubcase: int,
                      freqs: np.ndarray,
                      is_sort1: bool=True, is_random: bool=False, is_msc: bool=True,
                      random_code: int=0, title: str='', subtitle: str='', label: str=''):
        """
        Creates a SORT1 frequency response plate stress/strain result
        with von Mises

        Parameters
        ----------
        element_name : str
            CTRIA3 (centroid) or CQUAD4 (bilinear; centroid + 4 corners),
            CQUADR, CQUAD8, CTRIAR, CTRIA6
        element_node : (nlayers, 2) int ndarray
            [eid, nid]; 2 layers per node, the centroid node is 0
        fiber : (nlayers, ) float ndarray
            the fiber distances
        data : (nfreqs, nlayers, 4) complex ndarray
            [oxx, oyy, txy, ovm]; ovm is real
        freqs : (nfreqs, ) float ndarray
            the frequencies

        """
        # element_name: (element_type, nnodes)
        element_map = {
            'CTRIA3': (74, 1),
            'CQUAD4': (144, 5),
            'CQUADR': (82, 5),
            'CQUAD8': (64, 5),
            'CTRIAR': (70, 4),
            'CTRIA6': (75, 4),
        }
        uelement_name = element_name.upper()
        element_type, nnodes = element_map[uelement_name]
        # CTRIA3: [eid_device, 16 floats]
        # others: [eid_device, 'CEN/', nnodes * (nid, 16 floats)]
        num_wide = 17 if nnodes == 1 else 2 + 17 * nnodes
        data_code = oes_complex_data_code(
            table_name,
            uelement_name, num_wide,
            is_sort1=is_sort1, is_random=is_random,
            random_code=random_code, title=title, subtitle=subtitle, label=label,
            is_msc=is_msc)

        is_strain = 'Strain' in cls.__name__
        # [?, strain, curvature, strain, von_mises]; fiber distance
        stress_bits = [1, 1, 0, 1, 1] if is_strain else [0, 0, 0, 0, 1]
        data_code['stress_bits'] = stress_bits
        data_code['s_code'] = get_scode(stress_bits)
        data_code['element_name'] = uelement_name
        data_code['element_type'] = element_type

        obj = set_freq_case(cls, is_sort1, isubcase, data_code,
                            set_element_node_fiber_case,
                            (nnodes, element_node, fiber, data), freqs)
        return obj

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
                        (oxx1, oyy1, txy1) = t1
                        (oxx2, oyy2, txy2) = t2
                        #d = t1 - t2
                        if not np.allclose(
                                [oxx1.real, oxx1.imag, oyy1.real, oyy1.imag, txy1.real, txy1.imag, ], # atol=0.0001
                                [oxx2.real, oxx2.imag, oyy2.real, oyy2.imag, txy2.real, txy2.imag, ], atol=0.075):
                            ni = len(str(eid)) + len(str(nid))
                        #if not np.array_equal(t1, t2):
                            msg += ('(%s %s)  (%s, %sj, %s, %sj, %s, %sj)\n'
                                    '%s     (%s, %sj, %s, %sj, %s, %sj)\n' % (
                                        eid, nid,
                                        oxx1.real, oxx1.imag, oyy1.real, oyy1.imag,
                                        txy1.real, txy1.imag,
                                        ' ' * ni,
                                        oxx2.real, oxx2.imag, oyy2.real, oyy2.imag,
                                        txy2.real, txy2.imag,
                                    ))
                            msg += ('%s     (%s, %sj, %s, %sj, %s, %sj)\n'
                                    % (
                                        ' ' * ni,
                                        oxx1.real - oxx2.real, oxx1.imag - oxx2.imag,
                                        oyy1.real - oyy2.real, oyy1.imag - oyy2.imag,
                                        txy1.real - txy2.real, txy1.imag - txy2.imag,
                                    ))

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

    def add_sort1(self, dt, eid, node_id,
                  fdr1, oxx1, oyy1, txy1, ovm1,
                  fdr2, oxx2, oyy2, txy2, ovm2) -> None:
        assert self.sort_method == 1, self
        assert isinstance(eid, integer_types) and eid > 0, 'dt=%s eid=%s' % (dt, eid)
        self._times[self.itime] = dt
        #print(self.element_types2, element_type, self.element_types2.dtype)
        #print('itotal=%s dt=%s eid=%s nid=%-5s oxx=%s' % (self.itotal, dt, eid, node_id, oxx))

        assert isinstance(node_id, int), node_id
        self.data[self.itime, self.itotal] = [oxx1, oyy1, txy1, ovm1]
        self.element_node[self.itotal, :] = [eid, node_id]  # 0 is center
        self.fiber_distance[self.itotal] = fdr1
        #self.ielement += 1
        self.itotal += 1

        self.data[self.itime, self.itotal] = [oxx2, oyy2, txy2, ovm2]
        self.element_node[self.itotal, :] = [eid, node_id]  # 0 is center
        self.fiber_distance[self.itotal] = fdr2
        self.itotal += 1
        #self.ielement += 1

    def add_sort2(self, dt, eid, nid,
                  fd1, oxx1, oyy1, txy1, ovm1,
                  fd2, oxx2, oyy2, txy2, ovm2) -> None:
        assert self.is_sort2, self
        nnodes = self.nnodes_per_element
        itime = self.ielement // nnodes
        inid = self.ielement % nnodes
        #itotal = self.itotal
        ielement = self.itime
        #print(f'itime={itime} eid={eid} nid={nid}; inid={inid} ielement={ielement} - {self.element_name}-{self.element_type}')

        #ibase = 2 * ielement # ctria3/cquad4-33
        ibase = 2 * (ielement * nnodes + inid)
        ie_upper = ibase
        ie_lower = ibase + 1

        #debug = False
        self._times[itime] = dt
        #print(self.element_types2, element_type, self.element_types2.dtype)

        #itime = self.ielement
        #itime = self.itime
        #ielement = self.itime
        assert isinstance(eid, integer_types) and eid > 0, 'dt=%s eid=%s' % (dt, eid)

        if 1:
            if itime == 0:
                self.element_node[ie_upper, :] = [eid, nid]  # 0 is center
                self.element_node[ie_lower, :] = [eid, nid]  # 0 is center
                self.fiber_distance[ie_upper] = fd1
                self.fiber_distance[ie_lower] = fd2
            self.data[itime, ie_upper, :] = [oxx1, oyy1, txy1, ovm1]
            self.data[itime, ie_lower, :] = [oxx2, oyy2, txy2, ovm2]

        self.itotal += 2
        self.ielement += 1
        #if debug:
            #print(self.element_node)

    def slice_by_element_id(self, eids: np.ndarray,
                            assume_exists: bool=False, inplace: bool=False):
        element = self.element_node[:, 0]
        eids, ieid, neid2 = slice_eids_by_index(np.unique(element), eids, assume_exists)
        irow = np.where(np.isin(element, eids))[0]
        obj = self if inplace else copy.deepcopy(self)
        obj.element_node = obj.element_node[irow, :]
        obj.fiber_distance = obj.fiber_distance[irow]
        obj.data = obj.data[:, irow, :]
        obj.nelements = neid2
        return obj

    def finalize(self):
        """Calls any OP2 objects that need to do any post matrix calcs"""
        # after build(), nelements is a row count (rows per element and/or
        # summed over the times); nelements is the *actual* number of elements
        self.nelements = len(np.unique(self.element_node[:, 0]))
        self.set_as_sort1()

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
        msg.append('  eType, cid\n')
        headers = self._get_headers()
        nheaders = len(headers)
        headers_str = ', '.join(headers)
        msg.append(f'  data: [ntimes, nnodes, {nheaders}] where {nheaders}=[{headers_str}]\n')
        msg.append(f'  element_node.shape = {self.element_node.shape}\n')
        msg.append(f'  data.shape = {self.data.shape}\n')
        msg.append(f'  {self.element_name}-{self.element_type}\n')
        msg += self.get_data_code()
        return msg

    def write_f06(self, f06_file, header=None, page_stamp='PAGE %s',
                  page_num=1, is_mag_phase=False, is_sort1=True) -> int:
        if header is None:
            header = []
        msg_temp, nnodes, is_bilinear = _get_plate_msg(self, is_mag_phase, is_sort1)
        if self.is_von_mises:
            warnings.warn(f'{self.class_name} doesnt support writing von Mises')
            f06_file.write(f'{self.class_name} doesnt support writing von Mises\n')

        ntimes = self.data.shape[0]
        for itime in range(ntimes):
            dt = self._times[itime]

            dt_line = ' %14s = %12.5E\n' % (self.data_code['name'], dt)
            header[1] = dt_line
            msg = header + msg_temp
            f06_file.write('\n'.join(msg))

            if self.element_type == 144: # CQUAD4 bilinear
                self._write_f06_quad4_bilinear_transient(f06_file, itime, 4, is_mag_phase, 'CEN/4')
            elif self.element_type in [33, 74, 227, 228]:
                # CQUAD4 linear, CTRIA3, CTRIAR linear, CQUADR linear
                self._write_f06_tri3_transient(f06_file, itime, is_mag_phase)
            elif self.element_type == 64:  #CQUAD8
                self._write_f06_quad4_bilinear_transient(f06_file, itime, 5, is_mag_phase, 'CEN/8')
            elif self.element_type == 82:  # CQUADR
                self._write_f06_quad4_bilinear_transient(f06_file, itime, 5, is_mag_phase, 'CEN/8')
            elif self.element_type == 70:  # CTRIAR
                self._write_f06_quad4_bilinear_transient(f06_file, itime, 3, is_mag_phase, 'CEN/3')
            elif self.element_type == 75:  # CTRIA6
                self._write_f06_quad4_bilinear_transient(f06_file, itime, 3, is_mag_phase, 'CEN/6')
            else:
                raise NotImplementedError('name=%r type=%s' % (self.element_name, self.element_type))

            f06_file.write(page_stamp % page_num)
            page_num += 1
        return page_num - 1

    def _write_f06_tri3_transient(self, f06_file, itime, is_magnitude_phase) -> None:
        """
        CQUAD4 linear
        CTRIA3
        """
        fds = self.fiber_distance
        oxx = self.data[itime, :, 0]
        oyy = self.data[itime, :, 1]
        txy = self.data[itime, :, 2]
        ovm = self.data[itime, :, 3]

        eids = self.element_node[:, 0]

        ilayer0 = True
        for eid, fd, doxx, doyy, dtxy, dovm in zip(eids, fds, oxx, oyy, txy, ovm):
            fdr = write_float_13e(fd)
            [oxxr, oyyr, txyr,
             oxxi, oyyi, txyi,] = write_imag_floats_13e([doxx, doyy, dtxy], is_magnitude_phase)

            if ilayer0:    # TODO: assuming 2 layers?
                f06_file.write('0  %6i   %-13s     %-13s / %-13s     %-13s / %-13s     %-13s / %s\n' % (
                    eid, fdr, oxxr, oxxi, oyyr, oyyi, txyr, txyi))
            else:
                f06_file.write('   %6s   %-13s     %-13s / %-13s     %-13s / %-13s     %-13s / %s\n' % (
                    '', fdr, oxxr, oxxi, oyyr, oyyi, txyr, txyi))
            ilayer0 = not ilayer0

    def _write_f06_quad4_bilinear_transient(self, f06_file, itime,
                                            unused_n, is_magnitude_phase, cen) -> None:
        """
        CQUAD4 bilinear
        CQUAD8
        CTRIAR
        CTRIA6
        """
        fds = self.fiber_distance
        oxx = self.data[itime, :, 0]
        oyy = self.data[itime, :, 1]
        txy = self.data[itime, :, 2]
        ovm = self.data[itime, :, 3]

        eids = self.element_node[:, 0]
        nodes = self.element_node[:, 1]

        ilayer0 = True
        for eid, node, fd, doxx, doyy, dtxy, dovm in zip(eids, nodes, fds, oxx, oyy, txy, ovm):
            fdr = write_float_13e(fd)
            [oxxr, oyyr, txyr,
             oxxi, oyyi, txyi,] = write_imag_floats_13e([doxx, doyy, dtxy], is_magnitude_phase)

            if node == 0 and ilayer0:
                f06_file.write('0  %8i %8s  %-13s   %-13s / %-13s   %-13s / %-13s   %-13s / %s\n' % (
                    eid, cen, fdr, oxxr, oxxi, oyyr, oyyi, txyr, txyi))
            elif ilayer0:    # TODO: assuming 2 layers?
                f06_file.write('   %8s %8i  %-13s   %-13s / %-13s   %-13s / %-13s   %-13s / %s\n' % (
                    '', node, fdr, oxxr, oxxi, oyyr, oyyi, txyr, txyi))
            else:
                f06_file.write('   %8s %8s  %-13s   %-13s / %-13s   %-13s / %-13s   %-13s / %s\n\n' % (
                    '', '', fdr, oxxr, oxxi, oyyr, oyyi, txyr, txyi))
            ilayer0 = not ilayer0

    def write_op2(self, op2_file, op2_ascii, itable, new_result,
                  date, is_mag_phase=False, endian='>',
                  size: int=4) -> int:
        """writes an OP2"""
        from struct import Struct, pack
        write_caller(op2_ascii, self, 'write_op2')

        if self.is_op2_sort2:
            nnodes = self.nnodes_per_element
            eids = self.element_node[:, 0]
            ntimes = self.ntimes
            fdtype = np.dtype('float32') if size == 4 else FDTYPE8
            if nnodes == 1:
                element_ids = eids[::2]
                nelements = len(element_ids)
                sort2_data = np.empty((ntimes, nelements, self.num_wide), dtype=fdtype)
                fds = self.fiber_distance.reshape(nelements, 2)
                oxx = self.data[:, :, 0].reshape(ntimes, nelements, 2)
                oyy = self.data[:, :, 1].reshape(ntimes, nelements, 2)
                txy = self.data[:, :, 2].reshape(ntimes, nelements, 2)
                ovm = self.data[:, :, 3].reshape(ntimes, nelements, 2)
                sort2_data[:, :, 1] = fds[:, 0]
                sort2_data[:, :, 2] = oxx[:, :, 0].real
                sort2_data[:, :, 3] = oxx[:, :, 0].imag
                sort2_data[:, :, 4] = oyy[:, :, 0].real
                sort2_data[:, :, 5] = oyy[:, :, 0].imag
                sort2_data[:, :, 6] = txy[:, :, 0].real
                sort2_data[:, :, 7] = txy[:, :, 0].imag
                sort2_data[:, :, 8] = ovm[:, :, 0].real
                sort2_data[:, :, 9] = fds[:, 1]
                sort2_data[:, :, 10] = oxx[:, :, 1].real
                sort2_data[:, :, 11] = oxx[:, :, 1].imag
                sort2_data[:, :, 12] = oyy[:, :, 1].real
                sort2_data[:, :, 13] = oyy[:, :, 1].imag
                sort2_data[:, :, 14] = txy[:, :, 1].real
                sort2_data[:, :, 15] = txy[:, :, 1].imag
                sort2_data[:, :, 16] = ovm[:, :, 1].real
            else:
                element_ids = eids[::2 * nnodes]
                nelements = len(element_ids)
                sort2_data = np.empty((ntimes, nelements, self.num_wide), dtype=fdtype)
                if size == 4:
                    cen_word = np.full(nelements, b'CEN/', dtype='|S4').view(fdtype)
                else:
                    cen_word = strings_as_float64(np.full(nelements, b'CEN/', dtype='|S4'), 4)[:, 0]
                sort2_data[:, :, 1] = cen_word
                nodes_w = view_ints_as_fdtype(
                    self.element_node[:, 1].reshape(nelements, nnodes, 2)[:, :, 0], fdtype, size)
                fds = self.fiber_distance.reshape(nelements, nnodes, 2)
                oxx = self.data[:, :, 0].reshape(ntimes, nelements, nnodes, 2)
                oyy = self.data[:, :, 1].reshape(ntimes, nelements, nnodes, 2)
                txy = self.data[:, :, 2].reshape(ntimes, nelements, nnodes, 2)
                ovm = self.data[:, :, 3].reshape(ntimes, nelements, nnodes, 2)
                per_node = np.empty((ntimes, nelements, nnodes, 17), dtype=fdtype)
                per_node[:, :, :, 0] = nodes_w
                per_node[:, :, :, 1] = fds[:, :, 0]
                per_node[:, :, :, 2] = oxx[:, :, :, 0].real
                per_node[:, :, :, 3] = oxx[:, :, :, 0].imag
                per_node[:, :, :, 4] = oyy[:, :, :, 0].real
                per_node[:, :, :, 5] = oyy[:, :, :, 0].imag
                per_node[:, :, :, 6] = txy[:, :, :, 0].real
                per_node[:, :, :, 7] = txy[:, :, :, 0].imag
                per_node[:, :, :, 8] = ovm[:, :, :, 0].real
                per_node[:, :, :, 9] = fds[:, :, 1]
                per_node[:, :, :, 10] = oxx[:, :, :, 1].real
                per_node[:, :, :, 11] = oxx[:, :, :, 1].imag
                per_node[:, :, :, 12] = oyy[:, :, :, 1].real
                per_node[:, :, :, 13] = oyy[:, :, :, 1].imag
                per_node[:, :, :, 14] = txy[:, :, :, 1].real
                per_node[:, :, :, 15] = txy[:, :, :, 1].imag
                per_node[:, :, :, 16] = ovm[:, :, :, 1].real
                sort2_data[:, :, 2:] = per_node.reshape(ntimes, nelements, nnodes * 17)
            return self._write_sort2(op2_file, op2_ascii, itable, new_result, date,
                                     element_ids, sort2_data, size=size)

        if itable == -1:
            self._write_table_header(op2_file, op2_ascii, date, size=size)
            itable = -3

        nnodes = self.nnodes_per_element
        #print("nnodes =", self.element_name, nnodes)
        #cen_word_ascii = 'CEN/%i' % nnodes
        #cen_word = b'CEN/%i' % nnodes

        #msg.append(f'  element_node.shape = {self.element_node.shape}\n')
        #msg.append(f'  data.shape={self.data.shape}\n')

        eids = self.element_node[:, 0]
        #nids = self.element_node[:, 1]

        eids_device = eids * 10 + self.device_code

        nelements = len(np.unique(eids))
        #print('nelements =', nelements)
        # 21 = 1 node, 3 principal, 6 components, 9 vectors, 2 p/ovm
        #ntotal = ((nnodes * 21) + 1) + (nelements * 4)

        ntotali = self.num_wide
        ntotal = ntotali * nelements

        #print('shape = %s' % str(self.data.shape))
        #assert nnodes > 1, nnodes
        #assert self.ntimes == 1, self.ntimes

        #device_code = self.device_code
        op2_ascii.write(f'  ntimes = {self.ntimes}\n')

        #fmt = '%2i %6f'
        #print('ntotal=%s' % (ntotal))
        #assert ntotal == 193, ntotal

        #[fiber_dist, oxx, oyy, txy, angle, majorP, minorP, ovm]
        op2_ascii.write('  #elementi = [eid_device, node, fds, oxx, oyy, txy...\n')

        if not self.is_sort1:
            raise NotImplementedError('SORT2')

        op2_ascii.write(f'nelements={nelements:d}\n')
        if nnodes == 1: # CTRIA3 centroid
            itable = self._write_op2_ctria3(
                op2_file, op2_ascii, new_result, itable,
                ntotal, eids_device, size=size)
            return itable

        fdtype = np.dtype('float32') if size == 4 else FDTYPE8
        element_ids = eids[::2 * nnodes]
        assert len(element_ids) == nelements, (len(element_ids), nelements)
        eids_device_elem = element_ids * 10 + self.device_code
        data_out = np.empty((nelements, ntotali), dtype=fdtype)
        data_out[:, 0] = view_ints_as_fdtype(eids_device_elem, fdtype, size)
        if size == 4:
            cen_word = np.full(nelements, b'CEN/', dtype='|S4').view(fdtype)
        else:
            cen_word = strings_as_float64(np.full(nelements, b'CEN/', dtype='|S4'), 4)[:, 0]
        data_out[:, 1] = cen_word

        nodes_w = view_ints_as_fdtype(
            np.ascontiguousarray(self.element_node[:, 1].reshape(nelements, nnodes, 2)[:, :, 0]),
            fdtype, size)
        fds = self.fiber_distance.reshape(nelements, nnodes, 2)
        per_node = np.empty((nelements, nnodes, 17), dtype=fdtype)
        per_node[:, :, 0] = nodes_w
        per_node[:, :, 1] = fds[:, :, 0]
        per_node[:, :, 9] = fds[:, :, 1]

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

            datai = self.data[itime].reshape(nelements, nnodes, 2, 4)
            per_node[:, :, 2] = datai[:, :, 0, 0].real
            per_node[:, :, 3] = datai[:, :, 0, 0].imag
            per_node[:, :, 4] = datai[:, :, 0, 1].real
            per_node[:, :, 5] = datai[:, :, 0, 1].imag
            per_node[:, :, 6] = datai[:, :, 0, 2].real
            per_node[:, :, 7] = datai[:, :, 0, 2].imag
            per_node[:, :, 8] = datai[:, :, 0, 3].real
            per_node[:, :, 10] = datai[:, :, 1, 0].real
            per_node[:, :, 11] = datai[:, :, 1, 0].imag
            per_node[:, :, 12] = datai[:, :, 1, 1].real
            per_node[:, :, 13] = datai[:, :, 1, 1].imag
            per_node[:, :, 14] = datai[:, :, 1, 2].real
            per_node[:, :, 15] = datai[:, :, 1, 2].imag
            per_node[:, :, 16] = datai[:, :, 1, 3].real
            data_out[:, 2:] = per_node.reshape(nelements, nnodes * 17)
            assert data_out.size == ntotal, f'data_out.size={data_out.size} ntotal={ntotal}'
            op2_file.write(data_out.tobytes())

            itable -= 1
            header = [size * ntotal,]
            op2_file.write(pack('i', *header))
            op2_ascii.write('footer = %s\n' % header)
            new_result = False
        return itable

    def _write_op2_ctria3(self, op2_file, op2_ascii, new_result, itable,
                          ntotal, eids_device, size: int=4) -> int:
        fdtype = np.dtype('float32') if size == 4 else FDTYPE8
        eids_device_elem = np.ascontiguousarray(eids_device[::2])
        nelements = len(eids_device_elem)
        data_out = np.empty((nelements, self.num_wide), dtype=fdtype)
        data_out[:, 0] = view_ints_as_fdtype(eids_device_elem, fdtype, size)
        fds = self.fiber_distance.reshape(nelements, 2)
        data_out[:, 1] = fds[:, 0]
        data_out[:, 9] = fds[:, 1]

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

            datai = self.data[itime].reshape(nelements, 2, 4)
            data_out[:, 2] = datai[:, 0, 0].real
            data_out[:, 3] = datai[:, 0, 0].imag
            data_out[:, 4] = datai[:, 0, 1].real
            data_out[:, 5] = datai[:, 0, 1].imag
            data_out[:, 6] = datai[:, 0, 2].real
            data_out[:, 7] = datai[:, 0, 2].imag
            data_out[:, 8] = datai[:, 0, 3].real
            data_out[:, 10] = datai[:, 1, 0].real
            data_out[:, 11] = datai[:, 1, 0].imag
            data_out[:, 12] = datai[:, 1, 1].real
            data_out[:, 13] = datai[:, 1, 1].imag
            data_out[:, 14] = datai[:, 1, 2].real
            data_out[:, 15] = datai[:, 1, 2].imag
            data_out[:, 16] = datai[:, 1, 3].real
            assert data_out.size == ntotal, f"numwide={self.num_wide} data_out.size={data_out.size} ntotal={ntotal} headers={self.get_headers()}"
            op2_file.write(data_out.tobytes())
            itable -= 1
            header = [size * ntotal,]
            op2_file.write(pack('i', *header))
            op2_ascii.write('footer = %s\n' % header)
            new_result = False
        return itable

def _get_plate_msg(self, is_mag_phase=True, is_sort1=True) -> tuple[list[str], int, bool]:
    #if self.is_von_mises:
        #von_mises = 'VON MISES'
    #else:
        #von_mises = 'MAX SHEAR'

    if self.is_stress:
        if self.is_fiber_distance:
            grid_msg_temp = ['    ELEMENT              FIBER                                  - STRESSES IN ELEMENT  COORDINATE SYSTEM -\n',
                             '      ID      GRID-ID   DISTANCE                 NORMAL-X                        NORMAL-Y                       SHEAR-XY\n']
            fiber_msg_temp = ['  ELEMENT       FIBRE                                     - STRESSES IN ELEMENT  COORDINATE SYSTEM -\n',
                              '    ID.        DISTANCE                  NORMAL-X                          NORMAL-Y                         SHEAR-XY\n']
        else:
            grid_msg_temp = ['    ELEMENT              FIBRE                                  - STRESSES IN ELEMENT  COORDINATE SYSTEM -\n',
                             '      ID      GRID-ID   CURVATURE                NORMAL-X                        NORMAL-Y                       SHEAR-XY\n']
            fiber_msg_temp = ['  ELEMENT       FIBRE                                     - STRESSES IN ELEMENT  COORDINATE SYSTEM -\n',
                              '    ID.       CURVATURE                  NORMAL-X                          NORMAL-Y                         SHEAR-XY\n']
    else:
        if self.is_fiber_distance:
            grid_msg_temp = ['    ELEMENT              FIBER                                  - STRAINS IN ELEMENT  COORDINATE SYSTEM -\n',
                             '      ID      GRID-ID   DISTANCE                 NORMAL-X                        NORMAL-Y                       SHEAR-XY\n']
            fiber_msg_temp = ['  ELEMENT       FIBRE                                     - STRAINS IN ELEMENT  COORDINATE SYSTEM -\n',
                              '    ID.        DISTANCE                  NORMAL-X                          NORMAL-Y                         SHEAR-XY\n']
        else:
            grid_msg_temp = ['    ELEMENT              FIBRE                                  - STRAINS IN ELEMENT  COORDINATE SYSTEM -\n',
                             '      ID      GRID-ID   CURVATURE                NORMAL-X                        NORMAL-Y                       SHEAR-XY\n']
            fiber_msg_temp = ['  ELEMENT       FIBRE                                     - STRAINS IN ELEMENT  COORDINATE SYSTEM -\n',
                              '    ID.       CURVATURE                  NORMAL-X                          NORMAL-Y                         SHEAR-XY\n']


    if is_mag_phase:
        mag_real = ['                                                         (MAGNITUDE/PHASE)\n \n']
    else:
        mag_real = ['                                                          (REAL/IMAGINARY)\n', ' \n']

    ## TODO: validation on header formatting...
    if self.is_stress:
        cquad4_bilinear = ['                C O M P L E X   S T R E S S E S   I N   Q U A D R I L A T E R A L   E L E M E N T S   ( Q U A D 4 )        OPTION = BILIN  \n \n']
        cquad4_centroid = ['                C O M P L E X   S T R E S S E S   I N   Q U A D R I L A T E R A L   E L E M E N T S   ( Q U A D 4 )\n']  # good
        cquad8 = ['                C O M P L E X   S T R E S S E S   I N   Q U A D R I L A T E R A L   E L E M E N T S   ( Q U A D 8 )\n']
        cquadr = ['                C O M P L E X   S T R E S S E S   I N   Q U A D R I L A T E R A L   E L E M E N T S   ( Q U A D R )\n']
        ctria3 = ['                   C O M P L E X   S T R E S S E S   I N   T R I A N G U L A R   E L E M E N T S   ( T R I A 3 )\n']  # good
        ctria6 = ['                   C O M P L E X   S T R E S S E S   I N   T R I A N G U L A R   E L E M E N T S   ( T R I A 6 )\n']
        ctriar = ['                   C O M P L E X   S T R E S S E S   I N   T R I A N G U L A R   E L E M E N T S   ( T R I A R )\n']
    else:
        cquad4_bilinear = ['                C O M P L E X   S T R A I N S   I N   Q U A D R I L A T E R A L   E L E M E N T S   ( Q U A D 4 )        OPTION = BILIN  \n \n']
        cquad4_centroid = ['                C O M P L E X   S T R A I N S   I N   Q U A D R I L A T E R A L   E L E M E N T S   ( Q U A D 4 )\n']
        cquad8 = ['                C O M P L E X   S T R A I N S   I N   Q U A D R I L A T E R A L   E L E M E N T S   ( Q U A D 8 )\n']
        cquadr = ['                C O M P L E X   S T R A I N S   I N   Q U A D R I L A T E R A L   E L E M E N T S   ( Q U A D R )\n']
        ctria3 = ['                C O M P L E X   S T R A I N S   I N   T R I A N G U L A R   E L E M E N T S   ( T R I A 3 )\n']
        ctria6 = ['                C O M P L E X   S T R A I N S   I N   T R I A N G U L A R   E L E M E N T S   ( T R I A 6 )\n']
        ctriar = ['                C O M P L E X   S T R A I N S   I N   T R I A N G U L A R   E L E M E N T S   ( T R I A R )\n']

    msg = []
    is_bilinear = False
    if self.element_type == 144: # CQUAD4
        is_bilinear = True
        msg += cquad4_bilinear + mag_real + grid_msg_temp
    elif self.element_type == 33: # CQUAD4
        is_bilinear = False
        msg += cquad4_centroid + mag_real + fiber_msg_temp
    elif self.element_type == 64:  #CQUAD8
        msg += cquad8 + mag_real + grid_msg_temp
        is_bilinear = True
    elif self.element_type == 82:  # CQUADR
        msg += cquadr + mag_real + grid_msg_temp
        is_bilinear = True

    elif self.element_type == 74: # CTRIA3
        msg += ctria3 + mag_real + fiber_msg_temp
    elif self.element_type == 75:  # CTRIA6
        msg += ctria6 + mag_real + grid_msg_temp
        is_bilinear = True
    elif self.element_type == 70:  # CTRIAR
        msg += ctriar + mag_real + grid_msg_temp
        is_bilinear = True
    elif self.element_type == 227:  # CTRIAR
        msg += ctriar + mag_real + grid_msg_temp
        is_bilinear = False
    elif self.element_type == 228:  # CQUADR
        msg += cquadr + mag_real + grid_msg_temp
        is_bilinear = False
    else:
        raise NotImplementedError(f'name={self.element_name!r} type={self.element_type}')

    nnodes = get_nnodes(self)
    return msg, nnodes, is_bilinear

def get_nnodes(self):
    if self.element_type in [64, 82, 144]:  # ???, CQUADR, CQUAD4 bilinear
        nnodes = 4 + 1 # centroid
    elif self.element_type in [70, 75]:   #???, CTRIA6
        nnodes = 3 + 1 # centroid
    elif self.element_type in [33, 74, 227, 228]:  # CTRIA3, CQUAD4 linear, CQUADR linear, CQUADR linear
        nnodes = 1
    else:
        raise NotImplementedError(f'name={self.element_name!r} type={self.element_type}')
    return nnodes

class ComplexPlateVMStressArray(ComplexPlateVMArray, StressObject):
    def __init__(self, data_code, is_sort1, isubcase, dt):
        ComplexPlateVMArray.__init__(self, data_code, is_sort1, isubcase, dt)
        StressObject.__init__(self, data_code, isubcase)

    @property
    def headers(self) -> list[str]:
        headers = ['oxx', 'oyy', 'txy', 'von_mises']
        return headers


class ComplexPlateVMStrainArray(ComplexPlateVMArray, StrainObject):
    def __init__(self, data_code, is_sort1, isubcase, dt):
        ComplexPlateVMArray.__init__(self, data_code, is_sort1, isubcase, dt)
        StrainObject.__init__(self, data_code, isubcase)
        assert self.is_strain, self.stress_bits

    @property
    def headers(self) -> list[str]:
        headers = ['exx', 'eyy', 'exy', 'von_mises']
        return headers
