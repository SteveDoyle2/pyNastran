
from __future__ import annotations
import copy
from struct import Struct, pack
from itertools import count
import warnings
from typing import TextIO

import numpy as np

from pyNastran.bdf import MAX_32_BIT_INT
from pyNastran.op2.op2_interface.write_utils import (
    write_caller, pack_table4_header, ints_as_float64, FDTYPE8)
#from pyNastran.op2.result_objects.op2_objects import (
    #ScalarObject, get_sort_node_sizes, set_as_sort1,
    #NULL_GRIDTYPE, SORT1_TABLES, SORT2_TABLES)

#from pyNastran.f06.f06_formatting import (
    #write_floats_13e, write_floats_13e_long,
    #write_imag_floats_13e, write_float_12e)
from pyNastran.op2.errors import SixtyFourBitError
from pyNastran.op2.op2_interface.write_utils import set_table3_field, view_dtype, view_idtype_as_fdtype
from pyNastran.op2.writer.utils import fdtype_from_data
#from pyNastran.utils.numpy_utils import integer_types, float_types
#from pyNastran.op2.writer.utils import fix_table3_types
#from pyNastran.op2.tables.oes_stressStrain.real.oes_objects import (
    #set_static_case, set_modal_case, set_transient_case,
    #set_freq_case, set_complex_modes_case)

from pyNastran.op2.result_objects.table_object import RealTableArray # , ComplexTableArray


class RealSlideDistanceArray(RealTableArray):
    def __init__(self, data_code, is_sort1, isubcase, dt):
        RealTableArray.__init__(self, data_code, is_sort1, isubcase, dt)

    def write_f06(self, f06_file, header=None, page_stamp='PAGE %s',
                  page_num: int=1, is_mag_phase: bool=False, is_sort1: bool=True):
        if header is None:
            header = []
        if self.table_name == 'OSLIDE1':
            words = [
                '                               C O N T A C T     S L I D E     D I S T A N C E\n',
                '                                         INCREMENTAL                                      TOTAL\n',
                '      POINT ID.   TYPE          T1             T2             T3             T1             T2             T3\n',
            ]
        elif self.table_name == 'OSLIDEG1':
            words = [
                '                                     G L U E     S L I D E     D I S T A N C E\n',
                '                                         INCREMENTAL                                      TOTAL\n',
                '      POINT ID.   TYPE          T1             T2             T3             T1             T2             T3\n',
            ]
        else:  # pragma: no cover
            raise NotImplementedError(self.table_name)

        #words += self.get_table_marker()
        write_words = False
        if self.nonlinear_factor not in (None, np.nan):
            return self._write_f06_transient_block(words, header, page_stamp, page_num, f06_file, write_words,
                                                   is_mag_phase=is_mag_phase, is_sort1=is_sort1)
        return self._write_f06_block(words, header, page_stamp, page_num, f06_file, write_words,
                                     is_mag_phase=is_mag_phase, is_sort1=is_sort1)

    def write_op2(self, op2_file, fascii, itable: int, new_result,
                  date, is_mag_phase: bool=False, endian: str='>', size: int=4):
        """writes an OP2; size=4/8 for a 32/64-bit OP2"""
        allowed_tables = [
            'OSLIDEG1',
        ]

        assert self.table_name in allowed_tables, self.table_name

        write_caller(fascii, self, 'write_op2')

        if itable == -1:
            self._write_table_header(op2_file, fascii, date, size=size)
            itable = -3

        #print('nonlinear_factor =', self.nonlinear_factor)
        if not self.is_sort1:
            raise NotImplementedError('SORT2')
        #op2_format = endian + b'2i6f'

        node = self.node_gridtype[:, 0]
        #gridtype = self.node_gridtype[:, 1]

        # table 4 info
        #ntimes = self.data.shape[0]
        nnodes = self.data.shape[1]
        nnodes_device = self.node_gridtype[:, 0] * 10 + self.device_code

        nnodes = len(node)
        max_id = node.max()
        if size == 4 and max_id > MAX_32_BIT_INT:
            raise SixtyFourBitError(f'max id={max_id} requires a 64-bit OP2 (size=8)')

        if size == 4:
            fdtype = fdtype_from_data(self.data, self.size)
            node_floats = view_idtype_as_fdtype(nnodes_device, fdtype)
        else:
            fdtype = FDTYPE8
            node_floats = ints_as_float64(nnodes_device)

        #print(node_gridtype_floats)
        #node_gridtype_floats = nodedevice_gridtype.view(fdtype) # .reshape(nnodes, 2)

        #format_table4_1 = Struct(self._endian + b'15i')
        #format_table4_2 = Struct(self._endian + b'3i')

        #(2+6) => (node_id, t1i, t2i, t3i, r1i, r2i, r3i)
        ntotal = nnodes * 7

        #print('shape = %s' % str(self.data.shape))
        #assert nnodes > 1, nnodes
        assert ntotal > 1, ntotal

        unused_device_code = self.device_code
        fascii.write('  ntimes = %s\n' % self.ntimes)

        #fmt = '%2i %6f'
        #print('ntotal=%s' % (ntotal))
        for itime in range(self.ntimes):
            self._write_table_3(op2_file, fascii, new_result, itable, itime, size=size)

            # record 4
            itable -= 1
            header = [4, itable, 4,
                      4, 1, 4,
                      4, 0, 4,
                      4, ntotal, 4,
                      4*ntotal]
            if size == 4:
                op2_file.write(pack(b'%ii' % len(header), *header))
            else:
                op2_file.write(pack_table4_header(itable, ntotal, size))
            fascii.write('r4 [4, 0, 4]\n')
            fascii.write(f'r4 [4, {itable}, 4]\n')
            fascii.write(f'r4 [4, {4*ntotal:d}, 4]\n')

            datai = view_dtype(self.data[itime, :, :], fdtype)
            node_gridtype_data = np.column_stack([node_floats, datai])
            op2_file.write(node_gridtype_data)
            assert ntotal == node_gridtype_data.size
            #print(self.data.shape, ntotal)

            itable -= 1
            header = [size * ntotal,]
            op2_file.write(pack(b'i', *header))
            fascii.write('footer = %s\n' % header)
            new_result = False
        return itable
