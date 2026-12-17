from __future__ import annotations
from math import sqrt
from struct import Struct, pack
from typing import TextIO, TYPE_CHECKING

import numpy as np

from pyNastran.op2.result_objects.op2_objects import BaseScalarObject
from pyNastran.op2.op2_interface.write_utils import (
    write_caller, struct_size, pack_markers, pack_record, pack_table4_header)
from pyNastran.op2.result_objects.op2_objects import _write_table_header8
from pyNastran.op2.op2_interface.write_utils import write_table_header # set_table3_field,
from pyNastran.f06.f06_formatting import write_floats_13e
from pyNastran.op2.writer.utils import fix_table3_types
if TYPE_CHECKING:
    from pyNastran.op2.tables.oug.oug_eigenvectors import RealEigenvectorArray


class RealEigenvalues(BaseScalarObject):
    """
    cycle = sqrt(abs(eigenvalue)) / (2. * pi)
    radians = sqrt(abs(eigenvalue))

    """
    def __init__(self, title, table_name: str, nmodes=0):
        #self.modeNumber = []
        BaseScalarObject.__init__(self)
        self.title = title
        self.table_name = table_name
        if nmodes is None:
            raise NotImplementedError(nmodes)
        self.mode = np.zeros(nmodes, dtype='int32')
        self.extraction_order = np.zeros(nmodes, dtype='int32')
        # float64 (one value per mode) keeps a 64-bit OP2's (NX PARAM,OP2FMT,64)
        # frequencies; a float32 cycles shifts responses near resonance (~1e-6 of the peak)
        self.eigenvalues = np.zeros(nmodes, dtype='float64')
        self.radians = np.zeros(nmodes, dtype='float64')
        self.cycles = np.zeros(nmodes, dtype='float64')
        self.generalized_mass = np.zeros(nmodes, dtype='float64')
        self.generalized_stiffness = np.zeros(nmodes, dtype='float64')
        self.data_frame = None

    def h5_table_dict(self) -> dict:
        from tables import Int64Col, Float64Col, StringCol
        h5_table_dict = {
            'MODE': Int64Col(pos=0),
            'ORDER': Int64Col(pos=1),
            'EIGEN': Float64Col(pos=2),
            'OMEGA': Float64Col(pos=3),
            'FREQ': Float64Col(pos=4),
            'MASS': Float64Col(pos=5),
            'STIFF': Float64Col(pos=6),
            'RESFLG': Float64Col(pos=7),
            'FLDFLG': Float64Col(pos=8),
            'DOMAIN_ID': Int64Col(pos=9),
        }
        return h5_table_dict

    def add_to_h5_array(self, arr):
        arr["MODE"] = self.mode
        arr["ORDER"] = self.extraction_order
        arr["EIGEN"] = self.eigenvalues
        arr["OMEGA"] = self.radians
        arr["FREQ"] = self.cycles
        arr["MASS"] = self.generalized_mass
        arr["STIFF"] = self.generalized_stiffness
        arr["RESFLG"] = self.cycles
        arr["FLDFLG"] = self.cycles

    def __eq__(self, table):  # pragma: no cover
        return True

    @classmethod
    def from_eigenvectors(cls, eigenvectors: RealEigenvectorArray,
                          title: str='', table_name: str='LAMA',):
        eigns = np.asarray(eigenvectors.eigns)
        # assert isinstance(eigns, np.ndarray), eigns
        omega = np.sqrt(np.abs(eigns))
        freq = omega / (2 * np.pi)
        nmodes = len(eigns)
        mode = np.arange(1, nmodes+1)

        eigenvalue_obj = RealEigenvalues(title=title, table_name=table_name, nmodes=nmodes)
        isort = np.argsort(eigns)
        eigenvalue_obj.eigenvalues = eigns[isort]
        eigenvalue_obj.radians = omega[isort]
        eigenvalue_obj.cycles = freq[isort]
        eigenvalue_obj.mode = mode[isort]
        eigenvalue_obj.extraction_order = mode[isort]
        eigenvalue_obj.generalized_mass = np.ones(nmodes, dtype='float64')
        eigenvalue_obj.generalized_stiffness = eigns[isort]
        return eigenvalue_obj

    def get_stats(self, short: bool=False) -> list[str]:
        msg = []
        neigenvalues = len(self.extraction_order)
        msg.append('  type=%s neigenvalues=%s\n' % (self.__class__.__name__,
                                                    neigenvalues))
        msg.append('  title, extraction_order, eigenvalues, radians, '
                   'cycles, generalized_mass, generalized_stiffness\n')
        return msg

    @property
    def is_real(self) -> bool:
        return True

    @property
    def is_complex(self) -> bool:
        return False

    @property
    def is_buckling(self) -> bool:
        return False

    def add_f06_line(self, data, imode):
        (mode_num, extract_order, eigenvalue, radian, cycle, gen_mass, gen_stiffness) = data
        self.mode[imode] = mode_num
        self.extraction_order[imode] = extract_order
        self.eigenvalues[imode] = eigenvalue
        self.radians[imode] = radian
        #cyclei = sqrt(abs(eigenvalue)) / (2. * pi)
        #if not np.allclose(cycle, cyclei):
            #print('cycle=%s cyclei=%s' % (cycle, cyclei))
        self.cycles[imode] = cycle
        self.generalized_mass[imode] = gen_mass
        self.generalized_stiffness[imode] = gen_stiffness

    @property
    def headers(self) -> list[str]:
        headers = ['eigenvalue', 'radians', 'cycle', 'generalized_mass', 'generalized_stiffness']
        return headers

    def build_dataframe(self):
        """creates a pandas dataframe"""
        import pandas as pd
        headers = self.get_headers()
        #cycle = sqrt(abs(eigenvalue)) / (2. * pi)
        data = {
            'Mode': self.mode,
            'ExtractionOrder': self.extraction_order,
            headers[0]: self.eigenvalues,
            headers[1]: self.radians,
            headers[2]:self.cycles,
            headers[3]:self.generalized_mass,
            headers[4]: self.generalized_stiffness,
        }
        assert len(headers) == 5, headers
        self.data_frame = pd.DataFrame(data)

    def add_f06_data(self, data):
        for i, line in enumerate(data):
            self.add_f06_line(line, i)

    def write_f06(self, f06_file: TextIO, header: list[str], page_stamp: str,
                  page_num: int=1) -> int:
        title = ''
        if self.title is not None:
            title = '%s' % str(self.title).center(124).rstrip() + '\n'
        msg = header + ['                                              R E A L   E I G E N V A L U E S\n', #title,
                        '   MODE    EXTRACTION      EIGENVALUE            RADIANS             CYCLES            GENERALIZED         GENERALIZED\n',
                        '    NO.       ORDER                                                                       MASS              STIFFNESS\n']
        for (imode, mode_num) in enumerate(self.mode):
            order = self.extraction_order[imode]
            eigenvalue = self.eigenvalues[imode]
            #cycle = sqrt(abs(eigenvalue)) / (2. * pi)

            omega = self.radians[imode]
            freq = self.cycles[imode]
            mass = self.generalized_mass[imode]
            stiff = self.generalized_stiffness[imode]
            [eigen, omega, freq, mass, stiff] = write_floats_13e(
                [eigenvalue, omega, freq, mass, stiff])
            msg.append(' %8s  %8s       %-13s       %-13s       %-13s       %-13s       %s\n' % (
                mode_num, order, eigen, omega, freq, mass, stiff))
        msg.append(page_stamp % page_num)
        f06_file.write(''.join(msg))
        return page_num

    def write_op2(self, op2_file, op2_ascii, itable, new_result, date,
                  is_mag_phase=False, endian='>', size: int=4):
        """writes an OP2; size=4/8 for a 32/64-bit OP2"""
        write_caller(op2_ascii, self, 'write_op2')

        if itable == -1:
            _write_table_header(self.table_name, op2_file, op2_ascii, date, size=size)
            itable = -3

        #if isinstance(self.nonlinear_factor, float):
            #op2_format = '%sif' % (7 * self.ntimes)
            #raise NotImplementedError()
        #else:
            #op2_format = 'i21f'
        #s = Struct(op2_format)

        # table 4 info
        #ntimes = self.data.shape[0]
        #nnodes = self.data.shape[1]

        # 21 = 1 node, 3 principal, 6 components, 9 vectors, 2 p/ovm
        #ntotal = ((nnodes * 21) + 1) + (nelements * 4)

        #ntotali = self.num_wide
        #ntotal = ntotali * nelements

        #print('shape = %s' % str(self.data.shape))
        #assert self.ntimes == 1, self.ntimes

        #fmt = '%2i %6f'
        #print('ntotal=%s' % (ntotal))
        #assert ntotal == 193, ntotal
        nmodes = len(self.mode)
        ntotal = nmodes * 7

        structi = struct_size(endian + b'ii5f', size)

        self._write_table_3(op2_file, op2_ascii, new_result, itable, 0, size=size)

        # record 4
        #print('stress itable = %s' % itable)
        itable -= 1
        #print('4, %s' % itable)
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

        for (imode, mode_num) in enumerate(self.mode):
            extract_order = self.extraction_order[imode]
            eigenvalue = self.eigenvalues[imode]
            #cycle = sqrt(abs(eigenvalue)) / (2. * pi)

            omega = self.radians[imode]
            freq = self.cycles[imode]
            gen_mass = self.generalized_mass[imode]
            gen_stiffness = self.generalized_stiffness[imode]
            #(mode_num, extract_order, eigenvalue, radian, cycle, gen_mass, gen_stiffness) = data
            data = [mode_num, extract_order, eigenvalue, omega, freq, gen_mass, gen_stiffness]

            [eigen, omega, freq, gen_mass, gen_stiffness] = write_floats_13e(
                [eigenvalue, omega, freq, gen_mass, gen_stiffness])
            op2_ascii.write(' %8s  %8s       %-13s       %-13s       %-13s       %-13s       %s\n' % (
                mode_num, extract_order, eigen, omega, freq, gen_mass, gen_stiffness))

            op2_file.write(structi.pack(*data))

        itable -= 1
        header = [size * ntotal,]
        op2_file.write(pack('i', *header))
        op2_ascii.write('footer = %s\n' % header)
        return itable

    def _write_table_3(self, op2_file, op2_ascii, new_result, itable, itime,
                       size: int=4): #itable=-3, itime=0):
        write_caller(op2_ascii, self, 'write_table_3')

        #print('new_result=%s itable=%s' % (new_result, itable))
        if new_result and itable != -3:
            header = [
                4, 146, 4,
            ]
        else:
            header = [
                4, itable, 4,
                4, 1, 4,
                4, 0, 4,
                4, 146, 4,
            ]
        if size == 4:
            op2_file.write(pack(b'%ii' % len(header), *header))
        else:
            op2_file.write(pack_markers(header[1::3], size))
        op2_ascii.write('table_3_header = %s\n' % header)

        #approach_code = self.approach_code
        approach_code = 0
        #table_code = self.table_code
        table_code = 0
        #isubcase = self.isubcase
        #element_type = self.element_type
        #assert isinstance(self.element_type, int), self.element_type
        #[
            #'aCode', 'tCode', 'element_type', 'isubcase',
            #'???', '???', '???', 'load_set'
            #'format_code', 'num_wide', 's_code', '???',
            #'???', '???', '???', '???',
            #'???', '???', '???', '???',
            #'???', '???', '???', '???',
            #'???', 'Title', 'subtitle', 'label']
        #random_code = self.random_code
        format_code = self.format_code
        #s_code = 0 # self.s_code
        #num_wide = self.num_wide
        num_wide = 7
        #acoustic_flag = 0
        #thermal = 0
        title = b'%-128s' % self.title.encode('ascii')
        subtitle = b' '*128
        label = b' '*128
        assert len(title) == 128
        assert len(subtitle) == 128
        assert len(label) == 128
        #subtitle = b'%-128s' % self.subtitle.encode('ascii')
        #label = b'%-128s' % self.label.encode('ascii')
        ftable3 = b'50i 128s 128s 128s'
        #oCode = 0
        #load_set = 0
        #print(self.code_information())

        #print(title, len(title))
        ftable3 = b'i' * 50 + b'128s 128s 128s'
        #field6 = 0
        #field7 = 0

        #self.seven = self.add_data_parameter(data, 'seven', b'i', 10, False)  # seven
        #self.residual_flag = self.add_data_parameter(data, 'residual_flag', b'i', 11, False)
        #self.fluid_flag = self.add_data_parameter(data, 'fluid_flag', b'i', 12, False)

        #seven = 1
        fluid_flag = 1
        residual_flag = 1
        table3 = [
            approach_code, table_code, 0, 0, 0,
            0, 0, 0, 0, num_wide,
            residual_flag, fluid_flag, 0, 0, 0,
            0, 0, 0, 0, 0,
            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
            0, 0, 0, 0,
            title, subtitle, label,
        ]
        assert len(table3) == 53, len(table3)
        assert table3[12-1] == fluid_flag, fluid_flag
        assert table3[11-1] == residual_flag, residual_flag

        table3 = fix_table3_types(table3, size=4)
        data = [584] + table3 + [584]
        fmt = b'i' + ftable3 + b'i'
        #print(fmt)
        #print(data)
        #f.write(pack(fascii, '%s header 3c' % self.table_name, fmt, data))
        op2_ascii.write('%s header 3c = %s\n' % (self.table_name, data))
        if size == 4:
            op2_file.write(pack(fmt, *data))
        else:
            op2_file.write(pack_record(ftable3, table3, size))

    def __repr__(self) -> str:
        if self.data_frame is not None:
            return str(self.data_frame)

        msg = '%-7s %15s %15s %10s %10s %10s %15s\n' % (
            'ModeNum', 'ExtractionOrder', 'Eigenvalue', 'Radians', 'Cycles', 'GenMass', 'GenStiffness')
        for imode, mode_num in enumerate(self.mode):
            extract_order = self.extraction_order[imode]
            eigenvalue = self.eigenvalues[imode]
            radian = self.radians[imode]

            cycle = sqrt(abs(eigenvalue)) / (2. * np.pi)
            #cycle = self.cycles[imode]
            gen_m = self.generalized_mass[imode]
            gen_k = self.generalized_stiffness[imode]
            msg += '%-7s %15s %15s %10s %10s %10s %15s\n' % (
                mode_num, extract_order, eigenvalue, radian, cycle, gen_m, gen_k)
        return msg

    def Mhh_Khh(self, diag: bool=False) -> tuple[np.ndarray, np.ndarray]:
        isort = np.argsort(self.eigenvalues)
        Mhh = self.generalized_mass[isort]
        Khh = self.eigenvalues[isort]
        if diag:
            Mhh = np.diag(Mhh)
            Khh = np.diag(Khh)
        return Mhh, Khh

def _write_table_header(table_name: str | bytes, op2_file, fascii, date,
                        size: int=4) -> None:
    """writes the eigenvalue table header; size=4/8 for a 32/64-bit OP2"""
    if isinstance(table_name, bytes):
        # the op2 reader stores the eigenvalue table_name as bytes (b'LAMA');
        # '%-8s' % b'LAMA' would give "b'LAMA'"
        table_name = table_name.decode('latin1')
    table_name = '%-8s' % table_name.strip() # 'BOUGV1  '
    fascii.write('%s._write_table_header\n' % table_name)
    if size == 8:
        # NX 64-bit: the second header record is the table name (no date);
        # the 64-bit reader rejects the 32-bit OUG1 + date record
        _write_table_header8(op2_file, date, table_name,
                             table_name.encode('latin1'), include_date=False)
        return
    assert size == 4, size
    #get_nmarkers- [4, 0, 4]
    #marker = [4, 2, 4]
    #table_header = [8, 'BOUGV1  ', 8]
    write_table_header(op2_file, fascii, table_name)

    #read_markers -> [4, -1, 4]
    #get_nmarkers- [4, 0, 4]
    #read_record - marker = [4, 7, 4]
    #read_record - record = [28, recordi, 28]

    #write_markers(op2_file, fascii, '  %s header1a' % self.table_name, [-1, 0, 7])
    data_a = [4, -1, 4,]
    #data_a = []
    #data_b = [4, -1, 4,]
    data_c = [4, 7, 4,]
    data = data_a + data_c
    blank = ' ' * len(table_name)
    fascii.write('%s header1a_i = %s\n' % (table_name, data_a))
    #fascii.write('%s            = %s\n' % (blank, data_b))
    fascii.write('%s            = %s\n' % (blank, data_c))
    op2_file.write(pack('<6i', *data))

    table1_fmt = b'<9i'
    table1 = [
        28,
        102, 0, 0, 0, 512, 0, 0,
        28,
    ]
    fascii.write('%s header1b = %s\n' % (table_name, table1))
    op2_file.write(pack(table1_fmt, *table1))

    #recordi = [subtable_name, month, day, year, 0, 1]

    data = [
        4, -2, 4,
        4, 1, 4,
        4, 0, 4,
        4, 7, 4,
    ]
    fascii.write('%s header2a = %s\n' % (table_name, data))
    op2_file.write(pack(b'<12i', *data))

    month, day, year = date

    subtable_name = b'OUG1    '
    table2 = [
        28,  # 4i -> 13i
        # subtable,todays date 3/6/2014, 0, 1  ( year=year-2000)
        b'%-8s' % subtable_name, month, day, year - 2000, 0, 1,
        28,
        ]
    table2_format = 'i8s6i'
    fascii.write('%s header2b = %s\n' % (table_name, table2))
    op2_file.write(pack(table2_format, *table2))


class ComplexEigenvalues(BaseScalarObject):
    """
    cycle = freq = eigi / (2*pi)
    radians = eigi
    damping = atan2(eigi, eigr) * 2
    """
    def __init__(self, title: str, table_name: str, nmodes: int):
        BaseScalarObject.__init__(self)
        self.title = title
        self.table_name = table_name
        self.nmodes = nmodes

        self.mode = np.zeros(nmodes, dtype='int32')
        self.extraction_order = np.zeros(nmodes, dtype='int32')
        self.eigenvalues = np.zeros(nmodes, dtype='complex128')
        self.cycles = np.zeros(nmodes, dtype='float64')
        self.damping = np.zeros(nmodes, dtype='float64')
        self.data_frame = None

    def h5_table_dict(self) -> dict:
        from tables import Int64Col, Float64Col, StringCol
        h5_table_dict = {
            'MODE': Int64Col(pos=0),
            'ORDER': Int64Col(pos=1),
            'REIGEN': Float64Col(pos=2),
            'IEIGEN': Float64Col(pos=3),
            'FREQ': Float64Col(pos=4),
            'DAMP': Float64Col(pos=5),
            'SPIN_SPEED': Float64Col(pos=6),
            'DOMAIN_ID': Int64Col(pos=7),
        }
        return h5_table_dict

    def add_to_h5_array(self, arr):
        arr["MODE"] = self.mode
        arr["ORDER"] = self.extraction_order
        arr["REIGEN"] = self.eigenvalues.real
        arr["IEIGEN"] = self.eigenvalues.imag
        arr["FREQ"] = self.cycles
        arr["DAMP"] = self.damping
        arr["SPIN_SPEED"] = 1.0

    def __eq__(self, table):  # pragma: no cover
        return True

    def get_stats(self, short: bool=False) -> list[str]:
        neigenvalues = len(self.extraction_order)
        msg = [
            '  type=%s neigenvalues=%s\n' % (self.__class__.__name__, neigenvalues),
            '  isubcase, extraction_order, eigenvalues, cycles, damping\n'
        ]
        return msg

    @property
    def is_real(self) -> bool:
        return False

    @property
    def is_complex(self) -> bool:
        return True

    @property
    def is_buckling(self) -> bool:
        return False

    def add_op2_line(self, data, i):
        (root_num, extract_order, eigr, eigi, cycle, damping) = data
        self.mode[i] = root_num
        self.extraction_order[i] = extract_order
        self.eigenvalues[i] = complex(eigr, eigi)
        self.cycles[i] = cycle
        self.damping[i] = damping

    def add_op2_data(self, data):
        for imode, line in enumerate(data):
            self.add_op2_line(line, imode)

    @property
    def headers(self) -> list[str]:
        headers = ['eigenvalue', 'frequency', 'damping']
        return headers

    def build_dataframe(self):
        """creates a pandas dataframe"""
        import pandas as pd
        headers = self.get_headers()

        data = {
            'Mode': self.mode,
            'ExtractionOrder': self.extraction_order,
            headers[0]: self.eigenvalues,
            headers[1]: self.cycles,
            headers[2]: self.damping,
        }
        assert len(headers) == 3, headers
        self.data_frame = pd.DataFrame(data)
        #print(self.data_frame)

    def write_f06(self, f06_file, header, page_stamp, page_num=1):  # not proper msg start
        title = ''
        if self.title is not None:
            title = '%s' % str(self.title).center(124).rstrip() + '\n'
        msg = header + ['                                        C O M P L E X   E I G E N V A L U E   S U M M A R Y\n', title,
                        '0                ROOT     EXTRACTION                  EIGENVALUE                     FREQUENCY              DAMPING\n',
                        '                  NO.        ORDER             (REAL)           (IMAG)                (CYCLES)            COEFFICIENT\n']

        for (imode, mode) in enumerate(self.mode):
            extract_order = self.extraction_order[imode]
            eigr = self.eigenvalues[imode].real
            eigi = self.eigenvalues[imode].imag

            freq = self.cycles[imode]
            damping = self.damping[imode]
            [eigr, eigi, freq, damping] = write_floats_13e([eigr, eigi, freq, damping])
            #            imode order      eigr     eigi          freq        damping
            msg.append(' %22s  %10s         %-15s  %-13s         %-13s         %s\n' % (
                mode, extract_order, eigr, eigi, freq, damping))

        msg.append(page_stamp % page_num)
        f06_file.write(''.join(msg))
        return page_num

    def write_op2(self, op2_file, op2_ascii, itable: int,
                  new_result, date,
                  is_mag_phase: bool=False, endian: str='>', size: int=4):
        """writes an OP2; size=4/8 for a 32/64-bit OP2"""
        write_caller(op2_ascii, self, 'write_op2')

        if itable == -1:
            _write_table_header(self.table_name, op2_file, op2_ascii, date, size=size)
            itable = -3

        #if isinstance(self.nonlinear_factor, float):
            #op2_format = '%sif' % (7 * self.ntimes)
            #raise NotImplementedError()
        #else:
            #op2_format = 'i21f'
        #s = Struct(op2_format)

        # table 4 info
        #ntimes = self.data.shape[0]
        #nnodes = self.data.shape[1]

        # 21 = 1 node, 3 principal, 6 components, 9 vectors, 2 p/ovm
        #ntotal = ((nnodes * 21) + 1) + (nelements * 4)

        #ntotali = self.num_wide
        #ntotal = ntotali * nelements

        #print('shape = %s' % str(self.data.shape))
        #assert self.ntimes == 1, self.ntimes

        #fmt = '%2i %6f'
        #print('ntotal=%s' % (ntotal))
        #assert ntotal == 193, ntotal
        nmodes = len(self.mode)
        ntotal = nmodes * 6

        structi = struct_size(endian + b'ii4f', size)

        self._write_table_3(op2_file, op2_ascii, new_result, itable, 0, size=size)

        # record 4
        #print('stress itable = %s' % itable)
        itable -= 1
        #print('4, %s' % itable)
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

        for (imode, mode_num) in enumerate(self.mode):
            extract_order = self.extraction_order[imode]
            eigr = self.eigenvalues[imode].real
            eigi = self.eigenvalues[imode].imag

            freq = self.cycles[imode]
            damping = self.damping[imode]
            data = [mode_num, extract_order, eigr, eigi, freq, damping]

            [eigr, eigi, freq, damping] = write_floats_13e([eigr, eigi, freq, damping])
            #            imode order      eigr     eigi          freq        damping
            op2_ascii.write(' %22s  %10s         %-15s  %-13s         %-13s         %s\n' % (
                mode_num, extract_order, eigr, eigi, freq, damping))

            op2_file.write(structi.pack(*data))

        itable -= 1
        header = [size * ntotal,]
        op2_file.write(pack('i', *header))
        op2_ascii.write('footer = %s\n' % header)
        return itable

    def _write_table_3(self, op2_file, op2_ascii, new_result, itable, itime,
                       size: int=4): #itable=-3, itime=0):
        from struct import pack
        write_caller(op2_ascii, self, 'write_table_3')

        #print('new_result=%s itable=%s' % (new_result, itable))
        if new_result and itable != -3:
            header = [
                4, 146, 4,
            ]
        else:
            header = [
                4, itable, 4,
                4, 1, 4,
                4, 0, 4,
                4, 146, 4,
            ]
        if size == 4:
            op2_file.write(pack(b'%ii' % len(header), *header))
        else:
            op2_file.write(pack_markers(header[1::3], size))
        op2_ascii.write('table_3_header = %s\n' % header)

        #approach_code = self.approach_code
        approach_code = 0
        #table_code = self.table_code
        table_code = 0
        #isubcase = self.isubcase
        #element_type = self.element_type
        #assert isinstance(self.element_type, int), self.element_type
        #[
            #'aCode', 'tCode', 'element_type', 'isubcase',
            #'???', '???', '???', 'load_set'
            #'format_code', 'num_wide', 's_code', '???',
            #'???', '???', '???', '???',
            #'???', '???', '???', '???',
            #'???', '???', '???', '???',
            #'???', 'Title', 'subtitle', 'label']
        #random_code = self.random_code
        format_code = self.format_code
        #s_code = 0 # self.s_code
        #num_wide = self.num_wide
        num_wide = 7
        #acoustic_flag = 0
        #thermal = 0
        title = b'%-128s' % self.title.encode('ascii')
        subtitle = b' '*128
        label = b' '*128
        assert len(title) == 128
        assert len(subtitle) == 128
        assert len(label) == 128
        #subtitle = b'%-128s' % self.subtitle.encode('ascii')
        #label = b'%-128s' % self.label.encode('ascii')
        ftable3 = b'50i 128s 128s 128s'
        #oCode = 0
        #load_set = 0
        #print(self.code_information())

        #print(title, len(title))
        ftable3 = b'i' * 50 + b'128s 128s 128s'
        #field6 = 0
        #field7 = 0

        #self.seven = self.add_data_parameter(data, 'seven', b'i', 10, False)  # seven
        #self.residual_flag = self.add_data_parameter(data, 'residual_flag', b'i', 11, False)
        #self.fluid_flag = self.add_data_parameter(data, 'fluid_flag', b'i', 12, False)

        #seven = 1
        fluid_flag = 1
        residual_flag = 1
        table3 = [
            approach_code, table_code, 0, 0, 0,
            0, 0, 0, 0, num_wide,
            residual_flag, fluid_flag, 0, 0, 0,
            0, 0, 0, 0, 0,
            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
            0, 0, 0, 0,
            title, subtitle, label,
        ]
        assert len(table3) == 53, len(table3)
        assert table3[12-1] == fluid_flag, fluid_flag
        assert table3[11-1] == residual_flag, residual_flag

        table3 = fix_table3_types(table3, size=4)
        data = [584] + table3 + [584]
        fmt = b'i' + ftable3 + b'i'
        #print(fmt)
        #print(data)
        #f.write(pack(fascii, '%s header 3c' % self.table_name, fmt, data))
        op2_ascii.write('%s header 3c = %s\n' % (self.table_name, data))
        if size == 4:
            op2_file.write(pack(fmt, *data))
        else:
            op2_file.write(pack_record(ftable3, table3, size))

    def __repr__(self):
        table_name_str = self.table_name.decode('ascii')
        msg = (f'ComplexEigenvalues[{self.title}]; {table_name_str}\n'
               '%-7s %15s %15s %10s %10s %10s\n' % (
            'RootNum', 'ExtractionOrder', 'Eigenvalue', '', 'Cycles', 'Damping'))
        msg += '%-7s %15s %15s %10s\n' % ('', '', 'Real', 'Imaginary')
        for imode, unused_mode in enumerate(self.mode):
            extract_order = self.extraction_order[imode]
            eigenvalue = self.eigenvalues[imode]
            cycle = self.cycles[imode]
            damping = self.damping[imode]
            msg += '%-7s %15s %15s %10s %10s %10s\n' % (
                imode, extract_order,
                eigenvalue.real, eigenvalue.imag, cycle, damping)
        return msg


class BucklingEigenvalues(BaseScalarObject):
    def __init__(self, title, table_name, nmodes=0):
        BaseScalarObject.__init__(self)
        self.title = title
        self.table_name = table_name
        self.mode = np.zeros(nmodes, dtype='int32')
        self.extraction_order = np.zeros(nmodes, dtype='int32')
        self.eigenvalues = np.zeros(nmodes, dtype='float64')
        self.freqs = np.zeros(nmodes, dtype='float64')
        self.omegas = np.zeros(nmodes, dtype='float64')
        self.generalized_mass = np.zeros(nmodes, dtype='float64')
        self.generalized_stiffness = np.zeros(nmodes, dtype='float64')
        self.data_frame = None

    def h5_table_dict(self) -> dict:
        from tables import Int64Col, Float64Col, StringCol
        h5_table_dict = {
            'MODE': Int64Col(pos=0),
            'ORDER': Int64Col(pos=1),
            'EIGEN': Float64Col(pos=2),
            'OMEGA': Float64Col(pos=3),
            'FREQ': Float64Col(pos=4),
            'MASS': Float64Col(pos=5),
            'STIFF': Float64Col(pos=6),
            'RESFLAG': Int64Col(pos=7),
            'FLDFLAG': Int64Col(pos=8),
            'DOMAIN_ID': Int64Col(pos=9),
        }
        return h5_table_dict

    def add_to_h5_array(self, arr):
        arr["MODE"] = self.mode
        arr["ORDER"] = self.extraction_order
        arr["EIGEN"] = self.eigenvalues
        arr["OMEGA"] = self.omegas
        arr["FREQ"] = self.freqs
        arr["MASS"] = self.generalized_mass
        arr["STIFF"] = self.generalized_stiffness
        arr["RESFLAG"] = 0
        arr["FLDFLAG"] = 0

    @classmethod
    def add_from_solution(cls,
                          mode: np.ndarray,
                          extraction_order: np.ndarray,
                          eigenvalue: np.ndarray,
                          freq: np.ndarray,
                          omega: np.ndarray,
                          generalized_mass: np.ndarray,
                          generalized_stiffness: np.ndarray,
                          title: str, table_name: str):
        obj = BucklingEigenvalues(title, table_name, 0)
        obj.mode = mode
        obj.extraction_order = extraction_order
        obj.eigenvalues = eigenvalue
        obj.freqs = freq
        obj.omegas = omega
        obj.generalized_mass = generalized_mass
        obj.generalized_stiffness = generalized_stiffness
        return obj

    def __eq__(self, table):  # pragma: no cover
        return True

    def get_stats(self, short: bool=False) -> list[str]:
        neigenvalues = len(self.extraction_order)
        msg = [
            '  type=%s neigenvalues=%s\n' % (self.__class__.__name__, neigenvalues),
            '  imode, extraction_order, eigenvalues, radians, cycles, generalized_mass, generalized_stiffness\n'
        ]
        return msg

    @property
    def is_real(self) -> bool:
        return False

    @property
    def is_complex(self) -> bool:
        return False

    @property
    def is_buckling(self) -> bool:
        return True

    def add_op2_line(self, data, imode: int) -> None:
        (root_num, extract_order, eigr, omega, freq, mass, stiff) = data
        self.mode[imode] = root_num
        self.extraction_order[imode] = extract_order
        self.eigenvalues[imode] = eigr
        self.freqs[imode] = freq
        self.omegas[imode] = omega
        self.generalized_mass[imode] = mass
        self.generalized_stiffness[imode] = stiff

    def write_op2(self, op2_file, op2_ascii, itable: int, new_result, date,
                  is_mag_phase: bool=False, endian: bytes=b'<', size: int=4) -> int:
        """
        writes the BLAMA table; size=4/8 for a 32/64-bit OP2

        Notes
        -----
        The record is (mode, extraction_order, eigenvalue, omega, freq,
        generalized_mass, generalized_stiffness); see
        LAMA._read_buckling_eigenvalue_4.
        """
        write_caller(op2_ascii, self, 'write_op2')
        if itable == -1:
            _write_table_header(self.table_name, op2_file, op2_ascii, date, size=size)
            itable = -3

        nmodes = len(self.mode)
        ntotal = nmodes * 7
        structi = struct_size(endian + b'ii5f', size)
        self._write_table_3(op2_file, op2_ascii, new_result, itable, 0, size=size)

        itable -= 1
        if size == 4:
            header = [4, itable, 4,
                      4, 1, 4,
                      4, 0, 4,
                      4, ntotal, 4,
                      4 * ntotal]
            op2_file.write(pack(b'13i', *header))
        else:
            op2_file.write(pack_table4_header(itable, ntotal, size))
        for imode, mode_num in enumerate(self.mode):
            data = [mode_num, self.extraction_order[imode], self.eigenvalues[imode],
                    self.omegas[imode], self.freqs[imode],
                    self.generalized_mass[imode], self.generalized_stiffness[imode]]
            op2_file.write(structi.pack(*data))

        itable -= 1
        op2_file.write(pack(b'i', size * ntotal))
        return itable

    def _write_table_3(self, op2_file, op2_ascii, new_result, itable: int, itime: int,
                       size: int=4) -> None:
        """writes the BLAMA IDENT record (same layout as LAMA)"""
        RealEigenvalues._write_table_3(self, op2_file, op2_ascii, new_result,
                                       itable, itime, size=size)

    #def add_op2_data(self, data):
        #for i, line in enumerate(data):
            #self.add_op2_line(line, i)

    def build_dataframe(self):
        """creates a pandas dataframe"""
        import pandas as pd
        # headers = self.get_headers()
        data = {
            'Mode': self.mode,
            'ExtractionOrder': self.extraction_order,
            'eigenvalue': self.eigenvalues,
            'radians': self.freqs,
            'cycles': self.omegas,
            'generalized_mass': self.generalized_mass,
            'generalized_stiffness': self.generalized_stiffness,
        }
        self.data_frame = pd.DataFrame(data)
        #print(self.data_frame)

    @property
    def headers(self) -> list[str]:
        headers = ['eigenvalue', 'radians', 'cycles', 'generalized_mass', 'generalized_stiffness']
        return headers

    def write_f06(self, f06_file, header, page_stamp, page_num=1):  # not proper msg start
        title = ''
        if self.title is not None:
            title = '%s' % str(self.title).center(124).rstrip() + '\n'
        msg = header + ['                                              R E A L   E I G E N V A L U E S\n', title,
                        '   MODE    EXTRACTION      EIGENVALUE            RADIANS             CYCLES            GENERALIZED         GENERALIZED\n',
                        '    NO.       ORDER                                                                       MASS              STIFFNESS\n']
        f06_file.write(''.join(msg))

        for (imode, unused_mode) in enumerate(self.mode):
            order = self.extraction_order[imode]
            eigr = self.eigenvalues[imode]
            freq = self.freqs[imode]
            omega = self.omegas[imode]
            mass = self.generalized_mass[imode]
            stiff = self.generalized_stiffness[imode]
            [eigr, freq, omega, mass, stiff] = write_floats_13e([eigr, freq, omega, mass, stiff])
            #            i  ord eig ome f   m          k
            f06_file.write(' %8s%10s%20s%20s%20s%20s       %s\n' % (
                imode, order, eigr, omega, freq, mass, stiff))
        f06_file.write(page_stamp % page_num)
        return page_num
