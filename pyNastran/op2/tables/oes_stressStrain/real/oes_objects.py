from struct import pack
from typing import BinaryIO, TextIO, Any
import numpy as np
from pyNastran.utils.numpy_utils import float_types
from pyNastran.op2.op2_interface.write_utils import (
    write_caller, pack_markers, pack_record, pack_table4_header, view_ints_as_fdtype)
from pyNastran.op2.result_objects.op2_objects import (
    BaseElement, set_as_sort1, _write_table_header, get_sort2_tcode)
from pyNastran.op2.op2_interface.write_utils import (
    set_table3_field, get_title_subtitle_label)
from pyNastran.op2.writer.utils import fix_table3_types

TABLE_NAME_TO_TABLE_CODE = {
    # stress
    'OES1': 5,
    'OES1C': 5,
    'OES1X': 5,
    'OES1X1': 5,
    'OES2': 5,
    'OES2C': 5,
    'OESVM1': 5,  # NX complex with von Mises
    'OESVM2': 5,
    'OESVM1C': 5,
    'OESVM2C': 5,

    # strain
    'OSTRVM1': 5,
    'OSTRVM2': 5,
    'OSTRVM1C': 5,
    'OSTRVM2C': 5,
    'OSTR1': 5,
    'OSTR1X': 5,
    'OSTR2': 5,
    'OSTR2C': 5,

    'OSTR1C': 5,

    # random stress
    'OESATO1': 5, 'OESATO2': 5,
    'OESCRM1': 5, 'OESCRM2': 5,
    'OESNO1': 5, 'OESNO2': 5,
    'OESPSD1': 5, 'OESPSD2': 5,
    'OESRMS1': 5, 'OESRMS2': 5,
    'OESXNO1': 5, 'OESXRMS1': 5, 'OESXRMS2': 5,
    'OESXNO1C': 5, 'OESXRM1C': 5, 'OESPSD1C': 5, 'OESPSD2C': 5,

    # random strain
    'OSTRATO1': 5, 'OSTRATO2': 5,
    'OSTRCRM1': 5, 'OSTRCRM2': 5,
    'OSTRNO1': 5, 'OSTRNO2': 5,
    'OSTRPSD1': 5, 'OSTRPSD2': 5,
    'OSTRRMS1': 5, 'OSTRRMS2': 5,
    'OSTRXNO1': 5, 'OSTRXRMS1': 5,
    'OSTRMS1C': 5, 'OSTPSD1C': 5, 'OSTPSD2C': 5, 'OSTNO1C': 5,

    # failure indices / strength ratios
    'OEFIT': 25, 'OEFITSTN': 25,
}

class OES_Object(BaseElement):
    def __init__(self, data_code, isubcase, apply_data_code=True):
        self.element_type = None
        self.element_name = None
        self.nonlinear_factor = np.nan
        self._times = None
        BaseElement.__init__(self, data_code, isubcase, apply_data_code=apply_data_code)
        #self.log.debug("starting OES...element_name=%-6s isubcase=%s" % (self.element_name, self.isubcase))
        #print self.data_code

    def finalize(self):
        """it's required that the object be in SORT1"""
        self.set_as_sort1()

    def _get_sort2_itime_ielement_from_itotal(self) -> tuple[int, int]:
        #print(f'itime={self.itime} ielement={self.ielement} nelements={self.nelements}') # self.itotal
        #itime = self.itotal % self.nelements
        #ielement = self.itime
        #print(f'itime={itime} ielement={ielement} nelements={self.nelements}') # self.itotal
        #itime = self.itotal % self.nelements
        #return itime, ielement
        # ------------------
        itime = self.ielement
        #itotal = self.itotal
        ielement = self.itime
        #print(f'itime={self.itime} ielement={self.ielement} nelements={self.nelements}') # self.itotal
        return itime, ielement

    def set_as_sort1(self):
        """the data is in SORT1, but the flags are wrong"""
        set_as_sort1(self)
        #update_stress_force_time_word(self)

    def _get_analysis_code_dtype(self) -> str:
        if self.analysis_code in [5, 6]:
            if self.size == 4:
                dtype = 'float32'
            else:
                dtype = 'float64'
        else:
            raise NotImplementedError(self.data_code)
        return dtype

    @property
    def is_curvature(self) -> bool:
        if self.is_stress:
            curvature_flag = False
        else:
            # strain only
            curvature_flag = True if self.stress_bits[2] == 0 else False
        if self.s_code in [10, 11, 26, 27]:
            assert curvature_flag, curvature_flag
            return True
        assert not curvature_flag, curvature_flag
        return False

    @property
    def is_fiber_distance(self) -> bool:
        return not self.is_curvature

    @property
    def is_von_mises(self) -> bool:
        return not self.is_max_shear

    @property
    def is_max_shear(self):
        return self.stress_bits[4] == 0

    @property
    def is_stress(self):
        raise NotImplementedError(f'overwrite this in {self.class_name}')

    def _write_table_3(self, op2_file: BinaryIO, op2_ascii: TextIO, new_result,
                       itable: int, itime: int, size: int=4,
                       sort2_id: int | None=None): #, itable=-3, itime=0):
        """
        Writes the IDENT (table 3) record

        Parameters
        ----------
        sort2_id : int; default=None -> SORT1
            SORT2: element_id * 10 + device_code for IDENT word 5 (the
            time/frequency is in the data); word 2 gets the original
            sort code (tCode)
        """
        from struct import pack
        write_caller(op2_ascii, self, 'write_table_3')

        #if itable == -3:
        #print('*writing itable=%s' % itable)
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
        #op2_file.write(pack('12i', *header))
        #else:
            #print('***writing itable=%s' % itable)
            #op2_file.write(pack('3i', *[
                ##4, itable, 4,
                ##4, 1, 4,
                ##4, 0, 4,
                #4, 146, 4,
            #]))
        approach_code = self.approach_code
        table_code = self.table_code
        isubcase = self.isubcase
        element_type = self.element_type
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
        s_code = self.s_code
        num_wide = self.num_wide
        acoustic_flag = 0
        thermal = self.thermal

        title, subtitle, label = get_title_subtitle_label(
            self.title, self.subtitle, self.label,
            self.superelement_adaptivity_index)
        # ftable3 = b'50i 128s 128s 128s'
        # unused_oCode = 0

        ftable3 = b'i' * 50 + b'128s 128s 128s'
        field6 = 0
        field7 = 0
        if self.analysis_code == 1 and sort2_id is not None:
            # SORT2 static (e.g., OES2 from STRESS(SORT2)): the load set id is
            # in the data; field5 is set to sort2_id below
            field5 = sort2_id
        elif self.analysis_code == 1:
            if not hasattr(self, 'lsdvmns'):
                # a SORT2 static table (e.g., OES1 from STRESS(SORT2)) is read
                # as element_id-based data without load set ids; only
                # writers that pass sort2_id support it
                raise NotImplementedError(
                    f'{self.class_name}: writing a SORT2 static table ({self.table_name}) '
                    f'is not supported; data_names={self.data_names}')
            field5 = self.lsdvmns[itime]
            if np.isnan(field5):  # poor sort2 -> sort1
                raise RuntimeError('field5 in a static case is nan...; do you have SORT2?')
                #field5 = 1

        elif self.analysis_code == 2:
            field5 = self.modes[itime]
            field6 = self.eigns[itime]
            field7 = self.cycles[itime]
            assert isinstance(field6, float_types), type(field6)
            assert isinstance(field7, float_types), type(field7)
            ftable3 = set_table3_field(ftable3, 6, b'f') # field 6
            ftable3 = set_table3_field(ftable3, 7, b'f') # field 7

        #elif self.analysis_code == 3:
            #field5 = self.freqs[itime]
        elif self.analysis_code == 5:
            field5 = self.freqs[itime]
            assert isinstance(field5, float_types), field5
            ftable3 = set_table3_field(ftable3, 5, b'f') # field 5
        elif self.analysis_code == 6:
            field5 = self.dts[itime]
            assert isinstance(field5, float_types), field5
            ftable3 = set_table3_field(ftable3, 5, b'f') # field 5
        elif self.analysis_code == 7:  # pre-buckling
            field5 = self.lsdvmns[itime] # load set number
        elif self.analysis_code == 8:  # post-buckling
            # mode number; an int for the reader (oes.py), but lsdvmns can be
            # a float array (e.g., after a table with nan padding)
            field5 = int(self.lsdvmns[itime])

            if hasattr(self, 'eigens'):
                field6 = self.eigns[itime]
            elif hasattr(self, 'eigrs'):
                field6 = self.eigrs[itime]
            else:  # pragma: no cover
                print(self.get_stats())
                raise NotImplementedError('cant find eigns or eigrs on analysis_code=8')
            ftable3 = set_table3_field(ftable3, 6, b'f') # field 6
        elif self.analysis_code == 9:  # complex eigenvalues
            field5 = self.modes[itime]
            if hasattr(self, 'eigns'):
                field6 = self.eigns[itime]
            elif hasattr(self, 'eigrs'):
                field6 = self.eigrs[itime]
            else:  # pragma: no cover
                print(self.get_stats())
                raise NotImplementedError('cant find eigns or eigrs on analysis_code=9')

            ftable3 = set_table3_field(ftable3, 6, b'f') # field 6
            field7 = self.eigis[itime]
            ftable3 = set_table3_field(ftable3, 7, b'f') # field 7
        elif self.analysis_code == 10:  # nonlinear statics
            field5 = self.lftsfqs[itime]
            ftable3 = set_table3_field(ftable3, 5, b'f') # field 5; load step
        elif self.analysis_code == 11:  # old geometric nonlinear statics
            field5 = self.lsdvmns[itime] # load set number
        else:  # pragma: no cover
            raise NotImplementedError(self.analysis_code)

        if sort2_id is not None:
            field5 = sort2_id
            field6 = 0
            field7 = 0
            for ifield in (5, 6, 7):
                ftable3 = set_table3_field(ftable3, ifield, b'i')
            table_code = get_sort2_tcode(self)
            assert table_code // 1000 in (2, 3, 6), f'tCode={table_code} is not SORT2'

        table3 = [
            approach_code, table_code, element_type, isubcase, field5,
            field6, field7, self.load_set, format_code, num_wide,
            s_code, acoustic_flag, 0, 0, 0,
            0, 0, 0, 0, 0,
            0, 0, thermal, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
            0, 0, 0, 0,
            title, subtitle, label,
        ]
        assert table3[22] == thermal

        table3 = fix_table3_types(table3, size=4)
        # try:
        #     pack(ftable3, *table3)
        # except:
        #     print(ftable3)
        #     print(table3)
        #     print(f'analysis_code = {self.analysis_code}')
        #     raise
        data = [584] + table3 + [584]
        fmt = b'i' + ftable3 + b'i'
        #f.write(pack(fascii, '%s header 3c' % self.table_name, fmt, data))
        op2_ascii.write('%s header 3c = %s\n' % (self.table_name, data))
        if size == 4:
            op2_file.write(pack(fmt, *data))
        else:
            op2_file.write(pack_record(ftable3, table3, size))

    def _write_sort2(self, op2_file, op2_ascii, itable: int, new_result: bool, date,
                     element_ids: np.ndarray, sort2_data: np.ndarray,
                     size: int=4) -> int:
        """
        Writes a SORT2 table: one IDENT/DATA pair per element with a row per
        load set/time (word 1 is the load set id/time instead of eid_device)

        Parameters
        ----------
        element_ids : (nelements,) int np.ndarray
            the element ids in record order
        sort2_data : (ntimes, nelements, num_wide) np.ndarray
            the SORT1 records

        Notes
        -----
        The table name is the one that was read (e.g., OES2/OSTR2/OES2C/OSTR2C).
        """
        if self.analysis_code not in (1, 5, 6, 10):
            raise NotImplementedError(f'{self.class_name}: SORT2 analysis_code={self.analysis_code}')
        ntimes, nelements, ntotali = sort2_data.shape
        if itable == -1:
            subtable_name = getattr(self, 'subtable_name', b'OUG1    ')
            _write_table_header(op2_file, op2_ascii, date, self.op2_table_name,
                                subtable_name, size=size)
            itable = -3
        times = self.freqs if self.analysis_code == 5 else self._times
        if self.analysis_code == 1:
            # the static load set id is an int
            sort2_data[:, :, 0] = view_ints_as_fdtype(
                np.asarray(times).astype('int32' if size == 4 else 'int64'), sort2_data.dtype, size)[:, np.newaxis]
        else:
            sort2_data[:, :, 0] = np.asarray(times)[:, np.newaxis]
        ntotal = ntimes * ntotali
        sort2_by_elem = np.ascontiguousarray(sort2_data.transpose(1, 0, 2))
        for ielement, eid in enumerate(element_ids.tolist()):
            self._write_table_3(op2_file, op2_ascii, new_result, itable, 0, size=size,
                                sort2_id=eid * 10 + self.device_code)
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
            op2_ascii.write(f'r4 [4, {itable:d}, 4]; SORT2 eid={eid}\n')
            op2_file.write(sort2_by_elem[ielement].tobytes())
            itable -= 1
            op2_file.write(pack('i', size * ntotal))
            new_result = False
        return itable


class _ClassBoolProperty:
    """Descriptor returning ``class_value`` on the class and calling ``fget(self)`` on instances."""
    def __init__(self, class_value: bool, fget):
        self.class_value = class_value
        self.fget = fget

    def __get__(self, obj, objtype=None) -> bool:
        if obj is None:
            return self.class_value
        return self.fget(obj)


class StressObject(OES_Object):
    def __init__(self, data_code, isubcase):
        OES_Object.__init__(self, data_code, isubcase)
        assert self.is_stress, self.code_information()
        assert not self.is_strain, self.code_information()

    def update_dt(self, data_code, dt):
        self.data_code = data_code
        self.apply_data_code()
        #assert dt >= 0.
        self.element_name = self.data_code['element_name']
        if dt is not None:
            #print("updating stress...%s=%s element_name=%s" %
            #     (self.data_code['name'], dt, self.element_name))
            self.dt = dt
            self.add_new_transient(dt)

    def _is_strain(self) -> bool:
        class_name = self.__class__.__name__
        assert self.stress_bits[1] == 0, 'class_name=%s scode=%s stress_bits=%s' % (class_name, self.s_code, self.stress_bits)
        if self.table_name_str != 'OES1A':
            assert self.stress_bits[1] == self.stress_bits[3], 'class_name=%s scode=%s stress_bits=%s' % (class_name, self.s_code, self.stress_bits)
        return False

    def _is_stress(self) -> bool:
        class_name = self.__class__.__name__
        assert self.stress_bits[1] == 0, 'class_name=%s scode=%s stress_bits=%s' % (class_name, self.s_code, self.stress_bits)
        if self.table_name_str != 'OES1A':
            assert self.stress_bits[1] == self.stress_bits[3], 'class_name=%s scode=%s stress_bits=%s' % (class_name, self.s_code, self.stress_bits)
        return True

    is_strain = _ClassBoolProperty(False, _is_strain)
    is_stress = _ClassBoolProperty(True, _is_stress)


class StrainObject(OES_Object):
    def __init__(self, data_code, isubcase):
        OES_Object.__init__(self, data_code, isubcase)
        assert self.is_strain, self.code_information()
        assert not self.is_stress, self.code_information()

    def update_dt(self, data_code, dt):
        self.data_code = data_code
        self.apply_data_code()
        self.element_name = self.data_code['element_name']
        if dt is not None:
            #print("updating strain...%s=%s element_name=%s" %
            #     (self.data_code['name'], dt, self.element_name))
            self.dt = dt
            self.add_new_transient(dt)

    def _is_strain(self) -> bool:
        class_name = self.__class__.__name__
        assert self.stress_bits[1] == 1, 'class_name=%s scode=%s stress_bits=%s; table_name=%r' % (class_name, self.s_code, self.stress_bits, self.table_name)
        assert self.stress_bits[1] == self.stress_bits[3], 'class_name=%s scode=%s stress_bits=%s; table_name=%r' % (class_name, self.s_code, self.stress_bits, self.table_name)
        return True

    def _is_stress(self) -> bool:
        class_name = self.__class__.__name__
        assert self.stress_bits[1] == 1, 'class_name=%s is_stress=False scode=%s stress_bits=%s; element_type=%s element_name=%s; table_name=%r' % (class_name, self.s_code, self.stress_bits, self.element_type, self.element_name, self.table_name)
        assert self.stress_bits[1] == self.stress_bits[3], 'class_name=%s scode=%s stress_bits=%s; table_name=%r' % (class_name, self.s_code, self.stress_bits, self.table_name)
        return False

    is_strain = _ClassBoolProperty(True, _is_strain)
    is_stress = _ClassBoolProperty(False, _is_stress)

def get_scode(stress_bits: list[int]) -> int:
    """Convert MSB-first ``stress_bits`` ``[bit4, bit3, bit2, bit1, bit0]`` to integer ``s_code``."""
    scode = 0
    for i, bit in enumerate(reversed(stress_bits)):
        scode += 2 ** i * bit
    return scode


def get_stress_bits_and_scode(
    is_strain: bool,
    *,
    is_von_mises: bool = False,
    is_fiber_distance: bool = False,
    is_material_coord: bool = False,
) -> tuple[list[int], int]:
    """Build MSB-first ``stress_bits`` ``[mat, strain, fiber, strain, vm]`` and integer ``s_code``."""
    strain = int(is_strain)
    fiber = int(is_fiber_distance) if is_strain else 0
    stress_bits = [int(is_material_coord), strain, fiber, strain, int(is_von_mises)]
    return stress_bits, get_scode(stress_bits)


def oes_complex_data_code(table_name: str,
                          element_name: str, num_wide: int,
                          is_sort1: bool=True, is_random: bool=False,
                          random_code=0, title='', subtitle='', label='', is_msc=True):
    dtype_code = 1 # complex
    data_code = _oes_data_code(table_name,
                               element_name, num_wide, dtype_code,
                               is_sort1=is_sort1,
                               is_random=is_random, random_code=random_code,
                               title=title, subtitle=subtitle, label=label, is_msc=is_msc)
    return data_code

def oes_real_data_code(table_name: str,
                       element_name: str, num_wide: int,
                       is_sort1: bool=True, is_random: bool=False,
                       random_code=0, title='', subtitle='', label='', is_msc=True):
    dtype_code = 0 # real
    assert isinstance(element_name, str), element_name
    data_code = _oes_data_code(table_name, element_name, num_wide, dtype_code,
                               is_sort1=is_sort1,
                               is_random=is_random, random_code=random_code,
                               title=title, subtitle=subtitle, label=label, is_msc=is_msc)
    return data_code

def _oes_data_code(table_name: str,
                   element_name: str, num_wide: int, dtype_code: int,
                   is_sort1: bool=True, is_random: bool=False,
                   random_code=0, title='', subtitle='', label='', is_msc=True):
    """
    Parameters
    ----------
    dtype_code : int
      0 : real
      1 : complex
      2 : random
    """
    sort1_sort_bit = 0 if is_sort1 else 1
    random_sort_bit = 1 if is_random else 0
    sort_method = 1 if is_sort1 else 2
    #if format_code == 1:
        #format_word = "Real"
    #elif format_code == 2:
        #format_word = "Real/Imaginary"
    #elif format_code == 3:
        #format_word = "Magnitude/Phase"
    #DEVICE_CODE_MAP = {
        #1 : "Print",
        #2 : "Plot",
        #3 : "Print and Plot",
        #4 : "Punch",
        #5 : "Print and Punch",
        #6 : "Plot and Punch",
        #7 : "Print, Plot, and Punch",
    #}

    table_code = TABLE_NAME_TO_TABLE_CODE[table_name]
    complex_sort_bit = 1 if dtype_code == 1 else 0
    sort_code = complex_sort_bit + 2 * sort1_sort_bit + 4 * random_sort_bit

    #table_code = tCode % 1000
    #sort_code = tCode // 1000
    tCode = sort_code * 1000 + table_code

    device_code = 2  # Plot
    #approach_code = analysis_code * 10 + device_code
    #print(f'approach_code={approach_code} analysis_code={analysis_code} device_code={device_code}')
    data_code = {
        'nonlinear_factor': None,
        #'approach_code' : approach_code,
        #'analysis_code' : analysis_code,
        'sort_bits': [random_sort_bit, sort1_sort_bit, complex_sort_bit],
        'sort_code': sort_code,
        'sort_method' : sort_method,
        'is_msc': is_msc,
        'format_code': 2 if dtype_code == 1 else 1,  # 1=real, 2=real/imag
        'table_code': table_code,
        'tCode': tCode,
        'table_name': table_name, ## TODO: should this be a string?
        'device_code' : device_code,
        'random_code' : random_code,
        'thermal': 0,
        'title' : title,
        'subtitle': subtitle,
        'label': label,
        'num_wide': num_wide,
        'element_name': element_name,
        #'num_wide' : 8, # displacement-style table
    }
    return data_code

def set_approach_code(analysis_code: int, device_code: int):
    approach_code = analysis_code * 10 + device_code
    return approach_code

def _check_num_wide(data_code: dict[str, Any]):
    if 'num_wide' not in data_code:
        if 'element_name' in data_code:
            element_name = data_code['element_name']
            raise RuntimeError(f'missing num_wide for {element_name}')
        else:
            raise RuntimeError(f'missing num_wide')

def set_static_case(cls, is_sort1, isubcase,
                    data_code, func, args):
    # static (SOL 101 / SOL 144) ignores SORT2
    is_sort1 = True
    data_code['sort_method'] = 1
    if 'sort_bits' in data_code and len(data_code['sort_bits']) >= 2:
        data_code['sort_bits'] = [data_code['sort_bits'][0], 0, *data_code['sort_bits'][2:]]
    data_code['sort_code'] = 0
    data_code['lsdvmns'] = [0] # TODO: ???
    data_code['data_names'] = []
    data_code['load_set'] = 1
    data_code['analysis_code'] = 1
    data_code['approach_code'] = set_approach_code(data_code['analysis_code'],
                                                   data_code['device_code'])
    times = [None]
    _check_num_wide(data_code)
    obj = func(cls, data_code, is_sort1, isubcase,
               *args, times)
    obj.is_built = True
    obj.get_stats()
    return obj


def set_modal_case(cls, is_sort1: bool, isubcase: int, data_code,
                   func, args,
                   modes: np.ndarray,
                   eigns: np.ndarray,
                   cycles: np.ndarray):
    data_code['name'] = 'mode'
    data_code['data_names'] = ['modes', 'eigns', 'mode_cycles']
    data_code['load_set'] = 1
    #data_code['lsdvmns'] = [0] # TODO: ???
    data_code['analysis_code'] = 2 # modal
    data_code['approach_code'] = set_approach_code(data_code['analysis_code'],
                                                   data_code['device_code'])

    _check_num_wide(data_code)
    obj = func(cls, data_code, is_sort1, isubcase,
               *args, modes)
    obj.modes = modes
    obj.eigns = eigns

    obj.mode_cycles = cycles
    obj.cycles = cycles
    obj.is_built = True
    obj.get_stats()
    return obj


def set_buckling_case(cls, is_sort1, isubcase, data_code,
                      func, args, modes, eigns, cycles):
    data_code['name'] = 'mode'
    data_code['data_names'] = ['modes', 'eigns', 'mode_cycles', 'freqs']
    data_code['load_set'] = 1
    #data_code['lsdvmns'] = [0] # TODO: ???
    data_code['analysis_code'] = 5 # buckling - TODO: verify this
    data_code['approach_code'] = set_approach_code(data_code['analysis_code'],
                                                   data_code['device_code'])

    _check_num_wide(data_code)
    obj = func(cls, data_code, is_sort1, isubcase,
               *args, modes)
    obj.modes = modes
    obj.eigns = eigns
    obj.freqs = eigns

    obj.mode_cycles = cycles
    obj.cycles = cycles
    obj.is_built = True
    obj.get_stats()
    return obj


def set_transient_case(cls, is_sort1: bool, isubcase: int,
                       data_code, func, args, times: np.ndarray):
    data_code['lsdvmns'] = [0] # TODO: ???
    data_code['name'] = 'dt'
    data_code['data_names'] = ['dt']
    data_code['load_set'] = 1
    data_code['analysis_code'] = 6
    data_code['approach_code'] = set_approach_code(data_code['analysis_code'],
                                                   data_code['device_code'])

    _check_num_wide(data_code)
    obj = func(cls, data_code, is_sort1, isubcase,
               *args, times)
    obj.times = times
    obj.dts = times
    obj.is_built = True
    obj.get_stats()
    return obj

def set_post_buckling_case(cls, is_sort1, isubcase,
                           data_code, func, args,
                           modes, eigrs, eigis):
    data_code['lsdvmns'] = [0] # TODO: ???
    data_code['name'] = 'mode'
    data_code['data_names'] = ['modes', 'eigrs', 'eigis']
    data_code['load_set'] = 1
    data_code['analysis_code'] = 8
    data_code['approach_code'] = set_approach_code(data_code['analysis_code'],
                                                   data_code['device_code'])

    _check_num_wide(data_code)
    obj = func(cls, data_code, is_sort1, isubcase,
               *args, modes)
    obj.dts = modes
    obj.modes = modes
    obj.eigrs = eigrs
    obj.eigis = eigis
    obj.is_built = True
    obj.get_stats()
    return obj

def set_freq_case(cls, is_sort1, isubcase,
                  data_code, func, args, freqs):
    #data_code['lsdvmns'] = [0] # TODO: ???
    #data_code['data_names'] = ['dt']
    #data_code['load_set'] = 1
    data_code['load_set'] = 1
    data_code['analysis_code'] = 5
    data_code['approach_code'] = set_approach_code(data_code['analysis_code'],
                                                   data_code['device_code'])
    _check_num_wide(data_code)

    data_code['data_names'] = ['freq']
    data_code['name'] = 'FREQ'
    obj = func(cls, data_code, is_sort1, isubcase,
               *args, freqs)
    obj.freqs = freqs
    obj.is_built = True
    obj.get_stats()
    return obj

def set_complex_modes_case(cls, is_sort1, isubcase,
                           data_code, func, args,
                           modes: np.ndarray,
                           eigrs: np.ndarray,
                           eigis: np.ndarray) -> None:
    #data_code['lsdvmns'] = [0] # TODO: ???
    #data_code['data_names'] = ['dt']
    #data_code['load_set'] = 1

    data_code['load_set'] = 1
    data_code['analysis_code'] = 9  # complex eigenvalues
    data_code['approach_code'] = set_approach_code(data_code['analysis_code'],
                                                   data_code['device_code'])
    _check_num_wide(data_code)

    data_code['data_names'] = ['modes', 'eigrs', 'eigis']
    data_code['name'] = 'mode'
    obj = func(cls, data_code, is_sort1, isubcase,
               *args, modes)
    obj.modes = modes
    obj.eigrs = eigrs
    obj.eigis = eigis
    obj.is_built = True
    obj.get_stats()
    return obj

def set_element_case(cls, data_code, is_sort1: bool, isubcase: int,
                     element: np.ndarray, data: np.ndarray, times: np.ndarray):
    """
    CBAR
    CROD, CONROD, CTUBE
    CELAS1-4, CDAMP1-4
    CSHEAR
    """
    assert element.ndim == 1, element.shape
    ntimes = data.shape[0]
    nnodes = data.shape[1]
    dt = times[0]
    obj = cls(data_code, is_sort1, isubcase, dt)
    obj.element = element
    obj.data = data

    obj.ntimes = ntimes
    obj.ntotal = nnodes
    obj.nelements = nnodes
    obj._times = times
    return obj

def set_element_node_xxb_case(cls, data_code, is_sort1, isubcase,
                              element_node, xxb, data, times):
    """CBEAM"""
    assert element_node.ndim == 2, element_node.shape
    ntimes = data.shape[0]
    nelement_nnodes = data.shape[1]
    dt = times[0]
    obj = cls(data_code, is_sort1, isubcase, dt)
    obj.nnodes = 11
    obj.element = element_node[:, 0]
    obj.xxb = xxb
    obj.element_node = element_node
    obj.data = data

    assert element_node.shape == (nelement_nnodes, 2)

    obj.ntimes = ntimes
    obj.ntotal = nelement_nnodes
    obj.nelements = nelement_nnodes
    obj._times = times
    return obj

def update_stress_force_time_word(obj) -> None:
    if obj.analysis_code == 1:
        name = 'lsdvmn'
        obj._times = np.full(1, np.nan, dtype=obj.data.dtype)
        obj.nonlinear_factor = obj._times[0]
    else:
        try:
            name = obj.analysis_method
        except AttributeError as error:
            msg = str(obj.get_stats())
            msg += obj.object_stats()
            raise RuntimeError(msg) from error

        #print(f'\n{self.class_name}: name = {name}')
        #_analysis_code_fmt
    #if self.analysis_code == 5:
        #name = 'freq'
    #elif self.analysis_code == 6:
        #name = 'dt'
    #elif self.analysis_code == 10:
        #name = 'dt'
    #else:
        #raise NotImplementedError(self.data_code)

    names = name + 's'
    obj.data_code['name'] = name
    obj.data_code['data_names'][0] = name
    #print(self.element_ids)
    del obj.element_id, obj.element_ids
    #print('timesA =', self._times)
    old_times = None
    if 1:
        old_times = obj._times
        setattr(obj, names, obj._times)
        #print('timesB =', self._times)

    if obj.analysis_code == 1:
        assert len(obj._times) == 1, obj.data.shape
    elif len(obj._times) > 1:
        class_name = obj.__class__.__name__
        #assert obj._times.min() != obj._times.max(), f'{class_name}: old_times={old_times} -> times={obj._times}; data.shape={obj.data.shape}\n{obj.code_information()}'
    #print(obj.object_attributes())

def slice_eids_by_index(
        element: np.ndarray,
        eids: np.ndarray,
        assume_exists: bool=True,
        ) -> tuple[np.ndarray, int]:
    eids = np.asarray(eids)
    eids.sort()
    if not assume_exists:
        eids = np.intersect1d(element, eids)
    assert len(element) == len(np.unique(element))
    ieid = np.searchsorted(element, eids)
    neid2 = len(ieid)
    assert len(ieid) > 0, ieid
    return eids, ieid, neid2
