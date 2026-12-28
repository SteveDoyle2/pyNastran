#pylint disable=C0103,C0301
import copy
from typing import BinaryIO, Optional, TextIO
import numpy as np

from pyNastran.utils.numpy_utils import integer_types
from pyNastran.op2.result_objects.op2_objects import BaseElement
from pyNastran.op2.result_objects.utils_pandas import build_dataframe_transient_header, build_pandas_transient_elements
from pyNastran.f06.f06_formatting import (
    write_float_13e, write_floats_13e, _eigenvalue_header)
from pyNastran.op2.result_objects.op2_objects import get_times_dtype, get_sort_element_sizes, set_as_sort1
from pyNastran.op2.result_objects.element_table_object import RealElementTableArray
from pyNastran.op2.tables.oes_stressStrain.real.oes_objects import (
    slice_eids_by_index, set_static_case, set_transient_case)
from pyNastran.op2.op2_interface.sort_bits import SortBits
from pyNastran.op2.op2_interface.write_utils import view_ints_as_fdtype
from pyNastran.op2.tables.oef_forces.oef_force_objects import (
    ForceObject, write_op2_rows, strings_as_fdtype, oef_data_code)


# element_name -> (element_type, default 8-char OP2 EL-TYPE string, num_wide)
_THERMAL_1D_ELEMENT_MAP: dict[str, tuple[int, str, int]] = {
    'CROD': (1, 'ROD', 9),
    'CBEAM': (2, 'BEAM', 9),
    'CTUBE': (3, 'TUBE', 9),
    'CONROD': (10, 'CONROD', 9),
    'CBAR': (34, 'BAR', 9),
    'CBAR-34': (34, 'BAR', 9),
    'CBEND': (69, 'BEND', 9),
}
_THERMAL_2D_3D_ELEMENT_MAP: dict[str, tuple[int, str, int]] = {
    'CQUAD4': (33, 'QUAD4', 9),
    'CTRIAX6': (53, 'TRIAX6', 9),
    'CQUAD8': (64, 'QUAD8', 9),
    'CTRIA3': (74, 'TRIA3', 9),
    'CTRIA6': (75, 'TRIA6', 9),
    'CTETRA': (39, 'TETRA', 10),
    'CHEXA': (67, 'HEXA', 10),
    'CPENTA': (68, 'PENTA', 10),
    'CPYRAM': (255, 'PYRAM', 10),
}
_THERMAL_CHBDY_ELEMENT_MAP: dict[str, tuple[int, str, int]] = {
    'CHBDYE': (107, '', 8),
    'CHBDYG': (108, '', 8),
    'CHBDYP': (109, '', 8),
}


def _set_thermal_data_code(table_name: str, element_name: str,
                           element_map: dict[str, tuple[int, str, int]],
                           is_sort1: bool, is_random: bool, is_msc: bool,
                           random_code: int, title: str, subtitle: str,
                           label: str) -> tuple[dict, str]:
    if element_name not in element_map:
        raise ValueError(f'element_name={element_name!r} not in {sorted(element_map)}')
    element_type, default_etype_str, num_wide = element_map[element_name]
    data_code = oef_data_code(
        table_name,
        is_sort1=is_sort1, is_random=is_random,
        random_code=random_code,
        title=title, subtitle=subtitle, label=label,
        is_msc=is_msc)
    data_code['thermal'] = 1
    data_code['sort_code'] = 0 if is_sort1 else 2
    data_code['sort_bits'] = SortBits.add_from_sort_code(
        data_code['sort_code'], is_table_1=is_sort1)
    data_code['loadIDs'] = [1]
    data_code['data_names'] = []
    data_code['element_name'] = element_name
    data_code['element_type'] = element_type
    data_code['num_wide'] = num_wide
    return data_code, default_etype_str


def _set_thermal_element_case(cls, data_code: dict, is_sort1: bool, isubcase: int,
                              element: np.ndarray, data: np.ndarray,
                              element_data_type: Optional[np.ndarray],
                              default_etype_str: str,
                              etype_attr: str,
                              times: np.ndarray):
    element = np.asarray(element)
    data = np.asarray(data)
    assert element.ndim == 1, element.shape
    ntimes, nelements = data.shape[:2]
    assert len(element) == nelements, (len(element), data.shape)
    dt = times[0]
    obj = cls(data_code, is_sort1, isubcase, dt)
    obj.element = element
    obj.data = data
    obj.ntimes = ntimes
    obj.nelements = nelements
    obj.ntotal = nelements
    obj._times = np.asarray(times)
    if element_data_type is None:
        etypes = np.full(nelements, default_etype_str, dtype='|U8')
    else:
        etypes = np.asarray(element_data_type, dtype='|U8')
        assert etypes.shape == (nelements,), etypes.shape
    setattr(obj, etype_attr, etypes)
    if not is_sort1:
        set_as_sort1(obj)
    return obj


def _write_thermal_table_3(self, op2_file: BinaryIO, op2_ascii: TextIO,
                           new_result: bool, itable: int, itime: int,
                           size: int=4,
                           sort2_id: Optional[int]=None) -> None:
    """
    Writes the table 3 record of a thermal OEF object (ForceObject._write_table_3)

    Notes
    -----
    The element type comes from data_code because RealChbdyHeatFluxArray
    overwrites ``element_type`` with an array of element type names.
    """
    ForceObject._write_table_3(self, op2_file, op2_ascii, new_result, itable, itime,
                               size=size, element_type=self.data_code['element_type'],
                               sort2_id=sort2_id)


def _write_thermal_op2(obj, op2_file: BinaryIO, op2_ascii: TextIO,
                       itable: int, new_result: bool, date,
                       etypes: np.ndarray, nzed: int,
                       endian: bytes=b'>', size: int=4) -> int:
    """
    Writes a thermal flux table:
      [eid_device, etype (8 characters; 2 words), data..., zed (nzed int words)]

    Parameters
    ----------
    etypes : (nelements,) str np.ndarray
        the element type names (e.g., 'HEXA'); blank if unknown
    nzed : int
        the number of trailing zero int words (1 for 3D elements)
    """
    nelements = len(obj.element)
    def get_rows(itime: int, fdtype: np.dtype, eid_device_words: np.ndarray) -> np.ndarray:
        etype_words = strings_as_fdtype(etypes, 8, fdtype, size)
        columns = [eid_device_words, etype_words,
                   obj.data[itime, :, :].astype(fdtype, copy=False)]
        if nzed:
            columns.append(np.zeros((nelements, nzed), dtype=fdtype))  # 0 is 0 for int/float
        return np.column_stack(columns)
    return write_op2_rows(obj, op2_file, op2_ascii, itable, new_result, date,
                          get_rows, endian=endian, size=size)


class Real1DHeatFluxArray(BaseElement):
    """1-ROD, 2-BEAM, 3-TUBE, 10-CONROD, 34-BAR, 69-BEND"""
    def __init__(self, data_code, is_sort1, isubcase, dt):
        self.element_type = None
        self.element_name = None
        BaseElement.__init__(self, data_code, isubcase)
        #self.code = [self.format_code, self.sort_code, self.s_code]

        #self.ntimes = 0  # or frequency/mode
        #self.ntotal = 0
        self.nelements = 0  # result specific
        self.itotal = 0
        self.ielement = 0

    @classmethod
    def add_static_case(cls, table_name: str, element_name: str,
                        element, data, isubcase: int,
                        element_data_type=None,
                        is_sort1: bool=True, is_random: bool=False,
                        is_msc: bool=True, random_code: int=0,
                        title: str='', subtitle: str='', label: str=''):
        data_code, default_etype = _set_thermal_data_code(
            table_name, element_name, _THERMAL_1D_ELEMENT_MAP,
            is_sort1, is_random, is_msc, random_code, title, subtitle, label)
        return set_static_case(
            cls, is_sort1, isubcase, data_code, _set_thermal_element_case,
            (element, data, element_data_type, default_etype, 'element_data_type'))

    @classmethod
    def add_transient_case(cls, table_name: str, element_name: str,
                           element, data, isubcase: int, times,
                           element_data_type=None,
                           is_sort1: bool=True, is_random: bool=False,
                           is_msc: bool=True, random_code: int=0,
                           title: str='', subtitle: str='', label: str=''):
        times = np.asarray(times)
        data_code, default_etype = _set_thermal_data_code(
            table_name, element_name, _THERMAL_1D_ELEMENT_MAP,
            is_sort1, is_random, is_msc, random_code, title, subtitle, label)
        data_code['nonlinear_factor'] = times[0]
        data_code['analysis_method'] = 'time'
        return set_transient_case(
            cls, is_sort1, isubcase, data_code, _set_thermal_element_case,
            (element, data, element_data_type, default_etype, 'element_data_type'),
            times)

    @property
    def nnodes_per_element(self) -> int:
        return 1

    def finalize(self) -> None:
        """it's required that the object be in SORT1"""
        set_as_sort1(self)

    def slice_by_element_id(self, eids: np.ndarray, assume_exists: bool=False, inplace: bool=False):
        eids, ieid, neid2 = slice_eids_by_index(self.element, eids, assume_exists)
        obj = self if inplace else copy.deepcopy(self)
        obj.element = obj.element[ieid]
        obj.data = obj.data[:, ieid, :]
        obj.nelements = len(ieid)
        return obj

    @property
    def is_real(self) -> bool:
        """is the result real?"""
        return True

    @property
    def is_complex(self) -> bool:
        """is the result complex?"""
        return False

    def _reset_indices(self) -> None:
        self.itotal = 0
        self.ielement = 0

    @property
    def headers(self) -> list[str]:
        headers = [
            'xgrad', 'ygrad', 'zgrad', 'xflux', 'yflux', 'zflux'
        ]
        return headers

    def build(self):
        """sizes the vectorized attributes of the Real1DHeatFluxArray"""
        #print('ntimes=%s nelements=%s ntotal=%s' % (self.ntimes, self.nelements, self.ntotal))
        if self.is_built:
            return

        assert self.ntimes > 0, 'ntimes=%s' % self.ntimes
        assert self.nelements > 0, 'nelements=%s' % self.nelements
        assert self.ntotal > 0, 'ntotal=%s' % self.ntotal
        #self.names = []
        self.nelements //= self.ntimes
        self.itime = 0
        self.ielement = 0
        self.itotal = 0

        ntimes, nelements, ntotal = get_sort_element_sizes(self, debug=False)
        self.ntimes = ntimes
        self.nelements = nelements
        self.ntotal = ntotal

        #print("ntimes=%s nelements=%s ntotal=%s" % (self.ntimes, self.nelements, self.ntotal))
        dtype, idtype, fdtype = get_times_dtype(self.nonlinear_factor, self.size, self.analysis_fmt)
        self._times = np.zeros(self.ntimes, dtype=self.analysis_fmt)
        self.element = np.zeros(self.nelements, dtype=idtype)
        self.element_data_type = np.empty(self.nelements, dtype='|U8')

        #[xgrad, ygrad, zgrad, xflux, yflux, zflux]
        self.data = np.zeros((self.ntimes, self.nelements, 6), dtype=fdtype)

    def build_dataframe(self):
        """creates a pandas dataframe"""
        import pandas as pd
        headers = self.get_headers()
        assert 0 not in self.element
        if self.nonlinear_factor not in (None, np.nan):
            #LoadStep                  1.0
            #ElementID Item
            #14        xgrad  0.000000e+00
            #          ygrad  1.401298e-45
            #          zgrad  1.401298e-45
            #          xflux -0.000000e+00
            #          yflux  1.401298e-45
            #          zflux  1.401298e-45
            #15        xgrad -2.842171e-14
            column_names, column_values = build_dataframe_transient_header(self)
            data_frame = build_pandas_transient_elements(
                self, column_values, column_names,
                headers, self.element, self.data)
        else:
            #    ElementID     xgrad         ygrad  ...     xflux         yflux         zflux
            # 0          1  3.670189  1.401298e-45  ... -2.202113  1.401298e-45  1.401298e-45
            # 1          2  2.427845  1.401298e-45  ... -1.456707  1.401298e-45  1.401298e-45
            # 2          3  0.282165  1.401298e-45  ... -0.169299  1.401298e-45  1.401298e-45
            # 3          4  0.276702  1.401298e-45  ... -0.166021  1.401298e-45  1.401298e-45
            # 4          5 -0.059711  1.401298e-45  ...  0.035827  1.401298e-45  1.401298e-45
            # 5          6 -0.156313  1.401298e-45  ...  0.093788  1.401298e-45  1.401298e-45
            # 6          7 -0.042596  1.401298e-45  ...  0.025558  1.401298e-45  1.401298e-45
            # 7          8 -2.334058  1.401298e-45  ...  1.400435  1.401298e-45  1.401298e-45
            # 8          9 -3.946891  1.401298e-45  ...  2.368135  1.401298e-45  1.401298e-45
            data = {
                'ElementID': self.element,
            }
            df1 = pd.DataFrame(data)
            df2 = pd.DataFrame(self.data[0])
            df2.columns = headers
            data_frame = df1.join(df2)
        self.data_frame = data_frame

    def __eq__(self, table):  # pragma: no cover
        self._eq_header(table)
        assert self.is_sort1 == table.is_sort1
        if not np.array_equal(self.element, table.element):
            assert self.element.shape == table.element.shape, 'element shape=%s table.shape=%s' % (self.element.shape, table.element.shape)
            msg = 'table_name=%r class_name=%s\n' % (self.table_name, self.__class__.__name__)
            msg += '%s\n' % str(self.code_information())
            msg += 'Eid, EType\n'
            for (eid, etype, eid2, etype2) in zip(self.element, self.element_data_type,
                                                  table.element, table.element_data_type):
                msg += '(%s, %s), (%s, %s)\n' % (eid, etype, eid2, etype2)
            print(msg)
            raise ValueError(msg)
        if not np.array_equal(self.data, table.data):
            msg = 'table_name=%r class_name=%s\n' % (self.table_name, self.__class__.__name__)
            msg += '%s\n' % str(self.code_information())
            i = 0
            for itime in range(self.ntimes):
                for ie, e in enumerate(self.element):
                    eid = e
                    t1 = self.data[itime, ie, :]
                    t2 = table.data[itime, ie, :]
                    (xgrad1, ygrad1, zgrad1, xflux1, yflux1, zflux1) = t1
                    (xgrad2, ygrad2, zgrad2, xflux2, yflux2, zflux2) = t2

                    if not np.array_equal(t1, t2):
                        msg += (
                            '%s   (%s, %s, %s, %s, %s, %s)\n'
                            '     (%s, %s, %s, %s, %s, %s)\n' % (
                                eid,
                                xgrad1, ygrad1, zgrad1, xflux1, yflux1, zflux1,
                                xgrad2, ygrad2, zgrad2, xflux2, yflux2, zflux2,
                            ))
                        i += 1
                        if i > 10:
                            print(msg)
                            raise ValueError(msg)
                #print(msg)
                if i > 0:
                    raise ValueError(msg)
        return True

    def add_sort1(self, dt, eid, etype, xgrad, ygrad, zgrad, xflux, yflux, zflux):
        """unvectorized method for adding SORT1 transient data"""
        assert self.sort_method == 1, self
        assert isinstance(eid, integer_types) and eid > 0, 'dt=%s eid=%s' % (dt, eid)
        self._times[self.itime] = dt
        self.element[self.ielement] = eid
        if isinstance(etype, bytes):
            etype = etype.decode('latin1').strip()
        self.element_data_type[self.ielement] = etype
        self.data[self.itime, self.ielement, :] = [xgrad, ygrad, zgrad, xflux, yflux, zflux]
        self.ielement += 1

    def add_sort2(self, dt, eid, etype, xgrad, ygrad, zgrad, xflux, yflux, zflux):
        """unvectorized method for adding SORT2 transient data"""
        assert self.is_sort2, self
        assert isinstance(eid, integer_types) and eid > 0, 'dt=%s eid=%s' % (dt, eid)
        itime, ielement = self.itotal, self.itime
        self._times[itime] = dt
        self.element[ielement] = eid
        if isinstance(etype, bytes):
            etype = etype.decode('latin1').strip()
        self.element_data_type[ielement] = etype
        self.data[itime, ielement, :] = [xgrad, ygrad, zgrad, xflux, yflux, zflux]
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
        #ntotal = self.ntotal

        msg = []
        if self.nonlinear_factor not in (None, np.nan):  # transient
            msg.append('  type=%s ntimes=%i nelements=%i\n'
                       % (self.__class__.__name__, ntimes, nelements))
            ntimes_word = 'ntimes'
        else:
            msg.append('  type=%s nelements=%i\n'
                       % (self.__class__.__name__, nelements))
            ntimes_word = '1'
        headers = self.get_headers()
        n = len(headers)
        msg.append('  data: [%s, nelements, %i] where %i=[%s]\n' % (
            ntimes_word, n, n, str(', '.join(headers))))
        msg.append(f'  data.shape = {self.data.shape}\n')
        #msg.append('  element type: %s\n' % self.element_type)
        #msg.append('  element name: %s\n  ' % self.element_name)
        msg += self.get_data_code()
        return msg

    def write_f06(self, f06_file, header=None, page_stamp='PAGE %s',
                  page_num: int=1, is_mag_phase: bool=False, is_sort1: bool=True):
        if header is None:
            header = []
        msg_temp = [
            '                   F I N I T E   E L E M E N T   T E M P E R A T U R E   G R A D I E N T S   A N D   F L U X E S  \n'
            ' \n'
            '    ELEMENT-ID   EL-TYPE        X-GRADIENT       Y-GRADIENT       Z-GRADIENT        X-FLUX           Y-FLUX           Z-FLUX\n'
            #'            10    ROD         -1.889713E+02                                       3.779427E+04'
        ]
        ntimes = self.data.shape[0]

        eids = self.element
        etype = self.element_data_type
        for itime in range(ntimes):
            dt = self._times[itime]  # TODO: rename this...
            header = _eigenvalue_header(self, header, itime, ntimes, dt)
            f06_file.write(''.join(header + msg_temp))

            xgrad = self.data[itime, :, 0]
            #ygrad = self.data[itime, :, 1]
            #zgrad = self.data[itime, :, 2]
            xflux = self.data[itime, :, 1]
            #yflux = self.data[itime, :, 4]
            #zflux = self.data[itime, :, 5]

            for (eid, etypei, xgradi, xfluxi) in zip(eids, etype, xgrad, xflux):
                (sxgradi, sxfluxi) = write_floats_13e([xgradi, xfluxi])

                # TODO: hopa is probably the wrong type
                f06_file.write(' %8i  %8s %-13s %-13s %-13s %s\n' % (
                    eid, etypei, sxgradi, '', '', sxfluxi))
            f06_file.write(page_stamp % page_num)
            page_num += 1
        return page_num - 1

    _write_table_3 = _write_thermal_table_3

    def write_op2(self, op2_file: BinaryIO, op2_ascii: TextIO,
                  itable: int, new_result: bool,
                  date, is_mag_phase: bool=False, endian: bytes=b'>',
                  size: int=4) -> int:
        """writes an OP2: [eid_device, etype, xgrad, ygrad, zgrad, xflux, yflux, zflux, (zed)]"""
        nzed = self.num_wide - 9  # 9: 1D/2D; 10: 3D (trailing zed)
        assert nzed in (0, 1), self.num_wide
        return _write_thermal_op2(self, op2_file, op2_ascii, itable, new_result, date,
                                  self.element_data_type, nzed, endian=endian, size=size)


class RealHeatFlux_2D_3DArray(RealElementTableArray):
    def __init__(self, data_code, is_sort1, isubcase, dt):
        RealElementTableArray.__init__(self, data_code, is_sort1, isubcase, dt)

    @classmethod
    def add_static_case(cls, table_name: str, element_name: str,
                        element, data, isubcase: int,
                        element_data_type=None,
                        is_sort1: bool=True, is_random: bool=False,
                        is_msc: bool=True, random_code: int=0,
                        title: str='', subtitle: str='', label: str=''):
        data_code, default_etype = _set_thermal_data_code(
            table_name, element_name, _THERMAL_2D_3D_ELEMENT_MAP,
            is_sort1, is_random, is_msc, random_code, title, subtitle, label)
        return set_static_case(
            cls, is_sort1, isubcase, data_code, _set_thermal_element_case,
            (element, data, element_data_type, default_etype, 'element_data_type'))

    @classmethod
    def add_transient_case(cls, table_name: str, element_name: str,
                           element, data, isubcase: int, times,
                           element_data_type=None,
                           is_sort1: bool=True, is_random: bool=False,
                           is_msc: bool=True, random_code: int=0,
                           title: str='', subtitle: str='', label: str=''):
        times = np.asarray(times)
        data_code, default_etype = _set_thermal_data_code(
            table_name, element_name, _THERMAL_2D_3D_ELEMENT_MAP,
            is_sort1, is_random, is_msc, random_code, title, subtitle, label)
        data_code['nonlinear_factor'] = times[0]
        data_code['analysis_method'] = 'time'
        return set_transient_case(
            cls, is_sort1, isubcase, data_code, _set_thermal_element_case,
            (element, data, element_data_type, default_etype, 'element_data_type'),
            times)

    def build_dataframe(self):
        """creates a pandas dataframe"""
        import pandas as pd
        headers = self.get_headers()

        #nelements = self.element.shape[0]# // 2
        if self.nonlinear_factor not in (None, np.nan):
            #Time            0.0           10.0
            #ElementID Item
            #1         grad1   0.0 -1.734723e-18
            #          grad2   0.0 -1.301043e-18
            #          grad3   0.0  1.951564e-18
            #          flux1  -0.0  3.538836e-16
            #          flux2  -0.0  2.654127e-16
            #          flux3  -0.0 -3.981190e-16
            column_names, column_values = build_dataframe_transient_header(self)
            data_frame = build_pandas_transient_elements(
                self, column_values, column_names,
                headers, self.element, self.data)
        else:
            data = {
                'ElementID': self.element,
            }
            df1 = pd.DataFrame(data)
            df2 = pd.DataFrame(self.data[0])
            df2.columns = headers
            data_frame = df1.join(df2)
        #print(self.data_frame)
        self.data_frame = data_frame

    def write_f06(self, f06_file, header=None, page_stamp='PAGE %s',
                  page_num: int=1, is_mag_phase: bool=False, is_sort1: bool=True):
        if header is None:
            header = []
        words = [
            '                   F I N I T E   E L E M E N T   T E M P E R A T U R E   G R A D I E N T S   A N D   F L U X E S  \n \n',
            '    ELEMENT-ID   EL-TYPE        X-GRADIENT       Y-GRADIENT       Z-GRADIENT        X-FLUX           Y-FLUX           Z-FLUX\n']
                 #' \n',
                 #'      POINT ID.   TYPE          T1             T2             T3             R1             R2             R3\n']
        #words += self.get_table_marker()
        if self.nonlinear_factor not in (None, np.nan):
            return self._write_f06_transient_block(words, header, page_stamp, page_num, f06_file,
                                                   is_mag_phase=is_mag_phase, is_sort1=is_sort1)
        return self._write_f06_block(words, header, page_stamp, page_num, f06_file,
                                     is_mag_phase=is_mag_phase, is_sort1=is_sort1)

    @property
    def headers(self) -> list[str]:
        return ['grad1', 'grad2', 'grad3', 'flux1', 'flux2', 'flux3']

    _write_table_3 = _write_thermal_table_3

    def write_op2(self, op2_file: BinaryIO, op2_ascii: TextIO,
                  itable: int, new_result: bool,
                  date, is_mag_phase: bool=False, endian: bytes=b'>',
                  size: int=4) -> int:
        """writes an OP2: [eid_device, etype, xgrad, ygrad, zgrad, xflux, yflux, zflux, (zed)]"""
        nzed = self.num_wide - 9  # 9: 1D/2D; 10: 3D (trailing zed)
        assert nzed in (0, 1), self.num_wide
        return _write_thermal_op2(self, op2_file, op2_ascii, itable, new_result, date,
                                  self.element_data_type, nzed, endian=endian, size=size)


class RealConvHeatFluxArray(BaseElement):  # 107-CHBDYE 108-CHBDYG 109-CHBDYP
    def __init__(self, data_code, is_sort1, isubcase, dt):
        self.element_type = None
        self.element_name = None
        BaseElement.__init__(self, data_code, isubcase)
        #self.code = [self.format_code, self.sort_code, self.s_code]

        #self.ntimes = 0  # or frequency/mode
        #self.ntotal = 0
        self.nelements = 0  # result specific
        self.ielement = 0
        self.itotal = 0

        if not is_sort1:
            raise NotImplementedError('SORT2')

    @property
    def is_real(self) -> bool:
        """is the result real?"""
        return True

    @property
    def is_complex(self) -> bool:
        """is the result complex?"""
        return False

    def _reset_indices(self) -> None:
        self.itotal = 0
        self.ielement = 0

    @property
    def headers(self) -> list[str]:
        headers = [
            'free_conv', 'free_conv_k',
        ]
        return headers

    def build(self):
        """sizes the vectorized attributes of the RealConvHeatFluxArray"""
        #print('ntimes=%s nelements=%s ntotal=%s' % (self.ntimes, self.nelements, self.ntotal))
        assert self.ntimes > 0, 'ntimes=%s' % self.ntimes
        assert self.nelements > 0, 'nelements=%s' % self.nelements
        assert self.ntotal > 0, 'ntotal=%s' % self.ntotal
        #self.names = []
        self.nelements //= self.ntimes
        self.itime = 0
        self.ielement = 0
        self.itotal = 0
        #self.ntimes = 0
        #self.nelements = 0

        #print("ntimes=%s nelements=%s ntotal=%s" % (self.ntimes, self.nelements, self.ntotal))
        dtype, idtype, fdtype = get_times_dtype(self.nonlinear_factor, self.size, self.analysis_fmt)
        self._times = np.zeros(self.ntimes, dtype=self.analysis_fmt)
        self.element_node = np.zeros((self.nelements, 2), dtype=idtype)

        #[free_conv, free_conv_k]
        self.data = np.zeros((self.ntimes, self.ntotal, 2), dtype=fdtype)

    def slice_by_element_id(self, eids: np.ndarray,
                            assume_exists: bool=False, inplace: bool=False):
        #print(self.element_node)
        #[[1 0]
        # [2 0]
        # [3 0]
        # [4 0]
        # [5 0]
        # [6 0]]
        element = self.element_node[:, 0]
        eids, ieid, neid2 = slice_eids_by_index(element, eids, assume_exists)
        obj = self if inplace else copy.deepcopy(self)
        obj.element_node = obj.element_node[ieid, :]
        obj.data = obj.data[:, ieid, :]
        obj.nelements = len(ieid)
        return obj

    def build_dataframe(self):
        """creates a pandas dataframe"""
        import pandas as pd
        # TODO: fix me
        headers = self.get_headers()
        #assert 0 not in self.element
        element_node = [
            self.element_node[:, 0],
            self.element_node[:, 1],
        ]
        if self.nonlinear_factor not in (None, np.nan):
            column_names, column_values = build_dataframe_transient_header(self)
            # data_frame = build_pandas_transient_elements(
            #     self, column_values, column_names,
            #     headers, self.element, self.data)
            # print(data_frame)
            raise RuntimeError('replace pd.Panel')
            data_frame = pd.Panel(self.data, items=column_values,
                                  major_axis=element_node,
                                  minor_axis=headers).to_frame()
            data_frame.columns.names = column_names
        else:
            # >=25.0
            #Static            free_conv  free_conv_k
            #ElementID NodeID
            #1         0       -0.166667         10.0
            #2         0       -0.166667         10.0
            #3         0       -0.166667         10.0
            #4         0       -0.166667         10.0
            #5         0       -0.166667         10.0
            #6         0       -0.166667         10.0
            # <v24.2
            #Static                              0
            #ElementID Node Item
            #1         0    free_conv    -0.166667
            #               free_conv_k  10.000000
            #2         0    free_conv    -0.166667
            #               free_conv_k  10.000000
            index = pd.MultiIndex.from_arrays(self.element_node.T, names=['ElementID', 'NodeID'])
            data_frame = pd.DataFrame(self.data[0], columns=headers, index=index)
            data_frame.columns.names = ['Static']
        self.data_frame = data_frame

    def __eq__(self, table):  # pragma: no cover
        self._eq_header(table)
        assert self.is_sort1 == table.is_sort1
        if not np.array_equal(self.data, table.data):
            msg = 'table_name=%r class_name=%s\n' % (self.table_name, self.__class__.__name__)
            msg += '%s\n' % str(self.code_information())
            i = 0
            eids = self.element_node[:, 0]
            for itime in range(self.ntimes):
                for ie, e in enumerate(eids):
                    eid = e
                    t1 = self.data[itime, ie, :]
                    t2 = table.data[itime, ie, :]
                    (free_conv1, free_conv_k1) = t1
                    (free_conv2, free_conv_k2) = t2

                    if not np.array_equal(t1, t2):
                        msg += (
                            '%s   (%s, %s) (%s, %s)\n' % (
                                eid,
                                free_conv1, free_conv_k1,
                                free_conv2, free_conv_k2,
                            ))
                        i += 1
                        if i > 10:
                            print(msg)
                            raise ValueError(msg)
                #print(msg)
                if i > 0:
                    raise ValueError(msg)
        return True

    def add_sort1(self, dt, eid, cntl_node, free_conv, free_conv_k):
        """unvectorized method for adding SORT1 transient data"""
        assert self.sort_method == 1, self
        assert isinstance(eid, integer_types) and eid > 0, 'dt=%s eid=%s' % (dt, eid)
        self._times[self.itime] = dt
        self.element_node[self.ielement, :] = [eid, cntl_node]
        self.data[self.itime, self.ielement, :] = [free_conv, free_conv_k]
        self.ielement += 1

    def get_stats(self, short: bool=False) -> list[str]:
        if not self.is_built:
            return [
                f'<{self.__class__.__name__}>; table_name={self.table_name!r}\n',
                f'  ntimes: {self.ntimes:d}\n',
                f'  ntotal: {self.ntotal:d}\n',
            ]

        nelements = self.nelements
        ntimes = self.ntimes
        #ntotal = self.ntotal

        msg = []
        if self.nonlinear_factor not in (None, np.nan):  # transient
            msg.append('  type=%s ntimes=%i nelements=%i\n'
                       % (self.__class__.__name__, ntimes, nelements))
            ntimes_word = 'ntimes'
        else:
            msg.append('  type=%s nelements=%i\n'
                       % (self.__class__.__name__, nelements))
            ntimes_word = '1'
        headers = self.get_headers()
        n = len(headers)
        msg.append('  data: [%s, nelements, %i] where %i=[%s]\n' % (
            ntimes_word, n, n, str(', '.join(headers))))
        msg.append(f'  data.shape = {self.data.shape}\n')
        msg.append('  element type: %s\n' % self.element_type)
        msg.append('  element name: %s\n' % self.element_name)
        msg += self.get_data_code()
        return msg

    def write_f06(self, f06_file, header=None, page_stamp='PAGE %s',
                  page_num: int=1, is_mag_phase: bool=False, is_sort1: bool=True):
        if header is None:
            header = []
        msg_temp = [
            #'                   F I N I T E   E L E M E N T   T E M P E R A T U R E   G R A D I E N T S   A N D   F L U X E S  '
            #' '
            #'    ELEMENT-ID   EL-TYPE        X-GRADIENT       Y-GRADIENT       Z-GRADIENT        X-FLUX           Y-FLUX           Z-FLUX'
            #'             1    QUAD4       -8.372393E-01     1.776357E-15                      8.372393E-01    -1.776357E-15'
            '                                RealConvHeatFluxArray\n'
            '               ELEMENT-ID      FREE-CONVECTION   CONTROL-NODE   FREE-CONVECTION-K\n'
        ]
        ntimes = self.data.shape[0]

        eids = self.element_node[:, 0]
        nids = self.element_node[:, 1]
        for itime in range(ntimes):
            dt = self._times[itime]  # TODO: rename this...
            header = _eigenvalue_header(self, header, itime, ntimes, dt)
            f06_file.write(''.join(header + msg_temp))

            # [free_conv, free_conv_k]
            free_conv = self.data[itime, :, 0]
            free_conv_k = self.data[itime, :, 1]

            for (eid, nid, free_convi, free_conv_ki) in zip(eids, nids, free_conv, free_conv_k):
                f06_file.write(' %8i  %-13s %-13s %s\n' % (
                    eid,
                    write_float_13e(free_convi),
                    nid,
                    write_float_13e(free_conv_ki)
                ))
            f06_file.write(page_stamp % page_num)
            page_num += 1
        return page_num - 1

    _write_table_3 = _write_thermal_table_3

    def write_op2(self, op2_file: BinaryIO, op2_ascii: TextIO,
                  itable: int, new_result: bool,
                  date, is_mag_phase: bool=False, endian: bytes=b'>',
                  size: int=4) -> int:
        """writes an OP2: [eid_device, free_conv, cntl_node, free_conv_k]"""
        assert self.num_wide == 4, self.num_wide
        nids = self.element_node[:, 1]
        def get_rows(itime: int, fdtype: np.dtype, eid_device_words: np.ndarray) -> np.ndarray:
            datai = self.data[itime, :, :].astype(fdtype, copy=False)
            nid_words = view_ints_as_fdtype(nids, fdtype, size)
            return np.column_stack([eid_device_words, datai[:, 0], nid_words, datai[:, 1]])
        return write_op2_rows(self, op2_file, op2_ascii, itable, new_result, date,
                              get_rows, endian=endian, size=size,
                              eids=self.element_node[:, 0])


class RealChbdyHeatFluxArray(BaseElement):  # 107-CHBDYE 108-CHBDYG 109-CHBDYP
    def __init__(self, data_code, is_sort1, isubcase, dt):
        self.element_type = None
        self.element_name = None
        BaseElement.__init__(self, data_code, isubcase)
        #self.code = [self.format_code, self.sort_code, self.s_code]

        #self.ntimes = 0  # or frequency/mode
        #self.ntotal = 0
        self.nelements = 0  # result specific
        self.ielement = 0
        self.itotal = 0

    @classmethod
    def add_static_case(cls, table_name: str, element_name: str,
                        element, data, isubcase: int,
                        element_data_type=None,
                        is_sort1: bool=True, is_random: bool=False,
                        is_msc: bool=True, random_code: int=0,
                        title: str='', subtitle: str='', label: str=''):
        data_code, default_etype = _set_thermal_data_code(
            table_name, element_name, _THERMAL_CHBDY_ELEMENT_MAP,
            is_sort1, is_random, is_msc, random_code, title, subtitle, label)
        return set_static_case(
            cls, is_sort1, isubcase, data_code, _set_thermal_element_case,
            (element, data, element_data_type, default_etype, 'element_type'))

    @classmethod
    def add_transient_case(cls, table_name: str, element_name: str,
                           element, data, isubcase: int, times,
                           element_data_type=None,
                           is_sort1: bool=True, is_random: bool=False,
                           is_msc: bool=True, random_code: int=0,
                           title: str='', subtitle: str='', label: str=''):
        times = np.asarray(times)
        data_code, default_etype = _set_thermal_data_code(
            table_name, element_name, _THERMAL_CHBDY_ELEMENT_MAP,
            is_sort1, is_random, is_msc, random_code, title, subtitle, label)
        data_code['nonlinear_factor'] = times[0]
        data_code['analysis_method'] = 'time'
        return set_transient_case(
            cls, is_sort1, isubcase, data_code, _set_thermal_element_case,
            (element, data, element_data_type, default_etype, 'element_type'),
            times)

    def finalize(self) -> None:
        """it's required that the object be in SORT1"""
        set_as_sort1(self)

    def slice_by_element_id(self, eids: np.ndarray, assume_exists: bool=False, inplace: bool=False):
        eids, ieid, neid2 = slice_eids_by_index(self.element, eids, assume_exists)
        obj = self if inplace else copy.deepcopy(self)
        obj.element = obj.element[ieid]
        obj.data = obj.data[:, ieid, :]
        obj.nelements = len(ieid)
        return obj

    @property
    def is_real(self) -> bool:
        """is the result real?"""
        return True

    @property
    def is_complex(self) -> bool:
        """is the result complex?"""
        return False

    @property
    def nnodes_per_element(self) -> int:
        return 1

    def _reset_indices(self) -> None:
        self.itotal = 0
        self.ielement = 0

    @property
    def headers(self) -> list[str]:
        headers = [
            'fapplied', 'free_conv', 'force_conv', 'frad', 'ftotal',
        ]
        return headers

    def build(self):
        """sizes the vectorized attributes of the RealChbdyHeatFluxArray"""
        #print('ntimes=%s nelements=%s ntotal=%s' % (self.ntimes, self.nelements, self.ntotal))
        if self.is_built:
            return

        assert self.ntimes > 0, 'ntimes=%s' % self.ntimes
        assert self.nelements > 0, 'nelements=%s' % self.nelements
        assert self.ntotal > 0, 'ntotal=%s' % self.ntotal
        #self.names = []
        self.nelements //= self.ntimes
        self.itime = 0
        self.ielement = 0
        self.itotal = 0
        #self.ntimes = 0
        #self.nelements = 0

        ntimes, nelements, ntotal = get_sort_element_sizes(self, debug=False)
        self.ntimes = ntimes
        self.nelements = nelements
        self.ntotal = ntotal

        #print("ntimes=%s nelements=%s ntotal=%s" % (self.ntimes, self.nelements, self.ntotal))
        dtype, idtype, fdtype = get_times_dtype(self.nonlinear_factor, self.size, self.analysis_fmt)
        self._times = np.zeros(self.ntimes, dtype=self.analysis_fmt)
        self.element = np.zeros(self.nelements, dtype=idtype)
        self.element_type = np.empty(self.nelements, dtype='|U8')

        #[fapplied, free_conv, force_conv, frad, ftotal]
        self.data = np.zeros((self.ntimes, self.nelements, 5), dtype=fdtype)

    def build_dataframe(self):
        """creates a pandas dataframe"""
        import pandas as pd
        headers = self.get_headers()
        assert 0 not in self.element
        if self.nonlinear_factor not in (None, np.nan):
            #Time                 0.0         10.0
            #ElementID Item
            #10        fapplied     0.0    0.000000
            #          free_conv    0.0  499.376068
            #          force_conv   0.0    0.000000
            #          frad         0.0    0.000000
            #          ftotal       0.0  499.376068
            #20        fapplied     0.0    0.000000
            column_names, column_values = build_dataframe_transient_header(self)
            data_frame = build_pandas_transient_elements(
                self, column_values, column_names,
                headers, self.element, self.data)
        else:
            # >=25.0
            #Static     fapplied  free_conv  force_conv  frad  ftotal
            #ElementID
            #1          0.166667  -0.166667         0.0   0.0     0.0
            #2          0.166667  -0.166667         0.0   0.0     0.0
            #3          0.166667  -0.166667         0.0   0.0     0.0
            #4          0.166667  -0.166667         0.0   0.0     0.0
            #5          0.166667  -0.166667         0.0   0.0     0.0
            #6          0.166667  -0.166667         0.0   0.0     0.0
            #
            # <=24.2
            #Static                       0
            #ElementID Item
            #1         fapplied    0.166667
            #          free_conv  -0.166667
            #          force_conv  0.000000
            #          frad        0.000000
            #          ftotal      0.000000
            data_frame = pd.DataFrame(self.data[0], columns=headers, index=self.element)
            data_frame.index.name = 'ElementID'
            data_frame.columns.names = ['Static']
        self.data_frame = data_frame

    def __eq__(self, table):  # pragma: no cover
        self._eq_header(table)
        assert self.is_sort1 == table.is_sort1
        if not np.array_equal(self.data, table.data):
            msg = 'table_name=%r class_name=%s\n' % (self.table_name, self.__class__.__name__)
            # code_information fails: element_type is an array of names (see build)
            msg += f'element_name={self.element_name!r}\n'
            i = 0
            for itime in range(self.ntimes):
                for ie, e in enumerate(self.element):
                    eid = e
                    t1 = self.data[itime, ie, :]
                    t2 = table.data[itime, ie, :]
                    (fapplied1, free_conv1, force_conv1, frad1, ftotal1) = t1
                    (fapplied2, free_conv2, force_conv2, frad2, ftotal2) = t2

                    if not np.array_equal(t1, t2):
                        msg += (
                            '%s   (%s, %s, %s, %s, %s)\n'
                            '     (%s, %s, %s, %s, %s)\n' % (
                                eid,
                                fapplied1, free_conv1, force_conv1, frad1, ftotal1,
                                fapplied2, free_conv2, force_conv2, frad2, ftotal2,
                            ))
                        i += 1
                        if i > 10:
                            print(msg)
                            raise ValueError(msg)
                #print(msg)
                if i > 0:
                    raise ValueError(msg)
        return True

    def add_sort1(self, dt, eid, etype, fapplied, free_conv, force_conv, frad, ftotal):
        """unvectorized method for adding SORT1 transient data"""
        assert self.sort_method == 1, self
        assert isinstance(eid, integer_types) and eid > 0, 'dt=%s eid=%s' % (dt, eid)
        self._times[self.itime] = dt
        self.element[self.ielement] = eid
        if isinstance(etype, bytes):
            etype = etype.decode('latin1').strip()
        self.element_type[self.ielement] = etype
        self.data[self.itime, self.ielement, :] = [fapplied, free_conv, force_conv, frad, ftotal]
        self.ielement += 1

    def add_sort2(self, dt, eid, etype, fapplied, free_conv, force_conv, frad, ftotal):
        """unvectorized method for adding SORT2 transient data"""
        assert self.is_sort2, self
        assert isinstance(eid, integer_types) and eid > 0, 'dt=%s eid=%s' % (dt, eid)
        itime, ielement = self.itotal, self.itime
        self._times[itime] = dt
        self.element[ielement] = eid
        if isinstance(etype, bytes):
            etype = etype.decode('latin1').strip()
        self.element_type[ielement] = etype
        self.data[itime, ielement, :] = [fapplied, free_conv, force_conv, frad, ftotal]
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
        #ntotal = self.ntotal

        msg = []
        if self.nonlinear_factor not in (None, np.nan):  # transient
            msg.append('  type=%s ntimes=%i nelements=%i\n'
                       % (self.__class__.__name__, ntimes, nelements))
            ntimes_word = 'ntimes'
        else:
            msg.append('  type=%s nelements=%i\n'
                       % (self.__class__.__name__, nelements))
            ntimes_word = '1'
        headers = self.get_headers()
        n = len(headers)
        msg.append('  data: [%s, nelements, %i] where %i=[%s]\n' % (ntimes_word, n, n, str(', '.join(headers))))
        msg.append(f'  data.shape = {self.data.shape}\n')
        #msg.append('  element type: %s\n' % self.element_type)
        #msg.append('  element name: %s\n' % self.element_name)
        msg += self.get_data_code()
        return msg

    def write_f06(self, f06_file, header=None, page_stamp: str='PAGE %s', page_num: int=1, is_mag_phase: bool=False, is_sort1: bool=True):
        if header is None:
            header = []

        assert self.is_sort1 == True, self.is_sort1


        msg_temp = [
            '                                H E A T   F L O W   I N T O   H B D Y   E L E M E N T S   (CHBDY)\n'
            ' \n'
            '               ELEMENT-ID      APPLIED-LOAD   FREE-CONVECTION   FORCED-CONVECTION     RADIATION           TOTAL\n'
            #'                       60      0.000000E+00      1.641941E+02      0.000000E+00      0.000000E+00      1.641941E+02'
        ]

        #(elem_name, msg_temp) = self.get_f06_header(is_mag_phase=is_mag_phase, is_sort1=is_sort1)
        #(ntimes, ntotal, two) = self.data.shape
        ntimes = self.data.shape[0]

        eids = self.element
        for itime in range(ntimes):
            dt = self._times[itime]  # TODO: rename this...
            header = _eigenvalue_header(self, header, itime, ntimes, dt)
            f06_file.write(''.join(header + msg_temp))

            # [fapplied, free_conv, force_conv, frad, ftotal]
            fapplied = self.data[itime, :, 0]
            free_conv = self.data[itime, :, 1]
            force_conv = self.data[itime, :, 2]
            frad = self.data[itime, :, 3]
            ftotal = self.data[itime, :, 4]

            for (eid, fappliedi, free_convi, force_convi, fradi, ftotali) in zip(
                    eids, fapplied, free_conv, force_conv, frad, ftotal):
                #vals2 = write_floats_13e(
                    #[fappliedi, free_convi, force_convi, fradi, ftotali])
                #[sfapplied, sfree_conv, sforce_conv, sfrad, sftotal] = vals2

                f06_file.write('                 %8i     %13E     %13E     %13E     %13E     %13E\n' % (
                    eid, fappliedi, free_convi, force_convi, fradi, ftotali))
            f06_file.write(page_stamp % page_num)
            page_num += 1
        return page_num - 1

    _write_table_3 = _write_thermal_table_3

    def write_op2(self, op2_file: BinaryIO, op2_ascii: TextIO,
                  itable: int, new_result: bool,
                  date, is_mag_phase: bool=False, endian: bytes=b'>',
                  size: int=4) -> int:
        """writes an OP2: [eid_device, etype, fapplied, free_conv, force_conv, frad, ftotal]"""
        assert self.num_wide == 8, self.num_wide
        # self.element_type is an array of names (blank for a vectorized read)
        return _write_thermal_op2(self, op2_file, op2_ascii, itable, new_result, date,
                                  self.element_type, 0, endian=endian, size=size)


class RealHeatFluxVUShellArray(BaseElement):
    def __init__(self, data_code, is_sort1, isubcase, dt):
        self.nonlinear_factor = np.nan
        self.table_name = None
        self.approach_code = None
        self.analysis_code = None
        BaseElement.__init__(self, data_code, isubcase, apply_data_code=True)  # no double inheritance
        unused_sort1 = self.is_sort1
        #self.dt = dt
        #self.code = [self.format_code, self.sort_code, self.s_code]

        #self.ntimes = 0  # or frequency/mode
        self.ntotal = 0
        self.nelements = 0  # result specific

    def finalize(self) -> None:
        """it's required that the object be in SORT1"""
        set_as_sort1(self)

    def slice_by_element_id(self, eids: np.ndarray, assume_exists: bool=False, inplace: bool=False):
        eids, ieid, neid2 = slice_eids_by_index(self.element, eids, assume_exists)
        obj = self if inplace else copy.deepcopy(self)
        obj.element = obj.element[ieid]
        obj.data = obj.data[:, ieid, :]
        obj.nelements = len(ieid)
        return obj

    @property
    def is_real(self) -> bool:
        """is the result real?"""
        return True

    @property
    def is_complex(self) -> bool:
        """is the result complex?"""
        return False

    def data_type(self) -> str:
        return 'float64' if self.size == 8 else 'float32'

    def get_stats(self, short: bool=False) -> list[str]:
        if not self.is_built:
            return [
                f'<{self.__class__.__name__}>; table_name={self.table_name!r}\n',
                f'  ntimes: {self.ntimes:d}\n',
                f'  ntotal: {self.ntotal:d}\n',
            ]
        #ngrids = len(self.gridTypes)
        msg = []

        unused_ntimesi, ntotal = self.data.shape[:2]
        ntimes = len(self._times)
        nelements = self.element.shape[0]

        nmajor = self.ntimes
        nminor = self.ntotal
        if self.is_sort1:
            assert nmajor == ntimes, 'ntimes=%s expected=%s' % (nmajor, ntimes)
            assert nminor == ntotal, 'ntotal=%s expected=%s' % (nminor, nelements)
        else:
            assert nmajor == nelements, 'nelements=%s expected=%s' % (nmajor, nelements)
            assert nminor == ntotal, 'ntotal=%s expected=%s' % (nminor, ntimes)

        msg.append('  isubcase = %s\n' % self.isubcase)
        if self.nonlinear_factor not in (None, np.nan):  # transient
            msg.append('  type=%s ntimes=%s nelements=%s\n'
                       % (self.__class__.__name__, ntimes, nelements))
        else:
            msg.append('  type=%s nelements=%s\n'
                       % (self.__class__.__name__, nelements))
        headers = ', '.join(self._get_headers())
        #msg.append('  data: [%s] shape=%s dtype=%s\n'
                   #% (headers, [int(i) for i in self.data.shape], self.data.dtype))
        msg.append('  data: [%s] shape=%s dtype=%s\n'
                   % (headers,
                      [int(i) for i in self.data.shape], self.data.dtype))
        msg += self.get_data_code()
        return msg

    @property
    def headers(self):
        return ['xgrad', 'ygrad', 'zgrad', 'xflux', 'yflux', 'zflux']

    def _reset_indices(self) -> None:
        self.itotal = 0
        self.ielement = 0

    def build(self):
        """sizes the vectorized attributes of the ElementTableArray"""
        #print('nelements=%s ntimes=%s sort1?=%s ntotal=%s -> _nelements=%s' % (
            #self.nelements, self.ntimes, self.is_sort1,
            #self.ntotal, self.nelements))

        self.nelements //= self.ntimes
        self.itime = 0
        self.itotal = 0

        if self.is_sort1:
            ntimes = self.ntimes
            nelements = self.ntotal
            nx = ntimes
            ny = self.ntotal
            #print("ntimes=%s nelements=%s" % (ntimes, nelements))
        if self.is_sort2:
            #unused_ntotal = self.ntotal
            nelements = self.ntimes
            ntimes = self.ntotal
            nx = nelements
            ny = ntimes
            #print("ntotal=%s nelements=%s ntimes=%s" % (ntotal, nelements, ntimes))

        self._times = np.zeros(ntimes, dtype=self._times_dtype)
        #self.types = array(self.nelements, dtype='|S1')

        self.element = np.zeros(nelements, dtype='int32')
        self.element_parent_coord_icord = np.zeros((nelements, 4), dtype='int32')
        #self.element_data_type = empty(nelements, dtype='|U8')

        #[xgrad, ygrad, zgrad, xflux, yflux, zflux]
        self.data = np.zeros((nx, ny, 6), self.data_type())

    def __eq__(self, table):  # pragma: no cover
        assert self.is_sort1 == table.is_sort1
        is_nan = (self.nonlinear_factor is not None and
                  np.isnan(self.nonlinear_factor) and
                  np.isnan(table.nonlinear_factor))
        if not is_nan:
            assert self.nonlinear_factor == table.nonlinear_factor
        assert self.ntotal == table.ntotal
        assert self.table_name == table.table_name, 'table_name=%r table.table_name=%r' % (self.table_name, table.table_name)
        assert self.approach_code == table.approach_code
        if not is_nan:
            assert np.array_equal(self._times, table._times), 'ename=%s-%s times=%s table.times=%s' % (
                self.element_name, self.element_type, self._times, table._times)

        if not np.array_equal(self.element, table.element):
            assert self.element.shape == table.element.shape, 'shape=%s table.shape=%s' % (self.element.shape, table.element.shape)
            msg = 'table_name=%r class_name=%s\n' % (self.table_name, self.__class__.__name__)
            msg += '%s\n' % str(self.code_information())
            msg += 'eid:'
            for (eid, eid2) in zip(self.element, table.element):
                msg += '%s, %s\n' % (eid, eid2)
            print(msg)
            raise ValueError(msg)

        if not np.array_equal(self.element_parent_coord_icord, table.element_parent_coord_icord):
            assert self.element_parent_coord_icord.shape == table.element_parent_coord_icord.shape, 'shape=%s table.shape=%s' % (self.element.shape, table.element.shape)
            msg = 'table_name=%r class_name=%s\n' % (self.table_name, self.__class__.__name__)
            msg += '%s\n' % str(self.code_information())
            msg += 'element_parent_coord_icord:'
            for (epci1, epci2) in zip(self.element_parent_coord_icord, table.element_parent_coord_icord):
                msg += '%s, %s\n' % (epci1, epci2)
            print(msg)
            raise ValueError(msg)

        if not np.array_equal(self.data, table.data):
            msg = 'table_name=%r class_name=%s\n' % (self.table_name, self.__class__.__name__)
            msg += '%s\n' % str(self.code_information())
            ntimes = self.data.shape[0]

            i = 0
            if self.is_sort1:
                for itime in range(ntimes):
                    for ieid, eid in enumerate(self.element):
                        t1 = self.data[itime, ieid, :]
                        t2 = table.data[itime, ieid, :]
                        (tx1, ty1, tz1, rx1, ry1, rz1) = t1
                        (tx2, ty2, tz2, rx2, ry2, rz2) = t2
                        if not np.allclose(t1, t2):
                        #if not np.array_equal(t1, t2):
                            msg += '%s\n  (%s, %s, %s, %s, %s, %s)\n  (%s, %s, %s, %s, %s, %s)\n' % (
                                eid,
                                tx1, ty1, tz1, rx1, ry1, rz1,
                                tx2, ty2, tz2, rx2, ry2, rz2)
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

    def add_sort1(self, dt, eid, parent, coord, unused_icord, unused_theta,
                  xgrad, ygrad, zgrad, xflux, yflux, zflux):
        """unvectorized method for adding SORT1 transient data"""
        assert self.sort_method == 1, self
        assert isinstance(eid, integer_types) and eid > 0, 'dt=%s eid=%s' % (dt, eid)
        # itotal - the node number
        # itime - the time/frequency step

        # the times/freqs
        self._times[self.itime] = dt
        self.element[self.itotal] = eid
        #print(eid, parent, coord, icord)
        # icord is a string?
        self.element_parent_coord_icord[self.itotal] = [eid, parent, coord, 0]
        #self.element_data_type[self.itotal] = etype
        self.data[self.itime, self.itotal, :] = [xgrad, ygrad, zgrad, xflux, yflux, zflux]
        self.itotal += 1

    #def write_f06(self, f06_file, header=None, page_stamp='PAGE %s',
                  #page_num: int=1, is_mag_phase: bool=False, is_sort1: bool=True):
        #pass
