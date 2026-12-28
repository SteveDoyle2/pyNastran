from itertools import cycle
import numpy as np

from pyNastran.utils.numpy_utils import integer_types
from pyNastran.op2.result_objects.op2_objects import get_times_dtype
from pyNastran.op2.result_objects.utils_pandas import (
    build_dataframe_transient_header, build_pandas_transient_element_node)
from pyNastran.op2.tables.oes_stressStrain.real.oes_objects import (
    OES_Object, StressObject, StrainObject)
from pyNastran.op2.tables.oes_stressStrain.random.random_writer import (
    bytes_word, words_dtype, write_random_rows)
from pyNastran.op2.op2_interface.write_utils import view_ints_as_fdtype
from pyNastran.f06.f06_formatting import write_floats_13e, _eigenvalue_header


HYPERELASTIC_2D_MAP = {
    # element_type: (nnodes, f06_name, shape_header)
    139: (4, 'QUAD4FD', 'Q U A D R I L A T E R A L'),
    162: (1, 'TRIA3FD', 'T R I A N G L E'),
    164: (9, 'QUADFD', 'Q U A D R I L A T E R A L'),
    167: (3, 'TRIAFD', 'T R I A N G L E'),
    168: (1, 'TRIAX3FD', 'A X I S Y M M E T R I C   T R I A N G L E'),
    169: (3, 'TRIAXFD', 'A X I S Y M M E T R I C   T R I A N G L E'),
    170: (4, 'QUADX4FD', 'A X I S Y M M E T R I C   Q U A D R I L A T E R A L'),
    171: (9, 'QUADXFD', 'A X I S Y M M E T R I C   Q U A D R I L A T E R A L'),
}

HYPERELASTIC_NL_2D_MAP = {
    # element_type: (nnodes, f06_name, shape_header)
    201: (4, 'QUAD4FD', 'Q U A D R I L A T E R A L'),
    211: (3, 'TRIAFD', 'T R I A N G L E'),
    213: (3, 'TRIAXFD', 'A X I S Y M M E T R I C   T R I A N G L E'),
    214: (4, 'QUADX4FD', 'A X I S Y M M E T R I C   Q U A D R I L A T E R A L'),
    217: (3, 'TRIA3FD', 'T R I A N G L E'),
    219: (4, 'QUADFD', 'Q U A D R I L A T E R A L'),
    222: (3, 'TRIAX3FD', 'A X I S Y M M E T R I C   T R I A N G L E'),
    223: (4, 'QUADXFD', 'A X I S Y M M E T R I C   Q U A D R I L A T E R A L'),
}

HYPERELASTIC_SOLID_MAP = {
    # element_type: (nnodes, f06_name, shape_header)
    160: (6, 'PENTA6FD', 'P E N T A H E D R O N'),
    161: (1, 'TETRA4FD', 'T E T R A H E D R O N'),
    163: (27, 'HEXAFD', 'H E X A H E D R O N'),
    165: (21, 'PENTAFD', 'P E N T A H E D R O N'),
    166: (5, 'TETRAFD', 'T E T R A H E D R O N'),
}


class HyperelasticQuadArray(OES_Object):
    def __init__(self, data_code, is_sort1, isubcase, dt):
        OES_Object.__init__(self, data_code, isubcase, apply_data_code=True)
        #self.code = [self.format_code, self.sort_code, self.s_code]

        #self.ntimes = 0  # or frequency/mode
        #self.ntotal = 0
        self.ielement = 0
        self.nelements = 0  # result specific
        self.nnodes = None

        if is_sort1:
            pass
            #if dt is not None:
                #self._add = self._add_sort1
                #self._add_new_eid = self._add_new_eid_sort1
                #self._add_new_node = self._add_new_node_sort1
        else:
            raise NotImplementedError('SORT2')

    def is_real(self) -> bool:
        return True

    def is_complex(self) -> bool:
        return False

    def _reset_indices(self) -> None:
        self.itotal = 0
        self.ielement = 0

    #def is_bilinear(self):
        #if self.element_type in [33, 74]:  # CQUAD4, CTRIA3
            #return False
        #elif self.element_type in [144, 64, 82, 70, 75]:  # CQUAD4
            #return True
        #else:
            #raise NotImplementedError(f'name={self.element_name} type={self.element_type}')

    @property
    def nnodes_per_element(self) -> int:
        return HYPERELASTIC_2D_MAP[self.element_type][0]

    def build(self):
        """sizes the vectorized attributes of the HyperelasticQuadArray"""
        assert self.ntimes > 0, 'ntimes=%s' % self.ntimes
        assert self.nelements > 0, 'nelements=%s' % self.nelements
        assert self.ntotal > 0, 'ntotal=%s' % self.ntotal

        if self.element_type not in HYPERELASTIC_2D_MAP:
            raise NotImplementedError('name=%r type=%s' % (self.element_name, self.element_type))

        self.nelements //= self.ntimes
        self.itime = 0
        self.ielement = 0
        self.itotal = 0

        dtype, idtype, fdtype = get_times_dtype(self.nonlinear_factor, self.size, self.analysis_fmt)
        self._times = np.zeros(self.ntimes, dtype=self.analysis_fmt)
        self.element_node = np.zeros((self.ntotal, 2), dtype=idtype)

        #[oxx, oyy, txy, angle, majorp, minorp]
        self.data = np.zeros((self.ntimes, self.ntotal, 6), dtype=fdtype)
        assert self.is_stress or self.is_strain, self.code_information()

    def build_dataframe(self):
        """creates a pandas dataframe"""
        import pandas as pd
        headers = self.headers

        node = pd.Series(data=self.element_node[:, 1])
        node.replace(to_replace=0, value='CEN', inplace=True)

        if self.nonlinear_factor not in (None, np.nan):
            column_names, column_values = build_dataframe_transient_header(self)
            element_node = [
                self.element_node[:, 0],
                node,
            ]
            names = ['ElementID', 'NodeID', 'Item']
            data_frame = build_pandas_transient_element_node(
                self, column_values, column_names,
                headers, element_node, self.data,
                from_tuples=False, from_array=True,
                names=names)
        else:
            data = {
                'ElementID': self.element_node[:, 0],
                'NodeID': node,
            }
            for i, key in enumerate(headers):
                data[key] = self.data[0, :, i]
            data_frame = pd.DataFrame(data).set_index(['ElementID', 'NodeID'])
        self.data_frame = data_frame

    def __eq__(self, table):  # pragma: no cover
        assert self.is_sort1 == table.is_sort1
        self._eq_header(table)
        if not np.array_equal(self.data, table.data):
            msg = 'table_name=%r class_name=%s\n' % (self.table_name, self.__class__.__name__)
            msg += '%s\n' % str(self.code_information())
            i = 0
            for itime in range(self.ntimes):
                for ie, e in enumerate(self.element_node):
                    (eid, nid) = e
                    t1 = self.data[itime, ie, :]
                    t2 = table.data[itime, ie, :]
                    if not np.array_equal(t1, t2):
                        msg += f'({eid}, {nid})    {tuple(t1)}  {tuple(t2)}\n'
                        i += 1
                        if i > 10:
                            print(msg)
                            raise ValueError(msg)
                if i > 0:
                    raise ValueError(msg)
        return True

    #def _add_new_eid(self, dt, eid, node_id, fiber_dist, oxx, oyy, txy, angle, majorP, minorP, ovm):
        #self._add_new_eid_sort1(dt, eid, node_id, fiber_dist, oxx, oyy, txy, angle, majorP, minorP, ovm)

    def _add_new_eid_sort1(self, dt, eid, eype, node_id, oxx, oyy, txy, angle, major, minor):
        assert isinstance(eid, integer_types), eid
        assert isinstance(node_id, integer_types), node_id
        self._times[self.itime] = dt
        #assert self.itotal == 0, oxx
        self.element_node[self.itotal, :] = [eid, node_id]
        self.data[self.itime, self.itotal, :] = [oxx, oyy, txy, angle, major, minor]
        self.itotal += 1
        self.ielement += 1

    #def _add_new_node(self, dt, eid, node_id, fiber_dist, oxx, oyy, txy, angle, majorP, minorP, ovm):
        #assert isinstance(node_id, integer_types), node_id
        #self._add_sort1(dt, eid, node_id, fiber_dist, oxx, oyy, txy, angle, majorP, minorP, ovm)

    #def _add(self, dt, eid, node_id, fiber_dist, oxx, oyy, txy, angle, majorP, minorP, ovm):
        #assert isinstance(node_id, integer_types), node_id
        #self._add_sort1(dt, eid, node_id, fiber_dist, oxx, oyy, txy, angle, majorP, minorP, ovm)

    #def _add_new_node_sort1(self, dt, eid, node_id, fiber_dist, oxx, oyy, txy, angle, majorP, minorP, ovm):
        #self._add_sort1(dt, eid, node_id, fiber_dist, oxx, oyy, txy, angle, majorP, minorP, ovm)

    def _add_sort1(self, dt, eid, etype, node_id, oxx, oyy, txy, angle, major, minor):
        assert eid is not None, eid
        assert isinstance(node_id, integer_types), node_id
        self.element_node[self.itotal, :] = [eid, node_id]
        self.data[self.itime, self.itotal, :] = [oxx, oyy, txy, angle, major, minor]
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
        nnodes = self.nnodes_per_element
        ntotal = self.ntotal
        nlayers = 1
        nelements = self.ntotal // nnodes

        msg = []
        if self.nonlinear_factor not in (None, np.nan):  # transient
            msgi = '  type=%s ntimes=%i nelements=%i nnodes_per_element=%i nlayers=%i ntotal=%i\n' % (
                self.__class__.__name__, ntimes, nelements, nnodes, nlayers, ntotal)
            ntimes_word = 'ntimes'
        else:
            msgi = '  type=%s nelements=%i nnodes_per_element=%i nlayers=%i ntotal=%i\n' % (
                self.__class__.__name__, nelements, nnodes, nlayers, ntotal)
            ntimes_word = '1'
        msg.append(msgi)
        headers = self.get_headers()
        n = len(headers)
        msg.append('  data: [%s, ntotal, %i] where %i=[%s]\n' % (ntimes_word, n, n,
                                                                 str(', '.join(headers))))
        msg.append(f'  element_node.shape = {self.element_node.shape}\n')
        msg.append(f'  data.shape={self.data.shape}\n')
        msg.append(f'  element type: {self.element_name}-{self.element_type}\n')
        msg.append('  s_code: %s\n' % self.s_code)
        msg += self.get_data_code()
        return msg

    def get_element_index(self, eids):
        # elements are always sorted; nodes are not
        itot = np.searchsorted(eids, self.element_node[:, 0])  #[0]
        return itot

    def eid_to_element_node_index(self, eids):
        ind = np.ravel([np.searchsorted(self.element_node[:, 0] == eid) for eid in eids])
        #ind = np.searchsorted(eids, self.element)
        #ind = ind.reshape(ind.size)
        #ind.sort()
        return ind

    def write_f06(self, f06_file, header=None, page_stamp='PAGE %s',
                  page_num: int=1, is_mag_phase: bool=False, is_sort1: bool=True):
        if header is None:
            header = []
        #msg, nnodes, cen = _get_plate_msg(self)

        if self.element_type in HYPERELASTIC_2D_MAP:
            nnodes, etype_name, shape_hdr = HYPERELASTIC_2D_MAP[self.element_type]
        else:  # pragma: no cover
            raise NotImplementedError(self.code_information())

        if self.is_stress:
            msg = [f'           S T R E S S E S   I N   H Y P E R E L A S T I C   {shape_hdr}   E L E M E N T S  ( {etype_name} )\n',
                   '  ELEMENT     GRID/    POINT       ---------CAUCHY STRESSES--------             PRINCIPAL STRESSES (ZERO SHEAR)\n',
                   '     ID       GAUSS      ID      NORMAL-X       NORMAL-Y      SHEAR-XY       ANGLE         MAJOR           MINOR\n', ]
        else:  # pragma: no cover
            raise NotImplementedError(self.code_information())

        ntimes = self.data.shape[0]
        eids = self.element_node[:, 0]
        nids = self.element_node[:, 1]
        for itime in range(ntimes):
            dt = self._times[itime]
            header = _eigenvalue_header(self, header, itime, ntimes, dt)
            f06_file.write(''.join(header + msg))

            #[oxx, oyy, txy, angle, majorp, minorp]
            oxx = self.data[itime, :, 0]
            oyy = self.data[itime, :, 1]
            txy = self.data[itime, :, 2]
            angle = self.data[itime, :, 3]
            majors = self.data[itime, :, 4]
            minors = self.data[itime, :, 5]

            for (i, eid, nid, oxxi, oyyi, txyi, anglei, major, minor) in zip(
                 cycle(range(1, nnodes + 1)), eids, nids, oxx, oyy, txy, angle, majors, minors):
                [oxxi, oyyi, txyi, major, minor] = write_floats_13e(
                    [oxxi, oyyi, txyi, major, minor])

                if i == 1:
                    gauss = 'GAUS'  # TODO: update
                    f06_file.write(
                        '0%8i %8s  %8i  %13s  %13s  %13s  %13s  %13s  %13s\n' % (
                            eid, gauss, nid, oxxi, oyyi, txyi, anglei, major, minor))
                else:
                    f06_file.write(
                        ' %8s %8s  %8i  %13s  %13s  %13s  %13s  %13s  %13s\n' % (
                            '', '', nid, oxxi, oyyi, txyi, anglei, major, minor))

            f06_file.write(page_stamp % page_num)
            page_num += 1
        return page_num - 1

    #def get_nnodes_bilinear(self):
        #is_bilinear = False
        #if self.element_type == 74:
            #nnodes = 3
        #elif self.element_type == 33:
            #nnodes = 4
        #elif self.element_type == 144:
            #nnodes = 4
            #is_bilinear = True
        #elif self.element_type == 82:  # CQUADR
            #nnodes = 4
            #is_bilinear = True
        #elif self.element_type == 64:  # CQUAD8
            #nnodes = 4
            #is_bilinear = True
        #elif self.element_type == 75:  # CTRIA6
            #nnodes = 3
            #is_bilinear = True
        #elif self.element_type == 70:  # CTRIAR
            #nnodes = 3
            #is_bilinear = True
        #else:
            #raise NotImplementedError(f'name={self.element_name} type={self.element_type}')
        #return nnodes, is_bilinear

    def write_op2(self, op2_file, op2_ascii, itable: int, new_result: bool, date,
                  is_mag_phase: bool=False, endian: str='>',
                  size: int=4) -> int:
        """
        writes an OP2: one record per element of
        [eid_device, 'GAUS', (grid, oxx, oyy, txy, angle, major, minor) * 4]
        """
        nnodes = self.nnodes_per_element
        ntimes, nrows, ncol = self.data.shape
        assert nrows % nnodes == 0, (nrows, nnodes)
        nelements = nrows // nnodes
        eids = self.element_node[::nnodes, 0]
        nids = self.element_node[:, 1].reshape(nelements, nnodes)
        fdtype = words_dtype(size)
        values = np.empty((ntimes, nelements, 1 + nnodes * (1 + ncol)), dtype=fdtype)
        values[:, :, 0] = bytes_word(b'GAUS', size)
        data = self.data.reshape(ntimes, nelements, nnodes, ncol)
        for inode in range(nnodes):
            col = 1 + inode * (1 + ncol)
            values[:, :, col] = view_ints_as_fdtype(
                np.ascontiguousarray(nids[:, inode]), fdtype, size)
            values[:, :, col + 1:col + 1 + ncol] = data[:, :, inode, :]
        return write_random_rows(self, op2_file, op2_ascii, itable, new_result, date,
                                 eids, values, size=size)


class HyperelasticQuadStressArray(HyperelasticQuadArray, StressObject):
    def __init__(self, data_code, is_sort1, isubcase, dt):
        HyperelasticQuadArray.__init__(self, data_code, is_sort1, isubcase, dt)
        StressObject.__init__(self, data_code, isubcase)

    @property
    def headers(self) -> list[str]:
        return ['oxx', 'oyy', 'txy', 'angle', 'majorp', 'minorp']


class HyperelasticQuadStrainArray(HyperelasticQuadArray, StrainObject):
    def __init__(self, data_code, is_sort1, isubcase, dt):
        HyperelasticQuadArray.__init__(self, data_code, is_sort1, isubcase, dt)
        StrainObject.__init__(self, data_code, isubcase)

    @property
    def headers(self) -> list[str]:
        return ['exx', 'eyy', 'exy', 'angle', 'majorp', 'minorp']


class HyperelasticNonlinear2DStressArray(StressObject):
    """
    OESNLXR 2D hyperelastic plane-strain / axisymmetric nonlinear stresses and log strains:
      - 201: CQUAD4FD (4 pts)
      - 211: CTRIAFD  (3 pts)
      - 213: CTRIAXFD (3 pts)
      - 214: CQUADX4FD (4 pts)
      - 217: CTRIA3FD (3 pts)
      - 219: CQUADFD  (4 pts)
      - 222: CTRIAX3FD (3 pts)
      - 223: CQUADXFD (4 pts)
    """
    def __init__(self, data_code, is_sort1, isubcase, dt):
        StressObject.__init__(self, data_code, isubcase)
        self.ielement = 0
        self.nelements = 0
        if not is_sort1:
            raise NotImplementedError('SORT2')

    @property
    def is_real(self) -> bool:
        return True

    @property
    def is_complex(self) -> bool:
        return False

    @property
    def nnodes_per_element(self) -> int:
        return HYPERELASTIC_NL_2D_MAP[self.element_type][0]

    @property
    def headers(self) -> list[str]:
        return ['oxx', 'oyy', 'ozz', 'txy', 'pressure', 'vol_strain',
                'exx', 'eyy', 'ezz', 'exy']

    def _reset_indices(self) -> None:
        self.itotal = 0
        self.ielement = 0

    def build(self):
        assert self.ntimes > 0, f'ntimes={self.ntimes}'
        assert self.nelements > 0, f'nelements={self.nelements}'
        assert self.ntotal > 0, f'ntotal={self.ntotal}'
        self.nelements //= self.ntimes
        self.itime = 0
        self.ielement = 0
        self.itotal = 0

        dtype, idtype, fdtype = get_times_dtype(self.nonlinear_factor, self.size, self.analysis_fmt)
        self._times = np.zeros(self.ntimes, dtype=self.analysis_fmt)
        self.element_node = np.zeros((self.ntotal, 2), dtype=idtype)
        self.data = np.zeros((self.ntimes, self.ntotal, 10), dtype=fdtype)

    def build_dataframe(self):
        import pandas as pd
        headers = self.headers
        node = pd.Series(data=self.element_node[:, 1])
        if self.nonlinear_factor not in (None, np.nan):
            column_names, column_values = build_dataframe_transient_header(self)
            element_node = [self.element_node[:, 0], node]
            names = ['ElementID', 'NodeID', 'Item']
            data_frame = build_pandas_transient_element_node(
                self, column_values, column_names,
                headers, element_node, self.data,
                from_tuples=False, from_array=True,
                names=names)
        else:
            data = {'ElementID': self.element_node[:, 0], 'NodeID': node}
            for i, key in enumerate(headers):
                data[key] = self.data[0, :, i]
            data_frame = pd.DataFrame(data).set_index(['ElementID', 'NodeID'])
        self.data_frame = data_frame

    def __eq__(self, table):  # pragma: no cover
        assert self.is_sort1 == table.is_sort1
        self._eq_header(table)
        if not np.array_equal(self.element_node, table.element_node):
            raise ValueError(f'{self.class_name} element_node mismatch')
        if not np.array_equal(self.data, table.data):
            raise ValueError(f'{self.class_name} data mismatch')
        return True

    def _add_new_eid_sort1(self, dt, eid, etype, node_id,
                           oxx, oyy, ozz, txy, pressure, vol_strain,
                           exx, eyy, ezz, exy):
        assert isinstance(eid, integer_types), eid
        assert isinstance(node_id, integer_types), node_id
        self._times[self.itime] = dt
        self.element_node[self.itotal, :] = [eid, node_id]
        self.data[self.itime, self.itotal, :] = [
            oxx, oyy, ozz, txy, pressure, vol_strain, exx, eyy, ezz, exy]
        self.itotal += 1
        self.ielement += 1

    def _add_sort1(self, dt, eid, etype, node_id,
                   oxx, oyy, ozz, txy, pressure, vol_strain,
                   exx, eyy, ezz, exy):
        assert isinstance(node_id, integer_types), node_id
        self.element_node[self.itotal, :] = [eid, node_id]
        self.data[self.itime, self.itotal, :] = [
            oxx, oyy, ozz, txy, pressure, vol_strain, exx, eyy, ezz, exy]
        self.itotal += 1

    def get_stats(self, short: bool=False) -> list[str]:
        if not self.is_built:
            return [
                f'<{self.__class__.__name__}>; table_name={self.table_name!r}\n',
                f'  ntimes: {self.ntimes:d}\n',
                f'  ntotal: {self.ntotal:d}\n',
            ]
        ntimes = self.ntimes
        nnodes = self.nnodes_per_element
        ntotal = self.ntotal
        nelements = ntotal // nnodes
        headers = self.get_headers()
        n = len(headers)
        ntimes_word = 'ntimes' if self.nonlinear_factor not in (None, np.nan) else '1'
        msg = [
            f'  type={self.__class__.__name__} ntimes={ntimes:d} nelements={nelements:d} '
            f'nnodes_per_element={nnodes:d} ntotal={ntotal:d}\n',
            f'  data: [{ntimes_word}, ntotal, {n:d}] where {n:d}=[{", ".join(headers)}]\n',
            f'  element_node.shape = {self.element_node.shape}\n',
            f'  data.shape={self.data.shape}\n',
            f'  element type: {self.element_name}-{self.element_type}\n',
            f'  s_code: {self.s_code}\n',
        ]
        msg += self.get_data_code()
        return msg

    def write_f06(self, f06_file, header=None, page_stamp='PAGE %s',
                  page_num: int=1, is_mag_phase: bool=False, is_sort1: bool=True):
        if header is None:
            header = []
        nnodes, etype_name, shape_hdr = HYPERELASTIC_NL_2D_MAP[self.element_type]
        msg = [
            f' N O N L I N E A R   S T R E S S E S   I N   H Y P E R E L A S T I C   {shape_hdr}   E L E M E N T S  ( {etype_name} )\n \n',
            '    ELEMENT GRID/    POINT                  CAUCHY STRESSES/ LOG STRAINS\n',
            '       ID   GAUSS      ID      NORMAL-X       NORMAL-Y       NORMAL-Z        SHEAR         PRESSURE      VOL. STRAIN\n',
        ]
        ntimes = self.data.shape[0]
        eids = self.element_node[:, 0]
        nids = self.element_node[:, 1]
        for itime in range(ntimes):
            dt = self._times[itime]
            header = _eigenvalue_header(self, header, itime, ntimes, dt)
            f06_file.write(''.join(header + msg))
            for i, eid, nid, row in zip(cycle(range(1, nnodes + 1)), eids, nids, self.data[itime]):
                s_vals = write_floats_13e(row[:6])
                e_vals = write_floats_13e(row[6:])
                if i == 1:
                    f06_file.write('0%8i  GRID %8i  %13s  %13s  %13s  %13s  %13s  %13s\n' % (
                        eid, nid, *s_vals))
                else:
                    f06_file.write(' %8s       %8i  %13s  %13s  %13s  %13s  %13s  %13s\n' % (
                        '', nid, *s_vals))
                f06_file.write(' %24s  %13s  %13s  %13s  %13s\n' % ('', *e_vals))
            f06_file.write(page_stamp % page_num)
            page_num += 1
        return page_num - 1

    def write_op2(self, op2_file, op2_ascii, itable: int, new_result: bool, date,
                  is_mag_phase: bool=False, endian: str='>',
                  size: int=4) -> int:
        nnodes = self.nnodes_per_element
        ntimes, nrows, ncol = self.data.shape
        assert nrows % nnodes == 0, (nrows, nnodes)
        nelements = nrows // nnodes
        eids = self.element_node[::nnodes, 0]
        nids = self.element_node[:, 1].reshape(nelements, nnodes)
        fdtype = words_dtype(size)
        values = np.empty((ntimes, nelements, 1 + nnodes * (1 + ncol)), dtype=fdtype)
        values[:, :, 0] = bytes_word(b'GRID', size)
        data = self.data.reshape(ntimes, nelements, nnodes, ncol)
        for inode in range(nnodes):
            col = 1 + inode * (1 + ncol)
            values[:, :, col] = view_ints_as_fdtype(
                np.ascontiguousarray(nids[:, inode]), fdtype, size)
            values[:, :, col + 1:col + 1 + ncol] = data[:, :, inode, :]
        return write_random_rows(self, op2_file, op2_ascii, itable, new_result, date,
                                 eids, values, size=size)


class HyperelasticSolidStressArray(StressObject):
    """
    OES1X1 3D hyperelastic linear-format Cauchy stresses:
      - 160: CPENTA6FD (6 pts)
      - 161: CTETRA4FD (1 pt)
      - 163: CHEXAFD   (27 pts)
      - 165: CPENTAFD  (21 pts)
      - 166: CTETRAFD  (5 pts)
    """
    def __init__(self, data_code, is_sort1, isubcase, dt):
        StressObject.__init__(self, data_code, isubcase)
        self.ielement = 0
        self.nelements = 0
        if not is_sort1:
            raise NotImplementedError('SORT2')

    @property
    def is_real(self) -> bool:
        return True

    @property
    def is_complex(self) -> bool:
        return False

    @property
    def nnodes_per_element(self) -> int:
        return HYPERELASTIC_SOLID_MAP[self.element_type][0]

    @property
    def headers(self) -> list[str]:
        return ['oxx', 'oyy', 'ozz', 'txy', 'tyz', 'tzx',
                'o1', 'o2', 'o3', 'mean_pressure']

    def _reset_indices(self) -> None:
        self.itotal = 0
        self.ielement = 0

    def build(self):
        assert self.ntimes > 0, f'ntimes={self.ntimes}'
        assert self.nelements > 0, f'nelements={self.nelements}'
        assert self.ntotal > 0, f'ntotal={self.ntotal}'
        self.nelements //= self.ntimes
        self.itime = 0
        self.ielement = 0
        self.itotal = 0

        dtype, idtype, fdtype = get_times_dtype(self.nonlinear_factor, self.size, self.analysis_fmt)
        self._times = np.zeros(self.ntimes, dtype=self.analysis_fmt)
        self.element_node = np.zeros((self.ntotal, 2), dtype=idtype)
        self.data = np.zeros((self.ntimes, self.ntotal, 10), dtype=fdtype)

    def build_dataframe(self):
        import pandas as pd
        headers = self.headers
        node = pd.Series(data=self.element_node[:, 1])
        if self.nonlinear_factor not in (None, np.nan):
            column_names, column_values = build_dataframe_transient_header(self)
            element_node = [self.element_node[:, 0], node]
            names = ['ElementID', 'NodeID', 'Item']
            data_frame = build_pandas_transient_element_node(
                self, column_values, column_names,
                headers, element_node, self.data,
                from_tuples=False, from_array=True,
                names=names)
        else:
            data = {'ElementID': self.element_node[:, 0], 'NodeID': node}
            for i, key in enumerate(headers):
                data[key] = self.data[0, :, i]
            data_frame = pd.DataFrame(data).set_index(['ElementID', 'NodeID'])
        self.data_frame = data_frame

    def __eq__(self, table):  # pragma: no cover
        assert self.is_sort1 == table.is_sort1
        self._eq_header(table)
        if not np.array_equal(self.element_node, table.element_node):
            raise ValueError(f'{self.class_name} element_node mismatch')
        if not np.array_equal(self.data, table.data):
            raise ValueError(f'{self.class_name} data mismatch')
        return True

    def _add_new_eid_sort1(self, dt, eid, etype, node_id,
                           oxx, oyy, ozz, txy, tyz, tzx, o1, o2, o3, mean_pressure):
        assert isinstance(eid, integer_types), eid
        assert isinstance(node_id, integer_types), node_id
        self._times[self.itime] = dt
        self.element_node[self.itotal, :] = [eid, node_id]
        self.data[self.itime, self.itotal, :] = [
            oxx, oyy, ozz, txy, tyz, tzx, o1, o2, o3, mean_pressure]
        self.itotal += 1
        self.ielement += 1

    def _add_sort1(self, dt, eid, etype, node_id,
                   oxx, oyy, ozz, txy, tyz, tzx, o1, o2, o3, mean_pressure):
        assert isinstance(node_id, integer_types), node_id
        self.element_node[self.itotal, :] = [eid, node_id]
        self.data[self.itime, self.itotal, :] = [
            oxx, oyy, ozz, txy, tyz, tzx, o1, o2, o3, mean_pressure]
        self.itotal += 1

    def get_stats(self, short: bool=False) -> list[str]:
        if not self.is_built:
            return [
                f'<{self.__class__.__name__}>; table_name={self.table_name!r}\n',
                f'  ntimes: {self.ntimes:d}\n',
                f'  ntotal: {self.ntotal:d}\n',
            ]
        ntimes = self.ntimes
        nnodes = self.nnodes_per_element
        ntotal = self.ntotal
        nelements = ntotal // nnodes
        headers = self.get_headers()
        n = len(headers)
        ntimes_word = 'ntimes' if self.nonlinear_factor not in (None, np.nan) else '1'
        msg = [
            f'  type={self.__class__.__name__} ntimes={ntimes:d} nelements={nelements:d} '
            f'nnodes_per_element={nnodes:d} ntotal={ntotal:d}\n',
            f'  data: [{ntimes_word}, ntotal, {n:d}] where {n:d}=[{", ".join(headers)}]\n',
            f'  element_node.shape = {self.element_node.shape}\n',
            f'  data.shape={self.data.shape}\n',
            f'  element type: {self.element_name}-{self.element_type}\n',
            f'  s_code: {self.s_code}\n',
        ]
        msg += self.get_data_code()
        return msg

    def write_f06(self, f06_file, header=None, page_stamp='PAGE %s',
                  page_num: int=1, is_mag_phase: bool=False, is_sort1: bool=True):
        if header is None:
            header = []
        nnodes, etype_name, shape_hdr = HYPERELASTIC_SOLID_MAP[self.element_type]
        msg = [
            f'             S T R E S S E S   I N   H Y P E R E L A S T I C   {shape_hdr}   E L E M E N T S  ( {etype_name} )\n',
            '              GRID/    POINT               --------CAUCHY STRESSES---------                                      MEAN\n',
            '  ELEMENT-ID  GAUSS      ID         NORMAL              SHEAR             PRINCIPAL                            PRESSURE\n',
        ]
        ntimes = self.data.shape[0]
        eids = self.element_node[:, 0]
        nids = self.element_node[:, 1]
        for itime in range(ntimes):
            dt = self._times[itime]
            header = _eigenvalue_header(self, header, itime, ntimes, dt)
            f06_file.write(''.join(header + msg))
            for i, eid, nid, row in zip(cycle(range(1, nnodes + 1)), eids, nids, self.data[itime]):
                oxx, oyy, ozz, txy, tyz, tzx, o1, o2, o3, mp = write_floats_13e(row)
                if i == 1:
                    f06_file.write(f'0 {eid:8d}    GAUS\n')
                f06_file.write(f'                    {nid:8d}  X  {oxx:13s}  XY {txy:13s}  A  {o1:13s}  {mp:13s}\n')
                f06_file.write(f'                              Y  {oyy:13s}  YZ {tyz:13s}  B  {o2:13s}\n')
                f06_file.write(f'                              Z  {ozz:13s}  ZX {tzx:13s}  C  {o3:13s}\n')
            f06_file.write(page_stamp % page_num)
            page_num += 1
        return page_num - 1
