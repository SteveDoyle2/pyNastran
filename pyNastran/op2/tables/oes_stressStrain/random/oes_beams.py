import copy
import numpy as np
from numpy import zeros

from pyNastran.utils.numpy_utils import integer_types
from pyNastran.op2.result_objects.op2_objects import get_times_dtype
from pyNastran.op2.result_objects.utils_pandas import build_dataframe_transient_header, build_pandas_transient_element_node
from pyNastran.op2.tables.oes_stressStrain.real.oes_objects import (
    StressObject, StrainObject, OES_Object,
    slice_eids_by_index)
from pyNastran.f06.f06_formatting import write_floats_13e, _eigenvalue_header
from pyNastran.op2.op2_interface.write_utils import view_ints_as_fdtype
from pyNastran.op2.tables.oes_stressStrain.random.random_writer import (
    RandomSort2Mixin, write_random_rows, words_dtype)


class RandomBeamArray(RandomSort2Mixin, OES_Object):
    """
    common class used by:
     - RandomBeamStressArray
     - RandomBeamStrainArray
    """
    def __init__(self, data_code, is_sort1: bool, isubcase: int, unused_dt):
        OES_Object.__init__(self, data_code, isubcase, apply_data_code=False)
        #self.code = [self.format_code, self.sort_code, self.s_code]

        #self.ntimes = 0  # or frequency/mode
        #self.ntotal = 0
        self.ielement = 0
        self.nelements = 0  # result specific
        self.nnodes = None

        #if not is_sort1:
            #raise NotImplementedError('SORT2')
            #assert dt is not None
            #self.add = self.add_sort2
            #self.add_new_eid = self.add_new_eid_sort2
            #self.addNewNode = self.addNewNodeSort2

    def finalize(self):
        """nelements is the number of unique elements"""
        OES_Object.finalize(self)
        self.nelements = len(np.unique(self.element_node[:, 0]))

    def slice_by_element_id(self, eids: np.ndarray,
                            assume_exists: bool=False, inplace: bool=False):
        element = self.element_node[:, 0]
        eids, ieid, neid2 = slice_eids_by_index(np.unique(element), eids, assume_exists)
        irow = np.where(np.isin(element, eids))[0]
        obj = self if inplace else copy.deepcopy(self)
        obj.element_node = obj.element_node[irow, :]
        obj.xxb = obj.xxb[irow]
        obj.data = obj.data[:, irow, :]
        obj.nelements = neid2
        return obj

    @property
    def nnodes_per_element(self) -> int:
        return 2

    @property
    def is_real(self) -> bool:
        return True

    @property
    def is_complex(self) -> bool:
        return False

    def _reset_indices(self) -> None:
        self.itotal = 0
        self.ielement = 0

    def _get_msgs(self):
        raise NotImplementedError('%s needs to implement _get_msgs' % self.__class__.__name__)

    def build(self):
        """sizes the vectorized attributes of the RealBeamArray"""
        #print("self.ielement =", self.ielement)
        #print('ntimes=%s nelements=%s ntotal=%s' % (self.ntimes, self.nelements, self.ntotal))
        assert self.ntimes > 0, 'ntimes=%s' % self.ntimes
        assert self.nelements > 0, 'nelements=%s' % self.nelements
        assert self.ntotal > 0, 'ntotal=%s' % self.ntotal
        #self.names = []
        assert self.element_type == 2, self.element_type
        nnodes_per_element = 10

        self.nnodes = nnodes_per_element
        if self.is_sort1:
            self.nelements //= self.ntimes
            self.ntotal = self.nelements  #* 2  # for A/B
            ntimes = self.ntimes
            ntotal = self.ntotal
        else:
            ntimes = self.ntotal // 11
            nelements = self.ntimes
            ntotal = nelements * 11
            self.ntimes = ntimes
            self.nelements = nelements
            self.ntotal = ntotal
        #self.nelements //= nnodes_per_element
        self.itime = 0
        self.ielement = 0
        self.itotal = 0
        #self.ntimes = 0
        #self.nelements = 0

        #print("***name=%s type=%s nnodes_per_element=%s ntimes=%s nelements=%s ntotal=%s" % (
            #self.element_name, self.element_type, nnodes_per_element, self.ntimes,
            #self.nelements, self.ntotal))
        dtype, idtype, fdtype = get_times_dtype(self.nonlinear_factor, self.size, self.analysis_fmt)

        self._times = np.zeros(ntimes, dtype=self.analysis_fmt)
        self.element_node = np.zeros((ntotal, 2), dtype=idtype)

        # sxc, sxd, sxe, sxf
        self.xxb = np.zeros(ntotal, dtype=fdtype)
        self.data = np.zeros((ntimes, ntotal, 4), dtype=fdtype)

    #def finalize(self):
        #sd = self.data[0, :, 0].real
        #i_sd_zero = np.where(sd != 0.0)[0]
        #i_node_zero = np.where(self.element_node[:, 1] != 0)[0]
        #assert i_node_zero.max() > 0, 'CBEAM element_node has not been filled'
        #i = np.union1d(i_sd_zero, i_node_zero)
        ##self.element = self.element[i]
        #self.element_node = self.element_node[i, :]
        #self.data = self.data[:, i, :]

    def build_dataframe(self):
        """creates a pandas dataframe"""
        import pandas as pd
        headers = self.get_headers()
        # TODO: should consider data
        irow = np.where((self.element_node[:, 1] > 0) | (self.xxb > 0))[0]

        if self.nonlinear_factor not in (None, np.nan):
            column_names, column_values = build_dataframe_transient_header(self)
            # nelement_node = len(self.element_node)
            # assert self.xxb.shape == (nelement_node,), (nelement_node, self.xxb.shape)
            data = {
                'ElementID': self.element_node[irow, 0],
                'NodeID': self.element_node[irow, 1],
                'Station': self.xxb[irow],
            }
            names = list(data.keys()) + ['Item']
            data_list = list(data.values())

            data_frame = build_pandas_transient_element_node(
                self, column_values, column_names,
                headers, data_list, self.data[:, irow, :],
                from_tuples=False, from_array=True,
                names=names,
            )
        else:
            element_node = [self.element_node[irow, 0],
                            self.element_node[irow, 1]]
            raise RuntimeError('replace pd.Panel')
            data_frame = pd.Panel(self.data[:, irow, :],
                                  major_axis=element_node,
                                  minor_axis=headers).to_frame()
            data_frame.columns.names = ['Static']
            data_frame.index.names = ['ElementID', 'NodeID', 'Item']
        self.data_frame = data_frame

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
                    for ieid, (eid, unused_nid) in enumerate(self.element_node):
                        t1 = self.data[itime, ieid, :]
                        t2 = table.data[itime, ieid, :]
                        (axial_stress1, equiv_stress1, total_strain1, eff_plastic_creep_strain1,
                         eff_creep_strain1, linear_torsional_stress1) = t1
                        (axial_stress2, equiv_stress2, total_strain2, eff_plastic_creep_strain2,
                         eff_creep_strain2, linear_torsional_stress2) = t2
                        if not np.allclose(t1, t2):
                        #if not np.array_equal(t1, t2):
                            msg += '%s\n  (%s, %s, %s, %s, %s, %s)\n  (%s, %s, %s, %s, %s, %s)\n' % (
                                eid,
                                axial_stress1, equiv_stress1, total_strain1,
                                eff_plastic_creep_strain1, eff_creep_strain1,
                                linear_torsional_stress1,

                                axial_stress2, equiv_stress2, total_strain2,
                                eff_plastic_creep_strain2, eff_creep_strain2,
                                linear_torsional_stress2)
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

    def add_eid_sort1(self, dt, eid, grid, sd,
                      sxc, sxd, sxe, sxf):
        assert isinstance(eid, integer_types), eid
        assert eid >= 0, eid
        self._times[self.itime] = dt
        self.element_node[self.itotal] = [eid, grid]
        self.xxb[self.itotal] = sd
        self.data[self.itime, self.itotal, :] = [sxc, sxd, sxe, sxf]
        self.itotal += 1
        self.ielement += 1

    def add_sort1(self, dt, eid, grid, sd, sxc, sxd, sxe, sxf):
        """unvectorized method for adding SORT1 transient data"""
        assert isinstance(eid, integer_types) and eid > 0, 'dt=%s eid=%s' % (dt, eid)
        self.element_node[self.itotal, :] = [eid, grid]
        self.xxb[self.itotal] = sd
        self.data[self.itime, self.itotal, :] = [sxc, sxd, sxe, sxf]
        self.itotal += 1

    def add_eid_sort2(self, dt, eid, grid, sd, sxc, sxd, sxe, sxf):
        assert isinstance(eid, integer_types), eid
        assert eid >= 0, eid
        itime = self.itotal // 11
        istation = self.itotal % 11
        itotal = self.itime * 11 + istation
        self._times[itime] = dt
        self.element_node[itotal] = [eid, grid]
        self.xxb[itotal] = sd
        self.data[itime, itotal, :] = [sxc, sxd, sxe, sxf]
        self.itotal += 1
        self.ielement += 1

    def add_sort2(self, dt, eid, grid, sd, sxc, sxd, sxe, sxf):
        """unvectorized method for adding SORT2 transient data"""
        assert self.is_sort2, self
        assert isinstance(eid, integer_types) and eid > 0, 'dt=%s eid=%s' % (dt, eid)
        itime = self.itotal // 11
        istation = self.itotal % 11
        itotal = self.itime * 11 + istation
        self.element_node[itotal, :] = [eid, grid]
        self.xxb[itotal] = sd
        self.data[itime, itotal, :] = [sxc, sxd, sxe, sxf]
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
        nnodes = self.nnodes
        ntotal = self.ntotal
        #nlayers = 2
        nelements = self.ntotal // self.nnodes  # // 2

        msg = []
        if self.nonlinear_factor not in (None, np.nan):  # transient
            msg.append('  type=%s ntimes=%i nelements=%i nnodes_per_element=%i ntotal=%i\n'
                       % (self.__class__.__name__, ntimes, nelements, nnodes, ntotal))
            ntimes_word = 'ntimes'
        else:
            msg.append('  type=%s nelements=%i nnodes_per_element=%i ntotal=%i\n'
                       % (self.__class__.__name__, nelements, nnodes, ntotal))
            ntimes_word = '1'
        headers = self.get_headers()

        n = len(headers)
        assert n == self.data.shape[2], 'nheaders=%s shape=%s' % (n, str(self.data.shape))
        msg.append('  data: [%s, ntotal, %i] where %i=[%s]\n' % (
            ntimes_word, n, n, str(', '.join(headers))))
        msg.append(f'  element_node.shape = {self.element_node.shape}\n')
        msg.append(f'  xxb.shape = {self.xxb.shape}\n')
        msg.append(f'  data.shape = {self.data.shape}\n')
        msg.append(f'  element type: {self.element_name}-{self.element_type}\n')
        msg += self.get_data_code()
        return msg

    #def get_element_index(self, eids):
        # elements are always sorted; nodes are not
        #itot = np.searchsorted(eids, self.element_node[:, 0])  #[0]
        #return itot

    #def eid_to_element_node_index(self, eids):
        #ind = np.ravel([np.searchsorted(self.element_node[:, 0] == eid) for eid in eids])
        #ind = np.searchsorted(eids, self.element)
        #ind = ind.reshape(ind.size)
        #ind.sort()
        #return ind

    def write_f06(self, f06_file, header=None, page_stamp='PAGE %s', page_num=1,
                  is_mag_phase=False, is_sort1=True):
        if header is None:
            header = []
        msg = self._get_msgs()
        ntimes = self.data.shape[0]

        eids = self.element_node[:, 0]
        nids = self.element_node[:, 1]
        xxbs = self.xxb
        #print('CBEAM ntimes=%s ntotal=%s' % (ntimes, ntotal))
        for itime in range(ntimes):
            dt = self._times[itime]
            header = _eigenvalue_header(self, header, itime, ntimes, dt)
            f06_file.write(''.join(header + msg))

            sxcs = self.data[itime, :, 0]
            sxds = self.data[itime, :, 1]
            sxes = self.data[itime, :, 2]
            sxfs = self.data[itime, :, 3]

            eid_old = None
            xxb_old = None
            for (eid, nid, xxb, sxc, sxd, sxe, sxf) in zip(
                eids, nids, xxbs, sxcs, sxds, sxes, sxfs):
                if eid != eid_old:
                    f06_file.write('0  %8i\n' % eid)
                if xxb == xxb_old:
                    continue
                # #if eid != eid_old and xxb != xxb_old:
                    #continue
                vals = [sxc, sxd, sxe, sxf]
                vals2 = write_floats_13e(vals)
                [sxc, sxd, sxe, sxf] = vals2
                f06_file.write('%19s   %4.3f   %12s %12s %12s %s\n' % (
                    nid, xxb, sxc, sxd, sxe, sxf.strip()))
                eid_old = eid
                xxb_old = xxb

            f06_file.write(page_stamp % page_num)
            page_num += 1

        if self.nonlinear_factor in (None, np.nan):
            page_num -= 1
        return page_num


    def write_op2(self, op2_file, op2_ascii, itable: int, new_result: bool, date,
                  is_mag_phase: bool=False, endian: str='>',
                  size: int=4) -> int:
        """
        Writes an OP2; one record per element (num_wide=67):
        ``[eid_device, (grid, sd, sxc, sxd, sxe, sxf) * 11]``

        Parameters
        ----------
        size : int
            4: 32-bit words; 8: 64-bit words (NX PARAM,OP2FMT,64)

        Notes
        -----
        Every element must have 11 stations (end A, 9 intermediate, end B),
        which is what the reader (oes_cbeam_random_67) stores.
        TODO: elements with fewer than 11 stations aren't supported.
        """
        nstation = 11
        ntimes, nrows, ncol = self.data.shape
        assert nrows % nstation == 0, f'{self.class_name}: nrows={nrows} is not a multiple of {nstation}'
        nelements = nrows // nstation
        eids = self.element_node[::nstation, 0]
        nids = np.ascontiguousarray(self.element_node[:, 1])

        fdtype = words_dtype(size)
        nwords = 2 + ncol  # grid, sd, columns
        values = np.empty((ntimes, nrows, nwords), dtype=fdtype)
        values[:, :, 0] = view_ints_as_fdtype(nids, fdtype, size)
        values[:, :, 1] = self.xxb
        values[:, :, 2:] = self.data
        values = values.reshape(ntimes, nelements, nstation * nwords)
        return write_random_rows(self, op2_file, op2_ascii, itable, new_result, date,
                                 eids, values, size=size)


class RandomBeamStressArray(RandomBeamArray, StressObject):
    """Random CBEAM Stress"""
    def __init__(self, data_code, is_sort1: bool, isubcase: int, dt):
        RandomBeamArray.__init__(self, data_code, is_sort1, isubcase, dt)
        StressObject.__init__(self, data_code, isubcase)

    @property
    def headers(self) -> list[str]:
        headers = [
            #'grid', 'xxb',
            'sxc', 'sxd', 'sxe', 'sxf',
        ]
        return headers

    def _get_msgs(self) -> list[str]:
        assert self.element_type == 2, self.element_type

        assert self.table_name in ['OESXNO1', 'OESXRMS1', 'OESNO1', 'OESRMS1',
                                   'OESATO2', 'OESATO1', 'OESCRM1', 'OESPSD1'], f'table_name={self.table_name!r}'
        msg = [
            '                                  S T R E S S E S   I N   B E A M   E L E M E N T S        ( C B E A M )\n',
            '                    STAT DIST/\n',
            '   ELEMENT-ID  GRID   LENGTH    SXC           SXD           SXE           SXF\n']
        return msg


class RandomBeamStrainArray(RandomBeamArray, StrainObject):
    """Random CBEAM Strain"""
    def __init__(self, data_code, is_sort1: bool, isubcase: int, dt):
        RandomBeamArray.__init__(self, data_code, is_sort1, isubcase, dt)
        StrainObject.__init__(self, data_code, isubcase)

    @property
    def headers(self) -> list[str]:
        headers = [
            #'grid', 'xxb',
            'sxc', 'sxd', 'sxe', 'sxf',
        ]
        return headers

    def _get_msgs(self):
        assert self.element_type == 2, self.element_type

        assert self.table_name in ['OSTRNO1', 'OSTRRMS1', 'OSTRATO2', 'OSTRATO1', 'OSTRCRM1', 'OSTRPSD1'], self.table_name
        msg = [
            '                                  S T R A I N S   I N   B E A M   E L E M E N T S        ( C B E A M )\n',
            '                    STAT DIST/\n',
            '   ELEMENT-ID  GRID   LENGTH    SXC           SXD           SXE           SXF\n']
        return msg
