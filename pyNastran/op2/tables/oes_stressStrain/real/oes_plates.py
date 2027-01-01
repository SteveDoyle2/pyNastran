# coding: utf-8
#pylint disable=C0103
import copy
from itertools import count
# import warnings
from typing import TextIO, Optional
import numpy as np

from pyNastran.utils.mathematics import get_abs_max
from pyNastran.op2.op2_interface.write_utils import write_caller
from pyNastran.utils.numpy_utils import integer_types, integer_float_types
from pyNastran.op2.op2_interface.write_utils import to_column_bytes, view_dtype, view_idtype_as_fdtype
from pyNastran.op2.op2_interface.write_utils import (
    view_ints_as_fdtype, strings_as_float64, pack_table4_header, FDTYPE8)
from pyNastran.op2.result_objects.utils_pandas import build_dataframe_transient_header, build_pandas_transient_element_node
from pyNastran.op2.tables.oes_stressStrain.real.oes_objects import (
    StressObject, StrainObject, OES_Object,
    slice_eids_by_index,
    oes_real_data_code, get_scode, get_stress_bits_and_scode,
    set_static_case, set_modal_case, set_transient_case)
from pyNastran.op2.stress_reduction import von_mises_2d, principal_2d, max_shear, ovm_shear_2d
from pyNastran.op2.result_objects.op2_objects import get_times_dtype, combination_inplace
from pyNastran.f06.f06_formatting import write_floats_13e, write_floats_13e_long, _eigenvalue_header
from pyNastran.op2.errors import SixtyFourBitError

NUM_WIDE_CENTROID = 17
NUM_WIDE_CORNER = 17
ELEMENT_NAME_TO_NUM_WIDE = {
    'CTRIA3': NUM_WIDE_CENTROID,
    'CQUAD4': NUM_WIDE_CENTROID,

    #2 + 17 * nnodes_all
    'CQUAD4-144': 2 + NUM_WIDE_CORNER*4,
    'CQUADR': 2 + NUM_WIDE_CORNER*5,
    'CQUAD8': 2 + NUM_WIDE_CORNER*5,

    'CTRIA6': 2 + NUM_WIDE_CORNER*4,
    'CTRIAR': 2 + NUM_WIDE_CORNER*4,

    'CTRIAR_LINEAR': NUM_WIDE_CENTROID,
    'CQUADR_LINEAR': NUM_WIDE_CENTROID,
}

ELEMENT_NAME_TO_ELEMENT_TYPE = {
    'CTRIA3': 74,
    'CQUAD4': 33,
    'CQUAD4-144': 144,

    'CQUADR': 82,
    'CQUAD8': 64,
    'CTRIA6': 75,
    'CTRIAR': 70,

    'CTRIAR_LINEAR': 227,
    'CQUADR_LINEAR': 228,
}


class RealPlateArray(OES_Object):
    """
    used for:
     - RealPlateStressArray
     - RealPlateStrainArray
    """
    def __init__(self, data_code, is_sort1: bool, isubcase: int, dt):
        OES_Object.__init__(self, data_code, isubcase, apply_data_code=False)
        #self.code = [self.format_code, self.sort_code, self.s_code]

        #self.ntimes = 0  # or frequency/mode
        #self.ntotal = 0
        self.ielement = 0
        self.nelements = 0  # result specific
        self.nnodes = None

        # if is_sort1:
        #     pass
        # else:
        #     raise NotImplementedError('SORT2')

    def h5_table_dict(self) -> dict:
        from tables import Int64Col, Float64Col, StringCol
        nnode = self.nnodes_per_element
        if nnode == 1:
            h5_table_dict = {
                'EID': Int64Col(pos=0),
                'FD1': Float64Col(pos=1),
                'X1': Float64Col(pos=2),
                'Y1': Float64Col(pos=3),
                'TXY1': Float64Col(pos=4),
                'FD2': Float64Col(pos=5),
                'X2': Float64Col(pos=6),
                'Y2': Float64Col(pos=7),
                'TXY2': Float64Col(pos=8),
                'DOMAIN_ID': Int64Col(pos=9),
            }
        else:
            h5_table_dict = {
                'EID': Int64Col(pos=0),
                'TERM': StringCol(4, pos=0),
                'GRID': Int64Col(shape=(nnode,), pos=0),
                'FD1': Float64Col(shape=(nnode,), pos=1),
                'X1': Float64Col(shape=(nnode,), pos=2),
                'Y1': Float64Col(shape=(nnode,), pos=3),
                'TXY1': Float64Col(shape=(nnode,), pos=4),
                'FD2': Float64Col(shape=(nnode,), pos=5),
                'X2': Float64Col(shape=(nnode,), pos=6),
                'Y2': Float64Col(shape=(nnode,), pos=7),
                'TXY2': Float64Col(shape=(nnode,), pos=8),
                'DOMAIN_ID': Int64Col(pos=9),
            }

        return h5_table_dict

    def slice_by_element_id(self, eids: np.ndarray,
                            assume_exists: bool=False, inplace: bool=False):
        nnode = self.nnodes_per_element
        neid = self.get_neid()
        nlayer = nnode * 2
        ntime, _, nresult = self.data.shape

        element_node = self.element_node.reshape(neid, nlayer, 2)
        element = element_node[:, 0, 0]
        eids, ieid, neid2 = slice_eids_by_index(element, eids, assume_exists)
        neid2_nlayer = neid2 * nlayer
        data = self.data.reshape(ntime, neid, nlayer, nresult)

        obj = self if inplace else copy.deepcopy(self)
        element_node2 = element_node[ieid, :, :]
        data2 = data[:, ieid, :, :]
        obj.element_node = element_node2.reshape(neid2_nlayer, 2)
        obj.data = data2.reshape(ntime, neid2_nlayer, nresult)
        obj.nelements = len(ieid)
        return obj

    def get_neid(self) -> int:
        neid_nnode = self.element_node.shape[0]
        nnode = self.nnodes_per_element
        neid = neid_nnode // nnode // 2
        return neid

    def add_to_h5_array(self, arr, ntime_neid0: int, ntime_neid1: int, itime: int):
        neid_nnode = self.element_node.shape[0]
        nnode = self.nnodes_per_element
        # print(f'neid_nnode = {neid_nnode}')
        # print(f'nnode = {nnode}')
        # neid = neid_nnode // nnode // 2
        neid = self.get_neid()
        eids_doubled = self.element_node[:, 0]
        # print(f'{self.element_name}: element_nodes0={self.element_node[:, 1]}')
        element_nodes = self.element_node[:, 1].reshape(neid, nnode, 2)[:, :, 0]
        # print(f'{self.element_name}: element_nodes={element_nodes}')
        # print(f'{self.element_name}: eids_doubled = {eids_doubled}')
        # print(f'{self.element_name}: neid={neid}')
        element = eids_doubled.reshape(neid, nnode*2)[:, 0]
        # print(f'{self.element_name}: element={element}')

        arr["EID"][ntime_neid0:ntime_neid1] = element
        ntime, neid2, nresult = self.data.shape
        if nnode == 1:
            data = self.data.reshape((ntime, neid, 2, nresult))
            assert self.data.ndim == 3, self.data.shape
            arr["FD1"][ntime_neid0:ntime_neid1] = data[itime, :, 0, 0]
            arr["X1"][ntime_neid0:ntime_neid1] = data[itime, :, 0, 1]
            arr["Y1"][ntime_neid0:ntime_neid1] = data[itime, :, 0, 2]
            arr["TXY1"][ntime_neid0:ntime_neid1] = data[itime, :, 0, 2]

            arr["FD2"][ntime_neid0:ntime_neid1] = data[itime, :, 1, 0]
            arr["X2"][ntime_neid0:ntime_neid1] = data[itime, :, 1, 1]
            arr["Y2"][ntime_neid0:ntime_neid1] = data[itime, :, 1, 2]
            arr["TXY2"][ntime_neid0:ntime_neid1] = data[itime, :, 1, 2]
        else:
            # print(f'ntime={ntime} neid={neid} nnode={nnode} nresult={nresult}')
            data = self.data.reshape((ntime, neid, nnode, 2, nresult))
            arr["TERM"][ntime_neid0:ntime_neid1] = 'CEN/'
            arr["GRID"][ntime_neid0:ntime_neid1] = element_nodes
            arr["FD1"][ntime_neid0:ntime_neid1] = data[itime, :, :, 0, 0]
            arr["X1"][ntime_neid0:ntime_neid1] = data[itime, :, :, 0, 1]
            arr["Y1"][ntime_neid0:ntime_neid1] = data[itime, :, :, 0, 2]
            arr["TXY1"][ntime_neid0:ntime_neid1] = data[itime, :, :, 0, 2]

            arr["FD2"][ntime_neid0:ntime_neid1] = data[itime, :, :, 1, 0]
            arr["X2"][ntime_neid0:ntime_neid1] = data[itime, :, :, 1, 1]
            arr["Y2"][ntime_neid0:ntime_neid1] = data[itime, :, :, 1, 2]
            arr["TXY2"][ntime_neid0:ntime_neid1] = data[itime, :, :, 1, 2]

    @property
    def is_real(self) -> bool:
        return True

    @property
    def is_complex(self) -> bool:
        return False

    @property
    def nnodes_per_element(self) -> int:
        if self.element_type in [33, 74, 83, 227, 228]:
            nnodes_per_element = 1
        elif self.element_type == 144:
            nnodes_per_element = 5
        elif self.element_type == 64:  # CQUAD8
            nnodes_per_element = 5
        elif self.element_type == 82:  # CQUADR
            nnodes_per_element = 5
        elif self.element_type == 70:  # CTRIAR
            nnodes_per_element = 4
        elif self.element_type == 75:  # CTRIA6
            nnodes_per_element = 4
        else:  # pragma: no cover
            raise NotImplementedError(f'name={self.element_name!r} type={self.element_type}')
        return nnodes_per_element

    def _reset_indices(self) -> None:
        self.itotal = 0
        self.ielement = 0

    def is_bilinear(self) -> bool:
        if self.element_type in [33, 74]:  # CQUAD4, CTRIA3
            return False
        elif self.element_type in [144, 64, 82, 70, 75]:  # CQUAD4
            return True
        else:  # pragma: no cover
            raise NotImplementedError(f'name={self.element_name} type={self.element_type}')

    def build(self) -> None:
        """sizes the vectorized attributes of the RealPlateArray"""
        #print("self.ielement = %s" % self.ielement)
        #print('ntimes=%s nelements=%s ntotal=%s' % (self.ntimes, self.nelements, self.ntotal))
        assert self.ntimes > 0, 'ntimes=%s' % self.ntimes
        assert self.nelements > 0, 'nelements=%s' % self.nelements
        assert self.ntotal > 0, 'ntotal=%s' % self.ntotal

        #nnodes = 2
        #ntotal = 99164
        # 99164 / 2 = 49582
        # nelements = 49582
        # nnodes = 49582 * 2 = 99164

        #self.names = []

        #factor = self.size // 4
        nnodes_per_element = self.nnodes_per_element
        #print(self.code_information())
        #print('nnodes_per_element =', nnodes_per_element)
        nlayers_per_element = 2 * nnodes_per_element

        # print('nnodes_per_element[%s, %s] = %s' % (
        #     self.isubcase, self.element_type, nnodes_per_element))
        self.nnodes = nnodes_per_element
        # self.nelements //= nnodes_per_element
        self.nelements //= self.ntimes
        # self.ntotal //= factor
        self.itime = 0
        self.ielement = 0
        self.itotal = 0
        #self.ntimes = 0
        #self.nelements = 0

        # print("***name=%s type=%s nnodes_per_element=%s ntimes=%s nelements=%s ntotal=%s" % (
        #     self.element_name, self.element_type, nnodes_per_element, self.ntimes,
        #     self.nelements, self.ntotal))
        dtype, idtype, fdtype = get_times_dtype(self.nonlinear_factor, self.size, self.analysis_fmt)

        if self.is_sort1:
            ntimes = self.ntimes
            nlayers = self.nelements
        else:
            # NUMBER OF CQUAD4   ELEMENTS =      956
            # NUMBER OF CTRIA3   ELEMENTS =       27
            #***nelements=956 nlayers_per_element=2 ntimes=201 nlayers=1912
            #***nelements=27  nlayers_per_element=2 ntimes=201

            # print(self.ntimes, self.nelements, self.ntotal, self._ntotals)
            nelements = self.ntimes  # good
            ntimes = self._ntotals[0] // nlayers_per_element
            nlayers = nelements * nlayers_per_element
            # print(f'***nelements={nelements} nlayers_per_element={nlayers_per_element} ntimes={ntimes} -> nlayers={nlayers}')
            # nelements = self._ntotals[0]  # good
            # nlayers += 1
            # ntimes = nlayers // nelements
            assert nlayers % nelements == 0
            # print('***', self.element_name, nlayers)
            # assert nelements == 4, self.ntimes
            # nelements = 4
            # nelements = = self.ntimes // 2
            # print(f'ntimes={ntimes} nelements={nelements} nlayers={nlayers}; '
            #       f'nlayers_per_element={nlayers_per_element}')
            # assert ntimes == 1, ntimes
            #print(self.code_information())

        # if self.analysis_code == 1:
        #     # ntimes = 1
        #     if ntimes != 1:
        #         # C:\MSC.Software\simcenter_nastran_2019.2\tpl_post1\acc002.op2
        #         warnings.warn(f'ntimes != 1; {self.element_name}-{self.element_type}\n'
        #                       f'ntimes={ntimes} _ntotals={self._ntotals} '
        #                       f'sort_method={self.sort_method} nlayers_per_element={nlayers_per_element} nlayers={nlayers}')

        assert nlayers >= 2, self.code_information()

        # nlayers is the number of rows (nelements * nnodes_per_element * 2 layers);
        # nelements is the *actual* number of elements
        #   CTRIA3:      1 centroid  * 2 layers = 2 rows/element
        #   CQUAD4-144: (4+1) nodes * 2 layers = 10 rows/element
        assert nlayers % nlayers_per_element == 0, (nlayers, nlayers_per_element)
        self.nelements = nlayers // nlayers_per_element
        _times = np.zeros(ntimes, dtype=self.analysis_fmt)
        element_node = np.zeros((nlayers, 2), dtype=idtype)

        #[fiber_dist, oxx, oyy, txy, angle, majorP, minorP, ovm]
        data = np.zeros((ntimes, nlayers, 8), dtype=fdtype)
        if self.load_as_h5:
            # for key, value in sorted(self.data_code.items()):
            #     print(key, value)
            group = self._get_result_group()
            self._times = group.create_dataset('_times', data=_times)
            self.element_node = group.create_dataset('element_node', data=element_node)
            self.data = group.create_dataset('data', data=data)
        else:
            self._times = _times
            self.element_node = element_node
            self.data = data
        #print(self.element_node.shape, self.data.shape)
        #print(self.code_information())

    def abs_principal(self) -> np.ndarray:
        """hasn't been checked for strain; 2d von mises"""
        omax = self.data[:, :, 5]
        omin = self.data[:, :, 6]
        abs_principal = get_abs_max(omin, omax, dtype=omin.dtype)
        return abs_principal

    def von_mises(self) -> np.ndarray:
        """hasn't been checked for strain; 2d von mises"""
        if self.is_von_mises:
            return self.data[:, :, -1]
        oxx = self.data[:, :, 1]
        oyy = self.data[:, :, 2]
        txy = self.data[:, :, 3]
        ovm = von_mises_2d(oxx, oyy, txy, self.is_stress)
        return ovm

    def max_shear(self) -> np.ndarray:
        """hasn't been checked for strain"""
        if not self.is_von_mises:
            return self.data[:, :, -1]
        #headers = [fiber_dist, 'oxx', 'oyy', 'txy', 'angle', 'omax', 'omin', ovm]
        omax = self.data[:, :, 5]
        omin = self.data[:, :, 6]
        max_sheari = max_shear(omax, omin, self.is_stress)
        return max_sheari

    def build_dataframe(self):
        """creates a pandas dataframe"""
        import pandas as pd
        headers = self.get_headers()

        nelements = self.element_node.shape[0] // 2
        if self.is_fiber_distance:
            fiber_distance = ['Top', 'Bottom'] * nelements
        else:
            fiber_distance = ['Mean', 'Curvature'] * nelements
        fd = np.array(fiber_distance, dtype='unicode')

        node = pd.Series(data=self.element_node[:, 1])
        node.replace(to_replace=0, value='CEN', inplace=True)

        if self.nonlinear_factor not in (None, np.nan):
            # Mode                                                 1             2             3
            # Freq                                      1.482246e-10  3.353940e-09  1.482246e-10
            # Eigenvalue                               -8.673617e-19  4.440892e-16  8.673617e-19
            # Radians                                   9.313226e-10  2.107342e-08  9.313226e-10
            # ElementID NodeID Location Item
            # 8         0      Top      fiber_distance -1.250000e-01 -1.250000e-01 -1.250000e-01
            #                           oxx             7.092928e-12 -3.259632e-06 -9.558293e-12
            #                           oyy             3.716007e-12 -2.195630e-06 -5.435632e-12
            #                           txy            -7.749725e-14  1.438695e-07 -6.269848e-13
            #                           angle          -1.313964e+00  8.243371e+01 -8.154103e+01
            #                           omax            7.094705e-12 -2.176520e-06 -5.342388e-12
            #                           omin            3.714229e-12 -3.278742e-06 -9.651537e-12
            #                           von_mises       6.146461e-12  2.889834e-06  8.374427e-12
            #                  Bottom   fiber_distance  1.250000e-01  1.250000e-01  1.250000e-01
            #                           oxx            -7.530338e-12  2.134777e-06  1.063986e-11
            #                           oyy            -4.434658e-12 -9.347183e-07  6.212209e-12
            #                           txy             2.291380e-12 -5.399188e-07 -4.161393e-12
            #                           angle           6.201962e+01 -9.690845e+00 -3.099370e+01
            #                           omax           -3.217317e-12  2.226978e-06  1.313966e-11
            #                           omin           -8.747680e-12 -1.026920e-06  3.712415e-12
            #                           von_mises       7.663484e-12  2.881133e-06  1.173255e-11
            # 9         0      Top      fiber_distance -1.250000e-01 -1.250000e-01 -1.250000e-01
            #
            #LoadStep                                         1.0
            #ElementID NodeID Location Item
            #2001      CEN    Top      fiber_distance   -0.635000
            #                 Bottom   oxx              26.197712
            #2007      CEN    Top      oyy              65.378319
            #                 Bottom   txy             -28.221191
            #2008      CEN    Top      angle           -62.383610
            #...                                              ...
            #2024      CEN    Bottom   txy             -28.961452
            #2025      CEN    Top      angle           -21.011902
            #                 Bottom   omax            -23.810177
            #2033      CEN    Top      omin           -110.334686
            #                 Bottom   von_mises       100.566292
            #
            column_names, column_values = build_dataframe_transient_header(self)
            # if self.element_type == 144:  # hacks to see the data
            #     nmode = 2
            #     nelement = 5
            #     nlayer = nelement * 2  # top/bottom
            #     column_values = [values[:nmode] for values in column_values]
            #     self.data = self.data[:nmode, :nlayer, :]
            #     self.element_node = self.element_node[:nlayer, :]
            #     node = pd.Series(data=self.element_node[:, 1])
            #     node.replace(to_replace=0, value='CEN', inplace=True)

            element_node = [
                self.element_node[:, 0],
                node,
                fd,
            ]
            names = ['ElementID', 'NodeID', 'Location', 'Item']
            data_frame = build_pandas_transient_element_node(
                self, column_values, column_names,
                headers[:], element_node, self.data[:, :, :],  # 1:
                from_tuples=False, from_array=True,
                names=names)
            # if self.element_type == 144:
            #     print(data_frame)
            #     asdf
        else:
            data = {
                'ElementID': self.element_node[:, 0],
                'NodeID': node,
                'Location': fd,
            }
            for i, key in enumerate(headers):
                data[key] = self.data[0, :, i]
            # mydata = {key: len(datai) for key, datai in data.items()}
            # print('mydata', mydata)
            data_frame = pd.DataFrame(data)
            # df2 = pd.DataFrame(self.data[0])
            # df2.columns = headers
            # data_frame = df1.join(df2)
            data_frame = data_frame.reset_index().set_index(['ElementID', 'NodeID', 'Location'])
        self.data_frame = data_frame

    def envelope(self,
                 eids: np.ndarray,
                 result_name: str,
                 consider_corner_nodes: bool=False) -> np.ndarray:
        is_min = (result_name == 'min')
        func_name = 'min' if is_min else 'max'
        max_min_func = getattr(np, func_name)

        # print(''.join(self.get_stats()))
        element = np.unique(self.element_node[:, 0])
        # print(f'element = {element}')
        ielement = np.searchsorted(element, eids)
        assert np.array_equal(element[ielement], eids)

        # [fiber_dist, oxx, oyy, txy, angle,
        #  major_principal, minor_principal, ovm]
        stress_strain_dict_map = {
            'max': 5,
            'min': 6,
        }
        neid = len(element)
        ntime, nelement_node_layer, _ = self.data.shape
        if result_name == 'von_mises':
            data = self.von_mises()
        elif result_name == 'max_shear':
            data = self.max_shear()
        elif result_name == 'abs_max':
            # TODO: wrong, but ok...
            data = np.abs(self.abs_principal())
            assert data.shape == (ntime, nelement_node_layer), data.shape
        elif result_name in stress_strain_dict_map:
            iresult = stress_strain_dict_map[result_name]
            data = self.data[:, :, iresult]
        else:  # pragma: No cover
            raise NotImplementedError(result_name)

        is_corner_nodes = len(self.element_node) > 1 and self.element_node[2, 1] != 0
        assert data.ndim == 2, data.shape
        ntime, nelement_nnode = data.shape

        # print(is_corner_nodes, consider_corner_nodes)
        if is_corner_nodes:
            data = data.reshape(ntime, neid, self.nnodes_per_element, 2)
            if consider_corner_nodes:
                # arr = np.random.rand(3, 4, 5)  # 3 matrices, 4 rows, 5 columns
                # col_max = arr.max(axis=1)  # Result shape: (3, 5)
                # eid_data = data[:, :, :].max(axis=(0, 2))
                eid_data = max_min_func(data, axis=(0, 2, 3))
                assert eid_data.shape == (neid,), eid_data.shape
            else:
                # eid_data = data[:, :, 0].max(axis=0)
                eid_data = max_min_func(data[:, :, 0, :], axis=(0, 2))
                assert eid_data.shape == (neid,), eid_data.shape
        else:
            # data.shape = (ntime, neid, 2)
            # print(data.shape)
            # print(self.element_node)
            data2 = data.reshape(ntime, neid, 2)
            # eid_data = data.max(axis=(0,2))
            eid_data = max_min_func(data2, axis=(0, 2))
            assert eid_data.shape == (neid, ), eid_data.shape
        return eid_data[ielement]

    @classmethod
    def _add_case(cls,
                  table_name, element_name, isubcase,
                  is_sort1, is_random, is_msc,
                  random_code, title, subtitle, label,
                  is_von_mises: bool=False, is_fiber_distance: bool=True):
        is_strain = 'Strain' in cls.__name__

        num_wide = ELEMENT_NAME_TO_NUM_WIDE[element_name]
        data_code = oes_real_data_code(table_name,
                                       element_name, num_wide,
                                       is_sort1=is_sort1, is_random=is_random,
                                       random_code=random_code,
                                       title=title, subtitle=subtitle, label=label,
                                       is_msc=is_msc)

        # I'm only sure about the 1s in the strains and the
        # corresponding 0s in the stresses.
        #stress / strain -> 1, 3
        # stress_bits[2] = 0 # curvature
        # stress_bits[4] = 1 # von mises (vs. max shear)
        stress_bits, s_code = get_stress_bits_and_scode(
            is_strain, is_von_mises=is_von_mises, is_fiber_distance=is_fiber_distance)

        # stress
        assert stress_bits[1] == stress_bits[3], f'stress_bits={str(stress_bits)}'
        data_code['stress_bits'] = stress_bits
        data_code['s_code'] = s_code

        element_type = ELEMENT_NAME_TO_ELEMENT_TYPE[element_name]
        data_code['element_name'] = element_name
        data_code['element_type'] = element_type
        return data_code

    @classmethod
    def add_static_case(cls, table_name, element_name, nnodes, element_node, fiber, data, isubcase,
                        is_sort1=True, is_random=False, is_msc=True,
                        random_code=0, title='', subtitle='', label='',
                        is_von_mises: bool=False, is_fiber_distance: bool=True):
        data_code = cls._add_case(
            table_name, element_name,
            isubcase, is_sort1, is_random, is_msc,
            random_code, title, subtitle, label,
            is_von_mises=is_von_mises, is_fiber_distance=is_fiber_distance)
        obj = set_static_case(cls, is_sort1, isubcase, data_code,
                              set_element_node_fiber_case, (nnodes, element_node, fiber, data))
        return obj

    @classmethod
    def add_modal_case(cls, table_name, element_name: str, nnodes, element_node, fiber, data, isubcase,
                       modes, eigns, cycles,
                       is_sort1=True, is_random=False, is_msc=True,
                       random_code=0, title='', subtitle='', label=''):
        data_code = cls._add_case(
            table_name, element_name,
            isubcase, is_sort1, is_random, is_msc,
            random_code, title, subtitle, label)
        obj = set_modal_case(cls, is_sort1, isubcase, data_code,
                             set_element_node_fiber_case, (nnodes, element_node, fiber, data),
                             modes, eigns, cycles)
        return obj

    @classmethod
    def add_transient_case(cls, table_name, element_name, nnodes, element_node, fiber, data, isubcase,
                           times,
                           is_sort1=True, is_random=False, is_msc=True,
                           random_code=0, title='', subtitle='', label=''):
        data_code = cls._add_case(
            table_name, element_name,
            isubcase, is_sort1, is_random, is_msc,
            random_code, title, subtitle, label)
        obj = set_transient_case(cls, is_sort1, isubcase, data_code,
                                 set_element_node_fiber_case, (nnodes, element_node, fiber, data),
                                 times)
        return obj

    def __eq__(self, table):  # pragma: no cover
        assert self.is_sort1 == table.is_sort1
        self._eq_header(table)
        if not np.array_equal(self.data, table.data):
            msg = 'table_name=%r class_name=%s\n' % (self.table_name, self.__class__.__name__)
            msg += '%s\n' % str(self.code_information())
            i = 0
            for itime in range(self.ntimes):
                for ie, element_nodei in enumerate(self.element_node):
                    (eid, nid) = element_nodei
                    t1 = self.data[itime, ie, :]
                    t2 = table.data[itime, ie, :]
                    (fiber_dist1, oxx1, oyy1, txy1, angle1, major_p1, minor_p1, ovm1) = t1
                    (fiber_dist2, oxx2, oyy2, txy2, angle2, major_p2, minor_p2, ovm2) = t2

                    # vm stress can be NaN for some reason...
                    if not np.array_equal(t1[:-1], t2[:-1]):
                        msg += '(%s, %s)    (%s, %s, %s, %s, %s, %s, %s, %s)  (%s, %s, %s, %s, %s, %s, %s, %s)\n' % (
                            eid, nid,
                            fiber_dist1, oxx1, oyy1, txy1, angle1, major_p1, minor_p1, ovm1,
                            fiber_dist2, oxx2, oyy2, txy2, angle2, major_p2, minor_p2, ovm2)
                        i += 1
                        if i > 10:
                            print(msg)
                            raise ValueError(msg)
                #print(msg)
                if i > 0:
                    raise ValueError(msg)
        return True

    def add_new_eid_sort1(self, dt, eid, node_id,
                          fiber_dist1, oxx1, oyy1, txy1, angle1, major_principal1, minor_principal1, ovm1,
                          fiber_dist2, oxx2, oyy2, txy2, angle2, major_principal2, minor_principal2, ovm2):
        assert isinstance(eid, integer_types), eid
        assert isinstance(node_id, integer_types), node_id
        self._times[self.itime] = dt
        #assert self.itotal == 0, oxx
        self.element_node[self.itotal, :] = [eid, node_id]
        self.element_node[self.itotal+1, :] = [eid, node_id]
        self.data[self.itime, self.itotal, :] = [fiber_dist1, oxx1, oyy1, txy1, angle1,
                                                 major_principal1, minor_principal1, ovm1]
        self.data[self.itime, self.itotal+1, :] = [fiber_dist2, oxx2, oyy2, txy2, angle2,
                                                   major_principal2, minor_principal2, ovm2]
        self.itotal += 2
        self.ielement += 2

    def add_sort1(self, dt, eid, node_id,
                  fiber_dist1, oxx1, oyy1, txy1, angle1, major_principal1, minor_principal1, ovm1,
                  fiber_dist2, oxx2, oyy2, txy2, angle2, major_principal2, minor_principal2, ovm2):
        assert self.sort_method == 1, self
        assert eid is not None, eid
        assert isinstance(eid, integer_types) and eid > 0, 'dt=%s eid=%s' % (dt, eid)
        assert isinstance(node_id, integer_types), node_id
        self.element_node[self.itotal, :] = [eid, node_id]
        self.element_node[self.itotal+1, :] = [eid, node_id]
        self.data[self.itime, self.itotal, :] = [fiber_dist1, oxx1, oyy1, txy1, angle1,
                                                 major_principal1, minor_principal1, ovm1]
        self.data[self.itime, self.itotal+1, :] = [fiber_dist2, oxx2, oyy2, txy2, angle2,
                                                   major_principal2, minor_principal2, ovm2]
        self.itotal += 2
        #self.ielement += 2

    def _get_sort2_itime_ilower_iupper_from_itotal(self, dt, eid: int, nid: int,
                                                   debug=False) -> tuple[int, int, int]:
        ntimes = self.data.shape[0]

        # the monotonic element index (no duplicates)
        ielement = self.itime

        # itime = self.itime
        itime = self.ielement
        #ie_upper = self.ielement
        #ie_lower = self.ielement + 1
        #itotal = self.itotal
        #inid = 0
        nnodes = self.nnodes_per_element
        #itime = self.ielement // nnodes

        #ilayer = self.itotal % 2 == 0 # 0/1
        #ielement_inid = self.itotal // ntimes
        inid = self.itotal // (2 * ntimes)
        if self.element_type in {33, 74, 227, 228}:
            #  CQUAD4-33, CTRIA3-74, CTRIAR-227, CQUADR-228
            assert inid == 0, (self.element_name, self.element_type, inid)
            #print('inid', inid)
        elif self.element_type in [64, 144]:  # CQUAD8, CQUAD4-144
            assert inid in (0, 1, 2, 3, 4), (self.element_name, self.element_type, inid)
        elif self.element_type == 75:  # CQUAD8
            assert inid in (0, 1, 2, 3), (self.element_name, self.element_type, inid)
        else:  # pragma: no cover
            raise NotImplementedError((self.element_name, self.element_type, inid))

        #inid = self.ielement % nnodes
        #itotal = self.itotal
        #if itime >= self.data.shape[0]:# or itotal >= self.element_node.shape[0]:
        ielement = self.itime
        # if self.element_name == 'CQUAD8':
        #     print(f'*SORT2 {self.element_name}: itime={itime} ielement={ielement} ilayer={ilayer}  inid={inid} itotal={itotal} dt={dt} eid={eid} nid={nid}')
        #     print(f'*SORT2 {self.element_name}: itime={itime} ielement={ielement} ilayer=False inid={inid} itotal={itotal+1} dt={dt} eid={eid} nid={nid}')
        #     print(self.data.shape)
        #     print(self.element_node.shape)
        # else:
        # aaa
        # print(itime, inid, ielement)

        # ibase = 2 * ielement # ctria3/cquad4-33
        if debug:
            print(f'ielement={ielement} nnodes={nnodes} inid={inid}')
        ibase = 2 * (ielement * nnodes + inid)
        #ibase = ielement_inid
        ie_upper = ibase
        ie_lower = ibase + 1

        # if self.element_name == 'CTRIAR': # and self.table_name == 'OESATO2':
        # debug = False
        # if self.element_name == 'CTRIAR': # and self.table_name in ['OSTRRMS1', 'OSTRRMS2']:
        #     debug = True
        # if debug:
        #     print(f'SORT2 {self.table_name} {self.element_name}: itime={itime} ie_upper={ie_upper} ielement={self.itime} inid={inid} nid={nid} itotal={itotal} dt={dt} eid={eid} nid={nid}')
        #     print(f'SORT2 {self.table_name} {self.element_name}: itime={itime} ie_lower={ie_lower} ielement={self.itime} inid={inid} nid={nid} itotal={itotal+1} dt={dt} eid={eid} nid={nid}')
        return itime, ie_upper, ie_lower

    def add_new_eid_sort2(self, dt, eid: int, node_id: int,
                          fiber_dist1, oxx1, oyy1, txy1, angle1, major_principal1, minor_principal1, ovm1,
                          fiber_dist2, oxx2, oyy2, txy2, angle2, major_principal2, minor_principal2, ovm2):
        assert isinstance(eid, integer_types), eid
        assert isinstance(node_id, integer_types), node_id
        #itime, itotal = self._get_sort2_itime_ielement_from_itotal()

        itime, ie_upper, ie_lower = self._get_sort2_itime_ilower_iupper_from_itotal(dt, eid, node_id)
        try:
            #print(f'SORT2: itime={itime} -> dt={dt};   ie_upper={ie_upper} -> eid={eid} ({self.element_name})')
            self._times[itime] = dt
            #assert self.itotal == 0, oxx
            #if itime == 0:
            self.element_node[ie_upper, :] = [eid, node_id]  # 0 is center
            self.element_node[ie_lower, :] = [eid, node_id]  # 0 is center
        except Exception:
            itime, ie_upper, ie_lower = self._get_sort2_itime_ilower_iupper_from_itotal(
                dt, eid, node_id, debug=True)
            print(f'SORT2: itime={itime} -> dt={dt};   ie_upper={ie_upper} -> eid={eid} ({self.element_name})')
            raise
        self.data[itime, ie_upper, :] = [fiber_dist1, oxx1, oyy1, txy1, angle1,
                                         major_principal1, minor_principal1, ovm1]
        self.data[itime, ie_lower, :] = [fiber_dist2, oxx2, oyy2, txy2, angle2,
                                         major_principal2, minor_principal2, ovm2]
        self.itotal += 2
        #self.ielement += 1

    def add_sort2(self, dt, eid: int, node_id: int,
                  fiber_dist1, oxx1, oyy1, txy1, angle1, major_principal1, minor_principal1, ovm1,
                  fiber_dist2, oxx2, oyy2, txy2, angle2, major_principal2, minor_principal2, ovm2):
        assert self.is_sort2, self
        assert eid is not None, eid
        assert isinstance(eid, integer_types) and eid > 0, 'dt=%s eid=%s' % (dt, eid)
        assert isinstance(node_id, integer_types), node_id
        itime, ie_upper, ie_lower = self._get_sort2_itime_ilower_iupper_from_itotal(dt, eid, node_id)
        #print(f'SORT2b: itime={itime} -> dt={dt};   ie_upper={ie_upper} -> eid={eid} nid={node_id}')
        #print(self.element_node.shape)
        #if itime == 0:
        self.element_node[ie_upper, :] = [eid, node_id]
        self.element_node[ie_lower, :] = [eid, node_id]
        #print(self.element_node.tolist())
        self.data[itime, ie_upper, :] = [fiber_dist1, oxx1, oyy1, txy1, angle1,
                                         major_principal1, minor_principal1, ovm1]
        self.data[itime, ie_lower, :] = [fiber_dist2, oxx2, oyy2, txy2, angle2,
                                         major_principal2, minor_principal2, ovm2]
        self.itotal += 2
        #self.ielement += 2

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
        nlayers = 2
        nelements = self.ntotal // self.nnodes // 2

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
        msg.append(f'  s_code: {self.s_code}\n')
        msg += self.get_data_code()
        return msg

    def get_element_index(self, eids):
        # elements are always sorted; nodes are not
        itot = np.searchsorted(eids, self.element_node[:, 0])  # [0]
        return itot

    def eid_to_element_node_index(self, eids):
        ind = np.ravel([np.searchsorted(self.element_node[:, 0] == eid) for eid in eids])
        #ind = np.searchsorted(eids, self.element)
        #ind = ind.reshape(ind.size)
        #ind.sort()
        return ind

    def linear_combination(self, factor: integer_float_types,
                           data: Optional[np.ndarray]=None,
                           update: bool=True) -> None:
        # [fiber_dist2, oxx2, oyy2, txy2, angle2,
        #  major_principal2, minor_principal2, ovm2]
        ires = [1, 2, 3]
        combination_inplace(self.data, data, factor, ires=ires)
        if update:
            self.update_data_components()

    def update_data_components(self):
        # data = max_shear(omax, omin)
        # [fiber_dist2, oxx2, oyy2, txy2, angle2,
        #  major_principal2, minor_principal2, ovm2]
        oxx = self.data[:, :, 1].ravel()
        oyy = self.data[:, :, 2].ravel()
        txy = self.data[:, :, 3].ravel()  # txy or 2*gxy = exy
        if self.is_stress:
            # principal stresses are good
            # von mises is good
            eig_max, eig_min = principal_2d(oxx, oyy, txy, self.is_stress)
            ovm = ovm_shear_2d(oxx, oyy, txy,
                               eig_max, eig_min,
                               self.is_von_mises, self.is_stress)

            # https://www.engapplets.vt.edu/Mohr/java/nsfapplets/MohrCircles2-3D/Theory/theory.htm
            # tan(2*theta) = 2*txy / (oxx-oyy); matches NX (static_solid_shell_bar.op2)
            theta2 = np.degrees(np.arctan2(2 * txy, oxx - oyy))
            theta = theta2 / 2
        else:
            # https://www.simscale.com/docs/simwiki/fea-finite-element-analysis/principal-stress-and-principal-strain/
            eig_max, eig_min = principal_2d(oxx, oyy, txy, self.is_stress)
            # ovm = von_mises_2d(oxx/2, oyy/2, txy/2, self.is_stress)
            ovm = ovm_shear_2d(eig_max, eig_min, txy*0,
                               eig_max, eig_min,
                               self.is_von_mises, self.is_stress)

            # https://en.wikipedia.org/wiki/Mohr%27s_circle
            # https://web1.eng.famu.fsu.edu/~woates/template/Kaushik%20Bhattacharya%27s%20Group_files/teaching/MoMI/Chapter15.pdf
            # https://users.ox.ac.uk/~kneabz/Stress8_ht08.pdf
            theta2 = np.degrees(np.arctan2(txy, oxx - oyy)) # -50 vs -79

            # https://users.ox.ac.uk/~kneabz/Stress8_ht08.pdf
            # theta2_shear = np.degrees(np.arctan2(oxx - oyy, -txy)) # -50 vs -79
            theta = theta2 / 2


        shape = self.data[:, :, 1].shape

        if 0:  # pragma: no cover
            ndata = len(oxx.ravel())
            # TODO: potentially faster, but currently wrong
            mat = np.zeros((ndata, 2, 2))
            mat[:, 0, 0] = oxx.ravel()
            mat[:, 1, 1] = oyy.ravel()
            mat[:, 0, 1] = txy.ravel()
            mat[:, 1, 0] = txy.ravel()
            print('mat[0, :, :]\n', mat[0, :, :])
            eig0 = np.linalg.eigvals(mat[0, :, :])
            print('eig0', eig0, omax[0], omin[0])

            eigs = np.linalg.eigvalsh(mat, UPLO='U')
            eig_min = eigs.min(axis=1)
            eig_max = eigs.max(axis=1)
            assert eigs.shape == (ndata, 2), eigs.shape
            assert len(eig_min) == ndata, eig_min
            print(f'eig_max        = {eig_max}')

        # [fiber_dist2, oxx2, oyy2, txy2, angle2,
        #  major_principal2, minor_principal2, ovm2]
        itheta = 4
        imax = 5
        imin = 6
        ivm = 7

        import warnings
        if self.is_stress:
            warnings.warn('verify oes_plates theta')
        else:
            warnings.warn('verify ostr_plates theta')

        self.data[:, :, itheta] = theta.reshape(shape)
        self.data[:, :, imax] = eig_max.reshape(shape)
        self.data[:, :, imin] = eig_min.reshape(shape)
        self.data[:, :, ivm] = ovm.reshape(shape)

    def write_csv(self, csv_file: TextIO,
                  is_exponent_format: bool=False,
                  is_mag_phase: bool=False,
                  is_sort1: bool=True,
                  write_header: bool=True):
        """
        Stress Table - PSHELL
        ---------------------
        2,  stress,  ,  ,  ,  ,  ,  ,  ,  ,
        ,  E_type,  CQUAD4,  (PSHELL),  ,  ,  ,  ,  ,  ,
        Flag, SubcaseID, iTime,  EID,  NID,      FD,      Sxx,        Syy,  Szz,       Sxy,  Syz,  Szx
        2,            1,     0,  301,    0,   0.125,  265.173,   1535.666,    0,   169.811,    0,    0
        2,            1,     0,  301,  101,   0.125,  62.7342,   1021.736,    0,  759.3948,    0,    0
        2,            1,     0,  301,  102,   0.125,  12671707,  1078.741,    0,  1352.053,    0,    0
        2,            1,     0,  301,  103,   0.125,  1797.972,  1944.449,    0,  719.5833,    0,    0
        2,            1,     0,  301,  104,   0.125,  1109.873,  1651.793,    0,  1187.893,    0,    0
        2,            1,     0,  301,    0,  -0.125,  389.2484,  1939.577,    0,  1270.192,    0,    0
        2,            1,     0,  301,  101,  -0.125,  500.0936,  832.8021,    0,  1562.421,    0,    0
        2,            1,     0,  301,  102,  -0.125,  1118429,   441.4652,    0,  303.9695,    0,    0
        2,            1,     0,  301,  103,  -0.125,  530.9528,  116.0281,    0,  522.3726,    0,    0
        2,            1,     0,  301,  104,  -0.125,  295.108,   1303.783,    0,  1465.683,    0,    0

        ,  E_type,  CTRIA3,  (PSHELL),  ,  ,  ,  ,  ,  ,
        Flag, SubcaseID, iTime, EID,  NID,      FD,       Sxx,       Syy,  Szz,       Sxy,  Syz,  Szx
        2,            1,     0, 302,    0,  -0.125,  1289.590,  640.5084,    0,  1822.057,    0,    0
        2,            1,     0, 302,    0,   0.125,  1851.625,  1957.094,    0,  1276.033,    0,    0

        """
        name = str(self.__class__.__name__)
        if write_header:
            csv_file.write('# %s\n' % name)
            headers = ['Flag', 'SubcaseID', 'iTime', 'Eid', 'Nid', 'FD', 'Sxx', 'Syy', 'Szz', 'Sxy', 'Syz', 'Sxz']
            csv_file.write('# ' + ','.join(headers) + '\n')

        # stress vs. strain
        flag = 10 if 'Stress' in name else 11

        #node = self.node_gridtype[:, 0]
        #gridtype = self.node_gridtype[:, 1]
        #itime = 0
        isubcase = self.isubcase
        #times = self._times

        # write the f06
        ntimes = self.data.shape[0]

        eids = self.element_node[:, 0]
        nids = self.element_node[:, 1]
        nid_len = '%d' % len(str(nids.max()))
        eid_len = '%d' % len(str(eids.max()))
        zero = ' 0.000000E+00'

        #cen_word = 'CEN/%i' % nnodes
        #cen_word = cen
        for itime in range(ntimes):
            #dt = self._times[itime]
            #header = _eigenvalue_header(self, header, itime, ntimes, dt)
            #f06_file.write(''.join(header + msg))

            #print("self.data.shape=%s itime=%s ieids=%s" % (str(self.data.shape), itime, str(ieids)))

            #[fiber_dist, oxx, oyy, txy, angle, majorP, minorP, ovm]
            fiber_dist = self.data[itime, :, 0]
            oxx = self.data[itime, :, 1]
            oyy = self.data[itime, :, 2]
            txy = self.data[itime, :, 3]
            #angle = self.data[itime, :, 4]
            #major_principal = self.data[itime, :, 5]
            #minor_principal = self.data[itime, :, 6]
            #ovm = self.data[itime, :, 7]

            is_linear = self.element_type in {33, 74, 227, 228, 83}
            is_bilinear = self.element_type in {64, 70, 75, 82, 144}
            for (i, eid, nid, fdi, oxxi, oyyi, txyi) in zip(
                 count(), eids, nids, fiber_dist, oxx, oyy, txy):
                if is_exponent_format:
                    [fdi, oxxi, oyyi, txyi] = write_floats_13e_long(
                        [fdi, oxxi, oyyi, txyi])

                #Flag, SubcaseID, iTime,  EID,  NID,      FD,      Sxx,        Syy,  Szz,       Sxy,  Syz,  Szx
                #2,            1,     0,  301,    0,   0.125,  265.173,   1535.666,    0,   169.811,    0,    0
                #2,            1,     0,  301,  101,   0.125,  62.7342,   1021.736,    0,  759.3948,    0,    0
                # tria3
                if is_linear:  # CQUAD4, CTRIA3, CTRIAR linear, CQUADR linear
                    csv_file.write(f'{flag}, {isubcase}, {itime}, {eid:{eid_len}d}, {0:{nid_len}d}, {fdi}, {oxxi}, {oyyi}, {zero}, {txyi}, {zero}, {zero}\n')

                elif is_bilinear:  # CQUAD8, CTRIAR, CTRIA6, CQUADR, CQUAD4
                    # bilinear
                    csv_file.write(f'{flag}, {isubcase}, {itime}, {eid:{eid_len}d}, {nid:{nid_len}d}, {fdi}, {oxxi}, {oyyi}, {zero}, {txyi}, {zero}, {zero}\n')
                else:  # pragma: no cover
                    msg = 'element_name=%s self.element_type=%s' % (
                        self.element_name, self.element_type)
                    raise NotImplementedError(msg)
        return

    def check_update(self) -> None:  # pragma: no cover
        stress = 'stress' if self.is_stress else 'strain'
        von_mises = f'von_mises_{stress}' if self.is_von_mises else f'max_shear_{stress}'
        checks = [
            (1, f'oxx_{stress}'),
            (2, f'oyy_{stress}'),
            (3, f'txy_{stress}'),
            (5, f'max_{stress}'),
            (6, f'min_{stress}'),
            # (4, f'theta ({stress})'),
            (7, von_mises),
        ]

        data_copy = self.data.copy()
        # oxx1 = data_copy[:,:,1].flatten()
        # oyy1 = data_copy[:,:,2].flatten()
        # txy1 = data_copy[:,:,3].flatten()
        # max1 = data_copy[:,:,5].flatten()
        # min1 = data_copy[:,:,6].flatten()
        # ovm1 = data_copy[:,:,7].flatten()
        # print(f'oxx = {oxx1.tolist()}')
        # print(f'oyy = {oyy1.tolist()}')
        # print(f'txy = {txy1.tolist()}')
        # print(f'max_{stress} = {max1.tolist()}')
        # print(f'min_{stress} = {min1.tolist()}')
        # print(f'{von_mises} = {ovm1.tolist()}')
        self.update_data_components()
        # oxx2 = self.data[0, :, 1]
        # oyy2 = self.data[0, :, 2]
        # txy2 = self.data[0, :, 3]
        for iovm, name in checks:
            ovm1 = data_copy[0, :, iovm]
            ovm2 = self.data[0, :, iovm]
            # inonzero = (ovm1 != 0)
            # ratio = np.zeros(ovm1.shape)
            # ratio[inonzero] = ovm2[inonzero] / ovm1[inonzero]
            # maxi = np.nanmax(ratio)
            # mini = np.nanmin(ratio)
            # imax = np.where(ratio == maxi)[0]
            # print(oxx1[imax], oxx2[imax])
            # print(oyy1[imax], oyy2[imax])
            # print(txy1[imax], txy2[imax])
            # assert np.allclose(ovm1, ovm2), (type(self), name, imax, maxi, mini, ovm1.ravel(), ovm2.ravel())
            assert np.allclose(ovm1, ovm2), (type(self), name, ovm1.ravel(), ovm2.ravel())

    def write_f06(self, f06_file: TextIO, header=None, page_stamp='PAGE %s',
                  page_num: int=1, is_mag_phase: bool=False, is_sort1: bool=True):
        # self.check_update()

        # print(f'eig_max_correct = {self.data[:, :, 5].ravel()}')
        # print(f'theta_correct = {self.data[:, :, 4].ravel()}')
        # print(f'ovm_correct = {self.data[:, :, 7].ravel()}')
        # self.update_data_components()
        if header is None:
            header = []
        msg, nnodes, cen = _get_plate_msg(self)

        # write the f06
        ntimes = self.data.shape[0]

        eids = self.element_node[:, 0]
        nids = self.element_node[:, 1]

        #cen_word = 'CEN/%i' % nnodes
        cen_word = cen
        for itime in range(ntimes):
            dt = self._times[itime]
            header = _eigenvalue_header(self, header, itime, ntimes, dt)
            f06_file.write(''.join(header + msg))

            #print("self.data.shape=%s itime=%s ieids=%s" % (str(self.data.shape), itime, str(ieids)))

            #[fiber_dist, oxx, oyy, txy, angle, majorP, minorP, ovm]
            fiber_dist = self.data[itime, :, 0]
            oxx = self.data[itime, :, 1]
            oyy = self.data[itime, :, 2]
            txy = self.data[itime, :, 3]
            angle = self.data[itime, :, 4]
            major_principal = self.data[itime, :, 5]
            minor_principal = self.data[itime, :, 6]
            ovm = self.data[itime, :, 7]
            # print('ovm_f06 = ', self.is_stress, self.is_strain, ovm)

            is_linear = self.element_type in {33, 74, 227, 228, 83}
            is_bilinear = self.element_type in {64, 70, 75, 82, 144}
            for (i, eid, nid, fdi, oxxi, oyyi, txyi, anglei, major, minor, ovmi) in zip(
                 count(), eids, nids, fiber_dist, oxx, oyy, txy, angle, major_principal, minor_principal, ovm):
                [fdi, oxxi, oyyi, txyi, major, minor, ovmi] = write_floats_13e(
                    [fdi, oxxi, oyyi, txyi, major, minor, ovmi])
                ilayer = i % 2
                # tria3
                if is_linear:  # CQUAD4, CTRIA3, CTRIAR linear, CQUADR linear
                    if ilayer == 0:
                        f06_file.write('0 %7d   %-13s     %-13s  %-13s  %-13s   %8.4f   %-13s   %-13s  %s\n' % (
                            eid, fdi, oxxi, oyyi, txyi, anglei, major, minor, ovmi))
                    else:
                        f06_file.write('   %6s   %-13s     %-13s  %-13s  %-13s   %8.4f   %-13s   %-13s  %s\n' % (
                            '', fdi, oxxi, oyyi, txyi, anglei, major, minor, ovmi))

                elif is_bilinear:  # CQUAD8, CTRIAR, CTRIA6, CQUADR, CQUAD4
                    # bilinear
                    if nid == 0 and ilayer == 0:  # CEN
                        f06_file.write('0 %8d %8s  %-13s  %-13s %-13s %-13s   %8.4f  %-13s %-13s %s\n' % (
                            eid, cen_word, fdi, oxxi, oyyi, txyi, anglei, major, minor, ovmi))
                    elif ilayer == 0:
                        f06_file.write('   %8s %8i  %-13s  %-13s %-13s %-13s   %8.4f  %-13s %-13s %s\n' % (
                            '', nid, fdi, oxxi, oyyi, txyi, anglei, major, minor, ovmi))
                    elif ilayer == 1:
                        f06_file.write('   %8s %8s  %-13s  %-13s %-13s %-13s   %8.4f  %-13s %-13s %s\n\n' % (
                            '', '', fdi, oxxi, oyyi, txyi, anglei, major, minor, ovmi))
                else:  # pragma: no cover
                    msg = 'element_name=%s self.element_type=%s' % (
                        self.element_name, self.element_type)
                    raise NotImplementedError(msg)

            f06_file.write(page_stamp % page_num)
            page_num += 1
        return page_num - 1

    def get_nnodes_bilinear(self):
        """gets the number of nodes and whether or not the element has bilinear results"""
        is_bilinear = False
        if self.element_type == 74:
            nnodes = 3
        elif self.element_type == 33:
            nnodes = 4
        elif self.element_type == 144:
            nnodes = 4
            is_bilinear = True
        elif self.element_type == 82:  # CQUADR
            nnodes = 4
            is_bilinear = True
        elif self.element_type == 64:  # CQUAD8
            nnodes = 4
            is_bilinear = True
        elif self.element_type == 75:  # CTRIA6
            nnodes = 3
            is_bilinear = True
        elif self.element_type == 70:  # CTRIAR
            nnodes = 3
            is_bilinear = True
        elif self.element_type == 227:  # CTRIAR-linear
            nnodes = 3
            is_bilinear = False
        elif self.element_type == 228:  # CQUADR-linear
            nnodes = 4
            is_bilinear = False
        else:
            raise NotImplementedError(f'name={self.element_name} type={self.element_type}')
        return nnodes, is_bilinear

    @property
    def op2_table_name(self) -> str:
        """
        the table name to write (e.g., OES2 for a SORT2 table that's stored as
        SORT1), so it re-reads into the same result key
        """
        if self.is_op2_sort2:
            return super().op2_table_name
        return self.table_name_str

    def write_op2(self, op2_file, op2_ascii, itable, new_result,
                  date, is_mag_phase=False, endian='>',
                  size: int=4):
        """writes an OP2"""
        from struct import Struct
        write_caller(op2_ascii, self, 'write_op2')

        is_op2_sort2 = self.is_op2_sort2
        if itable == -1 and not is_op2_sort2:
            self._write_table_header(op2_file, op2_ascii, date, size=size)
            itable = -3

        nnodes, is_bilinear = self.get_nnodes_bilinear()
        if is_bilinear:
            nnodes_all = nnodes + 1
            ntotal = 2 + 17 * nnodes_all
        else:
            nnodes_all = nnodes
        #print("nnodes_all =", nnodes_all)
        #cen_word_ascii = f'CEN/{nnodes:d}'
        cen_word_bytes = b'CEN/'
        idtype = self.element_node.dtype
        fdtype = self.data.dtype
        if fdtype.itemsize == 4:
            pass
        else:
            # print(f'downcasting {self.class_name}...')
            #cen_word_bytes = b'CEN/    '
            idtype = np.int32(1)
            fdtype = np.float32(1.0)
        if size == 8:
            idtype = np.dtype('<i8')
            fdtype = FDTYPE8

        #msg.append(f'  element_node.shape = {self.element_node.shape}\n')
        #msg.append(f'  data.shape={self.data.shape}\n')

        eids = self.element_node[:, 0]
        nids = self.element_node[:, 1]
        max_id = self.element_node.max()
        if size == 4 and max_id > 99999999:
            raise SixtyFourBitError(f'max id={max_id} requires a 64-bit OP2 (size=8)')

        eids_device = eids * 10 + self.device_code

        nelements = len(np.unique(eids))
        nlayers = len(eids)

        #print('nelements =', nelements)
        #print('nlayers =', nlayers)
        nnodes_per_element = nlayers // nelements // 2
        assert nnodes_per_element in [1, 4, 5], nnodes_per_element
        # 21 = 1 node, 3 principal, 6 components, 9 vectors, 2 p/ovm
        #ntotal = ((nnodes * 21) + 1) + (nelements * 4)

        ntotali = self.num_wide
        ntotal = ntotali * nelements
        assert nnodes > 1, nnodes

        op2_ascii.write(f'  ntimes = {self.ntimes}\n')

        #[fiber_dist, oxx, oyy, txy, angle, majorP, minorP, ovm]
        op2_ascii.write('  #elementi = [eid_device, fd1, sx1, sy1, txy1, angle1, major1, minor1, vm1,\n')
        op2_ascii.write('  #                        fd2, sx2, sy2, txy2, angle2, major2, minor2, vm2,]\n')  # 1+16

        op2_ascii.write('  #elementi = [eid_device, node1, fd1, sx1, sy1, txy1, angle1, major1, minor1, vm1,\n')
        op2_ascii.write('  #                               fd2, sx2, sy2, txy2, angle2, major2, minor2, vm2,]\n')  # 1 + 17*5
        op2_ascii.write('  #elementi = [            node2, fd1, sx1, sy1, txy1, angle1, major1, minor1, vm1,\n')
        op2_ascii.write('  #                               fd2, sx2, sy2, txy2, angle2, major2, minor2, vm2,]\n')  # 17
        op2_ascii.write('  #elementi = [            node3, fd1, sx1, sy1, txy1, angle1, major1, minor1, vm1,\n')
        op2_ascii.write('  #                               fd2, sx2, sy2, txy2, angle2, major2, minor2, vm2,]\n')  # 17
        op2_ascii.write('  #elementi = [            node4, fd1, sx1, sy1, txy1, angle1, major1, minor1, vm1,\n')
        op2_ascii.write('  #                               fd2, sx2, sy2, txy2, angle2, major2, minor2, vm2,]\n')  # 17
        op2_ascii.write('  #elementi = [            node5, fd1, sx1, sy1, txy1, angle1, major1, minor1, vm1,\n')
        op2_ascii.write('  #                               fd2, sx2, sy2, txy2, angle2, major2, minor2, vm2,]\n')  # 17

        if not self.is_sort1 and not is_op2_sort2:
            raise NotImplementedError('SORT2')

        #struct_isi8f = Struct('i 4s i 8f')
        #struct_i8f = Struct(endian + mapfmt(b'i8f', size))
        #struct_8f = Struct(endian + mapfmt(b'8f', size))

        nelements_nnodes = len(nids) // 2
        is_centroid = self.element_type in [33, 74, 227, 228]
        is_nodes = self.element_type in [64, 70, 75, 82, 144]
        if is_centroid:
            element_ids = eids[::2]
            eids_device2 = to_column_bytes([eids_device[::2]], idtype).view(fdtype)
            assert len(eids_device2) == nelements
        elif is_nodes:
            element_ids = eids[::2*nnodes_per_element]
            if size == 4:
                cen_word_array_temp = np.full((nelements, 1), cen_word_bytes)
                cen_word_array = cen_word_array_temp.view(fdtype)
            else:
                cen_word_array = strings_as_float64(np.full(nelements, cen_word_bytes), 4)
            eids_device2 = view_ints_as_fdtype(eids_device[::2*nnodes_per_element].reshape(nelements, 1),
                                               fdtype, size)
            nids2 = view_ints_as_fdtype(nids[::2].reshape(nelements_nnodes, 1),
                                        fdtype, size)

        #nheader = 15
        struct_i = Struct('i')
        struct_13i = Struct('13i')
        op2_ascii.write(f'nelements={nelements:d}\n')
        sort2_data = np.empty((self.ntimes, nelements, ntotali), dtype=fdtype) if is_op2_sort2 else None
        for itime in range(self.ntimes):
            if not is_op2_sort2:
                self._write_table_3(op2_file, op2_ascii, new_result, itable, itime, size=size)

                # record 4
                #print('stress itable = %s' % itable)
                itable -= 1
                header = [4, itable, 4,
                          4, 1, 4,
                          4, 0, 4,
                          4, ntotal, 4,
                          4 * ntotal]
                if size == 4:
                    op2_file.write(struct_13i.pack(*header))
                else:
                    op2_file.write(pack_table4_header(itable, ntotal, size))
                op2_ascii.write('r4 [4, 0, 4]\n')
                op2_ascii.write(f'r4 [4, {itable:d}, 4]\n')
                op2_ascii.write(f'r4 [4, {4 * ntotal:d}, 4]\n')

            datai_ = self.data[itime, :, :]
            # 16 values
            # [eid_device, fdi, oxxi, oyyi, txyi, anglei, major, minor, ovmi]
            # [            fdi, oxxi, oyyi, txyi, anglei, major, minor, ovmi]
            if is_centroid:
                datai2_ = datai_.reshape(nelements, 16)
                datai = view_dtype(datai2_, fdtype)
                data_out = np.hstack([eids_device2, datai])
            elif is_nodes:
                # CQUAD8, CTRIAR, CTRIA6, CQUADR, CQUAD4
                # bilinear
                #16
                datai2_ = datai_.reshape(nelements*nnodes_per_element, 16)
                datai = view_dtype(datai2_, fdtype)
                nids_data = np.hstack([nids2, datai]).reshape(nelements, nnodes_per_element*17)
                data_out = np.hstack([eids_device2, cen_word_array, nids_data])
            else:  # pragma: no cover
                msg = f'element_name={self.element_name} element_type={self.element_type}'
                raise NotImplementedError(msg)
            assert data_out.size == ntotal, f'data_out.shape={data_out.shape} size={data_out.size}; ntotal={ntotal}'
            if is_op2_sort2:
                sort2_data[itime] = data_out
                continue
            op2_file.write(data_out)

            itable -= 1
            header = [size * ntotal,]

            op2_file.write(struct_i.pack(*header))
            op2_ascii.write('footer = %s\n' % header)
            new_result = False

        if is_op2_sort2:
            itable = self._write_sort2(op2_file, op2_ascii, itable, new_result, date,
                                       element_ids, sort2_data, size=size)
        return itable


class RealPlateStressArray(RealPlateArray, StressObject):
    def __init__(self, data_code, is_sort1, isubcase, dt):
        RealPlateArray.__init__(self, data_code, is_sort1, isubcase, dt)
        StressObject.__init__(self, data_code, isubcase)

    @property
    def headers(self) -> list[str]:
        fiber_dist = 'fiber_distance' if self.is_fiber_distance else 'fiber_curvature'
        ovm = 'von_mises' if self.is_von_mises else 'max_shear'
        headers = [fiber_dist, 'oxx', 'oyy', 'txy', 'angle', 'omax', 'omin', ovm]
        return headers


class RealPlateStrainArray(RealPlateArray, StrainObject):
    def __init__(self, data_code, is_sort1, isubcase, dt):
        RealPlateArray.__init__(self, data_code, is_sort1, isubcase, dt)
        StrainObject.__init__(self, data_code, isubcase)

    @property
    def headers(self) -> list[str]:
        fiber_dist = 'fiber_distance' if self.is_fiber_distance else 'fiber_curvature'
        ovm = 'von_mises' if self.is_von_mises else 'max_shear'
        headers = [fiber_dist, 'exx', 'eyy', 'exy', 'angle', 'emax', 'emin', ovm]
        return headers


def _get_plate_msg(self):
    von_mises = 'VON MISES' if self.is_von_mises else 'MAX SHEAR'

    if self.is_stress:
        if self.is_fiber_distance:
            quad_msg_temp = ['    ELEMENT              FIBER            STRESSES IN ELEMENT COORD SYSTEM         PRINCIPAL STRESSES (ZERO SHEAR)               \n',
                             '      ID      GRID-ID   DISTANCE        NORMAL-X      NORMAL-Y      SHEAR-XY      ANGLE        MAJOR         MINOR       %s \n' % von_mises]
            tri_msg_temp = ['  ELEMENT      FIBER               STRESSES IN ELEMENT COORD SYSTEM             PRINCIPAL STRESSES (ZERO SHEAR)                 \n',
                            '    ID.       DISTANCE           NORMAL-X       NORMAL-Y      SHEAR-XY       ANGLE         MAJOR           MINOR        %s\n' % von_mises]
        else:
            quad_msg_temp = ['    ELEMENT              FIBER            STRESSES IN ELEMENT COORD SYSTEM         PRINCIPAL STRESSES (ZERO SHEAR)               \n',
                             '      ID      GRID-ID  CURVATURE        NORMAL-X      NORMAL-Y      SHEAR-XY      ANGLE        MAJOR         MINOR       %s \n' % von_mises]
            tri_msg_temp = ['  ELEMENT      FIBER               STRESSES IN ELEMENT COORD SYSTEM             PRINCIPAL STRESSES (ZERO SHEAR)                 \n',
                            '    ID.      CURVATURE           NORMAL-X       NORMAL-Y      SHEAR-XY       ANGLE         MAJOR           MINOR        %s\n' % von_mises]

        oes1a = ' - OES1A' if self.table_name_str == 'OES1A' else ''
        cquad4_msg = [f'                         S T R E S S E S   I N   Q U A D R I L A T E R A L   E L E M E N T S   ( Q U A D 4 ){oes1a}\n'] + tri_msg_temp
        cquad8_msg = [f'                         S T R E S S E S   I N   Q U A D R I L A T E R A L   E L E M E N T S   ( Q U A D 8 ){oes1a}\n'] + tri_msg_temp
        cquadr_msg = [f'                        S T R E S S E S   I N   Q U A D R I L A T E R A L   E L E M E N T S   ( Q U A D R ){oes1a}\n'] + tri_msg_temp
        #cquadr_bilinear_msg = ['                         S T R E S S E S   I N   Q U A D R I L A T E R A L   E L E M E N T S   ( Q U A D R )        OPTION = BILIN  \n \n'] + quad_msg_temp
        cquad4_bilinear_msg = [f'                         S T R E S S E S   I N   Q U A D R I L A T E R A L   E L E M E N T S   ( Q U A D 4 ){oes1a}        OPTION = BILIN  \n \n'] + quad_msg_temp

        ctria3_msg = [f'                           S T R E S S E S   I N   T R I A N G U L A R   E L E M E N T S   ( T R I A 3 ){oes1a}\n'] + tri_msg_temp
        ctria6_msg = [f'                           S T R E S S E S   I N   T R I A N G U L A R   E L E M E N T S   ( T R I A 6 ){oes1a}\n'] + tri_msg_temp
        ctriar_msg = [f'                           S T R E S S E S   I N   T R I A N G U L A R   E L E M E N T S   ( T R I A R ){oes1a}\n'] + tri_msg_temp
    else:
        if self.is_fiber_distance:
            quad_msg_temp = ['    ELEMENT              STRAIN            STRAINS IN ELEMENT COORD SYSTEM         PRINCIPAL  STRAINS (ZERO SHEAR)               \n',
                             '      ID      GRID-ID   DISTANCE        NORMAL-X      NORMAL-Y      SHEAR-XY      ANGLE        MAJOR         MINOR       %s \n' % von_mises]
            tri_msg_temp = ['  ELEMENT      FIBER                STRAINS IN ELEMENT COORD SYSTEM             PRINCIPAL  STRAINS (ZERO SHEAR)                 \n',
                            '    ID.       DISTANCE           NORMAL-X       NORMAL-Y      SHEAR-XY       ANGLE         MAJOR           MINOR        %s\n' % von_mises]
        else:
            quad_msg_temp = ['    ELEMENT              STRAIN            STRAINS IN ELEMENT COORD SYSTEM         PRINCIPAL  STRAINS (ZERO SHEAR)               \n',
                             '      ID      GRID-ID   CURVATURE       NORMAL-X      NORMAL-Y      SHEAR-XY      ANGLE        MAJOR         MINOR       %s \n' % von_mises]
            tri_msg_temp = ['  ELEMENT      STRAIN               STRAINS IN ELEMENT COORD SYSTEM             PRINCIPAL  STRAINS (ZERO SHEAR)                 \n',
                            '    ID.       CURVATURE          NORMAL-X       NORMAL-Y      SHEAR-XY       ANGLE         MAJOR           MINOR        %s\n' % von_mises]

        cquad4_msg = ['                         S T R A I N S   I N   Q U A D R I L A T E R A L   E L E M E N T S   ( Q U A D 4 )\n'] + tri_msg_temp
        cquad8_msg = ['                         S T R A I N S   I N   Q U A D R I L A T E R A L   E L E M E N T S   ( Q U A D 8 )\n'] + tri_msg_temp
        cquadr_msg = ['                         S T R A I N S   I N   Q U A D R I L A T E R A L   E L E M E N T S   ( Q U A D R )\n'] + tri_msg_temp

        #cquadr_bilinear_msg = ['                           S T R A I N S   I N   Q U A D R I L A T E R A L   E L E M E N T S   ( Q U A D R )        OPTION = BILIN  \n \n'] + quad_msg_temp
        cquad4_bilinear_msg = ['                           S T R A I N S   I N   Q U A D R I L A T E R A L   E L E M E N T S   ( Q U A D 4 )        OPTION = BILIN  \n \n'] + quad_msg_temp

        cquadr_msg = ['                         S T R A I N S   I N   Q U A D R I L A T E R A L   E L E M E N T S   ( Q U A D R )\n'] + tri_msg_temp
        ctria3_msg = ['                             S T R A I N S   I N   T R I A N G U L A R   E L E M E N T S   ( T R I A 3 )\n'] + tri_msg_temp
        ctria6_msg = ['                             S T R A I N S   I N   T R I A N G U L A R   E L E M E N T S   ( T R I A 6 )\n'] + tri_msg_temp
        ctriar_msg = ['                             S T R A I N S   I N   T R I A N G U L A R   E L E M E N T S   ( T R I A R )\n'] + tri_msg_temp

    if self.element_type in [74, 83]:
        msg = ctria3_msg
        nnodes = 3
        cen = 'CEN/3'
    elif self.element_type == 33:
        msg = cquad4_msg
        nnodes = 4
        cen = 'CEN/4'
    #elif self.element_type == 228:
        #msg = cquadr_msg
        #nnodes = 4
        #cen = None # 'CEN/4'

    elif self.element_type == 144:
        msg = cquad4_bilinear_msg
        nnodes = 4
        cen = 'CEN/4'
    elif self.element_type in [82, 228]:  # CQUADR bilinear, CQUADR linear
        msg = cquadr_msg
        nnodes = 4
        cen = 'CEN/4'
    elif self.element_type == 64:  # CQUAD8
        msg = cquad8_msg
        nnodes = 4
        cen = 'CEN/8'
    elif self.element_type == 75:  # CTRIA6
        msg = ctria6_msg
        nnodes = 3
        cen = 'CEN/6'
    elif self.element_type in [70, 227]:
        # 70: CTRIAR bilinear
        # 227: CTRIAR linear
        msg = ctriar_msg
        nnodes = 3
        cen = 'CEN/3'
    else:  # pragma: no cover
        raise NotImplementedError(f'name={self.element_name} type={self.element_type}')
    return msg, nnodes, cen


def set_element_node_fiber_case(cls, data_code, is_sort1, isubcase,
                                nnodes, element_node, fiber_distance, data, times):
    assert element_node.ndim == 2, element_node.shape
    assert element_node.shape[1] == 2, element_node.shape
    assert fiber_distance.ndim == 1, fiber_distance.shape
    assert element_node[:, 0].min() > 0, element_node
    assert element_node[:, 1].min() == 0, element_node
    ntimes = data.shape[0]
    nlayers = data.shape[1]
    dt = times[0]
    obj = cls(data_code, is_sort1, isubcase, dt)
    obj.element_node = element_node
    obj.fiber_distance = fiber_distance
    obj.data = data

    #fiber_dist, oxx, oyy, txy, angle, majorP, minorP, ovm
    #assert data.shape[2] == 8, data.shape

    # nlayers: includes all plies
    # assumed 2 layers per node
    # a CTRIA3 has 1 node; a CQUAD4-144 has 4+1=5 nodes (centroid is included)
    # nelements should be the *actual* number of elements, not the size of element_node
    #
    # TODO: element_node should not contain duplicates?
    nelements = nlayers // (nnodes * 2)
    assert nelements >= 1, nelements

    obj.ntimes = ntimes
    obj.ntotal = nnodes
    obj.nelements = nelements
    obj._times = times
    obj.nnodes = nnodes
    #obj.update_data_components()
    return obj
