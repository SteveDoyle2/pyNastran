from __future__ import annotations
import copy
from itertools import count
from typing import TextIO
import numpy as np

from pyNastran.utils.numpy_utils import integer_types
from pyNastran.op2.op2_interface.write_utils import write_caller
from pyNastran.op2.result_objects.op2_objects import BaseElement, get_times_dtype
from pyNastran.op2.result_objects.utils_pandas import build_dataframe_transient_header
from pyNastran.f06.f06_formatting import (
    write_float_13e, write_floats_13e_long, _eigenvalue_header)
from pyNastran.op2.op2_interface.write_utils import (
    set_table3_field, get_title_subtitle_label,
    struct_size, pack_markers, pack_record, pack_table4_header)
from pyNastran.bdf import MAX_32_BIT_INT
from pyNastran.op2.errors import SixtyFourBitError
from pyNastran.op2.tables.oes_stressStrain.real.oes_objects import slice_eids_by_index
from pyNastran.op2.writer.utils import fix_table3_types
from pyNastran.op2.result_objects.op2_objects import set_as_sort1


TABLE_NAME_TO_TABLE_CODE = {
    'ONRGY1': 18,
    'ONRGY2': 18,
    'OKE1': 18,
}
element_name_to_element_type = {
    'CROD': 1,
    'CBEAM': 2,
    'CTUBE': 3,
    'CSHEAR': 4,
    'CONROD': 10,

    'CELAS1': 11,
    'CELAS2': 12,
    'CELAS3': 13,
    'CELAS4': 14,

    'CDAMP1': 20,
    'CDAMP2': 21,
    'CDAMP3': 22,
    'CDAMP4': 23,

    'CVISC': 24,
    'CONM1': 28,
    'CONM2': 29,

    'CQUAD4': 33,
    'CQUAD4-33': 33,
    'CBAR': 34,
    'CTETRA': 39,
    'CQUAD8': 64,
    'CHEXA': 67,
    'CPENTA': 68,
    'CBEND': 69,
    'CTRIAR': 70,
    'CTRIA3': 74,
    'CTRIA6': 75,
    'CQUADR': 82,
    'CBAR-100': 100,
    'CBUSH': 102,
    'CQUAD4-144': 144,
    'CPYRAM': 255,
}


class RealEnergyArray(BaseElement):
    """
    ::

                                E L E M E N T   S T R A I N   E N E R G I E S

      ELEMENT-TYPE = QUAD4     * TOTAL ENERGY OF ALL ELEMENTS IN PROBLEM   = 9.817708E+08
      SUBCASE               1  * TOTAL ENERGY OF ALL ELEMENTS IN SET     1 = 4.192036E+08

         ELEMENT-ID   STRAIN-ENERGY  PERCENT OF TOTAL  STRAIN-ENERGY-DENSITY
                 12   2.291087E+07        2.3336            2.291087E+02
                 13   1.582968E+07        1.6124            1.055312E+02
                 14   6.576075E+07        6.6982            3.288037E+02
    """
    def __init__(self, data_code, is_sort1: bool, isubcase: int, dt):
        self.element_type = None
        self.element_name = None
        BaseElement.__init__(self, data_code, isubcase)
        #self.code = [self.format_code, self.sort_code, self.s_code]

        #self.ntimes = 0  # or frequency/mode
        #self.ntotal = 0
        self.nelements = 0  # result specific
        self.itime = None
        self.itotal2 = 0
        #self.element_name_count = {}
        self.dt_temp = None

        #if is_sort1:
            #pass
        #else:
            #raise NotImplementedError('SORT2')

    def _element_masks(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """
        Gets the masks for the element array, which is (ntimes, ntotal).

        Each row (time) is:
            [eid1, eid2, ..., eidn, 100000000 (total), pad, pad, ...]
        The element ids may change from time to time (e.g., an ESE
        threshold), so rows are padded out to max(ntotal) with 0
        ('' for DMIG, which has string ids and no total row).

        Returns
        -------
        element : (ntimes, ntotal) array
        is_element : (ntimes, ntotal) bool array
            True for actual elements (not the total or padding)
        is_total : (ntimes, ntotal) bool array
            True for the total row (eid=100000000)
        """
        element = np.asarray(self.element)
        if element.dtype.kind in 'US':
            # DMIG
            is_total = np.zeros(element.shape, dtype='bool')
            is_element = (element != '')
        else:
            is_total = (element == 100000000)
            is_element = (element != 0) & ~is_total
        return element, is_element, is_total

    def _get_nelements(self) -> int:
        """the actual number of elements (no total/padding) over all times"""
        element, is_element, unused_is_total = self._element_masks()
        return len(np.unique(element[is_element]))

    def slice_by_element_id(self, eids: np.ndarray,
                            assume_exists: bool=False, inplace: bool=False):
        """
        Slices the result by element id.  The total row (eid=100000000)
        is kept for each time; its values are not updated (they're still
        the total of all the elements), so 'percent' is still relative
        to the original total.
        """
        element, is_element, is_total = self._element_masks()
        data = np.asarray(self.data)
        ntimes, unused_ntotal, nresults = data.shape

        uelement = np.unique(element[is_element])
        if len(uelement) == 0:
            # there are no elements, just the total row
            # (e.g., every element is below the ESE threshold)
            eids = uelement
            neid2 = 0
        else:
            eids, unused_ieid, neid2 = slice_eids_by_index(uelement, eids, assume_exists)

        # the element ids can vary by time, so we slice each time
        # and left-justify the results:
        #    [eid1, ..., eidn, 100000000 (total), pad, pad, ...]
        is_kept = is_element & np.isin(element, eids)
        has_total = is_total.any(axis=1)
        nkept = is_kept.sum(axis=1)
        ncolumns = int((nkept + has_total).max())

        pad = '' if element.dtype.kind in 'US' else 0
        element2 = np.full((ntimes, ncolumns), pad, dtype=element.dtype)
        data2 = np.zeros((ntimes, ncolumns, nresults), dtype=data.dtype)
        for itime in range(ntimes):
            icolumn = np.where(is_kept[itime, :])[0]
            ncolumn = len(icolumn)
            element2[itime, :ncolumn] = element[itime, icolumn]
            data2[itime, :ncolumn, :] = data[itime, icolumn, :]
            if has_total[itime]:
                itotal = np.where(is_total[itime, :])[0][0]
                element2[itime, ncolumn] = element[itime, itotal]
                data2[itime, ncolumn, :] = data[itime, itotal, :]

        obj = self if inplace else copy.deepcopy(self)
        obj.element = element2
        obj.data = data2
        obj.nelements = neid2
        return obj

    def linear_combination(self, factor: float,
                           data: np.ndarray | None=None,
                           update: bool=True) -> None:
        """
        Only supports resetting the data (factor=0.0, data=None).

        Energy is quadratic in the load, so it can't be accumulated one
        case at a time; use ``linear_combination_from_tables``.
        """
        if factor == 0.0 and data is None:
            self.data *= 0.
            return
        raise NotImplementedError(
            f'{self.class_name} is quadratic in the load and the rows can differ '
            'by subcase; use linear_combination_from_tables')

    def linear_combination_from_tables(self, tables: list[RealEnergyArray],
                                       factors: list[float],
                                       update: bool=True) -> None:
        """
        self = combination of the tables for the load u = sum(factor_i * u_i)

        Energy is quadratic in the displacement, U = 1/2 u^T K u, so the
        energies can't be summed linearly (U(2u) = 4 U(u)).  sqrt(U) is a
        seminorm, so per element (and for the total row):

            sqrt(U) <= sum(|factor_i| * sqrt(U_i))
            U       ~= (sum(|factor_i| * sqrt(U_i)))^2

        An ESE threshold (THRESH) or SET drops different elements in
        different subcases/times, so tables can have a different number of
        rows.  Every time step of every table is aligned with
        align_energy_tables, so self has common rows (the elements in any
        table/time; 0 where a table doesn't have the element) and _ntotals is
        the same for every time (same approach as
        RealGridPointForcesArray.linear_combination_from_tables).

        Parameters
        ----------
        tables : list[RealEnergyArray]
            the tables to combine; must have the same number of times
        factors : list[float]
            the load case combination factors
        update : bool; default=True
            unused (energy has no derived components)

        Notes
        -----
        - Exact when an element's deformations in every case are
          proportional with the same sign after applying the factor (e.g., a
          cantilever bending the same way under both loads).  Otherwise it is
          an upper bound (conservative); the true value needs the cross terms
          u_i^T K u_j, which aren't in the op2.  A linear sum is wrong for any
          factor != 1 and unconservative for in-phase loads.
        - A missing element is taken as 0 (it was below the threshold).  Its
          cross term is lost too, so a combined element that was dropped in
          one case can be low (e.g., 0.0052% + 0.1% elements -> -17%).
        - Strain-energy density is combined the same way (it is U / volume).
          The total row density (NaN) stays NaN.
        - The total row (eid=100000000) is min(combined total row, sum of the
          combined elements); both are upper bounds when no elements were
          dropped.  With a threshold, the element sum misses the dropped
          elements, so the total can be slightly low.
        - The percent column is recomputed relative to that total (the sum
          of the elements if there is no total row; e.g., DMIG).
        - Negative energies (e.g., negative CELAS stiffness) keep their sign:
          sqrt(U_i) -> sign(U_i) * sqrt(|U_i|).
        """
        assert len(tables) == len(factors), f'ntables={len(tables)} nfactors={len(factors)}'
        element, data = align_energy_tables(tables)
        ntimes, ntotal = data.shape[1:3]

        abs_factors = np.abs(np.asarray(factors, dtype='float64'))
        energy_density = data[:, :, :, [0, 2]].astype('float64')
        sqrt_sum = np.einsum('i,itjk->tjk', abs_factors,
                             np.sign(energy_density) * np.sqrt(np.abs(energy_density)))
        energy_density = np.sign(sqrt_sum) * sqrt_sum ** 2
        energy = energy_density[:, :, 0]

        is_total = (element == 100000000)
        total = energy[:, ~is_total].sum(axis=1)
        if is_total.any():
            # both are upper bounds (if no elements were dropped); take the
            # tighter one.  The element sum is usually tighter because each
            # element's deformation is closer to proportional than the
            # whole model's is.
            total = np.minimum(energy[:, is_total][:, 0], total)
            energy[:, is_total] = total[:, None]
        with np.errstate(divide='ignore', invalid='ignore'):
            percent = np.where(total[:, None] != 0., 100. * energy / total[:, None], 0.)

        self.data = np.zeros((ntimes, ntotal, 3), dtype=self.data.dtype)
        self.data[:, :, 0] = energy
        self.data[:, :, 1] = percent
        self.data[:, :, 2] = energy_density[:, :, 1]
        self._set_common_rows(element)
        if isinstance(tables[0].etotpos, float):
            self.etotpos = float(total[0])
            self.etotneg = 0.
        else:
            self.etotpos = total
            self.etotneg = np.zeros(ntimes, dtype=total.dtype)

    def update_data_components(self) -> None:
        """energy has no derived components"""
        return

    def make_rows_common(self) -> None:
        """
        Aligns every time step (mode/frequency/load step) to the same rows
        (elements) in place, so element[itime] is identical for every itime
        (0 where the time didn't have the element; e.g., an ESE threshold).
        Same alignment as ``linear_combination_from_tables``.
        """
        element, data = align_energy_tables([self])
        self.data = data[0].astype(self.data.dtype, copy=False)
        self._set_common_rows(element)

    def _set_common_rows(self, element: np.ndarray) -> None:
        """sets the (ntotal,) element for every time"""
        ntimes, ntotal = self.data.shape[:2]
        self.element = np.repeat(element[None, :], ntimes, axis=0)
        self._ntotals = [ntotal] * ntimes
        self.ntotal = ntotal
        self.nelements = self._get_nelements()

    @property
    def is_real(self) -> bool:
        return True

    @property
    def is_complex(self) -> bool:
        return False

    def _reset_indices(self) -> None:
        self.itotal = 0
        self.ielement = 0

    def build(self):
        """sizes the vectorized attributes of the RealStrainEnergyArray"""
        del self.dt_temp

        #print(self._ntotals)
        assert self.ntimes > 0, 'ntimes=%s' % self.ntimes
        assert self.nelements > 0, 'nelements=%s' % self.nelements
        assert self.ntotal > 0, 'ntotal=%s' % self.ntotal
        self.ntotal = max(self._ntotals)
        #if max(self._ntotals) != min(self._ntotals):
            #raise RuntimeError('variable length in RealStrainEnergyArray')

        #self.names = []
        #self.nelements = self.ntotal // self.ntimes
        self.nelements = self.ntotal
        self.itime = 0
        self.ielement = 0
        self.itotal = 0
        #self.itotal2 = 0
        #self.ntimes = 0
        #self.nelements = 0

        #print("ntimes=%s nelements=%s ntotal=%s" % (self.ntimes, self.nelements, self.ntotal))
        dtype, idtype, fdtype = get_times_dtype(self.nonlinear_factor, self.size, self.analysis_fmt)
        self.build_data(dtype, idtype, fdtype)

    def build_data(self, dtype, idtype, fdtype):
        """actually performs the build step"""
        self._times = np.zeros(self.ntimes, dtype=self.analysis_fmt)
        #self.element = np.zeros(self.nelements, dtype='int32')
        #if dtype in 'DMIG':
        #print(self.element_name, self.element_type)
        if self.element_name == 'DMIG':
            self.element = np.zeros((self.ntimes, self.nelements), dtype='|U8')
        else:
            self.element = np.zeros((self.ntimes, self.nelements), dtype=idtype)
        #self.element_data_type = empty(self.nelements, dtype='|U8')

        #[energy, percent, density]
        assert isinstance(self.ntimes, integer_types), self.ntimes
        assert isinstance(self.ntotal, integer_types), self.ntotal
        self.data = np.zeros((self.ntimes, self.nelements, 3), dtype=fdtype)

    def build_dataframe(self):
        """
        major-axis - the axis

        mode              1     2   3
        freq              1.0   2.0 3.0
        ElementID Item
        1         T1
                  T2
                  ...

        major_axis / top = [
            [1, 2, 3],
            [1.0, 2.0, 3.0]
        ]
        minor_axis / headers = [ese, %, sed]
        name = mode
        """
        import pandas as pd
        #print(''.join(self.get_stats()))
        #print(self.element)
        #print(self.data)
        headers = self.get_headers()
        ntimes = self.element.shape[0]
        nelements = self.element.shape[1]

        element = self.element.ravel()
        if element.dtype.kind in 'iu':
            # int32 or int64 (64-bit op2); 0 is padding (see _element_masks)
            compare = 0
        else:
            # unicode
            #value = value.tolist()

            element = np.asarray(element, dtype='|U8')
            compare = ''

        #print('ntimes=%s' % ntimes)
        if ntimes == 1:
            column_names, column_values = build_dataframe_transient_header(self)
            # Static     strain_energy    percent  strain_energy_density
            # ElementID
            # 6               0.375997   0.878471               1.503990
            # 7               0.462838   1.081362               1.851350
            # 16              0.590421   1.379446               0.590421
            # 17              1.399199   3.269053               0.932799
            # 23              8.086797  18.893791               8.086797
            # 100000000      10.915252  25.502123                    NaN
            self.data_frame = pd.DataFrame(self.data[0], columns=headers, index=element)
            self.data_frame.index.name = 'ElementID'
            self.data_frame.columns.names = ['Static']
        else:
            # we can get into this in a linear case
            # F:\work\pyNastran\examples\Dropbox\move_tpl\setp04.op2

            #nvalues = ntimes * nelements

            #if self.nonlinear_factor not in (None, np.nan):
            column_names, column_values = build_dataframe_transient_header(self)
            #column_names = column_names[0]
            #column_values = column_values[0]

            column_values2 = []
            for value in column_values:
                values2 = []
                for valuei in value:
                    values = np.ones(nelements) * valuei
                    values2.append(values)
                values3 = np.vstack(values2).ravel()
                column_values2.append(values3)
            df1 = pd.DataFrame(column_values2).T
            df1.columns = column_names

            df2 = pd.DataFrame(element)
            df2.columns = ['ElementID']

            dfs = [df2]
            for i, header in enumerate(headers):
                df = pd.DataFrame(self.data[:, :, i].ravel())
                df.columns = [header]
                dfs.append(df)
            # long format: column_names (e.g., Mode/Freq/Eigenvalue/Radians) are
            # already the leading column labels; a flat Index has one level, so
            # columns.names = column_names failed (and printed) for every
            # multi-name case (same as ComplexStrainEnergyArray)
            self.data_frame = df1.join(dfs)

            # remove empty rows
            assert self.data_frame is not None
            self.data_frame = self.data_frame[self.data_frame.ElementID != compare]

    @classmethod
    def add_static_case(cls, table_name, element_name, element, data, isubcase,
                        is_sort1=True, is_random=False, is_msc=True,
                        random_code=0, title='', subtitle='', label=''):
        assert len(element.shape) == 1, element.shape
        assert data.shape[0] == 1, data.shape
        assert data.shape[2] == 1, data.shape

        analysis_code = 1  # static
        data_code = oee_data_code(table_name, analysis_code,
                                  is_sort1=is_sort1, is_random=is_random,
                                  random_code=random_code,
                                  title=title, subtitle=subtitle, label=label,
                                  is_msc=is_msc)
        #data_code['loadIDs'] = [0] # TODO: ???
        nmodes = data.shape[0]
        assert data.ndim == 3, data.shape
        assert nmodes == 1, data.shape
        # etot: total strain energy per time step (sum over elements)
        etot = data.sum(axis=1).ravel()
        assert len(etot) == nmodes, etot
        data_code['etotpos'] = etot
        data_code['etotneg'] = etot * 0.
        data_code['lsdvmns'] = [0]  # TODO: ???
        data_code['data_names'] = []

        # I'm only sure about the 1s in the strains and the
        # corresponding 0s in the stresses.
        #if is_stress:
            #data_code['stress_bits'] = [0, 0, 0, 0]
            #data_code['s_code'] = 0
        #else:
            #data_code['stress_bits'] = [0, 1, 0, 1]
            #data_code['s_code'] = 1  # strain?
        ename_up = element_name.upper()
        # ONRGY1 OP2 Table 3 stores Nastran short names (e.g., 'QUAD4', 'BUSH', 'TETRA').
        onr_name_map = {
            'CROD': 'ROD', 'CBEAM': 'BEAM', 'CTUBE': 'TUBE', 'CSHEAR': 'SHEAR',
            'CELAS1': 'ELAS1', 'CELAS2': 'ELAS2', 'CELAS3': 'ELAS3', 'CELAS4': 'ELAS4',
            'CDAMP1': 'DAMP1', 'CDAMP2': 'DAMP2', 'CDAMP3': 'DAMP3', 'CDAMP4': 'DAMP4',
            'CVISC': 'VISC', 'CQUAD4': 'QUAD4', 'CQUAD4-33': 'QUAD4', 'CQUAD4-144': 'QUAD4',
            'CBAR': 'BAR', 'CBAR-100': 'BAR', 'CTETRA': 'TETRA', 'CQUAD8': 'QUAD8',
            'CHEXA': 'HEXA', 'CPENTA': 'PENTA', 'CBEND': 'BEND', 'CTRIAR': 'TRIAR',
            'CTRIA3': 'TRIA3', 'CTRIA6': 'TRIA6', 'CQUADR': 'QUADR', 'CBUSH': 'BUSH',
            'CPYRAM': 'PYRAM',
        }
        onr_ename = onr_name_map.get(ename_up, ename_up)
        element_type = element_name_to_element_type.get(
            ename_up, element_name_to_element_type.get('C' + ename_up, 0)
        )
        data_code['element_name'] = onr_ename
        data_code['element_type'] = element_type
        #data_code['load_set'] = 1

        ntimes = data.shape[0]
        nnodes = data.shape[1]
        dt = None
        obj = cls(data_code, is_sort1, isubcase, dt)
        nelements = len(element)
        obj.element = element.reshape(1, nelements)

        # [energy, percent, density]
        ntimes = 1
        obj.data = np.full((ntimes, nelements+1, 3), np.nan, dtype=data.dtype)
        # Squeeze trailing axis: (ntimes, neids, 1) -> (ntimes, neids)
        energy = data[:, :, 0]
        energy = data[:, :, 0]
        total = energy.sum()
        obj.data[:, :-1, 0] = energy
        percent = energy / total
        obj.data[:, :-1, 1] = percent
        obj.data[:, -1, 0] = total
        obj.data[:, -1, 1] = percent.sum(axis=1)

        obj.ntimes = ntimes
        obj.ntotal = nnodes
        obj._times = [None]
        obj.is_built = True
        return obj

    @classmethod
    def _build_energy_case(cls, table_name: str, element_name: str,
                           element: np.ndarray, data: np.ndarray, isubcase: int,
                           analysis_code: int, data_code_extra: dict,
                           times_arr: np.ndarray,
                           *,
                           total_energy: np.ndarray | None = None,
                           is_sort1: bool = True, is_random: bool = False,
                           is_msc: bool = True, random_code: int = 0,
                           title: str = '', subtitle: str = '', label: str = ''):
        element_arr = np.asarray(element)
        data_arr = np.asarray(data)
        assert data_arr.ndim == 3, data_arr.shape
        ntimes = data_arr.shape[0]
        nelements = data_arr.shape[1]
        assert data_arr.shape[2] in (1, 3), data_arr.shape

        data_code = oee_data_code(
            table_name, analysis_code,
            is_sort1=is_sort1, is_random=is_random,
            random_code=random_code,
            title=title, subtitle=subtitle, label=label,
            is_msc=is_msc)
        data_code['num_wide'] = 4
        data_code.update(data_code_extra)

        ename_up = element_name.upper()
        # ONRGY1 OP2 Table 3 stores Nastran short names (e.g., 'QUAD4', 'BUSH', 'TETRA').
        onr_name_map = {
            'CROD': 'ROD', 'CBEAM': 'BEAM', 'CTUBE': 'TUBE', 'CSHEAR': 'SHEAR',
            'CELAS1': 'ELAS1', 'CELAS2': 'ELAS2', 'CELAS3': 'ELAS3', 'CELAS4': 'ELAS4',
            'CDAMP1': 'DAMP1', 'CDAMP2': 'DAMP2', 'CDAMP3': 'DAMP3', 'CDAMP4': 'DAMP4',
            'CVISC': 'VISC', 'CQUAD4': 'QUAD4', 'CQUAD4-33': 'QUAD4', 'CQUAD4-144': 'QUAD4',
            'CBAR': 'BAR', 'CBAR-100': 'BAR', 'CTETRA': 'TETRA', 'CQUAD8': 'QUAD8',
            'CHEXA': 'HEXA', 'CPENTA': 'PENTA', 'CBEND': 'BEND', 'CTRIAR': 'TRIAR',
            'CTRIA3': 'TRIA3', 'CTRIA6': 'TRIA6', 'CQUADR': 'QUADR', 'CBUSH': 'BUSH',
            'CPYRAM': 'PYRAM',
        }
        onr_ename = onr_name_map.get(ename_up, ename_up)
        element_type = element_name_to_element_type.get(
            ename_up, element_name_to_element_type.get('C' + ename_up, 0)
        )
        data_code['element_name'] = onr_ename
        data_code['element_type'] = element_type

        if data_arr.shape[2] == 3:
            energy = data_arr[:, :, 0]
            etot = np.asarray(total_energy, dtype=data_arr.dtype).ravel() if total_energy is not None else energy.sum(axis=1)
            data_out = data_arr
            elem_out = (
                np.broadcast_to(element_arr.reshape(1, nelements), (ntimes, nelements)).copy()
                if element_arr.ndim == 1
                else element_arr
            )
            ntotal = nelements
        else:
            assert element_arr.ndim == 1 and len(element_arr) == nelements, (element_arr.shape, data_arr.shape)
            energy = data_arr[:, :, 0]
            etot = np.asarray(total_energy, dtype=data_arr.dtype).ravel() if total_energy is not None else energy.sum(axis=1)
            data_out = np.full((ntimes, nelements + 1, 3), np.nan, dtype=data_arr.dtype)
            data_out[:, :-1, 0] = energy
            denom = np.where(etot != 0.0, etot, 1.0)[:, None]
            percent = np.where(etot[:, None] != 0.0, energy / denom, 0.0)
            data_out[:, :-1, 1] = percent
            data_out[:, -1, 0] = etot
            data_out[:, -1, 1] = percent.sum(axis=1)
            elem_row = np.concatenate([element_arr, np.array([100000000], dtype=element_arr.dtype)])
            elem_out = np.broadcast_to(elem_row.reshape(1, nelements + 1), (ntimes, nelements + 1)).copy()
            ntotal = nelements + 1

        data_code['etotpos'] = etot
        data_code['etotneg'] = np.zeros_like(etot)

        dt = times_arr[0] if len(times_arr) else None
        obj = cls(data_code, is_sort1, isubcase, dt)
        obj.element = elem_out
        obj.data = data_out
        obj.ntimes = ntimes
        obj.nelements = nelements
        obj.ntotal = ntotal
        obj._times = np.asarray(times_arr)
        obj.is_built = True
        return obj

    @classmethod
    def add_modal_case(cls, table_name, element_name, element, data, isubcase,
                       modes, eigns, cycles,
                       *, total_energy=None,
                       is_sort1=True, is_random=False, is_msc=True,
                       random_code=0, title='', subtitle='', label=''):
        modes_arr = np.asarray(modes)
        eigns_arr = np.asarray(eigns)
        cycles_arr = np.asarray(cycles)
        extra = {
            'nonlinear_factor': int(modes_arr[0]) if len(modes_arr) else 1,
            'name': 'mode',
            'data_names': ['mode', 'eign', 'mode_cycle'],
            'mode': int(modes_arr[0]) if len(modes_arr) else 1,
            'eign': float(eigns_arr[0]) if len(eigns_arr) else 0.0,
            'mode_cycle': float(cycles_arr[0]) if len(cycles_arr) else 0.0,
        }
        obj = cls._build_energy_case(
            table_name, element_name, element, data, isubcase,
            analysis_code=2, data_code_extra=extra, times_arr=modes_arr,
            total_energy=total_energy,
            is_sort1=is_sort1, is_random=is_random, is_msc=is_msc,
            random_code=random_code, title=title, subtitle=subtitle, label=label)
        obj.modes = modes_arr
        obj.eigns = eigns_arr
        obj.mode_cycles = cycles_arr
        return obj

    @classmethod
    def add_transient_case(cls, table_name, element_name, element, data, isubcase,
                           times,
                           *, total_energy=None,
                           is_sort1=True, is_random=False, is_msc=True,
                           random_code=0, title='', subtitle='', label=''):
        times_arr = np.asarray(times)
        extra = {
            'nonlinear_factor': float(times_arr[0]) if len(times_arr) else 0.0,
            'name': 'time',
            'data_names': ['time'],
            'time': float(times_arr[0]) if len(times_arr) else 0.0,
        }
        obj = cls._build_energy_case(
            table_name, element_name, element, data, isubcase,
            analysis_code=6, data_code_extra=extra, times_arr=times_arr,
            total_energy=total_energy,
            is_sort1=is_sort1, is_random=is_random, is_msc=is_msc,
            random_code=random_code, title=title, subtitle=subtitle, label=label)
        obj.times = times_arr
        return obj

    @classmethod
    def add_freq_case(cls, table_name, element_name, element, data, isubcase,
                      freqs,
                      *, total_energy=None,
                      is_sort1=True, is_random=False, is_msc=True,
                      random_code=0, title='', subtitle='', label=''):
        freqs_arr = np.asarray(freqs)
        extra = {
            'nonlinear_factor': float(freqs_arr[0]) if len(freqs_arr) else 0.0,
            'name': 'freq',
            'data_names': ['freq'],
            'freq': float(freqs_arr[0]) if len(freqs_arr) else 0.0,
        }
        obj = cls._build_energy_case(
            table_name, element_name, element, data, isubcase,
            analysis_code=5, data_code_extra=extra, times_arr=freqs_arr,
            total_energy=total_energy,
            is_sort1=is_sort1, is_random=is_random, is_msc=is_msc,
            random_code=random_code, title=title, subtitle=subtitle, label=label)
        obj.freqs = freqs_arr
        return obj

    def __eq__(self, table):  # pragma: no cover
        return self.assert_equal(table)

    def assert_equal(self, table, rtol=1.e-5, atol=1.e-8):
        self._eq_header(table)
        assert self.is_sort1 == table.is_sort1

        if not np.array_equal(self.element, table.element):
            assert self.element.shape == table.element.shape, 'element shape=%s table.shape=%s' % (self.element.shape, table.element.shape)
            msg = 'table_name=%r class_name=%s\n' % (self.table_name, self.__class__.__name__)
            msg += '%s\n' % str(self.code_information())
            msg += 'itime: eid1 eid2\n'

            i = 0
            for itime in range(self.ntimes):
                for eid1, eid2 in zip(self.element[itime, :], table.element[itime, :]):
                    msg += '%s: %s %s\n' % (itime, eid1, eid2)
                    if eid1 != eid2 and np.isnan(eid1):
                        i += 1
                        if i > 10:
                            print(msg)
                        raise ValueError(msg)
            if i > 0:
                raise ValueError(msg)


        if not np.array_equal(self.data, table.data):
            msg = 'table_name=%r class_name=%s\n' % (self.table_name, self.__class__.__name__)
            msg += '%s\n' % str(self.code_information())
            i = 0
            for itime in range(self.ntimes):
                for ielem, eid in enumerate(self.element[itime, :]):
                    t1 = self.data[itime, ielem, :]
                    t2 = table.data[itime, ielem, :]
                    (energyi1, percenti1, densityi1) = t1
                    (energyi2, percenti2, densityi2) = t2

                    if np.isnan(densityi1) or not np.isfinite(densityi1):
                        if not np.array_equal(t1[:2], t2[:2]):
                            msg += (
                                '%s (%s, %s)\n'
                                '%s (%s, %s)\n' % (
                                    eid, energyi1, percenti1,
                                    ' ' * len(str(eid)),
                                    energyi2, percenti2,
                                ))
                            i += 1
                            if i > 10:
                                print(msg)
                                raise ValueError(msg)
                    elif not np.array_equal(t1, t2):
                        msg += (
                            '%s (%s, %s, %s)\n'
                            '%s (%s, %s, %s)\n' % (
                                eid, energyi1, percenti1, densityi1,
                                ' ' * len(str(eid)),
                                energyi2, percenti2, densityi2,
                            ))
                        i += 1
                        if i > 10:
                            print(msg)
                            raise ValueError(msg)
                #print(msg)
                if i > 0:
                    raise ValueError(msg)
        return True

    def add_sort1(self, dt, eid, energyi, percenti, densityi):
        """unvectorized method for adding SORT1 transient data"""
        assert self.sort_method == 1, self
        #itime = self.itime // self.nelement_types
        assert (isinstance(eid, int) and eid > 0) or isinstance(eid, bytes), 'dt=%s eid=%s' % (dt, eid)
        itime = self.itime
        self._times[itime] = dt
        self.element[itime, self.ielement] = eid

        if self.element_name == 'DMIG':
            if not np.isnan(densityi):
                raise RuntimeError(
                    f'{self.class_name}: itime={self.itime} ielement={self.ielement}; '
                    f'dt={dt} eid={eid} energyi={energyi} percenti={percenti} densityi={densityi}')
            self.data[itime, self.ielement, :] = [energyi, percenti, np.nan]
        else:
            try:
                #self.element_data_type[self.ielement] = etype
                self.data[itime, self.ielement, :] = [energyi, percenti, densityi]
            except (ValueError, IndexError):
                print(f'{self.class_name}: itime={self.itime} ielement={self.ielement}; '
                    f'dt={dt} eid={eid} energyi={energyi} percenti={percenti} densityi={densityi}')
                raise
        self.ielement += 1
        self.itotal += 1

    def finalize(self):
        # build() sizes the arrays with nelements=max(ntotal), which
        # includes the total row (eid=100000000); nelements is the
        # *actual* number of elements
        self.nelements = self._get_nelements()
        self.set_as_sort1()

    def set_as_sort1(self):
        """changes the table into SORT1"""
        set_as_sort1(self)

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
            msg.append('  type=%s element_name=%r ntimes=%i nelements=%i\n'
                       % (self.__class__.__name__, self.element_name, ntimes, nelements))
            ntimes_word = 'ntimes'
        else:
            msg.append('  type=%s element_name=%r nelements=%i\n'
                       % (self.__class__.__name__, self.element_name, nelements))
            ntimes_word = '1'
        headers = self.get_headers()
        n = len(headers)
        msg.append(f'  etotpos={self.etotpos}; etotneg={self.etotneg}; thresh={self.thresh}\n')
        msg.append(f'  element: [{ntimes_word:s}, nelements]; eid=100000000 -> total\n')
        msg.append('  data: [%s, nelements, %i] where %i=[%s]\n' % (ntimes_word, n, n, str(', '.join(headers))))
        msg.append(f'  data.shape = {self.data.shape}\n')
        #msg.append('  element type: %s\n' % self.element_type)
        #msg.append('  element name: %s\n' % self.element_name)
        msg += self.get_data_code()
        return msg

    def write_csv(self, csv_file: TextIO,
                  is_exponent_format: bool=False,
                  is_mag_phase: bool=False, is_sort1: bool=True,
                  write_header: bool=True):
        """
        Strain Energy Table
        -------------------
        Flag, SubcaseID, iTime,       Eid, BLANK, BLANK,  StrainEnergy,     Percent, StrainEnergyDensity, BLANK, BLANK, BLANK
        14,           1,     0,        14,     0,     0,  1.861520E-01,  3.7039E+01,        1.861519E+00,     0,     0,     0
        14,           1,     0,        15,     0,     0,  1.285691E-01,  2.5383E+01,        1.285691E+00,     0,     0,     0
        14,           1,     0, 100000000,     0,     0,  3.147211E-01,  6.2422E+01,                 NAN,     0,     0,     0
        14,           1,     1,        14,     0,     0,  1.944612E-03,  3.8224E-01,        1.944612E-02,     0,     0,     0
        14,           1,     1,        15,     0,     0,  8.724089E-03,  1.7818E+00,        8.724089E-02,     0,     0,     0
        14,           1,     1, 100000000,     0,     0,  1.066870E-02,  2.1740E+00,                 NAN,     0,     0,     0
        14,           1,     2,        14,     0,     0,  2.729307E-02,  5.4615E+00,        2.729307E-01,     0,     0,     0
        14,           1,     2,        15,     0,     0,  2.109067E-01,  4.2134E+01,        2.109067E+00,     0,     0,     0

        """
        name = str(self.__class__.__name__)
        if write_header:
            csv_file.write('# %s\n' % name)
            #'                                    ELEMENT-ID                  STRAIN-ENERGY     PERCENT OF TOTAL    STRAIN-ENERGY-DENSITY\n'
            headers = ['Flag', 'SubcaseID', 'iTime', 'Eid', 'BLANK', 'BLANK', 'StrainEnergy',
                       'Percent', 'StrainEnergyDensity', 'BLANK', 'BLANK', 'BLANK']
            csv_file.write('# ' + ','.join(headers) + '\n')

        flag = 14  # strain energy
        isubcase = self.isubcase
        #times = self._times

        # write the csv
        ntimes = self.data.shape[0]
        eids = self.element
        eid_len = len(str(eids.max()))

        #zero = ' 0.000000E+00'

        ntimes = self.data.shape[0]

        #etype = self.element_data_type
        for itime in range(ntimes):
            #dt = self._times[itime]  # TODO: rename this...
            #header = _eigenvalue_header(self, header, itime, ntimes, dt)
            #total_energy = 0.
            #total_set_energy = 0.

            eids = self.element[itime, :]
            # energy, percent, density
            energy = self.data[itime, :, 0]
            percent = self.data[itime, :, 1]
            density = self.data[itime, :, 2]

            #itotal = np.where(eids == 100000000)[0][0]
            #total_energy = self.data[:, :, 0].sum()
            #total_set_energy = energy.sum()
            #total_set_energy = energy[itotal]
            #total_percent = percent.sum()

            #msg_temp2 = [msg_temp % (self.element_name, total_energy, itime + 1, total_set_energy)]
            #csv_file.write(''.join(header + msg_temp2))

            #fmt1 = ' ' * 36 + '%10s         %-13s                 %.4f             %s\n'
            #fmt1_nan = ' ' * 36 + '%10s         %-13s                 %.4f             %s\n'
            fmt = f'{flag}, {isubcase}, {itime}, %{eid_len}d, 0, 0, %s, %s, %s, 0, 0, 0\n'

            # headers = ['Flag', 'SubcaseID', 'iTime', 'Eid', 'BLANK', 'BLANK', 'StrainEnergy',
            #            'Percent', 'StrainEnergyDensity', 'BLANK', 'BLANK', 'BLANK']
            for (eid, energyi, percenti, densityi) in zip(eids, energy, percent, density):
                if is_exponent_format:
                    [senergyi, percenti, sdensityi] = write_floats_13e_long([energyi, percenti, densityi])
                # ELEMENT-ID    STRAIN-ENERGY   PERCENT OF TOTAL  STRAIN-ENERGY-DENSITY
                #          1   -8.307121E-12         0.0052           -2.886861E-12
                #if eid == 100000000:
                    #csv_file.write(fmt2 % (self.element_name, senergyi, percenti))
                    #break
                #try:
                csv_file.write(fmt % (eid, senergyi, percenti, sdensityi))
                #except TypeError:
                    #print('eid = %r; type=%s' % (eid, type(eid)))
                    #print('senergyi = %r; type=%s' % (senergyi, type(senergyi)))
                    #print('percenti = %r; type=%s' % (percenti, type(percenti)))
                    #print('sdensityi = %r; type=%s' % (sdensityi, type(sdensityi)))
                    #assert np.isnan(sdensityi), 'eid=%s sdensityi=%s' % (eid, sdensityi)
                    #csv_file.write(fmt1_nan % (eid, senergyi, percenti, ''))
                    #if 0:
                        #print('senergyi = %r; type=%s' % (senergyi, type(senergyi)))
                        #print('percenti = %r; type=%s' % (percenti, type(percenti)))
                        #print('sdensityi = %r; type=%s' % (sdensityi, type(sdensityi)))
                        #msg = fmt1 % (eid, senergyi, percenti, sdensityi)
                        #raise TypeError(msg)
                    #raise RuntimeError(msg)
        return

    def write_f06(self, f06_file: TextIO, header=None,
                  page_stamp='PAGE %s', page_num: int=1,
                  is_mag_phase: bool=False, is_sort1: bool=True):
        if header is None:
            header = []
        # '      EIGENVALUE =  2.005177E+05'
        # '      CYCLES =  7.126832E+01'
        # '                                           E L E M E N T   S T R A I N   E N E R G I E S'
        # ' '
        # '                ELEMENT-TYPE = TETRA               * TOTAL ENERGY OF ALL ELEMENTS IN PROBLEM     =   1.002589E+05'
        # '                   MODE               1            * TOTAL ENERGY OF ALL ELEMENTS IN SET      -1 =   1.002589E+05'
        # '0'
        # '                                    ELEMENT-ID          STRAIN-ENERGY           PERCENT OF TOTAL    STRAIN-ENERGY-DENSITY'
        # '                                             4          3.247409E+00                 0.0032              1.948445E+01'
        # '                                             5          3.977916E+00                 0.0040              2.386749E+01'
        # ''
        # '                        TYPE = TETRA    SUBTOTAL        7.225325E+00                 0.0072'

        if self.analysis_code in {1, 5, 6, 10}:  # statics, frequency, transient, nonlinear statics
            subcase_mode = 'SUBCASE'
        elif self.analysis_code in {2, 9}:  # modes, complex modes
            subcase_mode = 'MODE'
        else:  # pragma: no cover
            raise NotImplementedError(self.code_information())

        msg_temp = (
            '                                           E L E M E N T   S T R A I N   E N E R G I E S\n'
            ' \n'
            '                ELEMENT-TYPE = %-4s                * TOTAL ENERGY OF ALL ELEMENTS IN PROBLEM     =  %s\n'
            '                %-8s       %8i            * TOTAL ENERGY OF ALL ELEMENTS IN SET      -1 =  %s\n'
            '0\n'
            '                                    ELEMENT-ID          STRAIN-ENERGY           PERCENT OF TOTAL    STRAIN-ENERGY-DENSITY\n'
        )
        ntimes = self.data.shape[0]

        #etype = self.element_data_type
        for itime in range(ntimes):
            dt = self._times[itime]  # TODO: rename this...
            if isinstance(self.etotpos, float):
                etotpos = self.etotpos
            else:
                etotpos = self.etotpos[itime].squeeze()
            header = _eigenvalue_header(self, header, itime, ntimes, dt)
            total_energy = write_float_13e(etotpos)
            total_set_energy = write_float_13e(etotpos)

            eids = self.element[itime, :]
            # energy, percent, density
            energy = self.data[itime, :, 0]
            percent = self.data[itime, :, 1]
            density = self.data[itime, :, 2]

            #itotal = np.where(eids == 100000000)[0][0]
            #total_energy = self.data[:, :, 0].sum()
            #total_set_energy = energy.sum()
            #total_set_energy = energy[itotal]
            #total_percent = percent.sum()

            msg_temp2 = [msg_temp % (self.element_name, total_energy,
                                     subcase_mode, itime + 1, total_set_energy)]
            f06_file.write(''.join(header + msg_temp2))


            fmt1 = ' ' * 36 + '%10s         %-13s                 %.4f             %s\n'
            fmt1_nan = ' ' * 36 + '%10s         %-13s                 %.4f             %s\n'
            fmt2 = '\n                        TYPE = %-8s SUBTOTAL       %13s                 %.4f\n'

            for (eid, energyi, percenti, densityi) in zip(eids, energy, percent, density):
                senergyi = write_float_13e(energyi)
                sdensityi = write_float_13e(densityi)
                # ELEMENT-ID    STRAIN-ENERGY   PERCENT OF TOTAL  STRAIN-ENERGY-DENSITY
                #          1   -8.307121E-12         0.0052           -2.886861E-12
                if eid == 100000000:
                    f06_file.write(fmt2 % (self.element_name, senergyi, percenti))
                    break
                try:
                    f06_file.write(fmt1 % (eid, senergyi, percenti, sdensityi))
                except TypeError:
                    #print('eid = %r; type=%s' % (eid, type(eid)))
                    #print('senergyi = %r; type=%s' % (senergyi, type(senergyi)))
                    #print('percenti = %r; type=%s' % (percenti, type(percenti)))
                    #print('sdensityi = %r; type=%s' % (sdensityi, type(sdensityi)))
                    assert np.isnan(sdensityi), 'eid=%s sdensityi=%s' % (eid, sdensityi)
                    f06_file.write(fmt1_nan % (eid, senergyi, percenti, ''))
                    #if 0:
                        #print('senergyi = %r; type=%s' % (senergyi, type(senergyi)))
                        #print('percenti = %r; type=%s' % (percenti, type(percenti)))
                        #print('sdensityi = %r; type=%s' % (sdensityi, type(sdensityi)))
                        #msg = fmt1 % (eid, senergyi, percenti, sdensityi)
                        #raise TypeError(msg)
                    #raise RuntimeError(msg)

            f06_file.write(page_stamp % page_num)
            page_num += 1
            break
        return page_num - 1

    def write_op2(self, op2_file, op2_ascii, itable: int,
                  new_result, date,
                  is_mag_phase: bool=False, endian: bytes=b'>',
                  size: int=4):
        """
        writes an OP2; size=4/8 for a 32/64-bit OP2

        Notes
        -----
        Elements without energy at a time step (e.g., rigid body modes,
        where only the total row is written) are stored as eid=0 padding
        at the end of the row and aren't written.
        """
        from struct import pack
        write_caller(op2_ascii, self, 'write_op2')

        if itable == -1:
            self._write_table_header(op2_file, op2_ascii, date, size=size)
            itable = -3

        ntotali = self.num_wide

        device_code = self.device_code
        op2_ascii.write(f'  ntimes = {self.ntimes}\n')

        if not self.is_sort1:
            raise NotImplementedError('SORT2')

        apply_device_code = True
        eids_dtype_kind = self.element.dtype.kind
        endian_str = endian.decode('ascii') if isinstance(endian, bytes) else endian
        idtype = np.dtype(f'{endian_str}i{size}')
        fdtype = np.dtype(f'{endian_str}f{size}')
        if eids_dtype_kind == 'i':
            struct1 = None
        elif eids_dtype_kind == 'U':
            apply_device_code = False
            struct1 = struct_size(endian + b'4s 3f', size)
        else:  # pragma: no cover
            raise NotImplementedError(f'{self.class_name}: element.dtype.kind = {eids_dtype_kind!r}')

        for itime in range(self.ntimes):
            eids = self.element if self.element.ndim == 1 else self.element[itime, :]
            if apply_device_code:
                # the reader pads time steps with fewer elements with eid=0
                ivalid = np.where(eids > 0)[0]
            else:
                ivalid = np.arange(len(eids))
            eids = eids[ivalid]
            nelements = len(eids)
            if apply_device_code and size == 4 and nelements and eids.max() > MAX_32_BIT_INT:
                raise SixtyFourBitError(f'max id={eids.max()} requires a 64-bit OP2 (size=8)')
            ntotal = ntotali * nelements
            op2_ascii.write(f'nelements={nelements:d}\n')

            if apply_device_code:
                eids_device = eids.astype(idtype) * 10 + self.device_code
            else:
                eids_device = eids.view('|S4')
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

            if apply_device_code:
                record = np.empty((nelements, 4), dtype=idtype)
                recordf = record.view(fdtype)
                record[:, 0] = eids_device
                with np.errstate(under='ignore'):
                    recordf[:, 1:4] = self.data[itime, ivalid, :3]
                op2_file.write(record.tobytes())
            else:
                energy = self.data[itime, ivalid, 0]
                percent = self.data[itime, ivalid, 1]
                density = self.data[itime, ivalid, 2]
                for (eid_device, energyi, percenti, densityi) in zip(eids_device, energy, percent, density):
                    op2_file.write(struct1.pack(eid_device, energyi, percenti, densityi))

            itable -= 1
            header = [size * ntotal,]
            op2_file.write(pack('i', *header))
            op2_ascii.write('footer = %s\n' % header)
            new_result = False
        return itable

    def _write_table_3(self, op2_file, op2_ascii, new_result,
                       itable, itime, size: int=4):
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

        approach_code = self.approach_code
        table_code = self.table_code
        isubcase = self.isubcase
        element_name = ('%-8s' % self.element_name).encode('ascii')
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
        s_code = 0  # self.s_code
        num_wide = self.num_wide
        acoustic_flag = 0
        thermal = 0
        title = b'%-128s' % self.title.encode('ascii')
        subtitle = b'%-128s' % self.subtitle.encode('ascii')
        label = b'%-128s' % self.label.encode('ascii')
        #ftable3 = b'50i 128s 128s 128s'
        #oCode = 0
        load_set = 0
        #print(self.code_information())

        ftable3 = b'i' * 50 + b'128s 128s 128s'
        #field6 = 0
        #field7 = 0
        if 0:
            pass
        elif self.analysis_code == 1:
            field5 = self.lsdvmns[itime]
        elif self.analysis_code == 2:
            field5 = self.modes[itime]
            #field6 = self.eigns[itime]
            #field7 = self.cycles[itime]
            field5 = int(field5)
            assert isinstance(field5, integer_types), type(field5)
            #assert isinstance(field6, float), type(field6)
            #assert isinstance(field7, float), type(field7)
            #ftable3 = set_table3_field(ftable3, 6, b'f') # field 6
            #ftable3 = set_table3_field(ftable3, 7, b'f') # field 7
        elif self.analysis_code == 5:
            #try:
            #print(self)
            field5 = self.freqs[itime]
            #except AttributeError:  # pragma: no cover
                #print(self)
                #raise
            ftable3 = set_table3_field(ftable3, 5, b'f')  # field 5
        elif self.analysis_code == 6:
            #if hasattr(self, 'times'):
            try:
                field5 = self.times[itime]
            ##elif hasattr(self, 'dts'):
                ##field5 = self.times[itime]
            #else:  # pragma: no cover
            except Exception:
                print(self.get_stats())
                raise NotImplementedError('cant find times or dts on analysis_code=8')
            ftable3 = set_table3_field(ftable3, 5, b'f')  # field 5
        #elif self.analysis_code == 7:  # pre-buckling
            #field5 = self.loadIDs[itime] # load set number
        #elif self.analysis_code == 8:  # post-buckling
            #field5 = self.lsdvmns[itime] # load set number
            #if hasattr(self, 'eigns'):
                #field6 = self.eigns[itime]
            #elif hasattr(self, 'eigrs'):
                #field6 = self.eigrs[itime]
            #else:  # pragma: no cover
                #print(self.get_stats())
                #raise NotImplementedError('cant find eigns or eigrs on analysis_code=8')
            #assert isinstance(field6, float_types), type(field6)
            #ftable3 = set_table3_field(ftable3, 6, b'f') # field 6
        elif self.analysis_code == 9:  # complex eigenvalues
            field5 = self.modes[itime]
            #if hasattr(self, 'eigns'):
                #field6 = self.eigns[itime]
            #elif hasattr(self, 'eigrs'):
                #field6 = self.eigrs[itime]
            #else:  # pragma: no cover
                #print(self.get_stats())
                #raise NotImplementedError('cant find eigns or eigrs on analysis_code=8')
            #ftable3 = set_table3_field(ftable3, 6, b'f') # field 6
            #field7 = self.eigis[itime]
            #ftable3 = set_table3_field(ftable3, 7, b'f') # field 7
            assert isinstance(field5, integer_types), type(field5)
        elif self.analysis_code == 10:  # nonlinear statics
            field5 = self.load_factors[itime]
            ftable3 = set_table3_field(ftable3, 5, b'f')  # field 5; load step
        #elif self.analysis_code == 11:  # old geometric nonlinear statics
            #field5 = self.loadIDs[itime] # load set number
        else:
            raise NotImplementedError(self.analysis_code)
        # we put these out of order, so we can set the element_name field
        # (that spans 2 fields) in the right order
        # set fields 17-19 before 6-7; b'4s' is 2 characters, which shifts
        # the later fields
        ftable3 = set_table3_field(ftable3, 17, b'f')  # field 17; thresh
        ftable3 = set_table3_field(ftable3, 18, b'f')  # field 18; etotpos
        ftable3 = set_table3_field(ftable3, 19, b'f')  # field 19; etotneg
        ftable3 = set_table3_field(ftable3, 7, b'4s')  # field 7
        ftable3 = set_table3_field(ftable3, 6, b'4s')  # field 6
        etotpos = _value_at_time(self.etotpos, itime)
        etotneg = _value_at_time(self.etotneg, itime)
        thresh = _value_at_time(getattr(self, 'thresh', 0.), itime)
        element_name0 = element_name[:4]
        element_name1 = element_name[4:]
        #str(self)
        table3 = [
            approach_code, table_code, 0, isubcase, field5,
            element_name0, element_name1, load_set, format_code, num_wide,
            s_code, acoustic_flag, 0, 0, 0,
            0, thresh, etotpos, etotneg, 0,
            0, 0, thermal, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
            0, 0, 0, 0,
            title, subtitle, label,
        ]
        assert table3[22] == thermal

        table3 = fix_table3_types(table3, size=4)
        data = [584] + table3 + [584]
        fmt = b'i' + ftable3 + b'i'
        #f.write(pack(fascii, '%s header 3c' % self.table_name, fmt, data))
        op2_ascii.write('%s header 3c = %s\n' % (self.table_name, data))
        if size == 4:
            op2_file.write(pack(fmt, *data))
        else:
            op2_file.write(pack_record(ftable3, table3, size))


class RealStrainEnergyArray(RealEnergyArray):
    """
    ::

                                E L E M E N T   S T R A I N   E N E R G I E S

      ELEMENT-TYPE = QUAD4     * TOTAL ENERGY OF ALL ELEMENTS IN PROBLEM   = 9.817708E+08
      SUBCASE               1  * TOTAL ENERGY OF ALL ELEMENTS IN SET     1 = 4.192036E+08

         ELEMENT-ID   STRAIN-ENERGY  PERCENT OF TOTAL  STRAIN-ENERGY-DENSITY
                 12   2.291087E+07        2.3336            2.291087E+02
                 13   1.582968E+07        1.6124            1.055312E+02
                 14   6.576075E+07        6.6982            3.288037E+02
    """
    @property
    def headers(self) -> list[str]:
        headers = [
            'strain_energy', 'percent', 'strain_energy_density',
        ]
        return headers


class RealKineticEnergyArray(RealEnergyArray):
    @property
    def headers(self) -> list[str]:
        headers = [
            'kinetic_energy', 'percent', 'kinetic_energy_density',
        ]
        return headers


class ComplexStrainEnergyArray(BaseElement):
    """
    ::

            FREQUENCY =  2.000000E+03
                                     E L E M E N T   S T R A I N   E N E R G I E S   ( A V E R A G E )

                      ELEMENT-TYPE = QUAD4               * TOTAL ENERGY OF ALL ELEMENTS IN PROBLEM     =   1.611784E-08
                      SUBCASE               1            * TOTAL ENERGY OF ALL ELEMENTS IN SET      -1 =   1.611784E-08
      0
                             ELEMENT-ID       STRAIN-ENERGY (MAG/PHASE)               PERCENT OF TOTAL    STRAIN-ENERGY-DENSITY
                                      5       2.027844E-10 /   0.0                         1.2581              2.027844E-09
    """
    def __init__(self, data_code, is_sort1, isubcase, dt):
        self.element_type = None
        self.element_name = None
        BaseElement.__init__(self, data_code, isubcase)
        #self.code = [self.format_code, self.sort_code, self.s_code]

        #self.ntimes = 0  # or frequency/mode
        #self.ntotal = 0
        self.nelements = 0  # result specific
        self.itime = None
        self.itotal2 = 0
        #self.element_name_count = {}
        self.dt_temp = None

        if not is_sort1:
            raise NotImplementedError('SORT2')

    def slice_by_element_id(self, eids: np.ndarray,
                            assume_exists: bool=False, inplace: bool=False):
        # element is (ntimes, nelements); the ids are the same at every time
        element = self.element[0, :]
        eids, ieid, neid2 = slice_eids_by_index(np.unique(element), eids, assume_exists)
        # keep the total row (eid=100000000) if there is one
        icol = np.where(np.isin(element, eids) | (element == 100000000))[0]
        obj = self if inplace else copy.deepcopy(self)
        obj.element = obj.element[:, icol]
        obj.data = obj.data[:, icol, :]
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

    @property
    def headers(self) -> list[str]:
        headers = [
            'strain_energy', 'percent', 'strain_energy_density'
        ]
        return headers

    def build(self):
        """sizes the vectorized attributes of the ComplexStrainEnergyArray"""
        del self.dt_temp

        #print(self._ntotals)

        assert self.ntimes > 0, 'ntimes=%s' % self.ntimes
        assert self.nelements > 0, 'nelements=%s' % self.nelements
        assert self.ntotal > 0, 'ntotal=%s' % self.ntotal
        self.ntotal = max(self._ntotals)
        #if max(self._ntotals) != min(self._ntotals):
            #raise RuntimeError('variable length in RealStrainEnergyArray')

        #self.names = []
        #self.nelements = self.ntotal // self.ntimes
        self.nelements = self.ntotal
        self.itime = 0
        self.ielement = 0
        self.itotal = 0
        #self.itotal2 = 0
        #self.ntimes = 0
        #self.nelements = 0

        #print("ntimes=%s nelements=%s ntotal=%s" % (self.ntimes, self.nelements, self.ntotal))
        dtype, idtype, fdtype = get_times_dtype(self.nonlinear_factor, self.size, self.analysis_fmt)
        self.build_data(dtype)

    def build_data(self, dtype):
        """actually performs the build step"""
        self._times = np.zeros(self.ntimes, dtype=self.analysis_fmt)
        #self.element = np.zeros(self.nelements, dtype='int32')
        self.element = np.zeros((self.ntimes, self.nelements), dtype='int32')
        #self.element_data_type = empty(self.nelements, dtype='|U8')

        #[energy, percent, density]
        assert isinstance(self.ntimes, integer_types), self.ntimes
        assert isinstance(self.ntotal, integer_types), self.ntotal
        self.data = np.zeros((self.ntimes, self.nelements, 4), dtype=('float64' if self.size == 8 else 'float32'))

    #def build_dataframe(self):
        #"""
        #major-axis - the axis

        #mode              1     2   3
        #freq              1.0   2.0 3.0
        #ElementID Item
        #1         T1
                  #T2
                  #...

        #major_axis / top = [
            #[1, 2, 3],
            #[1.0, 2.0, 3.0]
        #]
        #minor_axis / headers = [ese, %, sed]
        #name = mode
        #"""
        #import pandas as pd
        #headers = self.get_headers()
        #ntimes = self.element.shape[0]
        #nelements = self.element.shape[1]
        #if ntimes == 1:
            #column_names, column_values = build_dataframe_transient_header(self)
            #element = self.element.ravel()
            #self.data_frame = pd.Panel(self.data, items=column_values,
                                       #major_axis=element,
                                       #minor_axis=headers).to_frame()
            #self.data_frame.columns.names = column_names
        #else:
            #nvalues = ntimes * nelements
            #element = self.element.ravel()
            #if self.nonlinear_factor not in (None, np.nan):
                #column_names, column_values = build_dataframe_transient_header(self)
                ##column_names = column_names[0]
                ##column_values = column_values[0]

                #column_values2 = []
                #for value in column_values:
                    #values2 = []
                    #for valuei in value:
                        #values = np.ones(nelements) * valuei
                        #values2.append(values)
                    #values3 = np.vstack(values2).ravel()
                    #column_values2.append(values3)
                #df1 = pd.DataFrame(column_values2).T
                #df1.columns = column_names

                #df2 = pd.DataFrame(element)
                #df2.columns = ['ElementID']

                #dfs = [df2]
                #for i, header in enumerate(headers):
                    #df = pd.DataFrame(self.data[:, :, i].ravel())
                    #df.columns = [header]
                    #dfs.append(df)
                #self.data_frame = df1.join(dfs)
                ##self.data_frame.columns.names = column_names

            ## remove empty rows
            #self.data_frame = self.data_frame[self.data_frame.ElementID != 0]

    def __eq__(self, table):  # pragma: no cover
        return self.assert_equal(table)

    def assert_equal(self, table, rtol=1.e-5, atol=1.e-8):
        self._eq_header(table)
        assert self.is_sort1 == table.is_sort1

        if not np.array_equal(self.element, table.element):
            assert self.element.shape == table.element.shape, 'element shape=%s table.shape=%s' % (self.element.shape, table.element.shape)
            msg = 'table_name=%r class_name=%s\n' % (self.table_name, self.__class__.__name__)
            msg += '%s\n' % str(self.code_information())
            msg += 'itime: eid1 eid2\n'

            i = 0
            for itime in range(self.ntimes):
                for eid1, eid2 in zip(self.element[itime, :], table.element[itime, :]):
                    msg += '%s: %s %s\n' % (itime, eid1, eid2)
                    if eid1 != eid2 and np.isnan(eid1):
                        i += 1
                        if i > 10:
                            print(msg)
                        raise ValueError(msg)
            if i > 0:
                raise ValueError(msg)

        if not np.array_equal(self.data, table.data):  # pragma: no cover
            msg = 'table_name=%r class_name=%s\n' % (self.table_name, self.__class__.__name__)
            msg += '%s\n' % str(self.code_information())
            i = 0
            for itime in range(self.ntimes):
                for ielem, eid in enumerate(self.element[itime, :]):
                    t1 = self.data[itime, ielem, :]
                    t2 = table.data[itime, ielem, :]
                    (energyi1r, engery1i, percenti1, densityi1) = t1
                    (energyi2r, engery2i, percenti2, densityi2) = t2
                    #print(t1, t2)
                    if np.isnan(densityi1) or not np.isfinite(densityi1):
                        if not np.array_equal(t1[:2], t2[:2]):
                            msg += (
                                '%s (%s+%si, %s)\n'
                                '%s (%s+%si, %s)\n' % (
                                    eid, energyi1r, engery1i, percenti1,
                                    ' ' * len(str(eid)),
                                    energyi2r, engery2i, percenti2,
                                ))
                            i += 1
                            if i > 10:
                                print(msg)
                                raise ValueError(msg)
                    elif not np.array_equal(t1, t2):
                        msg += (
                            '%s (%s+%si, %s, %s)\n'
                            '%s (%s+%si, %s, %s)\n' % (
                                eid, energyi1r, engery1i, percenti1, densityi1,
                                ' ' * len(str(eid)),
                                energyi2r, engery2i, percenti2, densityi2,
                            ))
                        i += 1
                        if i > 10:
                            print(msg)
                            raise ValueError(msg)
                #print(msg)
                if i > 0:
                    raise ValueError(msg)
        return True

    def add_sort1(self, dt, eid, energyr, energyi, percenti, densityi):
        """unvectorized method for adding SORT1 transient data"""
        assert self.sort_method == 1, self
        #itime = self.itime // self.nelement_types
        assert isinstance(eid, integer_types) and eid > 0, 'dt=%s eid=%s' % (dt, eid)
        itime = self.itime
        self._times[itime] = dt
        try:
            self.element[itime, self.ielement] = eid
            #self.element_data_type[self.ielement] = etype
            self.data[itime, self.ielement, :] = [energyr, energyi, percenti, densityi]
        except IndexError:
            print('ComplexStrainEnergyArray', dt, eid, energyr, energyi, percenti, densityi)
            raise
        self.ielement += 1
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
        msg.append(f'  element: [{ntimes_word:s}, nelements]; eid=100000000 -> total\n')
        msg.append('  data: [%s, nelements, %i] where %i=[%s]\n' % (ntimes_word, n, n, str(', '.join(headers))))
        msg.append(f'  data.shape = {self.data.shape}\n')
        #msg.append('  element type: %s\n' % self.element_type)
        #msg.append('  element name: %s\n  ' % self.element_name)
        msg += self.get_data_code()
        return msg

    def write_op2(self, op2_file, op2_ascii, itable: int,
                  new_result: bool, date,
                  is_mag_phase: bool=False, endian: bytes=b'>',
                  size: int=4) -> int:
        """
        writes an OP2 (num_wide=5): ``[eid_device, energyr, energyi, percent, density]``

        Parameters
        ----------
        size : int
            4: 32-bit words; 8: 64-bit words (NX PARAM,OP2FMT,64)

        Notes
        -----
        The energy is written as stored (real/imag or mag/phase per format_code).
        Elements missing at a time step are stored as eid=0 padding at the end
        of the row and aren't written.
        TODO: SORT2 and the DMIG (string id) layout aren't supported.
        """
        from struct import pack
        write_caller(op2_ascii, self, 'write_op2')

        if itable == -1:
            self._write_table_header(op2_file, op2_ascii, date, size=size)
            itable = -3

        if not self.is_sort1:
            raise NotImplementedError(f'{self.class_name}: SORT2')
        if self.element.dtype.kind != 'i':  # pragma: no cover
            raise NotImplementedError(f'{self.class_name}: element.dtype.kind = {self.element.dtype.kind!r}')

        ntotali = self.num_wide
        assert ntotali == 5, f'{self.class_name}: num_wide={ntotali}'
        endian_str = endian.decode('ascii') if isinstance(endian, bytes) else endian
        idtype = np.dtype(f'{endian_str}i{size}')
        fdtype = np.dtype(f'{endian_str}f{size}')
        op2_ascii.write(f'  ntimes = {self.ntimes}\n')
        for itime in range(self.ntimes):
            eids = self.element if self.element.ndim == 1 else self.element[itime, :]
            # the reader pads time steps with fewer elements with eid=0
            ivalid = np.where(eids > 0)[0]
            eids = eids[ivalid]
            nelements = len(eids)
            if size == 4 and nelements and eids.max() > MAX_32_BIT_INT:
                raise SixtyFourBitError(f'max id={eids.max()} requires a 64-bit OP2 (size=8)')
            ntotal = ntotali * nelements
            op2_ascii.write(f'nelements={nelements:d}\n')
            eids_device = eids.astype(idtype) * 10 + self.device_code
            self._write_table_3(op2_file, op2_ascii, new_result, itable, itime, size=size)

            # record 4
            itable -= 1
            if size == 4:
                header = [4, itable, 4,
                          4, 1, 4,
                          4, 0, 4,
                          4, ntotal, 4,
                          4 * ntotal]
                op2_file.write(pack(f'{len(header)}i', *header))
            else:
                op2_file.write(pack_table4_header(itable, ntotal, size))
            op2_ascii.write(f'r4 [4, {itable:d}, 4]\nr4 [4, {4 * ntotal:d}, 4]\n')

            record = np.empty((nelements, 5), dtype=idtype)
            recordf = record.view(fdtype)
            record[:, 0] = eids_device
            with np.errstate(under='ignore'):
                recordf[:, 1:5] = self.data[itime, ivalid, :4]
            op2_file.write(record.tobytes())

            itable -= 1
            op2_file.write(pack('i', size * ntotal))
            op2_ascii.write(f'footer = {[size * ntotal]}\n')
            new_result = False
        return itable

    def _write_table_3(self, op2_file, op2_ascii, new_result: bool,
                       itable: int, itime: int, size: int=4) -> None:
        """writes the ONRGY table 3 (same layout as the real strain energy)"""
        RealEnergyArray._write_table_3(self, op2_file, op2_ascii, new_result,
                                       itable, itime, size=size)

    def write_f06(self, f06_file, header=None, page_stamp: str='PAGE %s', page_num: int=1, is_mag_phase: bool=False, is_sort1: bool=True):
        if header is None:
            header = []

        if self.class_name == 'ComplexStrainEnergyArray':
            msg_temp = (
                '                               E L E M E N T   S T R A I N   E N E R G I E S   ( A V E R A G E )                 \n'
                ' \n'
                '                ELEMENT-TYPE = %-5s               * TOTAL ENERGY OF ALL ELEMENTS IN PROBLEM     =   %s\n'
                '                SUBCASE               1            * TOTAL ENERGY OF ALL ELEMENTS IN SET      -1 =   %s\n'
                '0\n'
                '                       ELEMENT-ID       STRAIN-ENERGY (MAG/PHASE)               PERCENT OF TOTAL    STRAIN-ENERGY-DENSITY\n'
                #'                                5       2.027844E-10 /   0.0                         1.2581              2.027844E-09'
            )
        else:
            msg_temp = (
                '                               E L E M E N T   K I N E T I C   E N E R G I E S   ( A V E R A G E )                 \n'
                ' \n'
                '                ELEMENT-TYPE = %-5s               * TOTAL ENERGY OF ALL ELEMENTS IN PROBLEM     =   %s\n'
                '                SUBCASE               1            * TOTAL ENERGY OF ALL ELEMENTS IN SET      -1 =   %s\n'
                '0\n'
                '                       ELEMENT-ID       KINETIC-ENERGY (MAG/PHASE)               PERCENT OF TOTAL    KINETIC-ENERGY-DENSITY\n'
                #'                                5       2.027844E-10 /   0.0                         1.2581              2.027844E-09'
            )
        ntimes = self.data.shape[0]

        #etype = self.element_data_type
        for itime in range(ntimes):
            dt = self._times[itime]  # TODO: rename this...
            header = _eigenvalue_header(self, header, itime, ntimes, dt)
            total_energy = 0.
            total_set_energy = 0.

            eids = self.element[itime, :]
            # energyr, energyi, percent, density
            energyr = self.data[itime, :, 0]
            energyi = self.data[itime, :, 1]
            percent = self.data[itime, :, 2]
            density = self.data[itime, :, 3]

            #total_energy = self.data[:, :, 0].sum()
            #total_set_energy = energy.sum()
            #total_set_energy = energy[itotal]
            #total_percent = percent.sum()

            msg_temp2 = [msg_temp % (self.element_name, total_energy, total_set_energy)]
            f06_file.write(''.join(header + msg_temp2))

            fmt1 = ' ' * 23 + '%10i      %-13s /  %-13s               %7.4f             %s\n'
            #fmt2 = '\n                        TYPE = %-8s SUBTOTAL       %13s                 %.4f\n'

            for (eid, energyri, energyii, percenti, densityi) in zip(eids, energyr, energyi, percent, density):
                senergyr = write_float_13e(energyri)
                senergyi = write_float_13e(energyii)
                sdensityi = write_float_13e(densityi)
                # ELEMENT-ID    STRAIN-ENERGY   PERCENT OF TOTAL  STRAIN-ENERGY-DENSITY
                #          1   -8.307121E-12         0.0052           -2.886861E-12
                #if eid == 100000000:
                    #f06_file.write(fmt2 % (self.element_name, senergyi, percenti))
                    #break
                f06_file.write(fmt1 % (
                    eid, senergyr, senergyi, percenti, sdensityi))
            f06_file.write(page_stamp % page_num)
            page_num += 1
            #break
        return page_num - 1


def oee_data_code(table_name, analysis_code,
                  is_sort1=True, is_random=False,
                  random_code=0, title='', subtitle='', label='', is_msc=True):
    """helper for result creation writing"""
    sort1_sort_bit = 0 if is_sort1 else 1
    random_sort_bit = 1 if is_random else 0
    sort_method = 1 if is_sort1 else 2
    assert analysis_code != 0, analysis_code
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
    sort_code = 1  # TODO: what should this be???

    #table_code = tCode % 1000
    #sort_code = tCode // 1000
    tCode = table_code * 1000 + sort_code

    device_code = 2  # Plot
    approach_code = analysis_code * 10 + device_code
    #print(f'approach_code={approach_code} analysis_code={analysis_code} device_code={device_code}')
    data_code = {
        'nonlinear_factor': None,
        'approach_code': approach_code,
        'analysis_code': analysis_code,
        'sort_bits': [0, sort1_sort_bit, random_sort_bit],  # real, sort1, random
        'sort_method': sort_method,
        'is_msc': is_msc,
        'format_code': 1,  # real
        'table_code': table_code,
        'tCode': tCode,
        'table_name': table_name,  ## TODO: should this be a string?
        'device_code': device_code,
        'random_code': random_code,
        'thermal': 0,
        'title': title,
        'subtitle': subtitle,
        'label': label,
        'num_wide': 8,  # displacement-style table
    }
    return data_code


def _value_at_time(value, itime: int) -> float:
    """etotpos/etotneg/thresh are a float (1 time) or an array (ntimes)"""
    if isinstance(value, (float, int)):
        return float(value)
    return float(np.asarray(value).ravel()[itime])


def align_energy_tables(tables: list[RealEnergyArray]) -> tuple[np.ndarray, np.ndarray]:
    """
    Aligns every time step of every table to common element rows.

    Parameters
    ----------
    tables : list[RealEnergyArray]
        tables with the same number of times

    Returns
    -------
    element : (ntotal, ) int (or str for DMIG) ndarray
        the sorted elements in any table/time; the total row
        (eid=100000000) is last
    data : (ntables, ntimes, ntotal, 3) float ndarray
        [energy, percent, density]; 0 where a table/time doesn't have the row

    Notes
    -----
    An ESE threshold (THRESH) or SET drops different elements in different
    subcases/times, so tables (and the times of one table) can have a
    different number of rows.  Padding (eid=0, or '' for DMIG) is skipped.
    Same approach as align_grid_point_force_tables.
    """
    assert len(tables) > 0
    ntimes = tables[0].data.shape[0]
    for table in tables:
        assert table.data.shape[0] == ntimes, f'ntimes={table.data.shape[0]}; expected {ntimes}'

    is_row_list = []
    element_list = []
    for table in tables:
        element, is_element, is_total = table._element_masks()
        is_row = is_element | is_total
        is_row_list.append(is_row)
        element_list.append(element[is_row])

    # the total row (100000000) sorts after any real element id
    element = np.unique(np.hstack(element_list))
    ntotal = len(element)
    data = np.zeros((len(tables), ntimes, ntotal, 3), dtype='float64')
    for itable, table, is_row in zip(count(), tables, is_row_list):
        table_element = np.asarray(table.element)
        for itime in range(ntimes):
            irow = is_row[itime, :]
            icolumn = np.searchsorted(element, table_element[itime, irow])
            data[itable, itime, icolumn, :] = table.data[itime, irow, :]
    return element, data
