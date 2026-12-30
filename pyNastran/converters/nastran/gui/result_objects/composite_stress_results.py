from __future__ import annotations
import numpy as np
from typing import Optional, Any, TYPE_CHECKING

from pyNastran.gui.gui_objects.gui_result import GuiResultCommon
from pyNastran.femutils.utils import pivot_table, unique2d, get_rows, ElementRowMap
from pyNastran.bdf.utils import write_patran_syntax_dict

from pyNastran.gui.gui_objects.vector_results import VectorResultsCommon
from pyNastran.op2.tools.nodal_averaging import CompositeStressStrainData
from pyNastran.op2.tools.result_transforms import (
    PLY, COMPOSITE_TRANSFORM_COLUMNS, ResultGeometry, get_transform_names,
    is_transformable_result,
    AVERAGING_DOMAIN_ALL, AVERAGING_DOMAINS, normalize_averaging_domain)
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.bdf import BDF
    from pyNastran.op2.tables.oes_stressStrain.real.oes_composite_plates import RealCompositePlateArray
    CaseTuple = tuple[int, int, str]

pcomp_stress = ['o11', 'o22', 't12', 't1z', 't2z', 'oangle', 'Max Principal', 'minor', 'ovm', 'omax_shear']
pcomp_strain = ['e11', 'e22', 'e12', 'e1z', 'e2z', 'eangle', 'Max Principal', 'minor', 'evm', 'emax_shear']
col_axis = 1


class CompositeStrainStressResults2(VectorResultsCommon):
    def __init__(self,
                 subcase_id: int,
                 model: BDF,
                 element_id: np.ndarray,
                 case: RealCompositePlateArray,
                 result: dict[int, str],
                 title: str,
                 #dim_max: float=1.0,
                 data_format: str='%g',
                 is_variable_data_format: bool=False,
                 nlabels=None, labelsize=None, ncolors=None,
                 colormap: str='',
                 set_max_min: bool=False,
                 uname: str='CompositeStressResults2',
                 geometry: Optional[ResultGeometry]=None,
                 element_rows: Optional[ElementRowMap]=None):
        """
        Defines a Displacement/Eigenvector result

        Parameters
        ----------
        subcase_id : int
            the flag that points to self.subcases for a message
        headers : list[str]
            the sidebar word
        titles : list[str]
            the legend title
        xyz : (nnodes, 3)
            the nominal xyz locations
        dxyz : (nnodes, 3)
            the delta xyz values
        scalars : (nnodes,n) float ndarray
            #the data to make a contour plot with
            does nothing
        scales : list[float]
            the deflection scale factors
            nominally, this starts as an empty list and is filled later
        data_formats : str
            the type of data result (e.g. '%i', '%.2f', '%.3f')
        ncolors : int; default=None
            sets the default for reverting the legend ncolors
        set_max_min : bool; default=False
            set default_mins and default_maxs

        Unused
        ------
        uname : str
            some unique name for ...
        geometry : ResultGeometry; default=None
            the coords/THETA/MCID/ply angles for the 'Transform' pulldown;
            None -> 'Ply' only ('Ply' is the native OP2 ply frame)
        element_rows : ElementRowMap; default=None
            maps element ids to rows when element_id isn't sorted
            (e.g., the GUI cells are grouped by element type);
            None -> element_id is sorted
        """
        self.geometry = geometry
        title = ''
        # 9 OES columns + 'abs_principal' (see get_legend_tuple)
        ntitles = 10
        iresult_map = _get_iresult_map(case.is_stress)

        VectorResultsCommon.__init__(
            self, subcase_id, title,
            case,
            ntitles,
            data_format=data_format,
            is_variable_data_format=is_variable_data_format,
            nlabels=nlabels, labelsize=labelsize, ncolors=ncolors,
            colormap=colormap, uname=uname)
            #set_max_min: bool=False,

        self.layer_indices = (-1, )  # All
        i = -1
        name = (0, 0, '')

        # the GUI-independent (element, ply) data and ply derivation object
        self.data = CompositeStressStrainData([case], element_id, geometry=geometry)
        # transform name -> data in that frame; filled as needed
        self.transformed_data: dict[str, CompositeStressStrainData] = {PLY: self.data}
        self.ielement = get_rows(element_id, self.data.element_id, element_rows)

        # slice off the methods (from the boolean) and then pull the 0th one
        self.min_max_method = self.has_derivation_transform(i, name)[1]['derivation'][0]
        self.transform = self.has_coord_transform(i, name)[1][0]
        self.nodal_combine = self.has_nodal_combine_transform(i, name)[1][0]
        self.averaging_domain = AVERAGING_DOMAIN_ALL
        #assert len(element_id) >= self.case.

        self.is_dense = False
        self.dim = case.data.ndim
        assert self.dim == 3, case.data.shape

        #self.subcase_id = subcase_id
        self.is_stress = case.is_stress
        self.iresult_map = iresult_map
        #self.linked_scale_factor = False

        #self.data_format = data_format

        #  global ids
        self.model = model
        self.element_id = element_id

        # local case object
        #self.case = case
        self.result = result
        # layer_indices are 0-based indices into self.data.ply_id
        self.layer_map = {0: 'All Layers'}
        self.layer_map.update({iply + 1: f'Layer {ply}'
                               for iply, ply in enumerate(self.data.ply_id)})

        self.data_type = self.case.data.dtype.str # '<c8', '<f4'
        #self.is_real = True if self.data_type in ['<f4', '<f8'] else False
        self.is_real = self.case.data.dtype.name in {'float32', 'float64'}
        self.is_complex = not self.is_real

        #ntimes = case.data.shape[0]
        #nscale = ntimes
        #if self.linked_scale_factor:
            #nscale = 1

        #def fscales():
            #return [None] * nscale
        #def ftimes():
            #return [None] * ntimes
        #def fphases():
            #return np.zeros(ntimes, dtype='float64')

        #self.default_scales = defaultdict(fscales)
        #self.scales = defaultdict(fscales)
        #self.default_mins = defaultdict(ftimes)
        #self.default_maxs = defaultdict(ftimes)
        #self.mins = defaultdict(ftimes)
        #self.maxs = defaultdict(ftimes)
        #self.phases = defaultdict(fphases)

        #self.data_formats = [self.data_format]
        #self.headers = ['headers'] * ntimes

        #self.nlabels = None
        #self.labelsize = None
        #self.ncolors = None
        #self.colormap = colormap

        #self.uname = uname
        # -----------------------------------------------------

        #linked_scale_factor = False
        #location = 'node'

        # dense -> no missing elements in the results set
        self.is_dense = (len(element_id) == len(self.data.element_id))

        #self.xyz = xyz
        #assert len(self.xyz.shape) == 2, self.xyz.shape
        ntimes = self.case.data.shape[0]
        self.location = 'centroid'
        if self.is_stress:
            self.headers = ['CompositeStress2'] * ntimes
        else:
            self.headers = ['CompositeStrain2'] * ntimes
        str(self)

    def _get_default_tuple_indices(self):
        out = tuple(np.array(self._get_default_layer_indicies()) - 1)
        return out

    def _get_default_layer_indicies(self):
        default_indices = list(self.layer_map.keys())
        default_indices.remove(0)
        return default_indices

    def set_sidebar_args(self,
                         itime: str, res_name: str,
                         min_max_method: str='', # Absolute Max
                         transform: str='', # Material
                         methods_keys: Optional[list[int]]=None,
                         # unused
                         nodal_combine: str='', # Centroid
                         averaging_domain: str='',
                         **kwargs) -> None:  # type: ignore
        assert len(kwargs) == 0, kwargs
        transforms = self.has_coord_transform(itime, res_name)[1]
        min_max_methods = self.has_derivation_transform(itime, res_name)[1]['derivation']
        combine_methods = self.has_nodal_combine_transform(itime, res_name)[1]

        # a nodal result's 'Global'/'Coord N' may not exist (e.g., no geometry)
        transform = transform if transform in transforms else transforms[0]
        min_max_method = min_max_method if min_max_method else min_max_methods[0]
        nodal_combine = nodal_combine if nodal_combine else combine_methods[0]

        assert transform in transforms, transform
        assert min_max_method in min_max_methods, min_max_method
        assert nodal_combine in combine_methods, nodal_combine

        #sidebar_kwargs = {
            #'min_max_method': min_max_method,
            #'transform': coord,
            #'nodal_combine': nodal_combine,
            #'methods_keys': keys_b,
        #}
        # if Magnitude is selected, only use magnitude
        # methods = ['T_XYZ', 'TX', 'TY', 'TZ']
        default_indices = self._get_default_layer_indicies()
        if methods_keys is None or len(methods_keys) == 0:
            # default; All
            indices = default_indices
        elif 0 in methods_keys:
            # include all components b/c All is selected
            indices = default_indices
        else:
            # no 0 (magnitude) in methods_keys
            # update the indices to correspond to the array
            #methods_keys.sort()
            indices = methods_keys
        self.layer_indices = tuple(np.array(indices, dtype='int32') - 1)
        #self.layer_indices = (1, )

        # doesn't matter cause it's already nodal
        assert min_max_method in min_max_methods, min_max_method
        assert nodal_combine in combine_methods, nodal_combine
        self.min_max_method = min_max_method
        self.nodal_combine = nodal_combine
        self.transform = transform
        domains = self.has_averaging_domain(itime, res_name)[1]
        if averaging_domain:
            averaging_domain = normalize_averaging_domain(averaging_domain)
        self.averaging_domain = (
            averaging_domain if averaging_domain in domains else AVERAGING_DOMAIN_ALL
        )

    def has_methods_table(self, i: int, res_name: str) -> bool:
        return True
    def has_coord_transform(self, i: int, res_name: str) -> tuple[bool, list[str]]:
        """
        ['Ply', 'Material', 'Element', 'Global', 'Coord 1', ...].
        'Ply' is the native ply frame; 'Material' is the laminate 0-deg frame;
        'Element' is the shell element frame.
        """
        coord_ids = [] if self.geometry is None else self.geometry.coord_ids
        if not coord_ids or not is_transformable_result(res_name, COMPOSITE_TRANSFORM_COLUMNS):
            # principal/von Mises/max shear are invariant
            return True, [PLY]
        return True, get_transform_names(
            coord_ids, include_ply=True, include_material=True,
            include_element=True, native=PLY)

    def _get_data(self, case_tuple: tuple) -> CompositeStressStrainData:
        """gets the data in the self.transform frame; invariant results use the original"""
        if not is_transformable_result(case_tuple, COMPOSITE_TRANSFORM_COLUMNS):
            return self.data
        if self.transform not in self.transformed_data:
            self.transformed_data[self.transform] = self.data.transform_to_coord(
                self.transform, self.geometry)
        return self.transformed_data[self.transform]
    def has_derivation_transform(self, i: int, case_tuple: CaseTuple) -> tuple[bool, list[str]]:
        """min/max/avg"""
        if not isinstance(case_tuple, tuple):
            return True, {}
        #(itime, iresult, header) = case_tuple
        #7: 'major',
        #8: 'minor',
        # [o11, o22, t12, t1z, t2z, angle, major, minor, ovm/max_shear]
        imax = 6
        imin = 7
        iresult = case_tuple[1]
        mini = ['Max'] if iresult != imin else []
        maxi = ['Min'] if iresult != imax else []
        derivation = ['Absolute Max'] + mini + maxi + [
            'Mean', 'Std. Dev.', 'Difference']
        #'Derive/Average'
        out = {
            'tooltip': 'Method to reduce multiple layers into a single elemental value',
            'derivation': derivation,
        }
        return True, out
    def has_nodal_combine_transform(self, i: int, res_name: str) -> tuple[bool, list[str]]:
        """elemental -> nodal"""
        if self.geometry is None:
            return True, ['Centroid']
        return True, ['Centroid', 'Absolute Max', 'Mean', 'Min', 'Max', 'Std. Dev.', 'Difference']

    def has_averaging_domain(self, i: int, res_name: str) -> tuple[bool, list[str]]:
        """Patran-style nodal averaging domain"""
        if self.geometry is None:
            return False, []
        return True, list(AVERAGING_DOMAINS)

    def get_averaging_domain(self, i: int, res_name: str) -> str:
        if self.nodal_combine == 'Centroid':
            return AVERAGING_DOMAIN_ALL
        return self.averaging_domain
    def has_output_checks(self, i: int, resname: str) -> tuple[bool, bool, bool,
                                                               bool, bool, bool]:
        is_enabled_fringe = is_checked_fringe = True
        is_enabled_disp = is_checked_disp = is_enabled_vector = is_checked_vector = False
        out = (is_enabled_fringe, is_checked_fringe,
               is_enabled_disp, is_checked_disp,
               is_enabled_vector, is_checked_vector)
        return out

    def get_annotation(self, itime: int, case_tuple: CaseTuple) -> str:
        """
        A header is the thingy that goes in the lower left corner
        title = 'Compostite Plate Stress'
        method = 'Absolute Max'
        header = 'Static'
        returns 'Compostite Plate Stress (All Layers; Absolute Max; Static): sigma11'
        """
        # overwrite itime based on linked_scale factor
        (itime, iresult, header) = case_tuple
        itime, unused_case_flag = self.get_case_flag(itime, case_tuple)

        default_indices = self._get_default_tuple_indices() # 0-based
        if self.layer_indices in {(-1, ), default_indices}:
            layer_str = 'All Layers'
        else:
            # ply ids (PCOMPG ids aren't necessarily 1, 2, ...)
            dict_sets = {'': [int(self.data.ply_id[idx]) for idx in self.layer_indices],}
            layer_str = 'Layers ' + write_patran_syntax_dict(dict_sets)

        #results = list(self.result.keys())
        #result = results[iresult]

        #'Compostite Plate Stress (Layers 2:10 12, Absolute Max; Static): sigma11'
        #annotation_label = f'{title} ({layer_str}, {self.min_max_method}, {header}): {result}'

        #'Compostite Plate Stress 11 (Layers 2:10 12, Absolute Max; Static)'
        title = self.get_legend_title(itime, case_tuple)
        transform = '' if self.transform == PLY else f'{self.transform}, '
        combine = '' if self.nodal_combine == 'Centroid' else f'{self.nodal_combine}, '
        domain = (
            '' if self.nodal_combine == 'Centroid' or self.averaging_domain == AVERAGING_DOMAIN_ALL
            else f'{self.averaging_domain}, '
        )
        annotation_label = f'Composite Plate {title} ({layer_str}, {self.min_max_method}, {combine}{domain}{transform}{header})'
        #return self.uname
        return annotation_label

    #def get_default_min_max(self, itime: int,
                            #case_tuple: str) -> tuple[float, float]:
        ##(itime, iresult, unused_header) = case_tuple
        #itime, case_flag = self.get_case_flag(itime, case_tuple)
        #mins = self.default_mins[case_flag]
        #maxs = self.default_maxs[case_flag]
        #if mins[itime] is not None and maxs[itime] is not None:
            #return mins[itime], maxs[itime]

        #datai = self._get_real_data(case_tuple)
        #mins[itime] = np.nanmin(datai)
        #maxs[itime] = np.nanmax(datai)

        #return mins[itime], maxs[itime]

    #def get_imin_imax(self, itime, case_tuple: CaseTuple) -> tuple[None, None]:
        #itime, case_flag = self.get_case_flag(itime, case_tuple)
        #mins = self.imins[case_flag]
        #maxs = self.imaxs[case_flag]

        #if mins[itime] is None:
            #adsf
        #if mins[itime] is not None and maxs[itime] is not None:
            #return mins[itime], maxs[itime]
        #mini2, maxi2 = self.get_default_min_max(itime, case_tuple)
        #return mini2, maxi2

    #def get_min_max(self, itime, case_tuple) -> tuple[float, float]:
        ##(itime, iresult, header) = case_tuple
        #itime, case_flag = self.get_case_flag(case_tuple)
        #mins = self.mins[case_flag]
        #maxs = self.maxs[case_flag]
        #if mins[itime] is not None and maxs[itime] is not None:
            #return mins[itime], maxs[itime]

        ## save the defaults if they're not None
        #mini2, maxi2 = self.get_default_min_max(itime, case_tuple)
        #if mini2 is not None:
            #mins[itime] = mini2
        #if maxi2 is not None:
            #maxs[itime] = maxi2
        #return mins[itime], maxs[itime]

    #def set_min_max(self, itime, case_tuple: CaseTuple,
                    #min_value, max_value) -> None:
        ##(itime, iresult, header) = case_tuple
        #itime, case_flag = self.get_case_flag(case_tuple)

        #mins = self.mins[case_flag]
        #maxs = self.maxs[case_flag]
        #mins[itime] = min_value
        #maxs[itime] = max_value

    def get_case_flag(self, itime: int,
                      case_tuple: CaseTuple) -> tuple[int,
                                                      tuple[int, int, tuple, str]]:
        """
        itime = 0
        iresult = 0 # o11
        layer_indices = (1, 2, 3, 4, 5)
        min_max_method = 'Absolute Max'
        """
        (itime, iresult, header) = case_tuple
        #if self.is_linked_scale_factor:
            #itime = 0

        return itime, (itime, iresult, self.layer_indices, self.min_max_method,
                       self.nodal_combine, self.transform, self.averaging_domain)

    #def get_default_legend_title(self, itime: int, case_tuple: CaseTuple) -> str:
        #(itime, iresult, header) = case_tuple
        #method_ = 'Composite Stress Layers:' if self.is_stress else 'Composite Strain Layers:'
        #self.layer_indices
        #results = list(self.result.values())
        #method = method_ + ', '.join(str(idx) for idx in (self.layer_indices+1))
        #method = method.strip()
        #title = f'{self.title} {method}'
        #title = results[itime]
        #return title
    #def set_legend_title(self, itime: int, res_name: str,
                         #title: str) -> None:
        #self.title = title
    def get_legend_tuple(self, itime: int, case_tuple: CaseTuple) -> int:
        """the self.title index: the OES column, or 9 for 'abs_principal'"""
        (itime, iresult, header) = case_tuple
        if iresult == 'abs_principal':
            return 9
        return iresult
    def get_default_legend_title(self, itime: int, case_tuple: CaseTuple) -> str:  # type: ignore
        """Composite Stress Layers: 1, 2, 3, 4"""
        (itime, iresult, header) = case_tuple
        #method_ = 'Composite Stress Layers:' if self.is_stress else 'Composite Strain Layers:'
        #self.layer_indices
        #self.result
        #method = method_ + ', '.join(str(idx) for idx in (self.layer_indices+1))
        #title = f'{self.title} {method}'
        if isinstance(iresult, str):
            # derived results (e.g., 'abs_principal')
            return self.result[iresult]
        results = list(self.result.values())
        try:
            result = results[iresult]
        except IndexError:  # pragma: no cover
            print(results)
            print(iresult)
            raise
        return result

    def _get_real_data(self, case_tuple: CaseTuple) -> np.ndarray:
        """gets the sparse (only elements/nodes with results) data"""
        (itime, iresult, header) = case_tuple
        if self.layer_indices == (-1, ):
            # All Layers
            self.layer_indices = self._get_default_tuple_indices()
        plies = self.data.ply_id[list(self.layer_indices)]
        if self.nodal_combine == 'Centroid':
            unused_eids, data = self._get_data(case_tuple).get_result(
                iresult, itime, ply=tuple(plies), derivation=self.min_max_method)
        else:
            unused_ids, data = self._get_data(case_tuple).get_result(
                iresult, itime, ply=tuple(plies), derivation=self.min_max_method,
                location='node', nodal_combine=self.nodal_combine,
                averaging_domain=self.averaging_domain, geometry=self.geometry)
        return data

    def get_domain_fringe_result(self, itime: int, case_tuple: CaseTuple,
                                 ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Gets (node_ids, domain_ids, values) for split-mesh nodal plotting."""
        (itime, iresult, header) = case_tuple
        if self.layer_indices == (-1, ):
            self.layer_indices = self._get_default_tuple_indices()
        plies = self.data.ply_id[list(self.layer_indices)]
        ids, data = self._get_data(case_tuple).get_result(
            iresult, itime, ply=tuple(plies), derivation=self.min_max_method,
            location='node', nodal_combine=self.nodal_combine,
            averaging_domain=self.averaging_domain, geometry=self.geometry)
        return ids[:, 0], ids[:, 1], data

    #def _get_complex_data(self, itime: int) -> np.ndarray:
        #return self._get_real_data(itime)

    def get_location_arrays(self) -> tuple[np.ndarray, np.ndarray]:
        #if self.nodal_combine == 'Centroid':
        all_ids = self.element_id
        ids = np.unique(self.case.element_layer[:, 0])
        #else:  # Corner
            #all_ids = self.node_id
            #ids = np.unique(self.element_node[:, 1])
        return all_ids, ids

    def get_fringe_result(self, itime: int,
                          case_tuple: CaseTuple) -> np.ndarray:
        fringe = self._get_fringe_data_dense(itime, case_tuple)
        return fringe
    def get_fringe_vector_result(self, itime: int,
                                 case_tuple: CaseTuple) -> tuple[np.ndarray, None]:
        fringe = self.get_fringe_result(itime, case_tuple)
        return fringe, None

    def _get_fringe_data_dense(self, itime: int, case_tuple: CaseTuple) -> np.ndarray:
        """gets the dense stress/strain result"""
        if self.nodal_combine != 'Centroid':
            if self.averaging_domain != AVERAGING_DOMAIN_ALL:
                return self._get_fringe_data_sparse(itime, case_tuple)
            (itime_c, iresult, header) = case_tuple
            if self.layer_indices == (-1, ):
                self.layer_indices = self._get_default_tuple_indices()
            plies = self.data.ply_id[list(self.layer_indices)]
            nids, vals = self._get_data(case_tuple).get_result(
                iresult, itime_c, ply=tuple(plies), derivation=self.min_max_method,
                location='node', nodal_combine=self.nodal_combine,
                averaging_domain=AVERAGING_DOMAIN_ALL, geometry=self.geometry)
            all_nids = self.geometry.node_id
            result_out = np.full(len(all_nids), np.nan, dtype=vals.dtype)
            inodes = np.searchsorted(all_nids, nids)
            valid = (inodes < len(all_nids)) & (all_nids[np.minimum(inodes, len(all_nids) - 1)] == nids)
            result_out[inodes[valid]] = vals[valid]
            return result_out

        normi = self._get_fringe_data_sparse(itime, case_tuple)
        if self.is_dense:
            return normi

        nelements = len(self.element_id)
        result_out = np.full(nelements, np.nan, dtype=normi.dtype)
        result_out[self.ielement] = normi
        return result_out

    def _get_fringe_data_sparse(self, itime: int, case_tuple: CaseTuple) -> np.ndarray:
        """gets the sparse stress/strain result"""
        assert self.is_real
        # multiple results
        # .0006 -> 0.0
        # .057 -> 0.0123
        # min
        data = self._get_real_data(case_tuple)
        #dxyz = data[itime, :, :]
        #else:
        #data = self._get_complex_data(case_tuple)
        assert len(data.shape) == 1, data.shape
        return data

    def _update_method(self, i: int, case_tuple: str,
                       method: str) -> str:
        if method == '':
            method = 'All Layers'
        assert method in self.get_methods(i, case_tuple)
        return method

    def get_default_scale(self, itime: int, res_name: str) -> float:
        return None
    def get_scale(self, itime: int, res_name: str) -> float:
        return 0.0
    def set_scale(self, itime: int, res_name: str) -> None:
        return

    def get_default_phase(self, itime: int, res_name: str) -> float:
        return 0.0
    def get_phase(self, itime: int, res_name: str) -> float:
        return 0.0
    def set_phase(self, itime: int, res_name: str) -> None:
        return
    #def get_phase(self, itime: int, case_tuple: str) -> int:
        #(itime, iresult, header) = case_tuple
        #if self.is_real:
            #return 0.0
        #phases = self.phases[self.layer_indices]
        #return phases[itime]
    #def set_phase(self, itime: int, case_tuple: str, phase: float) -> None:
        #(itime, iresult, header) = case_tuple
        #if self.is_real:
            #return
        #phases = self.phases[self.layer_indices]
        #phases[itime] = phase

    #-------------------------------------
    # unmodifyable getters

    def get_location(self, unused_i: int, unused_res_name: str) -> str:
        """the result type"""
        if self.nodal_combine == 'Centroid':
            return 'centroid'
        return 'node'

    #-------------------------------------
    def get_methods(self, itime: int, res_name: str) -> list[str]:
        layers = list(self.layer_map.values())
        return layers

    #def get_force_vector_result(self, itime: int, res_name: str) -> np.ndarray:
        #dxyz = self.get_result(itime, res_name, return_dense=True)
        #scale = 1.
        #return self.xyz, dxyz * scale

    #def get_vector_result(self, itime: int, res_name: str) -> tuple[np.ndarray, np.ndarray]:
        #dxyz = self.get_result(itime, res_name, return_dense=True)
        #scale = self.get_scale(itime, res_name)
        #deflected_xyz = self.xyz + scale * dxyz
        #return self.xyz, deflected_xyz

    #def get_vector_result_by_scale_phase(self, i: int, unused_name: str,
                                         #scale: float,
                                         #phase: float=0.) -> tuple[np.ndarray, np.ndarray]:
        #"""
        #Gets the real/complex deflection result

        #Parameters
        #----------
        #i : int
            #mode/time/loadstep number
        #name : str
            #unused; useful for debugging
        #scale : float
            #deflection scale factor; true scale
        #phase : float; default=0.0
            #phase angle (degrees); unused for real results

        #Returns
        #-------
        #xyz : (nnodes, 3) float ndarray
            #the nominal state
        #deflected_xyz : (nnodes, 3) float ndarray
            #the deflected state
        #"""
        #assert self.dim == 3, self.dim
        #assert len(self.xyz.shape) == 2, self.xyz.shape
        #if self.is_real:
            #deflected_xyz = self.xyz + scale * self.dxyz[i, :]
        #else:
            #assert isinstance(i, int), (i, phase)
            #assert isinstance(phase, float), (i, phase)
            #dxyz = self._get_complex_displacements_by_phase(i, phase)
            #deflected_xyz = self.xyz + scale * dxyz
        #assert len(deflected_xyz.shape) == 2, deflected_xyz.shape
        #return self.xyz, deflected_xyz

    def write_h5(self, h5_group) -> None:
        """Writes this CompositeStrainStressResults2 to an HDF5 group."""
        from pyNastran.gui.gui_objects.pynas_result_h5 import (
            dumps_tagged, write_op2_case_h5, write_vector_common_h5)
        write_vector_common_h5(self, h5_group)
        h5_group.attrs['transform'] = str(self.transform)
        h5_group.attrs['averaging_domain'] = str(self.averaging_domain)
        h5_group.create_dataset('result', data=dumps_tagged(self.result))
        h5_group.create_dataset('layer_indices', data=dumps_tagged(tuple(self.layer_indices)))
        write_op2_case_h5(h5_group.create_group('case'), self.case)

    @classmethod
    def load_h5(cls, h5_group, context=None) -> 'CompositeStrainStressResults2':
        """Loads a CompositeStrainStressResults2 from an HDF5 group written by ``write_h5``."""
        from pyNastran.gui.gui_objects.pynas_result_h5 import (
            attr_str, attr_opt_int, loads_tagged, load_op2_case_h5, restore_vector_common_h5)
        ctx = context or {}
        case = load_op2_case_h5(h5_group['case'])
        result = loads_tagged(h5_group['result'][()])
        obj = cls(
            subcase_id=int(h5_group.attrs['subcase_id']),
            model=ctx.get('model', None),
            element_id=ctx['element_id'],
            case=case,
            result=result,
            title=attr_str(h5_group, 'title_str', ''),
            data_format=attr_str(h5_group, 'data_format_default', '%g'),
            is_variable_data_format=bool(h5_group.attrs['is_variable_data_format']) if 'is_variable_data_format' in h5_group.attrs else False,
            nlabels=attr_opt_int(h5_group, 'nlabels'),
            labelsize=attr_opt_int(h5_group, 'labelsize'),
            ncolors=attr_opt_int(h5_group, 'ncolors'),
            colormap=attr_str(h5_group, 'colormap_default', ''),
            uname=attr_str(h5_group, 'uname', 'CompositeStressResults2'),
            geometry=ctx.get('geometry', None),
            element_rows=ctx.get('element_rows', None),
        )
        restore_vector_common_h5(obj, h5_group)
        if 'transform' in h5_group.attrs:
            obj.transform = attr_str(h5_group, 'transform', obj.transform)
        if 'averaging_domain' in h5_group.attrs:
            obj.averaging_domain = attr_str(h5_group, 'averaging_domain', obj.averaging_domain)
        if 'layer_indices' in h5_group:
            obj.layer_indices = tuple(loads_tagged(h5_group['layer_indices'][()]))
        return obj

    def __repr__(self) -> str:
        """defines str(self)"""
        msg = 'CompositeStrainStressResults2\n'
        #msg += f'    titles={self.titles!r}\n'
        msg += f'    subcase_id={self.subcase_id}\n'
        msg += f'    data_type={self.data_type!r}\n'
        msg += f'    is_real={self.is_real} is_complex={self.is_complex}\n'
        msg += f'    location={self.location!r}\n'
        msg += f'    header={self.headers!r}\n'
        msg += f'    data_format={self.data_formats!r}\n'
        msg += f'    uname={self.uname!r}\n'
        return msg

def get_composite_methods(key: int,
                          cases2: dict[int, Any],
                          is_stress: bool) -> tuple[Any, dict[str, str], list[str], str]:
    case = cases2[key]
    case_headers = case.get_headers()
    method_map, word = _composite_method_map(is_stress)
    methods = [method_map[headeri] for headeri in case_headers if headeri in method_map]

    # verify we don't crash when we try to pivot later
    # why does this happen???
    _datai = case.data[0, :, 0]
    _eids = case.element_layer[:, 0]
    _layer = case.element_layer[:, 1]
    unused_mytable, unused_myrows = pivot_table(_datai, _eids, _layer, shape=1)
    utable = unique2d(case.element_layer)
    assert np.array_equal(case.element_layer, utable)
    return case, method_map, methods, word

def _composite_method_map(is_stress: bool,
                          ) -> tuple[dict[str, str], str]:
    if is_stress:
        word = 'Stress'
        method_map = {
            #'fiber_distance' : 'FiberDist.',
            'o11' : 'Stress 11',
            'o22' : 'Stress 22',
            't12' : 'Stress 12',
            't1z' : 'Stress 1Z',
            't2z' : 'Stress 2Z',
            'angle' : 'Theta',
            'major' : 'Max Principal',
            'minor' : 'Min Principal',
            'max_shear' : 'Max Shear',
            'von_mises' : 'von Mises',
            # derived (not an OES column; last, so the positions are unchanged)
            'abs_principal' : 'Abs Principal',
        }
    else:
        word = 'Strain'
        method_map = {
            #'fiber_distance' : 'FiberDist.',
            'e11' : 'Strain 11',
            'e22' : 'Strain 22',
            'e12' : 'Strain 12',
            'e1z' : 'Strain 1Z',
            'e2z' : 'Strain 2Z',
            'angle' : 'Theta',
            'major' : 'Max Principal',
            'minor' : 'Min Principal',
            'max_shear' : 'Max Shear',
            'von_mises' : 'von Mises',
            # derived (not an OES column; last, so the positions are unchanged)
            'abs_principal' : 'Abs Principal',
        }
    #methods = ['fiber_distance'] + [method_map[headeri] for headeri in case_headers]
    #methods = case_headers
    return method_map, word

def _get_iresult_map(is_stress: bool) -> dict[str, str]:
    if is_stress:
        iresult_map = {
            0: 'o11',
            1: 'o22',
            3: 't12',
            4: 't1z',
            5: 't2z',
            6: 'angle',
            7: 'major',
            8: 'minor',
            9: 'von_mises',

            10: 'max_shear',
            11: 'fiber_distance',
            12: 'fiber_curvature',
        }
    else:
        iresult_map = {
            0: 'e11',
            1: 'e22',
            3: 'e12',
            4: 'e1z',
            5: 'e2z',
            6: 'angle',
            7: 'major',
            8: 'minor',
            9: 'von_mises',
            10: 'max_shear',
            11: 'fiber_distance',
            12: 'fiber_curvature',
        }
    return iresult_map
