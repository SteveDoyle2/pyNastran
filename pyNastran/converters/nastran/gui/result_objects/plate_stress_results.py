from __future__ import annotations
import numpy as np
from typing import Optional, Any, TYPE_CHECKING

from pyNastran.femutils.utils import get_rows, ElementRowMap
from pyNastran.gui.gui_objects.vector_results import VectorResultsCommon
from pyNastran.op2.tools.nodal_averaging import (
    PlateStressStrainData, DERIVATION_METHODS, get_plate_cases)
from pyNastran.op2.tools.result_transforms import (
    ELEMENT, PLATE_TRANSFORM_COLUMNS, ResultGeometry, get_transform_names,
    is_transformable_result,
    AVERAGING_DOMAIN_ALL, AVERAGING_DOMAIN_NONE, AVERAGING_DOMAINS,
    normalize_averaging_domain)

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.bdf import BDF
    from pyNastran.op2.op2 import OP2
    from pyNastran.op2.tables.oes_stressStrain.real.oes_plates import RealPlateArray


NODAL_COMBINE_TRANSFORMS = [
    'Centroid', 'Absolute Max', 'Mean', 'Min', 'Max',
    'Std. Dev.', 'Difference']


class PlateStrainStressResults2(VectorResultsCommon):
    def __init__(self,
                 subcase_id: int,
                 model: BDF,
                 node_id: np.ndarray,
                 element_id: np.ndarray,
                 cases: list[RealPlateArray],
                 result: str,
                 title: str,
                 is_fiber_distance: bool,
                 #dim_max: float=1.0,
                 data_format: str='%g',
                 is_variable_data_format: bool=False,
                 nlabels=None, labelsize=None, ncolors=None,
                 colormap: str='',
                 set_max_min: bool=False,
                 uname: str='PlateStressStrainResults2',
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
            the coords/nodes for the 'Transform' pulldown; None -> 'Element' only
            ('Element' is the OP2 output frame)
        element_rows : ElementRowMap; default=None
            maps element ids to rows when element_id isn't sorted
            (e.g., the GUI cells are grouped by element type);
            None -> element_id is sorted
        """
        assert isinstance(is_fiber_distance, bool), is_fiber_distance
        self.geometry = geometry
        title = ''
        ntitles = 8
        VectorResultsCommon.__init__(
            self, subcase_id, title,
            cases,
            ntitles,
            data_format=data_format,
            is_variable_data_format=is_variable_data_format,
            nlabels=nlabels, labelsize=labelsize, ncolors=ncolors,
            colormap=colormap,
            #set_max_min: bool=False,
            uname=uname)
        self.layer_indices = (-1, )  # All
        self.is_fiber_distance = is_fiber_distance
        i = -1
        name = (0, 0, '')

        # slice off the methods (from the boolean) and then pull the 0th one
        self.min_max_method = self.has_derivation_transform(i, name)[1]['derivation'][0]
        self.transform = self.has_coord_transform(i, name)[1][0]
        self.nodal_combine = self.has_nodal_combine_transform(i, name)[1][0]
        self.averaging_domain = AVERAGING_DOMAIN_ALL

        self.dim = cases[0].data.ndim
        for case in cases:
            assert case.data.ndim == 3, case.data.shape

        self.is_stress = case.is_stress
        if self.is_stress:
            self.iresult_map = {
                #0 : 'FiberCurvature',
                0 : 'FiberDistance',
                1 : 'XX Stress',
                2 : 'YY Stress',
                3 : 'XY Stress',
                4 : 'Theta',
                5 : 'MaxPrincipal Stress',
                6 : 'MinPrincipal Stress',
                7 : 'AbsPrincipal Stress',  # special
                8 : 'von Mises Stress',     # special
                9 : 'Max Shear Stress',     # special
            }
        else:
            self.iresult_map = {
                #0 : 'FiberCurvature',
                0 : 'FiberDistance',
                1 : 'XX Strain',
                2 : 'YY Strain',
                3 : 'XY Strain',
                4 : 'Theta',
                5 : 'MaxPrincipal Strain',
                6 : 'MinPrincipal Strain',
                7 : 'AbsPrincipal Strain', # special
                8 : 'von Mises Strain',    # special
                9 : 'Max Shear Strain',    # special
            }
        if self.is_fiber_distance:
            self.layer_map = {
                0: 'Both',
                1: 'Bottom',
                2: 'Top',
            }
        else:
            # STRAIN(STRCUR): row 0 is the membrane strain, row 1 is the
            # curvature; they have different units, so 'Both' shows the
            # membrane strain (see _get_layer_indices)
            self.layer_map = {
                0: 'Both',
                1: 'Membrane',
                2: 'Curvature',
            }
            self.iresult_map[0] = 'FiberCurvature'

        self.data_format = data_format

        #  global ids
        self.model = model
        self.node_id = node_id
        self.element_id = element_id

        # local case object
        #self.cases = cases
        assert isinstance(result, dict), result
        self.result = result

        self.data_type = case.data.dtype.str # '<c8', '<f4'
        self.is_real = True if self.data_type in ['<f4', '<f8'] else False
        #self.is_real = dxyz.data.dtype.name in {'float32', 'float64'}
        self.is_complex = not self.is_real

        #ntimes = case.data.shape[0]
        #self.headers = ['PlateResult2'] * ntimes

        self.location = 'centroid'

        # the GUI-independent data/derivation/nodal averaging object
        self.data = PlateStressStrainData(cases, geometry, element_id)
        # transform name -> data in that frame; filled as needed
        self.transformed_data: dict[str, PlateStressStrainData] = {ELEMENT: self.data}

        # index of the result ids into the full element/node arrays
        self.ielement_centroid = get_rows(element_id, self.data.element_id, element_rows)
        self.inode = np.searchsorted(node_id, self.data.node_id)

        # dense -> no missing nodes in the results set
        self.is_dense = (
            (len(element_id) == len(self.data.element_id)) and
            (len(node_id) == len(self.data.node_id))
        )
        ntimes = self.data.ntimes
        if self.is_stress:
            self.headers = ['PlateStress2'] * ntimes
        else:
            self.headers = ['PlateStrain2'] * ntimes
        str(self)

    @classmethod
    def load_from_code(cls,
                       subcase_id: int,
                       model: BDF,
                       model_results: OP2,
                       element_id: np.ndarray,
                       #cases: list[RealPlateArray],
                       #subcase_key: int,
                       is_stress: bool,
                       geometry: Optional[ResultGeometry]=None,
                       #is_variable_data_format: bool=False,
                       #prefix='stress',
                       node_id: Optional[np.ndarray]=None,
                       require_results: bool=True):
        """
        Builds the GUI result object without the GUI.

        For scripting, prefer pyNastran.op2.tools.nodal_averaging.PlateStressStrainData,
        which doesn't need the GUI case tuples.
        """
        plate_cases = get_plate_cases(
            model_results, subcase_id, is_stress, element_id=element_id)
        if len(plate_cases) == 0 and require_results:
            raise RuntimeError('no results found')
        if geometry is None:
            geometry = ResultGeometry.from_bdf(model)
        if node_id is None:
            node_id = geometry.node_id
        #------------------------------------------
        out = plate_cases_to_iresult(plate_cases, is_stress)
        iresult_to_title_annotation_map, is_fiber_distance, word, max_sheari = out

        #------------------------------------------
        title = 'title'
        obj = PlateStrainStressResults2(
            subcase_id,
            model,
            node_id,
            element_id,
            plate_cases,
            iresult_to_title_annotation_map, title,
            is_fiber_distance,
            is_variable_data_format=False,  # ???
            set_max_min=False,
            geometry=geometry)
        return obj

    def set_centroid(self,
                     top_bottom_both: str='Both',
                     min_max_method: str='Absolute Max') -> None:
        """elemental"""
        self._set_top_bottom_both(top_bottom_both)
        self._set_derivation_method(min_max_method)
        self.transform = ELEMENT
        self.nodal_combine = 'Centroid'

    def set_corner(self,
                   top_bottom_both: str='Both',
                   min_max_method: str='Absolute Max',
                   nodal_combine_method: str='Mean',
                   averaging_domain: str=AVERAGING_DOMAIN_ALL) -> None:
        """elemental -> nodal"""
        self._set_top_bottom_both(top_bottom_both)
        self._set_derivation_method(min_max_method)
        assert nodal_combine_method.title() != 'Centroid', f'nodal_combine_method={nodal_combine_method}'
        self.transform = ELEMENT
        self._set_nodal_combine_method(nodal_combine_method)
        self.averaging_domain = normalize_averaging_domain(averaging_domain)

    def _set_top_bottom_both(self, top_bottom_both: str) -> None:
        top_bottom_both = top_bottom_both.lower()
        assert top_bottom_both in {'top', 'bottom', 'both'}, top_bottom_both
        if top_bottom_both == 'both':
            layer_indices = (0, 1)
        elif top_bottom_both == 'bottom':
            layer_indices = (0,)
        elif top_bottom_both == 'top':
            layer_indices = (1,)
        self.layer_indices = layer_indices

    def _set_nodal_combine_method(self, nodal_combine_method: str) -> None:
       nodal_combine_method = nodal_combine_method.title()
       assert nodal_combine_method in NODAL_COMBINE_TRANSFORMS, f'nodal_combine_method={nodal_combine_method!r}'
       self.nodal_combine = nodal_combine_method

    def _set_derivation_method(self, min_max_method: str) -> None:
        """elemental -> nodal"""
        min_max_method = min_max_method.title()
        assert min_max_method in DERIVATION_METHODS, f'min_max_method={min_max_method!r}'
        self.min_max_method = min_max_method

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
                         **kwargs) -> None:
        assert len(kwargs) == 0, kwargs
        transform, min_max_method, nodal_combine = _check_sidebar_args(
            self, itime, res_name,
            transform, min_max_method, nodal_combine)

        #sidebar_kwargs = {
            #'min_max_method': min_max_method,
            #'transform': coord,
            #'nodal_combine': nodal_combine,
            #'methods_keys': keys_b,
        #}
        # if Both is selected, only use Both
        # methods = ['Both', 'Top', 'Bottom']
        default_indices = self._get_default_layer_indicies()
        if methods_keys is None or len(methods_keys) == 0:
            # default; All
            indices = default_indices
        elif 0 in methods_keys: # Both
            # include all components b/c All is selected
            indices = default_indices
        else:
            # no 0 (Both) in methods_keys
            # update the indices to correspond to the array
            #methods_keys.sort()
            indices = methods_keys
        self.layer_indices = tuple(np.array(indices, dtype='int32') - 1)
        #self.layer_indices = (1, )

        # doesn't matter cause it's already nodal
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
        """['Element', 'Material', 'Global', 'Coord 1', ...]; Element is the OP2 frame"""
        coord_ids = [] if self.geometry is None else self.geometry.coord_ids
        if not coord_ids or not is_transformable_result(res_name, PLATE_TRANSFORM_COLUMNS):
            # principal/von Mises/max shear are invariant
            return True, [ELEMENT]
        return True, get_transform_names(
            coord_ids, include_material=True, include_element=True, native=ELEMENT)

    def _get_data(self, case_tuple: tuple) -> PlateStressStrainData:
        """gets the data in the self.transform frame; invariant results use the original"""
        if not is_transformable_result(case_tuple, PLATE_TRANSFORM_COLUMNS):
            return self.data
        if self.transform not in self.transformed_data:
            self.transformed_data[self.transform] = self.data.transform_to_coord(
                self.transform, self.geometry)
        return self.transformed_data[self.transform]
    def has_derivation_transform(self, i: int, case_tuple: tuple) -> tuple[bool, list[str]]:
        """min/max/avg"""
        if not isinstance(case_tuple, tuple):
            return True, {}
        #(itime, iresult, header) = case_tuple
        imax = 5
        imin = 6
        iresult = case_tuple[1]
        mini = ['Max'] if iresult != imin else []
        maxi = ['Min'] if iresult != imax else []
        derivation = ['Absolute Max'] + mini + maxi + [
            'Mean', 'Std. Dev.', 'Difference']
        #'Derive/Average'

        out = {
            'tooltip': 'Method to reduce multiple layers (top/btm) into a single nodal/elemental value',
            'derivation': derivation,
        }
        return True, out
    def has_nodal_combine_transform(self, i: int, res_name: str) -> tuple[bool, list[str]]:
        """elemental -> nodal"""
        return True, NODAL_COMBINE_TRANSFORMS

    def has_averaging_domain(self, i: int, res_name: str) -> tuple[bool, list[str]]:
        """Patran-style nodal averaging domain"""
        if self.geometry is None:
            return True, [AVERAGING_DOMAIN_ALL, AVERAGING_DOMAIN_NONE]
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
    # --------------------------------------------------------------
    def get_location(self, itime: int, case_tuple: str) -> str:
        if self.nodal_combine == 'Centroid':
            return 'centroid'
        return 'node'

    def get_annotation(self, itime: int, case_tuple: str) -> str:
        """
        A header is the thingy that goes in the lower left corner
        title = 'Plate Stress'
        method = 'Absolute Max'
        header = 'Static'
        nodal_combine = 'Nodal Max'
        returns 'Plate Stress Both (Absolute Max; Nodal Max, Static): sigma11'
        """
        # overwrite itime based on linked_scale factor
        (itime, iresult, header) = case_tuple
        itime, unused_case_flag = self.get_case_flag(itime, case_tuple)

        layer_indices = self._get_layer_indices()  # 0-based
        if len(layer_indices) == 2:
            layer_str = 'Both'
        else:
            # layer_map[0] is 'Both'
            layer_str = self.layer_map[layer_indices[0] + 1]  # Bottom/Top

        result = get_plate_result(self.result, iresult, index=1)

        #'Compostite Plate Stress (Absolute Max; Static): sigma11'
        #annotation_label = f'{self.title}; {layer_str} ({self.min_max_method}, {self.nodal_combine}, {header}): {result}'

        title = self.get_legend_title(itime, case_tuple)
        transform = '' if self.transform == ELEMENT else f'{self.transform}, '
        domain = (
            '' if self.nodal_combine == 'Centroid' or self.averaging_domain == AVERAGING_DOMAIN_ALL
            else f'{self.averaging_domain}, '
        )
        annotation_label = f'Plate {title}; {layer_str} ({self.min_max_method}, {self.nodal_combine}, {domain}{transform}{header})'

        #return self.uname
        return annotation_label

    def get_case_flag(self, i,
                      case_tuple: tuple[int, int, str]) -> tuple[int,
                                                                 tuple[int, int, tuple, str, str]]:
        """
        itime = 0
        iresult = 0 # o11
        layer_indices = (1, 2)
        min_max_method = 'Absolute Max'
        nodal_combine = 'Centroid'
        """
        (itime, iresult, header) = case_tuple
        #if self.is_linked_scale_factor:
            #itime = 0

        return itime, (itime, iresult, self.layer_indices, self.min_max_method,
                       self.nodal_combine, self.transform, self.averaging_domain)

    def get_default_legend_title(self, itime: int, case_tuple: str) -> str:
        (itime, iresult, header) = case_tuple
        #method_ = 'Composite Stress Layers:' if self.is_stress else 'Composite Strain Layers:'
        #self.layer_indices
        #method = method_ + ', '.join(str(idx) for idx in (self.layer_indices+1))
        #method = method.strip()
        #title = f'{self.title} {method}'

        # sidebar label=legend
        #('Normal XX', 'XX')
        title_label = self.result[iresult]
        title = title_label[0]
        return title

    def get_legend_tuple(self, itime: int, case_tuple: str) -> int:
        (itime, iresult, header) = case_tuple
        return iresult

    def get_legend_title(self, itime: int, case_tuple: str):
        """Composite Stress Layers: 1, 2, 3, 4"""
        (itime, iresult, header) = case_tuple
        #method_ = 'Composite Stress Layers:' if self.is_stress else 'Composite Strain Layers:'
        #self.layer_indices
        #self.result
        #method = method_ + ', '.join(str(idx) for idx in (self.layer_indices+1))
        #title = f'{self.title} {method}'
        result = get_plate_result(self.result, iresult, index=0)
        return result

    def _get_layer_indices(self) -> tuple[int, ...]:
        """
        Gets the 0-based layers to use.

        (-1, ) is 'Both'.  For STRAIN(STRCUR), the membrane strain and
        curvature can't be combined, so 'Both' is the membrane strain.
        """
        layer_indices = (0, 1) if self.layer_indices == (-1, ) else tuple(self.layer_indices)
        if not self.data.is_fiber_distance and len(layer_indices) > 1:
            layer_indices = (0, )
        return layer_indices

    def _get_real_data(self, case_tuple: int) -> np.ndarray:
        """gets the sparse (only elements/nodes with results) data"""
        (itime, iresult, header) = case_tuple
        layer_indices = self._get_layer_indices()
        plate_data = self._get_data(case_tuple)
        if self.nodal_combine == 'Centroid':
            unused_ids, data = plate_data.get_result(
                iresult, itime, location='centroid', layer=layer_indices,
                derivation=self.min_max_method)
        else:
            unused_ids, data = plate_data.get_result(
                iresult, itime, location='node', layer=layer_indices,
                derivation=self.min_max_method, nodal_combine=self.nodal_combine,
                averaging_domain=self.averaging_domain, geometry=self.geometry)
        return data

    def get_domain_fringe_result(self, itime: int, case_tuple: tuple,
                                 ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Gets (node_ids, domain_ids, values) for split-mesh nodal plotting."""
        (itime, iresult, header) = case_tuple
        layer_indices = self._get_layer_indices()
        plate_data = self._get_data(case_tuple)
        ids, data = plate_data.get_result(
            iresult, itime, location='node', layer=layer_indices,
            derivation=self.min_max_method, nodal_combine=self.nodal_combine,
            averaging_domain=self.averaging_domain, geometry=self.geometry)
        return ids[:, 0], ids[:, 1], data

    def _get_fringe_data_sparse(self, itime: int, case_tuple: str) -> np.ndarray:
        """gets the sparse fringe"""
        #method = self._update_method(itime, case_tuple, method)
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

    def _get_fringe_data_dense(self, itime: int, case_tuple: str) -> np.ndarray:
        """gets the dense fringe"""
        data = self._get_fringe_data_sparse(itime, case_tuple)
        location = self.get_location(0, '')
        if location == 'node' and self.averaging_domain != AVERAGING_DOMAIN_ALL:
            return data
        if self.is_dense:
            return data

        if location == 'node':
            nnode = len(self.node_id)
            result_out = np.full(nnode, np.nan, dtype=data.dtype)
            result_out[self.inode] = data
        else:
            nelement = len(self.element_id)
            result_out = np.full(nelement, np.nan, dtype=data.dtype)
            result_out[self.ielement_centroid] = data
        return result_out

    def get_location_arrays(self) -> tuple[np.ndarray, np.ndarray]:
        if self.nodal_combine == 'Centroid':
            all_ids = self.element_id
            ids = np.unique(self.data.element_id)
        else:  # Corner
            all_ids = self.node_id
            ids = self.data.node_id
        return all_ids, ids

    def get_fringe_result(self, itime: int, res_name: str) -> np.ndarray:
        """get_fringe_value"""
        fringe = self._get_fringe_data_dense(itime, res_name)
        return fringe
    def get_fringe_vector_result(self, itime: int, res_name: str) -> tuple[np.ndarray, None]:
        """get_fringe_value"""
        fringe = self.get_fringe_result(itime, res_name)
        return fringe, None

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

    #def get_location(self, unused_i: int, unused_res_name: str) -> str:
        #"""the result type"""
        #return self.location

    #-------------------------------------
    def get_methods(self, itime: int, res_name: str) -> list[str]:
        layers = list(self.layer_map.values())
        return layers

    #def get_force_vector_result(self, itime: int, res_name: str) -> np.ndarray:
        #fringe, dxyz = self.get_fringe_vector_result(itime, res_name)
        #scale = 1.
        #return self.xyz, dxyz * scale

    #def get_vector_result(self, itime: int, res_name: str) -> tuple[np.ndarray, np.ndarray]:
        #frnige, dxyz = self.get_fringe_vector_result(itime, res_name)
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

    def write_h5(self, h5_group) -> None:
        """Writes this PlateStrainStressResults2 to an HDF5 group."""
        from pyNastran.gui.gui_objects.pynas_result_h5 import (
            dumps_tagged, write_op2_case_h5, write_vector_common_h5)
        write_vector_common_h5(self, h5_group)
        h5_group.attrs['is_fiber_distance'] = bool(self.is_fiber_distance)
        h5_group.attrs['transform'] = str(self.transform)
        h5_group.attrs['averaging_domain'] = str(self.averaging_domain)
        h5_group.create_dataset('result', data=dumps_tagged(self.result))
        h5_group.create_dataset('layer_indices', data=dumps_tagged(tuple(self.layer_indices)))
        cases_grp = h5_group.create_group('cases')
        for idx, case in enumerate(self.cases):
            write_op2_case_h5(cases_grp.create_group(str(idx)), case)

    @classmethod
    def load_h5(cls, h5_group, context=None) -> 'PlateStrainStressResults2':
        """Loads a PlateStrainStressResults2 from an HDF5 group written by ``write_h5``."""
        from pyNastran.gui.gui_objects.pynas_result_h5 import (
            attr_str, attr_opt_int, loads_tagged, load_op2_case_h5, restore_vector_common_h5)
        ctx = context or {}
        cases_grp = h5_group['cases']
        cases = [
            load_op2_case_h5(cases_grp[k])
            for k in sorted(cases_grp.keys(), key=int)
        ]
        result = loads_tagged(h5_group['result'][()])
        obj = cls(
            subcase_id=int(h5_group.attrs['subcase_id']),
            model=ctx.get('model', None),
            node_id=ctx['node_id'],
            element_id=ctx['element_id'],
            cases=cases,
            result=result,
            title=attr_str(h5_group, 'title_str', ''),
            is_fiber_distance=bool(h5_group.attrs['is_fiber_distance']),
            data_format=attr_str(h5_group, 'data_format_default', '%g'),
            is_variable_data_format=bool(h5_group.attrs['is_variable_data_format']) if 'is_variable_data_format' in h5_group.attrs else False,
            nlabels=attr_opt_int(h5_group, 'nlabels'),
            labelsize=attr_opt_int(h5_group, 'labelsize'),
            ncolors=attr_opt_int(h5_group, 'ncolors'),
            colormap=attr_str(h5_group, 'colormap_default', ''),
            uname=attr_str(h5_group, 'uname', 'PlateStressStrainResults2'),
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


def get_plate_result(result: dict[str, Any],
                     iresult: int | str, index: int):
    """
    values
    0=title, 'annotation'
    ('sAbs Principal', 'Abs Principal')
    """
    assert index in (0, 1), index
    #if isinstance(iresult, int):
        #assert iresult >= 0, iresult
    results = result[iresult]
    return results[index]
    #elif iresult == 'von_mises':
        #word = 'von Mises'
    #elif iresult == 'max_shear':
        #word = 'Max Shear'
    #elif iresult == 'abs_principal':
        #word = 'Abs Principal'
    #else:
        #raise RuntimeError(iresult)
    #return word


def _check_sidebar_args(plate: PlateStrainStressResults2,
                        itime: int, res_name: tuple,
                        transform: str, # Material
                        min_max_method: str, # Absolute Max
                        nodal_combine: str): # Centroid
    transforms = plate.has_coord_transform(itime, res_name)[1]
    min_max_methods = plate.has_derivation_transform(itime, res_name)[1]['derivation']
    combine_methods = plate.has_nodal_combine_transform(itime, res_name)[1]

    # a nodal result's 'Global'/'Coord N' may not exist (e.g., no geometry)
    transform = transform if transform in transforms else transforms[0]
    min_max_method = min_max_method if min_max_method else min_max_methods[0]
    nodal_combine = nodal_combine if nodal_combine else combine_methods[0]

    assert transform in transforms, transform
    assert min_max_method in min_max_methods, min_max_method
    assert nodal_combine in combine_methods, nodal_combine
    return transform, min_max_method, nodal_combine

def _get_plates(model: OP2,
                key: tuple[int, int],
                is_stress: bool,
                prefix: str) -> tuple[str, list, int, int]:
    if isinstance(key, int):
        subcase_id = key
        analysis_code = -1
    else:
        subcase_id = key[0]
        analysis_code = key[1]
        #print("***stress eids=", eids)

    assert isinstance(prefix, str), f'prefix={prefix}'
    if prefix == 'modal_contribution':
        results = model.op2_results.modal_contribution
        preword = 'Modal Contribution '
    elif prefix == '':
        if is_stress:
            results = model.op2_results.stress
        else:
            results = model.op2_results.strain
        preword = ''
    else:  # pragma: no cover
        raise NotImplementedError(f'prefix={prefix}')

    if is_stress:
        plates = [
            results.ctria3_stress, results.cquad4_stress,
            results.ctria6_stress, results.cquad8_stress,
            results.ctriar_stress, results.cquadr_stress, # results.cquad_stress,
        ]
        word = preword + 'Stress'
    else:
        plates = [
            results.ctria3_strain, results.cquad4_strain,
            results.ctria6_strain, results.cquad8_strain,
            results.ctriar_strain, results.cquadr_strain, # results.cquad_strain,
        ]
        word = preword + 'Strain'

    plates2 = [plate for plate in plates if len(plate)]
    return plates2, word, subcase_id, analysis_code

def plate_cases_to_iresult(plate_cases: list,
                           is_stress: bool) -> tuple[dict[int, tuple[str, str]],
                                                     bool, str, int | str]:
    plate_case = plate_cases[0]
    is_fiber_distance = plate_case.is_fiber_distance
    is_von_mises = plate_case.is_von_mises
    assert isinstance(is_von_mises, bool), is_von_mises
    von_misesi = 7 if is_von_mises else 'von_mises'
    max_sheari = 7 if not is_von_mises else 'max_shear'
    # STRAIN(FIBER) vs STRAIN(STRCUR); these are different quantities
    fiber = (('FiberDistance', 'Fiber Distance') if is_fiber_distance else
             ('FiberCurvature', 'Fiber Curvature'))
    # print(case_headers)
    if is_stress:
        # [fiber_dist, 'oxx', 'oyy', 'txy', 'angle', 'omax', 'omin', ovm]
        iresult_to_title_annotation_map = {
            # iresult: (sidebar_label, annotation)
            0: fiber,
            1: ('Normal XX', 'XX'),
            2: ('Normal YY', 'YY'),
            3: ('Shear XY', 'XY'),
            4: ('Theta', 'Theta'),
            5: ('Max Principal', 'Max Principal'),
            6: ('Min Principal', 'Min Principal'),
            'abs_principal': ('Abs Principal', 'Abs Principal'),
            von_misesi: ('von Mises', 'von Mises'),  # the magnitude is large
            max_sheari: ('Max Shear', 'Max Shear'),  # the magnitude is large
        }
        word = 'Stress'
    else:
        iresult_to_title_annotation_map = {
            # iresult: (sidebar_label, annotation)
            # 'fiber_curvature' : 'FiberCurvature',
            0: fiber,
            1: ('Normal XX', 'XX'),
            2: ('Normal YY', 'YY'),
            3: ('Shear XY', 'XY'),
            4: ('Theta', 'Theta'),
            5: ('Max Principal', 'Max Principal'),
            6: ('Min Principal', 'Min Principal'),
            'abs_principal': ('Abs Principal', 'Abs Principal'),
            von_misesi: ('von Mises', 'von Mises'),  # the magnitude is small
            max_sheari: ('Max Shear', 'Max Shear'),  # the magnitude is small
        }
        word = 'Strain'
    return iresult_to_title_annotation_map, is_fiber_distance, word, max_sheari
