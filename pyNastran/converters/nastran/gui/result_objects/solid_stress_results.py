from __future__ import annotations
#from collections import defaultdict
import numpy as np
from typing import Optional, Any, TYPE_CHECKING

from pyNastran.femutils.utils import get_rows, ElementRowMap
from pyNastran.gui.gui_objects.vector_results import VectorResultsCommon
from pyNastran.op2.tools.nodal_averaging import SolidStressStrainData, get_solid_cases
from pyNastran.op2.tools.result_transforms import (
    MATERIAL, SOLID_TRANSFORM_COLUMNS, ResultGeometry, get_transform_names,
    is_transformable_result,
    AVERAGING_DOMAIN_ALL, AVERAGING_DOMAIN_NONE, AVERAGING_DOMAINS,
    normalize_averaging_domain)
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.bdf import BDF
    from pyNastran.op2.op2 import OP2
    from pyNastran.op2.tables.oes_stressStrain.real.oes_solids import RealSolidArray
    CaseTuple = tuple[int, int, str]


class SolidStrainStressResults2(VectorResultsCommon):
    def __init__(self,
                 subcase_id: int,
                 model: BDF,
                 node_id: np.ndarray,
                 element_id: np.ndarray,
                 cases: list[RealSolidArray],
                 result_dict: dict[int | str, Any],
                 title: str,
                 #dim_max: float=1.0,
                 data_format: str='%g',
                 is_variable_data_format: bool=False,
                 nlabels=None, labelsize=None, ncolors=None,
                 colormap: str='',
                 set_max_min: bool=False,
                 uname: str='SolidStressStrainResults2',
                 geometry: Optional[ResultGeometry]=None,
                 element_rows: Optional[ElementRowMap]=None):
        """
        Defines a SolidStressResults/SolidStrainResults result

        Parameters
        ----------
        subcase_id : int
            the flag that points to self.subcases for a message
        model : BDF
            the geometry model
        node_id: (nnode,) int np.ndarray
            all the nodes ids in the model
        element_id: (nelement,) int np.ndarray
            all the element ids in the model
        cases: list[RealSolidArray]
            all the solid stress/strain cases for a given subcase
        result_dict: dict[int | str, Any]
            mapping of the result types
        title: str
            the legend title
        data_format: str='%g'
            ???
        is_variable_data_format: bool=False
            ???
        headers : list[str]
            the sidebar word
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
            the coords/nodes/CORDM for the 'Transform' pulldown; None -> 'Material' only
            ('Material' is the PSOLID CORDM frame, which is the OP2 output frame)
        element_rows : ElementRowMap; default=None
            maps element ids to rows when element_id isn't sorted
            (e.g., the GUI cells are grouped by element type);
            None -> element_id is sorted
        """
        self.geometry = geometry
        title = ''
        ntitles = 10
        VectorResultsCommon.__init__(
            self, subcase_id, title,
            cases, ntitles,
            data_format=data_format,
            is_variable_data_format=is_variable_data_format,
            nlabels=nlabels, labelsize=labelsize, ncolors=ncolors,
            colormap=colormap,
            #set_max_min: bool=False,
            uname=uname)

        self.layer_indices = (-1, )  # All
        i = -1
        name = ''

        # slice off the methods (from the boolean) and then pull the 0th one
        self.min_max_method = '' # self.has_derivation_transform(i, name)[1]['derivation'][0]
        self.transform = self.has_coord_transform(i, name)[1][0]
        self.nodal_combine = self.has_nodal_combine_transform(i, name)[1][0]
        self.averaging_domain = AVERAGING_DOMAIN_ALL

        self.dim = cases[0].data.ndim
        for case in cases:
            assert case.data.ndim == 3, case.data.shape

        self.is_stress = case.is_stress

        self.layer_map = {
            0: 'Centroid',  # default
            1: 'Corner',
        }

        #  global ids
        self.model = model
        self.node_id = node_id
        self.element_id = element_id

        # local case object
        #self.cases = cases
        self.result_dict = result_dict

        self.data_type = case.data.dtype.str # '<c8', '<f4'
        self.is_real = True if self.data_type in ['<f4', '<f8'] else False
        #self.is_real = dxyz.data.dtype.name in {'float32', 'float64'}
        self.is_complex = not self.is_real

        #ntimes = case.data.shape[0]
        # ------------------------------------------------------------------
        #linked_scale_factor = False
        #location = 'node'

        # the GUI-independent data/nodal averaging object
        self.data = SolidStressStrainData(cases, element_id, geometry=geometry)
        # transform name -> data in that frame; filled as needed
        self.transformed_data: dict[str, SolidStressStrainData] = {MATERIAL: self.data}

        # index of the result ids into the full element/node arrays
        self.inode = np.searchsorted(node_id, self.data.node_id)
        self.ielement_centroid = get_rows(element_id, self.data.element_id, element_rows)
        assert np.array_equal(element_id[self.ielement_centroid], self.data.element_id)

        # dense -> no missing nodes in the results set
        self.is_dense = (
            (len(element_id) == len(self.data.element_id)) and
            (len(node_id) == len(self.data.node_id)))
        ntimes = self.data.ntimes
        if self.is_stress:
            self.headers = ['SolidStress2'] * ntimes
        else:
            self.headers = ['SolidStrain2'] * ntimes
        str(self)

    @classmethod
    def add_stress(cls,
                   subcase_id: int,
                   model: BDF,
                   model_results: OP2,
                   element_id: np.ndarray,):
                   #is_variable_data_format: bool=False,
                   #prefix='stress'):
        out = cls.load_from_code(
            subcase_id, model, model_results, element_id,
            is_stress=True,
            require_results=True)
        return out

    @classmethod
    def add_strain(cls,
                   subcase_id: int,
                   model: BDF,
                   model_results: OP2,
                   element_id: np.ndarray,):
                   #is_variable_data_format: bool=False,
                   #prefix='stress'):
        out = cls.load_from_code(
            subcase_id, model, model_results, element_id,
            is_stress=False,
            require_results=True)
        return out

    @classmethod
    def load_from_code(cls,
                       subcase_id: int,
                       model: BDF,
                       model_results: OP2,
                       element_id: np.ndarray,
                       is_stress: bool,
                       #is_variable_data_format: bool=False,
                       #prefix='stress',
                       require_results: bool=True):
        """
        Builds the GUI result object without the GUI.

        For scripting, prefer pyNastran.op2.tools.nodal_averaging.SolidStressStrainData,
        which doesn't need the GUI case tuples.
        """
        solid_cases = get_solid_cases(
            model_results, subcase_id, is_stress, element_id=element_id)
        if len(solid_cases) == 0 and require_results:
            raise RuntimeError('no results found')

        # get the xyzs
        out = model.get_xyz_in_coord_array(
            cid=0, fdtype='float64', idtype='int64')
        nid_cp_cd, xyz_cid, unused_xyz_cp, unused_icd_transform, unused_icp_transform = out
        node_id = nid_cp_cd[:, 0]
        #------------------------------------------
        out = solid_cases_to_iresult(solid_cases, is_stress)
        iresult_to_title_annotation_map, word, max_sheari = out

        #------------------------------------------
        title = 'title'
        obj = SolidStrainStressResults2(
            subcase_id,
            model,
            node_id,
            element_id,
            solid_cases,
            iresult_to_title_annotation_map, title,
            is_variable_data_format=False,  # ???
            set_max_min=False)
        # data_format: str = '%g',
        # nlabels = None, labelsize = None, ncolors = None,
        # colormap: str = '',
        # uname: str = 'SolidStressStrainResults2'):

        return obj

    def get_methods(self, itime: int, res_name: str) -> list[str]:
        layers = list(self.layer_map.values())
        return layers

    def _get_default_tuple_indices(self) -> tuple[int, ...]:
        out = tuple(np.array(self._get_default_layer_indicies()) - 1)
        return out

    def _get_default_layer_indicies(self) -> tuple[int, ...]:
        return (0, )
        #default_indices = list(self.layer_map.keys())
        #default_indices.remove(0)
        #return default_indices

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
        transforms = self.has_coord_transform(itime, res_name)[1]
        #min_max_methods = self.has_derivation_transform(itime, res_name)[1]['derivation']
        combine_methods = self.has_nodal_combine_transform(itime, res_name)[1]

        # a nodal result's 'Global'/'Coord N' may not exist (e.g., no geometry)
        transform = transform if transform in transforms else transforms[0]
        #min_max_method = min_max_method if min_max_method else min_max_methods[0]
        nodal_combine = nodal_combine if nodal_combine else combine_methods[0]

        assert transform in transforms, transform
        #assert min_max_method in min_max_methods, min_max_method
        assert nodal_combine in combine_methods, nodal_combine

        #sidebar_kwargs = {
            #'min_max_method': min_max_method,
            #'transform': coord,
            #'nodal_combine': nodal_combine,
            #'methods_keys': keys_b,
        #}
        # if Both is selected, only use Both
        # methods = ['Both', 'Top', 'Bottom']
        self._method_keys_to_layer_indices(methods_keys)

        # doesn't matter cause it's already nodal
        #assert min_max_method in min_max_methods, min_max_method
        assert nodal_combine in combine_methods, nodal_combine
        #self.min_max_method = min_max_method
        self.nodal_combine = nodal_combine
        self.transform = transform
        domains = self.has_averaging_domain(itime, res_name)[1]
        if averaging_domain:
            averaging_domain = normalize_averaging_domain(averaging_domain)
        self.averaging_domain = (
            averaging_domain if averaging_domain in domains else AVERAGING_DOMAIN_ALL
        )

    def _method_keys_to_layer_indices(self,
                                      methods_keys: Optional[list[int]]=None,
                                      ) -> tuple[int, ...]:
        default_indices = self._get_default_layer_indicies()
        if methods_keys is None or len(methods_keys) == 0:
            # default; Centroid
            indices = default_indices
        elif 1 in methods_keys: # Centroid
            # Corner takes precendence (it has more data)
            indices = (1, )
        else:
            # Centroid is secondary (even though it's first)
            indices = (0, )
        self.layer_indices = indices
        #self.layer_indices = (1, )
    def set_to_centroid(self):
        self.layer_indices = (0, )
    def set_to_node(self, nodal_combine: str,
                    averaging_domain: str=AVERAGING_DOMAIN_ALL):
        self.layer_indices = (1, )
        self._set_nodal_combine_transform(nodal_combine)
        self.averaging_domain = normalize_averaging_domain(averaging_domain)

    def has_methods_table(self, i: int, res_name: str) -> bool:
        return True
    def has_coord_transform(self, i: int, res_name: str) -> tuple[bool, list[str]]:
        """['Material', 'Element', 'Global', 'Coord 1', ...]; Material is the PSOLID CORDM frame"""
        coord_ids = [] if self.geometry is None else self.geometry.coord_ids
        if not coord_ids or not is_transformable_result(res_name, SOLID_TRANSFORM_COLUMNS):
            # principal/von Mises/max shear are invariant
            return True, [MATERIAL]
        return True, get_transform_names(
            coord_ids, include_material=True, include_element=True, native=MATERIAL)

    def _get_data(self, case_tuple: tuple) -> SolidStressStrainData:
        """gets the data in the self.transform frame; invariant results use the original"""
        if not is_transformable_result(case_tuple, SOLID_TRANSFORM_COLUMNS):
            return self.data
        if self.transform not in self.transformed_data:
            self.transformed_data[self.transform] = self.data.transform_to_coord(
                self.transform, self.geometry)
        return self.transformed_data[self.transform]
    def has_derivation_transform(self, i: int, case_tuple: CaseTuple,
                                 ) -> tuple[bool, dict[str, Any]]:
        """min/max/avg"""
        #(itime, iresult, header) = case_tuple
        #out = {
            #'tooltip': 'Method to reduce multiple nodes into a single nodal/elemental value',
            #'derivation': ['Centroid',
                           #'Absolute Max', 'Min', 'Max', 'Mean', 'Std. Dev.', 'Difference',
                           ##'Derive/Average'
                           #],
        #}
        #return True, out
        return False, {}
    def _set_nodal_combine_transform(self, nodal_combine: str) -> None:
        itime = -1
        res_name = ''
        junk, allowed = self.has_nodal_combine_transform(itime, res_name)
        assert nodal_combine in allowed, f'nodal_combine={nodal_combine!r} is not allowed; allowed={allowed}'
        self.nodal_combine = nodal_combine
    def has_nodal_combine_transform(self, i: int, res_name: str) -> tuple[bool, list[str]]:
        """elemental -> nodal (only applies for Corner)"""
        return True, ['Absolute Max', 'Mean', 'Max', 'Min',
                      'Difference', 'Std. Dev.',]

    def has_averaging_domain(self, i: int, res_name: str) -> tuple[bool, list[str]]:
        """Patran-style nodal averaging domain (only applies for Corner)"""
        if self.geometry is None:
            return True, [AVERAGING_DOMAIN_ALL, AVERAGING_DOMAIN_NONE]
        return True, list(AVERAGING_DOMAINS)

    def get_averaging_domain(self, i: int, res_name: str) -> str:
        if self.get_location(i, res_name) != 'node':
            return AVERAGING_DOMAIN_ALL
        return self.averaging_domain
    # 'Nodal Max'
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
        title = 'Solid Stress'
        method = 'Absolute Max'
        header = 'Static'
        nodal_combine = 'Nodal Max'
        returns 'Solid Stress (Center, Absolute Max; Max, Static): sigma11'

        returns 'Solid Stress (Centroid, Static): sigma11'
        """
        # overwrite itime based on linked_scale factor
        (itime, iresult, header) = case_tuple
        itime, unused_case_flag = self.get_case_flag(itime, case_tuple)

        default_indices = self._get_default_tuple_indices() # 0-based
        if self.layer_indices == default_indices:
            self.layer_indices = (0, )

        if self.layer_indices == (0, ):
            layer_str = self.layer_map[0]  # Centroid
        elif self.layer_indices == (1, ):
            layer_str = self.layer_map[1]  # Corner
        else:  # pragma: no cover
            raise RuntimeError(self.layer_indices)
        self.layer_indices

        result = get_solid_result(self.result_dict, iresult, index=1)

        title = self.get_legend_title(itime, case_tuple)
        transform = '' if self.transform == MATERIAL else f'{self.transform}, '
        if layer_str == 'Centroid':
            #'Solid Stress; Centroid (Static): von Mises'
            annotation_label = f'Solid {title} ({layer_str}, {transform}{header}): {result}'
        else:
            #'Solid Stress; Corner (Mean; Static): von Mises'
            domain = '' if self.averaging_domain == AVERAGING_DOMAIN_ALL else f'{self.averaging_domain}, '
            annotation_label = f'Solid {title} ({layer_str}, {self.nodal_combine}, {domain}{transform}{header}): {result}'
        #return self.uname
        return annotation_label

    def get_case_flag(self, i: int,
                      case_tuple: CaseTuple) -> tuple[int,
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

    #def get_default_legend_title(self, itime: int, case_tuple: CaseTuple) -> str:
        #(itime, iresult, header) = case_tuple
        ##method_ = 'Composite Stress Layers:' if self.is_stress else 'Composite Strain Layers:'
        ##self.layer_indices
        #results = list(self.result.values())
        ##method = method_ + ', '.join(str(idx) for idx in (self.layer_indices+1))
        ##method = method.strip()
        ##title = f'{self.title} {method}'
        #title = results[iresult][0]  # sidebar label=legend
        #return title
    def get_legend_tuple(self, itime: int, case_tuple: CaseTuple) -> int:
        (itime, iresult, header) = case_tuple
        return iresult
    def get_default_legend_title(self, itime: int, case_tuple: CaseTuple) -> str:
        """Composite Stress Layers: 1, 2, 3, 4"""
        (itime, iresult, header) = case_tuple
        #method_ = 'Composite Stress Layers:' if self.is_stress else 'Composite Strain Layers:'
        #self.layer_indices
        #self.result
        #method = method_ + ', '.join(str(idx) for idx in (self.layer_indices+1))
        #title = f'{self.title} {method}'
        result = get_solid_result(self.result_dict, iresult, index=0)
        return result

    def _get_real_data(self, case_tuple: CaseTuple) -> np.ndarray:
        (itime, iresult, header) = case_tuple

        #ilayer = self.layer_indices
        if self.layer_indices == (-1, ):
            self.layer_indices = (0, )

        #self.case.get_headers()
        #['oxx', 'oyy', 'ozz', 'txy', 'tyz', 'txz', 'omax', 'omid', 'omin', von_mises]
        if self.layer_indices == (0, ):  # Centroid
            data = self._get_centroid_result(itime, iresult)
        elif self.layer_indices == (1, ):  # Corner
            data = self._get_nodal_result(itime, iresult)
        #elif self.nodal_combine == 'Nodal Max':
        #elif self.nodal_combine == 'Nodal Min':
        #elif self.nodal_combine == 'Nodal Mean':
        #elif self.nodal_combine == 'Nodal Abs Max':
        #elif self.nodal_combine == 'Nodal Std. Dev.':
        #elif self.nodal_combine == 'Nodal Difference':
        else:  # pragma: no cover
            raise RuntimeError(self.nodal_combine)

        assert len(data.shape) == 1, data.shape
        return data

    def get_case_tuple(self, itime: int, result_name: str,
                       ) -> tuple[int, int | str, str]:
        assert itime <= self.data.ntimes
        result_name = result_name.lower()
        if result_name in self.result_dict:
            iresult = result_name

        # result_dict = {
        #     0: ('Normal XX', 'XX'),
        #     1: ('Normal YY', 'YY'),
        #     2: ('Normal ZZ', 'ZZ'),
        #     3: ('Shear XY', 'XY'),
        #     4: ('Shear YZ', 'YZ'),
        #     5: ('Shear XZ', 'XZ'),
        #     6: ('Max Principal', 'Max Principal'),
        #     8: ('Min Principal', 'Min Principal'),
        #     7: ('Mid Principal', 'Mid Principal'),
        #     9: ('von Mises', 'von Mises'),
        #     'max_shear': ('Max Shear', 'Max Shear'),
        # }
        elif result_name in (0, 'xx', 'normal xx'):
            iresult = 0
        elif result_name in (1, 'yy', 'normal yy'):
            iresult = 1
        elif result_name in (2, 'zz', 'normal zz'):
            iresult = 2
        elif result_name in (3, 'xy', 'shear xy'):
            iresult = 3
        elif result_name in (4, 'yz', 'shear xy'):
            iresult = 4
        elif result_name in (5, 'xz', 'shear xz'):
            iresult = 5
            #     6: ('Max Principal', 'Max Principal'),
            #     8: ('Min Principal', 'Min Principal'),
            #     7: ('Mid Principal', 'Mid Principal'),
            #     9: ('von Mises', 'von Mises'),
            #     'max_shear': ('Max Shear', 'Max Shear'),
        elif result_name in {'von_mises', 'max_shear'}:
            iresult = result_name if result_name in self.result_dict else 9
            # is_von_mises = solid_case.is_von_mises
            # assert isinstance(is_von_mises, bool), is_von_mises
            # von_misesi = 9 if is_von_mises else 'von_mises'
            # max_sheari = 9 if not is_von_mises else 'max_shear'
            # iresult = result_name
        else:  # pragma: no cover
            raise RuntimeError(result_name)
        return (itime, iresult, '')

    def _get_centroid_result(self, itime: int,
                             iresult: int | str) -> np.ndarray:
        """Centroid; derive and no averaging"""
        unused_eids, data = self._get_data((itime, iresult)).get_result(iresult, itime, location='centroid')
        return data

    def _get_nodal_result(self, itime: int,
                          iresult: int | str) -> np.ndarray:
        """Corner; derive, then combine at the nodes"""
        unused_nids, data = self._get_data((itime, iresult)).get_result(
            iresult, itime, location='node', nodal_combine=self.nodal_combine,
            averaging_domain=self.averaging_domain, geometry=self.geometry)
        return data

    def get_domain_fringe_result(self, itime: int, case_tuple: CaseTuple,
                                 ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Gets (node_ids, domain_ids, values) for split-mesh nodal plotting."""
        (itime, iresult, header) = case_tuple
        ids, data = self._get_data((itime, iresult)).get_result(
            iresult, itime, location='node', nodal_combine=self.nodal_combine,
            averaging_domain=self.averaging_domain, geometry=self.geometry)
        return ids[:, 0], ids[:, 1], data

    #def _get_complex_data(self, itime: int) -> np.ndarray:
        #return self._get_real_data(itime)

    def _get_fringe_data_sparse(self, itime: int,
                                case_tuple: CaseTuple) -> np.ndarray:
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

    def _get_fringe_data_dense(self, itime: int,
                               case_tuple: CaseTuple) -> np.ndarray:
        data = self._get_fringe_data_sparse(itime, case_tuple)
        location = self.get_location(0, 0)
        if location == 'node' and self.averaging_domain != AVERAGING_DOMAIN_ALL:
            return data
        if self.is_dense:
            return data

        if location == 'node':
            nnode = len(self.node_id)
            result_out = np.full(nnode, np.nan, dtype=data.dtype)
            result_out[self.inode] = data
        else:
            nelements = len(self.element_id)
            result_out = np.full(nelements, np.nan, dtype=data.dtype)
            result_out[self.ielement_centroid] = data
        return result_out

    def get_location_arrays(self) -> tuple[np.ndarray, np.ndarray]:
        if self.layer_indices == (0, ):  # Centroid
            all_ids = self.element_id
            ids = np.unique(self.data.element_id)
        elif self.layer_indices == (1, ):  # Corner
            all_ids = self.node_id
            ids = self.data.node_id
        return all_ids, ids

    def get_fringe_result(self, itime: int,
                          case_tuple: CaseTuple) -> np.ndarray:
        """
        gets the 'typical' result which is a vector
         - GuiResult:           fringe; (n,)   array
         - DisplacementResults: vector; (n, 3) array
        """
        fringe = self._get_fringe_data_dense(itime, case_tuple)
        return fringe

    def get_fringe_vector_result(self, itime: int,
                                 case_tuple: CaseTuple) -> tuple[np.ndarray, None]:
        """
        gets the 'typical' result which is a vector
         - GuiResult:           fringe; (n,)   array
         - DisplacementResults: vector; (n, 3) array
        """
        fringe = self.get_fringe_result(itime, case_tuple)
        return fringe, None

    def get_default_scale(self, itime: int, res_name: str) -> float:
        return 0.0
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
        if self.layer_indices == (0, ):
            return 'centroid'
        return 'node'
        #return self.location

    #-------------------------------------

    #def get_force_vector_result(self, itime: int, res_name: str) -> np.ndarray:
        #dxyz = self._get_fringe_data_dense(itime, res_name)
        #scale = 1.
        #return self.xyz, dxyz * scale

    #def get_vector_result(self, itime: int, res_name: str) -> tuple[np.ndarray, np.ndarray]:
        #dxyz = self._get_fringe_data_dense(itime, res_name)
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
        """Writes this SolidStrainStressResults2 to an HDF5 group."""
        from pyNastran.gui.gui_objects.pynas_result_h5 import (
            dumps_tagged, write_op2_case_h5, write_vector_common_h5)
        write_vector_common_h5(self, h5_group)
        h5_group.attrs['transform'] = str(self.transform)
        h5_group.attrs['averaging_domain'] = str(self.averaging_domain)
        h5_group.create_dataset('result_dict', data=dumps_tagged(self.result_dict))
        h5_group.create_dataset('layer_indices', data=dumps_tagged(tuple(self.layer_indices)))
        cases_grp = h5_group.create_group('cases')
        for idx, case in enumerate(self.cases):
            write_op2_case_h5(cases_grp.create_group(str(idx)), case)

    @classmethod
    def load_h5(cls, h5_group, context=None) -> 'SolidStrainStressResults2':
        """Loads a SolidStrainStressResults2 from an HDF5 group written by ``write_h5``."""
        from pyNastran.gui.gui_objects.pynas_result_h5 import (
            attr_str, attr_opt_int, loads_tagged, load_op2_case_h5, restore_vector_common_h5)
        ctx = context or {}
        cases_grp = h5_group['cases']
        cases = [
            load_op2_case_h5(cases_grp[k])
            for k in sorted(cases_grp.keys(), key=int)
        ]
        result_dict = loads_tagged(h5_group['result_dict'][()])
        obj = cls(
            subcase_id=int(h5_group.attrs['subcase_id']),
            model=ctx.get('model', None),
            node_id=ctx['node_id'],
            element_id=ctx['element_id'],
            cases=cases,
            result_dict=result_dict,
            title=attr_str(h5_group, 'title_str', ''),
            data_format=attr_str(h5_group, 'data_format_default', '%g'),
            is_variable_data_format=bool(h5_group.attrs['is_variable_data_format']) if 'is_variable_data_format' in h5_group.attrs else False,
            nlabels=attr_opt_int(h5_group, 'nlabels'),
            labelsize=attr_opt_int(h5_group, 'labelsize'),
            ncolors=attr_opt_int(h5_group, 'ncolors'),
            colormap=attr_str(h5_group, 'colormap_default', ''),
            uname=attr_str(h5_group, 'uname', 'SolidStressStrainResults2'),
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
        msg = 'SolidStrainStressResults2\n'
        #msg += f'    titles={self.titles!r}\n'
        msg += f'    subcase_id={self.subcase_id}\n'
        msg += f'    data_type={self.data_type!r}\n'
        msg += f'    is_real={self.is_real} is_complex={self.is_complex}\n'
        #msg += f'    location={self.location!r}\n'
        msg += f'    header={self.headers!r}\n'
        msg += f'    data_format={self.data_formats!r}\n'
        msg += f'    uname={self.uname!r}\n'
        return msg


def get_solid_result(result_dict: dict[int | str, Any],
                     iresult: int | str, index: int) -> str:
    """
    values
    0=title, 'annotation'
    ('sAbs Principal', 'Abs Principal')
    """
    assert index in (0, 1), index
    results = result_dict[iresult]
    return results[index]

def solid_cases_to_iresult(solid_cases: list,
                           is_stress: bool) -> tuple[dict[int, tuple[str, str]],
                                                     str, int | str]:
    solid_case = solid_cases[0]
    #solid_case_headers = solid_case.get_headers()
    is_von_mises = solid_case.is_von_mises
    assert isinstance(is_von_mises, bool), is_von_mises
    von_misesi = 9 if is_von_mises else 'von_mises'
    max_sheari = 9 if not is_von_mises else 'max_shear'

    if is_stress:
        #['oxx', 'oyy', 'ozz', 'txy', 'tyz', 'txz', 'omax', 'omid', 'omin', von_mises]
        iresult_to_title_annotation_map = {
            # iresult: (sidebar_label, annotation)
            0: ('Normal XX', 'XX'),
            1: ('Normal YY', 'YY'),
            2: ('Normal ZZ', 'ZZ'),
            3: ('Shear XY', 'XY'),
            4: ('Shear YZ', 'YZ'),
            5: ('Shear XZ', 'XZ'),

            6: ('Max Principal', 'Max Principal'),
            8: ('Min Principal', 'Min Principal'),
            7: ('Mid Principal', 'Mid Principal'),
            #'abs_principal': ('sAbs Principal', 'Abs Principal'),
            von_misesi: ('von Mises', 'von Mises'), # the magnitude is large
            max_sheari: ('Max Shear', 'Max Shear'), # the magnitude is large
        }
        word = 'Stress'
    else:
        iresult_to_title_annotation_map = {
            # iresult: (sidebar_label, annotation)
            0: ('Normal XX', 'XX'),
            1: ('Normal YY', 'YY'),
            2: ('Normal ZZ', 'ZZ'),
            3: ('Shear XY', 'XY'),
            4: ('Shear YZ', 'YZ'),
            5: ('Shear XZ', 'XZ'),

            6: ('Max Principal', 'Max Principal'),
            8: ('Min Principal', 'Min Principal'),
            7: ('Mid Principal', 'Mid Principal'),
            von_misesi: ('von Mises', 'von Mises'), # the magnitude is small
            max_sheari: ('Max Shear', 'Max Shear'), # the magnitude is small
        }
        word = 'Strain'
    return iresult_to_title_annotation_map, word, max_sheari
