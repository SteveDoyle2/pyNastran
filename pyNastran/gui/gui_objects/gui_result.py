"""
defines:
 - GuiResultCommon
 - GuiResult

"""
from __future__ import annotations
from abc import abstractmethod
from typing import Any, Optional, TYPE_CHECKING
import numpy as np
from pyNastran.utils.numpy_utils import integer_types, integer_float_types
if TYPE_CHECKING:  # pragma: no cover
    import numpy.typing as npt
    from pyNastran.op2.tables.ogf_gridPointForces.ogf_objects import RealGridPointForceArray

REAL_TYPES = ['<i4', '<i8', '<f4', '<f8',
              '|i1',  # this is a boolean
              #'|b1', # this is officially a boolean...
              '>i4', '>i8', '>f4', '>f8']
#COMPLEX_TYPES = ['<c8']
INT_TYPES = ['<i4', '<i8', '|i1',
             '>i4', '>i8']


class GuiResultCommon:
    def __init__(self):
        self.class_name = self.__class__.__name__
        self.is_real = False
        self.is_complex = False
        self.has_methods_table(0, 'test')
        self.has_coord_transform(0, 'test')
        self.has_derivation_transform(0, 'test')
        self.has_nodal_combine_transform(0, 'test')
        self.has_output_checks(0, 'test')
        self.is_method_array = False

    #def get_data_type(self, i: int, name: str):  # pragma: no cover
        #raise NotImplementedError(f'{self.class_name}.get_data_type')

    #def get_annotation(self, i: int, name: str):  # pragma: no cover
        #raise NotImplementedError(f'{self.class_name}.get_annotation')

    def set_sidebar_args(self, i: int, name: str, **kwargs) -> None:
        pass

    def has_methods_table(self, i: int, res_name: str) -> bool:
        return False

    def has_coord_transform(self, i: int, name: str) -> tuple[bool, list[str]]:  # pragma: no cover
        raise NotImplementedError(f'{self.class_name}.has_coord_transform')

    def has_derivation_transform(self, i: int, res_name: str,
                                 ) -> tuple[bool, dict[str, Any]]:  # pragma: no cover
        """min/max/avg"""
        raise NotImplementedError(f'{self.class_name}.has_derivation_transform')

    def has_nodal_combine_transform(self, i: int, resname: str) -> tuple[bool, list[str]]:
        """elemental -> nodal"""
        raise NotImplementedError(f'{self.class_name}.has_nodal_combine_transform')

    def has_averaging_domain(self, i: int, resname: str) -> tuple[bool, list[str]]:
        """Patran-style nodal averaging domain (All / By Property / By Material / ...)"""
        return False, []

    def get_averaging_domain(self, i: int, resname: str) -> str:
        """Returns the active averaging domain ('All' when unsplit)."""
        return 'All'

    def has_output_checks(self, i: int, resname: str) -> tuple[bool, bool, bool,
                                                               bool, bool, bool]:
        is_enabled_fringe = False
        is_checked_fringe = True
        is_enabled_disp = False
        is_checked_disp = False
        is_enabled_vector = False
        is_checked_vector = False
        out = (
            is_enabled_fringe, is_checked_fringe,
            is_enabled_disp, is_checked_disp,
            is_enabled_vector, is_checked_vector)
        return out

    def deflects(self, unused_i: int, unused_res_name: str) -> bool:
        """deflection is opt-in"""
        return False

    def is_normal_result(self, i: int, name: str) -> bool:
        """normal result is opt-in"""
        return False

    def get_data_format(self, i: int, name: str):  # pragma: no cover
        raise NotImplementedError(f'{self.class_name}.get_data_format')

    def get_location(self, i: int, name: str):  # pragma: no cover
        raise NotImplementedError(f'{self.class_name}.get_location')

    def get_legend_title(self, i: int, name: str):  # pragma: no cover
        raise NotImplementedError(f'{self.class_name}.get_legend_title')

    def get_nlabels_labelsize_ncolors_colormap(self, i: int, name: str):  # pragma: no cover
        raise NotImplementedError(f'{self.class_name}.get_nlabels_labelsize_ncolors_colormap')

    @abstractmethod
    def get_imin_imax(self, i: int, name: str,
                      ) -> tuple[int, int] | tuple[None, None]:  # pragma: no cover
        raise NotImplementedError(f'{self.class_name}.get_imin_imax')

    @abstractmethod
    def get_min_max(self, i: int, name: str):  # pragma: no cover
        raise NotImplementedError(f'{self.class_name}.get_min_max')

    #@abstractmethod
    #def get_scalar(self, i: int, name: str):  # pragma: no cover
        #raise NotImplementedError(f'{self.class_name}.get_scalar')

    @abstractmethod
    def get_methods(self, i: int, name: str) -> list[str]:  # pragma: no cover
        raise NotImplementedError(f'{self.class_name}.get_methods')

    @abstractmethod
    def get_fringe_result(self, i: int, name: str) -> Any:  # pragma: no cover
        raise NotImplementedError(f'{self.class_name}.get_fringe_result')

    @abstractmethod
    def get_fringe_vector_result(self, i: int, name: str) -> tuple[Any, Any]:  # pragma: no cover
        raise NotImplementedError(f'{self.class_name}.get_fringe_vector_result')

    def get_labels(self, i: int, name: str) -> Optional[dict[int, str]]:
        """string labels of an integer (categorical) result: {code: label}; None = numeric"""
        return getattr(self, 'string_labels', None)

    def get_vector_size(self, i: int, name: str) -> int:
        """vector_size=1 is the default"""
        return 1

    def get_scale(self, i: int, name: str) -> float:
        return 0.0

    def get_arrow_scale(self, i: int, name: str) -> float:
        return 0.0

    def get_phase(self, i: int, name: str) -> Optional[float]:
        return None

    #------------
    # setters

    def set_data_format(self, i: int, name: str, data_format):  # pragma: no cover
        raise NotImplementedError(self.class_name)

    def set_min_max(self, i: int, name: str, min_value: float, max_value: float):  # pragma: no cover
        raise NotImplementedError(self.class_name)

    def set_legend_title(self, i: int, name: str, title):  # pragma: no cover
        raise NotImplementedError(self.class_name)

    def set_nlabels_labelsize_ncolors_colormap(self, i: int, name: str, nlabels, labelsize,
                                               ncolors, colormap):  # pragma: no cover
        raise NotImplementedError(self.class_name)

    def set_scale(self, i: int, name: str, scale):
        raise RuntimeError('This object cannot set a displacement scale factor.')

    def set_arrow_scale(self, i: int, name: str, scale):
        raise RuntimeError('This object cannot set a vector scale factor.')

    def set_phase(self, i: int, name: str, phase) -> None:
        pass

    #------------
    # default getters
    def get_default_data_format(self, i: int, name: str):  # pragma: no cover
        raise NotImplementedError(self.class_name)

    def get_default_min_max(self, i: int, name: str) -> tuple[float, float]:  # pragma: no cover
        raise NotImplementedError(self.class_name)

    def get_default_legend_title(self, i: int, name: str):  # pragma: no cover
        raise NotImplementedError(self.class_name)

    def get_default_nlabels_labelsize_ncolors_colormap(self, i: int, name: str):  # pragma: no cover
        raise NotImplementedError(self.class_name)

    def get_default_scale(self, i: int, name: str) -> float:
        return 0.

    def get_default_arrow_scale(self, i: int, name: str) -> float:
        return 0.

    def get_default_phase(self, i: int, name: str) -> None:
        return None

    def _get_complex_displacements_by_phase(self, i: int, name: str, phase: float):
        raise NotImplementedError(self.class_name)


class NullResult(GuiResultCommon):
    def __init__(self):
        super(NullResult, self).__init__()

    #def get_scalar(self, i: int, name: str) -> None:
        #return None

    def __repr__(self) -> str:
        msg = '<NormalResult>'
        return msg


class GridPointForceResult(GuiResultCommon):
    def __init__(self, subcase_id: int,
                 header: str, title: str,
                 gpforce_array: RealGridPointForceArray,
                 nnodes: int,
                 uname: str='GridPointForceResult'):
        """
        Parameters
        ----------
        subcase_id : int
            the flag that points to self.subcases for a message
        header : str
            the sidebar word
        title : str
            the legend title
        uname : str
            some unique name for ...
        """
        GuiResultCommon.__init__(self)

        self.subcase_id = subcase_id
        self.title = title
        self.header = header
        #self.scale = scale
        #self.location = location
        self.location = 'node'
        self.subcase_id = subcase_id
        self.uname = uname
        assert isinstance(nnodes, int), nnodes
        super(GridPointForceResult, self).__init__()
        self.gpforce_array = gpforce_array
        self.nnodes = nnodes

    def has_coord_transform(self, i: int, name: str) -> tuple[bool, list[str]]:
        return False, []

    def has_derivation_transform(self, i: int, res_name: str,
                                 ) -> tuple[bool, dict[str, Any]]:
        """min/max/avg"""
        return False, {}

    def has_nodal_combine_transform(self, i: int, resname: str) -> tuple[bool, list[str]]:
        """elemental -> nodal"""
        return False, []

    #def get_scalar(self, i: int, name: str) -> None:
        #return None

    def get_fringe_result(self, i: int, name: str) -> np.ndarray:
        fringe = np.full(self.nnodes, np.nan, dtype='float32')
        return fringe

    def get_fringe_vector_result(self, i: int, name: str) -> tuple[np.ndarray, None]:
        fringe = self.get_fringe_result(i, name)
        return fringe, None

    def get_legend_title(self, i: int, name: str) -> str:
        return self.title

    def get_location(self, i: int, name: str) -> str:
        return self.location

    def get_annotation(self, i: int, name: str) -> str:
        return self.header

    def get_methods(self, i: int, name: str) -> list[None]:
        return [None]

    def get_data_format(self, i: int, name: str) -> None:
        return None

    def get_nlabels_labelsize_ncolors_colormap(self, i: int, name: str) -> tuple[Any, Any, Any, Any]:
        return None, None, None, None

    def get_default_data_format(self, i: int, name: str) -> None:
        return None

    def get_default_min_max(self, i: int, name: str) -> tuple[Optional[float], Optional[float]]:
        return np.nan, np.nan

    def get_default_legend_title(self, i: int, name: str) -> str:
        return self.title

    def get_default_nlabels_labelsize_ncolors_colormap(self, i: int, name: str) -> tuple[Any, Any, Any, Any]:
        return None, None, None, None

    def set_nlabels_labelsize_ncolors_colormap(self, i: int, name: str,
                                               nlabels, labelsize, ncolors, colormap) -> None:
        return

    def get_imin_imax(self, i: int, name: str) -> tuple[int, int]:
        return 0, 0

    def get_min_max(self, i: int, name: str) -> tuple[float, float]:
        return np.nan, np.nan

    def write_h5(self, h5_group) -> None:
        """Writes this GridPointForceResult to an HDF5 group (h5_tables.Group)."""
        from pyNastran.gui.gui_objects.pynas_result_h5 import write_op2_case_h5
        h5_group.attrs['class_obj'] = self.__class__.__name__
        h5_group.attrs['version'] = '1.0'
        h5_group.attrs['subcase_id'] = int(self.subcase_id)
        h5_group.attrs['header'] = str(self.header)
        h5_group.attrs['title'] = str(self.title)
        h5_group.attrs['nnodes'] = int(self.nnodes)
        h5_group.attrs['uname'] = str(self.uname)
        if self.gpforce_array is not None:
            write_op2_case_h5(h5_group.create_group('gpforce_array'), self.gpforce_array)

    @classmethod
    def load_h5(cls, h5_group, context: Optional[dict[str, Any]] = None) -> GridPointForceResult:
        """Loads a GridPointForceResult from an HDF5 group written by ``write_h5``."""
        from pyNastran.gui.gui_objects.pynas_result_h5 import attr_str, load_op2_case_h5
        gpforce_array = load_op2_case_h5(h5_group['gpforce_array']) if 'gpforce_array' in h5_group else None
        nnodes = int(h5_group.attrs['nnodes']) if 'nnodes' in h5_group.attrs else int((context or {}).get('nnodes', 0))
        return cls(
            subcase_id=int(h5_group.attrs['subcase_id']),
            header=attr_str(h5_group, 'header', ''),
            title=attr_str(h5_group, 'title', ''),
            gpforce_array=gpforce_array,
            nnodes=nnodes,
            uname=attr_str(h5_group, 'uname', 'GridPointForceResult'),
        )

    def __repr__(self) -> str:
        msg = '<GridPointForceResult>'
        return msg


class NormalResult(GuiResultCommon):
    def __init__(self, subcase_id: int,
                 header: str, title: str,
                 nlabels=2, labelsize=5, ncolors=2,
                 colormap: str='jet',
                 data_format: str='%.1f',
                 uname: str='NormalResult',
                 normals: Optional[np.ndarray]=None):
        """
        subcase_id : int
            the flag that points to self.subcases for a message
        header : str
            the sidebar word
        title : str
            the legend title
        #location : str
            #node, centroid
        #scalar : (n,) ndarray
            #the data to make a contour plot with
        data_format : str
            the type of data result (e.g. '%i', '%.2f', '%.3f')
        uname : str
            some unique name for ...
        normals : (ncells, 3) float ndarray; default=None
            the unit normal of each cell (same order as the grid cells);
            non-shell cells are NaN or 0.0 and get no arrow.
            None : only color the front (red) and back (blue) faces

        Notes
        -----
        When normals is set, the GUI also draws a normal arrow at the
        center of each shell (pointing out of the red/front face).
        """
        GuiResultCommon.__init__(self)
        self.scalar = None
        self.normals = normals
        self.subcase_id = subcase_id
        self.title = title
        self.header = header
        self.data_format = data_format

        self.nlabels = nlabels
        self.labelsize = labelsize
        self.ncolors = ncolors
        self.colormap = colormap
        self.nlabels_default = nlabels
        self.labelsize_default = labelsize
        self.ncolors_default = ncolors
        self.colormap_default = colormap

        self.title_default = self.title
        self.header_default = self.header
        self.data_format_default = self.data_format

        self.min_value = -1.
        self.max_value = 1.
        self.min_default = -1.
        self.max_default = 1.
        self.uname = uname

    def has_coord_transform(self, i: int, name: str) -> tuple[bool, list[str]]:
        return False, []

    def has_derivation_transform(self, i: int, res_name: str,
                                 ) -> tuple[bool, dict[str, Any]]:
        """min/max/avg"""
        return False, {}

    def has_nodal_combine_transform(self, i: int, resname: str) -> tuple[bool, list[str]]:
        """elemental -> nodal"""
        return False, []

    def get_data_type(self, i: int, name: str):
        #print('Aname=%r data_type=%s fmt=%s' % (self.title, self.data_type, self.data_format))
        return self.data_type

    def get_data_format(self, i: int, name: str):
        #print('Bname=%r data_type=%s fmt=%s' % (self.title, self.data_type, self.data_format))
        return self.data_format

    def get_location(self, i: int, name: str):
        #print('Cname=%r data_type=%s fmt=%s' % (self.title, self.data_type, self.data_format))
        return None

    def get_annotation(self, i: int, name: str):
        return self.header

    def get_legend_title(self, i: int, name: str):
        return self.title

    def get_phase(self, i: int, name: str):
        return None

    def get_nlabels_labelsize_ncolors_colormap(self, i: int, name: str):
        #self.ncolors = 1000
        return self.nlabels, self.labelsize, self.ncolors, self.colormap

    def get_imin_imax(self, i: int, name: str) -> tuple[None, None]:
        return None, None

    def get_min_max(self, i: int, name: str):
        return self.min_value, self.max_value

    #def get_scalar(self, i: int, name: str) -> np.ndarray:
        #return self.scalar

    #------------
    # setters

    def set_data_format(self, i: int, name: str, data_format):
        self.data_format = data_format

    def set_min_max(self, i: int, name: str, min_value, max_value):
        self.min_value = min_value
        self.max_value = max_value

    def set_scale(self, i: int, name: str, scale):
        raise RuntimeError('This object cannot set a displacement scale factor.')

    def set_arrow_scale(self, i: int, name: str, scale):
        raise RuntimeError('This object cannot set a vector scale factor.')

    def set_legend_title(self, i: int, res_name: str, title: str) -> None:
        self.title = title

    #def set_phase(self, i: int, name: str, phase):
        #pass

    def set_nlabels_labelsize_ncolors_colormap(self, i: int, name: str, nlabels, labelsize,
                                               ncolors, colormap):
        self.nlabels = nlabels
        self.labelsize = labelsize
        self.ncolors = ncolors
        self.colormap = colormap

    #------------
    # default getters
    def get_default_data_format(self, i: int, name: str):
        return self.data_format_default

    def get_default_min_max(self, i: int, name: str) -> tuple[float, float]:
        return self.min_default, self.max_default

    def get_default_scale(self, i: int, name: str) -> float:
        return 0.

    def get_default_arrow_scale(self, i: int, name: str) -> float:
        return 0.

    def get_default_phase(self, i: int, name: str) -> None:
        return None

    def get_default_legend_title(self, i: int, name: str) -> str:
        return self.title_default

    def get_default_nlabels_labelsize_ncolors_colormap(self, i: int, name: str):
        return (self.nlabels_default, self.labelsize_default,
                self.ncolors_default, self.colormap_default)

    #------------
    # unmodifyable getters
    def get_scale(self, i: int, name: str) -> float:
        return 0.

    def get_arrow_scale(self, i: int, name: str) -> float:
        return 0.

    def get_methods(self, i: int, name: str) -> list[str]:
        return ['centroid']

    def get_fringe_result(self, i: int, name: str) -> None:
        return None

    def get_fringe_vector_result(self, i: int, name: str) -> tuple[None, None]:
        return None, None

    def is_normal_result(self, i: int, name: str) -> bool:
        """normal result is opt-in"""
        return True

    def write_h5(self, h5_group) -> None:
        """Writes this NormalResult to an HDF5 group (h5_tables.Group)."""
        h5_group.attrs['class_obj'] = self.__class__.__name__
        h5_group.attrs['version'] = '1.0'
        h5_group.attrs['subcase_id'] = int(self.subcase_id)
        h5_group.attrs['header'] = str(self.header)
        h5_group.attrs['header_default'] = str(self.header_default)
        h5_group.attrs['title'] = str(self.title)
        h5_group.attrs['title_default'] = str(self.title_default)
        h5_group.attrs['uname'] = str(self.uname)
        h5_group.attrs['data_format'] = str(self.data_format)
        h5_group.attrs['data_format_default'] = str(self.data_format_default)
        h5_group.attrs['colormap'] = str(self.colormap)
        h5_group.attrs['colormap_default'] = str(self.colormap_default)
        h5_group.attrs['min_value'] = float(self.min_value)
        h5_group.attrs['max_value'] = float(self.max_value)
        h5_group.attrs['min_default'] = float(self.min_default)
        h5_group.attrs['max_default'] = float(self.max_default)
        for attr in ('nlabels', 'nlabels_default', 'labelsize', 'labelsize_default',
                     'ncolors', 'ncolors_default'):
            val = getattr(self, attr, None)
            if val is not None:
                h5_group.attrs[attr] = int(val)
        normals = getattr(self, 'normals', None)
        if normals is not None:
            h5_group.create_dataset('data', data=np.asarray(normals))

    @classmethod
    def load_h5(cls, h5_group) -> NormalResult:
        """Loads a NormalResult from an HDF5 group written by ``write_h5``."""
        def _s(key: str, default: str='') -> str:
            val = h5_group.attrs[key] if key in h5_group.attrs else default
            if isinstance(val, (bytes, np.bytes_)):
                return bytes(val).decode('utf-8')
            return str(val)

        def _opt_int(key: str) -> Optional[int]:
            return int(h5_group.attrs[key]) if key in h5_group.attrs else None

        obj = cls(
            subcase_id=int(h5_group.attrs['subcase_id']),
            header=_s('header_default', _s('header')),
            title=_s('title_default', _s('title')),
            nlabels=_opt_int('nlabels_default'),
            labelsize=_opt_int('labelsize_default'),
            ncolors=_opt_int('ncolors_default'),
            colormap=_s('colormap_default', ''),
            data_format=_s('data_format_default', '%.1f'),
            uname=_s('uname', 'NormalResult'),
        )
        obj.header = _s('header', obj.header)
        obj.title = _s('title', obj.title)
        obj.data_format = _s('data_format', obj.data_format)
        obj.colormap = _s('colormap', obj.colormap)
        obj.nlabels = _opt_int('nlabels')
        obj.labelsize = _opt_int('labelsize')
        obj.ncolors = _opt_int('ncolors')
        obj.min_value = float(h5_group.attrs['min_value'])
        obj.max_value = float(h5_group.attrs['max_value'])
        obj.min_default = float(h5_group.attrs['min_default'])
        obj.max_default = float(h5_group.attrs['max_default'])
        if 'data' in h5_group:
            obj.normals = h5_group['data'][()]
        return obj

    def __repr__(self):
        msg = 'NormalResult\n'
        msg += '    uname=%r\n' % self.uname
        return msg


class GuiResult(GuiResultCommon):
    deflects = False

    def __init__(self, subcase_id: int, header: str, title: str, location: str,
                 scalar: npt.NDArray[np.int_] | npt.NDArray[np.float64],
                 mask_value: Optional[int]=None, nlabels: Optional[int]=None,
                 labelsize: Optional[int]=None, ncolors: Optional[int]=None,
                 colormap: str='',
                 data_map: Any=None,
                 data_format: Optional[str]=None,
                 scale_type: str='',
                 uname: str='GuiResult',
                 labels: Optional[dict[int, str]]=None):
        """
        Parameters
        ----------
        subcase_id : int
            the flag that points to self.subcases for a message
        header : str
            the sidebar word that goes in the lower left
        title : str
            the legend title
        location : str
            node, centroid
        scalar : (n,) int/float ndarray
            the data to make a contour plot with
        mask_value : int; default=None
            the NaN marker when scalars are ints
        data_format : str
            the type of data result (e.g. '%i', '%.2f', '%.3f')
        data_map : dict[???, ???]
            ???
        uname : str
            some unique name for ...
        labels : dict[int, str]; default=None
            string (categorical) result: ``scalar`` holds integer codes and
            labels[code] is the string shown in the legend and by the probe
            (e.g. {1: 'steel', 2: 'aluminum'})

        """
        GuiResultCommon.__init__(self)
        if labels is not None:
            assert scalar.dtype.kind in 'iu', f'title={title!r}: labels need an int scalar; dtype={scalar.dtype}'
            labels = {int(code): str(label) for code, label in labels.items()}
            missing = sorted(set(np.unique(scalar).tolist()) - set(labels) - {mask_value})
            assert len(missing) == 0, f'title={title!r}: codes {missing} have no label'
        self.string_labels = labels
        self.scale_type = scale_type
        self.data_map = data_map
        self.subcase_id = subcase_id
        #assert self.subcase_id > 0, self.subcase_id

        self.title = title
        self.header = header
        #self.scale = scale
        self.location = location
        assert location in ('node', 'centroid'), location
        self.subcase_id = subcase_id
        self.uname = uname

        if scalar is None:
            raise RuntimeError('title=%r scalar is None...' % self.title)
        assert scalar.shape[0] == scalar.size, 'shape=%s size=%s' % (str(scalar.shape), scalar.size)
        self.scalar = scalar
        #self.data_type = self.dxyz.dtype.str # '<c8', '<f4'
        self.data_type = self.scalar.dtype.str  # '<c8', '<f4'
        self.is_real = True if self.data_type in REAL_TYPES else False
        self.is_complex = not self.is_real
        self.nlabels = nlabels
        self.labelsize = labelsize
        self.ncolors = ncolors
        self.colormap = colormap
        self.nlabels_default = nlabels
        self.labelsize_default = labelsize
        self.ncolors_default = ncolors
        self.colormap_default = colormap

        #print('title=%r data_type=%r' % (self.title, self.data_type))
        if self.data_type in INT_TYPES:
            self.data_format = '%i'
        elif data_format is None:
            self.data_format = '%.2f'
        else:
            self.data_format = data_format

        self.title_default = self.title
        self.header_default = self.header
        self.data_format_default = self.data_format

        self.imin = np.nanargmin(self.scalar)
        self.imax = np.nanargmax(self.scalar)
        assert isinstance(self.imin, integer_types), self.imin
        assert isinstance(self.imax, integer_types), self.imax
        self.min_default = self.scalar[self.imin]
        self.max_default = self.scalar[self.imax]
        if self.data_type in INT_TYPES:
            # turns out you can't have a NaN/inf with an integer array
            # we need to recast it
            if mask_value is not None:
                inan_short = np.where(self.scalar == mask_value)[0]
                if len(inan_short):
                    # overly complicated way to allow us to use ~inan to invert the array
                    inan = np.isin(np.arange(len(self.scalar)), inan_short)
                    inan_remaining = self.scalar[~inan]

                    self.scalar = np.asarray(self.scalar, 'f')
                    self.data_type = self.scalar.dtype.str
                    self.data_format = '%.0f'
                    self.scalar[inan] = np.nan
                    try:
                        self.min_default = inan_remaining.min()
                    except ValueError:  # pragma: no cover
                        print('inan_remaining =', inan_remaining)
                        raise
                    self.max_default = inan_remaining.max()
                    #self.imax = np.where(self.scalar == self.min_default)[0]
                    #self.imin = np.where(self.scalar == self.max_default)[0]
        else:
            # handling VTK NaN oddinty
            # filtering the inf values and replacing them with NaN
            # 1.#R = inf
            # 1.#J = nan
            ifinite = np.isfinite(self.scalar)
            if not np.all(ifinite):
                self.scalar[~ifinite] = np.nan
                try:
                    self.min_default = self.scalar[ifinite].min()
                except ValueError:
                    print(self.title)
                    print(self.scalar)
                    raise
                self.max_default = self.scalar[ifinite].max()
        self.min_value = self.min_default
        self.max_value = self.max_default

    #------------
    def _validate(self, new):
        subcase_id = self.subcase_id
        header = self.header
        title = self.title
        location = self.location

        if isinstance(new, integer_float_types):
            return subcase_id, header, title, location

        assert self.location == new.location, f'location={self.location} new.location={new.location}'
        assert self.scalar.shape == new.scalar.shape, f'scalar.shape={self.scalar.shape} new.scalar.shape={new.scalar.shape}'
        return subcase_id, header, title, location

    def has_coord_transform(self, i: int, name: str) -> tuple[bool, list[str]]:
        return False, []

    def has_derivation_transform(self, i: int, res_name: str,
                                 ) -> tuple[bool, dict[str, Any]]:
        """min/max/avg"""
        return False, {}

    def has_nodal_combine_transform(self, i: int, resname: str) -> tuple[bool, list[str]]:
        """elemental -> nodal"""
        return False, []

    def __neg__(self):
        return self.__mul__(-1)

    def __pos__(self):
        return self.__mul__(1)

    def __radd__(self, new):
        self.__add__(new)

    def __add__(self, new):
        subcase_id, header, title, location = self._validate(new)
        if isinstance(new, integer_float_types):
            scalar = self.scalar + new
        else:
            scalar = self.scalar + new.scalar
        return GuiResult(subcase_id, header, title, location, scalar,
                         mask_value=self.max_value,
                         nlabels=None, labelsize=None, ncolors=None,
                         colormap='', data_map=None, data_format=None, uname='GuiResult')

    def __rsub__(self, new):
        subcase_id, header, title, location = self._validate(new)
        if isinstance(new, integer_float_types):
            scalar = new - self.scalar
        else:
            scalar = new.scalar - self.scalar
        return GuiResult(subcase_id, header, title, location, scalar,
                         mask_value=self.max_value,
                         nlabels=None, labelsize=None, ncolors=None,
                         colormap='', data_map=None, data_format=None, uname='GuiResult')

    def __sub__(self, new):
        return self.__add__(-new)

    def __rmul__(self, new):
        return self.__mul__(new)

    def __mul__(self, new):
        subcase_id, header, title, location = self._validate(new)
        if isinstance(new, integer_float_types):
            scalar = self.scalar * new
        elif isinstance(new, GuiResult):
            scalar = self.scalar * new.scalar
        else:
            raise NotImplementedError(new)
        #subcase_id, header, title, location = self._validate(new)
        return GuiResult(subcase_id, header, title, location, scalar,
                         mask_value=self.max_value,
                         nlabels=None, labelsize=None, ncolors=None,
                         colormap='', data_map=None, data_format=None, uname='GuiResult')

    def __mod__(self, new):
        subcase_id, header, title, location = self._validate(new)
        if isinstance(new, integer_float_types):
            scalar = self.scalar % new
        elif isinstance(new, GuiResult):
            scalar = self.scalar % new.scalar
        else:
            raise NotImplementedError(new)
        #subcase_id, header, title, location = self._validate(new)
        return GuiResult(subcase_id, header, title, location, scalar,
                         mask_value=self.max_value,
                         nlabels=None, labelsize=None, ncolors=None,
                         colormap='', data_map=None, data_format=None, uname='GuiResult')

    def __abs__(self):
        subcase_id, header, title, location = self._validate(self)
        scalar = np.abs(self.scalar)
        return GuiResult(subcase_id, header, title, location, scalar,
                         mask_value=self.max_value,
                         nlabels=None, labelsize=None, ncolors=None,
                         colormap='', data_map=None, data_format=None, uname='GuiResult')

    def __rtruediv__(self, new):
        subcase_id, header, title, location = self._validate(new)
        if isinstance(new, integer_float_types):
            scalar = new / self.scalar
        else:
            raise NotImplementedError(new)
        #subcase_id, header, title, location = self._validate(new)
        return GuiResult(subcase_id, header, title, location, scalar,
                         mask_value=self.max_value,
                         nlabels=None, labelsize=None, ncolors=None,
                         colormap='', data_map=None, data_format=None, uname='GuiResult')

    def __truediv__(self, new):
        return self.__mul__(1. / new)

    def __pow__(self, new):
        subcase_id, header, title, location = self._validate(self)
        if isinstance(new, integer_float_types):
            scalar = self.scalar ** new
        elif isinstance(new, GuiResult):
            scalar = self.scalar ** new.scalar
        else:
            raise NotImplementedError(new)
        return GuiResult(subcase_id, header, title, location, scalar,
                         mask_value=self.max_value,
                         nlabels=None, labelsize=None, ncolors=None,
                         colormap='', data_map=None, data_format=None, uname='GuiResult')

    #def __div__(self, new):
        #return self.__mul__(1. / new)

    #------------
    # getters
    #def export_hdf5_file(self, hdf5_file, exporter):
        #asd
    def get_data_type(self, i: int, name: str) -> str:
        #print('Aname=%r data_type=%s fmt=%s' % (self.title, self.data_type, self.data_format))
        return self.data_type

    def get_data_format(self, i: int, name: str) -> str:
        #print('Bname=%r data_type=%s fmt=%s' % (self.title, self.data_type, self.data_format))
        return self.data_format

    def get_location(self, i: int, name: str):
        #print('Cname=%r data_type=%s fmt=%s' % (self.title, self.data_type, self.data_format))
        return self.location

    def get_annotation(self, i: int, name: str) -> str:
        return self.header

    def get_legend_title(self, i: int, name: str) -> str:
        """a title is the lagend label"""
        return self.title

    def get_phase(self, i: int, name: str) -> None:
        return None

    def get_nlabels_labelsize_ncolors_colormap(self, i: int, name: str):
        #self.ncolors = 1000
        return self.nlabels, self.labelsize, self.ncolors, self.colormap

    def get_imin_imax(self, i: int, name: str) -> tuple[int, int]:
        return self.imin, self.imax

    def get_min_max(self, i: int, name: str):
        return self.min_value, self.max_value

    #def get_scalar(self, i: int, name: str):
        #return self.scalar

    #------------
    # setters

    def set_data_format(self, i: int, name: str, data_format):
        self.data_format = data_format

    def set_min_max(self, i: int, name: str, min_value, max_value):
        self.min_value = min_value
        self.max_value = max_value

    def set_scale(self, i: int, name: str, scale):
        raise RuntimeError('This object cannot set a displacement scale factor.')

    def set_arrow_scale(self, i: int, name: str, scale):
        raise RuntimeError('This object cannot set a vector scale factor.')

    def set_legend_title(self, i: int, name: str, title: str):
        self.title = title

    #def set_phase(self, i: int, name: str, phase):
        #pass

    def set_nlabels_labelsize_ncolors_colormap(self, i: int, name: str, nlabels, labelsize,
                                               ncolors, colormap):
        self.nlabels = nlabels
        self.labelsize = labelsize
        self.ncolors = ncolors
        self.colormap = colormap

    #------------
    # default getters
    def get_default_data_format(self, i: int, name: str):
        return self.data_format_default

    def get_default_min_max(self, i: int, name: str) -> tuple[float, float]:
        return self.min_default, self.max_default

    def get_default_scale(self, i: int, name: str) -> float:
        return 0.

    def get_default_arrow_scale(self, i: int, name: str) -> float:
        return 0.

    def get_default_phase(self, i: int, name: str) -> None:
        return None

    def get_default_legend_title(self, i: int, name: str):
        return self.title_default

    def get_default_nlabels_labelsize_ncolors_colormap(self, i: int, name: str):
        return (self.nlabels_default, self.labelsize_default,
                self.ncolors_default, self.colormap_default)

    #------------
    # unmodifyable getters
    def get_scale(self, i: int, name: str) -> float:
        return 0.0

    def get_arrow_scale(self, i: int, name: str) -> float:
        return 0.0

    def get_methods(self, i: int, name: str) -> list[str]:
        if self.is_real:
            return [self.location]
        else:
            raise NotImplementedError('title=%s is not real; fmt=%s' % (self.title, self.data_type))
            #return ['node real', 'node imag', 'node magnitude', 'node phase']

    #def get_plot_value(self, i: int, name: str):
        #if self.is_real:
            #return self.dxyz[i, :]

    def get_vector_array_by_phase(self, i: int, unused_name, phase=0.):
        raise RuntimeError()
        #assert len(self.xyz.shape) == 2, self.xyz.shape
        #if self.is_real:
            ## e(i*theta) = cos(theta) + i*sin(theta)
            #if self.dim == 2:
                ## single result
                #dxyz = self.dxyz
            #elif self.dim == 3:
                #dxyz = self.dxyz[i, :]
            #else:
                #raise NotImplementedError('dim=%s' % self.dim)
        #else:
            #dxyz = self._get_complex_displacements_by_phase(i, phase)
        #assert len(dxyz.shape) == 2, dxyz.shape
        #return xyz, dxyz

    def get_fringe_result(self, i: int, name: str) -> np.ndarray:
        if self.is_real:
            #return self.dxyz[i, :]
            return self.scalar
        else:
            raise NotImplementedError(f'title={self.title!r} is not real; fmt={self.data_type}')

    def get_fringe_vector_result(self, i: int, name: str) -> tuple[np.ndarray, None]:
        return self.get_fringe_result(i, name), None

    def write_h5(self, h5_group) -> None:
        """Writes this GuiResult to an HDF5 group (h5_tables.Group)."""
        h5_group.attrs['class_obj'] = self.__class__.__name__
        h5_group.attrs['version'] = '1.0'
        h5_group.attrs['subcase_id'] = int(self.subcase_id)
        h5_group.attrs['header'] = str(self.header)
        h5_group.attrs['header_default'] = str(self.header_default)
        h5_group.attrs['title'] = str(self.title)
        h5_group.attrs['title_default'] = str(self.title_default)
        h5_group.attrs['location'] = str(self.location)
        h5_group.attrs['uname'] = str(self.uname)
        h5_group.attrs['data_type'] = str(self.data_type)
        h5_group.attrs['data_format'] = str(self.data_format)
        h5_group.attrs['data_format_default'] = str(self.data_format_default)
        h5_group.attrs['scale_type'] = str(self.scale_type)
        h5_group.attrs['colormap'] = str(self.colormap)
        h5_group.attrs['colormap_default'] = str(self.colormap_default)
        h5_group.attrs['min_value'] = float(self.min_value)
        h5_group.attrs['max_value'] = float(self.max_value)
        h5_group.attrs['min_default'] = float(self.min_default)
        h5_group.attrs['max_default'] = float(self.max_default)
        h5_group.attrs['imin'] = int(self.imin)
        h5_group.attrs['imax'] = int(self.imax)
        for attr in ('nlabels', 'nlabels_default', 'labelsize', 'labelsize_default',
                     'ncolors', 'ncolors_default'):
            val = getattr(self, attr, None)
            if val is not None:
                h5_group.attrs[attr] = int(val)
        h5_group.create_dataset('data', data=np.asarray(self.scalar))
        if self.string_labels is not None:
            codes = np.array(list(self.string_labels.keys()), dtype='int64')
            names = [str(v) for v in self.string_labels.values()]
            h5_group.create_dataset('label_codes', data=codes)
            h5_group.create_dataset('label_names', data=names)

    @classmethod
    def load_h5(cls, h5_group) -> GuiResult:
        """Loads a GuiResult from an HDF5 group written by ``write_h5``."""
        def _s(key: str, default: str='') -> str:
            val = h5_group.attrs[key] if key in h5_group.attrs else default
            if isinstance(val, (bytes, np.bytes_)):
                return bytes(val).decode('utf-8')
            return str(val)

        def _opt_int(key: str) -> Optional[int]:
            return int(h5_group.attrs[key]) if key in h5_group.attrs else None

        scalar = h5_group['data'][()]
        labels = None
        if 'label_codes' in h5_group and 'label_names' in h5_group:
            codes = h5_group['label_codes'][()]
            raw_names = h5_group['label_names'][()]
            labels = {
                int(c): (bytes(n).decode('utf-8') if isinstance(n, (bytes, np.bytes_)) else str(n))
                for c, n in zip(codes, raw_names)
            }

        obj = cls(
            subcase_id=int(h5_group.attrs['subcase_id']),
            header=_s('header_default', _s('header')),
            title=_s('title_default', _s('title')),
            location=_s('location', 'node'),
            scalar=scalar,
            nlabels=_opt_int('nlabels_default'),
            labelsize=_opt_int('labelsize_default'),
            ncolors=_opt_int('ncolors_default'),
            colormap=_s('colormap_default', ''),
            data_format=_s('data_format_default', '%.2f'),
            scale_type=_s('scale_type', ''),
            uname=_s('uname', 'GuiResult'),
            labels=labels,
        )
        obj.header = _s('header', obj.header)
        obj.title = _s('title', obj.title)
        obj.data_format = _s('data_format', obj.data_format)
        obj.colormap = _s('colormap', obj.colormap)
        obj.nlabels = _opt_int('nlabels')
        obj.labelsize = _opt_int('labelsize')
        obj.ncolors = _opt_int('ncolors')
        obj.min_value = float(h5_group.attrs['min_value'])
        obj.max_value = float(h5_group.attrs['max_value'])
        obj.min_default = float(h5_group.attrs['min_default'])
        obj.max_default = float(h5_group.attrs['max_default'])
        return obj

    #def get_vector_result(self, i: int, name: str):
        #if self.is_real:
            #xyz = self.xyz + self.scales[i] * self.dxyz[i, :]
        #else:
            ## z = x + i*y
            ##
            #phase = self.phase
        #return self.xyz, xyz

    def __repr__(self) -> str:
        msg = 'GuiResult\n'
        msg += '    title=%r\n' % self.title
        msg += '    data_type=%r\n' % self.data_type
        msg += '    uname=%r\n' % self.uname
        return msg


class GuiResultIDs(GuiResult):
    def __init__(self, subcase_id: int, header: str, title: str, location: str,
                 ids: Any, scalar: Any,
                 mask_value: Optional[int]=None, nlabels: Optional[int]=None,
                 labelsize: Optional[int]=None, ncolors: Optional[int]=None,
                 colormap: str='', data_map: Any=None,
                 data_format: Optional[str]=None, uname: str='GuiResult'):
        """a GuiResult with node/element ids"""
        self.ids = ids
        super().__init__(
            subcase_id, header, title, location, scalar,
            mask_value, nlabels, labelsize, ncolors, colormap, data_map,
            data_format, uname)

    def write_h5(self, h5_group) -> None:
        """Writes this GuiResultIDs to an HDF5 group (h5_tables.Group)."""
        super().write_h5(h5_group)
        if self.ids is not None:
            h5_group.create_dataset('ids', data=np.asarray(self.ids))

    @classmethod
    def load_h5(cls, h5_group) -> GuiResultIDs:
        """Loads a GuiResultIDs from an HDF5 group written by ``write_h5``."""
        base = GuiResult.load_h5(h5_group)
        ids = h5_group['ids'][()] if 'ids' in h5_group else None
        obj = cls(
            subcase_id=base.subcase_id,
            header=base.header_default,
            title=base.title_default,
            location=base.location,
            ids=ids,
            scalar=base.scalar,
            nlabels=base.nlabels_default,
            labelsize=base.labelsize_default,
            ncolors=base.ncolors_default,
            colormap=base.colormap_default,
            data_format=base.data_format_default,
            uname=base.uname,
        )
        obj.header = base.header
        obj.title = base.title
        obj.data_format = base.data_format
        obj.colormap = base.colormap
        obj.nlabels = base.nlabels
        obj.labelsize = base.labelsize
        obj.ncolors = base.ncolors
        obj.min_value = base.min_value
        obj.max_value = base.max_value
        obj.min_default = base.min_default
        obj.max_default = base.max_default
        return obj


class VectorGuiResult(GuiResult):
    """Lightweight 3-component vector result (nodal or centroidal, optionally deflecting)."""

    def __init__(self, subcase_id: int, header: str, title: str, location: str,
                 vectors: np.ndarray,
                 scalar: Optional[np.ndarray]=None,
                 xyz: Optional[np.ndarray]=None,
                 deflects: bool=False,
                 dim_max: float=1.0,
                 nlabels: Optional[int]=None,
                 labelsize: Optional[int]=None,
                 ncolors: Optional[int]=None,
                 colormap: str='',
                 data_format: Optional[str]=None,
                 uname: str='VectorGuiResult'):
        vectors = np.asarray(vectors, dtype='float64')
        if vectors.ndim != 2 or vectors.shape[1] != 3:
            raise ValueError(f'vectors must have shape (n, 3); got {vectors.shape}')
        if scalar is None:
            scalar = np.linalg.norm(vectors, axis=1)
        else:
            scalar = np.asarray(scalar, dtype='float64')
        self.vectors = vectors
        self.xyz = None if xyz is None else np.asarray(xyz, dtype='float64')
        self._deflects = bool(deflects) and location == 'node' and self.xyz is not None
        super().__init__(
            subcase_id, header, title, location, scalar,
            nlabels=nlabels, labelsize=labelsize, ncolors=ncolors,
            colormap=colormap, data_format=data_format, uname=uname)
        finite_mag = np.linalg.norm(vectors, axis=1)
        finite_mag = finite_mag[np.isfinite(finite_mag)]
        max_mag = float(finite_mag.max()) if finite_mag.size else 0.0
        default_scale = (0.1 * float(dim_max) / max_mag) if max_mag > 0.0 else 1.0
        self.default_scale = default_scale
        self.scale = default_scale
        self.default_arrow_scale = default_scale
        self.arrow_scale = default_scale

    def get_vector_size(self, i: int, name: str) -> int:
        return 3

    def deflects(self, i: int, name: str) -> bool:
        return self._deflects

    def has_output_checks(self, i: int, resname: str) -> tuple[bool, bool, bool,
                                                               bool, bool, bool]:
        return (
            True, True,
            self._deflects, self._deflects,
            True, not self._deflects,
        )

    def get_default_scale(self, i: int, name: str) -> float:
        return self.default_scale

    def get_scale(self, i: int, name: str) -> float:
        return self.scale

    def set_scale(self, i: int, name: str, scale: float) -> None:
        self.scale = float(scale)

    def get_default_arrow_scale(self, i: int, name: str) -> float:
        return self.default_arrow_scale

    def get_arrow_scale(self, i: int, name: str) -> float:
        return self.arrow_scale

    def set_arrow_scale(self, i: int, name: str, scale: float) -> None:
        self.arrow_scale = float(scale)

    def get_fringe_vector_result(self, i: int, name: str) -> tuple[np.ndarray, np.ndarray]:
        return self.get_fringe_result(i, name), self.vectors

    def get_force_vector_result(self, i: int, name: str) -> tuple[np.ndarray, np.ndarray]:
        if self.xyz is None:
            raise ValueError(f'{self.title!r}: xyz is required for get_force_vector_result')
        vec = np.where(np.isfinite(self.vectors), self.vectors, 0.0)
        return self.xyz, self.arrow_scale * vec

    def get_vector_result(self, i: int, name: str) -> tuple[np.ndarray, np.ndarray]:
        if self.xyz is None:
            raise ValueError(f'{self.title!r}: xyz is required for get_vector_result')
        vec = np.where(np.isfinite(self.vectors), self.vectors, 0.0)
        return self.xyz, self.xyz + self.scale * vec

    def get_vector_result_by_scale_phase(self, i: int, name: str,
                                         scale: float, phase: float=0.0,
                                         ) -> tuple[np.ndarray, np.ndarray]:
        if self.xyz is None:
            raise ValueError(f'{self.title!r}: xyz is required for get_vector_result')
        vec = np.where(np.isfinite(self.vectors), self.vectors, 0.0)
        return self.xyz, self.xyz + float(scale) * vec


def check_title(title: str, used_titles: set[str]) -> str:
    if title in used_titles:
        # add a counter
        #
        # 'axial_subcase 1' -> 'axial_subcase 1-1', 'axial_subcase-2'
        title += '-'
        title2 = title + '1'
        i = 2
        while title2 in used_titles:
            title2 = title + str(i)
            i += 1
        title = title2

    assert title not in used_titles, title
    used_titles.add(title)
    return title
