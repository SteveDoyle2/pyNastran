from copy import deepcopy
from typing import Any, Optional
import numpy as np

from pyNastran.gui.gui_objects.table import Table
from pyNastran.op2.tools.result_transforms import (
    ELEMENT, MATERIAL, ResultGeometry, get_transform_names, transform_name_to_cid,
    get_plate_element_axes_from_geometry, get_plate_material_axes,
    get_plate_axes_rotation, get_plate_transform,
    transform_plate_force_data)
CaseTuple = tuple[int, int, str]


class SimpleTableResults(Table):
    def __init__(self, subcase_id, headers, eids, eid_max, scalars,
                 methods,
                 data_format=None,
                 nlabels=None, labelsize=None, ncolors=None, colormap='',
                 location='centroid',
                 set_max_min=False, uname='Geometry'):
        """this is a centroidal result

        Parameters
        ----------
        headers : list[str]
            the sidebar word
        titles : list[str]
            the legend title

        """
        titles = None
        assert data_format is not None, data_format
        ntimes = scalars.shape[0]
        data_formats = [data_format] * len(methods) * ntimes
        Table.__init__(
            self, subcase_id, location, titles, headers, scalars,
            data_formats=data_formats, nlabels=nlabels,
            labelsize=labelsize, ncolors=ncolors,
            colormap=colormap, set_max_min=set_max_min,
            uname=uname)
        self.methods = methods
        self.eids = eids
        self.eid_max = eid_max
        assert len(eids) == scalars.shape[1], f'len(eids)={len(eids)} scalars.shape={scalars.shape}'
        if self.is_complex:
            self.phases = np.zeros(len(methods) * ntimes)

    def finalize(self):
        self.titles_default = deepcopy(self.titles)
        self.headers_default = deepcopy(self.headers)

    def get_methods(self, i: int, resname: str):
        return self.methods

    def get_default_legend_title(self, i, name):
        """legend title"""
        (itime, imethod, unused_header) = name
        return self.methods[imethod]

    def get_legend_title(self, i, name):
        """legend title"""
        (itime, imethod, unused_header) = name
        return self.methods[imethod]

    def get_annotation(self, i, name):
        """a header shows up in the text"""
        (itime, imethod, header) = name
        return self.methods[imethod] + ': ' + header

    #def get_data_format(self, i, name):
        #return '%.3f'  # TODO: update
    #def get_default_data_format(self, i, name):
        #return '%.3f'  # TODO: update
    def get_scale(self, i, name):
        return None
    def get_default_scale(self, i, name):
        return None

    def get_arrow_scale(self, i, name):
        return None
    def get_default_arrow_scale(self, i, name):
        return None

    def get_magnitude(self, i, name) -> np.ndarray:
        scalar, unused_vector = self.get_fringe_vector_result(i, name)  # TODO: update
        mag = scalar
        if np.iscomplexobj(mag):
            # np.abs (hypot) avoids the float32 underflow of real**2 + imag**2
            mag = np.abs(scalar)
        return mag

    def get_imin_imax(self, i: int, name: str) -> tuple[None, None]:
        return None, None
    def get_min_max(self, i, name):
        mag = self.get_magnitude(i, name)
        if np.any(np.isfinite(mag)):
            return np.nanmin(mag), np.nanmax(mag)
        return np.nan, np.nan

    def get_default_min_max(self, i, name) -> tuple[float, float]:
        mag = self.get_magnitude(i, name)
        if np.any(np.isfinite(mag)):
            return np.nanmin(mag), np.nanmax(mag)
        return np.nan, np.nan

    def get_phase(self, i, name):
        if self.is_real:
            return None
        j = self._get_j(i, name)
        return self.phases[j]

    def set_phase(self, i, name, phase):
        if self.is_real:
            return
        j = self._get_j(i, name)
        self.phases[j] = phase

    def get_fringe_result(self, i: int, name: CaseTuple) -> np.ndarray:
        (itime, imethod, unused_header) = name
        scalars = self.scalars[itime, :, imethod]

        if len(scalars) == self.eid_max:
            return scalars
        fringe = np.full(self.eid_max, np.nan, dtype=scalars.dtype)
        #print(f'data.shape={data.shape} eids.shape={self.eids.shape} scalars.shape={scalars.shape}')
        #print(self.methods)
        try:
            fringe[self.eids] = scalars
        except IndexError:
            raise RuntimeError(f'{self.uname!r} eids.max()={self.eids.max()} '
                               f'scalars.shape={scalars.shape}')
        return fringe

    def get_fringe_vector_result(self, i: int, name: CaseTuple) -> tuple[np.ndarray, None]:
        #print(i, name)
        fringe = self.get_fringe_result(i, name)
        return fringe, None

    def _get_j(self, i, name):
        (itime, imethod, unused_header) = name
        ntimes = self.scalars.shape[0]
        j = ntimes * imethod + itime
        return j

    def has_coord_transform(self, i: int, name: str) -> tuple[bool, list[str]]:
        return True, ['Material']
    def has_derivation_transform(self, i: int, resname: str) -> tuple[bool, dict[str, Any]]:
        """min/max/avg"""
        out = {'derivation': ['Absolute Max'], }
        return True, out
    def has_nodal_combine_transform(self, i: int, resname: str) -> tuple[bool, list[str]]:
        """elemental -> nodal"""
        return True, ['Centroid']
    #def has_output_checks(self, i: int, resname: str) -> tuple[bool, bool, bool]:
        #is_enabled_fringe = False
        #is_checked_fringe = True
        #is_enabled_disp = False
        #is_checked_disp = False
        #is_enabled_vector = False
        #is_checked_vector = False
        #out = (
            #is_enabled_fringe, is_checked_fringe,
            #is_enabled_disp, is_checked_disp,
            #is_enabled_vector, is_checked_vector)
        #return out

    def get_data_format(self, i, name):
        j = self._get_j(i, name)
        try:
            return self.data_formats[j]
        except IndexError:
            print(f'data_formats = {self.data_formats}')
            print(str(self))
            print("ires =", i)
            print(name)
            raise

    def write_h5(self, h5_group) -> None:
        """Writes this SimpleTableResults to an HDF5 group."""
        from pyNastran.gui.gui_objects.pynas_result_h5 import dumps_tagged, write_ndarray
        h5_group.attrs['class_obj'] = self.__class__.__name__
        h5_group.attrs['version'] = '1.0'
        h5_group.attrs['subcase_id'] = int(self.subcase_id)
        h5_group.attrs['eid_max'] = int(self.eid_max)
        h5_group.attrs['location'] = str(self.location)
        h5_group.attrs['colormap'] = str(self.colormap)
        h5_group.attrs['colormap_default'] = str(self.colormap_default)
        h5_group.attrs['uname'] = str(self.uname)
        for attr in ('nlabels', 'nlabels_default', 'labelsize', 'labelsize_default',
                     'ncolors', 'ncolors_default'):
            val = getattr(self, attr, None)
            if val is not None:
                h5_group.attrs[attr] = int(val)
        h5_group.create_dataset('headers', data=dumps_tagged(self.headers))
        h5_group.create_dataset('headers_default', data=dumps_tagged(self.headers_default))
        h5_group.create_dataset('methods', data=dumps_tagged(list(self.methods)))
        h5_group.create_dataset('data_formats', data=dumps_tagged(self.data_formats))
        h5_group.create_dataset('data_formats_default', data=dumps_tagged(self.data_formats_default))
        write_ndarray(h5_group, 'eids', np.asarray(self.eids))
        write_ndarray(h5_group, 'scalars', np.asarray(self.scalars))
        if self.is_complex and hasattr(self, 'phases') and self.phases is not None:
            write_ndarray(h5_group, 'phases', np.asarray(self.phases, dtype='float64'))

    @classmethod
    def load_h5(cls, h5_group, context=None) -> 'SimpleTableResults':
        """Loads a SimpleTableResults from an HDF5 group written by ``write_h5``."""
        from pyNastran.gui.gui_objects.pynas_result_h5 import (
            attr_str, attr_opt_int, loads_tagged, read_ndarray)
        headers = loads_tagged(h5_group['headers'][()])
        headers_default = loads_tagged(h5_group['headers_default'][()]) if 'headers_default' in h5_group else deepcopy(headers)
        methods = loads_tagged(h5_group['methods'][()])
        data_formats = loads_tagged(h5_group['data_formats'][()])
        data_formats_default = (
            loads_tagged(h5_group['data_formats_default'][()])
            if 'data_formats_default' in h5_group else deepcopy(data_formats)
        )
        eids = read_ndarray(h5_group, 'eids')
        scalars = read_ndarray(h5_group, 'scalars')
        data_format = data_formats_default[0] if data_formats_default else '%g'
        obj = cls(
            subcase_id=int(h5_group.attrs['subcase_id']),
            headers=headers_default,
            eids=eids,
            eid_max=int(h5_group.attrs['eid_max']),
            scalars=scalars,
            methods=methods,
            data_format=data_format,
            nlabels=attr_opt_int(h5_group, 'nlabels_default'),
            labelsize=attr_opt_int(h5_group, 'labelsize_default'),
            ncolors=attr_opt_int(h5_group, 'ncolors_default'),
            colormap=attr_str(h5_group, 'colormap_default', ''),
            location=attr_str(h5_group, 'location', 'centroid'),
            uname=attr_str(h5_group, 'uname', 'Geometry'),
        )
        obj.headers = headers
        obj.data_formats = data_formats
        obj.data_formats_default = data_formats_default
        obj.colormap = attr_str(h5_group, 'colormap', obj.colormap)
        obj.nlabels = attr_opt_int(h5_group, 'nlabels')
        obj.labelsize = attr_opt_int(h5_group, 'labelsize')
        obj.ncolors = attr_opt_int(h5_group, 'ncolors')
        if 'phases' in h5_group:
            obj.phases = read_ndarray(h5_group, 'phases')
        return obj

    def __repr__(self):
        """defines str(self)"""
        msg = f'SimpleTableResults:\n'
        msg += f'    title={self.titles!r}\n'
        msg += f'    subcase_id={self.subcase_id}\n'
        msg += f'    data_type={self.data_type!r}\n'
        msg += f'    is_real={self.is_real} is_complex={self.is_complex}\n'
        msg += f'    location={self.location!r}\n'
        msg += f'    header={self.headers!r}\n'
        msg += f'    methods={self.methods}\n'
        msg += f'    data_format={self.data_formats!r}\n'
        msg += f'    uname={self.uname!r}\n'
        return msg


class PlateForceTableResults(SimpleTableResults):
    """
    Plate forces (mx, my, mxy, bmx, bmy, bmxy, tx, ty) with a 'Transform'
    pulldown.  'Element' is the OP2 output frame; 'Material' is the shell
    THETA/MCID frame.
    """
    def __init__(self, subcase_id: int, headers: list[str],
                 ieids: np.ndarray, eid_max: int, scalars: np.ndarray,
                 methods: list[str],
                 element_id: np.ndarray,
                 element_ncorner: np.ndarray,
                 geometry: Optional[ResultGeometry]=None,
                 data_format=None,
                 nlabels=None, labelsize=None, ncolors=None, colormap='',
                 location='centroid',
                 set_max_min=False, uname='Geometry'):
        """
        Parameters
        ----------
        ieids : (n,) int np.ndarray
            the index of each row into the GUI element ids
        scalars : (ntime, n, 8) float np.ndarray
            [mx, my, mxy, bmx, bmy, bmxy, tx, ty] in the element frame
        element_id : (n,) int np.ndarray
            the element id of each row
        element_ncorner : (n,) int np.ndarray
            3 (tri) or 4 (quad) for each row
        geometry : ResultGeometry; default=None
            None -> 'Material' only
        """
        # set before the base class calls has_coord_transform
        self.geometry = geometry
        self.transform = ELEMENT
        self.element_id = element_id
        self.element_ncorner = element_ncorner
        SimpleTableResults.__init__(
            self, subcase_id, headers, ieids, eid_max, scalars, methods,
            data_format=data_format, nlabels=nlabels, labelsize=labelsize,
            ncolors=ncolors, colormap=colormap, location=location,
            set_max_min=set_max_min, uname=uname)
        assert scalars.shape[2] == 8, scalars.shape
        assert len(element_id) == scalars.shape[1], (len(element_id), scalars.shape)
        # transform name -> (ntime, n, 8) scalars
        self.transformed_scalars: dict[str, np.ndarray] = {ELEMENT: scalars}

    def has_coord_transform(self, i: int, name: str) -> tuple[bool, list[str]]:
        coord_ids = [] if self.geometry is None else self.geometry.coord_ids
        if not coord_ids or not self.is_real:
            return True, [ELEMENT]
        return True, get_transform_names(
            coord_ids, include_material=True, include_element=True, native=ELEMENT)

    def set_sidebar_args(self, i: int, name: CaseTuple,
                         transform: str='', **kwargs) -> None:
        """only the transform is used"""
        transforms = self.has_coord_transform(i, name)[1]
        # a nodal result's 'Global'/'Coord N' may not exist (e.g., no geometry)
        self.transform = transform if transform in transforms else transforms[0]

    def _get_scalars(self) -> np.ndarray:
        """gets the forces in the self.transform frame"""
        if self.transform not in self.transformed_scalars:
            element_axes, centroid = get_plate_element_axes_from_geometry(
                self.geometry, self.element_id, self.element_ncorner)
            if self.transform == MATERIAL:
                material_axes, _centroid = get_plate_material_axes(
                    self.geometry, self.element_id, self.element_ncorner)
                cos, sin = get_plate_axes_rotation(element_axes, material_axes)
                flip = None
            else:
                cid = transform_name_to_cid(self.transform)
                cos, sin, flip = get_plate_transform(
                    element_axes, self.geometry.coords[cid], centroid)
            self.transformed_scalars[self.transform] = transform_plate_force_data(
                self.transformed_scalars[ELEMENT], cos, sin, flip)
        return self.transformed_scalars[self.transform]

    def get_annotation(self, i, name):
        """a header shows up in the text"""
        (itime, imethod, header) = name
        transform = '' if self.transform == ELEMENT else f' ({self.transform})'
        return f'{self.methods[imethod]}{transform}: {header}'

    def get_fringe_result(self, i: int, name: CaseTuple) -> np.ndarray:
        (itime, imethod, unused_header) = name
        scalars = self._get_scalars()[itime, :, imethod]
        if len(scalars) == self.eid_max:
            return scalars
        fringe = np.full(self.eid_max, np.nan, dtype=scalars.dtype)
        fringe[self.eids] = scalars
        return fringe

    def write_h5(self, h5_group) -> None:
        """Writes this PlateForceTableResults to an HDF5 group."""
        from pyNastran.gui.gui_objects.pynas_result_h5 import write_ndarray
        super().write_h5(h5_group)
        h5_group.attrs['transform'] = str(self.transform)
        write_ndarray(h5_group, 'element_id', np.asarray(self.element_id))
        write_ndarray(h5_group, 'element_ncorner', np.asarray(self.element_ncorner))

    @classmethod
    def load_h5(cls, h5_group, context=None) -> 'PlateForceTableResults':
        """Loads a PlateForceTableResults from an HDF5 group written by ``write_h5``."""
        from pyNastran.gui.gui_objects.pynas_result_h5 import (
            attr_str, attr_opt_int, loads_tagged, read_ndarray)
        headers = loads_tagged(h5_group['headers'][()])
        headers_default = loads_tagged(h5_group['headers_default'][()]) if 'headers_default' in h5_group else deepcopy(headers)
        methods = loads_tagged(h5_group['methods'][()])
        data_formats = loads_tagged(h5_group['data_formats'][()])
        data_formats_default = (
            loads_tagged(h5_group['data_formats_default'][()])
            if 'data_formats_default' in h5_group else deepcopy(data_formats)
        )
        eids = read_ndarray(h5_group, 'eids')
        scalars = read_ndarray(h5_group, 'scalars')
        element_id = read_ndarray(h5_group, 'element_id')
        element_ncorner = read_ndarray(h5_group, 'element_ncorner')
        geometry = (context or {}).get('geometry', None)
        data_format = data_formats_default[0] if data_formats_default else '%g'
        obj = cls(
            subcase_id=int(h5_group.attrs['subcase_id']),
            headers=headers_default,
            ieids=eids,
            eid_max=int(h5_group.attrs['eid_max']),
            scalars=scalars,
            methods=methods,
            element_id=element_id,
            element_ncorner=element_ncorner,
            geometry=geometry,
            data_format=data_format,
            nlabels=attr_opt_int(h5_group, 'nlabels_default'),
            labelsize=attr_opt_int(h5_group, 'labelsize_default'),
            ncolors=attr_opt_int(h5_group, 'ncolors_default'),
            colormap=attr_str(h5_group, 'colormap_default', ''),
            location=attr_str(h5_group, 'location', 'centroid'),
            uname=attr_str(h5_group, 'uname', 'Geometry'),
        )
        obj.headers = headers
        obj.data_formats = data_formats
        obj.data_formats_default = data_formats_default
        obj.colormap = attr_str(h5_group, 'colormap', obj.colormap)
        obj.nlabels = attr_opt_int(h5_group, 'nlabels')
        obj.labelsize = attr_opt_int(h5_group, 'labelsize')
        obj.ncolors = attr_opt_int(h5_group, 'ncolors')
        obj.transform = attr_str(h5_group, 'transform', ELEMENT)
        if 'phases' in h5_group:
            obj.phases = read_ndarray(h5_group, 'phases')
        return obj
