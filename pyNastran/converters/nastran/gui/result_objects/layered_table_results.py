from copy import deepcopy
from typing import Any
import numpy as np

from pyNastran.gui.gui_objects.table import Table


class LayeredTableResults(Table):
    def __init__(self, subcase_id: int, headers: list[str],
                 eids: np.ndarray, eid_max: int,
                 scalars: np.ndarray,
                 methods,
                 data_formats=None,
                 nlabels=None, labelsize=None, ncolors=None, colormap: str='',
                 set_max_min=False, uname: str='LayeredTableResults'):
        """this is a centroidal result

        Parameters
        ----------
        headers : list[str]
            the sidebar word
        titles : list[str]
            the legend title

        """
        location = 'centroid'
        titles = None
        Table.__init__(
            self, subcase_id, location, titles, headers, scalars,
            data_formats=data_formats, nlabels=nlabels,
            labelsize=labelsize, ncolors=ncolors,
            colormap=colormap, set_max_min=set_max_min,
            uname=uname)
        self.methods = methods
        self.eids = eids
        self.eid_max = eid_max
        self.form_names = []
        if self.is_complex:
            ntimes, unused_nelements, nlayers, nmethods = scalars.shape
            self.phases = np.zeros(ntimes * nlayers * nmethods)

    def finalize(self):
        self.titles_default = deepcopy(self.titles)
        self.headers_default = deepcopy(self.headers)

    def get_methods(self, i: int, name: str) -> list[str]:
        return self.methods

    def has_coord_transform(self, i: int, name: str) -> tuple[bool, list[str]]:
        return True, ['Material']
    def has_derivation_transform(self, i: int, resname: str) -> tuple[bool, dict[str, Any]]:
        """min/max/avg"""
        out = {
            #'label': 'Derivation Method: ',
            'derivation': ['Absolute Max'],
            'tooltip': '',
        }
        return True, out
    def has_nodal_combine_transform(self, i: int, resname: str) -> tuple[bool, list[str]]:
        """elemental -> nodal"""
        return True, ['Centroid']
    def has_output_checks(self, i: int, resname: str) -> tuple[bool, bool, bool]:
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

    def get_default_legend_title(self, i, name):
        """legend title"""
        (itime, ilayer, imethod, unused_header) = name
        return self.methods[imethod]

    def get_legend_title(self, i, name):
        """legend title"""
        (itime, ilayer, imethod, unused_header) = name
        return self.methods[imethod]

    def get_annotation(self, i, name):
        """a header shows up in the text"""
        (itime, ilayer, imethod, header) = name
        return self.methods[imethod] + ': ' + header

    def _get_j(self, i, name) -> int:
        (itime, ilayer, imethod, unused_header) = name
        ntimes = self.scalars.shape[0]
        nlayers = self.scalars.shape[2]
        return (imethod * nlayers + ilayer) * ntimes + itime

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

    def get_data_format(self, i, name):
        if self.data_formats is not None and len(self.data_formats):
            return self.data_formats[0]
        return '%.3f'  # TODO: update
    def get_default_data_format(self, i, name):
        if self.data_formats_default is not None and len(self.data_formats_default):
            return self.data_formats_default[0]
        return '%.3f'  # TODO: update
    def get_scale(self, i, name):
        return None
    def get_default_scale(self, i, name):
        return None

    def get_magnitude(self, i, name) -> np.ndarray:
        scalar = self.get_fringe_result(i, name)  # TODO: update
        if np.iscomplexobj(scalar):
            # np.abs (hypot) avoids the float32 underflow of real**2 + imag**2
            mag = np.abs(scalar)
        else:
            mag = scalar
        return mag

    def get_min_max(self, i, name) -> tuple[float, float]:
        mag = self.get_magnitude(i, name)
        if np.any(np.isfinite(mag)):
            return np.nanmin(mag), np.nanmax(mag)
        return np.nan, np.nan
    def get_imin_imax(self, i, name) -> tuple[None, None]:
        return None, None

    def get_default_min_max(self, i: int, name: str) -> tuple[float, float]:
        mag = self.get_magnitude(i, name)
        if np.any(np.isfinite(mag)):
            return np.nanmin(mag), np.nanmax(mag)
        return np.nan, np.nan

    def get_fringe_result(self, i: int, name: str) -> np.ndarray:
        (itime, ilayer, imethod, unused_header) = name
        scalars = self.scalars[itime, :, ilayer, imethod]

        if len(scalars) == self.eid_max:
            return scalars
        data = np.full(self.eid_max, np.nan, dtype=scalars.dtype)
        #print(f'data.shape={data.shape} eids.shape={self.eids.shape} scalars.shape={scalars.shape}')
        #print(self.methods)
        data[self.eids] = scalars
        return data

    def get_fringe_vector_result(self, i: int, name: str) -> tuple[np.ndarray, None]:
        fringe = self.get_fringe_result(i, name)
        return fringe, None

    def write_h5(self, h5_group) -> None:
        """Writes this LayeredTableResults to an HDF5 group."""
        from pyNastran.gui.gui_objects.pynas_result_h5 import dumps_tagged, write_ndarray
        h5_group.attrs['class_obj'] = self.__class__.__name__
        h5_group.attrs['version'] = '1.0'
        h5_group.attrs['subcase_id'] = int(self.subcase_id)
        h5_group.attrs['eid_max'] = int(self.eid_max)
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
        h5_group.create_dataset('form_names', data=dumps_tagged(list(self.form_names)))
        write_ndarray(h5_group, 'eids', np.asarray(self.eids))
        write_ndarray(h5_group, 'scalars', np.asarray(self.scalars))
        if self.is_complex and hasattr(self, 'phases') and self.phases is not None:
            write_ndarray(h5_group, 'phases', np.asarray(self.phases, dtype='float64'))

    @classmethod
    def load_h5(cls, h5_group, context=None) -> 'LayeredTableResults':
        """Loads a LayeredTableResults from an HDF5 group written by ``write_h5``."""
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
        obj = cls(
            subcase_id=int(h5_group.attrs['subcase_id']),
            headers=headers_default,
            eids=eids,
            eid_max=int(h5_group.attrs['eid_max']),
            scalars=scalars,
            methods=methods,
            data_formats=data_formats_default,
            nlabels=attr_opt_int(h5_group, 'nlabels_default'),
            labelsize=attr_opt_int(h5_group, 'labelsize_default'),
            ncolors=attr_opt_int(h5_group, 'ncolors_default'),
            colormap=attr_str(h5_group, 'colormap_default', ''),
            uname=attr_str(h5_group, 'uname', 'LayeredTableResults'),
        )
        obj.headers = headers
        obj.data_formats = data_formats
        obj.data_formats_default = data_formats_default
        obj.colormap = attr_str(h5_group, 'colormap', obj.colormap)
        obj.nlabels = attr_opt_int(h5_group, 'nlabels')
        obj.labelsize = attr_opt_int(h5_group, 'labelsize')
        obj.ncolors = attr_opt_int(h5_group, 'ncolors')
        if 'form_names' in h5_group:
            obj.form_names = loads_tagged(h5_group['form_names'][()])
        if 'phases' in h5_group:
            obj.phases = read_ndarray(h5_group, 'phases')
        return obj

    def __repr__(self):
        """defines str(self)"""
        msg = f'LayeredTableResults:\n'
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
