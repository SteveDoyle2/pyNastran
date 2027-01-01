"""
Shared HDF5 (PyTables / ``h5_tables``) serialization helpers for OP2 result objects
and their wrapped OP2 case arrays.
"""
from __future__ import annotations
import importlib
import json
from typing import Any, Optional

import numpy as np

from pyNastran.op2.op2_interface.sort_bits import SortBits
from pyNastran.utils import h5_tables


def decode_str(val: Any) -> str:
    """Decodes PyTables/HDF5 bytes or numpy bytes to a Python ``str``."""
    if isinstance(val, (bytes, np.bytes_)):
        return bytes(val).decode('utf-8')
    return str(val)


def attr_str(h5_group: h5_tables.Group, key: str, default: str = '') -> str:
    """Reads a string attribute from ``h5_group`` with fallback."""
    if key not in h5_group.attrs:
        return default
    return decode_str(h5_group.attrs[key])


def attr_opt_int(h5_group: h5_tables.Group, key: str) -> Optional[int]:
    """Reads an optional integer attribute from ``h5_group``."""
    if key not in h5_group.attrs:
        return None
    return int(h5_group.attrs[key])


def _encode_json_value(val: Any) -> Any:
    """Recursively converts Python/NumPy values to JSON-safe tagged structures."""
    if val is None or isinstance(val, (bool, int, float, str)):
        return val
    if isinstance(val, np.bool_):
        return bool(val)
    if isinstance(val, np.integer):
        return int(val)
    if isinstance(val, np.floating):
        return float(val)
    if isinstance(val, (complex, np.complexfloating)):
        return {'__complex__': [float(val.real), float(val.imag)]}
    if isinstance(val, (bytes, np.bytes_)):
        return {'__bytes__': bytes(val).decode('latin1')}
    if isinstance(val, SortBits):
        return {'__sort_bits__': [_encode_json_value(x) for x in val]}
    if isinstance(val, tuple):
        return {'__tuple__': [_encode_json_value(x) for x in val]}
    if isinstance(val, list):
        return [_encode_json_value(x) for x in val]
    if isinstance(val, np.ndarray):
        return {
            '__ndarray__': _encode_json_value(val.tolist()),
            'dtype': str(val.dtype),
        }
    if isinstance(val, dict):
        return {
            '__dict__': [
                [_encode_json_value(k), _encode_json_value(v)]
                for k, v in val.items()
            ]
        }
    return str(val)


def _decode_json_value(val: Any) -> Any:
    """Reverses ``_encode_json_value``."""
    if isinstance(val, list):
        return [_decode_json_value(x) for x in val]
    if isinstance(val, dict):
        if len(val) == 1:
            if '__complex__' in val:
                r, im = val['__complex__']
                return complex(r, im)
            if '__bytes__' in val:
                return val['__bytes__'].encode('latin1')
            if '__sort_bits__' in val:
                return SortBits(_decode_json_value(val['__sort_bits__']))
            if '__tuple__' in val:
                return tuple(_decode_json_value(val['__tuple__']))
            if '__dict__' in val:
                return {
                    _decode_json_value(k): _decode_json_value(v)
                    for k, v in val['__dict__']
                }
        if len(val) == 2 and '__ndarray__' in val and 'dtype' in val:
            return np.asarray(_decode_json_value(val['__ndarray__']), dtype=val['dtype'])
        return {k: _decode_json_value(v) for k, v in val.items()}
    return val


def dumps_tagged(val: Any) -> str:
    """Serializes ``val`` to a tagged JSON string preserving tuples, complex, int dict keys, etc."""
    return json.dumps(_encode_json_value(val))


def loads_tagged(text: Any) -> Any:
    """Deserializes a tagged JSON string created by ``dumps_tagged``."""
    return _decode_json_value(json.loads(decode_str(text)))


def write_ndarray(h5_group: h5_tables.Group, name: str, arr: np.ndarray) -> None:
    """Writes a numpy array (including unicode, object, complex, or empty arrays) to ``h5_group``."""
    arr = np.asarray(arr)
    if arr.size == 0:
        ds = h5_group.create_dataset(name, data=dumps_tagged({'shape': list(arr.shape), 'dtype': str(arr.dtype)}))
        ds.attrs['is_empty_ndarray'] = True
        return
    if arr.dtype.kind == 'U':
        encoded = np.char.encode(arr, 'utf-8')
        ds = h5_group.create_dataset(name, data=encoded)
        ds.attrs['is_unicode'] = True
        return
    if arr.dtype.kind == 'O':
        ds = h5_group.create_dataset(name, data=dumps_tagged(arr.tolist()))
        ds.attrs['is_object_array'] = True
        return
    h5_group.create_dataset(name, data=arr)


def read_ndarray(h5_group: h5_tables.Group, name: str) -> np.ndarray:
    """Reads a numpy array written by ``write_ndarray``."""
    ds = h5_group[name]
    if 'is_empty_ndarray' in ds.attrs and bool(ds.attrs['is_empty_ndarray']):
        info = loads_tagged(ds[()])
        return np.empty(tuple(info['shape']), dtype=info['dtype'])
    if 'is_object_array' in ds.attrs and bool(ds.attrs['is_object_array']):
        raw = loads_tagged(ds[()])
        return np.array(raw, dtype=object)
    arr = np.asarray(ds[()])
    if 'is_unicode' in ds.attrs and bool(ds.attrs['is_unicode']):
        arr = np.char.decode(arr, 'utf-8')
    return arr


_SKIP_OP2_ATTRS = frozenset({
    'data_frame', 'dataframe', 'h5_file', 'element_mapper', 'log',
})


def write_op2_case_h5(h5_group: h5_tables.Group, case: Any) -> None:
    """
    Serializes an OP2 result array (or lightweight case wrapper like
    ``DisplacementReduced`` / ``Case2D``) into ``h5_group`` using ``h5_tables``.
    """
    cls = type(case)
    h5_group.attrs['module'] = cls.__module__
    h5_group.attrs['qualname'] = cls.__qualname__

    arrays_grp = h5_group.create_group('arrays')
    meta: dict[str, Any] = {}

    for key, val in case.__dict__.items():
        if key in _SKIP_OP2_ATTRS:
            continue
        if isinstance(val, np.ndarray):
            write_ndarray(arrays_grp, key, val)
        else:
            meta[key] = val

    h5_group.create_dataset('meta', data=dumps_tagged(meta))


def load_op2_case_h5(h5_group: h5_tables.Group) -> Any:
    """Reconstructs an OP2 result array (or lightweight case wrapper) from ``h5_group``."""
    mod_name = attr_str(h5_group, 'module')
    qualname = attr_str(h5_group, 'qualname')
    cls: Any = importlib.import_module(mod_name)
    for part in qualname.split('.'):
        cls = getattr(cls, part)

    obj = cls.__new__(cls)
    if 'meta' in h5_group:
        meta = loads_tagged(h5_group['meta'][()])
        if isinstance(meta, dict):
            obj.__dict__.update(meta)
    if 'arrays' in h5_group:
        arrays_grp = h5_group['arrays']
        for key in arrays_grp.keys():
            obj.__dict__[key] = read_ndarray(arrays_grp, key)
    return obj


def write_vector_common_h5(obj: Any, h5_group: h5_tables.Group) -> None:
    """Writes common ``VectorResultsCommon`` metadata and user-customized state."""
    h5_group.attrs['class_obj'] = obj.__class__.__name__
    h5_group.attrs['version'] = '1.0'
    h5_group.attrs['subcase_id'] = int(obj.subcase_id)
    h5_group.attrs['title_str'] = str(getattr(obj, '_title', ''))
    h5_group.attrs['uname'] = str(obj.uname)
    h5_group.attrs['data_format'] = str(getattr(obj, 'data_format', '%g'))
    h5_group.attrs['data_format_default'] = str(getattr(obj, 'data_format_default', '%g'))
    h5_group.attrs['is_variable_data_format'] = bool(getattr(obj, 'is_variable_data_format', False))
    h5_group.attrs['colormap'] = str(getattr(obj, 'colormap', ''))
    h5_group.attrs['colormap_default'] = str(getattr(obj, 'colormap_default', ''))
    h5_group.attrs['linked_scale_factor'] = bool(obj.linked_scale_factor)
    h5_group.attrs['location'] = str(obj.location)
    h5_group.attrs['min_max_method'] = str(obj.min_max_method)
    h5_group.attrs['nodal_combine'] = str(obj.nodal_combine)
    for attr in ('nlabels', 'labelsize', 'ncolors'):
        val = getattr(obj, attr, None)
        if val is not None:
            h5_group.attrs[attr] = int(val)

    headers = getattr(obj, 'headers', None)
    title = getattr(obj, 'title', None)
    state = {
        'headers': list(headers) if headers is not None else [],
        'title': list(title) if isinstance(title, list) else title,
        'scales': dict(obj.scales),
        'default_scales': dict(obj.default_scales),
        'arrow_scales': dict(obj.arrow_scales),
        'default_arrow_scales': dict(obj.default_arrow_scales),
        'mins': dict(obj.mins),
        'maxs': dict(obj.maxs),
        'default_mins': dict(obj.default_mins),
        'default_maxs': dict(obj.default_maxs),
        'phases': {k: np.asarray(v, dtype='float64') for k, v in obj.phases.items()},
    }
    h5_group.create_dataset('vector_state', data=dumps_tagged(state))


def restore_vector_common_h5(obj: Any, h5_group: h5_tables.Group) -> None:
    """Restores common ``VectorResultsCommon`` metadata and user-customized state."""
    if hasattr(obj, 'data_format'):
        obj.data_format = attr_str(h5_group, 'data_format', obj.data_format)
    if hasattr(obj, 'data_format_default'):
        obj.data_format_default = attr_str(h5_group, 'data_format_default', obj.data_format_default)
    if hasattr(obj, 'colormap'):
        obj.colormap = attr_str(h5_group, 'colormap', obj.colormap)
    if hasattr(obj, 'colormap_default'):
        obj.colormap_default = attr_str(h5_group, 'colormap_default', obj.colormap_default)
    if hasattr(obj, 'nlabels'):
        obj.nlabels = attr_opt_int(h5_group, 'nlabels')
    if hasattr(obj, 'labelsize'):
        obj.labelsize = attr_opt_int(h5_group, 'labelsize')
    if hasattr(obj, 'ncolors'):
        obj.ncolors = attr_opt_int(h5_group, 'ncolors')
    if 'location' in h5_group.attrs:
        obj.location = attr_str(h5_group, 'location', obj.location)
    if 'min_max_method' in h5_group.attrs:
        obj.min_max_method = attr_str(h5_group, 'min_max_method', obj.min_max_method)
    if 'nodal_combine' in h5_group.attrs:
        obj.nodal_combine = attr_str(h5_group, 'nodal_combine', obj.nodal_combine)

    if 'vector_state' in h5_group:
        state = loads_tagged(h5_group['vector_state'][()])
        if state.get('headers') is not None and hasattr(obj, 'headers'):
            obj.headers = state['headers']
        if state.get('title') is not None and hasattr(obj, 'title'):
            obj.title = state['title']
        for attr in ('scales', 'default_scales', 'arrow_scales', 'default_arrow_scales',
                     'mins', 'maxs', 'default_mins', 'default_maxs'):
            mapping = state.get(attr)
            if mapping:
                target = getattr(obj, attr)
                for k, v in mapping.items():
                    target[k] = list(v)
        phases = state.get('phases')
        if phases:
            for k, v in phases.items():
                obj.phases[k] = np.asarray(v, dtype='float64')
