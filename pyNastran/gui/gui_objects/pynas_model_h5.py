"""
Shared HDF5 (PyTables / ``h5_tables``) serialization helpers for GUI format IO
classes and their underlying converter model objects.

Stores NumPy arrays natively as HDF5 datasets (via ``write_ndarray`` /
``read_ndarray``), nested custom Python objects as recursive HDF5 subgroups,
and scalar/container metadata as tagged JSON.
"""
from __future__ import annotations
from collections import defaultdict, OrderedDict
import importlib
import io
import json
from pathlib import Path, PurePath
import types
from typing import Any, Iterable, Optional

import numpy as np

from pyNastran.utils import h5_tables
from pyNastran.gui.gui_objects.pynas_result_h5 import (
    attr_str,
    decode_str,
    read_ndarray,
    write_ndarray,
)

MODEL_H5_VERSION = '1.0'

_SKIP_ATTR_NAMES = frozenset({
    'log', 'gui', 'h5_file', '_tables_file',
})


def _is_unserializable(val: Any) -> bool:
    """Returns True for runtime handles (open files, modules, functions, VTK objects)."""
    if isinstance(val, (io.IOBase, types.ModuleType, types.FunctionType,
                        types.MethodType, types.BuiltinFunctionType,
                        h5_tables.File, h5_tables.Group, h5_tables.Dataset)):
        return True
    mod = getattr(type(val), '__module__', '') or ''
    if mod.startswith(('vtkmodules', 'vtk.', 'tables.', 'h5py.', 'qtpy.', 'PyQt', 'PySide', 'cpylog')):
        return True
    return False


def _is_primitive_json_tree(val: Any, depth: int = 0) -> bool:
    """
    Returns True if ``val`` can be stored compactly as tagged JSON without
    needing HDF5 subgroups for NumPy arrays or custom objects.
    """
    if depth > 20:
        return False
    if val is None or isinstance(val, (bool, int, float, complex, str, bytes, PurePath)):
        return True
    if isinstance(val, np.generic):
        return True
    if isinstance(val, np.ndarray):
        # Always store non-tiny ndarrays as native HDF5 datasets
        return False
    if isinstance(val, (list, tuple, set, frozenset)):
        return all(_is_primitive_json_tree(item, depth + 1) for item in val)
    if isinstance(val, dict) and type(val) in (dict, OrderedDict):
        return all(
            _is_primitive_json_tree(k, depth + 1) and _is_primitive_json_tree(v, depth + 1)
            for k, v in val.items()
        )
    return False


def _encode_tagged(val: Any) -> Any:
    """Encodes primitive Python/NumPy containers into JSON-safe tagged structures."""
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
    if isinstance(val, np.str_):
        return str(val)
    if isinstance(val, PurePath):
        return {'__path__': str(val)}
    if isinstance(val, np.dtype):
        return {'__dtype__': str(val)}
    if isinstance(val, tuple):
        return {'__tuple__': [_encode_tagged(x) for x in val]}
    if isinstance(val, set):
        return {'__set__': [_encode_tagged(x) for x in val]}
    if isinstance(val, frozenset):
        return {'__frozenset__': [_encode_tagged(x) for x in val]}
    if isinstance(val, list):
        return [_encode_tagged(x) for x in val]
    if isinstance(val, OrderedDict):
        return {'__odict__': [[_encode_tagged(k), _encode_tagged(v)] for k, v in val.items()]}
    if isinstance(val, dict):
        return {'__dict__': [[_encode_tagged(k), _encode_tagged(v)] for k, v in val.items()]}
    return str(val)


def _decode_tagged(val: Any) -> Any:
    """Reverses ``_encode_tagged``."""
    if isinstance(val, list):
        return [_decode_tagged(x) for x in val]
    if isinstance(val, dict):
        if len(val) == 1:
            if '__complex__' in val:
                r, im = val['__complex__']
                return complex(r, im)
            if '__bytes__' in val:
                return val['__bytes__'].encode('latin1')
            if '__path__' in val:
                return Path(val['__path__'])
            if '__dtype__' in val:
                return np.dtype(val['__dtype__'])
            if '__tuple__' in val:
                return tuple(_decode_tagged(x) for x in val['__tuple__'])
            if '__set__' in val:
                return set(_decode_tagged(x) for x in val['__set__'])
            if '__frozenset__' in val:
                return frozenset(_decode_tagged(x) for x in val['__frozenset__'])
            if '__odict__' in val:
                return OrderedDict(
                    (_decode_tagged(k), _decode_tagged(v))
                    for k, v in val['__odict__']
                )
            if '__dict__' in val:
                return {
                    _decode_tagged(k): _decode_tagged(v)
                    for k, v in val['__dict__']
                }
        return {k: _decode_tagged(v) for k, v in val.items()}
    return val


def _dumps_tagged(val: Any) -> str:
    return json.dumps(_encode_tagged(val))


def _loads_tagged(raw: Any) -> Any:
    return _decode_tagged(json.loads(decode_str(raw)))


def _import_class(mod_name: str, qualname: str) -> type:
    obj: Any = importlib.import_module(mod_name)
    for part in qualname.split('.'):
        obj = getattr(obj, part)
    return obj


def _write_value(h5_parent: h5_tables.Group,
                 name: str,
                 val: Any,
                 seen: set[int]) -> bool:
    """
    Writes a single named value into ``h5_parent`` under ``name``.

    Returns True if written, False if skipped (e.g., unserializable or cyclic).
    """
    if _is_unserializable(val):
        return False

    if isinstance(val, np.ndarray):
        write_ndarray(h5_parent, name, val)
        h5_parent[name].attrs['__kind__'] = 'ndarray'
        return True

    if _is_primitive_json_tree(val):
        ds = h5_parent.create_dataset(name, data=_dumps_tagged(val))
        ds.attrs['__kind__'] = 'json'
        return True

    obj_id = id(val)
    if obj_id in seen:
        return False
    seen.add(obj_id)
    try:
        if isinstance(val, (list, tuple)):
            grp = h5_parent.create_group(name)
            grp.attrs['__kind__'] = 'tuple' if isinstance(val, tuple) else 'list'
            grp.attrs['length'] = len(val)
            for i, item in enumerate(val):
                _write_value(grp, str(i), item, seen)
            return True

        if isinstance(val, dict):
            grp = h5_parent.create_group(name)
            if isinstance(val, defaultdict):
                grp.attrs['__kind__'] = 'defaultdict'
                factory = val.default_factory
                if factory is not None and hasattr(factory, '__module__') and hasattr(factory, '__qualname__'):
                    grp.attrs['factory_module'] = factory.__module__
                    grp.attrs['factory_qualname'] = factory.__qualname__
            elif isinstance(val, OrderedDict):
                grp.attrs['__kind__'] = 'odict'
            else:
                grp.attrs['__kind__'] = 'dict'

            keys_list: list[Any] = []
            idx = 0
            for k, v in val.items():
                if _is_unserializable(v):
                    continue
                if _write_value(grp, str(idx), v, seen):
                    keys_list.append(k)
                    idx += 1
            grp.create_dataset('__keys__', data=_dumps_tagged(keys_list))
            return True

        if hasattr(val, '__dict__') or hasattr(val, '__slots__'):
            grp = h5_parent.create_group(name)
            write_object_h5(grp, val, _seen=seen)
            return True

        # Fallback: store repr/string via tagged json
        ds = h5_parent.create_dataset(name, data=_dumps_tagged(val))
        ds.attrs['__kind__'] = 'json'
        return True
    finally:
        seen.discard(obj_id)


def _read_value(h5_parent: h5_tables.Group, name: str, log: Any = None) -> Any:
    """Reads a value written by ``_write_value`` from ``h5_parent[name]``."""
    node = h5_parent[name]
    kind = attr_str(node, '__kind__', '')
    if kind == 'ndarray':
        return read_ndarray(h5_parent, name)
    if kind == 'json':
        return _loads_tagged(node[()])
    if kind in ('list', 'tuple'):
        length = int(node.attrs['length']) if 'length' in node.attrs else len(list(node.keys()))
        items = [_read_value(node, str(i), log=log) for i in range(length) if str(i) in node]
        return tuple(items) if kind == 'tuple' else items
    if kind in ('dict', 'odict', 'defaultdict'):
        keys = _loads_tagged(node['__keys__'][()]) if '__keys__' in node else []
        if kind == 'defaultdict':
            factory = None
            if 'factory_module' in node.attrs and 'factory_qualname' in node.attrs:
                try:
                    factory = _import_class(
                        attr_str(node, 'factory_module'),
                        attr_str(node, 'factory_qualname'),
                    )
                except Exception:
                    factory = None
            out: Any = defaultdict(factory)
        elif kind == 'odict':
            out = OrderedDict()
        else:
            out = {}
        for i, key in enumerate(keys):
            skey = str(i)
            if skey in node:
                out[key] = _read_value(node, skey, log=log)
        return out
    if kind == 'object' or ('module' in node.attrs and 'qualname' in node.attrs):
        return load_object_h5(node, log=log)
    # Fallback for raw datasets
    if isinstance(node, h5_tables.Dataset):
        return np.asarray(node[()])
    return None


def _get_object_items(obj: Any) -> tuple[dict[str, Any], bool]:
    """Extracts instance attributes from ``__dict__`` and/or ``__slots__``."""
    attrs: dict[str, Any] = {}
    has_log = False
    if hasattr(obj, '__dict__'):
        for key, val in obj.__dict__.items():
            if key == 'log':
                has_log = True
                continue
            if key in _SKIP_ATTR_NAMES:
                continue
            attrs[key] = val
    for cls in type(obj).__mro__:
        slots = getattr(cls, '__slots__', ())
        if isinstance(slots, str):
            slots = (slots,)
        for slot in slots:
            if slot in ('__dict__', '__weakref__') or slot in attrs:
                continue
            if slot == 'log':
                has_log = True
                continue
            if slot in _SKIP_ATTR_NAMES:
                continue
            if hasattr(obj, slot):
                attrs[slot] = getattr(obj, slot)
    return attrs, has_log


def write_object_h5(h5_group: h5_tables.Group,
                    obj: Any,
                    _seen: Optional[set[int]] = None) -> None:
    """
    Serializes a Python model object into ``h5_group`` using ``h5_tables``.

    NumPy arrays are stored natively as HDF5 datasets; nested objects and
    containers holding arrays/objects are stored as recursive subgroups;
    scalar/primitive attributes are stored in a single ``__meta__`` dataset.
    """
    cls = type(obj)
    h5_group.attrs['__kind__'] = 'object'
    h5_group.attrs['class_obj'] = cls.__name__
    h5_group.attrs['module'] = cls.__module__
    h5_group.attrs['qualname'] = cls.__qualname__
    h5_group.attrs['version'] = MODEL_H5_VERSION

    seen = _seen if _seen is not None else set()
    obj_id = id(obj)
    seen.add(obj_id)
    try:
        items, has_log = _get_object_items(obj)
        if has_log:
            h5_group.attrs['has_log'] = True

        meta: dict[str, Any] = {}
        fields_grp: Optional[h5_tables.Group] = None

        for key, val in items.items():
            if _is_unserializable(val):
                continue
            if _is_primitive_json_tree(val):
                meta[key] = val
            else:
                if fields_grp is None:
                    fields_grp = h5_group.create_group('fields')
                _write_value(fields_grp, key, val, seen)

        h5_group.create_dataset('__meta__', data=_dumps_tagged(meta))
    finally:
        if _seen is None:
            seen.discard(obj_id)


def load_object_h5(h5_group: h5_tables.Group, log: Any = None) -> Any:
    """Reconstructs a Python model object written by ``write_object_h5``."""
    mod_name = attr_str(h5_group, 'module')
    qualname = attr_str(h5_group, 'qualname')
    cls = _import_class(mod_name, qualname)
    obj = cls.__new__(cls)

    if 'has_log' in h5_group.attrs and bool(h5_group.attrs['has_log']) and log is not None:
        try:
            obj.log = log
        except Exception:
            pass

    if '__meta__' in h5_group:
        meta = _loads_tagged(h5_group['__meta__'][()])
        if isinstance(meta, dict):
            for key, val in meta.items():
                setattr(obj, key, val)

    if 'fields' in h5_group:
        fields_grp = h5_group['fields']
        for key in fields_grp.keys():
            setattr(obj, key, _read_value(fields_grp, key, log=log))
    return obj


def write_gui_io_h5(io_obj: Any,
                    h5_group: h5_tables.Group,
                    attrs: Iterable[str] = ('model',)) -> None:
    """
    Writes selected attributes of a GUI format IO object (typically ``'model'``
    and any format-specific IO state) to ``h5_group``.
    """
    h5_group.attrs['class_obj'] = type(io_obj).__name__
    h5_group.attrs['version'] = MODEL_H5_VERSION

    seen: set[int] = set()
    state_grp = h5_group.create_group('io_state')
    present: list[str] = []
    for attr in attrs:
        if not hasattr(io_obj, attr):
            continue
        val = getattr(io_obj, attr)
        if _write_value(state_grp, attr, val, seen):
            present.append(attr)
    h5_group.create_dataset('__attrs__', data=_dumps_tagged(present))


def load_gui_io_h5(io_obj: Any,
                   h5_group: h5_tables.Group,
                   attrs: Iterable[str] = ('model',)) -> None:
    """
    Restores selected attributes of a GUI format IO object written by
    ``write_gui_io_h5``.
    """
    gui = getattr(io_obj, 'gui', None)
    log = getattr(gui, 'log', None) if gui is not None else None

    if 'io_state' not in h5_group:
        return
    state_grp = h5_group['io_state']
    if '__attrs__' in h5_group:
        attr_names = _loads_tagged(h5_group['__attrs__'][()])
    else:
        attr_names = list(attrs)

    for attr in attr_names:
        if attr not in state_grp:
            continue
        setattr(io_obj, attr, _read_value(state_grp, attr, log=log))
