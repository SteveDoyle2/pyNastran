"""
An h5py-style File/Group/Dataset interface on top of PyTables (``tables``).

pyNastran writes HDF5 files through ``create_group`` / ``create_dataset`` /
``attrs`` calls (BDF/OP2 export, ``dict_to_h5py``, ``load_as_h5``).  This module
keeps that API, but uses PyTables as the HDF5 library, so the file layout
(groups, datasets, attributes) is the same as the old h5py writer.

defines:
 - File(filename, mode='r')
 - Group
 - Dataset
 - AttributeManager

Notes
-----
- PyTables system attributes (CLASS, VERSION, TITLE, ...) are not written
  (``pytables_sys_attrs=False``), so the files look like h5py files.
- Python ``str`` data is stored as a fixed-length UTF-8 byte string
  (h5py used variable-length strings).  Both read back as ``bytes``.
- Like h5py, numpy unicode ('U') and object ('O') arrays raise a TypeError.
  Callers rely on that TypeError to fall back to storing items one at a time.
- Lists/tuples are converted to numpy arrays (datasets and attributes),
  so PyTables never pickles them.
- Group keys are returned sorted (h5py's default name order).
- Bools are stored as PyTables bools (h5py reads them as uint8).  h5py's
  int8 FALSE/TRUE enum bools (old files) are read back as bools.
- Old h5py files with variable-length strings can't be read by PyTables
  (UnImplemented nodes).  Those datasets are read with h5py if it's
  installed (deprecated; a DeprecationWarning is issued once per file);
  otherwise a TypeError is raised.
  TODO: remove the h5py fallback once old h5py-written files are re-exported
- Names that aren't Python identifiers (e.g., ``'1'``, ``'Subcase=1'``)
  are valid HDF5 names; PyTables' NaturalNameWarning is suppressed.

"""
from __future__ import annotations
import warnings
from pathlib import PurePath
from typing import Any, Iterator

import numpy as np
import tables


def _to_str(path: str | bytes) -> str:
    """h5py accepts bytes names (e.g., matrix names)"""
    if isinstance(path, bytes):
        return path.decode('utf-8')
    return path


def _split_path(path: str | bytes) -> list[str]:
    """splits 'a/b/c' into ['a', 'b', 'c']"""
    return [name for name in _to_str(path).split('/') if name]


def _wrap(node: tables.Node, h5_file: File) -> Group | Dataset:
    """wraps a PyTables node as a Group or Dataset"""
    if isinstance(node, tables.Group):
        return Group(node, h5_file)
    return Dataset(node, h5_file)


def _to_numpy(data: Any) -> np.ndarray | np.generic:
    """
    Converts data into something PyTables stores natively.

    Raises
    ------
    TypeError
        unicode or object data (same as h5py)

    """
    if isinstance(data, Dataset):
        data = data[()]
    if isinstance(data, str):
        return np.bytes_(data.encode('utf-8'))
    if isinstance(data, bytes):
        return np.bytes_(data)
    if isinstance(data, np.void) and data.dtype.names is None:
        return np.bytes_(bytes(data))

    if isinstance(data, np.generic):
        array = data
    else:
        array = np.asarray(data)
    kind = array.dtype.kind
    if kind == 'U' and isinstance(data, (list, tuple)):
        # h5py stores lists of only python str as strings, but
        # rejects mixed lists (e.g., ['a', 1]) and numpy unicode arrays
        objects = np.asarray(data, dtype=object).ravel()
        if all(isinstance(obj, str) for obj in objects):
            return np.char.encode(array, 'utf-8')
    if kind == 'U':
        raise TypeError(f'No conversion path for dtype: {array.dtype!r}')
    if kind == 'O':
        raise TypeError(f'Object dtype {array.dtype!r} has no native HDF5 equivalent')
    return array


def _attr_to_numpy(value: Any) -> Any:
    """converts an attribute so PyTables doesn't pickle it"""
    if isinstance(value, (str, bytes, np.generic, np.ndarray)):
        if isinstance(value, np.ndarray) and value.dtype.kind == 'U':
            return np.char.encode(value, 'utf-8')
        return value
    if isinstance(value, (bool, int, float, complex)):
        return np.array(value)[()]
    if isinstance(value, (list, tuple)):
        array = np.asarray(value)
        if array.dtype.kind == 'U':
            array = np.char.encode(array, 'utf-8')
        if array.dtype.kind == 'O':
            raise TypeError(f'Object dtype {array.dtype!r} has no native HDF5 equivalent')
        return array
    raise TypeError(f'cannot store attribute of type {type(value)}: {value!r}')


class AttributeManager:
    """h5py-style ``obj.attrs`` dictionary on top of a PyTables AttributeSet"""
    def __init__(self, node: tables.Node):
        self._attrs = node._v_attrs

    def keys(self) -> list[str]:
        """user attribute names (PyTables system attributes are skipped)"""
        return list(self._attrs._v_attrnamesuser)

    def __getitem__(self, key: str) -> Any:
        if key not in self._attrs._v_attrnamesuser:
            raise KeyError(f"Can't open attribute (attribute {key!r} doesn't exist)")
        value = self._attrs[key]
        if isinstance(value, np.str_):
            value = str(value)
        return value

    def __setitem__(self, key: str, value: Any) -> None:
        self._attrs[key] = _attr_to_numpy(value)

    def __delitem__(self, key: str) -> None:
        del self._attrs[key]

    def __contains__(self, key: str) -> bool:
        return key in self._attrs._v_attrnamesuser

    def __iter__(self) -> Iterator[str]:
        return iter(self.keys())

    def __len__(self) -> int:
        return len(self._attrs._v_attrnamesuser)

    def get(self, key: str, default: Any=None) -> Any:
        """gets an attribute or the default"""
        if key in self:
            return self[key]
        return default

    def items(self) -> list[tuple[str, Any]]:
        """(name, value) pairs"""
        return [(key, self[key]) for key in self.keys()]

    def values(self) -> list[Any]:
        """attribute values"""
        return [self[key] for key in self.keys()]

    def __repr__(self) -> str:
        return f'<Attributes of HDF5 object {self.keys()}>'


class Dataset:
    """h5py-style Dataset on top of a PyTables Leaf (Array, CArray, Table, ...)"""
    def __init__(self, node: tables.Leaf, h5_file: File):
        self._node = node
        self.file = h5_file

    @property
    def name(self) -> str:
        """the full path (e.g., '/nodes/GRID/nid')"""
        return self._node._v_pathname

    @property
    def attrs(self) -> AttributeManager:
        return AttributeManager(self._node)

    @property
    def parent(self) -> Group:
        return Group(self._node._v_parent, self.file)

    @property
    def shape(self) -> tuple[int, ...]:
        if self._is_unimplemented():
            return tuple(self._h5py_dataset().shape)
        return tuple(self._node.shape)

    @property
    def dtype(self) -> np.dtype:
        if self._is_unimplemented():
            return self._h5py_dataset().dtype
        if self._is_h5py_bool():
            return np.dtype(bool)
        return self._node.dtype

    @property
    def ndim(self) -> int:
        return len(self.shape)

    @property
    def size(self) -> int:
        return int(np.prod(self.shape))

    def __bool__(self) -> bool:
        return True

    def __len__(self) -> int:
        if self.ndim == 0:
            raise TypeError('Attempt to take len() of scalar dataset')
        return self.shape[0]

    def _is_unimplemented(self) -> bool:
        """PyTables can't read the type (e.g., an h5py variable-length string)"""
        return isinstance(self._node, tables.UnImplemented)

    def _h5py_dataset(self) -> Any:
        """the same dataset opened with h5py (deprecated fallback)"""
        return self.file._get_h5py_dataset(self.name)

    def _is_h5py_bool(self) -> bool:
        """h5py writes bools as an int8 enum {FALSE: 0, TRUE: 1}"""
        atom = getattr(self._node, 'atom', None)
        return (isinstance(atom, tables.EnumAtom) and
                set(atom.enum._names) == {'FALSE', 'TRUE'})

    def _cast(self, value: Any) -> Any:
        if self._is_h5py_bool():
            return np.asarray(value).astype(bool)[()]
        return value

    def __getitem__(self, key: Any) -> Any:
        if self._is_unimplemented():
            return self._h5py_dataset()[key]
        node = self._node
        if isinstance(key, str):
            # compound dataset field (e.g., dataset['EID'])
            return node.col(key)
        if key is Ellipsis or (isinstance(key, tuple) and len(key) == 0):
            value = self._cast(node.read())
            if isinstance(value, np.ndarray) and value.ndim == 0:
                # h5py returns a numpy scalar for a scalar dataset
                value = value[()]
            return value
        return self._cast(node[key])

    def __setitem__(self, key: Any, value: Any) -> None:
        if key is Ellipsis:
            key = slice(None)
        self._node[key] = value

    def __iter__(self) -> Iterator[Any]:
        if self.ndim == 0:
            raise TypeError("Can't iterate over a scalar dataset")
        for i in range(self._node.shape[0]):
            yield self._node[i]

    def __array__(self, dtype: Any=None, copy: Any=None) -> np.ndarray:
        if self._is_unimplemented():
            array = np.asarray(self._h5py_dataset()[()])
        else:
            array = np.asarray(self._cast(self._node.read()))
        if dtype is not None:
            array = array.astype(dtype)
        return array

    def __repr__(self) -> str:
        return f'<HDF5 dataset {self._node._v_name!r}: shape {self.shape}, type {self.dtype.str!r}>'


class Group:
    """h5py-style Group on top of a PyTables Group"""
    def __init__(self, node: tables.Group, h5_file: File):
        self._node = node
        self.file = h5_file

    @property
    def _h5(self) -> tables.File:
        return self._node._v_file

    @property
    def name(self) -> str:
        """the full path (e.g., '/nodes/GRID')"""
        return self._node._v_pathname

    @property
    def attrs(self) -> AttributeManager:
        return AttributeManager(self._node)

    @property
    def parent(self) -> Group:
        return Group(self._node._v_parent, self.file)

    def _get_node(self, path: str | bytes) -> tables.Node:
        path = _to_str(path)
        if path.startswith('/'):
            return self._h5.get_node(path)
        node = self._node
        for name in _split_path(path):
            node = node._f_get_child(name)
        return node

    def keys(self) -> list[str]:
        """child names, sorted like h5py"""
        return sorted(self._node._v_children.keys())

    def values(self) -> list[Group | Dataset]:
        """child objects"""
        return [self[key] for key in self.keys()]

    def items(self) -> list[tuple[str, Group | Dataset]]:
        """(name, child) pairs"""
        return [(key, self[key]) for key in self.keys()]

    def __iter__(self) -> Iterator[str]:
        return iter(self.keys())

    def __bool__(self) -> bool:
        return True

    def __len__(self) -> int:
        return len(self._node._v_children)

    def __contains__(self, path: str) -> bool:
        try:
            self._get_node(path)
        except (tables.NoSuchNodeError, KeyError):
            return False
        return True

    def __getitem__(self, path: str) -> Group | Dataset:
        try:
            node = self._get_node(path)
        except tables.NoSuchNodeError:
            raise KeyError(f"Unable to open object (object {path!r} doesn't exist)")
        return _wrap(node, self.file)

    def __setitem__(self, path: str, data: Any) -> None:
        """``group['name'] = data`` creates a dataset (like h5py)"""
        self.create_dataset(path, data=data)

    def __delitem__(self, path: str) -> None:
        self._get_node(path)._f_remove(recursive=True)

    def get(self, path: str, default: Any=None) -> Group | Dataset | Any:
        """gets a child or the default"""
        if path in self:
            return self[path]
        return default

    def create_group(self, path: str) -> Group:
        """
        Creates a group (intermediate groups are created like h5py).

        Raises
        ------
        ValueError
            the group already exists

        """
        names = _split_path(path)
        node = self._node
        h5 = self._h5
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', tables.NaturalNameWarning)
            for i, name in enumerate(names):
                if name in node._v_children:
                    if i == len(names) - 1:
                        raise ValueError(f'Unable to create group (name already exists): {path!r}')
                    node = node._v_children[name]
                else:
                    node = h5.create_group(node, name)
        return Group(node, self.file)

    def require_group(self, path: str) -> Group:
        """gets the group if it exists; otherwise creates it"""
        if path in self:
            return self[path]
        return self.create_group(path)

    def create_dataset(self, path: str, data: Any=None,
                       shape: tuple[int, ...] | None=None,
                       dtype: Any=None) -> Dataset:
        """
        Creates a dataset.

        Parameters
        ----------
        path : str
            the dataset name (may include intermediate groups)
        data : array-like / str / bytes / int / float
            the data
        shape : tuple[int, ...]; default=None
            the shape when data is None (filled with zeros)
        dtype : dtype; default=None
            the data type

        Raises
        ------
        TypeError
            unicode or object data (same as h5py)
        ValueError
            the dataset already exists

        """
        names = _split_path(path)
        parent = self.require_group('/'.join(names[:-1])) if len(names) > 1 else self
        name = names[-1]
        if name in parent._node._v_children:
            raise ValueError(f'Unable to create dataset (name already exists): {path!r}')

        if data is None:
            if shape is None:
                raise ValueError('One of data or shape must be specified')
            array = np.zeros(shape, dtype=dtype)
        else:
            array = _to_numpy(data)
            if dtype is not None:
                array = array.astype(dtype)
            if shape is not None:
                array = array.reshape(shape)

        with warnings.catch_warnings():
            warnings.simplefilter('ignore', tables.NaturalNameWarning)
            node = self._h5.create_array(parent._node, name, obj=array)
        return Dataset(node, self.file)

    def __repr__(self) -> str:
        return f'<HDF5 group {self.name!r} ({len(self)} members)>'


class File(Group):
    """
    h5py-style File on top of ``tables.open_file``.

    Parameters
    ----------
    filename : str / PathLike
        the HDF5 filename
    mode : str; default='r'
        'r', 'r+', 'w', 'a'

    """
    def __init__(self, filename: Any, mode: str='r'):
        if isinstance(filename, PurePath):
            filename = str(filename)
        self.filename = filename
        self.mode = mode
        self._tables_file = tables.open_file(filename, mode=mode, pytables_sys_attrs=False)
        self._h5py_file = None
        super().__init__(self._tables_file.root, self)

    def _get_h5py_dataset(self, path: str) -> Any:
        """
        Reads a dataset that PyTables can't (deprecated).

        Old pyNastran versions wrote str data with h5py as variable-length
        strings, which PyTables loads as UnImplemented nodes.

        Raises
        ------
        TypeError
            h5py isn't installed

        """
        if self._h5py_file is None:
            try:
                import h5py
            except ModuleNotFoundError:
                raise TypeError(
                    f'{path!r} in {self.filename!r} has an HDF5 type that PyTables cannot '
                    'read (a variable-length string written by h5py); install h5py '
                    'or re-export the file with this version of pyNastran')
            warnings.warn(
                f'{self.filename!r} was written by an old (h5py-based) version of '
                'pyNastran; reading it requires h5py and is deprecated.  '
                'Re-export the file with this version of pyNastran.',
                DeprecationWarning, stacklevel=4)
            # the file is already open in PyTables; skip HDF5 file locking
            self._h5py_file = h5py.File(self.filename, 'r', locking=False)
        return self._h5py_file[path]

    def flush(self) -> None:
        """flushes the data to disk"""
        self._tables_file.flush()

    def close(self) -> None:
        """closes the file"""
        if self._h5py_file is not None:
            self._h5py_file.close()
            self._h5py_file = None
        self._tables_file.close()

    def __bool__(self) -> bool:
        return bool(self._tables_file.isopen)

    def __enter__(self) -> File:
        return self

    def __exit__(self, *args: Any) -> None:
        self.close()

    def __repr__(self) -> str:
        status = 'open' if self._tables_file.isopen else 'closed'
        return f'<HDF5 file {self.filename!r} (mode {self.mode}; {status})>'
