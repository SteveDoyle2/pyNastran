from __future__ import annotations
from typing import Any, TYPE_CHECKING
import numpy as np

if TYPE_CHECKING:  # pragma: no cover
    from tables import Group, Node


def cast_encoding_strip(myarray: np.ndarray, encoding: str) -> np.ndarray:
    """casts a byte array to a unicode string array"""
    out = np.array([val.strip().decode(encoding) for val in myarray])
    return out

def cast_encoding_strip0(myarray: np.ndarray, encoding: str) -> np.ndarray:
    """Casts a byte array to a unicode string array.  This one uses
    an (N,) array of tuples of byte strings..."""
    out = np.array([val[0].strip().decode(encoding) for val in myarray])
    return out

def cast_encoding(myarray: np.ndarray, encoding: str) -> np.ndarray:
    """casts a byte array to a unicode string array"""
    out = np.array([val.decode(encoding) for val in myarray])
    return out

def get_attributes(node: Node) -> dict[str, Any]:
    """
    Gets a dictionary of minor parameters that are attached to the pytables Node
    (e.g., version, date)
    """
    attributes = {}

    attrs = node._v_attrs
    for name in attrs._v_attrnames:
        attr = attrs[name]
        if isinstance(attr, bytes):
            attributes[name] = attr.decode('latin1')
        else:
            attributes[name] = attr
    return attributes

def get_group_name(h5_group: Group) -> str:
    """'/NASTRAN/INPUT//DYNAMIC' -> DYNAMIC"""
    class_name = h5_group._v_pathname.rsplit('/', 1)[1]  # PBARL
    return class_name

def print_group(group: Group, indent: str='') -> str:
    msg = ''
    for h5_element in group._f_iter_nodes():
        class_id = h5_element._c_classid
        if class_id == 'GROUP':
            group_name = get_group_name(group)
            msg += f'{indent}Group: {group_name}\n'
            indent += '    '
            print_group(group, indent=indent)
            continue
        elif class_id == 'TABLE':
            pass
        else:
            raise RuntimeError(class_id)
        name = h5_element.name
        msg += f'{indent}Table: {name}\n'
    print(msg)
    return msg


def add_optional_h5_columns(h5_dict: dict[str, Any],
                            card: Any,
                            ids: np.ndarray,
                            write_ifile: bool=False,
                            write_comments: bool=False) -> tuple[Any, Any]:
    """
    Optionally appends ``IFILE`` and ``COMMENT`` columns to a PyTables table
    schema dict (both default to False so standard MSC Nastran H5 tables are
    unchanged).

    Returns ``(ifile_arr, comments_bytes)`` for ``fill_optional_h5_columns``.
    """
    from tables import Int64Col, StringCol
    pos = len(h5_dict)
    ifile_arr = None
    comments_bytes = None
    n = len(ids)

    if write_ifile:
        h5_dict['IFILE'] = Int64Col(pos=pos)
        pos += 1
        h5_dict['ILINE'] = Int64Col(pos=pos)
        pos += 1
        card_ifile_iline = getattr(card, 'ifile_iline', None)
        if card_ifile_iline is not None and len(card_ifile_iline) == n:
            ifile_arr = np.asarray(card_ifile_iline, dtype='int64')
        else:
            card_ifile = getattr(card, 'ifile', None)
            ifile_arr = np.empty((n, 2), dtype='int64')
            if card_ifile is not None and len(card_ifile) == n:
                ifile_arr[:, 0] = np.asarray(card_ifile, dtype='int64')
            else:
                ifile_arr[:, 0] = 0
            ifile_arr[:, 1] = -1

    if write_comments:
        comment_dict = getattr(card, 'comment', None) or {}
        comments_bytes = [
            str(comment_dict.get(int(cid), '')).encode('utf-8')
            for cid in ids
        ]
        max_len = max((len(c) for c in comments_bytes), default=1)
        h5_dict['COMMENT'] = StringCol(itemsize=max(max_len, 1), pos=pos)

    return ifile_arr, comments_bytes


def fill_optional_h5_columns(arr: np.ndarray,
                             ifile_arr: Any,
                             comments_bytes: Any) -> None:
    """Populates optional ``IFILE``, ``ILINE``, and ``COMMENT`` columns on a structured array."""
    if ifile_arr is not None:
        if ifile_arr.ndim == 2:
            arr['IFILE'] = ifile_arr[:, 0]
            if arr.dtype.names and 'ILINE' in arr.dtype.names:
                arr['ILINE'] = ifile_arr[:, 1]
        else:
            arr['IFILE'] = ifile_arr
    if comments_bytes is not None:
        arr['COMMENT'] = comments_bytes


def apply_optional_h5_columns(card: Any, ids: np.ndarray, data: np.ndarray) -> None:
    """Restores optional ``IFILE``, ``ILINE``, and ``COMMENT`` columns from a loaded table."""
    names = data.dtype.names or ()
    if 'IFILE' in names:
        ifile = np.asarray(data['IFILE'], dtype='int32')
        if 'ILINE' in names:
            iline = np.asarray(data['ILINE'], dtype='int32')
            card.ifile_iline = np.column_stack([ifile, iline])
        else:
            card.ifile = ifile
    if 'COMMENT' in names:
        comment_dict: dict[int, str] = {}
        for cid, raw in zip(ids, data['COMMENT']):
            if raw:
                text = bytes(raw).decode('utf-8', errors='replace')
                if text:
                    comment_dict[int(cid)] = text
        card.comment = comment_dict


def write_h5_files(h5file: Any, input_group: Any, active_filenames: list[str]) -> None:
    """Writes the ``bdfv`` file mapper (``IFILE`` -> ``FILENAME``) as a ``FILES`` table."""
    if not active_filenames:
        return
    from tables import Int64Col, StringCol
    encoded = [str(fname).encode('utf-8') for fname in active_filenames]
    max_len = max((len(b) for b in encoded), default=1)
    h5_dict = {
        'IFILE': Int64Col(pos=0),
        'FILENAME': StringCol(itemsize=max(max_len, 1), pos=1),
    }
    table = h5file.create_table(input_group, 'FILES', h5_dict)
    arr = np.empty(len(encoded), dtype=table.dtype)
    arr['IFILE'] = np.arange(len(encoded), dtype='int64')
    arr['FILENAME'] = encoded
    table.append(arr)


def load_h5_files(model: Any, h5_node: Any) -> None:
    """Reads the ``FILES`` table into ``model.active_filenames``."""
    data = h5_node.read()
    if len(data) == 0:
        model.active_filenames = []
        return
    ifiles = data['IFILE']
    fnames = [bytes(b).decode('utf-8', errors='replace') for b in data['FILENAME']]
    max_ifile = int(np.max(ifiles))
    out = [''] * (max_ifile + 1)
    for ifile, fname in zip(ifiles, fnames):
        out[int(ifile)] = fname
    model.active_filenames = out
