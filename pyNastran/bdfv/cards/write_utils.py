import numpy as np
from pyNastran.bdf.field_writer_8 import print_card_8, print_float_8, array_float_8, array_float_8_ascii
from pyNastran.bdf.field_writer_16 import print_card_16, print_float_16, array_float_16
from pyNastran.bdf.field_writer_double import print_scientific_double
from pyNastran.bdf.bdf_interface.assign_type import nastran_str_to_float
from typing import Callable

MAX_8_CHAR_INT = 99_999_999

_DIG2_ASCII = np.frombuffer(
    ''.join(f'{i:02d}' for i in range(100)).encode('ascii'),
    dtype=np.uint8,
).reshape(100, 2)


def array_int_8_ascii(ndarray: np.ndarray, default: int | None=None) -> np.ndarray:
    """Vectorized 8-char right-justified ASCII int formatter returning (N, 8) uint8."""
    n = len(ndarray)
    out = np.full((n, 8), 32, dtype=np.uint8)
    if n == 0:
        return out
    vals = ndarray.astype(np.int64, copy=False)
    if default is not None:
        mask = (vals != default)
        if not np.any(mask):
            return out
        idx = np.flatnonzero(mask)
        v = vals[idx]
    else:
        idx = None
        v = vals

    neg = v < 0
    has_neg = bool(np.any(neg))
    if has_neg:
        v = np.abs(v)

    m = len(v)
    sub = np.full((m, 8), 32, dtype=np.uint8)
    q, r = np.divmod(v, 100)
    sub[:, 6:8] = _DIG2_ASCII[r]
    small = (q == 0) & (r < 10)
    if np.any(small):
        sub[small, 6] = 32

    for col in (4, 2, 0):
        act = q > 0
        if not np.any(act):
            break
        qa = q[act]
        q2, r2 = np.divmod(qa, 100)
        sub[act, col:col + 2] = _DIG2_ASCII[r2]
        sm = (q2 == 0) & (r2 < 10)
        if np.any(sm):
            act_idx = np.flatnonzero(act)
            sub[act_idx[sm], col] = 32
        q = np.zeros_like(q)
        q[act] = q2

    if has_neg:
        for i in np.flatnonzero(neg):
            row = sub[i]
            for c in range(8):
                if row[c] != 32:
                    if c > 0:
                        row[c - 1] = 45  # '-'
                    break

    if idx is None:
        return sub
    out[idx] = sub
    return out


def array_int_16_ascii(ndarray: np.ndarray, default: int | None=None) -> np.ndarray:
    """Vectorized 16-char right-justified ASCII int formatter returning (N, 16) uint8."""
    n = len(ndarray)
    out = np.full((n, 16), 32, dtype=np.uint8)
    if n == 0:
        return out
    vals = ndarray.astype(np.int64, copy=False)
    if default is not None:
        mask = (vals != default)
        if not np.any(mask):
            return out
        idx = np.flatnonzero(mask)
        v = vals[idx]
    else:
        idx = None
        v = vals

    neg = v < 0
    has_neg = bool(np.any(neg))
    if has_neg:
        v = np.abs(v)

    m = len(v)
    sub = np.full((m, 16), 32, dtype=np.uint8)
    q, r = np.divmod(v, 100)
    sub[:, 14:16] = _DIG2_ASCII[r]
    small = (q == 0) & (r < 10)
    if np.any(small):
        sub[small, 14] = 32

    for col in (12, 10, 8, 6, 4, 2, 0):
        act = q > 0
        if not np.any(act):
            break
        qa = q[act]
        q2, r2 = np.divmod(qa, 100)
        sub[act, col:col + 2] = _DIG2_ASCII[r2]
        sm = (q2 == 0) & (r2 < 10)
        if np.any(sm):
            act_idx = np.flatnonzero(act)
            sub[act_idx[sm], col] = 32
        q = np.zeros_like(q)
        q[act] = q2

    if has_neg:
        for i in np.flatnonzero(neg):
            row = sub[i]
            for c in range(16):
                if row[c] != 32:
                    if c > 0:
                        row[c - 1] = 45  # '-'
                    break

    if idx is None:
        return sub
    out[idx] = sub
    return out


def array_float_16_ascii(ndarray: np.ndarray, is_double: bool=False,
                         nan_check: bool=False) -> np.ndarray:
    """Vectorized 16-char ASCII float formatter returning (*shape, 16) uint8."""
    str_arr = array_float(ndarray, size=16, is_double=is_double, nan_check=nan_check)
    raw = str_arr.astype('S16').view(np.uint8).reshape(ndarray.shape + (16,))
    if np.any(raw == 0):
        raw = raw.copy()
        raw[raw == 0] = 32
    return raw

def print_card_8_comment(fields: list[str]) -> str:
    parts = ['$%-7s' % fields[0]]
    for i, word in enumerate(fields[1:]):
        parts.append('%8s' % word)
        if i > 0 and i % 8 == 0:
            parts.append('\n$       ')
    return ''.join(parts).rstrip('$ \n') + '\n'


def print_card_16_comment(fields: list[str]) -> str:
    parts = ['$%-7s' % fields[0]]
    for i, word in enumerate(fields[1:]):
        parts.append('%16s' % word)
        if i > 0 and i % 4 == 0:
            parts.append('\n$       ')
    return ''.join(parts).rstrip('$ \n') + '\n'

#def get_print_card(size: int, max_int: int) -> Callable:
    #if size == 16 or max_int > MAX_8_CHAR_INT:
        #print_card = print_card_16
    #else:
        #print_card = print_card_8
    #return print_card

def update_field_size(max_int: int, size: int) -> int:
    if max_int > MAX_8_CHAR_INT:
        size = 16
    return size

def get_print_card_size(size: int, max_int: int) -> tuple[Callable, int]:
    if size == 16 or max_int > MAX_8_CHAR_INT:
        print_card = print_card_16
        size = 16
    else:
        print_card = print_card_8
    return print_card, size

#def array_8(ndarray: np.ndarray) -> np.ndarray:
    #str_array = ndarray.astype('|U8')
    #return str_array

def array_str(ndarray: np.ndarray, size: int=8) -> np.ndarray:
    assert ndarray.dtype.name not in {'float32', 'float64'}, ndarray.dtype.name
    if size == 8:
        str_array = ndarray.astype('|U8')
    else:
        str_array = ndarray.astype('|U16')
    return str_array

def array_default_int(ndarray: np.ndarray, default: int=0, size: int=8) -> np.ndarray:
    assert ndarray.dtype.name not in {'float32', 'float64'}, f'name={ndarray.dtype.name!r}'
    dtype = '|U8' if size == 8 else '|U16'
    idefault = (ndarray == default)
    n_default = int(np.count_nonzero(idefault))
    if n_default == ndarray.size:
        return np.zeros(ndarray.shape, dtype=dtype)
    if n_default == 0:
        return ndarray.astype(dtype)
    if n_default > ndarray.size // 2:
        str_array = np.zeros(ndarray.shape, dtype=dtype)
        ivalue = ~idefault
        str_array[ivalue] = ndarray[ivalue].astype(dtype)
        return str_array
    str_array = ndarray.astype(dtype)
    str_array[idefault] = ''
    return str_array


def _array_float_double(ndarray: np.ndarray) -> np.ndarray:
    """Format a float array using 16-char double-precision scientific notation."""
    vals = [print_scientific_double(v) for v in ndarray.ravel().tolist()]
    return np.array(vals, dtype='|U16').reshape(ndarray.shape)


def _format_masked_floats(ndarray: np.ndarray, mask: np.ndarray,
                          size: int, is_double: bool) -> np.ndarray:
    """Format only elements where mask is True; False positions become ''."""
    dtype = '|U8' if size == 8 else '|U16'
    n_valid = int(np.count_nonzero(mask))
    if n_valid == 0:
        return np.zeros(ndarray.shape, dtype=dtype)
    if n_valid == ndarray.size:
        if size == 8 and not is_double:
            return array_float_8(ndarray)
        if size == 16 and not is_double:
            return array_float_16(ndarray)
        if size != 8 and is_double:
            return _array_float_double(ndarray)
        print_float = print_float_8 if size == 8 else print_float_16
        vals = [print_float(v) for v in ndarray.ravel().tolist()]
        return np.array(vals, dtype=dtype).reshape(ndarray.shape)

    str_array = np.zeros(ndarray.shape, dtype=dtype)
    flat_mask = mask.ravel()
    valid_vals = ndarray.ravel()[flat_mask]
    if size == 8 and not is_double:
        str_array.ravel()[flat_mask] = array_float_8(valid_vals)
    elif size == 16 and not is_double:
        str_array.ravel()[flat_mask] = array_float_16(valid_vals)
    elif size != 8 and is_double:
        str_array.ravel()[flat_mask] = [print_scientific_double(v) for v in valid_vals.tolist()]
    else:
        print_float = print_float_8 if size == 8 else print_float_16
        str_array.ravel()[flat_mask] = [print_float(v) for v in valid_vals.tolist()]
    return str_array


def array_float(ndarray: np.ndarray, size: int=8, is_double: bool=False,
                nan_check: bool=True) -> np.ndarray:
    """setup the nan values and fill in the holes"""
    assert ndarray.dtype.name in {'float32', 'float64'}, ndarray.dtype.name
    if nan_check and np.any(np.isnan(ndarray)):
        raise RuntimeError('nans found')

    if size == 8 and not is_double:
        return array_float_8(ndarray)
    if size == 16 and not is_double:
        return array_float_16(ndarray)
    if size != 8 and is_double:
        return _array_float_double(ndarray)

    dtype = '|U8' if size == 8 else '|U16'
    print_float = print_float_8 if size == 8 else print_float_16
    vals = [print_float(v) for v in ndarray.ravel().tolist()]
    return np.array(vals, dtype=dtype).reshape(ndarray.shape)


def array_float_nan(ndarray: np.ndarray, size: int=8, is_double: bool=False) -> np.ndarray:
    """setup the nan values and fill in the holes"""
    assert ndarray.dtype.name in {'float32', 'float64'}, ndarray.dtype.name
    inan = np.isnan(ndarray)
    if not np.any(inan):
        return array_float(ndarray, size=size, is_double=is_double, nan_check=False)
    return _format_masked_floats(ndarray, ~inan, size=size, is_double=is_double)


def func_to_floate(svalue: str) -> float:
    return nastran_str_to_float(svalue)


def func_to_floatd(svalue: str) -> float:
    return nastran_str_to_float(svalue)


def array_default_float(ndarray: np.ndarray, default: float=0.,
                        size: int=8, is_double: bool=False) -> np.ndarray:
    """setup the nan values and fill in the holes"""
    assert ndarray.dtype.name in {'float32', 'float64'}, ndarray.dtype.name
    if np.any(np.isnan(ndarray)):
        raise RuntimeError('nans found')

    if size == 8:
        print_float = print_float_8
    elif is_double:
        print_float = print_scientific_double
    else:
        print_float = print_float_16

    default_float = nastran_str_to_float(print_float(default))
    ivalue = (ndarray != default_float)
    return _format_masked_floats(ndarray, ivalue, size=size, is_double=is_double)


def array_default_float_nan(ndarray: np.ndarray, default=0.,
                            size: int=8, is_double: bool=False) -> np.ndarray:
    """setup the nan values and fill in the holes"""
    assert ndarray.dtype.name in {'float32', 'float64'}, ndarray.dtype.name
    if size == 8:
        print_float = print_float_8
    elif is_double:
        print_float = print_scientific_double
    else:
        print_float = print_float_16

    default_float = nastran_str_to_float(print_float(default))
    ivalue = ~(np.isnan(ndarray) | (ndarray == default_float))
    return _format_masked_floats(ndarray, ivalue, size=size, is_double=is_double)


def array_default_floats(ndarray: np.ndarray, defaults: np.ndarray,
                         size: int=8, is_double: float=False,
                         nan_check: bool=True) -> np.ndarray:
    assert ndarray.dtype.name in {'float32', 'float64'}, ndarray.dtype.name
    if nan_check and np.any(np.isnan(ndarray)):
        raise RuntimeError('nans found')
    if np.any(np.isnan(defaults)):
        raise RuntimeError('nans found')

    dtype = '|U8' if size == 8 else '|U16'
    diff = (ndarray != defaults)
    n_diff = int(np.count_nonzero(diff))
    if n_diff == 0:
        return np.zeros(ndarray.shape, dtype=dtype)
    if n_diff == ndarray.size:
        values_str = array_float(ndarray, size=size, is_double=is_double, nan_check=False)
        defaults_str = array_float(defaults, size=size, is_double=is_double, nan_check=False)
        values_str[values_str == defaults_str] = ''
        return values_str

    str_array = np.zeros(ndarray.shape, dtype=dtype)
    defaults_b = np.broadcast_to(defaults, ndarray.shape)
    flat_diff = diff.ravel()
    val_sub = array_float(ndarray.ravel()[flat_diff], size=size, is_double=is_double, nan_check=False)
    def_sub = array_float(defaults_b.ravel()[flat_diff], size=size, is_double=is_double, nan_check=False)
    val_sub[val_sub == def_sub] = ''
    str_array.ravel()[flat_diff] = val_sub
    return str_array


def array_default_str(ndarray: np.ndarray, default: str='', size: int=8) -> np.ndarray:
    assert ndarray.dtype.name not in {'float32', 'float64'}, ndarray.dtype.name
    if ndarray.dtype.kind != 'U':
        val0 = ndarray.ravel()[0]
        assert isinstance(val0, str), f'array is not made of unicode strings (e.g., "|U8"); dtype="{ndarray.dtype}"'
    dtype = '|U8' if size == 8 else '|U16'
    str_array = ndarray.astype(dtype, copy=True)
    if default != '':
        str_array[ndarray == default] = ''
    return str_array

#def array_default_8(ndarray: np.ndarray, default: str='0') -> np.ndarray:
    #str_array = ndarray.astype('|U8')
    #idefault = np.where(str_array == default)[0]
    #str_array[idefault] = ''
    #return str_array

#def array_default_16(ndarray: np.ndarray, default: str='0') -> np.ndarray:
    #str_array = ndarray.astype('|16')
    #idefault = np.where(str_array == default)[0]
    #str_array[idefault] = ''
    #return str_array
