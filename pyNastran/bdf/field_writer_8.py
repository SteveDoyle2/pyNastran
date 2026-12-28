"""Defines functions for single precision 8 character field writing."""
import sys
import math
import warnings
from typing import Optional, Any

import numpy as np
from numpy import float32, float64, isnan

_INT_TYPES = (int, np.integer)
_BLANK8 = '        '
_ZERO8 = '      0.'
_SCI_FMTS_8 = tuple(f'%1.{i}f' for i in range(6))
_INT8_LINE = '%8d%8d%8d%8d%8d%8d%8d%8d\n        '


def set_string8_blank_if_default(value: Any, default: Any) -> str:
    """helper method for writing BDFs"""
    val = set_blank_if_default(value, default)
    if val is None:
        return _BLANK8
    return '%8s' % val


def is_same(value1: Any, value2: Any) -> bool:
    """
    Checks to see if 2 values are the same

    .. note:: this method is used by almost every card when printing
    """
    if isinstance(value1, str) or value1 is None:
        return value1 == value2
    if value1 == value2:
        return True
    return False


def set_blank_if_default(value: Any, default: Any) -> Optional[int | float | str]:
    """
    Used when setting the output data of a card to clear default values

    Parameters
    ----------
    value : int/float/str
        the field value the may be set to None (blank)
        if value=default, the default value for the field
    default : int/float/str
        the default value

    .. note:: this method is used by almost every card when printing
    """
    if isinstance(value, (float, float32, float64)) and value != value:
        return None
    return None if is_same(value, default) else value


def set_default_if_blank(value: Any, default: Any) -> int | float | str:
    """
    Used when initializing a card and the default value isn't set
    Used on PBARL"""
    return default if value is None or value == '' else value


def print_scientific_8(value: float) -> str:
    """
    Prints a value in 8-character scientific notation.
    This is a sub-method and shouldn't typically be called

    Notes
    -----
    print_float_8 : a better float printing method

    """
    if value == 0.0:
        return _ZERO8

    abs_val = abs(value)
    if math.isinf(abs_val):
        raise ValueError(f'Cannot format infinite float {value!r} in 8-character field')

    exponent = int(math.floor(math.log10(abs_val)))
    try:
        mantissa = value / 10.0 ** exponent
    except (ZeroDivisionError, FloatingPointError):
        sfloat, sexp = f'{value:8e}'.split('e')
        mantissa = float(sfloat)
        exponent = int(sexp)

    # Fix floating point edge case where mantissa rounds to 10
    if abs(mantissa) >= 9.9999999999:
        mantissa /= 10.0
        exponent += 1

    exp2 = str(abs(exponent))
    sign = '-' if exponent < 0 else '+'

    leftover = (4 if value < 0 else 5) - len(exp2)
    svalue3 = _SCI_FMTS_8[leftover] % mantissa
    svalue4 = svalue3.rstrip('0')
    return (svalue4 + sign + exp2).rjust(8)


def print_int_default_8(value: int, default: int) -> str:
    """combine set_blank_if_default and print_field"""
    if value == default:
        return _BLANK8
    return '%8d' % value


def print_float_default_8(value: float, default: float) -> str:
    """combine set_blank_if_default and print_float_8"""
    if value == default:
        return _BLANK8
    return print_float_8(value)


def print_float_8(value: float) -> str:
    """
    Prints a float in nastran 8-character width syntax using the
    highest precision possbile.

    """
    if value != value:  # NaN check without numpy ufunc overhead
        return _BLANK8
    if value == 0.0:
        return _ZERO8
    if value > 0.:  # positive, not perfect...
        if value < 1.:
            if value < 5e-8:
                return print_scientific_8(value)
            if value < 0.001:
                field = print_scientific_8(value)
                field2 = "%8.7f" % value  # small value
                field2 = field2.strip('0 ')
                if field2 == '.':
                    return field
                field1 = field.replace('-', 'e-')
                if len(field2) <= 8 and float(field1) == float(field2):
                    field = field2.strip(' 0')
                return field.strip(' 0').rjust(8)
            field = "%8.7f" % value  # same as before...
        elif value < 1000.:
            if value < 10.:
                field = "%8.6f" % value
            elif value < 100.:
                field = "%8.5f" % value
            else:
                field = "%8.4f" % value
        elif value < 1000000.:
            if value < 10000.:
                field = "%8.3f" % value
            elif value < 100000.:
                field = "%8.2f" % value
            else:
                field = "%8.1f" % value
        else:  # big value
            if math.isinf(value):
                raise ValueError(f'Cannot format infinite float {value!r} in 8-character field')
            field = "%8.1f" % value
            if '.' not in field or field.index('.') >= 8:
                field = print_scientific_8(value)
            else:
                field = '%8.1f' % round(value)
                field = field[0:8]
                if '.' not in field:
                    field = print_scientific_8(value)
            return field
    else:
        if value > -1.:
            if value > -5e-7:
                return print_scientific_8(value)
            if value > -0.01:  # -0.001
                field = print_scientific_8(value)
                field2 = "%8.6f" % value  # small value
                field2 = field2.strip('0 ')

                # get rid of the first minus sign, add it on afterwards
                field1 = '-' + field.strip(' 0-').replace('-', 'e-')

                if len(field2) <= 8 and float(field1) == float(field2):
                    field = field2.rstrip(' 0')
                    field = field.replace('-0.', '-.')
                return field.strip(' 0').rjust(8)
            # -0.1  >x>-1.....should be 6, but the baseline 0 is kept...
            field = "%8.6f" % value
            field = field.replace('-0.', '-.')
        elif value > -1000.:
            if value > -10.:
                field = "%8.5f" % value   # -1    >x>-10
            elif value > -100.:
                field = "%8.4f" % value   # -10   >x>-100
            else:
                field = "%8.3f" % value   # -100  >x>-1000
        elif value > -100000.:
            field = "%8.2f" % value if value > -10000. else "%8.1f" % value
        elif value <= -999999.5:
            return print_scientific_8(value)
        else:
            field = "%8.1f" % value
            try:
                ifield = field.index('.')
            except ValueError:
                raise ValueError('error printing float; cant find decimal; field=%r value=%s' % (
                    field, value))
            if ifield < 8:
                field = '%7s.' % int(round(value, 0))
            else:
                field = print_scientific_8(value)
            return field
    return field.strip(' 0').rjust(8)


# def print_float_or_int_8(value: int | float) - str:
#     """
#     Prints an 8-character width field
#
#     Parameters
#     ----------
#     value : int/float
#         the value to print
#
#     Returns
#     -------
#     field : str
#         an 8-character string
#     """
#     if isinstance(value, (float, float32, float64)):
#         field = print_float_8(value)
#     elif isinstance(value, int):
#         field = "%8i" % value
#     else:
#         msg = 'Invalid Type:  value=%r type=%s' % (value, type(value))
#         raise TypeError(msg)
#     return field


def print_field_8(value: Optional[int | float | str]) -> str:
    """
    Prints an 8-character width field

    Parameters
    ----------
    value : int/float/str
        the value to print

    Returns
    -------
    field : str
        an 8-character string

    """
    if value is None:
        return _BLANK8
    t = type(value)
    if t is float:
        return print_float_8(value)
    if t is int:
        field = '%8d' % value
    elif t is str:
        field = '%8s' % value
    elif isinstance(value, _INT_TYPES):
        field = '%8d' % value
    elif isinstance(value, np.floating):
        return print_float_8(float(value))
    elif isinstance(value, str):
        field = '%8s' % value
    else:
        raise TypeError(f'Invalid field type {t.__name__}: value={value!r}')
    if len(field) != 8:
        msg = f'field={field!r} is not 8 characters long...raw_value={value!r}'
        raise RuntimeError(msg)
    return field


def print_card_8(fields: list[int | float | str | None]) -> str:
    """
    Prints a nastran-style card with 8-character width fields.

    Parameters
    ----------
    fields : list[int/float/str/None]
        all the fields in the BDF card (no trailing Nones)

    Returns
    -------
    card : str
        string representation of the card in small field format

    .. note:: An internal field value of None or '' will be treated as
              a blank field
    .. note:: A small field format follows the  8-8-8-8-8-8-8-8 = 80
              format where the first 8 is the card name or
              blank (continuation).  The last 8-character field indicates
              an optional continuation, but because it's a left-justified
              unnecessary field, print_card doesn't use it.

    .. code-block:: python

       >>> card = ['DUMMY', 1, 2, 3, None, 4, 5, 6, 7, 8.]
       >>> print_card_8(card)
       DUMMY          1       2       3               4       5       6       7
                     8.

    """
    try:
        header = '%-8s' % fields[0]
    except Exception:
        warnings.warn("ERROR!  fields=%s" % fields)
        sys.stdout.flush()
        raise

    if len(header) != 8:
        warnings.warn("ERROR!  fields=%s" % fields)
        sys.stdout.flush()
        raise RuntimeError(f'card_name={fields[0]!r} is too long for small-field format (max 8 chars)')

    end = len(fields) - 1
    while end > 0 and fields[end] is None:
        end -= 1
    if end == 0:
        return header.rstrip(' +') + '\n'

    lines: list[str] = []
    end_idx = end + 1
    j = 1
    try:
        chunk = [header]
        limit = 9 if end_idx > 9 else end_idx
        for j in range(1, limit):
            chunk.append(print_field_8(fields[j]))
        lines.append(''.join(chunk).rstrip(' '))

        for i in range(9, end_idx, 8):
            chunk = [_BLANK8]
            limit = i + 8 if i + 8 < end_idx else end_idx
            for j in range(i, limit):
                chunk.append(print_field_8(fields[j]))
            line = ''.join(chunk).rstrip(' ')
            lines.append(line if line else '+')
    except Exception as e:
        bad = [(j, fields[j], str(e))]
        for k in range(j + 1, end_idx):
            try:
                print_field_8(fields[k])
            except Exception as e2:
                bad.append((k, fields[k], str(e2)))
        # bad_str = ', '.join(f'field[{idx}]={val!r}' for idx, val, _ in bad)
        # warnings.warn(f"bad {bad_str} fields={fields}")
        if hasattr(e, 'add_note'):
            details = '\n'.join(f'  field[{idx}]={val!r}: {err}' for idx, val, err in bad)
            e.add_note(f"card={fields[0]!r} has {len(bad)} bad field(s):\n{details}")
        raise

    while len(lines) > 1 and (not lines[-1] or lines[-1] == '+'):
        lines.pop()

    return '\n'.join(lines) + '\n'


def _report_bad_int_fields(fields: list[Any], exc: Exception, start: int = 1) -> None:
    """Scan integer fields on error to report all failing indices/values."""
    bad = []
    for idx in range(start, len(fields)):
        val = fields[idx]
        try:
            s = '%8d' % val
            if len(s) != 8:
                bad.append((idx, val, f'field={s!r} is not 8 characters long'))
        except Exception as e2:
            bad.append((idx, val, str(e2)))
    if bad:
        bad_str = ', '.join(f'field[{idx}]={val!r}' for idx, val, _ in bad)
        warnings.warn(f'bad {bad_str} fields={fields}')
        if hasattr(exc, 'add_note'):
            details = '\n'.join(f'  field[{idx}]={val!r}: {err}' for idx, val, err in bad)
            exc.add_note(f'card={fields[0]!r} has {len(bad)} bad field(s):\n{details}')
    else:
        warnings.warn('bad fields = %s' % fields)


def print_int_card(fields: list[Optional[int | str]]) -> str:
    """
    Prints a nastran-style card with 8-character width fields.
    All fields (other than the first field) must be integers.
    This is used to speed up SET cards.

    Parameters
    ----------
    fields : list[int | str]
        The list of fields to write to a nastran card.

    .. warning::
      Blanks are not allowed!
      Floats and strings are not allowed.

    .. code-block:: python

       fields = ['SET', 1, 2, 3, 4, 5, 6, ..., n]
       print_int_card(fields)
       >>> fields
       'SET1, 1, 2, 3, 4, 5, 6, ...'
       '    , n'
    """
    try:
        header = '%-8s' % fields[0]
    except Exception:
        warnings.warn("ERROR!  fields=%s" % fields)
        sys.stdout.flush()
        raise

    if len(header) != 8:
        warnings.warn("ERROR!  fields=%s" % fields)
        sys.stdout.flush()
        raise RuntimeError(f'card_name={fields[0]!r} is too long for small-field format (max 8 chars)')

    nmain = len(fields) - 1
    if nmain == 0:
        return header.rstrip(' +') + '\n'

    nfull, nrem = divmod(nmain, 8)
    i0 = 1 + 8 * nfull
    try:
        if nfull:
            full_str = (_INT8_LINE * nfull) % tuple(fields[1:i0])
            if len(full_str) != nfull * 73:
                raise RuntimeError('integer field exceeds 8 characters')
        else:
            full_str = ''

        if nrem:
            rem_str = ('%8d' * nrem) % tuple(fields[i0:])
            if len(rem_str) != nrem * 8:
                raise RuntimeError('integer field exceeds 8 characters')
            return header + full_str + rem_str + '\n'
    except Exception as e:
        _report_bad_int_fields(fields, e, start=1)
        raise

    return header + full_str[:-9] + '\n'


def print_int_card_blocks(fields_blocks: list[Any]) -> str:
    """
    Prints a nastran-style card with 8-character width fields.
    All fields other than the card name must be written in "block" format.
    This is used to speed up SET cards.

    Parameters
    ----------
    fields_blocks : list[int]
      The fields written in "block" notation.

    Returns
    -------
    msg : str
        the field blocks as an 8-character width Nastran card

    .. note:: Blanks are allowed in the False block.

    .. code-block:: python

       fields_blocks = [
           'SET1',
           [['a', 1.0, 3], False], # these are not all integers
           [[1, 2, 3], True],      # these are all integers
       ]
       msg = print_int_card_blocks(fields_blocks)
       print(msg)
       >>> "SET1           a      1.       3       1       2       3"

    """
    card_name = fields_blocks[0]
    try:
        header = '%-8s' % card_name
    except Exception:
        print("ERROR!  fields_blocks=%s" % fields_blocks)
        sys.stdout.flush()
        raise

    if len(header) != 8:
        warnings.warn("ERROR!  fields_blocks=%s" % fields_blocks)
        sys.stdout.flush()
        raise RuntimeError(f'card_name={card_name!r} is too long for small-field format (max 8 chars)')

    parts: list[str] = [header]
    i = 0
    for block in fields_blocks[1:]:
        (fields, is_all_ints) = block
        if is_all_ints is True:
            if not isinstance(fields, (list, tuple, np.ndarray)):
                fields = list(fields)
            m = len(fields)
            if m == 0:
                continue
            idx = 0
            try:
                if i:
                    head = 8 - i
                    if head > m:
                        head = m
                    s = ('%8d' * head) % tuple(fields[:head])
                    if len(s) != head * 8:
                        raise RuntimeError('integer field exceeds 8 characters')
                    parts.append(s)
                    idx = head
                    i += head
                    if i == 8:
                        parts.append('\n        ')
                        i = 0

                rem_total = m - idx
                if rem_total:
                    nfull, nrem = divmod(rem_total, 8)
                    if nfull:
                        end_full = idx + 8 * nfull
                        full_str = (_INT8_LINE * nfull) % tuple(fields[idx:end_full])
                        if len(full_str) != nfull * 73:
                            raise RuntimeError('integer field exceeds 8 characters')
                        parts.append(full_str)
                        idx = end_full
                    if nrem:
                        rem_str = ('%8d' * nrem) % tuple(fields[idx:])
                        if len(rem_str) != nrem * 8:
                            raise RuntimeError('integer field exceeds 8 characters')
                        parts.append(rem_str)
                        i = nrem
            except Exception as e:
                _report_bad_int_fields([card_name, *fields], e, start=1)
                raise
        elif is_all_ints is False:
            for field in fields:
                parts.append(print_field_8(field))
                i += 1
                if i == 8:  # allow 1+8 fields per line
                    parts.append('\n        ')
                    i = 0
        else:
            raise SyntaxError('is_all_ints must be a boolean.  is_all_ints=%r' % is_all_ints)
    return ''.join(parts).rstrip(' \n') + '\n'


_POS_BINS_8 = [
    (0.1, 1.0, '%8.7f'),
    (1.0, 10.0, '%8.6f'),
    (10.0, 100.0, '%8.5f'),
    (100.0, 1000.0, '%8.4f'),
    (1000.0, 10000.0, '%8.3f'),
    (10000.0, 100000.0, '%8.2f'),
    (100000.0, 1000000.0, '%8.1f'),
]

_NEG_BINS_8 = [
    (0.1, 1.0, '%8.6f'),
    (1.0, 10.0, '%8.5f'),
    (10.0, 100.0, '%8.4f'),
    (100.0, 1000.0, '%8.3f'),
    (1000.0, 10000.0, '%8.2f'),
    (10000.0, 100000.0, '%8.1f'),
]


_POS_SCALES_8 = (
    (1e7, 0),
    (1e6, 1),
    (1e5, 2),
    (1e4, 3),
    (1e3, 4),
    (1e2, 5),
    (1e1, 6),
)

_NEG_SCALES_8 = (
    (1e6, 1),
    (1e5, 2),
    (1e4, 3),
    (1e3, 4),
    (1e2, 5),
    (1e1, 6),
)

_POS_EDGES_8 = np.array([1.0, 10.0, 100.0, 1000.0, 10000.0, 100000.0])
_NEG_EDGES_8 = np.array([1.0, 10.0, 100.0, 1000.0, 10000.0])
_ZERO_ASCII_8 = np.frombuffer(b'      0.', dtype=np.uint8)


def _write_7digits_pos(sub: np.ndarray, iv: np.ndarray, dot_col: int) -> None:
    v = iv
    cols = [c for c in range(7, -1, -1) if c != dot_col]
    for c in cols[:-1]:
        v, r = np.divmod(v, 10)
        sub[:, c] = r + 48
    sub[:, cols[-1]] = v + 48
    sub[:, dot_col] = 46  # '.'


def _write_6digits_neg(sub: np.ndarray, iv: np.ndarray, dot_col: int) -> None:
    v = iv
    sub[:, 0] = 45  # '-'
    cols = [c for c in range(7, 0, -1) if c != dot_col]
    for c in cols[:-1]:
        v, r = np.divmod(v, 10)
        sub[:, c] = r + 48
    sub[:, cols[-1]] = v + 48
    sub[:, dot_col] = 46  # '.'


def _strip_trailing_zeros_8(sub: np.ndarray, dot_col: int) -> None:
    for _ in range(7 - dot_col):
        z = (sub[:, 7] == 48)
        if not np.any(z):
            break
        sub[z, 1:8] = sub[z, 0:7]
        sub[z, 0] = 32  # ' '


def array_float_8_ascii(ndarray: np.ndarray) -> np.ndarray:
    """Vectorized print_float_8 returning a uint8 ASCII array of shape (*ndarray.shape, 8)."""
    shape = ndarray.shape
    flat = np.asarray(ndarray, dtype=np.float64).ravel()
    n = len(flat)
    out = np.empty((n, 8), dtype=np.uint8)
    if n == 0:
        return out.reshape(shape + (8,))

    handled = np.zeros(n, dtype=bool)
    izero = (flat == 0.0)
    if np.any(izero):
        out[izero] = _ZERO_ASCII_8
        handled |= izero

    abs_v = np.abs(flat)
    for in_mask, edges, scales, limit, write_fn in (
        ((flat >= 0.1) & (flat < 1e6), _POS_EDGES_8, _POS_SCALES_8, 10_000_000, _write_7digits_pos),
        ((flat <= -0.1) & (flat > -1e5), _NEG_EDGES_8, _NEG_SCALES_8, 1_000_000, _write_6digits_neg),
    ):
        idx_all = np.flatnonzero(in_mask)
        if len(idx_all) == 0:
            continue
        v_all = abs_v[idx_all]
        bins = np.searchsorted(edges, v_all, side='right')
        for b, (scale, dot_col) in enumerate(scales):
            b_mask = (bins == b)
            if not np.any(b_mask):
                continue
            b_idx = idx_all[b_mask]
            iv = np.rint(v_all[b_mask] * scale).astype(np.int32)
            carry = (iv >= limit)
            if np.any(carry):
                good = ~carry
                b_idx = b_idx[good]
                iv = iv[good]
            if len(b_idx) == 0:
                continue
            handled[b_idx] = True
            sub = np.empty((len(b_idx), 8), dtype=np.uint8)
            write_fn(sub, iv, dot_col)
            has_tz = (sub[:, 7] == 48)
            if np.any(has_tz):
                tz_sub = sub[has_tz]
                _strip_trailing_zeros_8(tz_sub, dot_col)
                sub[has_tz] = tz_sub
            out[b_idx] = sub

    rem_idx = np.flatnonzero(~handled)
    if len(rem_idx):
        rem_strs = [print_float_8(v) for v in flat[rem_idx].tolist()]
        out[rem_idx] = np.frombuffer(''.join(rem_strs).encode('ascii'), dtype=np.uint8).reshape(-1, 8)

    return out.reshape(shape + (8,))


def array_float_8(ndarray: np.ndarray) -> np.ndarray:
    """Vectorized print_float_8 for arrays — bins values by magnitude
    and formats in vectorized ASCII integer math."""
    ascii_arr = array_float_8_ascii(ndarray)
    return ascii_arr.view('|S8').reshape(ndarray.shape).astype('|U8')
