"""
Defines functions for single precision 16 character field writing.
"""
import sys
import math
import warnings
from typing import Optional, Any

import numpy as np
from numpy import float32, float64  # type: ignore

from pyNastran.utils.numpy_utils import integer_types
from pyNastran.bdf.field_writer_8 import set_blank_if_default

_BLANK16 = '                '
_ZERO16 = '              0.'
_SCI_FMTS = tuple(f'%1.{i}f' for i in range(15))


def set_string16_blank_if_default(value: Any, default: Any) -> str:
    """helper method for writing BDFs"""
    val = set_blank_if_default(value, default)
    if val is None:
        return _BLANK16
    return '%16s' % val


def print_scientific_16(value: float) -> str:
    """
    Prints a value in 16-character scientific notation.
    This is a sub-method and shouldn't typically be called

    .. seealso:: print_float_16 for a better method
    """
    if value == 0.0:
        return _ZERO16

    abs_val = abs(value)
    if math.isinf(abs_val):
        raise ValueError(f'Cannot format infinite float {value!r} in 16-character field')

    exponent = int(math.floor(math.log10(abs_val)))
    try:
        mantissa = value / 10.0 ** exponent
    except (ZeroDivisionError, FloatingPointError):
        sfloat, sexp = f'{value:.12e}'.split('e')
        mantissa = float(sfloat)
        exponent = int(sexp)

    if abs(mantissa) >= 9.9999999999:
        mantissa /= 10.0
        exponent += 1

    sexp2 = str(abs(exponent))
    sign = '-' if exponent < 0 else '+'

    leftover = (12 if value < 0 else 13) - len(sexp2)
    svalue3 = _SCI_FMTS[leftover] % mantissa
    svalue4 = svalue3.rstrip('0')
    return (svalue4 + sign + sexp2).rjust(16)


def print_float_16(value: float) -> str:
    """
    Prints a float in nastran 16-character width syntax
    using the highest precision possbile.
    .. seealso:: print_float_8
    """
    if value != value:  # NaN check without numpy ufunc overhead
        return _BLANK16
    if value == 0.0:
        return _ZERO16
    if value > 0.:  # positive, not perfect...
        if value < 1.:
            if value < 5e-16:
                return print_scientific_16(value)
            if value < 0.001:
                field = print_scientific_16(value)
                field2 = "%16.15f" % value  # small value
                field2 = field2.strip('0 ')
                if field2 == '.':
                    return field
                field1 = field.replace('-', 'e-')
                if len(field2) <= 16 and float(field1) == float(field2):
                    field = field2.strip(' 0')
                return field.rjust(16)
            field = "%16.15f" % value
        elif value < 1000.:
            if value < 10.:
                field = "%16.14f" % value
            elif value < 100.:
                field = "%16.13f" % value   # 10 < x < 100
            else:
                field = "%16.12f" % value
        elif value < 1000000000.:
            if value < 100000.:
                field = "%16.11f" % value if value < 10000. else "%16.10f" % value
            elif value < 10000000.:
                field = "%16.9f" % value if value < 1000000. else "%16.8f" % value
            else:
                field = "%16.7f" % value if value < 100000000. else "%16.6f" % value
        elif value < 100000000000000.:
            if value < 100000000000.:
                field = "%16.5f" % value if value < 10000000000. else "%16.4f" % value
            elif value < 10000000000000.:
                field = "%16.3f" % value if value < 1000000000000. else "%16.2f" % value
            else:
                field = "%16.1f" % value
        elif value < 999999999999999.5:  # big value  # 123456789012345.
            field = "%16.1f" % value
            if '.' in field and field.index('.') < 16:
                field = '%16.1f' % (round(value))
                field = field[0:16]  # drop off the .1f
                if '.' not in field:
                    field = print_scientific_16(value)
            else:
                field = print_scientific_16(value)
            return field
        else:
            if math.isinf(value):
                raise ValueError(f'Cannot format infinite float {value!r} in 16-character field')
            return print_scientific_16(value)
    else:
        if value > -1.:
            if value > -5e-15:
                return print_scientific_16(value)
            if value > -0.01:  # -0.001
                field = print_scientific_16(value)
                field2 = "%16.14f" % value  # small value
                field2 = field2.strip('0 ')

                # get rid of the first minus sign, add it on afterwards
                field1 = '-' + field.strip(' 0-').replace('-', 'e-')

                if len(field2) <= 16 and float(field1) == float(field2):
                    field = field2.rstrip(' 0')
                    field = field.replace('-0.', '-.')
                return field.rjust(16)
            # -0.1  >x>-1.....should be 6, but the baseline 0 is kept...
            field = "%16.14f" % value
            field = field.replace('-0.', '-.')
        elif value > -1000.:
            if value > -10.:
                field = "%16.13f" % value  # -1    >x>-10
            elif value > -100.:
                field = "%16.12f" % value  # -10   >x>-100
            else:
                field = "%16.11f" % value  # -100  >x>-1000
        elif value > -1000000000.:
            if value > -100000.:
                field = "%16.10f" % value if value > -10000. else "%16.9f" % value
            elif value > -10000000.:
                field = "%16.8f" % value if value > -1000000. else "%16.7f" % value
            else:
                field = "%16.6f" % value if value > -100000000. else "%16.5f" % value
        elif value > -10000000000000.:
            if value > -100000000000.:
                field = "%16.4f" % value if value > -10000000000. else "%16.3f" % value
            else:
                field = "%16.2f" % value if value > -1000000000000. else "%16.1f" % value
        elif value > -99999999999999.5:
            field = "%16.1f" % value
            if '.' in field and field.index('.') < 16:
                field = '%15s.' % (int(round(value, 0)))
            else:
                field = print_scientific_16(value)
            return field
        else:
            if math.isinf(value):
                raise ValueError(f'Cannot format infinite float {value!r} in 16-character field')
            return print_scientific_16(value)
    return field.strip(' 0').rjust(16)


def print_field_16(value: Optional[int | float | str]) -> str:
    """
    Prints a 16-character width field

    Parameters
    ----------
    value : int / float / str / None
        the value to print

    Returns
    -------
    field : str
        an 16-character string
    """
    if value is None:
        return _BLANK16
    t = type(value)
    if t is float:
        return print_float_16(value)
    if t is int:
        field = "%16d" % value
    elif t is str:
        field = "%16s" % value
    elif isinstance(value, integer_types):
        field = "%16s" % value
    elif isinstance(value, np.floating):
        return print_float_16(float(value))
    elif isinstance(value, str):
        field = "%16s" % value
    else:
        raise TypeError(f'Invalid field type {t.__name__}: value={value!r}')
    if len(field) != 16:
        msg = 'field=%r is not 16 characters long...rawValue=%r' % (field, value)
        raise RuntimeError(msg)
    return field


def print_card_16(fields: list[Optional[int | float | str]],
                  wipe_fields: bool=True) -> str:
    """
    Prints a nastran-style card with 16-character width fields.

    Parameters
    ----------
    fields : list[varies]
        all the fields in the BDF card (no trailing Nones)
    wipe_fields : bool; default=True
        some cards (e.g. PBEAM) have ending fields
        that need to be there, others cannot have them.

    Returns
    -------
    card : str
        string representation of the card in small field format

    .. note:: An internal field value of None or '' will be treated as
              a blank field
    .. note:: A large field format follows the  8-16-16-16-16-8 = 80
              format where the first 8 is the card name or
              blank (continuation).  The last 8-character field indicates
              an optional continuation, but because it's a left-justified
              unnecessary field, print_card doesn't use it.

    .. code-block:: python

       >>> fields = ['DUMMY', 1, 2, 3, None, 4, 5, 6, 7, 8.]
       >>> print_card_16(fields)
       DUMMY*                 1               2               3
       *                      4               5               6               7
       *                     8.
       *

    """
    if not fields:
        warnings.warn("ERROR!  fields=%s" % fields)
        sys.stdout.flush()
        raise ValueError('fields cannot be empty')

    if wipe_fields:
        end = len(fields) - 1
        while end > 0:
            v = fields[end]
            if v is not None and (type(v) is not str or v.strip()):
                break
            end -= 1
        nfields_main = end
    else:
        nfields_main = len(fields) - 1  # chop off the card name

    try:
        card_name = fields[0]
        if wipe_fields and type(card_name) is str:
            card_name = card_name.strip()
        header = card_name + '*'
    except Exception:
        warnings.warn("ERROR!  fields=%s" % fields)
        sys.stdout.flush()
        raise

    if len(header) > 8:
        warnings.warn("ERROR!  fields=%s" % fields)
        sys.stdout.flush()
        raise RuntimeError(f'card_name={card_name!r} is too long for large-field format (max 7 chars)')

    if nfields_main == 0:
        return f'{card_name}\n'

    lines: list[str] = []
    end_idx = nfields_main + 1
    j = 1
    try:
        chunk = ['%-8s' % header]
        limit = 5 if end_idx > 5 else end_idx
        for j in range(1, limit):
            v = fields[j]
            if wipe_fields and type(v) is str:
                v = v.strip() or None
            chunk.append(print_field_16(v))
        lines.append(''.join(chunk).rstrip(' '))

        for i in range(5, end_idx, 4):
            chunk = ['*       ']
            limit = i + 4 if i + 4 < end_idx else end_idx
            for j in range(i, limit):
                v = fields[j]
                if wipe_fields and type(v) is str:
                    v = v.strip() or None
                chunk.append(print_field_16(v))
            lines.append(''.join(chunk).rstrip(' '))
    except Exception as e:
        bad = [(j, fields[j], str(e))]
        for k in range(j + 1, end_idx):
            v = fields[k]
            if wipe_fields and type(v) is str:
                v = v.strip() or None
            try:
                print_field_16(v)
            except Exception as e2:
                bad.append((k, fields[k], str(e2)))
        bad_str = ', '.join(f'field[{idx}]={val!r}' for idx, val, _ in bad)
        warnings.warn(f"bad {bad_str} fields={fields}")
        if hasattr(e, 'add_note'):
            details = '\n'.join(f'  field[{idx}]={val!r}: {err}' for idx, val, err in bad)
            e.add_note(f"card={fields[0]!r} has {len(bad)} bad field(s):\n{details}")
        raise

    if len(lines) % 2 == 1:
        lines.append('*')

    return '\n'.join(lines) + '\n'


_POS_BINS_16 = [
    (0.001, 1.0, '%16.15f'),
    (1.0, 10.0, '%16.14f'),
    (10.0, 100.0, '%16.13f'),
    (100.0, 1000.0, '%16.12f'),
    (1000.0, 10000.0, '%16.11f'),
    (10000.0, 100000.0, '%16.10f'),
    (100000.0, 1000000.0, '%16.9f'),
    (1000000.0, 10000000.0, '%16.8f'),
    (10000000.0, 100000000.0, '%16.7f'),
    (100000000.0, 1000000000.0, '%16.6f'),
    (1000000000.0, 10000000000.0, '%16.5f'),
    (10000000000.0, 100000000000.0, '%16.4f'),
    (100000000000.0, 1000000000000.0, '%16.3f'),
    (1000000000000.0, 10000000000000.0, '%16.2f'),
    (10000000000000.0, 100000000000000.0, '%16.1f'),
]

_NEG_BINS_16 = [
    (0.01, 1.0, '%16.14f'),
    (1.0, 10.0, '%16.13f'),
    (10.0, 100.0, '%16.12f'),
    (100.0, 1000.0, '%16.11f'),
    (1000.0, 10000.0, '%16.10f'),
    (10000.0, 100000.0, '%16.9f'),
    (100000.0, 1000000.0, '%16.8f'),
    (1000000.0, 10000000.0, '%16.7f'),
    (10000000.0, 100000000.0, '%16.6f'),
    (100000000.0, 1000000000.0, '%16.5f'),
    (1000000000.0, 10000000000.0, '%16.4f'),
    (10000000000.0, 100000000000.0, '%16.3f'),
    (100000000000.0, 1000000000000.0, '%16.2f'),
    (1000000000000.0, 10000000000000.0, '%16.1f'),
]


def array_float_16(ndarray: np.ndarray) -> np.ndarray:
    """Vectorized print_float_16 for arrays — bins values by magnitude
    and formats in batches to avoid per-element Python call overhead."""
    shape = ndarray.shape
    flat = ndarray.ravel()
    n = len(flat)
    result = np.empty(n, dtype='|U16')
    abs_val = np.abs(flat)
    processed = np.zeros(n, dtype=bool)

    izero = flat == 0.0
    result[izero] = '              0.'
    processed |= izero

    pos = flat > 0
    neg = flat < 0

    for lo, hi, fmt in _POS_BINS_16:
        mask = pos & (flat >= lo) & (flat < hi)
        if not np.any(mask):
            continue
        indices = np.where(mask)[0]
        result[indices] = [((fmt % v).strip(' 0') or '0.').rjust(16)
                           for v in flat[indices]]
        processed[indices] = True

    for lo, hi, fmt in _NEG_BINS_16:
        mask = neg & (abs_val >= lo) & (abs_val < hi)
        if not np.any(mask):
            continue
        indices = np.where(mask)[0]
        result[indices] = [((fmt % v).replace('-0.', '-.').strip(' 0') or '-.').rjust(16)
                           for v in flat[indices]]
        processed[indices] = True

    remaining = np.where(~processed)[0]
    for idx in remaining:
        result[idx] = print_float_16(flat[idx])

    return result.reshape(shape)
