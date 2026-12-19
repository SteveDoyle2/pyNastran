"""
Defines functions for double precision 16 character field writing.
"""
import sys
import math
import warnings
from typing import Optional
import numpy as np
from pyNastran.utils.numpy_utils import integer_types

_BLANK16 = '                '
_ZERO_DOUBLE = '          0.0D+0'


def print_scientific_double(value: float) -> str:
    """
    Prints a value in 16-character scientific double precision.

    Scientific Notation:                   5.0E+1
    Double Precision Scientific Notation:  5.0D+1
    """
    if value != value:  # NaN check without numpy ufunc overhead
        return _BLANK16
    if value == 0.0:
        return _ZERO_DOUBLE
    if math.isinf(value):
        raise ValueError(f'Cannot format infinite float {value!r} in 16-character double field')

    if value < 0.0:
        svalue = "%16.9e" % value
        if len(svalue) > 16:  # 3-digit exponent (e.g. -1e100, -1e-100)
            svalue = "%16.8e" % value
    else:
        svalue = "%16.10e" % value
        if len(svalue) > 16:  # 3-digit exponent (e.g. 1e100, 1e-100)
            svalue = "%16.9e" % value

    return svalue.replace('e', 'D')


def print_field_double(value: Optional[int | float | str]) -> str:
    """
    Prints a 16-character width field

    :param value:   the value to print
    :returns field: an 16-character string
    """
    if value is None:
        return _BLANK16
    t = type(value)
    if t is float:
        return print_scientific_double(value)
    if t is int:
        field = "%16d" % value
    elif t is str:
        field = "%16s" % value
    elif isinstance(value, integer_types):
        field = "%16s" % value
    elif isinstance(value, np.floating):
        return print_scientific_double(float(value))
    elif isinstance(value, str):
        field = "%16s" % value
    else:
        raise TypeError(f'Invalid field type {t.__name__}: value={value!r}')
    if len(field) != 16:
        msg = 'field=%r is not 16 characters long...rawValue=%r' % (field, value)
        raise RuntimeError(msg)
    return field


def print_card_double(fields: list[Optional[int | float | str]],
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
       >>> print_card_double(fields)
       DUMMY*                 1               2               3
       *                      4               5               6               7
       *       8.0000000000D+00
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
            chunk.append(print_field_double(v))
        lines.append(''.join(chunk).rstrip(' '))

        for i in range(5, end_idx, 4):
            chunk = ['*       ']
            limit = i + 4 if i + 4 < end_idx else end_idx
            for j in range(i, limit):
                v = fields[j]
                if wipe_fields and type(v) is str:
                    v = v.strip() or None
                chunk.append(print_field_double(v))
            lines.append(''.join(chunk).rstrip(' '))
    except Exception as e:
        bad = [(j, fields[j], str(e))]
        for k in range(j + 1, end_idx):
            v = fields[k]
            if wipe_fields and type(v) is str:
                v = v.strip() or None
            try:
                print_field_double(v)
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
