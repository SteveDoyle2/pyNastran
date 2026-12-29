"""Parses Nastran fields"""
import re
from typing import Optional, Any
from pyNastran.bdf.bdf_interface.bdf_card import BDFCard
from pyNastran.bdf.field_writer import print_card
from pyNastran.utils.numpy_utils import (
    integer_types, integer_float_types, float_types)


#^       - start of string
#[-+]?   - an optional (this is what ? means) minus or plus sign
#[0-9]+  - one or more digits (the plus means "one or more" and [0-9] is another way to say \d)
#$       - end of string
RE_INT = re.compile('^[-+]?[0-9]+$', flags=0)

# Translation table for D->E (Nastran uses 'D' as exponent marker)
_D_TO_E = str.maketrans('dD', 'eE')

# Precomputed canonical Nastran DOF component strings ('0' and all 63 non-empty sorted subsets of '123456')
_VALID_COMPONENTS = frozenset(
    ['0'] + [
        ''.join(c for j, c in enumerate('123456') if mask & (1 << j))
        for mask in range(1, 64)
    ]
)


def nastran_str_to_float(svalue: str) -> float:
    """Fast conversion of a Nastran field string to float.

    Handles standard floats, E-notation (1.0E+3), D-notation (1.0D+3),
    and implicit exponent notation (1.0+3, 1.0-3, 1+3, 1-3).
    """
    try:
        return float(svalue)
    except ValueError:
        pass
    idx = svalue.find('+', 1)
    if idx < 0:
        idx = svalue.find('-', 1)
    if idx > 0:
        ch = svalue[idx - 1]
        if ch == 'd' or ch == 'D':
            return float(svalue[:idx - 1] + 'E' + svalue[idx:])
        return float(svalue[:idx] + 'E' + svalue[idx:])
    if 'd' in svalue or 'D' in svalue:
        return float(svalue.translate(_D_TO_E))
    raise ValueError(f'could not convert string to float: {svalue!r}')


#[-+]?      - an optional (this is what ? means) minus or plus sign
# \.        - period
# [-|+?]    - required negative sign or optional plus sign
# [-|+]     - required negative sign or plus sign
# [[0-9]+]? - optional N integers
#
#  1.032
# +1.032
# -1.032
#RE_FLOAT = re.compile('^[-+]?[0-9]+ \. [[0-9]+]$', flags=0)

#  1.032E+02
# +1.032E-02
# -1.032e+2
#RE_FLOAT_E = re.compile('^[-+]?[0-9]+ .[[0-9]+] [e|E] [-|+?] [0-9]+$', flags=0)

#  1.032D+02
# +1.032D-02
# -1.032d+02
#RE_FLOAT_D = re.compile('^[-+]?[0-9]+ .[[0-9]+] [d|D] [-|+?] [0-9]+$', flags=0)
#%e, %E, %f, %g     [-+]?(\d+(\.\d*)?|\.\d+)([eE][-+]?\d+)?

#  1.032+2
# +1.032-2
# -1.032+2
#RE_FLOAT_SHORT = re.compile('^[-+]?[0-9]+ \. [[0-9]+]? [-+] [0-9]+$', flags=0)

def parse_components(card: BDFCard, ifield: int, fieldname: str) -> str:
    """
    Parameters
    ----------
    card : BDFCard()
        BDF card as a list
    ifield : int
        field number
    fieldname : str
        name of field

    Returns
    -------
    components : str
        a string of the dofs '0' or '123456' (not all are required)

    """
    # assert isinstance(card, BDFCard), type(card)
    # assert isinstance(ifield, int), type(ifield)
    # assert isinstance(fieldname, str), type(fieldname)
    try:
        svalue = card.card[ifield]
    except IndexError:
        svalue = None
    except AttributeError:
        svalue = card.field(ifield)
    if isinstance(svalue, str):
        if svalue in _VALID_COMPONENTS:
            return svalue
        if svalue == '':
            svalue = None
    if isinstance(svalue, integer_types):
        pass
    elif svalue is None or '.' in svalue:
        dtype = _get_dtype(svalue)
        msg = ('%s = %r (field #%s) on card must be an integer (not %s).\n'
               'card=%s' % (fieldname, svalue, ifield, dtype, card))
        raise SyntaxError(msg)

    try:
        value = int(svalue)
    except ValueError:
        dtype = _get_dtype(svalue)
        msg = ('%s = %r (field #%s) on card must be an integer (not %s).\n'
               'card=%s' % (fieldname, svalue, ifield, dtype, card))
        raise SyntaxError(msg)
    if value > 0 and isinstance(svalue, str):
        if '0' in svalue:
            value2 = str(svalue).replace('0', '')
            msg = ('%s = %r (field #%s) on card must contain 0 or %s (not both).\n'
                   'card=%s' % (fieldname, svalue, ifield, value2, card))
            raise SyntaxError(msg)
    svalue2 = str(value)
    svalue3 = ''.join(sorted(svalue2))
    for i, component in enumerate(svalue3):
        if component not in '0123456':
            msg = ('%s = %r (field #%s) on card contains an invalid component %r.\n'
                   'card=%s' % (fieldname, svalue, ifield, component, card))
            raise SyntaxError(msg)
        if component in svalue3[i + 1:]:
            msg = ('%s = %r (field #%s) on card must not contain duplicate entries.\n'
                   'card=%s' % (fieldname, svalue, ifield, card))
            raise SyntaxError(msg)
    return svalue3


def parse_components_or_blank(card: BDFCard,
                              ifield: int, fieldname: str,
                              default: str='0') -> str:
    """
    Parameters
    ----------
    card : BDFCard()
        BDF card as a list
    ifield : int
        field number
    fieldname : str
        name of field

    Returns
    -------
    components : str
        a string of the dofs '0' or '123456' (not all are required)

    """
    # assert isinstance(card, BDFCard), type(card)
    # assert isinstance(ifield, int), type(ifield)
    # assert isinstance(fieldname, str), type(fieldname)
    try:
        fields_ = card.card
        if ifield >= len(fields_):
            return default
        svalue = fields_[ifield]
    except IndexError:
        return default
    except AttributeError:
        svalue = card.field(ifield)
    if svalue is None:
        return default
    if isinstance(svalue, str):
        if svalue in _VALID_COMPONENTS:
            return svalue
        if not svalue:
            return default
    if isinstance(svalue, integer_types):
        pass
    elif isinstance(svalue, float_types):
        dtype = _get_dtype(svalue)
        raise SyntaxError('%s = %r (field #%s) on card must be an integer (not %s).\n'
                          'card=%s' % (fieldname, svalue, ifield, dtype, card))
    elif '.' in svalue:
        dtype = _get_dtype(svalue)
        msg = ('%s = %r (field #%s) on card must be an integer or blank (not %s).\n'
               'card=%s' % (fieldname, svalue, ifield, dtype, card))
        raise SyntaxError(msg)

    try:
        value = int(svalue)
    except ValueError:
        dtype = _get_dtype(svalue)
        msg = ('%s = %r (field #%s) on card must be an integer or blank (not %s).\n'
               'card=%s' % (fieldname, svalue, ifield, dtype, card))
        raise SyntaxError(msg)
    if value > 0 and isinstance(svalue, str):
        if '0' in svalue:
            value2 = str(svalue).replace('0', '')
            msg = ('%s = %r (field #%s) on card must contain 0 or %s (not both).\n'
                   'card=%s' % (fieldname, svalue, ifield, value2, card))
            raise SyntaxError(msg)
    svalue2 = str(value)
    svalue3 = ''.join(sorted(svalue2))
    for i, component in enumerate(svalue3):
        if component not in '0123456':
            msg = ('%s = %r (field #%s) on card contains an invalid component %r.\n'
                   'card=%s' % (fieldname, svalue, ifield, component, card))
            raise SyntaxError(msg)
        if component in svalue3[i + 1:]:
            msg = ('%s = %r (field #%s) on card must not contain duplicate entries.\n'
                   'card=%s' % (fieldname, svalue, ifield, card))
            raise SyntaxError(msg)
    return svalue3


def components_or_blank(card: BDFCard,
                        ifield: int,
                        fieldname: str,
                        default: Optional[str]=None) -> Optional[str]:
    """
    Parameters
    ----------
    card : BDFCard()
        BDF card as a list
    ifield : int
        field number
    fieldname : str
        name of field
    default : str, None
        the default value for the field (default=None)

    Returns
    -------
    components : str
        a string of the dofs '0' or '123456' (not all are required)

    """
    #assert isinstance(card, BDFCard), type(card)
    # assert isinstance(ifield, int), type(ifield)
    # assert isinstance(fieldname, str), type(fieldname)
    #if default is not None:
        #assert isinstance(default, str), f'component default={default!r} and must be a string'
    try:
        fields_ = card.card
        if ifield >= len(fields_):
            return default
        svalue = fields_[ifield]
    except IndexError:
        return default
    except AttributeError:
        svalue = card.field(ifield)
    if svalue is None:
        return default
    if isinstance(svalue, str):
        if svalue in _VALID_COMPONENTS:
            return svalue
        svalue = svalue.strip()
        if not svalue:
            return default
        if svalue in _VALID_COMPONENTS:
            return svalue
        return parse_components(card, ifield, fieldname)
    if isinstance(svalue, integer_types):
        return parse_components(card, ifield, fieldname)
    svalue = svalue.strip()
    if svalue:
        return parse_components(card, ifield, fieldname)
    return default


def blank(card: BDFCard, ifield: int, fieldname: str, default=None) -> None:
    """
    Parameters
    ----------
    card : BDFCard()
        BDF card as a list
    ifield : int
        field number
    fieldname : str
        name of field
    default : None
        the default value for the field (default=None)

    """
    # assert isinstance(card, BDFCard), type(card)
    # assert isinstance(ifield, int), type(ifield)
    # assert isinstance(fieldname, str), type(fieldname)
    try:
        fields_ = card.card
        if ifield >= len(fields_):
            return default
        svalue = fields_[ifield]
    except IndexError:
        return default
    except AttributeError:
        svalue = card.field(ifield)
    if svalue is None:
        return default

    if isinstance(svalue, str):
        if not svalue or not svalue.strip():
            return default
        svalue = svalue.strip()
    dtype = _get_dtype(svalue)
    raise SyntaxError('%s = %r (field #%s) on card must be blank (not %s).\n'
                      'card=%s' % (fieldname, svalue, ifield, dtype, card))

#def field(card: BDFCard, ifield: int, fieldname: str) -> Optional[int | float | str]:
    #"""
    #Parameters
    #----------
    #card : BDFCard()
        #BDF card as a list
    #ifield : int
        #field number
    #fieldname : str
        #name of field

    #Returns
    #-------
    #value : int, float, str, None
        #the field value
    #"""
    #assert isinstance(card, BDFCard), type(card)
    #assert isinstance(ifield, int), type(ifield)
    #assert isinstance(fieldname, str), type(fieldname)
    #return integer_double_string_or_blank(card, ifield, fieldname, default=None)


def integer_double_string_or_blank(card: BDFCard, ifield: int, fieldname: str,
                                   default=None) -> Optional[int | float | str]:
    """
    Parameters
    ----------
    card : BDFCard()
        BDF card as a list
    ifield : int
        field number
    fieldname : str
        name of field
    default : int, float, str, None (default=None)
        the default value for the field

    Returns
    -------
    value : int, float, str, None
        the field value

    """
    try:
        fields_ = card.card
        if ifield >= len(fields_):
            return default
        svalue = fields_[ifield]
    except IndexError:
        return default
    except AttributeError:
        svalue = card.field(ifield)

    if svalue is None:
        return default
    if isinstance(svalue, str):
        if not svalue:
            return default
        svalue = svalue.strip()
        if not svalue:
            return default
        if '.' in svalue:
            try:
                return float(svalue)
            except ValueError:
                try:
                    return nastran_str_to_float(svalue)
                except ValueError:
                    return interpret_value(card[ifield], card)
        c0 = svalue[0]
        if c0.isdigit() or c0 == '-' or c0 == '+':
            try:
                return int(svalue)
            except ValueError:
                pass
            if svalue.find('-', 1) > 0 or svalue.find('+', 1) > 0:
                try:
                    return double_from_str(svalue)
                except SyntaxError:
                    return interpret_value(card[ifield], card)
        elif svalue.find('-', 1) > 0 or svalue.find('+', 1) > 0:
            try:
                return double_from_str(svalue)
            except SyntaxError:
                return interpret_value(card[ifield], card)
        if ' ' in svalue:
            raise SyntaxError('%s = %r (field #%s) on card must be an integer, float or string '
                              '(without a blank space).\n'
                              'card=%s' % (fieldname, svalue.upper(), ifield, card))
        return svalue.upper()
    if isinstance(svalue, integer_float_types):
        return svalue
    return default

#def assert_int_bounded_range(card, ifield, fieldname, lower=None, upper=None):


def fields(func, card: BDFCard,
           fieldname: str,
           i: int, j=None) -> list[Any]:
    """
    .. todo:: improve fieldname
    """
    # assert isinstance(card, BDFCard), type(card)
    # assert isinstance(fieldname, str), type(fieldname)
    function_values = []
    if j is None:
        j = len(card)
    for ii in range(i, j):
        function_values.append(func(card, ii, fieldname + str(ii)))
    return function_values


def modal_components(card: BDFCard, ifield: int, fieldname: str) -> int:
    """
    Gets the modal components (allows a -1 value); used by TIC

    Parameters
    ----------
    card : BDFCard()
        BDF card as a list
    ifield : int
        field number
    fieldname : str
        name of field

    """
    value = integer(card, ifield, fieldname)
    if not (-1 <= value <= 6):
        raise SyntaxError('%s=%s (field #%s) on card must be an integer '
                          '(-1 <= val <= 6).\n'
                          'card=%s' % (fieldname, value, ifield, card))
    return value


def modal_components_or_blank(card: BDFCard, ifield: int, fieldname: str,
                              default: int) -> int:
    """
    Gets the modal components (allows a -1 value); used by TIC

    Parameters
    ----------
    card : BDFCard()
        BDF card as a list
    ifield : int
        field number
    fieldname : str
        name of field

    """
    value = integer_or_blank(card, ifield, fieldname, default=default)
    if not (-1 <= value <= 6):
        raise SyntaxError('%s=%s (field #%s) on card must be an integer '
                          '(-1 <= val <= 6).\n'
                          'card=%s' % (fieldname, value, ifield, card))
    return value


def integer(card: BDFCard, ifield: int, fieldname: str) -> int:
    """
    Casts a value to an integer

    Parameters
    ----------
    card : BDFCard()
        BDF card as a list
    ifield : int
        field number
    fieldname : str
        name of field

    """
    try:
        svalue = card.card[ifield]
        if type(svalue) is str:
            return int(svalue)
    except IndexError:
        svalue = None
    except ValueError:
        pass
    except AttributeError:
        svalue = card.field(ifield)
        if type(svalue) is str:
            try:
                return int(svalue)
            except ValueError:
                pass

    if isinstance(svalue, integer_types):
        return svalue
    if svalue == '':
        svalue = None
    dtype = _get_dtype(svalue)
    raise SyntaxError('%s = %r (field #%s) on card must be an integer (not %s).\n'
                      'card=%s' % (fieldname, svalue, ifield, dtype, card))


def integer_or_blank(card: BDFCard, ifield: int, fieldname: str,
                     default: Optional[int]=None) -> int:
    """
    Casts a value to an integer

    Parameters
    ----------
    card : BDFCard()
        BDF card as a list
    ifield : int
        field number
    fieldname : str
        name of field
    default : int, None
        the default value for the field (default=None)

    """
    try:
        if ifield >= card.nfields:
            return default
        svalue = card.card[ifield]
    except IndexError:
        return default
    except AttributeError:
        svalue = card.field(ifield)

    if svalue is None or svalue == '':
        return default
    if type(svalue) is str:
        try:
            return int(svalue)
        except ValueError:
            svalue = svalue.strip()
            if not svalue:
                return default
            dtype = _get_dtype(svalue)
            raise SyntaxError('%s = %r (field #%s) on card must be an integer or blank (not %s).\n'
                              'card=%s' % (fieldname, svalue, ifield, dtype, card))
    if isinstance(svalue, integer_types):
        return svalue
    dtype = _get_dtype(svalue)
    raise SyntaxError('%s = %r (field #%s) on card must be an integer (not %s).\n'
                      'card=%s' % (fieldname, svalue, ifield, dtype, card))


def _raise_type_error() -> int:
    raise TypeError


def integers(card: BDFCard, ifield_start: int, ifield_end: int,
             fieldname: str | tuple[str, ...],
             istart_name: int=1) -> list[int]:
    """
    Casts consecutive fields ``card[ifield_start:ifield_end]`` to a list of integers.

    Parameters
    ----------
    card : BDFCard
        BDF card as a list
    ifield_start : int
        starting field index (inclusive)
    ifield_end : int
        ending field index (exclusive)
    fieldname : str | tuple[str, ...]
        field name, '%d' format string (e.g., 'nid%d' -> 'nid1', 'nid2', ...), or
        a sequence of explicit field names used on failure
    istart_name : int; default=1
        starting counter value for '%d' formatting on failure

    """
    if type(card) is BDFCard and ifield_end <= card.nfields:
        fields = card.card
        try:
            return [
                int(s) if type(s) is str else _raise_type_error()
                for s in fields[ifield_start:ifield_end]
            ]
        except (ValueError, TypeError):
            pass
    is_str = isinstance(fieldname, str)
    has_fmt = is_str and '%' in fieldname
    out_vals: list[int] = []
    errors: list[str] = []
    for i in range(ifield_start, ifield_end):
        if not is_str:
            name = fieldname[i - ifield_start]
        elif has_fmt:
            name = fieldname % (istart_name + i - ifield_start)
        else:
            name = fieldname
        try:
            out_vals.append(integer(card, i, name))
        except SyntaxError as exc:
            errors.append(str(exc))
    if errors:
        raise SyntaxError('\n'.join(errors))
    return out_vals


def integers_or_blank(card: BDFCard, ifield_start: int, ifield_end: int,
                      fieldname: str | tuple[str, ...],
                      default: Optional[int]=None,
                      istart_name: int=1) -> list[Optional[int]]:
    """
    Casts consecutive fields ``card[ifield_start:ifield_end]`` to a list of ints or ``default``.

    Parameters
    ----------
    card : BDFCard
        BDF card as a list
    ifield_start : int
        starting field index (inclusive)
    ifield_end : int
        ending field index (exclusive)
    fieldname : str | tuple[str, ...]
        field name, '%d' format string (e.g., 'nid%d' -> 'nid1', 'nid2', ...), or
        a sequence of explicit field names used on failure
    default : int | None; default=None
        default value for blank fields
    istart_name : int; default=1
        starting counter value for '%d' formatting on failure

    """
    if type(card) is BDFCard:
        fields = card.card
        nfields = card.nfields
        if ifield_start >= nfields:
            return [default] * (ifield_end - ifield_start)
        stop = ifield_end if ifield_end <= nfields else nfields
        try:
            out: list[Optional[int]] = [
                default if (s is None or s == '') else (int(s) if type(s) is str else _raise_type_error())
                for s in fields[ifield_start:stop]
            ]
            if stop < ifield_end:
                out.extend([default] * (ifield_end - stop))
            return out
        except (ValueError, TypeError):
            pass
    is_str = isinstance(fieldname, str)
    has_fmt = is_str and '%' in fieldname
    out_vals: list[Optional[int]] = []
    errors: list[str] = []
    for i in range(ifield_start, ifield_end):
        if not is_str:
            name = fieldname[i - ifield_start]
        elif has_fmt:
            name = fieldname % (istart_name + i - ifield_start)
        else:
            name = fieldname
        try:
            out_vals.append(integer_or_blank(card, i, name, default=default))
        except SyntaxError as exc:
            errors.append(str(exc))
    if errors:
        raise SyntaxError('\n'.join(errors))
    return out_vals


def _double_error(card: BDFCard, ifield: int, fieldname: str,
                  svalue: Any, end: str) -> None:
    if svalue == '':
        svalue = None
    dtype = _get_dtype(svalue)
    raise SyntaxError(
        f'{fieldname} = {svalue!r} (field #{ifield:d}) on card must be a float (not {dtype}).{end}\n'
        'card=%s\n%s' % (card, print_card(card)))


def _double_fallback(svalue: str, card: BDFCard, ifield: int,
                     fieldname: str, end: str) -> float:
    """Fallback parser for Nastran short-form ('1.0+3', '-9.31-4') and D-notation ('1.0D+3')."""
    idx = svalue.find('+', 1)
    if idx < 0:
        idx = svalue.find('-', 1)
    if idx > 0:
        ch = svalue[idx - 1]
        try:
            if ch == 'd' or ch == 'D':
                return float(svalue[:idx - 1] + 'E' + svalue[idx:])
            return float(svalue[:idx] + 'E' + svalue[idx:])
        except ValueError:
            pass
    elif 'D' in svalue or 'd' in svalue:
        try:
            return float(svalue.translate(_D_TO_E))
        except ValueError:
            pass
    _double_error(card, ifield, fieldname, svalue, end)


def _double_nodot(svalue: str, card: BDFCard, ifield: int,
                  fieldname: str, end: str) -> float:
    """Parser for Nastran float strings without a decimal point ('1-9', '1E3', '1D3')."""
    if svalue:
        idx = svalue.find('+', 1)
        if idx < 0:
            idx = svalue.find('-', 1)
        if idx > 0:
            ch = svalue[idx - 1]
            try:
                if ch == 'e' or ch == 'E':
                    return float(svalue)
                if ch == 'd' or ch == 'D':
                    return float(svalue[:idx - 1] + 'E' + svalue[idx:])
                return float(svalue[:idx] + 'E' + svalue[idx:])
            except ValueError:
                pass
        elif not svalue.lstrip('+-').isdigit():
            try:
                if 'd' in svalue or 'D' in svalue:
                    return float(svalue.translate(_D_TO_E))
                return float(svalue)
            except ValueError:
                pass
    _double_error(card, ifield, fieldname, svalue, end)


def double(card: BDFCard, ifield: int, fieldname: str,
           end: str='') -> float:
    """
    Casts a value to a double

    Parameters
    ----------
    card : BDFCard()
        BDF card as a list
    ifield : int
        field number
    fieldname : str
        name of field

    Returns
    -------
    value : float
        the value from the desired field

    """
    try:
        svalue = card.card[ifield]
    except IndexError:
        svalue = None
    except AttributeError:
        svalue = card.field(ifield)

    if isinstance(svalue, str):
        if '.' in svalue:
            try:
                return float(svalue)
            except ValueError:
                return _double_fallback(svalue, card, ifield, fieldname, end)
        return _double_nodot(svalue, card, ifield, fieldname, end)

    if isinstance(svalue, float_types):
        return svalue
    _double_error(card, ifield, fieldname, svalue, end)


def doubles(card: BDFCard, ifield_start: int, ifield_end: int,
            fieldname: str | tuple[str, ...],
            istart_name: int=1) -> list[float]:
    """
    Casts consecutive fields ``card[ifield_start:ifield_end]`` to a list of floats.

    Parameters
    ----------
    card : BDFCard
        BDF card as a list
    ifield_start : int
        starting field index (inclusive)
    ifield_end : int
        ending field index (exclusive)
    fieldname : str | tuple[str, ...]
        field name, '%d' format string (e.g., 'f%d' -> 'f1', 'f2', ...), or
        a sequence of explicit field names used on failure
    istart_name : int; default=1
        starting counter value for '%d' formatting on failure

    """
    if type(card) is BDFCard and ifield_end <= card.nfields:
        fields = card.card
        try:
            return [
                float(s) if (type(s) is str and '.' in s) else _raise_type_error()
                for s in fields[ifield_start:ifield_end]
            ]
        except (ValueError, TypeError):
            pass
    is_str = isinstance(fieldname, str)
    has_fmt = is_str and '%' in fieldname
    out_vals: list[float] = []
    errors: list[str] = []
    for i in range(ifield_start, ifield_end):
        if not is_str:
            name = fieldname[i - ifield_start]
        elif has_fmt:
            name = fieldname % (istart_name + i - ifield_start)
        else:
            name = fieldname
        try:
            out_vals.append(double(card, i, name))
        except SyntaxError as exc:
            errors.append(str(exc))
    if errors:
        raise SyntaxError('\n'.join(errors))
    return out_vals


def double_from_str(svalue: str) -> float:
    """
    Casts a value to a double

    Parameters
    ----------
    svalue : str
        field

    Returns
    -------
    value : float
        the value from the desired field

    """
    if '.' in svalue:
        try:
            return float(svalue)
        except ValueError:
            try:
                return nastran_str_to_float(svalue)
            except (ValueError, TypeError):
                pass
    elif svalue:
        idx = svalue.find('+', 1)
        if idx < 0:
            idx = svalue.find('-', 1)
        if idx > 0:
            ch = svalue[idx - 1]
            try:
                if ch == 'e' or ch == 'E':
                    return float(svalue)
                if ch == 'd' or ch == 'D':
                    return float(svalue[:idx - 1] + 'E' + svalue[idx:])
                return float(svalue[:idx] + 'E' + svalue[idx:])
            except ValueError:
                pass
        elif not svalue.lstrip('+-').isdigit():
            try:
                if 'd' in svalue or 'D' in svalue:
                    return float(svalue.translate(_D_TO_E))
                return float(svalue)
            except (ValueError, TypeError):
                pass
    dtype = _get_dtype(svalue)
    raise SyntaxError(f'field = {svalue} on card must be a float (not {dtype}).')


def double_or_blank(card: BDFCard, ifield: int, fieldname: str,
                    default: Optional[float]=None,
                    end: str='') -> float:
    """
    Casts a value to a double/blank

    Parameters
    ----------
    card : BDFCard()
        BDF card as a list
    ifield : int
        field number
    fieldname : str
        name of field
    default : double, None
        the default value for the field (default=None)

    """
    try:
        if ifield >= card.nfields:
            return default
        svalue = card.card[ifield]
    except IndexError:
        return default
    except AttributeError:
        svalue = card.field(ifield)

    if svalue is None or svalue == '':
        return default
    if type(svalue) is str:
        if '.' in svalue:
            try:
                return float(svalue)
            except ValueError:
                svalue = svalue.strip()
                if svalue == '.':
                    return 0.
                try:
                    return nastran_str_to_float(svalue)
                except ValueError:
                    dtype = _get_dtype(svalue)
                    raise SyntaxError('%s = %r (field #%s) on card must be a float or blank (not %s).\n'
                                      'card=%s' % (fieldname, svalue, ifield, dtype, card))
        svalue = svalue.strip()
        if not svalue:
            return default
        idx = svalue.find('+', 1)
        if idx < 0:
            idx = svalue.find('-', 1)
        if idx > 0:
            ch = svalue[idx - 1]
            try:
                if ch == 'e' or ch == 'E':
                    return float(svalue)
                if ch == 'd' or ch == 'D':
                    return float(svalue[:idx - 1] + 'E' + svalue[idx:])
                return float(svalue[:idx] + 'E' + svalue[idx:])
            except ValueError:
                pass
        elif not svalue.lstrip('+-').isdigit():
            try:
                if 'd' in svalue or 'D' in svalue:
                    return float(svalue.translate(_D_TO_E))
                return float(svalue)
            except ValueError:
                pass
        dtype = _get_dtype(svalue)
        raise SyntaxError('%s = %r (field #%s) on card must be a float or blank (not %s).\n'
                          'card=%s%s' % (fieldname, svalue, ifield, dtype, card, end))
    if isinstance(svalue, float_types):
        return svalue
    dtype = _get_dtype(svalue)
    raise SyntaxError('%s = %r (field #%s) on card must be a float or blank (not %s).\n'
                      'card=%s%s' % (fieldname, svalue, ifield, dtype, card, end))


def doubles_or_blank(card: BDFCard, ifield_start: int, ifield_end: int,
                     fieldname: str | tuple[str, ...],
                     default: Optional[float]=None,
                     istart_name: int=1) -> list[Optional[float]]:
    """
    Casts consecutive fields ``card[ifield_start:ifield_end]`` to a list of floats or ``default``.

    Parameters
    ----------
    card : BDFCard
        BDF card as a list
    ifield_start : int
        starting field index (inclusive)
    ifield_end : int
        ending field index (exclusive)
    fieldname : str | tuple[str, ...]
        field name, '%d' format string (e.g., 'x%d' -> 'x1', 'x2', 'x3'), or
        a sequence of explicit field names used on failure
    default : float | None; default=None
        default value for blank fields
    istart_name : int; default=1
        starting counter value for '%d' formatting on failure

    """
    if type(card) is BDFCard:
        fields = card.card
        nfields = card.nfields
        if ifield_start >= nfields:
            return [default] * (ifield_end - ifield_start)
        stop = ifield_end if ifield_end <= nfields else nfields
        try:
            out: list[Optional[float]] = [
                default if (s is None or s == '') else (
                    float(s) if (type(s) is str and '.' in s) else _raise_type_error()
                )
                for s in fields[ifield_start:stop]
            ]
            if stop < ifield_end:
                out.extend([default] * (ifield_end - stop))
            return out
        except (ValueError, TypeError):
            pass
    is_str = isinstance(fieldname, str)
    has_fmt = is_str and '%' in fieldname
    out_vals: list[Optional[float]] = []
    errors: list[str] = []
    for i in range(ifield_start, ifield_end):
        if not is_str:
            name = fieldname[i - ifield_start]
        elif has_fmt:
            name = fieldname % (istart_name + i - ifield_start)
        else:
            name = fieldname
        try:
            out_vals.append(double_or_blank(card, i, name, default=default))
        except SyntaxError as exc:
            errors.append(str(exc))
    if errors:
        raise SyntaxError('\n'.join(errors))
    return out_vals


def double_or_string(card: BDFCard, ifield: int, fieldname: str,
                     end: str='') -> float | str:
    """
    Casts a value to a double/string

    Parameters
    ----------
    card : BDFCard()
        BDF card as a list
    ifield : int
        field number
    fieldname : str
        name of field

    """
    try:
        svalue = card.card[ifield]
    except IndexError:
        svalue = None
    except AttributeError:
        svalue = card.field(ifield)

    if isinstance(svalue, str):
        svalue = svalue.strip()
        if not svalue:
            svalue = None
        elif '.' in svalue:
            try:
                return float(svalue)
            except ValueError:
                try:
                    return nastran_str_to_float(svalue)
                except ValueError:
                    dtype = _get_dtype(svalue)
                    raise SyntaxError('%s = %r (field #%s) on card must be an float or string (not %s).\n'
                                      'card=%s%s' % (fieldname, svalue.upper(), ifield, dtype, card, end))
        elif svalue.find('-', 1) > 0 or svalue.find('+', 1) > 0:
            try:
                return double_from_str(svalue)
            except Exception:
                dtype = _get_dtype(svalue)
                raise SyntaxError('%s = %r (field #%s) on card must be an float or string (not %s).\n'
                                  'card=%s%s' % (fieldname, svalue.upper(), ifield, dtype, card, end))
        elif not svalue.isdigit():
            if ' ' in svalue or svalue[0].isdigit() or svalue[0] == '+' or svalue[0] == '-':
                dtype = _get_dtype(svalue)
                raise SyntaxError('%s = %r (field #%s) on card must be an float or '
                                  'string (without a blank space; not %s).\n'
                                  'card=%s%s' % (fieldname, svalue.upper(), ifield, dtype, card, end))
            return svalue.upper()
    elif isinstance(svalue, float_types):
        return svalue
    dtype = _get_dtype(svalue)
    raise SyntaxError('%s = %r (field #%s) on card must be an float or string (not %s).\n'
                      'card=%s%s' % (fieldname, svalue, ifield, dtype, card, end))


def double_string_or_blank(card: BDFCard, ifield: int, fieldname: str, default=None):
    """
    Casts a value to a double/string/blank

    Parameters
    ----------
    card : BDFCard()
        BDF card as a list
    ifield : int
        field number
    fieldname : str
        name of field
    default : double, None
        the default value for the field (default=None)

    Returns
    -------
    value : float / str / None
        the typed value

    :raises SyntaxError: if there is an invalid type

    """
    try:
        fields_ = card.card
        if ifield >= len(fields_):
            return default
        svalue = fields_[ifield]
    except IndexError:
        return default
    except AttributeError:
        svalue = card.field(ifield)

    if svalue is None:
        return default
    if isinstance(svalue, str):
        if not svalue:
            return default
        svalue = svalue.strip()
        if not svalue:
            return default
        if '.' in svalue:
            try:
                return float(svalue)
            except ValueError:
                try:
                    return nastran_str_to_float(svalue)
                except ValueError:
                    dtype = _get_dtype(svalue)
                    raise SyntaxError('%s = %r (field #%s) on card must be a float, string '
                                      'or blank (not %s).\n'
                                      'card=%s' % (fieldname, svalue.upper(), ifield, dtype, card))
        if svalue.find('-', 1) > 0 or svalue.find('+', 1) > 0:
            try:
                return double_from_str(svalue)
            except Exception:
                dtype = _get_dtype(svalue)
                raise SyntaxError('%s = %r (field #%s) on card must be a float, string '
                                  'or blank (not %s).\n'
                                  'card=%s' % (fieldname, svalue.upper(), ifield, dtype, card))
        if svalue.isdigit():  # 1, not +1, or -1
            dtype = _get_dtype(svalue)
            raise SyntaxError('%s = %r (field #%s) on card must be a float, string or blank (not %s).\n'
                              'card=%s' % (fieldname, svalue, ifield, dtype, card))
        if ' ' in svalue:
            dtype = _get_dtype(svalue)
            raise SyntaxError('%s = %r (field #%s) on card must be an float, '
                              'string (without a blank space) or blank (not %s).\n'
                              'card=%s' % (fieldname, svalue.upper(), ifield, dtype, card))
        return svalue.upper()
    if isinstance(svalue, float_types):
        return svalue
    dtype = _get_dtype(svalue)
    msg = ('%s = %r (field #%s) on card must be an float, string, or blank (not %s).\n'
           'card=%s' % (fieldname, svalue, ifield, dtype, card))
    raise SyntaxError(msg)


def integer_or_double(card: BDFCard, ifield: int, fieldname: str) -> int | float:
    """
    Casts a value to an integer/double

    Parameters
    ----------
    card : BDFCard()
        BDF card as a list
    ifield : int
        field number
    fieldname : str
        name of field

    Returns
    -------
    value : int/float
        the value with the proper type

    :raises SyntaxError: if there's an invalid type

    """
    try:
        svalue = card.card[ifield]
    except IndexError:
        svalue = None
    except AttributeError:
        svalue = card.field(ifield)

    if isinstance(svalue, str):
        if '.' in svalue:
            try:
                return float(svalue)
            except ValueError:
                return _double_fallback(svalue, card, ifield, fieldname, '')
        try:
            return int(svalue)
        except ValueError:
            if svalue.find('-', 1) > 0 or svalue.find('+', 1) > 0:
                return _double_nodot(svalue, card, ifield, fieldname, '')
            if svalue:
                value = interpret_value(svalue, card)
                if isinstance(value, (int, float)):
                    return value
            else:
                svalue = None
        dtype = _get_dtype(svalue)
        raise SyntaxError('%s = %r (field #%s) on card must be an integer or a '
                          'float (not %s).\n'
                          'card=%s' % (fieldname, svalue, ifield, dtype, card))
    if isinstance(svalue, integer_float_types):
        return svalue
    dtype = _get_dtype(svalue)
    raise SyntaxError('%s = %r (field #%s) on card must be an integer or float (not %s).\n'
                      'card=%s' % (fieldname, svalue, ifield, dtype, card))


def integer_double_or_blank(card: BDFCard, ifield: int, fieldname: str, default=None):
    """
    Casts a value to an integer/double/blank

    Parameters
    ----------
    card : BDFCard()
        BDF card as a list
    ifield : int
        field number
    fieldname : str
        name of field
    default : int / float / None
        the default value for the field (default=None)

    """
    try:
        fields_ = card.card
        if ifield >= len(fields_):
            return default
        svalue = fields_[ifield]
    except IndexError:
        return default
    except AttributeError:
        svalue = card.field(ifield)

    if svalue is None:
        return default
    if isinstance(svalue, str):
        if not svalue:
            return default
        if '.' in svalue:
            try:
                return float(svalue)
            except ValueError:
                try:
                    return nastran_str_to_float(svalue.strip())
                except ValueError:
                    pass
        else:
            try:
                return int(svalue)
            except ValueError:
                svalue = svalue.strip()
                if not svalue:
                    return default
                if svalue.find('-', 1) > 0 or svalue.find('+', 1) > 0:
                    try:
                        return double_from_str(svalue)
                    except SyntaxError:
                        pass
                else:
                    try:
                        value = interpret_value(svalue, card)
                        if isinstance(value, (int, float)):
                            return value
                    except Exception:
                        pass
        dtype = _get_dtype(svalue)
        raise SyntaxError('%s = %r (field #%s) on card must be an integer, float, or '
                          'blank (not %s).\n'
                          'card=%s' % (fieldname, svalue, ifield, dtype, card))
    if isinstance(svalue, integer_float_types):
        return svalue
    dtype = _get_dtype(svalue)
    raise SyntaxError('%s = %r (field #%s) on card must be an integer, float, or '
                      'blank (not %s).\n'
                      'card=%s' % (fieldname, svalue, ifield, dtype, card))


def integer_or_string(card: BDFCard, ifield: int, fieldname: str) -> int | str:
    """
    Casts a value to an integer/string

    Parameters
    ----------
    card : BDFCard()
        BDF card as a list
    ifield : int
        field number
    fieldname : str
        name of field
    default : int / str
        the default value for the field (default=None)

    """
    try:
        svalue = card.card[ifield]
    except IndexError:
        svalue = None
    except AttributeError:
        svalue = card.field(ifield)

    if isinstance(svalue, str):
        svalue = svalue.strip()
        if not svalue:
            dtype = _get_dtype(None)
            raise SyntaxError('%s = %r (field #%s) on card must be an integer or string (not %s).\n'
                              'card=%s' % (fieldname, None, ifield, dtype, card))
        c0 = svalue[0]
        if c0.isdigit() or c0 == '-' or c0 == '+':
            try:
                return int(svalue)
            except ValueError:
                pass
            if c0.isdigit():
                dtype = _get_dtype(svalue)
                raise SyntaxError('%s = %r (field #%s) on card must be an integer or string (not %s; '
                                  'strings must start with a character).\n'
                                  'card=%s' % (fieldname, svalue, ifield, dtype, card))
        if ' ' in svalue:
            raise SyntaxError('%s = %r (field #%s) on card must be an integer or string '
                              '(without a blank space).\n'
                              'card=%s' % (fieldname, svalue, ifield, card))
        if c0 in '.+-' or svalue.lower() in ('inf', 'nan', 'infinity'):
            try:
                value = double_from_str(svalue)
            except SyntaxError:
                return svalue.upper()
            if isinstance(value, float_types):
                dtype = _get_dtype(svalue)
                raise SyntaxError('%s = %r (field #%s) on card must be an integer or string (not %s).\n'
                                  'card=%s' % (fieldname, svalue, ifield, dtype, card))
            raise RuntimeError(f'unhandled integer_or_string; value={svalue}')
        return svalue.upper()
    if isinstance(svalue, integer_types):
        return svalue
    dtype = _get_dtype(svalue)
    raise SyntaxError('%s = %r (field #%s) on card must be an integer or string (not %s).\n'
                      'card=%s' % (fieldname, svalue, ifield, dtype, card))


_INT_OR_STR_FAST_KEYWORDS = frozenset(('THRU', 'BY', 'EXCEPT', 'ALL'))


def integers_or_strings(card: BDFCard, ifield_start: int, ifield_end: int,
                        fieldname: str | tuple[str, ...],
                        istart_name: int=1) -> list[int | str]:
    """
    Casts consecutive fields ``card[ifield_start:ifield_end]`` to a list of ints or strings.

    Parameters
    ----------
    card : BDFCard
        BDF card as a list
    ifield_start : int
        starting field index (inclusive)
    ifield_end : int
        ending field index (exclusive)
    fieldname : str | tuple[str, ...]
        field name, '%d' format string (e.g., 'id%d' -> 'id1', 'id2', ...), or
        a sequence of explicit field names used on failure
    istart_name : int; default=1
        starting counter value for '%d' formatting on failure

    """
    if type(card) is BDFCard and ifield_end <= card.nfields:
        fields = card.card
        try:
            return [
                (s if s in _INT_OR_STR_FAST_KEYWORDS else int(s))
                if type(s) is str else _raise_type_error()
                for s in fields[ifield_start:ifield_end]
            ]
        except (ValueError, TypeError):
            pass
    is_str = isinstance(fieldname, str)
    has_fmt = is_str and '%' in fieldname
    out_vals: list[int | str] = []
    errors: list[str] = []
    for i in range(ifield_start, ifield_end):
        if not is_str:
            name = fieldname[i - ifield_start]
        elif has_fmt:
            name = fieldname % (istart_name + i - ifield_start)
        else:
            name = fieldname
        try:
            out_vals.append(integer_or_string(card, i, name))
        except SyntaxError as exc:
            errors.append(str(exc))
    if errors:
        raise SyntaxError('\n'.join(errors))
    return out_vals


def integer_string_or_blank(card: BDFCard, ifield: int, fieldname: str, default=None):
    """
    Casts a value to an integer/string/blank

    Parameters
    ----------
    card : BDFCard()
        BDF card as a list
    ifield : int
        field number
    fieldname : str
        name of field
    default : int, str, None
        the default value for the field (default=None)

    """
    try:
        fields_ = card.card
        if ifield >= len(fields_):
            return default
        svalue = fields_[ifield]
    except IndexError:
        return default
    except AttributeError:
        svalue = card.field(ifield)

    if svalue is None:
        return default
    if isinstance(svalue, str):
        if not svalue:
            return default
        svalue = svalue.strip()
        if not svalue:
            return default
        c0 = svalue[0]
        if c0.isdigit() or c0 == '-' or c0 == '+':
            try:
                return int(svalue)
            except ValueError:
                pass
            if c0.isdigit():
                dtype = _get_dtype(svalue)
                raise SyntaxError('%s = %r (field #%s) on card must be an integer, '
                                  'string (without a blank space), or blank (not %s).\n'
                                  'card=%s' % (fieldname, svalue, ifield, dtype, card))
        if ' ' in svalue:
            dtype = _get_dtype(svalue)
            raise SyntaxError('%s = %r (field #%s) on card must be an integer, '
                              'string (without a blank space), or blank (not %s).\n'
                              'card=%s' % (fieldname, svalue, ifield, dtype, card))
        if c0 in '.+-' or svalue.lower() in ('inf', 'nan', 'infinity'):
            try:
                value = double_from_str(svalue)
            except SyntaxError:
                return svalue.upper()
            if isinstance(value, float_types):
                dtype = _get_dtype(svalue)
                raise SyntaxError('%s = %r (field #%s) on card must be an integer, '
                                  'string (without a blank space), or blank (not %s).\n'
                                  'card=%s' % (fieldname, svalue, ifield, dtype, card))
        return svalue.upper()
    if isinstance(svalue, integer_types):
        return svalue
    dtype = _get_dtype(svalue)
    raise SyntaxError('%s = %r (field #%s) on card must be an integer or string (not %s).\n'
                      'card=%s' % (fieldname, svalue, ifield, dtype, card))


def _get_dtype(value):
    """
    Get the type of the input value in a form that is clear.

    Parameters
    ----------
    value : int/float/str/None
        the value to get the type of

    Returns
    -------
    dtype : str
        the type of the value

    """
    try:
        value = interpret_value(value)
    except Exception:
        pass
    if value is None:
        dtype = 'blank'
    elif isinstance(value, integer_types):
        dtype = 'an integer'
    elif isinstance(value, float):
        dtype = 'a double value=%r' % value
    elif isinstance(value, str):
        dtype = 'a string'
    else:
        dtype = str(type(value))
    return dtype


def integer_double_or_string(card: BDFCard, ifield: int, fieldname: str) -> int | float | str:
    """
    Casts a value to an integer/double/string

    Parameters
    ----------
    card : BDFCard()
        BDF card as a list
    ifield : int
        field number
    fieldname : str
        name of field

    Returns
    -------
    value : varies
        the value of the field

    """
    try:
        svalue = card.card[ifield]
    except IndexError:
        svalue = None
    except AttributeError:
        svalue = card.field(ifield)

    if isinstance(svalue, str):
        svalue = svalue.strip()
        if not svalue:
            dtype = _get_dtype(None)
            raise SyntaxError('%s = %r (field #%s) on card must be an integer, float, or string (not %s).\n'
                              'card=%s' % (fieldname, None, ifield, dtype, card))
        if '.' in svalue:
            try:
                return float(svalue)
            except ValueError:
                return _double_fallback(svalue, card, ifield, fieldname, '')
        c0 = svalue[0]
        if c0.isdigit() or c0 == '-' or c0 == '+':
            try:
                return int(svalue)
            except ValueError:
                pass
        if '-' in svalue or '+' in svalue:
            return _double_nodot(svalue, card, ifield, fieldname, '')
        if ' ' in svalue:
            raise SyntaxError('%s = %r (field #%s) on card must be an integer, float, or string '
                              '(not a string with a blank).\n'
                              'card=%s' % (fieldname, svalue, ifield, card))
        if c0.isdigit():
            raise SyntaxError('%s = %r (field #%s) on card must be an integer, float, or string '
                              '(not a string with a leading integer).\n'
                              'card=%s' % (fieldname, svalue, ifield, card))
        if c0.isalpha():
            return svalue.upper()
        return interpret_value(svalue, card)
    if isinstance(svalue, integer_float_types):
        return svalue
    dtype = _get_dtype(svalue)
    raise SyntaxError('%s = %r (field #%s) on card must be an integer or float (not %s).\n'
                      'card=%s' % (fieldname, svalue, ifield, dtype, card))


def string(card: BDFCard, ifield: int, fieldname: str) -> str:
    """
    Casts a value to a string

    Parameters
    ----------
    card : BDFCard()
        BDF card as a list
    ifield : int
        field number
    fieldname : str
        name of field

    Returns
    -------
    value : str
        the value of the field

    """
    try:
        svalue = card.card[ifield]
    except IndexError:
        svalue = None
    except AttributeError:
        svalue = card.field(ifield)

    if isinstance(svalue, str):
        svalue = svalue.strip()
        if not svalue:
            dtype = _get_dtype(None)
            raise SyntaxError('%s = %r (field #%s) on card must be a string (not %s).\n'
                              'card=%s' % (fieldname, None, ifield, dtype, card))
        if ' ' in svalue:
            raise SyntaxError('%s = %r (field #%s) on card must be a string without a space.\n'
                              'card=%s' % (fieldname, svalue, ifield, card))
        c0 = svalue[0]
        if c0.isdigit() or c0 == '-' or '.' in svalue or '+' in svalue:
            value = integer_or_double(card, ifield, fieldname)
            dtype = _get_dtype(value)
            raise SyntaxError('%s = %r (field #%s) on card must be a '
                              'string with a character (not %s).\n'
                              'card=%s' % (fieldname, value, ifield, dtype, card))
        return svalue.upper()
    dtype = _get_dtype(svalue)
    raise SyntaxError('%s = %r (field #%s) on card must be a string (not %s).\n'
                      'card=%s' % (fieldname, svalue, ifield, dtype, card))


def check_string(svalue: str, ifield: int, fieldname: str) -> str:
    """
    strings can't have the following characters: ' '
    strings can't have the following characters in the 0th position: '.', '+', '-', 1-9
    """
    if isinstance(svalue, str):
        svalue = svalue.strip()
        if not svalue:
            dtype = _get_dtype(svalue)
            raise SyntaxError(f'{fieldname} = {svalue!r} (field #{ifield:d}) on card must be a string (not {dtype}).\n')
        if ' ' in svalue:
            raise SyntaxError(f'{fieldname} = {svalue!r} (field #{ifield:d}) on card must be a string without a space.\n')
        c0 = svalue[0]
        if c0.isdigit() or c0 == '-' or '.' in svalue or '+' in svalue:
            raise SyntaxError(f'{fieldname} = {svalue} (field #{ifield:d}) on card must be a '
                              'string with a character.\n')
        return svalue.upper()
    dtype = _get_dtype(svalue)
    raise SyntaxError(f'{fieldname} = {svalue!r} (field #{ifield:d}) on card must be a string (not {dtype}).\n')


def string_or_blank(card: BDFCard, ifield: int, fieldname: str, default=None):
    """
    Parameters
    ----------
    card : BDFCard()
        BDF card as a list
    ifield : int
        field number
    fieldname : str
        name of field
    default : str, None
        the default value for the field (default=None)

    Returns
    -------
    value : varies
        the value of the field

    """
    try:
        fields_ = card.card
        if ifield >= len(fields_):
            return default
        svalue = fields_[ifield]
    except IndexError:
        return default
    except AttributeError:
        svalue = card.field(ifield)

    if svalue is None:
        return default
    if isinstance(svalue, str):
        if not svalue:
            return default
        svalue = svalue.strip()
        if not svalue:
            return default
        if ' ' in svalue:
            raise SyntaxError('%s = %r (field #%s) on card must be a string without a space.\n'
                              'card=%s' % (fieldname, svalue.upper(), ifield, card))
        c0 = svalue[0]
        if c0.isdigit() or c0 == '-' or '.' in svalue or '+' in svalue:
            svalue_up = svalue.upper()
            if c0.isdigit():
                chars = ''.join(list(set('%s.+-' % c0)))
                raise SyntaxError('%s = %r (field #%s) on card must be a string without '
                                  'the following characters %s\n'
                                  'card=%s' % (fieldname, svalue_up, ifield, chars, card))
            dtype = _get_dtype(svalue_up)
            raise SyntaxError('%s = %r (field #%s) on card must be a string or blank (not %s).\n'
                              'card=%s' % (fieldname, svalue_up, ifield, dtype, card))
        return svalue.upper()
    dtype = _get_dtype(svalue)
    raise SyntaxError('%s = %r (field #%s) on card must be a string (not %s).\n'
                      'card=%s' % (fieldname, svalue, ifield, dtype, card))


def string_choice_or_blank(card: BDFCard, ifield: int, fieldname: str,
                           choices: tuple[str, ...], default=None):
    """
    Parameters
    ----------
    card : BDFCard()
        BDF card as a list
    ifield : int
        field number
    fieldname : str
        name of field
    default : str, None
        the default value for the field (default=None)

    Returns
    -------
    value : varies
        the value of the field

    """
    try:
        fields_ = card.card
        if ifield >= len(fields_):
            return default
        svalue = fields_[ifield]
    except IndexError:
        return default
    except AttributeError:
        svalue = card.field(ifield)

    if svalue is None:
        return default
    if isinstance(svalue, str):
        if not svalue:
            return default
        svalue = svalue.strip().upper()
        if not svalue:
            return default
        if svalue not in choices:
            raise RuntimeError(f'{fieldname} = {svalue} (field #{ifield}) on card is a string, but must be {choices}.\n'
                               f'card={card}')
        return svalue
    dtype = _get_dtype(svalue)
    raise SyntaxError('%s = %r (field #%s) on card must be a string (not %s).\n'
                      'card=%s' % (fieldname, svalue, ifield, dtype, card))


def filename_or_blank(card: BDFCard, ifield: int, fieldname: str, default=None):
    """
    Used by the MKAEROZ to read a filename

    Parameters
    ----------
    card : BDFCard()
        BDF card as a list
    ifield : int
        field number
    fieldname : str
        name of field
    default : str, None
        the default value for the field (default=None)

    Returns
    -------
    value : varies
        the value of the field

    """
    try:
        fields_ = card.card
        if ifield >= len(fields_):
            return default
        svalue = fields_[ifield]
    except IndexError:
        return default
    except AttributeError:
        svalue = card.field(ifield)

    if svalue is None:
        return default
    if isinstance(svalue, str):
        if not svalue:
            return default
        svalue = svalue.strip()
        if not svalue:
            return default
        if ' ' in svalue:
            raise SyntaxError('%s = %r (field #%s) on card must be a string without a space.\n'
                              'card=%s' % (fieldname, svalue.upper(), ifield, card))
        c0 = svalue[0]
        if c0.isdigit() or c0 == '-' or '+' in svalue:
            svalue_up = svalue.upper()
            chars = ''.join(list(set('%s+-' % c0 if c0.isdigit() else '')))
            raise SyntaxError('%s = %r (field #%s) on card must not have the '
                              'following characters %s\n'
                              'card=%s' % (fieldname, svalue_up, ifield, chars, card))
        return svalue.upper()
    dtype = _get_dtype(svalue)
    raise SyntaxError('%s = %r (field #%s) on card must be a string (not %s).\n'
                      'card=%s' % (fieldname, svalue, ifield, dtype, card))


def loose_string(card: BDFCard, ifield: int, fieldname: str, default=None):
    """
    The most lenient of string checks:
      Matches X, X1, 1X, 111, 1.0
      Doesn't matches X, X1, 1X, 111, 1.0
    Things that might be incorrect:
      No embedded blanks (not enforced now)
    Used for LABELs on DRESP1.  This will be tightened up as necessary.

    Parameters
    ----------
    card : BDFCard()
        BDF card as a list
    ifield : int
        field number
    fieldname : str
        name of field

    Returns
    -------
    value : varies
        the value of the field

    """
    svalue = card.field(ifield)
    #elif isinstance(svalue, str):
        #svalue = svalue.strip().upper()
        #if ' ' in svalue:
            #raise SyntaxError('%s = %r (field #%s) on card must be a string without a space.\n'
                              #'card=%s' % (fieldname, svalue, ifield, card))
        #if svalue[0].isdigit() or '+' in svalue or '-' in svalue[0]:
            #chars = ''.join(list(set('%s+-' % svalue[0] if svalue[0].isdigit() else '')))
            #raise SyntaxError('%s = %r (field #%s) on card must not have the '
                              #'following characters %s\n'
                              #'card=%s' % (fieldname, svalue, ifield, chars, card))
    #else:
        #dtype = _get_dtype(svalue)
        #raise SyntaxError('%s = %r (field #%s) on card must be a string (not %s).\n'
                          #'card=%s' % (fieldname, svalue, ifield, dtype, card))

    #svalue = svalue.strip()
    #if svalue.isdigit() or '+' in svalue or '-' in svalue[0]:
        ## integer or float
        #dtype = _get_dtype(svalue)
        #raise SyntaxError('%s = %r (field #%s) on card must be a string or blank (not %s).\n'
                          #'card=%s' % (fieldname, svalue, ifield, dtype, card))

    if svalue is None:
        # TODO: should blank fields be allowed, or should this raise?
        return default
    svalue = str(svalue).upper()
    if svalue[0].isdigit():
        raise SyntaxError('%s = %r (field #%s) on card must not have an integer as the first character.\n'
                          'card=%s' % (fieldname, svalue, ifield, card))
    return svalue


def exact_string_or_blank(card: BDFCard, ifield: int, fieldname: str, default=None):
    """
    Parameters
    ----------
    card : BDFCard()
        BDF card as a list
    ifield : int
        field number
    fieldname : str
        name of field
    default : str, None
        the default value for the field (default=None)

    Returns
    -------
    value : varies
        the value of the field

    """
    svalue = card.field(ifield)
    if svalue is None:
        return default
    svalue = '%-8s' % svalue
    if svalue == '':
        return default
    return svalue

# int                    - done
# int/blank              - done
# int/float              - done
# int/float/blank        - done
# int/float/string       - done
# int/float/string/blank - done
# int/string             - done
# int/string/blank       - done

# float              - done
# float/blank        - done
# float/string       - done
# float/string/blank - done

# string       - done
# string/blank - done


def interpret_value(value_raw: Optional[str],
                    card: str | BDFCard='') -> Optional[int | float | str]:
    """
    Converts a value from nastran format into python format.

    Parameters
    ----------
    raw_value : str
        a string representation of a value
    card : str
        ???

    Returns
    -------
    value : varies
        the Nastran reprentation of the value

    """
    if value_raw is None:
        return None

    try:
        value_in = value_raw.lstrip().rstrip(' *').upper()
    except AttributeError:
        # it's already an int/float
        msg = 'value_raw=%s type=%s' % (value_raw, type(value_raw))
        assert isinstance(value_raw, integer_float_types), msg
        return value_raw

    if len(value_in) == 0:
        # blank / None
        return None

    if value_in[0].isalpha():
        # string
        return value_in

    if '=' in value_in or '(' in value_in or '*' in value_raw:
        return value_raw.strip()

    # int, float, string, exponent
    value_positive = value_in.strip('+-')
    if value_positive.isdigit():
        # int
        return int(value_in)
    try:
        value = float(value_in)
        # float
        return value
    except ValueError:
        pass

    #if('=' in value_in or '(' in value_in or ')' in value_in):
        #print("=()!")
        #return value_in

    # if there are non-floats/scientific notation -> string
    no_ed = list(set(value_in) - set('ED 1234567890+-'))
    word = ''.join(no_ed)
    if word.isalpha():
        # word
        return value_in

    val0 = value_in[0]
    if val0 in ('+', '-'):
        # truncate the sign for now
        value_left = value_in[1:]
    else:
        # inplied positive value
        val0 = '+'
        value_left = value_in

    if val0 == '-':
        factor = -1.
    elif val0 == '+' or val0.isdigit():
        factor = 1.
    else:
        raise SyntaxError('the only 2 cases for a float/scientific are +/- for v0...'
                          'value_raw=%r val0=%r card=%s' % (value_raw, val0, card))

    # dont include the 1st character, find the exponent
    val_minus = value_in.find('-', 1)
    val_plus = value_in.find('+', 1)
    if val_minus > 0:
        sline = value_left.split('-')
        exp_factor = -1.
    elif val_plus > 0:
        sline = value_left.split('+')
        exp_factor = 1.
    else:
        card_msg = ''
        if card:
            card_msg = 'card = %s\n' % card
        msg = ("I thought this was in scientific notation, but I can't find "
               "the exponent sign...\n"
               "value_raw=%r value_left=%r\n%s"
               "You also might have mixed tabs/spaces/commas or misaligned fields."
               % (value_raw, value_left, card_msg))
        raise SyntaxError(msg)

    if sline[0][-1] == 'D':
        sline[0] = sline[0][:-1]

    try:
        sci0 = factor * float(sline[0])
        sci1 = exp_factor * int(sline[1])
    except ValueError:
        msg = "val_minus=%s val_plus=%s value_raw=%r" % (val_minus, val_plus, value_raw)
        raise SyntaxError("cannot parse '%s' into a float and '%s' "
                          'into an integer\n%s\nYou HAVE mixed '
                          'tabs/spaces/commas!' % (sline[0], sline[1], msg))

    value = sci0 * 10 ** sci1
    # scientific
    return value


def string_multifield(card: BDFCard, ifields: tuple[int, ...],
                      fieldname: str) -> str:
    # remarka = string_or_blank(card, 7, 'label', default='')
    # remarkb = string_or_blank(card, 8, 'label', default='')
    value = ''
    for ifield in ifields:
        val = card.field(ifield)
        if val:
            value += val
    value = value.strip()
    assert len(value), f'{fieldname}={value!r}'
    assert ' ' not in value, f'{fieldname}={value!r}'
    return value


def string_multifield_dollar_int(card: BDFCard,
                                ifields: tuple[int, ...],
                                fieldname: str) -> str | int:
    filename = string_multifield(card, ifields, fieldname)
    if filename.startswith('$'):
        filename = int(filename[1:])
    return filename


def string_multifield_dollar_int_or_blank(card: BDFCard,
                                          ifields: tuple[int, ...],
                                          fieldname: str, default='') -> str | int:
    filename = string_multifield_or_blank(
        card, ifields, fieldname, default=default)
    if filename.startswith('$'):
        filename = int(filename[1:])
    return filename


def string_multifield_or_blank(card: BDFCard, ifields: tuple[int, ...],
                               fieldname: str, default=None) -> str:
    # remarka = string_or_blank(card, 7, 'label', default='')
    # remarkb = string_or_blank(card, 8, 'label', default='')
    value = ''
    for ifield in ifields:
        val = card.field(ifield)
        if val:
            value += val
        # else:
        #     value += '        '
    value = value.strip()
    if value == '':
        return default
    assert ' ' not in value, f'{fieldname}={value!r}'
    return value
