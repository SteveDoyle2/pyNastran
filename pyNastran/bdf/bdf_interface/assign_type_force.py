import warnings
from typing import Optional
from .assign_type import (
    double, _get_dtype, nastran_str_to_float,
    integer_double_or_blank, _VALID_COMPONENTS,
)
from .bdf_card import BDFCard
from pyNastran.utils.numpy_utils import (
    integer_types, float_types)


def force_integer(card: BDFCard, ifield: int, fieldname: str) -> int:
    """see ``integer``"""
    try:
        svalue = card.card[ifield]
    except IndexError:
        svalue = None
    except AttributeError:
        svalue = card.field(ifield)

    if isinstance(svalue, str):
        try:
            return int(svalue)
        except ValueError:
            if '.' in svalue:
                try:
                    return _force_integer(svalue)
                except ValueError:
                    pass
            if svalue == '':
                svalue = None
            dtype = _get_dtype(svalue)
            raise SyntaxError('%s = %r (field #%s) on card must be an integer (not %s).\n'
                              'card=%s' % (fieldname, svalue, ifield, dtype, card))

    if isinstance(svalue, integer_types):
        return svalue
    if isinstance(svalue, float_types):
        warnings.warn('%s = %r (field #%s) on card must be an integer (not a double).\n'
                      'card=%s' % (fieldname, svalue, ifield, card))
        return int(svalue)

    dtype = _get_dtype(svalue)
    raise SyntaxError('%s = %r (field #%s) on card must be an integer (not %s).\n'
                      'card=%s' % (fieldname, svalue, ifield, dtype, card))


def _force_integer(svalue: str) -> int:
    sline = svalue.split('.')
    if len(sline) == 2:
        avalue = int(sline[0])
        if sline[1] == '':
            return avalue

        bvalue = int(sline[1])
        if bvalue != 0:
            raise ValueError()
        return avalue
    raise ValueError()


def force_double(card: BDFCard, ifield: int, fieldname: str,
                 end: str='') -> float:
    """see ``double``"""
    try:
        svalue = card.card[ifield]
    except IndexError:
        svalue = None
    except AttributeError:
        svalue = card.field(ifield)

    if isinstance(svalue, str):
        if svalue:
            try:
                return float(svalue)
            except ValueError:
                try:
                    return nastran_str_to_float(svalue)
                except ValueError:
                    pass
        else:
            svalue = None
        dtype = _get_dtype(svalue)
        raise SyntaxError('%s = %r (field #%s) on card must be a float (not %s).\n'
                          'card=%s%s' % (fieldname, svalue, ifield, dtype, card, end))

    if isinstance(svalue, float_types):
        return svalue
    if isinstance(svalue, integer_types):
        dtype = _get_dtype(svalue)
        warnings.warn('%s = %r (field #%s) on card must be a float (not %s).\n'
                      'card=%s%s' % (fieldname, svalue, ifield, dtype, card, end))
        return float(svalue)
    dtype = _get_dtype(svalue)
    raise SyntaxError('%s = %r (field #%s) on card must be a float (not %s).\n'
                      'card=%s%s' % (fieldname, svalue, ifield, dtype, card, end))


def force_integer_or_blank(card: BDFCard, ifield: int, fieldname: str,
                           default: Optional[int]=None) -> Optional[int]:
    """see ``integer_or_blank``"""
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
        try:
            return int(svalue)
        except ValueError:
            if '.' in svalue:
                try:
                    return int(float(svalue))
                except ValueError:
                    try:
                        return int(nastran_str_to_float(svalue))
                    except ValueError:
                        pass
            svalue_stripped = svalue.strip()
            if not svalue_stripped:
                return default
            dtype = _get_dtype(svalue)
            raise SyntaxError('%s = %r (field #%s) on card must be an integer or blank (not %s).\n'
                              'card=%s' % (fieldname, svalue, ifield, dtype, card))
    if isinstance(svalue, integer_types):
        return svalue

    dtype = _get_dtype(svalue)
    raise SyntaxError('%s = %r (field #%s) on card must be an integer (not %s).\n'
                      'card=%s' % (fieldname, svalue, ifield, dtype, card))


def force_double_or_blank(card: BDFCard, ifield: int, fieldname: str,
                          default: Optional[float]=None):
    """see ``double_or_blank``"""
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
                svalue_stripped = svalue.strip()
                if svalue_stripped == '.':
                    return 0.
                try:
                    return nastran_str_to_float(svalue_stripped)
                except ValueError:
                    dtype = _get_dtype(svalue)
                    raise SyntaxError('%s = %r (field #%s) on card must be a float or blank (not %s).\n'
                                      'card=%s' % (fieldname, svalue, ifield, dtype, card))
        try:
            ivalue = int(svalue)
            fvalue = float(ivalue)
            warnings.warn('%s = %r (field #%s) on card must be a float or blank (not an integer) -> %s.\n'
                          'card=%s' % (fieldname, svalue, ifield, fvalue, card))
            return fvalue
        except ValueError:
            svalue_stripped = svalue.strip()
            if not svalue_stripped:
                return default
            try:
                return nastran_str_to_float(svalue_stripped)
            except ValueError:
                dtype = _get_dtype(svalue)
                raise SyntaxError('%s = %r (field #%s) on card must be a float or blank (not %s).\n'
                                  'card=%s' % (fieldname, svalue, ifield, dtype, card))
    if isinstance(svalue, float_types):
        return svalue
    if isinstance(svalue, integer_types):
        fvalue = float(svalue)
        warnings.warn(f'{fieldname} = {svalue!r} (field #{ifield}) on card must be a float or blank (not an integer).\n'
                      f'card={card}')
        return fvalue
    return default


def force_double_or_string(card: BDFCard, ifield: int, fieldname: str,
                           end: str=''):
    """see ``double_or_string``"""
    try:
        svalue = card.card[ifield]
    except IndexError:
        svalue = None
    except AttributeError:
        svalue = card.field(ifield)

    if isinstance(svalue, str):
        if not svalue:
            dtype = _get_dtype(None)
            raise SyntaxError('%s = %r (field #%s) on card must be a float or string (not %s).\n'
                              'card=%s' % (fieldname, None, ifield, dtype, card))
        # Fast path for standard floats ('1.5', '-3.14', '1.0e+3')
        if '.' in svalue:
            try:
                return float(svalue)
            except ValueError:
                pass
        else:
            # Fast path for plain strings ('CAT', 'VONE_MIS')
            c0 = svalue[0]
            if c0.isalpha() and ' ' not in svalue and '+' not in svalue and '-' not in svalue:
                if svalue.lower() not in ('inf', 'nan', 'infinity'):
                    return svalue.upper()

        svalue_nospace = svalue.replace(' ', '')
        if not svalue_nospace:
            warnings.warn('%s = %r (field #%s) on card must be a float or string (not an blank).\n'
                          'card=%s' % (fieldname, svalue_nospace, ifield, card))
            raise RuntimeError('no blanks allowed')

        try:
            fvalue = nastran_str_to_float(svalue_nospace)
            if svalue_nospace != svalue:
                card.card[ifield] = svalue_nospace
            return fvalue
        except ValueError:
            pass

        svalue_upper = svalue.upper()
        if svalue_upper[0].isdigit() or '.' in svalue_upper or '+' in svalue_upper or '-' in svalue_upper or ' ' in svalue_upper:
            dtype = _get_dtype(svalue_upper)
            raise SyntaxError('%s = %r (field #%s) on card must be an float or '
                              'string (without a blank space; not %s).\n'
                              'card=%s%s' % (fieldname, svalue_upper, ifield, dtype, card, end))
        return svalue_upper

    if isinstance(svalue, float_types):
        return svalue
    if isinstance(svalue, integer_types):
        fvalue = float(svalue)
        warnings.warn('%s = %r (field #%s) on card must be a float or string (not an integer).\n'
                      'card=%s' % (fieldname, svalue, ifield, card))
        return fvalue
    dtype = _get_dtype(svalue)
    raise SyntaxError('%s = %r (field #%s) on card must be a float or string (not %s).\n'
                      'card=%s' % (fieldname, svalue, ifield, dtype, card))


def lax_double_or_blank(card: BDFCard, ifield: int, fieldname: str,
                        default: Optional[float]=None,
                        end: str='') -> float:
    value = integer_double_or_blank(card, ifield, fieldname, default=default)
    if isinstance(value, int):
        value = float(value)
    return value


def parse_components(card: BDFCard, ifield: int, fieldname: str) -> str:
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
    elif isinstance(svalue, integer_types):
        svalue = str(svalue)

    if svalue is None or '.' in svalue:
        dtype = _get_dtype(svalue)
        msg = ('%s = %r (field #%s) on card must be an integer (not %s).\n'
               'card=%s' % (fieldname, svalue, ifield, dtype, card))
        raise SyntaxError(msg)

    svalue = svalue.replace(' ', '')
    if svalue in _VALID_COMPONENTS:
        return svalue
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


def parse_components_or_blank(card: BDFCard, ifield: int, fieldname: str, default: str='0') -> str:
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
    if '.' in svalue:
        dtype = _get_dtype(svalue)
        msg = ('%s = %r (field #%s) on card must be an integer or blank (not %s).\n'
               'card=%s' % (fieldname, svalue, ifield, dtype, card))
        raise SyntaxError(msg)

    svalue = svalue.replace(' ', '')
    if not svalue:
        return default
    if svalue in _VALID_COMPONENTS:
        return svalue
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
