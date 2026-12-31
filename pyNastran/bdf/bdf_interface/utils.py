"""
Defines various utilities for BDF parsing including:
 - to_fields

"""
from __future__ import annotations
import os
import re
from io import StringIO
import warnings
from collections import defaultdict
from typing import Optional, Any, TYPE_CHECKING

from pyNastran.bdf.errors import CardParseSyntaxError
from pyNastran.bdf.cards.utils import wipe_empty_fields_str
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.utils import PathLike
    from pyNastran.bdf.bdf import BDF

_REMOVED_LINES = [
    '$EXECUTIVE CONTROL DECK',
    '$CASE CONTROL DECK',
    '$NODES', '$SPOINTS', '$ELEMENTS',
    '$PARAMS', '$PROPERTIES', '$ELEMENTS_WITH_PROPERTIES',
    '$ELEMENTS_WITH_NO_PROPERTIES (PID=0 and unanalyzed properties)',
    '$UNASSOCIATED_PROPERTIES',
    '$MATERIALS', '$THERMAL MATERIALS',
    '$CONSTRAINTS', '$SPCs', '$MPCs', '$RIGID ELEMENTS',
    '$LOADS', '$AERO', '$AERO CONTROL SURFACES',
    '$STATIC AERO', '$FLUTTER', '$GUST',
    '$DYNAMIC', '$OPTIMIZATION',
    '$COORDS', '$THERMAL', '$TABLES', '$RANDOM TABLES',
    '$SETS', '$CONTACT', '$REJECTS', '$REJECT_LINES',
    '$PROPERTIES_MASS', '$MASSES',
]
EXPECTED_HEADER_KEYS_CHECK = [
    'version', 'encoding', 'nnodes', 'nelements',
    'punch', 'dumplines', 'is_superelements',  # booleans
]
EXPECTED_HEADER_KEYS_NO_CHECK = ['skip_cards', 'units', 'code-block']


def _to_fields_mntpnt1(card_lines: list[str]) -> list[str]:
    """splits a MONPNT1"""
    assert len(card_lines) == 2, card_lines
    line1, line2 = card_lines

    fields = _monpnt_line1_fields(line1)

    #assert ',' not in line2, card_lines
    #assert '\t' not in line2, card_lines
    #assert '*' not in line2, card_lines
    fields += _monpnt_line2_to_fields(line2)
    return fields


def _to_fields_mntpnt3(card_lines: list[str]) -> list[str]:
    assert len(card_lines) in {2, 3}, card_lines
    line1 = card_lines[0]

    fields = _monpnt_line1_fields(line1)

    #assert ',' not in line2, card_lines
    #assert '\t' not in line2, card_lines
    #assert '*' not in line2, card_lines
    card_lines_end = card_lines[1:]
    for line in card_lines_end:
        fields += _monpnt_line2_to_fields(line)
    return fields

#def _to_fields_monsumt(card_lines: list[str]) -> list[str]:
    #assert len(card_lines) == 3, card_lines
    #line1, line2, line3 = card_lines

    #fields = _monpnt_line1_fields(line1)

    ##assert ',' not in line2, card_lines
    ##assert '\t' not in line2, card_lines
    ##assert '*' not in line2, card_lines
    #fields += _monpnt_line2_to_fields(line2)
    #fields += _monpnt_line2_to_fields(line3)
    #return fields


def _monpnt_line1_fields(line1: str) -> list[str]:
    """splits the first line of a MONPNT1/MONPNT3"""

    if '\t' in line1:
        line1 = line1.expandtabs()
        assert ',' not in line1[:16], line1

    label = line1[:24]
    unused_comment = line1[24:]  # len=56 max
    #assert ',' not in label, f'base={label!r}'
    #assert '\t' not in label, f'base={label!r}'

    fields = [
        line1[0:8],
        line1[8:16], line1[16:24], line1[24:32], line1[32:40], line1[40:48],
        line1[48:56], line1[56:64], line1[64:72],
    ]
    return fields


def _monpnt_line2_to_fields(line2: str) -> list[str]:
    """splits a MONPNT3"""
    if '\t' in line2:
        line2 = line2.expandtabs()
        assert ',' not in line2[:16], line2

    if ',' in line2:
        # drop off the first field of row2
        fields = line2.split(',')[1:]
    else:
        fields = [
            line2[8:16], line2[16:24], line2[24:32], line2[32:40], line2[40:48],
            line2[48:56], line2[56:64], line2[64:72],
        ]
    return fields


def _to_fields_micpnt(card_lines: list[str]) -> list[str]:
    """splits a MICPNT"""
    line1 = card_lines[0]
    fields = _expand_2_values_name(line1)
    return fields


def _to_fields_trimfnc(card_lines: list[str]) -> list[str]:
    """splits a TRIMFNC"""
    assert len(card_lines) == 1, card_lines
    line = card_lines[0]
    if '\t' in line:
        line = expand_tabs(line)

    new_fields = [line[0:8], line[8:16], line[16:24], line[24:32],
                  line[32:40], line[40:48], line[48:56], line[56:72]]
    return new_fields

def _to_fields_extfile(card_lines: list[str]) -> list[str]:
    """splits a EXTFILE"""
    assert len(card_lines) == 1, card_lines
    line = card_lines[0]
    assert '\t' not in line, line
    # if '\t' in line:
    #     line = expand_tabs(line)
    new_fields = [line[0:8], line[8:16], line[16:72]]
    return new_fields

def _to_fields_dollar(card_lines: list[str], card_name: str) -> list[str]:
    return _to_fields_standard(card_lines, card_name)

def _to_fields_amlreg(card_lines: list[str]) -> list[str]:
    """splits an AMLREG"""
    line1 = card_lines[0]
    line2 = card_lines[1]
    fields = _expand_2_values_name(line1)
    fields += _monpnt_line2_to_fields(line2)
    return fields


def _to_fields_group(card_lines: list[str]) -> list[str]:
    """
    splits an GROUP


    +-------+------+------------------------------------+
    | GROUP | 10   | Assembly AA4                       |
    +-------+------+------------------------------------+
    |       | META | 100 RPM                            |
    +-------+------+------------------------------------+
    |       | META | Optionally continue the meta data  |
    +-------+------+-----+------+-----+-----+---+---+---+
    |       | GRID |  1  |  2   |  3  |  4  | 5 | 6 | 7 |
    +-------+------+-----+------+-----+-----+---+---+---+
    |       |      |  8  |      |     |     |   |   |   |
    +-------+------+-----+------+-----+-----+---+---+---+
    |       | GRID | 10  | THRU | 20  |     |   |   |   |
    +-------+------+-----+------+-----+-----+---+---+---+
    |       | GRID | 100 | THRU | 200 |     |   |   |   |
    +-------+------+-----+------+-----+-----+---+---+---+
    |       | GRID | 341 | THRU | 360 |  BY | 2 |   |   |
    +-------+------+-----+------+-----+-----+---+---+---+
    |       | ELEM | 30  | THRU | 40  |     |   |   |   |
    +-------+------+-----+------+-----+-----+---+---+---+
    |       | PROP | ALL |      |     |     |   |   |   |
    +-------+------+-----+------+-----+-----+---+---+---+

    # TODO: buggy
    GROUP   991001  Description                                             +
    +       GRID    291     293     301     302     303     304     305     +
    +               306     1301    68408   68409   69144   69145   69146
    """
    # for iline, line in enumerate(card_lines):
    #     print(f'GROUP {iline}: {line!r}')

    fields = _monpnt_line1_fields(card_lines[0])
    for j, line in enumerate(card_lines[1:]):
        line_strip = line.lstrip('+ ')
        line = line.rstrip()
        if line_strip.startswith('META'):
            fieldsi = [
                line[8:16], line[16:24], line[24:32], line[32:40], line[40:48],
                line[48:56], line[56:64], line[64:72],
            ]
        elif line_strip.startswith(('GRID', 'ELEM', 'PROP')):
            fieldsi = [
                line[8:16], line[16:24], line[24:32], line[32:40], line[40:48],
                line[48:56], line[56:64], line[64:72],
            ]
            # fieldsi = _expand_2_values_name(line)
            # #print(fieldsi)
        else:
            fieldsi = [
                line[8:16], line[16:24], line[24:32], line[32:40], line[40:48],
                line[48:56], line[56:64], line[64:72],
            ]
            # msg = f'line:\n{line!r}\nline_strip:\n{line_strip!r}'
            # raise NotImplementedError(msg)
        # print(f'GROUP fields[{j}]: fields={fieldsi}')
        fields.extend(fieldsi)
    # print(f'GROUP: fields={fields}')
    return fields


def _expand_2_values_name(line1: str) -> list[str]:
    """helper for AMLREG, MICPNT"""
    line1 = line1.rstrip()
    if '\t' in line1:
        line1 = line1.expandtabs()
        assert ',' not in line1[:16], line1
    while ',' in line1[:24]:
        line1 = line1.replace(',', '\t', 1)
        line1 = line1.expandtabs()
    label = line1[24:72]
    unused_comment = line1[24:]  # len=56 max
    #assert ',' not in label, f'base={label!r}'
    #assert '\t' not in label, f'base={label!r}'

    fields = [
        line1[0:8],
        line1[8:16], line1[16:24],

        label,
        #line1[24:32], line1[32:40], line1[40:48],
        #line1[48:56], line1[56:64], line1[64:72],
    ]
    return fields


def _to_fields_set1(card_lines: list[str], card_name: str) -> list[str]:
    fields = []
    throw_length_warning = False
    for iline, line in enumerate(card_lines):
        if '\t' in line:
            line = expand_tabs(line)
        # print(f'line = {line}')
        line = line.rstrip('\n\r,')
        # print(f'line2 = {line}')
        if '*' in line:  # large field
            if ',' in line:  # csv
                new_fields = line.split(',')  # [:5]
                new_fields = [field.strip() for field in new_fields if field.strip()]
                if iline > 0:
                    new_fields = [''] + new_fields
                assert len(new_fields) <= 5, new_fields
                # for unused_i in range(5 - len(new_fields)):
                #     new_fields.append('')
                assert len(new_fields) == 5, new_fields
            else:  # standard
                new_fields = [line[0:8], line[8:24], line[24:40], line[40:56],
                              line[56:72]]
                end = line[72:].rstrip('+ ')
                assert len(end) == 0, line
        else:  # small field
            length_max = 9  # if iline == 0 else 8
            if ',' in line:  # csv
                new_fields = line.split(',')  # [:9]
                new_fields = [field.strip() for field in new_fields if field.strip()]
                if iline > 0:
                    new_fields = [''] + new_fields
                if len(new_fields) >= length_max:
                    throw_length_warning = True
                for unused_i in range(9 - len(new_fields)):
                    new_fields.append('')
                # assert len(new_fields) == 9, f'{new_fields}; {len(new_fields)}'
            else:  # standard
                new_fields = [line[0:8], line[8:16], line[16:24], line[24:32],
                              line[32:40], line[40:48], line[48:56], line[56:64],
                              line[64:72]]
                end = line[72:].rstrip('+ ')
                assert len(end) == 0, line

        # if ',' in line:
        #     sline = line.split(',')
        # elif '*' in line:
        #     sline = line.split()
        # else:
        #     sline = line.split()
        #
        # sline2 = [field.strip() for field in sline if field.strip()]
        # for field in sline2:
        #     assert len(field) < 8, fields
        #
        # print(sline2)
        fields += new_fields
    warnings.warn(f'SET1 was too long; {fields}')
    return fields


def to_fields_line0(card_line: str, card_name: str) -> list[str]:
    """
    Converts the first line of a card into the string versions of the line.
    Handles large, small, and CSV formatted cards.
    """
    # first line
    line = card_line.rstrip()
    if card_name == 'GROUP':
        # fields 3-9 are a free-text description (may have '=' and ',')
        return _monpnt_line1_fields(line)
    if '=' in line:
        msg = 'card_name=%r\nequal signs are not supported...line=%r' % (card_name, line)
        raise CardParseSyntaxError(msg)

    if '\t' in line:
        line = expand_tabs(line)

    if '*' in line:  # large field
        if ',' in line:  # csv
            new_fields = line.split(',')[:5]
            for unused_i in range(5 - len(new_fields)):
                new_fields.append('')
            assert len(new_fields) == 5, new_fields
        else:  # standard
            new_fields = [line[0:8], line[8:24], line[24:40], line[40:56],
                          line[56:72]]
    else:  # small field
        if ',' in line:  # csv
            new_fields = line.split(',')[:9]
            for unused_i in range(9 - len(new_fields)):
                new_fields.append('')
            assert len(new_fields) == 9, new_fields
        else:  # standard
            new_fields = [line[0:8], line[8:16], line[16:24], line[24:32],
                          line[32:40], line[40:48], line[48:56], line[56:64],
                          line[64:72]]
    return new_fields


def to_fields(card_lines: list[str], card_name: str,
              allow_tabs: bool=True) -> list[str]:
    """
    Converts a series of lines in a card into string versions of the field.
    Handles large, small, and CSV formatted cards.

    Parameters
    ----------
    card_lines : list[str]
        the lines of the BDF card object
    card_name : str
        the card_name -> 'GRID'
    allow_tabs : bool; default=True
        tabs are ok

    Returns
    -------
    fields : list[str]
        the string formatted fields of the card

    .. warning:: this function is used by the reader and isn't intended
                 to be called by a separate process

    .. code-block:: python

       >>> card_lines = ['GRID,1,,1.0,2.0,3.0']
       >>> card_name = 'GRID'
       >>> fields = to_fields(card_lines, card_name)
       >>> fields
       ['GRID', '1', '', '1.0', '2.0', '3.0']

    """
    if not allow_tabs:
        joined_lines = '\n'.join(card_lines)
        if not allow_tabs and '\t' in joined_lines:
            raise RuntimeError(f'There are tabs in:\n{joined_lines}')

    fn = _SPECIAL_TO_FIELDS.get(card_name)
    if fn is not None:
        return fn(card_lines)
    if card_name == 'MKAEROZ':
        return _to_fields_dollar(card_lines, card_name)
    return _to_fields_standard(card_lines, card_name)


def _is_continuation_marker(last: str) -> bool:
    """Returns True if a stripped field 10/5 string is a continuation marker."""
    if not last or last[0] not in ('+', '*'):
        return False
    if len(last) == 1:
        return True
    ch = last[1]
    return not (ch.isdigit() or ch == '.')


def _strip_continuation_marker(new_fields: list[str]) -> None:
    """Strip the continuation marker from the last field (field 10 / field 5).

    The last field of a fixed-format card line can contain a continuation
    marker (e.g., '+ABC' or just '+'). This marker is not data — it links
    to the next continuation line. Strip it so it doesn't pollute field parsing.

    A continuation marker is '+' or '*' optionally followed by alphanumeric
    characters (e.g., '+G1', '+AB'). It is NOT a numeric value like '+1.5'.
    """
    last = new_fields[-1].strip()
    if not last:
        return
    if last[0] not in ('+', '*'):
        return
    # bare '+' or '*' is always a continuation marker
    if len(last) == 1:
        new_fields[-1] = ''
        return
    # '+1.5', '+3E5', '+.5' are numeric values, not markers
    remainder = last[1:]
    if remainder[0].isdigit() or remainder[0] == '.':
        return
    # '+ABC', '+G1' etc. are continuation markers
    new_fields[-1] = ''


def _validate_free_field_line(card_name: str, line: str) -> None:
    """
    Rejects a small-field free-field line that does not fit on one 10-field line.

    Parameters
    ----------
    card_name : str
        the card name (used in the error message)
    line : str
        the free-field (comma-separated) line

    Raises
    ------
    CardParseSyntaxError
        more than 10 fields are on the line, or field 10 holds data
        (anything not starting with '+' or '*')

    Notes
    -----
    This is deliberately stricter than Nastran. NX Nastran 2412 wraps an
    overlong free-field line into continuation lines (fields 10+ flow into
    field 2 of the next line; a '+A,+A' pair in fields 10/11 is dropped) for
    every card (verified with ECHO=SORT: SPC1, CORD2C, DMI, DMIG). pyNastran
    used to keep fields 1-9 and silently drop the rest, so it raises instead.
    Split the line into continuation lines to read it. See
    TestNastranFreeFieldDifferences in test_utils.py.
    """
    tokens = line.rstrip().rstrip(',').split(',')
    if len(tokens) > 10:
        msg = (
            f'card_name={card_name!r}\n'
            f'{len(tokens)} free-field fields were found on one line; '
            f'a free-field line has at most 10 fields, the 10th being the continuation marker. '
            f'Nastran wraps the extra fields onto a continuation line; '
            f'pyNastran requires the continuation line to be written out\n'
            f'line={line!r}')
        raise CardParseSyntaxError(msg)
    if len(tokens) == 10:
        field10 = tokens[9].strip()
        if field10 and field10[0] not in '+*':
            msg = (
                f'card_name={card_name!r}\n'
                f'field 10 holds {field10!r}; field 10 is reserved for the '
                f'continuation marker and cannot hold data. '
                f'Nastran moves it to a continuation line; '
                f'pyNastran requires the continuation line to be written out\n'
                f'line={line!r}')
            raise CardParseSyntaxError(msg)


def _validate_large_field_csv_line(card_name: str, line: str) -> None:
    """
    Rejects a large-field free-field line that does not fit on one 5-field line.

    Parameters
    ----------
    card_name : str
        the card name (used in the error message)
    line : str
        the free-field line; any '*' in it makes it large field

    Raises
    ------
    CardParseSyntaxError
        more than 5 fields are on the line

    Notes
    -----
    A '*' anywhere in the line selects large field, so a small-field line
    ending in a '*A' continuation marker lands here and raises. NX Nastran
    2412 also rejects that line (UWM 4557 + UFM 307), so this matches it.
    NX does wrap a 6-field 'GRID*,...' line onto a '*' continuation line;
    pyNastran raises instead of truncating it (see _validate_free_field_line).
    """
    tokens = line.rstrip().rstrip(',').split(',')
    if len(tokens) > 5:
        msg = (
            f'card_name={card_name!r}\n'
            f'{len(tokens)} fields were found on one large-field free-field line; '
            f'the limit is 5. A "*" anywhere in a free-field line makes it large field\n'
            f'line={line!r}')
        raise CardParseSyntaxError(msg)


def wrap_free_field_lines(card_lines: list[str]) -> list[str]:
    """
    Splits overlong free-field lines into continuation lines, like NX Nastran.

    Parameters
    ----------
    card_lines : list[str]
        the lines of one card

    Returns
    -------
    wrapped_lines : list[str]
        the same card with no free-field line longer than one 10-field
        (small field) or 5-field (large field) line

    Notes
    -----
    Used by the lax reader (``is_strict_card_parser=False``) when the strict
    to_fields raises. Rules, verified against NX Nastran 2412 (ECHO=SORT):
     - fields past field 9 (small) / field 5 (large) flow into field 2 of
       a new continuation line, 8 (small) / 4 (large) data fields per line
     - a '+A'/'*A' token in the field-10 slot is a marker and is dropped,
       along with a following field-1 marker or blank ('+A,+A' / '+A,,')
     - large field is decided by a '*' in field 1 only, so a small-field
       line ending in a '*A' marker is read as small field (NX rejects it)
    """
    wrapped_lines: list[str] = []
    for line in card_lines:
        if ',' not in line:
            wrapped_lines.append(line)
            continue
        tokens = line.rstrip().rstrip(',').split(',')
        is_large = '*' in tokens[0]
        nhead, ndata = (5, 4) if is_large else (9, 8)
        if len(tokens) <= nhead:
            wrapped_lines.append(line)
            continue
        wrapped_lines.append(','.join(tokens[:nhead]))
        rest = tokens[nhead:]
        while rest:
            if rest[0].strip()[:1] in ('+', '*'):  # field-10 marker
                rest = rest[1:]
                if rest and (rest[0].strip()[:1] in ('+', '*') or rest[0].strip() == ''):
                    rest = rest[1:]  # field-1 marker of the in-line continuation
            if not rest:
                break
            chunk = rest[:ndata]
            rest = rest[ndata:]
            wrapped_lines.append(('*,' if is_large else ',') + ','.join(chunk))
    return wrapped_lines


def _to_fields_standard(card_lines: list[str], card_name: str) -> list[str]:
    fields: list[str] = []
    # first line
    line = card_lines[0].rstrip()
    if '=' in line:
        msg = 'card_name=%r\nequal signs are not supported...line=%r' % (card_name, line)
        raise CardParseSyntaxError(msg)

    if '\t' in line:
        line = expand_tabs(line)

    if '*' in line:  # large field
        if ',' in line:  # csv
            _validate_large_field_csv_line(card_name, line)
            new_fields = line.split(',')[:5]
            for unused_i in range(5 - len(new_fields)):
                new_fields.append('')
            assert len(new_fields) == 5, new_fields
        else:  # standard
            new_fields = [line[0:8], line[8:24], line[24:40], line[40:56],
                          line[56:72]]
        fields += new_fields
    else:  # small field
        if ',' in line:  # csv
            _validate_free_field_line(card_name, line)
            new_fields = line.split(',')[:9]
            for unused_i in range(9 - len(new_fields)):
                new_fields.append('')
            assert len(new_fields) == 9, new_fields
        else:  # standard
            new_fields = [line[0:8], line[8:16], line[16:24], line[24:32],
                          line[32:40], line[40:48], line[48:56], line[56:64],
                          line[64:72]]
            _strip_continuation_marker(new_fields)
        fields += new_fields

    for line in card_lines[1:]:  # continuation lines
        if '=' in line and card_name != 'EIGRL':
            msg = 'card_name=%r\nequal signs are not supported...\nline=%r' % (card_name, line)
            raise CardParseSyntaxError(msg)
        if '\t' in line:
            line = expand_tabs(line)

        if '*' in line:  # large field
            if ',' in line:  # csv
                _validate_large_field_csv_line(card_name, line)
                new_fields = line.split(',')[1:5]
                for unused_i in range(4 - len(new_fields)):
                    new_fields.append('')
                assert len(new_fields) == 4, new_fields
            else:  # standard
                new_fields = [line[8:24], line[24:40], line[40:56], line[56:72]]
        else:  # small field
            if ',' in line:  # csv
                _validate_free_field_line(card_name, line)
                new_fields = line.split(',')[1:9]
                for unused_i in range(8 - len(new_fields)):
                    new_fields.append('')
            else:  # standard
                new_fields = [line[8:16], line[16:24], line[24:32],
                              line[32:40], line[40:48], line[48:56],
                              line[56:64], line[64:72]]
                _strip_continuation_marker(new_fields)
            if len(new_fields) != 8:
                nfields = len(new_fields)
                msg = 'nfields=%s new_fields=%s' % (nfields, new_fields)
                raise RuntimeError(msg)
        fields += new_fields
    return fields


def to_fields_and_wipe(card_lines: list[str], card_name: str) -> list[str | None]:
    """Fused to_fields + wipe_empty_fields_str for BDF card loading.

    For standard fixed-width 8-character small-field cards (the common case),
    slices and strips each field directly without allocating unstripped
    intermediate lists or scanning trailing empty fields. Falls back to
    to_fields + wipe_empty_fields_str for special cards, large-field (*),
    free-field (,), and tab-containing lines.
    """
    if card_name in _SPECIAL_TO_FIELDS or card_name == 'MKAEROZ':
        return wipe_empty_fields_str(to_fields(card_lines, card_name))

    line0 = card_lines[0]
    if line0 and line0[-1] <= ' ':
        line0 = line0.rstrip()
    if '=' in line0:
        msg = 'card_name=%r\nequal signs are not supported...line=%r' % (card_name, line0)
        raise CardParseSyntaxError(msg)
    if '*' in line0 or ',' in line0 or '\t' in line0:
        return wipe_empty_fields_str(_to_fields_standard(card_lines, card_name))

    nlines = len(card_lines)
    n0 = len(line0)
    if nlines == 1:
        # Fast path for single-line small-field cards (GRID, CQUAD4, CTRIA3, SPC, FORCE, ...)
        if n0 == 0:
            return [None]
        if n0 <= 48:
            if n0 <= 24:
                fields = [line0[0:8].strip() or None, line0[8:16].strip() or None, line0[16:24].strip() or None]
            elif n0 <= 40:
                fields = [
                    line0[0:8].strip() or None, line0[8:16].strip() or None,
                    line0[16:24].strip() or None, line0[24:32].strip() or None,
                    line0[32:40].strip() or None,
                ]
            else:
                fields = [
                    line0[0:8].strip() or None, line0[8:16].strip() or None,
                    line0[16:24].strip() or None, line0[24:32].strip() or None,
                    line0[32:40].strip() or None, line0[40:48].strip() or None,
                ]
        elif n0 <= 56:
            fields = [
                line0[0:8].strip() or None, line0[8:16].strip() or None,
                line0[16:24].strip() or None, line0[24:32].strip() or None,
                line0[32:40].strip() or None, line0[40:48].strip() or None,
                line0[48:56].strip() or None,
            ]
        elif n0 <= 64:
            fields = [
                line0[0:8].strip() or None, line0[8:16].strip() or None,
                line0[16:24].strip() or None, line0[24:32].strip() or None,
                line0[32:40].strip() or None, line0[40:48].strip() or None,
                line0[48:56].strip() or None, line0[56:64].strip() or None,
            ]
        else:
            f8 = line0[64:72].strip()
            if f8 and _is_continuation_marker(f8):
                f8 = ''
            fields = [
                line0[0:8].strip() or None, line0[8:16].strip() or None,
                line0[16:24].strip() or None, line0[24:32].strip() or None,
                line0[32:40].strip() or None, line0[40:48].strip() or None,
                line0[48:56].strip() or None, line0[56:64].strip() or None,
                f8 or None,
            ]
        while len(fields) > 1 and fields[-1] is None:
            fields.pop()
        return fields

    # Multi-line small-field card (e.g. CHEXA, CTETRA10, PCOMP, ...)
    # Line 0 always occupies 9 fields when continuation lines follow.
    f8 = line0[64:72].strip()
    if f8 and (f8[0] == '+' or f8[0] == '*') and _is_continuation_marker(f8):
        f8 = ''
    if nlines == 2:
        line1 = card_lines[1]
        if '=' in line1 and card_name != 'EIGRL':
            msg = 'card_name=%r\nequal signs are not supported...\nline=%r' % (card_name, line1)
            raise CardParseSyntaxError(msg)
        if '*' in line1 or ',' in line1 or '\t' in line1:
            return wipe_empty_fields_str(_to_fields_standard(card_lines, card_name))
        n1 = len(line1)
        if n1 <= 24:
            if n1 > 16:
                fields = [
                    line0[0:8].strip() or None, line0[8:16].strip() or None,
                    line0[16:24].strip() or None, line0[24:32].strip() or None,
                    line0[32:40].strip() or None, line0[40:48].strip() or None,
                    line0[48:56].strip() or None, line0[56:64].strip() or None,
                    f8 or None,
                    line1[8:16].strip() or None, line1[16:24].strip() or None,
                ]
            elif n1 > 8:
                fields = [
                    line0[0:8].strip() or None, line0[8:16].strip() or None,
                    line0[16:24].strip() or None, line0[24:32].strip() or None,
                    line0[32:40].strip() or None, line0[40:48].strip() or None,
                    line0[48:56].strip() or None, line0[56:64].strip() or None,
                    f8 or None,
                    line1[8:16].strip() or None,
                ]
            else:
                fields = [
                    line0[0:8].strip() or None, line0[8:16].strip() or None,
                    line0[16:24].strip() or None, line0[24:32].strip() or None,
                    line0[32:40].strip() or None, line0[40:48].strip() or None,
                    line0[48:56].strip() or None, line0[56:64].strip() or None,
                    f8 or None,
                ]
            while len(fields) > 1 and fields[-1] is None:
                fields.pop()
            return fields

    fields = [
        line0[0:8].strip() or None,
        line0[8:16].strip() or None,
        line0[16:24].strip() or None,
        line0[24:32].strip() or None,
        line0[32:40].strip() or None,
        line0[40:48].strip() or None,
        line0[48:56].strip() or None,
        line0[56:64].strip() or None,
        f8 or None,
    ]

    last_idx = nlines - 1
    for i in range(1, nlines):
        line = card_lines[i]
        if '=' in line and card_name != 'EIGRL':
            msg = 'card_name=%r\nequal signs are not supported...\nline=%r' % (card_name, line)
            raise CardParseSyntaxError(msg)
        if '*' in line or ',' in line or '\t' in line:
            return wipe_empty_fields_str(_to_fields_standard(card_lines, card_name))

        ni = len(line)
        if i < last_idx:
            # Intermediate continuation line: must emit all 8 fields
            f_end = line[64:72].strip()
            if f_end and _is_continuation_marker(f_end):
                f_end = ''
            fields.extend((
                line[8:16].strip() or None,
                line[16:24].strip() or None,
                line[24:32].strip() or None,
                line[32:40].strip() or None,
                line[40:48].strip() or None,
                line[48:56].strip() or None,
                line[56:64].strip() or None,
                f_end or None,
            ))
        else:
            # Last continuation line: only slice up to len(line) (capped at 72)
            if ni > 8:
                if ni <= 24:
                    fields.append(line[8:16].strip() or None)
                    if ni > 16:
                        fields.append(line[16:24].strip() or None)
                else:
                    end = ni if ni < 72 else 72
                    for pos in range(8, end, 8):
                        fields.append(line[pos:pos + 8].strip() or None)
                    if ni > 64:
                        last = fields[-1]
                        if last is not None and _is_continuation_marker(last):
                            fields[-1] = None

    while len(fields) > 1 and fields[-1] is None:
        fields.pop()
    return fields


_SPECIAL_TO_FIELDS = {
    'MONPNT1': _to_fields_mntpnt1,
    'MONDSP1': _to_fields_mntpnt1,
    'MONPNT3': _to_fields_mntpnt3,
    'MONSUMT': _to_fields_mntpnt3,
    'GROUP': _to_fields_group,
    'AMLREG': _to_fields_amlreg,
    'MICPNT': _to_fields_micpnt,
    'TRIMFNC': _to_fields_trimfnc,
    'EXTFILE': _to_fields_extfile,
}


def expand_tabs(line: str) -> str:
    """expands the tabs; breaks if you mix commas and tabs"""
    line = line.expandtabs()
    if ',' in line:
        line = line.replace('\t', '')
        msg = f'tabs and commas in the same line are not supported...\nline={line!r}'
        raise CardParseSyntaxError(msg)
    return line


def parse_executive_control_deck(
        executive_control_lines: list[str],
        ) -> tuple[Optional[int], Optional[str], Optional[int], str]:
    """Extracts the solution from the executive control deck"""
    sol = None
    method = None
    sol_iline = None
    app = ''
    for (i, eline) in enumerate(executive_control_lines):
        uline = eline.strip().upper()  # uppercase line
        uline = uline.split('$')[0].expandtabs()
        if uline[:4] == 'SOL ':
            if ',' in uline:
                sline = uline.split(',')  # SOL 600,method
                sol_value = sline[0].strip()
                method = sline[1].strip()
            else:
                sol_value = uline
                method = None

            if sol is None:
                sol = sol_value[3:].strip(' \t=')
                if ',' not in sol:
                    try:
                        # SOL 101
                        sol = int(sol)
                    except ValueError:
                        # SOL SESTATIC
                        pass
            else:
                raise ValueError('cannot overwrite solution existing='
                                 f'|SOL {sol}| new={uline!r}')
            sol_iline = i
        elif uline.startswith('APP '):
            #print('uline = %r' % uline)
            sline = uline.strip().split()
            assert len(sline) == 2, sline
            app = sline[1]
            assert app in {'HEAT', 'DISP', 'COUPLED', 'DISPLACEMENT', 'DMAP'}, f'uline={uline!r}'
    return sol, method, sol_iline, app


_NASTRAN_KV_RE = re.compile(
    r"([A-Za-z_]\w*(?:\s*\(\s*\d+\s*\))?)\s*=\s*('[^']*'|\"[^\"]*\"|\([^)]*\)|[^\s,]+)"
)
_SYSTEM_CELL_RE = re.compile(r'^(?:SYSTEM|SYS)\s*\(\s*(\d+)\s*\)$', re.IGNORECASE)
_SYSTEM_NAME_TO_CELL: dict[str, int] = {
    'BUFFSIZE': 1,
    'MAXLINES': 14,
    'HICORE': 57,
    'REAL': 81,
    'IORATE': 84,
    'PARALLEL': 107,
    'SMP': 107,
    'BUFFPOOL': 114,
    'ITER': 216,
    'QUARTICDLM': 270,
}
_NON_DMAP_KEYWORDS = (
    'ID ', 'TIME ', 'DIAG ', 'APP ', 'GEOMCHECK ', 'COMPILER ', 'ECHO ',
    'NASTRAN ', 'ASSIGN ', 'INIT ', 'ACQUIRE ', 'CONNECT ', 'INCLUDE ',
)


def _strip_nastran_comment(line: str) -> str:
    """Strips a trailing '$' comment while respecting single/double quotes."""
    in_single = False
    in_double = False
    for i, ch in enumerate(line):
        if ch == "'" and not in_double:
            in_single = not in_single
        elif ch == '"' and not in_single:
            in_double = not in_double
        elif ch == '$' and not in_single and not in_double:
            return line[:i]
    return line


def _cast_system_value(val: str) -> int | float | str:
    """Casts a Nastran system cell value to int, float, or str without crashing."""
    sval = val.strip()
    if len(sval) >= 2 and sval[0] == sval[-1] and sval[0] in ("'", '"'):
        return sval[1:-1]
    try:
        return int(sval)
    except ValueError:
        pass
    try:
        return float(sval)
    except ValueError:
        pass
    if 'D' in sval or 'd' in sval:
        try:
            return float(sval.replace('D', 'E').replace('d', 'e'))
        except ValueError:
            pass
    return sval


def _parse_nastran_statement(text: str, system_codes: dict[int | str, int | float | str]) -> None:
    """Parses key=value pairs from a NASTRAN statement body into system_codes."""
    for match in _NASTRAN_KV_RE.finditer(text):
        raw_key = match.group(1).strip()
        raw_val = match.group(2).strip()
        cell_match = _SYSTEM_CELL_RE.match(raw_key)
        if cell_match:
            key: int | str = int(cell_match.group(1))
            for existing in system_codes:
                if isinstance(existing, str) and _SYSTEM_NAME_TO_CELL.get(existing) == key:
                    raise ValueError(
                        f'Conflicting NASTRAN system cell: both SYSTEM({key}) and {existing} were specified'
                    )
        else:
            key = raw_key.upper()
            cell = _SYSTEM_NAME_TO_CELL.get(key)
            if cell is not None:
                if cell in system_codes:
                    raise ValueError(
                        f'Conflicting NASTRAN system cell: both SYSTEM({cell}) and {key} were specified'
                    )
                for existing in system_codes:
                    if isinstance(existing, str) and existing != key and _SYSTEM_NAME_TO_CELL.get(existing) == cell:
                        raise ValueError(
                            f'Conflicting NASTRAN system cell: both {existing} and {key} (SYSTEM({cell})) were specified'
                        )
        system_codes[key] = _cast_system_value(raw_val)


def parse_system_control_lines(
        system_command_lines: list[str],
        executive_control_lines: Optional[list[str]]=None,
        log: Any=None,
        ) -> tuple[dict[int | str, int | float | str], dict[str, list[str]]]:
    """
    Best-effort parser for Nastran system control and executive control lines
    to extract system cells/flags and DMAP alters. Guaranteed not to crash.

    Parameters
    ----------
    system_command_lines : list[str]
        The Nastran system / file management lines.
    executive_control_lines : list[str], optional
        The executive control deck lines (where COMPILE/ALTER/MALTER blocks
        typically reside).
    log : SimpleLogger, optional
        Logger for reporting non-fatal parse warnings.

    Returns
    -------
    system_codes : dict[int | str, int | float | str]
        Parsed system cells (int keys for ``SYSTEM(n)`` / ``SYS(n)``) and
        named NASTRAN flags (uppercase str keys, e.g., ``'PARALLEL'``).
    system_dmap : dict[str, list[str]]
        Parsed DMAP/alter blocks keyed by module name (e.g., ``'FLUTTER'``).

    """
    system_codes: dict[int | str, int | float | str] = {}
    system_dmap: dict[str, list[str]] = {}
    try:
        all_lines: list[str] = []
        if system_command_lines:
            all_lines.extend(system_command_lines)
        if executive_control_lines:
            all_lines.extend(executive_control_lines)

        # 1. Parse NASTRAN system cell / keyword statements (including comma continuations)
        in_nastran_cont = False
        nastran_buf = ''
        for raw_line in all_lines:
            if not isinstance(raw_line, str):
                continue
            try:
                code_line = _strip_nastran_comment(raw_line).strip()
                if not code_line:
                    continue
                uline = code_line.upper()
                if in_nastran_cont:
                    nastran_buf += ' ' + code_line
                    if not code_line.endswith(','):
                        _parse_nastran_statement(nastran_buf, system_codes)
                        nastran_buf = ''
                        in_nastran_cont = False
                elif uline.startswith(('NASTRAN ', 'NASTRAN\t', 'NASTRAN,')):
                    body = code_line[7:].lstrip(' \t,')
                    if body.endswith(','):
                        nastran_buf = body
                        in_nastran_cont = True
                    else:
                        _parse_nastran_statement(body, system_codes)
            except ValueError:
                raise
            except Exception as exc:  # pragma: no cover
                if log is not None:
                    log.warning(f'Failed parsing NASTRAN system line {raw_line!r}: {exc}')
                nastran_buf = ''
                in_nastran_cont = False

        if in_nastran_cont and nastran_buf:
            try:
                _parse_nastran_statement(nastran_buf, system_codes)
            except ValueError:
                raise
            except Exception as exc:  # pragma: no cover
                if log is not None:
                    log.warning(f'Failed parsing continued NASTRAN system line {nastran_buf!r}: {exc}')

        # 2. Parse DMAP / ALTER / MALTER blocks
        dmap_module: Optional[str] = None
        dmap_lines: list[str] = []
        in_alter = False
        in_compile = False
        compile_body_lines = 0

        def _flush_dmap() -> None:
            nonlocal dmap_module, dmap_lines, in_alter, in_compile, compile_body_lines
            if dmap_module is not None and (in_alter or compile_body_lines > 0):
                if dmap_module in system_dmap:
                    system_dmap[dmap_module].extend(dmap_lines)
                else:
                    system_dmap[dmap_module] = list(dmap_lines)
            dmap_module = None
            dmap_lines = []
            in_alter = False
            in_compile = False
            compile_body_lines = 0

        for raw_line in all_lines:
            if not isinstance(raw_line, str):
                continue
            try:
                code_line = _strip_nastran_comment(raw_line).strip()
                uline = code_line.upper()

                if not uline:
                    if in_alter or in_compile:
                        dmap_lines.append(raw_line)
                    continue

                if uline.startswith(('COMPILE ', 'COMPILE,', 'COMPILE\t')) or uline == 'COMPILE':
                    _flush_dmap()
                    rest = code_line[7:].lstrip(' \t,')
                    tokens = re.split(r'[\s,]+', rest, maxsplit=1)
                    mod_name = tokens[0].upper() if tokens and tokens[0] else 'COMPILE'
                    dmap_module = mod_name
                    dmap_lines = [raw_line]
                    in_compile = True
                    in_alter = False
                    compile_body_lines = 0

                elif uline == 'ENDALTER' or uline.startswith(('ENDALTER ', 'ENDALTER,', 'ENDALTER\t')):
                    if dmap_module is not None:
                        dmap_lines.append(raw_line)
                        in_alter = True
                        _flush_dmap()

                elif uline == 'ALTER' or uline.startswith(('ALTER ', 'ALTER,', 'ALTER\t')):
                    if not in_compile and not in_alter:
                        dmap_module = 'ALTER'
                        dmap_lines = [raw_line]
                    else:
                        dmap_lines.append(raw_line)
                    in_alter = True

                elif uline == 'MALTER' or uline.startswith(('MALTER ', 'MALTER,', 'MALTER\t')):
                    if in_alter:
                        _flush_dmap()
                    if dmap_module is None:
                        rest = code_line[6:].strip()
                        qmatch = re.search(r"'([^']*)'|\"([^\"]*)\"", rest)
                        if qmatch:
                            target = qmatch.group(1) if qmatch.group(1) is not None else qmatch.group(2)
                            dmap_module = target.strip() or 'MALTER'
                        else:
                            tokens = re.split(r'[\s,]+', rest, maxsplit=1)
                            dmap_module = tokens[0].upper() if tokens and tokens[0] else 'MALTER'
                        dmap_lines = [raw_line]
                    else:
                        dmap_lines.append(raw_line)
                    in_alter = True

                elif (uline == 'CEND' or uline.startswith(('CEND ', 'CEND\t', 'SOL ', 'SOL\t', 'LINK ', 'LINK\t'))
                      or uline == 'LINK'):
                    if in_alter or in_compile:
                        _flush_dmap()

                elif in_alter:
                    dmap_lines.append(raw_line)

                elif in_compile:
                    if uline.startswith(_NON_DMAP_KEYWORDS):
                        dmap_module = None
                        dmap_lines = []
                        in_compile = False
                        compile_body_lines = 0
                    else:
                        dmap_lines.append(raw_line)
                        compile_body_lines += 1
                        if uline == 'END' or uline.startswith(('END ', 'END\t')):
                            _flush_dmap()
            except Exception as exc:  # pragma: no cover
                if log is not None:
                    log.warning(f'Failed parsing DMAP line {raw_line!r}: {exc}')

        _flush_dmap()
    except ValueError:
        raise
    except Exception as exc:  # pragma: no cover
        if log is not None:
            log.warning(f'Failed parsing system control lines: {exc}')

    return system_codes, system_dmap


_ASSIGN_KV_RE = re.compile(
    r"([A-Za-z_]\w*)\s*=\s*('[^']*'|\"[^\"]*\"|[^\s,]+)"
)


def _parse_assign_statement(body: str) -> dict[str, Any] | None:
    """Parses the body of an FMS ``ASSIGN`` statement into a dict."""
    matches = list(_ASSIGN_KV_RE.finditer(body))
    if not matches:
        return None
    entry: dict[str, Any] = {}
    first = matches[0]
    entry['type'] = first.group(1).upper()
    entry['filename'] = str(_cast_system_value(first.group(2)))

    # Collect remaining KEY=VAL pairs and mask out matched spans for bare flags
    spans = [(first.start(), first.end())]
    for match in matches[1:]:
        spans.append((match.start(), match.end()))
        k = match.group(1).lower()
        val = _cast_system_value(match.group(2))
        if isinstance(val, str) and k in ('form', 'status'):
            val = val.upper()
        entry[k] = val

    # Extract bare flag tokens (e.g., UNFORMATTED, FORMATTED, DELETE, TEMP, NEW/OLD/UNKNOWN)
    rem_parts: list[str] = []
    pos = 0
    for start, end in spans:
        if start > pos:
            rem_parts.append(body[pos:start])
        pos = end
    if pos < len(body):
        rem_parts.append(body[pos:])
    for tok in re.split(r'[\s,]+', ' '.join(rem_parts)):
        utok = tok.strip().upper()
        if not utok:
            continue
        if utok in ('UNFORMATTED', 'FORMATTED'):
            entry['form'] = utok
        elif utok in ('NEW', 'OLD', 'UNKNOWN'):
            entry['status'] = utok
        elif utok in ('DELETE', 'TEMP'):
            entry[utok.lower()] = True
    return entry


def _parse_geomcheck_statement(body: str, geomcheck: dict[str, Any]) -> None:
    """Parses a ``GEOMCHECK`` statement body into ``geomcheck``."""
    rest = re.sub(r'\s*=\s*', '=', body.strip())
    if not rest:
        return
    for tok in re.split(r'[\s,]+', rest):
        if not tok:
            continue
        if '=' in tok:
            k_raw, v_raw = tok.split('=', 1)
            k = k_raw.strip().upper()
            v = _cast_system_value(v_raw.strip())
            if isinstance(v, str):
                v = v.upper()
            geomcheck[k] = v
        else:
            utok = tok.upper()
            if utok in ('INFORM', 'WARN', 'FATAL'):
                geomcheck['MSGTYPE'] = utok
            else:
                geomcheck[utok] = True


def parse_fms_and_exec_control(
        system_command_lines: list[str],
        executive_control_lines: Optional[list[str]]=None,
        log: Any=None,
        ) -> tuple[list[dict[str, Any]], dict[str, Any], list[int], bool]:
    """
    Best-effort parser for FMS and Executive Control statements:
    ``ASSIGN``, ``GEOMCHECK``, ``DIAG``, and ``RESTART``. Guaranteed not to crash.

    Returns
    -------
    system_assigns : list[dict[str, Any]]
        Parsed ``ASSIGN`` entries (e.g., ``{'type': 'OUTPUT4', 'filename': 'kt.op4',
        'unit': 25, 'form': 'UNFORMATTED'}``).
    geomcheck : dict[str, Any]
        Parsed ``GEOMCHECK`` flags and element quality tolerances.
    diag : list[int]
        Sorted unique ``DIAG`` integer flags.
    is_restart : bool
        True when a ``RESTART`` statement is present.
    """
    system_assigns: list[dict[str, Any]] = []
    geomcheck: dict[str, Any] = {}
    diag_seen: set[int] = set()
    is_restart = False

    try:
        all_lines: list[str] = []
        if system_command_lines:
            all_lines.extend(system_command_lines)
        if executive_control_lines:
            all_lines.extend(executive_control_lines)

        cont_kind: Optional[str] = None
        cont_buf = ''

        def _flush_cont() -> None:
            nonlocal cont_kind, cont_buf
            if not cont_kind or not cont_buf:
                cont_kind = None
                cont_buf = ''
                return
            try:
                if cont_kind == 'ASSIGN':
                    parsed = _parse_assign_statement(cont_buf)
                    if parsed is not None:
                        system_assigns.append(parsed)
                elif cont_kind == 'GEOMCHECK':
                    _parse_geomcheck_statement(cont_buf, geomcheck)
            except Exception as exc:  # pragma: no cover
                if log is not None:
                    log.warning(f'Failed parsing {cont_kind} line {cont_buf!r}: {exc}')
            cont_kind = None
            cont_buf = ''

        for raw_line in all_lines:
            if not isinstance(raw_line, str):
                continue
            try:
                code_line = _strip_nastran_comment(raw_line).strip()
                if not code_line:
                    continue
                uline = code_line.upper()

                if cont_kind is not None:
                    cont_buf += ' ' + code_line
                    if not code_line.endswith(','):
                        _flush_cont()
                    continue

                if uline.startswith(('ASSIGN ', 'ASSIGN\t', 'ASSIGN,')):
                    body = code_line[6:].lstrip(' \t,')
                    if body.endswith(','):
                        cont_kind = 'ASSIGN'
                        cont_buf = body
                    else:
                        parsed = _parse_assign_statement(body)
                        if parsed is not None:
                            system_assigns.append(parsed)

                elif uline == 'GEOMCHECK' or uline.startswith(('GEOMCHECK ', 'GEOMCHECK\t', 'GEOMCHECK,')):
                    body = code_line[9:].lstrip(' \t,')
                    if body.endswith(','):
                        cont_kind = 'GEOMCHECK'
                        cont_buf = body
                    else:
                        _parse_geomcheck_statement(body, geomcheck)

                elif uline.startswith(('DIAG ', 'DIAG\t', 'DIAG,')):
                    body = code_line[4:].lstrip(' \t,')
                    for tok in re.split(r'[\s,]+', body):
                        if not tok:
                            continue
                        try:
                            dval = int(tok)
                        except ValueError:
                            continue
                        diag_seen.add(dval)

                elif uline == 'RESTART' or uline.startswith(('RESTART ', 'RESTART\t', 'RESTART,', 'RESTART=')):
                    is_restart = True
            except Exception as exc:  # pragma: no cover
                if log is not None:
                    log.warning(f'Failed parsing executive/FMS line {raw_line!r}: {exc}')
                cont_kind = None
                cont_buf = ''

        _flush_cont()
    except Exception as exc:  # pragma: no cover
        if log is not None:
            log.warning(f'Failed parsing FMS/executive control lines: {exc}')

    return system_assigns, geomcheck, sorted(diag_seen), is_restart


_DMAP_IO_OPS = ('OUTPUT4', 'INPUTT4', 'OUTPUT2', 'INPUTT2')


def parse_dmap_io_statements(system_dmap: dict[str, list[str]]) -> list[dict[str, Any]]:
    """
    Extracts ``OUTPUT4``, ``INPUTT4``, ``OUTPUT2``, and ``INPUTT2`` calls from
    ``model.system_dmap``.

    Returns a list of dicts with keys:
    ``module``, ``op``, ``matrices``, ``params``, ``unit``.
    """
    results: list[dict[str, Any]] = []
    if not system_dmap:
        return results
    for module, lines in system_dmap.items():
        for raw_line in lines:
            if not isinstance(raw_line, str):
                continue
            code = _strip_nastran_comment(raw_line).strip()
            if not code:
                continue
            ucode = code.upper()
            op = None
            for cand in _DMAP_IO_OPS:
                if ucode.startswith((cand + ' ', cand + '\t', cand + ',')):
                    op = cand
                    break
            if op is None:
                continue
            rest = code[len(op):].strip()
            if '//' in rest:
                db_part, param_part = rest.split('//', 1)
            else:
                db_part, param_part = rest, ''
            matrices = [
                tok.strip().upper()
                for tok in re.split(r'[,/]+', db_part)
                if tok.strip()
            ]
            params: list[int | float | str | None] = []
            if param_part.strip():
                for p in param_part.split('/'):
                    ps = p.strip()
                    params.append(_cast_system_value(ps) if ps else None)
            unit = abs(params[1]) if len(params) > 1 and isinstance(params[1], int) else None
            results.append({
                'module': module,
                'op': op,
                'matrices': matrices,
                'params': params,
                'unit': unit,
            })
    return results


def _parse_pynastran_header(line: str) -> tuple[Optional[str], Optional[str]]:
    """
    Parameters
    ----------
    line : str
        the line to parse (e.g., '$ pyNastran: version=NX')

    Returns
    -------
    key : str / None
        the key for the parameters
        str : valid (e.g., 'version')
        None : invalid
    value : str / None
        the key for the parameters
        str : valid (e.g., 'NX')
        None : invalid

    Search for data of the form:
        ..code-block :: python
            $ pyNastran: version=NX
            $ pyNastran: encoding=latin-1
            $ pyNastran: punch=True
            $ pyNastran: dumplines=True
            $ pyNastran: nnodes=10
            $ pyNastran: nelements=100
            $ pyNastran: skip_cards=PBEAM,CBEAM
            $ pyNastran: units=in,lb,s
            $ pyNastran: skip elements=12345,6,7,8

    If we find:
        ..code-block :: python
            $$ pyNastran: version=NX

    or a line without a valid pyNastran flag, we'll stop reading,
    even a valid header statement is on the following line.

    """
    lline = line[1:].lower().strip()
    if len(lline) == 0 or lline[0] == '$':
        key = None
        value = None
    elif 'pynastran' in lline:
        base, word = lline.split(':', 1)
        if base.strip() != 'pynastran':
            msg = 'unrecognized pyNastran marker\n'
            msg += f'line={line!r}'
            raise SyntaxError(msg)
        try:
            key, value = word.strip().split('=', 1)
        except ValueError:
            msg = (
                'expected header of the form:\n'
                '$ pyNastran: version=NX\n'
                '$ pyNastran: encoding=latin-1\n'
                '$ pyNastran: punch=True\n'
                '$ pyNastran: dumplines=True\n'
                '$ pyNastran: nnodes=10\n'
                '$ pyNastran: nelements=100\n'
                '$ pyNastran: skip_cards=PBEAM,CBEAM\n'
                '$ pyNastran: units=in,lb,s\n'
                '$ pyNastran: skip elements=12345,6,7,8\n'
            )
            raise SyntaxError(msg)
        key = key.strip()
        value = value.strip()
        if key in EXPECTED_HEADER_KEYS_CHECK:
            assert ' ' not in value, 'value=%r' % value
        elif key in EXPECTED_HEADER_KEYS_NO_CHECK:
            pass
        elif 'skip ' in key:
            pass
        else:
            msg = '\nunrecognized pyNastran key=%r type(key)=%s\n' % (key, type(key))
            msg += 'line=%r\n' % line
            msg += 'expected_keys = [%s]\n' % ', '.join(
                EXPECTED_HEADER_KEYS_CHECK + EXPECTED_HEADER_KEYS_NO_CHECK)
            msg += 'type(key0) = %s' % type(EXPECTED_HEADER_KEYS_CHECK[0])
            print(msg)
            raise KeyError(msg)
    else:
        key = None
        value = None
    return key, value


# def clean_empty_lines(lines: list[str]) -> list[str]:
#     """
#     Removes leading and trailing empty lines
#     don't remove internally blank lines
#     """
#     found_lines = False
#     if len(lines) < 2:
#         return lines
#
#     for i, line in enumerate(lines):
#         if not found_lines and line:
#             found_lines = True
#             n1 = i
#             n2 = i + 1
#         elif found_lines and line:
#             n2 = i + 1
#     lines2 = lines[n1:n2]
#     return lines2


def print_filename(filename: PathLike | StringIO,
                   relpath: bool=True) -> str:
    """
    Takes a path such as C:/work/fem.bdf and locates the file using
    relative paths.  If it's on another drive, the path is not modified.

    Parameters
    ----------
    filename : str
        a filename string
    relpath: bool; default=True
       should the relative path be returned

    Returns
    -------
    filename_string : str
        a shortened representation of the filename

    """
    if isinstance(filename, StringIO):
        return '<StringIO>'
    drive_letter = os.path.splitdrive(os.path.abspath(filename))[0]
    if drive_letter == os.path.splitdrive(os.curdir)[0] and relpath:
        return os.path.relpath(filename)
    return filename


def _parse_dynamic_syntax(key: str,
                          dict_of_vars: dict[str, int | float | str],
                          log: Any) -> int | float | str:
    """
    Applies the dynamic syntax for %varName

    Parameters
    ----------
    key : str
        the uppercased key

    Returns
    -------
    value : int/float/str
        the dynamic value defined by dict_of_vars

    .. seealso:: :func: `set_dynamic_syntax`

    """
    key = key.strip()[1:]
    log.debug("dynamic key = %r" % key)
    #dict_of_vars = {'P5':0.5,'ONEK':1000.}
    if key not in dict_of_vars:
        msg = "key=%r not found in keys=%s" % (key, dict_of_vars.keys())
        raise KeyError(msg)
    return dict_of_vars[key]


def _get_card_name(lines: list[str], active_filename: str) -> Optional[str]:
    """
    Returns the name of the card defined by the provided lines

    Parameters
    ----------
    lines : list[str]
        the lines of the card

    Returns
    -------
    card_name : str
        the name of the card

    """
    card_name = lines[0][:8].rstrip('\t, ').split(',')[0].split('\t')[0].strip('*\t ')
    if len(card_name) == 0:
        return None
    if ' ' in card_name or len(card_name) == 0:
        msg = 'card_name=%r\nline=%r in filename=%r is invalid' \
              % (card_name, lines[0], active_filename)
        print(msg)
        raise CardParseSyntaxError(msg)
    return card_name.upper()


DMIG_FAST_CARDS = frozenset(('DMIG', 'DMIJ', 'DMIJI', 'DMIK'))


def try_defer_dmig_raw(model: BDF, card_name: str,
                       card_lines: list[str], comment: str) -> bool:
    """Fast-path deferral of fixed-field DMIG/DMIJ/DMIJI/DMIK column cards.

    Returns True if the card was deferred directly into ``model._dmig_temp``
    without constructing a BDFCard; returns False for header cards (field2 == '0'),
    UACCEL, free-field (comma/tab), or malformed cards so the caller falls back
    to standard ``add_card``.
    """
    line0 = card_lines[0]
    if ',' in line0 or '\t' in line0:
        return False
    if '*' in line0[:8]:
        name = line0[8:24].strip().upper()
        field2 = line0[24:40].strip()
    else:
        name = line0[8:16].strip().upper()
        field2 = line0[16:24].strip()
    if not name or name == 'UACCEL' or not field2 or field2 == '0':
        return False
    model.increase_card_count(card_name)
    model._dmig_temp[name].append((card_name, card_lines, comment))
    return True


def fill_dmigs(model: BDF) -> None:
    """fills the DMIx cards with the column data that's been stored"""
    for name, card_comments in model._dmig_temp.items():
        first = card_comments[0]
        if len(first) == 3:
            card_name = first[0]
        else:
            card0, unused_comment0 = first
            card_name = card0[0]
        card_name = card_name.rstrip(' *').upper()

        # dmig, dmi, dmij, dmiji, dmik, dmiax
        try:
            card_dict = getattr(model, card_name.lower())
        except AttributeError:
            raise AttributeError(f'No slot to store {card_name.lower()}')

        # find the header for the MGG matrix (or other)
        try:
            card = card_dict[name]
        except KeyError:
            raise KeyError(f'No matrix header for {card_name}: {name}')

        def _fallback(card_lines: list[str], comment: str,
                      _card=card, _card_name=card_name) -> None:
            card_obj, _ = model.create_card_object(
                card_lines, _card_name, is_list=False, has_none=False)
            model.card_count[_card_name] -= 1
            _card._add_column(card_obj, comment=comment)

        raw_batch: list[tuple[list[str], str]] = []
        for item in card_comments:
            if len(item) == 3:
                raw_batch.append((item[1], item[2]))
            else:
                if raw_batch:
                    card._add_columns_raw(raw_batch, _fallback)
                    raw_batch.clear()
                if hasattr(card, 'GCi') and not isinstance(card.GCi, list):
                    card.GCi = card.GCi.tolist()
                    card.GCj = card.GCj.tolist()
                    card.Real = card.Real.tolist()
                    if card.is_complex:
                        card.Complex = card.Complex.tolist()
                card_obj, comment = item
                card._add_column(card_obj, comment=comment)
        if raw_batch:
            card._add_columns_raw(raw_batch, _fallback)
        card.finalize()

    # empty the _dmig_temp variable
    model._dmig_temp = defaultdict(list)


def _prep_comment(comment: str) -> str:
    """cleans up the comment"""
    return comment.rstrip()
    # print('comment = %r' % comment)
    # comment = '  this\n  is\n  a comment\n'
    # print(comment.rstrip('\n').split('\n'))
    # sline = [comment[1:] if len(comment) and comment[0] == ' ' else comment
    #          for comment in comment.rstrip().split('\n')]
    # print('sline = ', sline)


def sorteddict(mydict: dict, sort_cards: bool):
    if sort_cards:
        return sorted(mydict.items())
    return mydict.items()
