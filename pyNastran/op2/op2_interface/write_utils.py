"""
Defines methods for the op2 & hdf5 writer
"""
import re
import sys
from struct import Struct, pack
from typing import Any, BinaryIO, TextIO

import numpy as np
#from pyNastran.utils.numpy_utils import integer_float_types


class TrashWriter:
    """A do-nothing file: the OP2 writer's ASCII debug stream when it is not wanted."""
    def __init__(self, *args, **kwargs):
        pass

    def write(self, data):
        pass

    def close(self):
        pass


def write_caller(fascii: TextIO, obj: Any, method: str) -> None:
    """
    Writes ``<class>.<method>: <caller of method>`` to the ASCII debug stream.

    Notes
    -----
    Skipped for a TrashWriter (the usual case): the stream is only for
    debugging, and this runs per table per time step. ``sys._getframe`` is
    used instead of ``inspect.getouterframes``, which reads source files
    (~30 ms per call; 12 minutes for a 3001-step transient OP2).
    """
    if isinstance(fascii, TrashWriter):
        return
    caller_name = sys._getframe(2).f_code.co_name
    fascii.write(f'{obj.__class__.__name__}.{method}: {caller_name}\n')


def set_table3_field(str_fields, ifield: int, value):
    """
    ifield is 1 based
    """
    return str_fields[:ifield-1] + value + str_fields[ifield:]

def _write_markers(op2_file: BinaryIO, fascii: TextIO, markers):
    """
    writes pairs of markers

    Parameters
    ----------
    op2_file : file
        the op2 file object
    markers : list[int]
        a set of 3 markers such as [-3, 1, 0] will write as
        [4, -3, 4, 4, 1, 4, 4, 0, 4]
    """
    out = []
    n = 0
    for marker in markers:
        out += [4, marker, 4]
        n += 3
        fascii.write(f'marker = [4, {marker:d}, 4]\n')
    op2_file.write(pack(b'<%ii' % n, *out))


def write_table_header(op2_file: BinaryIO, fascii: TextIO, table_name: str):
    """
    Writes the beginning of an op2 table

    Parameters
    ----------
    op2_file : file
        the op2 file object
    table_name : str
        the table name to write
    """
    table0 = [
        4, 2, 4,
        8, table_name.encode('ascii'), 8,
        #4, 0, 4,
    ]
    assert len(table_name) == 8, table_name
    table0_format = '<4i 8s i'
    struct_table = Struct(table0_format)
    op2_file.write(struct_table.pack(*table0))
    fascii.write('write_table_header: %s header0 = %s\n' % (table_name, table0))


#: 64-bit (size=8) writing: markers/record lengths stay 4-byte ints (in bytes),
#: values are 8-byte (int64/float64), and strings are NX "interlaced"
#: (each 4 characters are followed by 4 spaces); see reshape_bytes_block
FDTYPE8 = np.dtype('<f8')


def interlace_bytes(value: bytes) -> bytes:
    """
    Converts a 32-bit OP2 string to the NX 64-bit form

    >>> interlace_bytes(b'OUGV1   ')
    b'OUGV    1       '
    """
    assert len(value) % 4 == 0, value
    return b''.join(value[i:i+4] + b'    ' for i in range(0, len(value), 4))


def pack_markers(markers: list[int], size: int=4) -> bytes:
    """
    Packs markers: [-3, 1] -> [4, -3, 4, 4, 1, 4] (size=4) or
    [8, -3, 8, 8, 1, 8] with 4-byte lengths and 8-byte values (size=8)
    """
    if size == 4:
        values = []
        for marker in markers:
            values.extend([4, marker, 4])
        return pack(b'<%ii' % len(values), *values)
    assert size == 8, size
    values = []
    for marker in markers:
        values.extend([8, marker, 8])
    return pack(b'<' + b'iqi' * len(markers), *values)


def pack_record(fmt: bytes, values: list[Any], size: int=4) -> bytes:
    """
    Packs a Fortran record: [nbytes, values, nbytes]

    Parameters
    ----------
    fmt : bytes
        the 32-bit struct format (e.g., b'8s 5i' or b'50i 128s 128s 128s');
        only i/f/s codes are supported
    values : list[Any]
        the values; strings are bytes with a length that's a multiple of 4
    size : int
        4: as is
        8: i -> q, f -> d, Ns -> interlaced 2Ns

    """
    tokens = re.findall(rb'(\d*)([ifs])', fmt)
    if size == 4:
        fmt4 = b'<' + b''.join(count + code for count, code in tokens)
        data = pack(fmt4, *values)
    else:
        assert size == 8, size
        fmt8 = [b'<']
        values8 = []
        ivalue = 0
        for count_bytes, code in tokens:
            count = int(count_bytes) if count_bytes else 1
            if code == b's':
                value = values[ivalue]
                assert len(value) == count, (count, value)
                fmt8.append(b'%ds' % (2 * count))
                values8.append(interlace_bytes(value))
                ivalue += 1
            else:
                fmt8.append(count_bytes + (b'q' if code == b'i' else b'd'))
                values8.extend(values[ivalue:ivalue+count])
                ivalue += count
        assert ivalue == len(values), (ivalue, len(values))
        data = pack(b''.join(fmt8), *values8)
    nbytes = pack(b'<i', len(data))
    return nbytes + data + nbytes


_FMT_TOKEN = re.compile(rb'(\d*)([ifsdqx])')


class Struct8:
    """
    A ``struct.Struct`` look-alike that packs a 32-bit OP2 format as 64-bit
    (size=8): i -> q, f -> d, Ns -> interlaced 2Ns; d/q/x are unchanged
    (a double is 8 bytes in both formats).

    Notes
    -----
    Strings must be bytes with a length that's a multiple of 4 (OP2 words);
    each 4 characters are followed by 4 spaces (see interlace_bytes).
    """
    def __init__(self, fmt: bytes | str):
        if isinstance(fmt, str):
            fmt = fmt.encode('ascii')
        endian = b'<'
        if fmt[:1] in (b'<', b'>', b'=', b'!', b'@'):
            assert fmt[:1] in (b'<', b'='), f'64-bit OP2 writing is little endian; fmt={fmt!r}'
            fmt = fmt[1:]
        fmt8 = [endian]
        #: (value index, nchars) of the strings
        self._istrings: list[int] = []
        ivalue = 0
        for count_bytes, code in _FMT_TOKEN.findall(fmt):
            count = int(count_bytes) if count_bytes else 1
            if code == b's':
                assert count % 4 == 0, f'strings must be a multiple of 4 characters; fmt={fmt!r}'
                fmt8.append(b'%ds' % (2 * count))
                self._istrings.append(ivalue)
                ivalue += 1
            elif code == b'x':
                fmt8.append(b'%dx' % (2 * count))
            else:
                code8 = {b'i': b'q', b'f': b'd'}.get(code, code)
                fmt8.append(count_bytes + code8)
                ivalue += count
        self._struct = Struct(b''.join(fmt8))
        self.format = self._struct.format
        self.size = self._struct.size

    def pack(self, *values) -> bytes:
        """packs the values (strings are interlaced)"""
        if self._istrings:
            values = list(values)
            for ivalue in self._istrings:
                value = values[ivalue]
                if isinstance(value, str):
                    value = value.encode('latin1')
                values[ivalue] = interlace_bytes(value)
        return self._struct.pack(*values)


def struct_size(fmt: bytes | str, size: int=4) -> Struct | Struct8:
    """
    Gets a Struct for a 32-bit OP2 format that writes ``size`` byte words

    >>> struct_size(b'<ii 3f 3i', 8).size
    64
    """
    if size == 4:
        return Struct(fmt)
    assert size == 8, size
    return Struct8(fmt)


def pack_size(fmt: bytes | str, size: int, *values) -> bytes:
    """``struct.pack`` for a 32-bit OP2 format that writes ``size`` byte words"""
    return struct_size(fmt, size).pack(*values)


def pack_table4_header(itable: int, ntotal: int, size: int=4) -> bytes:
    """
    Packs the markers before a table 4 data record and its leading length:
    [itable, 1, 0, ntotal] + nbytes; ntotal is the number of words
    """
    return pack_markers([itable, 1, 0, ntotal], size) + pack(b'<i', size * ntotal)


def ints_as_float64(int_array: np.ndarray) -> np.ndarray:
    """views ints as float64 words for a 64-bit (size=8) record"""
    return np.ascontiguousarray(int_array, dtype='<i8').view(FDTYPE8)


def view_ints_as_fdtype(int_array: np.ndarray, fdtype, size: int=4) -> np.ndarray:
    """
    views ints as float words: size=4 -> view_idtype_as_fdtype; size=8 -> int64 as float64
    """
    if size == 4:
        return view_idtype_as_fdtype(int_array, fdtype)
    assert fdtype == FDTYPE8, fdtype
    return ints_as_float64(int_array)


def strings_as_float64(str_array: np.ndarray, nchars: int) -> np.ndarray:
    """
    views strings (e.g., 'CEN/' or element names) as float64 words for a
    64-bit (size=8) record: (n,) -> (n, nchars//4)
    """
    assert nchars % 4 == 0, nchars
    if str_array.dtype.kind == 'U':
        str_array = np.char.encode(str_array, 'latin1')
    bytes_array = np.char.ljust(str_array, nchars).astype(f'S{nchars}')
    words = np.frombuffer(bytes_array.tobytes(), dtype='S4').reshape(len(str_array), nchars // 4)
    words8 = np.char.add(words, b'    ').astype('S8')
    return np.frombuffer(words8.tobytes(), dtype=FDTYPE8).reshape(words.shape)


def to_column_bytes(data_list: list[np.ndarray], dtype_out: str,
                    debug: bool=False) -> np.ndarray:
    """
    Takes an stackable numpy array of mixed types (e.g., ints/strings)
    and casts them to the appropriate output datatype
    (typically float32/float64).

    An array is stackable if it's the same shape (e.g., ints/floats).  This
    requirement is a bit looser for strings (4 characters per 32-bit float)
    """
    #shape = data_list[0].shape
    for i, datai in enumerate(data_list):
        #if isinstance(datai, bytes):
            ##print('bytes')
            #data_list[i] = np.frombuffer(datai, dtype=dtype_out)
        if datai.dtype != dtype_out:
            #print(datai.dtype, dtype_out)
            data_list[i] = view_dtype(datai, dtype_out)  # TODO: is this faster/correct?
            #data_list[i] = datai.view(dtype_out)  # TODO: is this faster/correct?
            #data_list[i] = np.frombuffer(datai.tobytes(), dtype=dtype_out)
        elif debug:
            #print('floats...')
            print(datai.shape)
        if debug:
            print(data_list[i].shape)
    try:
        out = np.column_stack(data_list)
    except ValueError:
        for i, datai in enumerate(data_list):
            print(i, datai.shape)
        raise
    return out

def get_complex_fdtype(dtype):
    """complex64 -> float32; complex128 -> float64"""
    if dtype.itemsize == 8:
        return np.float32(1).dtype
    return np.float64(1).dtype # 8

def view_idtype_as_fdtype(int_array: np.ndarray, fdtype: str) -> np.ndarray:
    """
    If we're downcasting from int64 to float32, we can't directly go to float32.
    We need to first go to int32, then to float32.
    """
    if int_array.dtype == np.int64:
        int_array = view_dtype(int_array.astype('int32'), fdtype)
    else:
        #print(f'array_obj.dtype.itemsize={nodedevice_gridtype.dtype.itemsize} dtype.itemsize={fdtype.itemsize}')
        int_array = view_dtype(int_array, fdtype)
    return int_array

def view_dtype(array_obj: np.ndarray, dtype) -> np.ndarray:
    """handles downcasting data"""
    if array_obj.dtype.itemsize == dtype.itemsize:
        return array_obj.view(dtype)
    return array_obj.astype(dtype)


def get_title_subtitle_label(title: str,
                             subtitle: str,
                             label: str,
                             superelement_adaptivity_index: str='',
                             ) -> tuple[bytes, bytes, bytes]:
    """
    TODO: subtitle is missing
      superelement_adaptivity_index
    """
    title_out = b'%-128s' % title.encode('ascii')
    #subtitle_out = b'%-128s' % subtitle.encode('ascii')
    subtitle_out = _write_subtitle_adaptivity_index(
        subtitle, superelement=superelement_adaptivity_index,
        adaptivity_index='')
    label_out = b'%-128s' % label.encode('ascii')

    assert len(title_out) == 128, len(title_out)
    assert len(subtitle_out) == 128, len(subtitle_out)
    assert len(label_out) == 128, len(label_out)
    return title_out, subtitle_out, label_out


def _write_subtitle_adaptivity_index(
        subtitle: str | bytes,
        superelement: int | str | None='',
        adaptivity_index: int | str='') -> bytes:
    """
    Builds the 128-character IDENT subtitle

    Parameters
    ----------
    subtitle : str | bytes
        the subtitle (the reader may have appended '; ADAPTIVITY_INDEX=n',
        which is removed)
    superelement : int | str
        the superelement_adaptivity_index of the result:
        'SUPERELEMENT 0', 'SUPERELEMENT 0, 1', 'ADAPTIVITY_INDEX=1',
        'SUPERELEMENT 0; ADAPTIVITY_INDEX=1' or ''
    adaptivity_index : int | str
        the adaptivity index (overrides the one in superelement)

    Returns
    -------
    subtitle_out : bytes
        subtitle (67) + adaptivity index (32) + superelement (29)

    Notes
    -----
    The layout matches the reader (op2_common: subtitle[:67],
    subtitle[67:99] and subtitle[99:]).
    """
    if isinstance(subtitle, bytes):
        subtitle = subtitle.decode('ascii')
    if superelement is None:
        superelement = ''
    elif isinstance(superelement, int):
        superelement = f'SUPERELEMENT {superelement:d}'

    # split 'SUPERELEMENT 0; ADAPTIVITY_INDEX=1' into its parts
    superelement_str = ''
    for part in superelement.split(';'):
        part = part.strip()
        if part.startswith('ADAPTIVITY_INDEX='):
            if adaptivity_index in {'', None}:
                adaptivity_index = part[len('ADAPTIVITY_INDEX='):]
        elif part:
            if not part.startswith('SUPERELEMENT '):
                part = f'SUPERELEMENT {part}'
            superelement_str = part
    if adaptivity_index not in {'', None}:
        # the reader appends '; ADAPTIVITY_INDEX=n' to the subtitle
        suffix = f'; ADAPTIVITY_INDEX={int(adaptivity_index)}'
        if subtitle.endswith(suffix):
            subtitle = subtitle[:-len(suffix)]
        adaptivity_bytes = b'ADAPTIVITY INDEX=%7d' % int(adaptivity_index)
    else:
        adaptivity_bytes = b''

    subtitle_prefix = b'%-67s' % subtitle[:67].encode('ascii')
    assert len(subtitle_prefix) == 67, (len(subtitle_prefix), subtitle_prefix)
    # title + 'SUPERELEMENT 0, 1'
    # title + 'SUPERELEMENT 0 (id=2000)'
    super_bytes = superelement_str.encode('ascii')
    subtitle_out = b'%-67s%-32s%29s' % (subtitle_prefix, adaptivity_bytes, super_bytes)
    if len(subtitle_out) > 128:
        # subtitle (n=52) = 'TESTING OF ROTOR DYNAMICS MATH AND DMAP CAPABILITIES'
        raise RuntimeError(
            f'Too long (n={len(subtitle_out)}\n'
            f'subtitle    = {subtitle!r}\n'
            f'subtitle_prefix   (n={len(subtitle_prefix):d} = {subtitle_prefix!r}\n'
            f'adaptivity_bytes  (n={len(adaptivity_bytes):d} = {adaptivity_bytes!r}\n'
            f'super_bytes       (n={len(super_bytes):d} = {super_bytes!r}\n'
            f'out         = {subtitle_out!r}')
    return subtitle_out
