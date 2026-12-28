"""
NX Nastran acoustic result objects (SOL 108/111 frequency response):

 - AcousticResultArray        OACVELO, OACINT, OACPWR, OACPWRI, OACPWRT,
                              OACTRLS, OAPPSD, OERP, OERPEL
 - ContributionArray  OUGPC, OUGGC, OUGRC (panel/grid/reciprocal
                              contributions) and acoustic OUGMC (modal)
 - AcousticCouplingQuality    OACCQ (FEMAO)
 - FemaoMaxFrequency          OEFMXORD (FEMAO)
 - FemaoPerformance           OACPERF (FEMAO)

Both array classes are stored in SORT1 orientation, whatever the table's
sort: ``data[ifreq, iid, ...]``.  ``write_op2`` writes them back in the
table's original sort (``sort_method``).

"""
from __future__ import annotations
from struct import pack
from typing import BinaryIO, TextIO, TYPE_CHECKING

import numpy as np

from pyNastran.op2.result_objects.op2_objects import ScalarObject
from pyNastran.op2.op2_interface.write_utils import (
    write_caller, get_title_subtitle_label, interlace_bytes, pack_markers, pack_table4_header)
if TYPE_CHECKING:  # pragma: no cover
    from cpylog import SimpleLogger

TOTAL = b'TOTAL'

# table_code: column names
HEADERS = {
    53: ['vx', 'vy', 'vz'],                             # OACVELO
    54: ['ix', 'iy', 'iz'],                             # OACINT
    55: ['power'],                                      # OACPWR
    56: ['incident_power'],                             # OACPWRI
    57: ['transmitted_power'],                          # OACPWRT
    58: ['transmission_loss'],                          # OACTRLS
    655: ['power_psd'],                                 # OAPPSD
    69: ['erp', 'fraction', 'area', 'density'],         # OERP
    70: ['erp', 'density'],                             # OERPEL
}


def _align_records(records: list[tuple[float, np.ndarray, np.ndarray]],
                   ncol: int, dtype: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Stacks per-frequency records onto common ids.

    Parameters
    ----------
    records : list[(freq, ids, values)]
        ids : (nid,) int or |S8 array
        values : (nid, ncol) array

    Returns
    -------
    freqs : (nfreq,) float32 (float64 for float64/complex128 values)
    ids : (nid_all,) the union of the ids in first-seen order
    data : (nfreq, nid_all, ncol); NaN where a record skipped an id

    Notes
    -----
    Contribution tables are sorted by contribution size at each frequency
    (and TOPP/TOPG can drop ids), so the id order changes per record.
    """
    # the frequencies follow the precision of the values (float64 in a 64-bit OP2)
    dtype = np.dtype(dtype)
    is_double = dtype.itemsize >= (16 if dtype.kind == 'c' else 8)
    freq_dtype = np.float64 if is_double else np.float32
    freqs = np.unique(np.array([rec[0] for rec in records], dtype=freq_dtype))
    ids_list = []
    seen = set()
    for unused_freq, ids, unused_values in records:
        for idi in ids.tolist():
            if idi not in seen:
                seen.add(idi)
                ids_list.append(idi)
    ids_all = np.array(ids_list, dtype=records[0][1].dtype)
    id_index = {idi: i for i, idi in enumerate(ids_list)}

    data = np.full((len(freqs), len(ids_all), ncol), np.nan, dtype=dtype)
    for freq, ids, values in records:
        ifreq = np.searchsorted(freqs, freq_dtype(freq))
        iids = [id_index[idi] for idi in ids.tolist()]
        data[ifreq, iids, :] = values
    return freqs, ids_all, data


def _align_sort2_records(records: list[tuple[int | bytes, np.ndarray, np.ndarray]],
                         ncol: int, dtype: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Stacks per-id SORT2 records onto common frequencies without splitting per frequency.

    Parameters
    ----------
    records : list[(idi, freqs, values)]
        idi : int or bytes
        freqs : (nfreq_i,) array
        values : (nfreq_i, ncol) array
    """
    dtype = np.dtype(dtype)
    is_double = dtype.itemsize >= (16 if dtype.kind == 'c' else 8)
    freq_dtype = np.float64 if is_double else np.float32
    freqs = np.unique(np.concatenate([np.asarray(rec[1], dtype=freq_dtype) for rec in records]))
    ids_list = []
    seen = set()
    for idi, unused_freqs, unused_values in records:
        idi_val = idi if isinstance(idi, bytes) else int(idi)
        if idi_val not in seen:
            seen.add(idi_val)
            ids_list.append(idi_val)
    id_dtype = '|S8' if isinstance(records[0][0], bytes) else 'int32'
    ids_all = np.array(ids_list, dtype=id_dtype)
    id_index = {idi: i for i, idi in enumerate(ids_list)}

    data = np.full((len(freqs), len(ids_all), ncol), np.nan, dtype=dtype)
    for idi, rec_freqs, values in records:
        idi_val = idi if isinstance(idi, bytes) else int(idi)
        iid = id_index[idi_val]
        rec_freqs_arr = np.asarray(rec_freqs, dtype=freq_dtype)
        if len(rec_freqs_arr) == len(freqs) and np.array_equal(rec_freqs_arr, freqs):
            data[:, iid, :] = values
        else:
            ifreqs = np.searchsorted(freqs, rec_freqs_arr)
            data[ifreqs, iid, :] = values
    return freqs, ids_all, data


def _int_float_dtypes(size: int) -> tuple[str, str]:
    """the OP2 word dtypes: (int32, float32) or (int64, float64) for size=8"""
    return ('int32', 'float32') if size == 4 else ('int64', 'float64')


def _panel_words(names: np.ndarray, size: int=4) -> np.ndarray:
    """
    Packs panel names into 2 int32 (int64 for size=8) words per name

    Notes
    -----
    The reader maps NX's '0       ' TOTAL row to b'TOTAL'; this undoes it.
    size=8 names are interlaced ('ABCD    EFGH    ').
    """
    names8 = [b'%-8s' % (b'0' if name == TOTAL else name.strip()) for name in names.tolist()]
    if size == 8:
        names8 = [interlace_bytes(name) for name in names8]
    idtype = _int_float_dtypes(size)[0]
    return np.frombuffer(b''.join(names8), dtype=idtype).reshape(len(names8), 2)


def _new_ident(size: int=4) -> tuple[np.ndarray, np.ndarray]:
    """the 50 word IDENT record as int32 (int64) and a float32 (float64) view of it"""
    idtype, fdtype = _int_float_dtypes(size)
    ints = np.zeros(50, dtype=idtype)
    return ints, ints.view(fdtype)


def _new_record(nrows: int, nwide: int, size: int=4) -> tuple[np.ndarray, np.ndarray]:
    """a DATA record as int32 (int64) and a float32 (float64) view of it"""
    idtype, fdtype = _int_float_dtypes(size)
    ints = np.zeros((nrows, nwide), dtype=idtype)
    return ints, ints.view(fdtype)


def _split_complex(values: np.ndarray) -> np.ndarray:
    """(n, ncol) values -> (n, ncol) real or (n, 2*ncol) [real, imag]"""
    if np.iscomplexobj(values):
        return np.hstack([values.real, values.imag])
    return values


class AcousticArrayBase(ScalarObject):
    """common SORT1/SORT2 record handling"""
    def __init__(self, data_code: dict, is_sort1: bool, isubcase: int, dt):
        self.nonlinear_factor = np.nan
        self.table_name = None
        self.approach_code = None
        self.analysis_code = None
        ScalarObject.__init__(self, data_code, isubcase, apply_data_code=True)
        self.ntotal = 0
        self.ntimes = 0
        self.freqs = np.zeros(0, dtype='float32')
        self.ids = np.zeros(0, dtype='int32')
        self.data = np.zeros((0, 0, 0), dtype='float32')
        self._records = []
        self._sort2_records = []

    @property
    def is_real(self) -> bool:
        return not np.iscomplexobj(self.data)

    @property
    def is_complex(self) -> bool:
        return np.iscomplexobj(self.data)

    def _eq_arrays(self, table) -> bool:
        assert self.class_name == table.class_name, (self.class_name, table.class_name)
        assert self.table_name == table.table_name, (self.table_name, table.table_name)
        assert np.array_equal(self.freqs, table.freqs), (self.freqs, table.freqs)
        assert np.array_equal(self.ids, table.ids), (self.ids, table.ids)
        assert self.data.shape == table.data.shape, (self.data.shape, table.data.shape)
        assert np.allclose(self.data, table.data, equal_nan=True), self.table_name
        return True

    def _id_strings(self) -> list[str]:
        if self.ids.dtype.kind == 'S':
            return [idi.decode('latin1').strip() for idi in self.ids]
        return [str(idi) for idi in self.ids]

    @property
    def _tcode(self) -> int:
        """IDENT word 2: sort_code * 1000 + table_code"""
        tcode = getattr(self, 'tCode', None)
        if tcode is None:
            # SORT2 needs sort_code 2 (real) or 3 (complex); see _function1
            sort_code = (3 if self.is_complex else 2) if self.sort_method == 2 else 0
            tcode = sort_code * 1000 + self.table_code
        return tcode

    def _write_ident_data(self, op2_file: BinaryIO, fascii: TextIO,
                          itable: int, new_result: bool,
                          ident: np.ndarray, record: np.ndarray,
                          endian: bytes, size: int=4) -> int:
        """
        Writes one IDENT (table 3) / DATA (table 4) pair.

        Fills IDENT words 1, 2, 4, 9 (if unset), 10 and the title, subtitle,
        label.  Returns the updated itable.
        """
        nrows, nwide = record.shape
        ident[0] = self.approach_code
        ident[1] = self._tcode
        ident[3] = self.isubcase
        if ident[8] == 0:
            ident[8] = getattr(self, 'format_code', 2 if self.is_complex else 1)
        ident[9] = nwide
        idtype = _int_float_dtypes(size)[0]
        dtype = np.dtype(idtype).newbyteorder(endian.decode('latin1'))
        title, subtitle, label = get_title_subtitle_label(
            self.title, self.subtitle, self.label,
            getattr(self, 'superelement_adaptivity_index', ''))
        if size == 8:
            assert endian == b'<', endian
            title, subtitle, label = (interlace_bytes(title), interlace_bytes(subtitle),
                                      interlace_bytes(label))

        # table 3
        if new_result and itable != -3:
            header = [4, 146, 4]
        else:
            header = [4, itable, 4,
                      4, 1, 4,
                      4, 0, 4,
                      4, 146, 4]
        if size == 4:
            fmt = endian + b'%ii' % len(header)
            op2_file.write(pack(fmt, *header))
        else:
            op2_file.write(pack_markers(header[1::3], size))
        op2_file.write(pack(endian + b'i', 146 * size))
        op2_file.write(ident.astype(dtype).tobytes() + title + subtitle + label)
        op2_file.write(pack(endian + b'i', 146 * size))
        fascii.write(f'{self.table_name_str} ident = {ident.tolist()}\n')

        # table 4
        itable -= 1
        ntotal = nrows * nwide
        header = [4, itable, 4,
                  4, 1, 4,
                  4, 0, 4,
                  4, ntotal, 4,
                  4 * ntotal]
        if size == 4:
            op2_file.write(pack(endian + b'%ii' % len(header), *header))
        else:
            op2_file.write(pack_table4_header(itable, ntotal, size))
        op2_file.write(record.astype(dtype).tobytes())
        op2_file.write(pack(endian + b'i', size * ntotal))
        fascii.write(f'r4 [4, {itable:d}, 4]; nrows={nrows} nwide={nwide}\n')
        itable -= 1
        return itable

    def export_to_hdf5(self, group, log: SimpleLogger) -> None:
        """exports the object to HDF5 format (the list of records is skipped)"""
        assert len(self._records) == 0 and len(self._sort2_records) == 0, 'call finalize first'
        super().export_to_hdf5(group, log)

    def write_f06(self, f06_file, header=None, page_stamp: str='PAGE %s',
                  page_num: int=1, is_mag_phase: bool=False, is_sort1: bool=True) -> int:
        """writes a simple real/imaginary listing (not the NX f06 format)"""
        f06_file.write(f'{self.table_name_str} - {self.class_name}; subcase={self.isubcase}\n')
        headers = ', '.join(self.headers)
        f06_file.write(f'  freq, id, [{headers}]\n')
        id_strings = self._id_strings()
        for freq, datai in zip(self.freqs, self.data.reshape(len(self.freqs), len(self.ids), -1)):
            for idi, row in zip(id_strings, datai):
                values = '  '.join(f'{value:13.6e}' for value in row)
                f06_file.write(f'  {freq:13.6e}  {idi:>8}  {values}\n')
        f06_file.write(page_stamp % page_num + '\n')
        return page_num + 1


class AcousticResultArray(AcousticArrayBase):
    """
    A frequency response table with one row per id (grid, microphone
    GROUP/AMLREG, element or panel name) and ``headers`` columns.

    Attributes
    ----------
    freqs : (nfreq,) float32
    ids : (nid,) int32, or |S8 for panel names (b'TOTAL' for the total)
    data : (nfreq, nid, ncol) float32/complex64
        NaN where NX didn't write a value
    headers : list[str]
        the column names
    element_type : int
        OERPEL element type (33 = CQUAD4, 74 = CTRIA3) when every element
        has the same type; 0 otherwise (mixed types or not OERPEL)
    element_types : (nid,) int32
        OERPEL element type per id (NX writes one subtable per element
        type); empty otherwise
    random_id : int
        the RANDOM id for OAPPSD/OACPWR*; 0 otherwise

    """
    def __init__(self, data_code: dict, is_sort1: bool, isubcase: int, dt):
        AcousticArrayBase.__init__(self, data_code, is_sort1, isubcase, dt)
        self.headers = HEADERS[self.table_code]
        self.element_type = 0
        self.element_types = np.zeros(0, dtype='int32')
        self._element_type_by_id: dict[int, int] = {}
        self.random_id = 0

    def add_sort1(self, freq: float, ids: np.ndarray, values: np.ndarray) -> None:
        """adds a SORT1 record: one frequency, many ids"""
        self._records.append((freq, ids, values))

    def add_element_type(self, element_type: int, ids) -> None:
        """OERPEL: records the element type of an element subtable"""
        for eid in np.atleast_1d(ids).tolist():
            self._element_type_by_id[eid] = element_type

    def add_sort2(self, idi, freqs: np.ndarray, values: np.ndarray) -> None:
        """adds a SORT2 record: one id, many frequencies"""
        self._sort2_records.append((idi, freqs, values))

    def finalize(self) -> None:
        """stacks the records into freqs/ids/data"""
        if len(self._records) == 0 and len(self._sort2_records) == 0:
            return
        if self._sort2_records and not self._records:
            dtype = self._sort2_records[0][2].dtype
            ncol = self._sort2_records[0][2].shape[1]
            self.freqs, self.ids, self.data = _align_sort2_records(self._sort2_records, ncol, dtype)
        else:
            if self._sort2_records:
                for idi, freqs, values in self._sort2_records:
                    ids = np.array([idi], dtype=self.ids.dtype if not isinstance(idi, bytes) else '|S8')
                    for freq, value in zip(freqs, values):
                        self._records.append((freq, ids, value.reshape(1, -1)))
            dtype = self._records[0][2].dtype
            ncol = self._records[0][2].shape[1]
            self.freqs, self.ids, self.data = _align_records(self._records, ncol, dtype)
        if self._element_type_by_id:
            self.element_types = np.array([self._element_type_by_id[eid]
                                           for eid in self.ids.tolist()], dtype='int32')
            types = np.unique(self.element_types)
            self.element_type = int(types[0]) if len(types) == 1 else 0
        self.ntimes = len(self.freqs)
        self.ntotal = len(self.ids)
        self.is_built = True
        self._records = []
        self._sort2_records = []

    def __eq__(self, table) -> bool:  # pragma: no cover
        return self._eq_arrays(table)

    def write_op2(self, op2_file: BinaryIO, fascii: TextIO, itable: int,
                  new_result: bool, date, is_mag_phase: bool=False,
                  endian: bytes=b'<', size: int=4) -> int:
        """
        Writes the table in its original sort (see oac.OAC._read_oac_4 for
        the layouts).

        Notes
        -----
        - Ids/frequencies that NX didn't write (NaN) are skipped.
        - OERPEL is written as one subtable per element type.
        - IDENT word 3 is written as 0 except for OERPEL (element type).
        """
        write_caller(fascii, self, 'write_op2')
        if itable == -1:
            self._write_table_header(op2_file, fascii, date, size=size)
            itable = -3

        table_code = self.table_code
        is_sort1 = self.sort_method == 1
        is_name = self.ids.dtype.kind == 'S'
        if is_name and table_code != 69:
            raise NotImplementedError(f'panel names in {self.table_name_str}')
        is_valid = ~np.isnan(self.data).all(axis=2)  # (nfreq, nid)

        # OERPEL: one subtable per element type
        if table_code == 70:
            element_types = (self.element_types if len(self.element_types) else
                             np.full(len(self.ids), self.element_type, dtype='int32'))
            groups = [(int(etype), np.where(element_types == etype)[0])
                      for etype in np.unique(element_types)]
        else:
            groups = [(0, np.arange(len(self.ids)))]

        for int3, iids in groups:
            if is_sort1:
                for ifreq, freq in enumerate(self.freqs):
                    iidsi = iids[is_valid[ifreq, iids]]
                    if len(iidsi) == 0:
                        continue
                    ident, identf = _new_ident(size)
                    ident[2] = int3
                    identf[4] = freq
                    ident[6] = self.random_id
                    values = _split_complex(self.data[ifreq, iidsi, :])
                    nid_words = 2 if is_name else 1
                    record, recordf = _new_record(len(iidsi), nid_words + values.shape[1], size)
                    if is_name:
                        record[:, :2] = _panel_words(self.ids[iidsi], size)
                    else:
                        record[:, 0] = self.ids[iidsi]
                    recordf[:, nid_words:] = values
                    itable = self._write_ident_data(op2_file, fascii, itable, new_result,
                                                    ident, record, endian, size)
                    new_result = False
            else:
                for iid in iids:
                    ifreqs = np.where(is_valid[:, iid])[0]
                    if len(ifreqs) == 0:
                        continue
                    ident, identf = _new_ident(size)
                    ident[2] = int3
                    ident[6] = self.random_id
                    values = self.data[ifreqs, iid, :]
                    if table_code == 69:  # OERP: area goes in IDENT word 23
                        ident[4:6] = _panel_words(self.ids[[iid]], size)[0]
                        identf[22] = values[0, 2]
                        values = values[:, [0, 1, 3]]
                    else:
                        ident[4] = self.ids[iid]
                    values = _split_complex(values)
                    record, recordf = _new_record(len(ifreqs), 1 + values.shape[1], size)
                    recordf[:, 0] = self.freqs[ifreqs]
                    recordf[:, 1:] = values
                    itable = self._write_ident_data(op2_file, fascii, itable, new_result,
                                                    ident, record, endian, size)
                    new_result = False
        return itable

    def get_stats(self, short: bool=False) -> list[str]:
        msg = [f'  {self.class_name}[{self.isubcase}]; table_name={self.table_name_str!r}\n',
               f'  freqs: shape={self.freqs.shape}\n',
               f'  ids: shape={self.ids.shape} dtype={self.ids.dtype}\n',
               f'  data: [{", ".join(self.headers)}] shape={list(self.data.shape)} '
               f'dtype={self.data.dtype}\n']
        if short:
            return msg[:1]
        return msg

    def build_dataframe(self) -> None:
        """creates a pandas dataframe; index=(Freq, ID), columns=headers"""
        import pandas as pd
        nfreq, nid = self.data.shape[:2]
        index = pd.MultiIndex.from_arrays(
            [np.repeat(self.freqs, nid), np.tile(self._id_strings(), nfreq)],
            names=['Freq', 'ID'])
        self.data_frame = pd.DataFrame(self.data.reshape(nfreq * nid, -1),
                                       index=index, columns=self.headers)


class ContributionArray(AcousticArrayBase):
    """
    Panel (OUGPC), grid (OUGGC), reciprocal panel (OUGRC) or modal (OUGMC)
    contributions to one or more responses (SETMC).

    Attributes
    ----------
    responses : (nresponse, 2) int32
        [dof code (10*grid + component; 0 = pressure), contribution code]
        contribution code: +/-1 = absolute, +/-2 = normalized
        (OUGMC: 1/2 structural, 11/12 fluid)
    freqs : (nfreq,) float32
    ids : (nid,) int32 (grid or mode) or |S8 (panel); 0 or b'TOTAL' = total
    data : (nresponse, nfreq, nid) complex64
        NaN where a panel/grid wasn't written (TOPP/TOPG)
    id_freqs : (nid,) float32
        modal frequency for OUGMC; empty otherwise

    """
    def __init__(self, data_code: dict, is_sort1: bool, isubcase: int, dt):
        AcousticArrayBase.__init__(self, data_code, is_sort1, isubcase, dt)
        self.headers = ['contribution']
        self.responses = np.zeros((0, 2), dtype='int32')
        self.id_freqs = np.zeros(0, dtype='float32')
        self.data = np.zeros((0, 0, 0), dtype='complex64')
        self._id_freqs = {}

    def add_sort1(self, response: tuple[int, int], freq: float, ids: np.ndarray,
                  values: np.ndarray) -> None:
        """adds a SORT1 record: one response and frequency, many ids"""
        self._records.append((response, freq, ids, values))

    def add_sort2(self, response: tuple[int, int], idi, freqs: np.ndarray,
                  values: np.ndarray) -> None:
        """adds a SORT2 record: one response and id, many frequencies"""
        self._sort2_records.append((response, idi, freqs, values))

    def finalize(self) -> None:
        """stacks the records into responses/freqs/ids/data"""
        if len(self._records) == 0 and len(self._sort2_records) == 0:
            return
        if self._sort2_records and not self._records:
            responses = sorted({rec[0] for rec in self._sort2_records},
                               key=lambda r: (r[0], abs(r[1]), r[1]))
            cdtype = self._sort2_records[0][3].dtype  # complex64 (32-bit) or complex128 (64-bit)
            is_double = cdtype.itemsize >= 16
            freq_dtype = np.float64 if is_double else np.float32
            self.freqs = np.unique(np.concatenate(
                [np.asarray(rec[2], dtype=freq_dtype) for rec in self._sort2_records]))
            ids_list = []
            seen = set()
            for unused_response, idi, unused_freqs, unused_values in self._sort2_records:
                idi_val = idi if isinstance(idi, bytes) else int(idi)
                if idi_val not in seen:
                    seen.add(idi_val)
                    ids_list.append(idi_val)
            id_dtype = '|S8' if isinstance(self._sort2_records[0][1], bytes) else 'int32'
            self.ids = np.array(ids_list, dtype=id_dtype)
            id_index = {idi: i for i, idi in enumerate(ids_list)}
            resp_index = {resp: i for i, resp in enumerate(responses)}

            data = np.full((len(responses), len(self.freqs), len(self.ids)), np.nan, dtype=cdtype)
            for response, idi, rec_freqs, values in self._sort2_records:
                iresponse = resp_index[response]
                idi_val = idi if isinstance(idi, bytes) else int(idi)
                iid = id_index[idi_val]
                rec_freqs_arr = np.asarray(rec_freqs, dtype=freq_dtype)
                if len(rec_freqs_arr) == len(self.freqs) and np.array_equal(rec_freqs_arr, self.freqs):
                    data[iresponse, :, iid] = values
                else:
                    ifreqs = np.searchsorted(self.freqs, rec_freqs_arr)
                    data[iresponse, ifreqs, iid] = values
        else:
            if self._sort2_records:
                for response, idi, freqs, values in self._sort2_records:
                    ids = np.array([idi], dtype='|S8' if isinstance(idi, bytes) else 'int32')
                    for freq, value in zip(freqs, values):
                        self._records.append((response, freq, ids, np.array([value])))
            responses = sorted({rec[0] for rec in self._records}, key=lambda r: (r[0], abs(r[1]), r[1]))
            records = [(freq, ids, values.reshape(-1, 1))
                       for unused_response, freq, ids, values in self._records]
            cdtype = self._records[0][3].dtype  # complex64 (32-bit) or complex128 (64-bit)
            self.freqs, self.ids, unused_data = _align_records(records, 1, cdtype)
            data = np.full((len(responses), len(self.freqs), len(self.ids)), np.nan, dtype=cdtype)
            for iresponse, response in enumerate(responses):
                recordsi = [(freq, ids, values.reshape(-1, 1))
                            for responsei, freq, ids, values in self._records if responsei == response]
                freqsi, idsi, datai = _align_records(recordsi, 1, cdtype)
                ifreq = np.searchsorted(self.freqs, freqsi)
                id_index = {idi: i for i, idi in enumerate(self.ids.tolist())}
                iid = [id_index[idi] for idi in idsi.tolist()]
                data[iresponse, ifreq[:, np.newaxis], np.array(iid)[np.newaxis, :]] = datai[:, :, 0]
        self.data = data
        self.responses = np.array(responses, dtype='int32')
        if self._id_freqs:
            self.id_freqs = np.array([self._id_freqs.get(idi, np.nan) for idi in self.ids.tolist()],
                                     dtype=self.freqs.dtype)
        self.ntimes = len(self.freqs)
        self.ntotal = len(self.ids)
        self.is_built = True
        self._records = []
        self._sort2_records = []
        self._id_freqs = {}

    def __eq__(self, table) -> bool:  # pragma: no cover
        assert np.array_equal(self.responses, table.responses)
        return self._eq_arrays(table)

    def write_op2(self, op2_file: BinaryIO, fascii: TextIO, itable: int,
                  new_result: bool, date, is_mag_phase: bool=False,
                  endian: bytes=b'<', size: int=4) -> int:
        """
        Writes the table in its original sort (see
        oac.OAC._read_contribution_4 for the layouts): one IDENT/DATA pair
        per response and frequency (SORT1) or response and id (SORT2).

        Notes
        -----
        - Ids that NX didn't write (TOPP/TOPG; NaN) are skipped, so the
          SORT1 records are in ``ids`` order, not sorted by size.
        - OUGMC is SORT1 only and NUMPAN (word 12) is written as 0.
        """
        write_caller(fascii, self, 'write_op2')
        if itable == -1:
            self._write_table_header(op2_file, fascii, date, size=size)
            itable = -3

        table_code = self.table_code
        is_sort1 = self.sort_method == 1
        is_name = table_code in (49, 51)
        if table_code == 44 and not is_sort1:
            raise NotImplementedError(f'SORT2 {self.table_name_str}')
        nmode = int((self.ids != 0).sum()) if table_code == 44 else 0

        for (dof_code, code), data in zip(self.responses.tolist(), self.data):
            is_valid = ~np.isnan(data)  # (nfreq, nid)
            if is_sort1:
                for ifreq, freq in enumerate(self.freqs):
                    iids = np.where(is_valid[ifreq])[0]
                    if len(iids) == 0:
                        continue
                    ident, identf = _new_ident(size)
                    ident[2] = code
                    ident[4] = dof_code
                    identf[5] = freq
                    ident[10] = nmode
                    values = data[ifreq, iids]
                    record, recordf = _new_record(len(iids), 4, size)
                    if is_name:
                        record[:, :2] = _panel_words(self.ids[iids], size)
                    else:
                        record[:, 0] = self.ids[iids]
                        if table_code == 44:
                            recordf[:, 1] = self.id_freqs[iids]
                    recordf[:, 2] = values.real
                    recordf[:, 3] = values.imag
                    itable = self._write_ident_data(op2_file, fascii, itable, new_result,
                                                    ident, record, endian, size)
                    new_result = False
            else:
                for iid in range(len(self.ids)):
                    ifreqs = np.where(is_valid[:, iid])[0]
                    if len(ifreqs) == 0:
                        continue
                    ident, identf = _new_ident(size)
                    ident[2] = code
                    ident[4] = dof_code
                    if is_name:
                        ident[5:7] = _panel_words(self.ids[[iid]], size)[0]
                    else:
                        ident[5] = self.ids[iid]
                    values = data[ifreqs, iid]
                    record, recordf = _new_record(len(ifreqs), 4, size)
                    recordf[:, 0] = self.freqs[ifreqs]
                    recordf[:, 2] = values.real
                    recordf[:, 3] = values.imag
                    itable = self._write_ident_data(op2_file, fascii, itable, new_result,
                                                    ident, record, endian, size)
                    new_result = False
        return itable

    def get_stats(self, short: bool=False) -> list[str]:
        msg = [f'  {self.class_name}[{self.isubcase}]; table_name={self.table_name_str!r}\n',
               f'  responses: [dof_code, contribution_code] = {self.responses.tolist()}\n',
               f'  freqs: shape={self.freqs.shape}\n',
               f'  ids: shape={self.ids.shape} dtype={self.ids.dtype}\n',
               f'  data: shape={list(self.data.shape)} dtype={self.data.dtype}\n']
        if short:
            return msg[:1]
        return msg

    def build_dataframe(self) -> None:
        """creates a pandas dataframe; index=(Response, Code, Freq), columns=ids"""
        import pandas as pd
        nresponse, nfreq = self.data.shape[:2]
        index = pd.MultiIndex.from_arrays(
            [np.repeat(self.responses[:, 0], nfreq), np.repeat(self.responses[:, 1], nfreq),
             np.tile(self.freqs, nresponse)],
            names=['DofCode', 'Code', 'Freq'])
        self.data_frame = pd.DataFrame(self.data.reshape(nresponse * nfreq, -1),
                                       index=index, columns=self._id_strings())

    def write_f06(self, f06_file, header=None, page_stamp: str='PAGE %s',
                  page_num: int=1, is_mag_phase: bool=False, is_sort1: bool=True) -> int:
        """writes a simple real/imaginary listing (not the NX f06 format)"""
        f06_file.write(f'{self.table_name_str} - {self.class_name}; subcase={self.isubcase}\n')
        id_strings = self._id_strings()
        for (dof_code, code), datai in zip(self.responses, self.data):
            f06_file.write(f'  dof_code={dof_code} code={code}\n')
            for freq, row in zip(self.freqs, datai):
                for idi, value in zip(id_strings, row):
                    f06_file.write(f'  {freq:13.6e}  {idi:>8}  {value.real:13.6e}  {value.imag:13.6e}\n')
        f06_file.write(page_stamp % page_num + '\n')
        return page_num + 1


class AcousticCouplingQuality:
    """
    OACCQ: fluid/structure coupling quality check from a FEMAO run.

    Attributes
    ----------
    face_type : (n,) int32
        0 = coupled fluid faces (distance = normal projection distance)
        1 = uncoupled fluid faces (distance = search distance)
        2 = coupled and uncoupled fluid faces
        3 = coupled and uncoupled structural faces (distance 0.0 = coupled,
            1.0 = uncoupled)
    element : (n,) int32
    nodes : (n, 3) int32
        the face corner grids
    distance : (n,) float32

    """
    def __init__(self):
        self.face_type = np.zeros(0, dtype='int32')
        self.element = np.zeros(0, dtype='int32')
        self.nodes = np.zeros((0, 3), dtype='int32')
        self.distance = np.zeros(0, dtype='float32')

    def add(self, face_type: int, ints: np.ndarray, distance: np.ndarray) -> None:
        """adds one OACCQ data record"""
        self.face_type = np.hstack([self.face_type, np.full(len(ints), face_type, dtype='int32')])
        self.element = np.hstack([self.element, ints[:, 0]])
        self.nodes = np.vstack([self.nodes, ints[:, 1:4]])
        self.distance = np.hstack([self.distance, distance])

    def __repr__(self) -> str:
        types, counts = np.unique(self.face_type, return_counts=True)
        return f'AcousticCouplingQuality(nfaces={dict(zip(types.tolist(), counts.tolist()))})'


class FemaoMaxFrequency:
    """
    OEFMXORD: FEMAO element diagnostics

    Attributes
    ----------
    element : (nelement,) int32
    max_frequency : (nelement,) float32
        the maximum frequency the element can resolve (QUALTYPE=1)
    freqs : (nfreq,) float32
        the analysis frequencies (QUALTYPE=2/3)
    orders : (norder,) int32
        element orders 1..norder (QUALTYPE=2)
    order_percent : (norder, nfreq) float32
        % of the elements (not of the volume, which the f06 lists) that use
        each order at each frequency (QUALTYPE=2)
    element_order : (nfreq, nelement) int32
        the order of each element at each frequency (QUALTYPE=3; in
        ``element`` order); 0 if missing

    """
    def __init__(self):
        self.element = np.zeros(0, dtype='int32')
        self.max_frequency = np.zeros(0, dtype='float32')
        self.freqs = np.zeros(0, dtype='float32')
        self.orders = np.zeros(0, dtype='int32')
        self.order_percent = np.zeros((0, 0), dtype='float32')
        self.element_order = np.zeros((0, 0), dtype='int32')

    def __repr__(self) -> str:
        return (f'FemaoMaxFrequency(nelements={len(self.element)}, '
                f'element_order.shape={self.element_order.shape})')


class FemaoPerformance:
    """
    OACPERF: FEMAO run time [s] and memory [GB] per frequency

    Attributes
    ----------
    freqs : (nfreq,) float32
    time : (nfreq,) int32
    memory : (nfreq,) float32

    """
    def __init__(self, freqs: np.ndarray, time: np.ndarray, memory: np.ndarray):
        self.freqs = freqs
        self.time = time
        self.memory = memory

    def __repr__(self) -> str:
        return f'FemaoPerformance(nfreq={len(self.freqs)})'
