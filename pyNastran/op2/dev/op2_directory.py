"""
Fast byte-offset OP2 directory scanner and random-access indexer.

Scans an OP2 file in a single pass by seeking past matrix columns and reading
only the 3-integer header of each table record, producing a complete map of
byte offsets, sizes, trailers, and record headers for every data block
(including duplicate occurrences in multi-superelement OP2 files).
"""
from __future__ import annotations
import os
import struct
from dataclasses import dataclass, field
from typing import BinaryIO, Iterable, Optional

import numpy as np
from pyNastran.utils import PathLike


@dataclass
class OP2DataBlock:
    """Metadata and byte offsets for a single OP2 data block occurrence."""
    name: str
    name_bytes: bytes
    start: int
    stop: int
    nbytes: int
    dbtype: int  # 0 = table, >0 = matrix
    size: tuple[int, int]  # (nrows, ncols) for matrices; (0, 0) for tables
    trailer: tuple[int, ...]
    headers: list[tuple[tuple[int, ...], int]] = field(default_factory=list)

    @property
    def is_matrix(self) -> bool:
        return self.dbtype > 0

    @property
    def is_table(self) -> bool:
        return self.dbtype == 0


def _decode_block_name(raw_bytes: bytes) -> str:
    """Decode a 32-bit or 64-bit (possibly interlaced) OP2 data block name."""
    return ''.join(
        chr(byte)
        for byte in raw_bytes
        if (48 <= byte <= 57 or 65 <= byte <= 90 or byte == 95 or 97 <= byte <= 122)
    )


def _matches_any_pattern(name: str, patterns: Iterable[str]) -> bool:
    """Case-insensitive match supporting an optional trailing '*' wildcard."""
    upper_name = name.upper()
    for pattern in patterns:
        upper_pattern = pattern.upper()
        if upper_pattern.endswith('*'):
            if upper_name.startswith(upper_pattern[:-1]):
                return True
        elif upper_name == upper_pattern:
            return True
    return False


class _BinaryScanner:
    """Low-level Fortran unformatted record scanner for 32-bit and 64-bit OP2 files."""

    def __init__(self, stream: BinaryIO, endian: str, word_size: int) -> None:
        self.stream = stream
        self.endian = endian
        self.word_size = word_size
        self.int_code = 'i' if word_size == 4 else 'q'
        self._reclen_struct = struct.Struct(endian + 'i')
        self._word_struct = struct.Struct(endian + self.int_code)
        self._header3_struct = struct.Struct(endian + self.int_code * 3)
        # Each Fortran marker record is: [4-byte reclen, word_size-byte key, 4-byte endrec]
        self._marker_bytes = 8 + word_size

    def read_marker(self) -> int:
        """Read a single Fortran marker record and return its integer value (0 on EOF)."""
        prefix = self.stream.read(4)
        if len(prefix) < 4:
            return 0
        payload = self.stream.read(self.word_size)
        if len(payload) < self.word_size:
            return 0
        value = self._word_struct.unpack(payload)[0]
        self.stream.seek(4, os.SEEK_CUR)  # skip trailing Fortran record length
        return value

    def skip_markers(self, count: int) -> None:
        """Skip ``count`` Fortran marker records without decoding them."""
        self.stream.seek(count * self._marker_bytes, os.SEEK_CUR)

    def read_record_length(self) -> int:
        """Read the leading 4-byte Fortran record length."""
        return self._reclen_struct.unpack(self.stream.read(4))[0]

    def read_raw_record(self) -> bytes:
        """Read a single Fortran record's payload bytes."""
        reclen = self.read_record_length()
        payload = self.stream.read(reclen)
        self.stream.seek(4, os.SEEK_CUR)
        return payload

    def read_int_record(self, nwords: int) -> tuple[int, ...]:
        """Read a single Fortran record containing ``nwords`` integers."""
        self.stream.seek(4, os.SEEK_CUR)  # skip leading reclen
        raw = self.stream.read(nwords * self.word_size)
        self.stream.seek(4, os.SEEK_CUR)  # skip trailing reclen
        return struct.unpack(f'{self.endian}{nwords}{self.int_code}', raw)

    def skip_record(self) -> None:
        """Seek past a single Fortran data record."""
        reclen = self.read_record_length()
        self.stream.seek(reclen + 4, os.SEEK_CUR)

    def skip_matrix_columns(self) -> None:
        """Seek past all column records of an OP2 matrix data block."""
        column_flag = 1
        while column_flag > 0:
            words_in_segment = self.read_marker()
            while words_in_segment > 0:
                self.skip_record()
                words_in_segment = self.read_marker()
            self.read_marker()  # end-of-column marker
            column_flag = self.read_marker()
        self.read_marker()  # end-of-table marker

    def read_table_record_headers(self) -> list[tuple[tuple[int, ...], int]]:
        """
        Read only the first 3 integer words (and byte length) of each record
        in an OP2 table, seeking past the remaining record payload.
        """
        headers: list[tuple[tuple[int, ...], int]] = []
        three_words = 3 * self.word_size
        words_in_record = self.read_marker()

        while words_in_record != 0:
            while words_in_record > 0:
                reclen = self.read_record_length()
                if words_in_record >= 3 and reclen >= three_words:
                    head = self._header3_struct.unpack(self.stream.read(three_words))
                    headers.append((head, reclen))
                    self.stream.seek(reclen - three_words + 4, os.SEEK_CUR)
                else:
                    nwords = reclen // self.word_size
                    if nwords > 0:
                        raw = self.stream.read(nwords * self.word_size)
                        head = struct.unpack(
                            f'{self.endian}{nwords}{self.int_code}', raw
                        )
                        headers.append((head, reclen))
                        remaining = reclen - nwords * self.word_size
                        self.stream.seek(remaining + 4, os.SEEK_CUR)
                    else:
                        headers.append(((), reclen))
                        self.stream.seek(reclen + 4, os.SEEK_CUR)
                words_in_record = self.read_marker()
            self.skip_markers(2)
            words_in_record = self.read_marker()

        return headers


class OP2Directory:
    """
    Fast byte-offset directory for a Nastran OP2 file.

    Parameters
    ----------
    op2_filename : PathLike
        Path to the binary OP2 file.
    """

    def __init__(self, op2_filename: PathLike) -> None:
        self.op2_filename = os.fspath(op2_filename)
        self.endian: str = '<'
        self.size: int = 4  # word size in bytes (4 = 32-bit, 8 = 64-bit)
        self.date: Optional[tuple[int, ...]] = None
        self.nastran_header: Optional[str] = None
        self.label: Optional[str] = None
        self.post_header_pos: int = 0

        self.blocks: list[OP2DataBlock] = []
        self.blocks_by_name: dict[str, list[OP2DataBlock]] = {}
        self.names: list[str] = []
        self.starts: np.ndarray = np.empty(0, dtype=np.int64)
        self.stops: np.ndarray = np.empty(0, dtype=np.int64)
        self.types: np.ndarray = np.empty(0, dtype=np.int32)

        self._scan_file()

    def _detect_format(self, stream: BinaryIO) -> tuple[str, int]:
        """Detect OP2 endianness ('<' or '>') and integer word size (4 or 8)."""
        first4 = stream.read(4)
        if len(first4) < 4:
            raise IOError(
                f'{self.op2_filename!r} is empty or truncated ({len(first4)} bytes)'
            )
        stream.seek(0)

        le_reclen = struct.unpack('<i', first4)[0]
        be_reclen = struct.unpack('>i', first4)[0]
        if le_reclen in (4, 8):
            return '<', le_reclen
        if be_reclen in (4, 8):
            return '>', be_reclen
        raise ValueError(
            f'Cannot determine OP2 endianness/word size from first 4 bytes: '
            f'le={le_reclen}, be={be_reclen}'
        )

    def _read_optional_header(self, scanner: _BinaryScanner) -> None:
        """Read the optional Nastran OP2 tape header (date, tape ID, label)."""
        first_marker = scanner.read_marker()
        if first_marker != 3:
            scanner.stream.seek(0)
            return

        self.date = scanner.read_int_record(first_marker)
        scanner.read_marker()

        raw_header = scanner.read_raw_record()
        self.nastran_header = raw_header.decode('latin1', errors='replace')
        scanner.read_marker()

        raw_label = scanner.read_raw_record()
        self.label = raw_label.decode('latin1', errors='replace').strip().replace(' ', '')
        scanner.skip_markers(2)

    def _scan_file(self) -> None:
        """Scan all data blocks in the OP2 file and populate directory arrays."""
        with open(self.op2_filename, 'rb') as stream:
            self.endian, self.size = self._detect_format(stream)
            scanner = _BinaryScanner(stream, self.endian, self.size)
            self._read_optional_header(scanner)

            self.post_header_pos = stream.tell()
            block_start = self.post_header_pos

            while True:
                if scanner.read_marker() == 0:
                    break

                # Block name + trailer
                db_name = _decode_block_name(scanner.read_raw_record())
                scanner.read_marker()
                trailer_len = scanner.read_marker()
                trailer = scanner.read_int_record(trailer_len)

                # Repeated name record + data-block type (0 = table, >0 = matrix)
                scanner.skip_markers(4)
                scanner.skip_record()
                scanner.skip_markers(2)
                dbtype = scanner.read_marker()

                if dbtype > 0:
                    scanner.skip_matrix_columns()
                    headers: list[tuple[tuple[int, ...], int]] = []
                    matrix_size = (trailer[2], trailer[1])
                else:
                    headers = scanner.read_table_record_headers()
                    matrix_size = (0, 0)

                block_stop = stream.tell()
                block = OP2DataBlock(
                    name=db_name,
                    name_bytes=db_name.encode('latin1'),
                    start=block_start,
                    stop=block_stop,
                    nbytes=block_stop - block_start,
                    dbtype=dbtype,
                    size=matrix_size,
                    trailer=trailer,
                    headers=headers,
                )
                self.blocks.append(block)
                self.blocks_by_name.setdefault(db_name, []).append(block)
                self.names.append(db_name)
                block_start = block_stop

        self.starts = np.array([b.start for b in self.blocks], dtype=np.int64)
        self.stops = np.array([b.stop for b in self.blocks], dtype=np.int64)
        self.types = np.array([b.dbtype for b in self.blocks], dtype=np.int32)

    def __len__(self) -> int:
        return len(self.blocks)

    def __contains__(self, name: str) -> bool:
        return name.upper() in self.blocks_by_name

    def get_block(self, name: str, which: int = 0) -> OP2DataBlock:
        """Return the ``which``-th occurrence of data block ``name``."""
        return self.blocks_by_name[name.upper()][which]

    def find_blocks(
        self,
        names: Optional[Iterable[str]] = None,
        dbtype: Optional[int] = None,
        acode_tcode: Optional[Iterable[tuple[int, int]]] = None,
    ) -> list[OP2DataBlock]:
        """
        Filter data blocks by name pattern(s), type, or ``(acode, tcode)`` header.

        Parameters
        ----------
        names : iterable of str, optional
            Exact names or trailing-``*`` wildcards (case-insensitive).
        dbtype : int, optional
            ``0`` for tables only, ``1`` for matrices only, ``None`` for both.
        acode_tcode : iterable of (int, int), optional
            Match table blocks whose first record header starts with one of
            these ``(acode, tcode)`` pairs.
        """
        allowed_pairs = set(acode_tcode) if acode_tcode is not None else None
        patterns = list(names) if names is not None else None

        matched: list[OP2DataBlock] = []
        for block in self.blocks:
            if dbtype is not None:
                if dbtype == 0 and not block.is_table:
                    continue
                if dbtype > 0 and not block.is_matrix:
                    continue
            if patterns is not None and not _matches_any_pattern(block.name, patterns):
                continue
            if allowed_pairs is not None:
                if not block.headers or len(block.headers[0][0]) < 2:
                    continue
                if block.headers[0][0][:2] not in allowed_pairs:
                    continue
            matched.append(block)
        return matched

    def format_directory(
        self, with_headers: bool = False, with_trailers: bool = False
    ) -> str:
        """Return a human-readable directory listing of all data blocks."""
        lines: list[str] = []
        for block in self.blocks:
            kind = 'Matrix' if block.is_matrix else 'Table '
            line = (
                f'{kind} {block.name:8s}, bytes = {block.nbytes:10d} '
                f'[{block.start:10d} to {block.stop:10d}]'
            )
            if block.is_matrix:
                line += f', {block.size[0]:6d} x {block.size[1]}'
            if with_trailers:
                line += f'; {block.trailer}'
            lines.append(line)
            if with_headers and block.headers:
                for head, reclen in block.headers:
                    lines.append(f'\t[{head}, {reclen}]')
        return '\n'.join(lines)

    def print_directory(
        self, with_headers: bool = False, with_trailers: bool = False
    ) -> None:
        """Print the directory listing to stdout."""
        text = self.format_directory(
            with_headers=with_headers, with_trailers=with_trailers
        )
        if text:
            print(text)


def get_op2_directory(op2_filename: PathLike) -> OP2Directory:
    """Scan an OP2 file and return its :class:`OP2Directory`."""
    return OP2Directory(op2_filename)
