"""Low-level Fortran unformatted and memory-mapped (mmap) record parsing."""
from __future__ import annotations

import mmap
import struct
from dataclasses import dataclass, field
from typing import Optional

_WALK_LIMIT = 10000


class FastOP2Error(Exception):
    """Exception raised for FastOP2 parsing errors."""
    pass


@dataclass
class LogicalRecord:
    """Represents a logical Fortran record assembled across physical records."""
    rtype: int
    chunks: list[tuple[int, int]]  # (offset, byte_length)

    @property
    def nbytes(self) -> int:
        return sum(n for _, n in self.chunks)


@dataclass
class DataBlock:
    """Represents an indexed OP2 data block (e.g. LAMA, OUGV1, DELTAK)."""
    name: str
    trailer: tuple[int, ...]
    start: int  # Offset of first logical record
    end: int    # Offset just past closing KEY=0
    _records: Optional[list[LogicalRecord]] = field(default=None, repr=False)
    index: int = 0
    header_start: int = 0  # Offset of leading KEY=2 block header

    @property
    def size_bytes(self) -> int:
        return self.end - self.start


def decode_name(raw: bytes, word_size: int = 4) -> str:
    """Decodes 32-bit (8 bytes) or 64-bit (16 bytes, interlaced or padded) block names."""
    if word_size == 4 or len(raw) <= 8:
        return raw.decode("latin1", errors="ignore").strip()

    # 64-bit (16 bytes)
    if len(raw) == 16:
        if raw[8:].strip() == b"":
            return raw[:8].decode("latin1", errors="ignore").strip()
        # Interlaced NX 64-bit string: 4 bytes char, 4 bytes space, 4 bytes char, 4 bytes space
        part1 = raw[:4]
        part2 = raw[8:12]
        return (part1 + part2).decode("latin1", errors="ignore").strip()

    return raw.decode("latin1", errors="ignore").strip()


class MmapIO:
    """Handles low-level Fortran unformatted record navigation on memory-mapped files."""

    def __init__(self, mm: mmap.mmap, path: str):
        self.mm = mm
        self.path = path
        self.size = len(mm)
        self.endian: str = "<"
        self.word_size: int = 4

        self._detect_format()

    def _detect_format(self) -> None:
        if self.size < 4:
            raise FastOP2Error(f"{self.path}: file too small ({self.size} bytes)")

        head = self.mm[:4]
        if head == b"\x04\x00\x00\x00":
            self.endian = "<"
            self.word_size = 4
        elif head == b"\x00\x00\x00\x04":
            self.endian = ">"
            self.word_size = 4
        elif head == b"\x08\x00\x00\x00":
            self.endian = "<"
            self.word_size = 8
        elif head == b"\x00\x00\x00\x08":
            self.endian = ">"
            self.word_size = 8
        else:
            raise FastOP2Error(f"{self.path}: not a valid binary OUTPUT2 file (header {head.hex()})")

        e = self.endian
        w = self.word_size
        self.int_fmt = "q" if w == 8 else "i"
        self.int_struct = struct.Struct(e + self.int_fmt)
        self.i4_struct = struct.Struct(e + "i")

        if w == 4:
            self._sig_block = struct.pack(e + "4i", 4, 2, 4, 8)
        else:
            self._sig_block = struct.pack(e + "iqi", 8, 2, 8) + struct.pack(e + "i", 16)

    def physical(self, pos: int) -> tuple[int, int, int]:
        """Returns (payload_offset, payload_length, next_position) of a Fortran physical record."""
        if pos + 4 > self.size:
            raise FastOP2Error(f"Unexpected EOF at offset {pos}")
        n = self.i4_struct.unpack_from(self.mm, pos)[0]
        if n < 0 or pos + 8 + n > self.size:
            raise FastOP2Error(f"Corrupt record marker {n} at offset {pos}")
        return pos + 4, n, pos + 8 + n

    def key(self, pos: int) -> tuple[int, int]:
        """Reads a Fortran KEY record (length word_size containing key integer)."""
        off, n, nxt = self.physical(pos)
        if n != self.word_size:
            raise FastOP2Error(f"Expected KEY record at offset {pos}, got {n} bytes (expected {self.word_size})")
        return self.int_struct.unpack_from(self.mm, off)[0], nxt

    def walk_record(self, pos: int) -> tuple[Optional[LogicalRecord], int]:
        """Walks one logical record starting at KEY=1. Returns (record, next_position)."""
        k, pos = self.key(pos)
        if k == 0:
            return None, pos
        off, n, pos = self.physical(pos)
        rtype = self.int_struct.unpack_from(self.mm, off)[0]
        chunks = []
        while True:
            k, pos = self.key(pos)
            if k <= 0:
                break
            off, n, pos = self.physical(pos)
            chunks.append((off, n))
        if k == 0:
            return None, pos
        return LogicalRecord(rtype, chunks), pos

    def skip_block(self, pos: int) -> int:
        """Returns position past the end of the block starting at pos."""
        for _ in range(_WALK_LIMIT):
            rec, pos = self.walk_record(pos)
            if rec is None:
                return pos

        w = self.word_size
        sig = (struct.pack(self.endian + "i", w)
               + struct.pack(self.endian + self.int_fmt, 0)
               + struct.pack(self.endian + "i", w)
               + self._sig_block)
        start = pos
        while True:
            hit = self.mm.find(sig, start)
            if hit < 0:
                break
            cand = hit + 8 + w
            if self._looks_like_block(cand):
                return cand
            start = hit + 1

        eod_marker_len = 8 + w
        eod = ((struct.pack(self.endian + "i", w)
                + struct.pack(self.endian + self.int_fmt, 0)
                + struct.pack(self.endian + "i", w)) * 2)
        if self.mm[self.size - (eod_marker_len * 2):] == eod:
            return self.size - eod_marker_len

        while True:
            rec, pos = self.walk_record(pos)
            if rec is None:
                return pos

    def _looks_like_block(self, pos: int) -> bool:
        try:
            k, p = self.key(pos)
            off, n, p = self.physical(p)
            expected_name_len = 2 * self.word_size
            if k != 2 or n != expected_name_len:
                return False
            if not any(32 <= c < 127 for c in self.mm[off:off + 4]):
                return False
            while True:
                k, p = self.key(p)
                if k < 0:
                    break
                elif k > 0:
                    _, _, p = self.physical(p)
            k, p = self.key(p)
            _, n, p = self.physical(p)
            expected_trailer_len = 7 * self.word_size
            if k != 7 or n != expected_trailer_len:
                return False
            k, p = self.key(p)
            return k == -2
        except (FastOP2Error, struct.error):
            return False

    def scan_blocks(self) -> tuple[str, tuple[int, int, int], dict[str, DataBlock], list[DataBlock]]:
        """Scans the entire OP2 file and returns (label, date, blocks_dict, block_list)."""
        pos = 0
        label = ""
        date = (0, 0, 0)
        blocks: dict[str, DataBlock] = {}
        block_list: list[DataBlock] = []

        if self.size == 0:
            return label, date, blocks, block_list

        k, pos = self.key(pos)
        if k == 3:  # Header label block (tape ID / date / label)
            off, n, pos = self.physical(pos)
            if n >= 3 * self.word_size:
                date_ints = struct.unpack_from(f"{self.endian}3{self.int_fmt}", self.mm, off)
                date = (int(date_ints[0]), int(date_ints[1]), int(date_ints[2]))
            _, pos = self.key(pos)  # KEY=7
            _, _, pos = self.physical(pos)  # 'NASTRAN FORT TAPE ID CODE - '
            k, pos = self.key(pos)
            off, n, pos = self.physical(pos)
            label = decode_name(self.mm[off:off + n], self.word_size)

            while pos < self.size:
                k, pos = self.key(pos)
                if k == 0:
                    break
                elif k > 0:
                    _, _, pos = self.physical(pos)
        else:
            pos = 0

        w = self.word_size
        while pos < self.size:
            k, nxt = self.key(pos)
            if k == 0:  # End of data (EOD)
                break
            off, n, nxt = self.physical(nxt)
            name = decode_name(self.mm[off:off + n], w)

            while True:
                k, nxt = self.key(nxt)
                if k < 0:
                    break
                elif k > 0:
                    _, _, nxt = self.physical(nxt)

            _, nxt = self.key(nxt)  # KEY=7 trailer marker
            off, n, nxt = self.physical(nxt)
            trailer = struct.unpack_from(f"{self.endian}{n // w}{self.int_fmt}", self.mm, off)
            _, nxt = self.key(nxt)  # EOR
            end = self.skip_block(nxt)

            blk = DataBlock(name, trailer, nxt, end, index=len(block_list), header_start=pos)
            blocks[name] = blk
            block_list.append(blk)
            pos = end

        return label, date, blocks, block_list
