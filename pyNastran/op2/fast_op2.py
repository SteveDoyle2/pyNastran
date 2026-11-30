"""High-performance memory-mapped (mmap) reader for Nastran OUTPUT2 (.op2) binary files.

Features:
- Sub-millisecond opening and block indexing (< 10 ms even on multi-GB files).
- Zero RAM overhead: memory-mapped; payloads decoded only on demand.
- Supports both 32-bit and 64-bit OP2 files (PARAM,OP2FMT,32 and PARAM,OP2FMT,64).
- Fast matrix reading for GINO column strings (DELTAK, DELTAM, KGG, MGG, UGV, CMODAL, etc.).
- Mode shapes / displacement and eigenvalue reading (OUGV1, BOUGV1, LAMA, CLAMA).
- Universal dictionary access: op2['DELTAK'], op2['LAMA'], op2['OUGV1'].
- Formatted summary of all data blocks via print(op2) or op2.summary().
"""
from __future__ import annotations

import mmap
import os
import struct
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, BinaryIO, Iterator, Optional, Union

import numpy as np

_WALK_LIMIT = 10000

_FORM_NAMES = {
    1: "square",
    2: "rectangular",
    6: "symmetric",
    9: "pseudo-identity",
}

_TOUT_DTYPES = {
    1: ("float32", np.float32),
    2: ("float64", np.float64),
    3: ("complex64", np.complex64),
    4: ("complex128", np.complex128),
}

_KNOWN_TABLE_DESCRIPTIONS = {
    "PVT0": "PARAM cards and run parameters",
    "CASECC": "Case control deck",
    "XCASECC": "Case control deck (expanded)",
    "ICASE": "Case control deck",
    "IBULK": "Internal bulk data echo",
    "EDOM": "Optimization definitions",
    "GPL": "Grid point list",
    "CSTM": "Coordinate transformation definitions",
    "GPDT": "Grid point coordinates",
    "BGPDT": "Basic grid point coordinates (CID=0)",
    "EPT": "Element property definitions",
    "MPT": "Material property definitions",
    "MPTS": "Material properties (superelement)",
    "GEOM1": "Geometry: grids and coordinates",
    "GEOM2": "Geometry: elements",
    "GEOM3": "Geometry: constraints",
    "GEOM4": "Geometry: loads",
    "DYNAMICS": "Dynamic analysis cards",
    "DIT": "Direct table definitions",
    "EDT": "Aero / aeroelastic definitions",
    "EQEXIN": "Internal-external ID mapping",
    "OGPWG": "Grid point weight generator output",
    "LAMA": "Real eigenvalues / natural frequencies",
    "BLAMA": "Buckling eigenvalues",
    "CLAMA": "Complex eigenvalues",
    "OUGV1": "Nodal displacements / real mode shapes",
    "OUGV2": "Nodal displacements (SORT2)",
    "BOUGV1": "Nodal displacements (basic coordinate system)",
    "OQG1": "Single point constraint (SPC) forces",
    "OPG1": "Applied load vectors",
    "OEF1": "Element internal forces",
    "OES1": "Element stresses",
    "OES1A": "Element stresses",
    "OESVM1": "Element von Mises stresses",
    "OGPFB1": "Grid point force balance",
    "OBOLT1": "Bolt pretension results",
    "OVG1": "Flutter summary / velocities",
    "FRL": "Frequency response list",
    "DBCOPT": "Design optimization history",
    "DSCMCOL": "Design sensitivity coefficient columns",
    "DSCM2": "Design sensitivity coefficient matrix",
}


def _format_bytes(nbytes: int) -> str:
    """Formats byte counts into human-readable strings (e.g. 1.2 MB)."""
    if nbytes < 1024:
        return f"{nbytes} B"
    elif nbytes < 1024 * 1024:
        return f"{nbytes / 1024:.1f} KB"
    elif nbytes < 1024 * 1024 * 1024:
        return f"{nbytes / (1024 * 1024):.1f} MB"
    else:
        return f"{nbytes / (1024 * 1024 * 1024):.2f} GB"


def _decode_name(raw: bytes, word_size: int = 4) -> str:
    """Decodes 32-bit (8 bytes) or 64-bit (16 bytes, interlaced or padded) block names."""
    if word_size == 4 or len(raw) <= 8:
        return raw.decode("latin1", errors="ignore").strip()

    # 64-bit (16 bytes)
    if len(raw) == 16:
        # Check if right 8 bytes are spaces
        if raw[8:].strip() == b"":
            return raw[:8].decode("latin1", errors="ignore").strip()
        # Interlaced NX 64-bit string: 4 bytes char, 4 bytes space, 4 bytes char, 4 bytes space
        part1 = raw[:4]
        part2 = raw[8:12]
        return (part1 + part2).decode("latin1", errors="ignore").strip()

    return raw.decode("latin1", errors="ignore").strip()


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

    @property
    def size_bytes(self) -> int:
        return self.end - self.start


@dataclass
class Eigenvalues:
    """Container for real or complex eigenvalue extraction results."""
    title: str
    modes: np.ndarray
    eigenvalues: np.ndarray
    radians: np.ndarray
    cycles: np.ndarray
    generalized_mass: np.ndarray
    generalized_stiffness: np.ndarray

    def __repr__(self) -> str:
        return (f"Eigenvalues(modes={len(self.modes)}, "
                f"freq_range=[{self.cycles[0]:.2f}..{self.cycles[-1]:.2f}] Hz)"
                if len(self.cycles) > 0 else "Eigenvalues(empty)")


class FastOP2:
    """Memory-mapped high-performance Nastran OP2 reader (32-bit and 64-bit).

    Parameters
    ----------
    path : str or Path
        Path to the binary OP2 file.
    """

    def __init__(self, path: Union[str, Path, os.PathLike]):
        self.path = Path(path)
        if not self.path.exists():
            raise FileNotFoundError(f"OP2 file not found: {self.path}")

        self._fh: Optional[BinaryIO] = open(self.path, "rb")
        self.mm = mmap.mmap(self._fh.fileno(), 0, access=mmap.ACCESS_READ)
        self.size = len(self.mm)
        self.label: str = ""
        self.date: tuple[int, int, int] = (0, 0, 0)
        self.word_size: int = 4
        self.blocks: dict[str, DataBlock] = {}
        self.block_list: list[DataBlock] = []

        self._detect_format()
        self._scan()

    def close(self) -> None:
        """Closes the memory map and underlying file handle."""
        if hasattr(self, "mm") and self.mm is not None and not self.mm.closed:
            self.mm.close()
        if hasattr(self, "_fh") and self._fh is not None and not self._fh.closed:
            self._fh.close()

    def __enter__(self) -> "FastOP2":
        return self

    def __exit__(self, *exc) -> None:
        self.close()

    def __repr__(self) -> str:
        bits = "64-bit" if self.word_size == 8 else "32-bit"
        return f"FastOP2(path='{self.path.name}', {bits}, size={_format_bytes(self.size)}, blocks={len(self.blocks)})"

    def __str__(self) -> str:
        return self.summary()

    # ------------------------------------------------------------------ Low level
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
        self._int_fmt = "q" if w == 8 else "i"
        self._int_struct = struct.Struct(e + self._int_fmt)
        self._i4 = struct.Struct(e + "i")

        if w == 4:
            self._sig_block = struct.pack(e + "4i", 4, 2, 4, 8)
        else:
            self._sig_block = struct.pack(e + "iqi", 8, 2, 8) + struct.pack(e + "i", 16)

    def _physical(self, pos: int) -> tuple[int, int, int]:
        """Returns (payload_offset, payload_length, next_position) of a Fortran physical record."""
        if pos + 4 > self.size:
            raise FastOP2Error(f"Unexpected EOF at offset {pos}")
        n = self._i4.unpack_from(self.mm, pos)[0]
        if n < 0 or pos + 8 + n > self.size:
            raise FastOP2Error(f"Corrupt record marker {n} at offset {pos}")
        return pos + 4, n, pos + 8 + n

    def _key(self, pos: int) -> tuple[int, int]:
        """Reads a Fortran KEY record (length word_size containing key integer)."""
        off, n, nxt = self._physical(pos)
        if n != self.word_size:
            raise FastOP2Error(f"Expected KEY record at offset {pos}, got {n} bytes (expected {self.word_size})")
        return self._int_struct.unpack_from(self.mm, off)[0], nxt

    # ------------------------------------------------------------------ Scanning
    def _scan(self) -> None:
        """Fast indexer of OP2 data blocks without parsing payloads."""
        pos = 0
        if self.size == 0:
            return

        key, pos = self._key(pos)
        if key == 3:  # Header label block (tape ID / date / label)
            off, n, pos = self._physical(pos)
            if n >= 3 * self.word_size:
                date_ints = struct.unpack_from(f"{self.endian}3{self._int_fmt}", self.mm, off)
                self.date = (int(date_ints[0]), int(date_ints[1]), int(date_ints[2]))
            _, pos = self._key(pos)  # KEY=7
            _, _, pos = self._physical(pos)  # 'NASTRAN FORT TAPE ID CODE - '
            key, pos = self._key(pos)
            off, n, pos = self._physical(pos)
            self.label = _decode_name(self.mm[off:off + n], self.word_size)

            # Read keys and extra records until end of label block (KEY=0)
            while pos < self.size:
                key, pos = self._key(pos)
                if key == 0:  # End of label block
                    break
                elif key > 0:
                    _, _, pos = self._physical(pos)
        else:
            pos = 0

        w = self.word_size
        while pos < self.size:
            key, nxt = self._key(pos)
            if key == 0:  # End of data (EOD)
                break
            off, n, nxt = self._physical(nxt)
            name = _decode_name(self.mm[off:off + n], w)

            # Consume until end of name record (handles MSC 2014+ extra header records)
            while True:
                key, nxt = self._key(nxt)
                if key < 0:
                    break
                elif key > 0:
                    _, _, nxt = self._physical(nxt)

            _, nxt = self._key(nxt)  # KEY=7 trailer marker
            off, n, nxt = self._physical(nxt)
            trailer = struct.unpack_from(f"{self.endian}{n // w}{self._int_fmt}", self.mm, off)
            _, nxt = self._key(nxt)  # EOR
            end = self._skip_block(nxt)

            blk = DataBlock(name, trailer, nxt, end)
            self.blocks[name] = blk
            self.block_list.append(blk)
            pos = end

    def _walk_record(self, pos: int) -> tuple[Optional[LogicalRecord], int]:
        """Walks one logical record starting at KEY=1. Returns (record, next_position)."""
        key, pos = self._key(pos)
        if key == 0:
            return None, pos
        off, n, pos = self._physical(pos)
        rtype = self._int_struct.unpack_from(self.mm, off)[0]
        chunks = []
        while True:
            key, pos = self._key(pos)
            if key <= 0:
                break
            off, n, pos = self._physical(pos)
            chunks.append((off, n))
        if key == 0:
            return None, pos
        return LogicalRecord(rtype, chunks), pos

    def _skip_block(self, pos: int) -> int:
        """Returns position past the end of the block starting at pos."""
        for _ in range(_WALK_LIMIT):
            rec, pos = self._walk_record(pos)
            if rec is None:
                return pos

        w = self.word_size
        sig = struct.pack(self.endian + "i", w) + struct.pack(self.endian + self._int_fmt, 0) + struct.pack(self.endian + "i", w) + self._sig_block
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
        eod = (struct.pack(self.endian + "i", w) + struct.pack(self.endian + self._int_fmt, 0) + struct.pack(self.endian + "i", w)) * 2
        if self.mm[self.size - (eod_marker_len * 2):] == eod:
            return self.size - eod_marker_len

        while True:
            rec, pos = self._walk_record(pos)
            if rec is None:
                return pos

    def _looks_like_block(self, pos: int) -> bool:
        try:
            key, p = self._key(pos)
            off, n, p = self._physical(p)
            expected_name_len = 2 * self.word_size
            if key != 2 or n != expected_name_len:
                return False
            if not any(32 <= c < 127 for c in self.mm[off:off + 4]):
                return False
            while True:
                key, p = self._key(p)
                if key < 0:
                    break
                elif key > 0:
                    _, _, p = self._physical(p)
            key, p = self._key(p)
            _, n, p = self._physical(p)
            expected_trailer_len = 7 * self.word_size
            if key != 7 or n != expected_trailer_len:
                return False
            key, p = self._key(p)
            return key == -2
        except (FastOP2Error, struct.error):
            return False

    # ------------------------------------------------------------------ Block Identification
    def is_matrix(self, name: str) -> bool:
        """Returns True if block `name` has a GINO column-string matrix trailer."""
        if name not in self.blocks:
            return False
        tr = self.blocks[name].trailer
        if len(tr) < 5:
            return False
        _matnum, ncols, mrows, form, tout = tr[:5]
        return ncols > 0 and mrows > 0 and form in (1, 2, 6, 9) and tout in (1, 2, 3, 4)

    def is_eigenvalues(self, name: str) -> bool:
        """Returns True if block `name` is an eigenvalue table (LAMA, BLAMA, CLAMA)."""
        return name in ("LAMA", "BLAMA", "CLAMA")

    def is_displacements(self, name: str) -> bool:
        """Returns True if block `name` is a displacement / mode shape table."""
        return name in ("OUGV1", "OUGV2", "BOUGV1", "OUG1", "OPG1", "OQG1", "OVG1")

    # ------------------------------------------------------------------ Summary & Introspection
    def block_info(self, name: str) -> dict[str, Any]:
        """Returns metadata dictionary for a specific data block."""
        if name not in self.blocks:
            raise KeyError(f"Block '{name}' not found. Available: {self.block_names}")
        blk = self.blocks[name]
        tr = blk.trailer
        info: dict[str, Any] = {
            "name": name,
            "size_bytes": blk.size_bytes,
            "trailer": tr,
        }

        if self.is_matrix(name):
            ncols, mrows, form, tout = tr[1], tr[2], tr[3], tr[4]
            dtype_str, _ = _TOUT_DTYPES.get(tout, ("unknown", np.float32))
            info.update({
                "type": "Matrix",
                "shape": (mrows, ncols),
                "dtype": dtype_str,
                "form": _FORM_NAMES.get(form, f"form={form}"),
                "details": f"({mrows}, {ncols}) {dtype_str} {_FORM_NAMES.get(form, '')}".strip(),
            })
        elif self.is_eigenvalues(name):
            nmodes = tr[1] if len(tr) > 1 else 0
            info.update({
                "type": "Table: Eigenvalues",
                "modes": nmodes,
                "details": f"{_KNOWN_TABLE_DESCRIPTIONS.get(name, 'Eigenvalues')} ({nmodes} modes)",
            })
        elif self.is_displacements(name):
            info.update({
                "type": "Table: Vectors",
                "details": _KNOWN_TABLE_DESCRIPTIONS.get(name, "Nodal displacements / mode shapes"),
            })
        else:
            desc = _KNOWN_TABLE_DESCRIPTIONS.get(name, "Nastran table")
            info.update({
                "type": "Table",
                "details": desc,
            })

        return info

    def summary(self) -> str:
        """Generates a formatted summary table of all data blocks in the OP2 file."""
        lines = []
        endian_str = "Little-Endian" if self.endian == "<" else "Big-Endian"
        bits_str = "64-bit" if self.word_size == 8 else "32-bit"
        date_str = f"{self.date[0]:02d}/{self.date[1]:02d}/{self.date[2]}" if self.date != (0, 0, 0) else "N/A"
        header = f"FastOP2: {self.path.name} ({_format_bytes(self.size)}, {bits_str}, {endian_str}, Label: '{self.label}', Date: {date_str})"
        lines.append(header)
        lines.append("=" * len(header))
        lines.append(f"{'Block Name':<12} {'Type':<18} {'Size':<10} {'Details'}")
        lines.append("-" * 80)

        for blk in self.block_list:
            info = self.block_info(blk.name)
            lines.append(f"{info['name']:<12} {info['type']:<18} {_format_bytes(info['size_bytes']):<10} {info['details']}")

        lines.append("-" * 80)
        lines.append(f"Total: {len(self.block_list)} data blocks ({_format_bytes(self.size)})")
        return "\n".join(lines)

    # ------------------------------------------------------------------ Access API
    @property
    def block_names(self) -> list[str]:
        """Returns the list of indexed data block names in the file."""
        return [b.name for b in self.block_list]

    def __contains__(self, name: str) -> bool:
        return name in self.blocks

    def __len__(self) -> int:
        return len(self.block_list)

    def __iter__(self) -> Iterator[str]:
        return iter(b.name for b in self.block_list)

    def keys(self) -> list[str]:
        return [b.name for b in self.block_list]

    def get(self, name: str, default: Any = None) -> Any:
        try:
            return self[name]
        except KeyError:
            return default

    def __getitem__(self, name: str) -> Any:
        """Universal dispatcher: automatically resolves block type."""
        if name not in self.blocks:
            raise KeyError(f"Block '{name}' not found in OP2. Available: {self.block_names}")

        if self.is_matrix(name):
            return self.read_matrix(name)
        elif self.is_eigenvalues(name):
            return self.read_eigenvalues(name)
        elif self.is_displacements(name):
            return self.read_displacements(name)
        else:
            return self.records(name)

    def records(self, name: str) -> list[LogicalRecord]:
        """Returns all logical records of a given data block, indexed on demand."""
        if name not in self.blocks:
            raise KeyError(f"DataBlock '{name}' not found in OP2. Available: {self.block_names}")
        blk = self.blocks[name]
        if blk._records is None:
            recs, pos = [], blk.start
            while True:
                rec, pos = self._walk_record(pos)
                if rec is None:
                    break
                recs.append(rec)
            blk._records = recs
        return blk._records

    def read_record_bytes(self, rec: LogicalRecord, start: int = 0, stop: Optional[int] = None) -> bytes:
        """Returns raw bytes [start, stop) of a logical record stitched across physical chunks."""
        stop = rec.nbytes if stop is None else min(stop, rec.nbytes)
        out, base = [], 0
        for off, n in rec.chunks:
            lo, hi = max(start, base), min(stop, base + n)
            if lo < hi:
                out.append(self.mm[off + lo - base:off + hi - base])
            base += n
            if base >= stop:
                break
        return b"".join(out)

    # ------------------------------------------------------------------ Matrices
    def read_matrix(self, name: str, symmetrize: bool = True) -> np.ndarray:
        """Reads a Nastran GINO column-string matrix block into a 2D NumPy array.

        Parameters
        ----------
        name : str
            Matrix name (e.g. 'DELTAK', 'DELTAM', 'KGG', 'UGV', 'CMODAL').
        symmetrize : bool, default=True
            If True and the matrix has symmetric form (form=6), mirrors lower triangle
            to upper triangle when only the lower triangle was stored.

        Returns
        -------
        mat : np.ndarray
            2D array of shape (nrows, ncols).
        """
        if name not in self.blocks:
            raise KeyError(f"Matrix '{name}' not found in OP2. Available: {self.block_names}")

        blk = self.blocks[name]
        ncols = blk.trailer[1]
        mrows = blk.trailer[2]
        form = blk.trailer[3]
        mtype = blk.trailer[4]

        w = self.word_size
        int_dtype = np.dtype(self.endian + ("i8" if w == 8 else "i4"))

        is_complex = mtype in (3, 4)
        is_double = (w == 8) or (mtype in (2, 4))
        dtype = np.complex128 if is_complex else (np.float64 if is_double else np.float32)
        flt_dtype = np.dtype(self.endian + ("f8" if is_double else "f4"))

        mat = np.zeros((mrows, ncols), dtype=dtype)
        recs = [r for r in self.records(name) if r.rtype != 0]

        for col in range(min(ncols, len(recs))):
            rec = recs[col]
            for off, n in rec.chunks:
                if n <= w:
                    continue
                irow = int(np.frombuffer(self.mm[off:off + w], int_dtype, 1)[0]) - 1
                raw = np.frombuffer(self.mm[off + w:off + n], flt_dtype)
                if is_complex:
                    arr = raw.reshape(-1, 2)
                    vals = arr[:, 0] + 1j * arr[:, 1]
                else:
                    vals = raw
                n_terms = len(vals)
                if 0 <= irow and irow + n_terms <= mrows:
                    mat[irow:irow + n_terms, col] = vals

        # Form 6 = symmetric matrix
        if symmetrize and form == 6 and mrows == ncols:
            diff = np.max(np.abs(mat - mat.T))
            if diff > 1e-12:
                diag = np.diag(mat)
                mat = mat + mat.T
                np.fill_diagonal(mat, diag)

        return mat

    def to_pyNastran_matrix(self, name: str) -> "Matrix":
        """Reads matrix and returns a standard pyNastran Matrix instance."""
        from pyNastran.op2.result_objects.matrix import Matrix

        blk = self.blocks[name]
        data = self.read_matrix(name)
        form = blk.trailer[3]
        return Matrix(name=name, form=form, data=data)

    # ------------------------------------------------------------------ Eigenvalues
    def read_eigenvalues(self, table_name: str = "LAMA") -> Eigenvalues:
        """Reads real eigenvalue summary table (LAMA or BLAMA)."""
        if table_name not in self.blocks:
            raise KeyError(f"Eigenvalue table '{table_name}' not found. Available: {self.block_names}")

        recs = self.records(table_name)
        if len(recs) < 2:
            raise FastOP2Error(f"Table '{table_name}' has insufficient records ({len(recs)})")

        w = self.word_size
        title = ""
        entry_size = 7 * w
        hdr_min_bytes = 146 * w

        data_rec = None
        for r in recs:
            if r.nbytes > 0 and r.nbytes % entry_size == 0 and r.nbytes != entry_size:
                data_rec = r
            elif r.nbytes >= hdr_min_bytes:
                hdata = self.read_record_bytes(r)
                title = hdata[:128].decode("latin1", errors="ignore").strip()

        if data_rec is None:
            data_rec = recs[-1]

        data = self.read_record_bytes(data_rec)
        nmodes = len(data) // entry_size
        if nmodes == 0:
            return Eigenvalues(title=title, modes=np.array([]), eigenvalues=np.array([]),
                               radians=np.array([]), cycles=np.array([]),
                               generalized_mass=np.array([]), generalized_stiffness=np.array([]))

        int_fmt = f"{self.endian}2{self._int_fmt}"
        flt_fmt = f"{self.endian}5{'d' if w == 8 else 'f'}"
        flt_offset = 2 * w

        modes = np.empty(nmodes, dtype=np.int32)
        eigenvals = np.empty(nmodes, dtype=np.float64 if w == 8 else np.float32)
        radians = np.empty(nmodes, dtype=np.float64 if w == 8 else np.float32)
        cycles = np.empty(nmodes, dtype=np.float64 if w == 8 else np.float32)
        gen_m = np.empty(nmodes, dtype=np.float64 if w == 8 else np.float32)
        gen_k = np.empty(nmodes, dtype=np.float64 if w == 8 else np.float32)

        for i in range(nmodes):
            chunk = data[i * entry_size:(i + 1) * entry_size]
            m, _order = struct.unpack_from(int_fmt, chunk, 0)
            eig, rad, cyc, gm, gk = struct.unpack_from(flt_fmt, chunk, flt_offset)
            modes[i] = int(m)
            eigenvals[i] = eig
            radians[i] = rad
            cycles[i] = cyc
            gen_m[i] = gm
            gen_k[i] = gk

        return Eigenvalues(title=title, modes=modes, eigenvalues=eigenvals,
                           radians=radians, cycles=cycles,
                           generalized_mass=gen_m, generalized_stiffness=gen_k)

    # ------------------------------------------------------------------ Displacements / Vectors
    def read_displacements(self, table_name: str = "OUGV1") -> dict[int, tuple[np.ndarray, np.ndarray]]:
        """Reads nodal displacements or real mode shapes from OUGV1 / BOUGV1 tables.

        Returns
        -------
        results : dict[int, tuple[np.ndarray, np.ndarray]]
            Map of {subcase_or_mode_id: (node_ids, values_array)},
            where values_array has shape (nnodes, 6) [T1, T2, T3, R1, R2, R3].
        """
        if table_name not in self.blocks:
            raise KeyError(f"Vector table '{table_name}' not found. Available: {self.block_names}")

        recs = self.records(table_name)
        results = {}
        w = self.word_size
        int_dtype = np.dtype(self.endian + ("i8" if w == 8 else "i4"))
        flt_dtype = np.dtype(self.endian + ("f8" if w == 8 else "f4"))

        for k in range(len(recs) - 1):
            hdr_rec = recs[k]
            data_rec = recs[k + 1]

            if hdr_rec.nbytes < 10 * w or data_rec.nbytes < 8 * w:
                continue

            hdr_data = self.read_record_bytes(hdr_rec)
            ints = struct.unpack_from(f"{self.endian}10{self._int_fmt}", hdr_data, 0)
            subcase = int(ints[3])
            mode_num = int(ints[4])
            numwide = int(ints[9]) if len(ints) > 9 else 8

            key_id = mode_num if mode_num > 0 else subcase

            dbytes = self.read_record_bytes(data_rec)
            entry_size = numwide * w
            if entry_size == 0 or len(dbytes) % entry_size != 0:
                continue

            nentries = len(dbytes) // entry_size
            if nentries == 0:
                continue

            if numwide == 8:
                raw_ints = np.frombuffer(dbytes, dtype=int_dtype).reshape(nentries, 8)
                raw_flts = np.frombuffer(dbytes, dtype=flt_dtype).reshape(nentries, 8)
                node_ids = (raw_ints[:, 0] // 10).astype(np.int32)
                dofs = raw_flts[:, 2:8].copy()
            elif numwide == 14:
                raw_ints = np.frombuffer(dbytes, dtype=int_dtype).reshape(nentries, 14)
                raw_flts = np.frombuffer(dbytes, dtype=flt_dtype).reshape(nentries, 14)
                node_ids = (raw_ints[:, 0] // 10).astype(np.int32)
                re = raw_flts[:, 2:8]
                im = raw_flts[:, 8:14]
                dofs = (re + 1j * im).copy()
            else:
                continue

            results[key_id] = (node_ids, dofs)

        return results
