"""Specialized table decoders and dispatchers for FastOP2."""
from __future__ import annotations

import struct
from dataclasses import dataclass
from typing import TYPE_CHECKING, Callable
import numpy as np

from pyNastran.op2.fast.mmap_io import FastOP2Error

if TYPE_CHECKING:
    from pyNastran.op2.fast.core import FastOP2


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


def read_eigenvalues(op2: "FastOP2", table_name: str = "LAMA") -> Eigenvalues:
    """Reads real eigenvalue summary table (LAMA or BLAMA)."""
    if table_name not in op2.blocks:
        raise KeyError(f"Eigenvalue table '{table_name}' not found. Available: {op2.block_names}")

    recs = op2.records(table_name)
    if len(recs) < 2:
        raise FastOP2Error(f"Table '{table_name}' has insufficient records ({len(recs)})")

    w = op2.word_size
    title = ""
    entry_size = 7 * w
    hdr_min_bytes = 146 * w

    data_rec = None
    for r in recs:
        if r.nbytes > 0 and r.nbytes % entry_size == 0 and r.nbytes != entry_size:
            data_rec = r
        elif r.nbytes >= hdr_min_bytes:
            hdata = op2.read_record_bytes(r)
            title = hdata[:128].decode("latin1", errors="ignore").strip()

    if data_rec is None:
        data_rec = recs[-1]

    data = op2.read_record_bytes(data_rec)
    nmodes = len(data) // entry_size
    if nmodes == 0:
        return Eigenvalues(title=title, modes=np.array([]), eigenvalues=np.array([]),
                           radians=np.array([]), cycles=np.array([]),
                           generalized_mass=np.array([]), generalized_stiffness=np.array([]))

    int_fmt = f"{op2.endian}2{op2.mmap_io.int_fmt}"
    flt_fmt = f"{op2.endian}5{'d' if w == 8 else 'f'}"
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


def read_displacements(op2: "FastOP2", table_name: str = "OUGV1") -> dict[int, tuple[np.ndarray, np.ndarray]]:
    """Reads nodal displacements or real mode shapes from OUGV1 / BOUGV1 / OUG1 tables.

    Returns
    -------
    results : dict[int, tuple[np.ndarray, np.ndarray]]
        Map of {subcase_or_mode_id: (node_ids, values_array)},
        where values_array has shape (nnodes, 6) [T1, T2, T3, R1, R2, R3].
    """
    if table_name not in op2.blocks:
        raise KeyError(f"Vector table '{table_name}' not found. Available: {op2.block_names}")

    recs = op2.records(table_name)
    results = {}
    w = op2.word_size
    int_dtype = np.dtype(op2.endian + ("i8" if w == 8 else "i4"))
    flt_dtype = np.dtype(op2.endian + ("f8" if w == 8 else "f4"))

    for k in range(len(recs) - 1):
        hdr_rec = recs[k]
        data_rec = recs[k + 1]

        if hdr_rec.nbytes < 10 * w or data_rec.nbytes < 8 * w:
            continue

        hdr_data = op2.read_record_bytes(hdr_rec)
        ints = struct.unpack_from(f"{op2.endian}10{op2.mmap_io.int_fmt}", hdr_data, 0)
        subcase = int(ints[3])
        mode_num = int(ints[4])
        numwide = int(ints[9]) if len(ints) > 9 else 8

        key_id = mode_num if mode_num > 0 else subcase

        dbytes = op2.read_record_bytes(data_rec)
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


# Dispatcher map connecting table names to their specialized reader functions
TABLE_DISPATCHERS: dict[str, Callable[["FastOP2", str], Any]] = {
    # Eigenvalues
    "LAMA": read_eigenvalues,
    "BLAMA": read_eigenvalues,
    "CLAMA": read_eigenvalues,

    # Nodal displacement and mode shape vectors
    "OUGV1": read_displacements,
    "OUGV2": read_displacements,
    "BOUGV1": read_displacements,
    "OUG1": read_displacements,
    "OPG1": read_displacements,
    "OQG1": read_displacements,
    "OVG1": read_displacements,
}
