"""Specialized table decoders and dispatchers for FastOP2."""
from __future__ import annotations

import struct
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any, Callable
import numpy as np

from pyNastran.op2.fast.mmap_io import FastOP2Error

if TYPE_CHECKING:
    from pyNastran.op2.fast.core import FastOP2

ELEMENT_TYPE_TO_NAME: dict[int, str] = {
    1: "CROD",
    2: "CBEAM",
    3: "CTUBE",
    4: "CSHEAR",
    10: "CONROD",
    11: "CELAS1",
    12: "CELAS2",
    13: "CELAS3",
    14: "CELAS4",
    20: "CDAMP1",
    21: "CDAMP2",
    22: "CDAMP3",
    23: "CDAMP4",
    24: "CVISC",
    33: "CQUAD4",
    34: "CBAR",
    39: "CTETRA",
    64: "CQUAD8",
    67: "CHEXA",
    68: "CPENTA",
    70: "CTRIAR",
    74: "CTRIA3",
    75: "CTRIA6",
    82: "CQUADR",
    95: "CQUAD4_COMPOSITE",
    96: "CQUAD8_COMPOSITE",
    97: "CTRIA3_COMPOSITE",
    98: "CTRIA6_COMPOSITE",
    102: "CBUSH",
    144: "CQUAD4",
    232: "CQUADR_COMPOSITE",
    233: "CTRIAR_COMPOSITE",
}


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


@dataclass
class FailureIndices:
    """Container for composite failure index or strength ratio results."""
    subcase: int
    element_ids: np.ndarray       # (N,) element IDs
    ply_ids: np.ndarray           # (N,) layer / ply IDs
    theories: list[str]           # (N,) failure theories (e.g. 'TSAI-WU', 'HILL')
    direct_index: np.ndarray      # (N,) direct stress/strain failure index (FP)
    shear_index: np.ndarray       # (N,) interlaminar shear failure index (FB)
    max_index: np.ndarray         # (N,) maximum failure index (FMAX)

    def __repr__(self) -> str:
        return (f"FailureIndices(subcase={self.subcase}, entries={len(self.element_ids)}, "
                f"elements={len(np.unique(self.element_ids))})")


@dataclass
class ElementTable:
    """Container for element stresses, strains, or forces for a specific element type."""
    subcase: int
    element_type: int
    element_name: str
    numwide: int
    element_ids: np.ndarray       # (N,) element IDs
    data: np.ndarray              # (N, numwide - 1) result values

    def __repr__(self) -> str:
        return f"ElementTable({self.element_name}, elements={len(self.element_ids)}, cols={self.data.shape[1]})"


@dataclass
class GridPointWeightData:
    """Container for Grid Point Weight Generator (OGPWG) results."""
    reference_point: int
    MO: np.ndarray                # (6, 6) rigid body mass matrix in basic coordinate system
    S: np.ndarray                 # (3, 3) scalar mass partition transformation matrix
    mass: np.ndarray              # (3,) mass in X, Y, Z
    cg: np.ndarray                # (3, 3) CG in X, Y, Z
    IS: np.ndarray                # (3, 3) inertia matrix at CG in principal mass axes
    IQ: np.ndarray                # (3,) principal inertias
    Q: np.ndarray                 # (3, 3) transformation matrix to principal inertia axes

    def __repr__(self) -> str:
        return f"GridPointWeightData(ref_point={self.reference_point}, mass={self.mass[0]:.2e})"


@dataclass
class StrainEnergyTable:
    """Container for element strain energy results (ONRGY1 / ONRGY2)."""
    subcase: int
    element_name: str
    element_ids: np.ndarray       # (N,) element IDs
    energy: np.ndarray            # (N,) strain energy
    percent: np.ndarray           # (N,) percent of total strain energy
    density: np.ndarray           # (N,) energy density

    def __repr__(self) -> str:
        return f"StrainEnergyTable({self.element_name}, elements={len(self.element_ids)})"


@dataclass
class GridPointForcesTable:
    """Container for Grid Point Force Balance results (OGPFB1 / OGPFB2)."""
    subcase: int
    node_ids: np.ndarray          # (N,) node IDs
    element_ids: np.ndarray       # (N,) element IDs (or 0 for total/app-load/spc)
    data: np.ndarray              # (N, 6) [Fx, Fy, Fz, Mx, My, Mz]

    def __repr__(self) -> str:
        return f"GridPointForcesTable(subcase={self.subcase}, entries={len(self.node_ids)})"


@dataclass
class GridPointStressTable:
    """Container for Grid Point Stress results (OGS1 / OGS2)."""
    subcase: int
    numwide: int
    node_ids: np.ndarray          # (N,) node IDs
    data: np.ndarray              # (N, numwide - 1) stress values

    def __repr__(self) -> str:
        return f"GridPointStressTable(subcase={self.subcase}, nodes={len(self.node_ids)})"


@dataclass
class BoltResultsTable:
    """Container for Bolt pretension results (OBOLT1 / OBOLT2)."""
    subcase: int
    bolt_ids: np.ndarray          # (N,) bolt IDs
    element_ids: np.ndarray       # (N,) element IDs
    data: np.ndarray              # (N, 5) [axial_force, shear_1, shear_2, bending_1, bending_2]

    def __repr__(self) -> str:
        return f"BoltResultsTable(subcase={self.subcase}, bolts={len(self.bolt_ids)})"


@dataclass
class GeometryCoordsTable:
    """Container for grid point coordinates (BGPDT / GPDT)."""
    name: str
    node_ids: np.ndarray          # (N,) node IDs
    xyz: np.ndarray               # (N, 3) coordinates

    def __repr__(self) -> str:
        return f"GeometryCoordsTable({self.name}, nodes={len(self.node_ids)})"


@dataclass
class DesignVariablesTable:
    """Container for SOL 200 optimization design variables (DBCOPT / DESCYC)."""
    desvar_ids: np.ndarray        # (N,) DESVAR IDs
    values: np.ndarray            # (N,) current values

    def __repr__(self) -> str:
        return f"DesignVariablesTable(desvars={len(self.desvar_ids)})"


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

    for k in range(1, len(recs) - 1, 2):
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


def read_failure_indices(op2: "FastOP2", table_name: str = "OEFIT") -> dict[int, FailureIndices]:
    """Reads composite failure index or strength ratio tables (OEFIT, OEFITSTN, OESRT).

    Returns
    -------
    results : dict[int, FailureIndices]
        Map of {subcase_id: FailureIndices}.
    """
    if table_name not in op2.blocks:
        raise KeyError(f"Failure index table '{table_name}' not found. Available: {op2.block_names}")

    recs = op2.records(table_name)
    results = {}
    w = op2.word_size

    for k in range(1, len(recs) - 1, 2):
        hdr_rec = recs[k]
        data_rec = recs[k + 1]

        if hdr_rec.nbytes < 10 * w or data_rec.nbytes < 9 * w:
            continue

        hdr_data = op2.read_record_bytes(hdr_rec)
        ints = struct.unpack_from(f"{op2.endian}10{op2.mmap_io.int_fmt}", hdr_data, 0)
        subcase = int(ints[3])
        numwide = int(ints[9]) if len(ints) > 9 else 9

        dbytes = op2.read_record_bytes(data_rec)
        entry_size = numwide * w
        if entry_size == 0 or len(dbytes) % entry_size != 0:
            continue

        nentries = len(dbytes) // entry_size
        if nentries == 0:
            continue

        if w == 4:
            fmt = f"{op2.endian}i8sif4sff4s"
            eids = np.empty(nentries, dtype=np.int32)
            pids = np.empty(nentries, dtype=np.int32)
            theories: list[str] = []
            direct_fi = np.empty(nentries, dtype=np.float32)
            shear_fi = np.empty(nentries, dtype=np.float32)
            max_fi = np.empty(nentries, dtype=np.float32)

            curr_eid = 0
            curr_th = ""
            for j in range(nentries):
                chunk = dbytes[j * 36:(j + 1) * 36]
                out = struct.unpack_from(fmt, chunk, 0)
                eid_raw = out[0]
                th_raw = out[1].decode("latin1", errors="ignore").strip()
                if eid_raw > 0:
                    curr_eid = eid_raw
                    if th_raw:
                        curr_th = th_raw
                eids[j] = curr_eid
                theories.append(curr_th)
                pids[j] = out[2]
                direct_fi[j] = out[3]
                shear_fi[j] = out[5]
                max_fi[j] = out[6]
        else:
            fmt = f"{op2.endian}q16sqd8sdd8s"
            eids = np.empty(nentries, dtype=np.int64)
            pids = np.empty(nentries, dtype=np.int64)
            theories = []
            direct_fi = np.empty(nentries, dtype=np.float64)
            shear_fi = np.empty(nentries, dtype=np.float64)
            max_fi = np.empty(nentries, dtype=np.float64)

            curr_eid = 0
            curr_th = ""
            for j in range(nentries):
                chunk = dbytes[j * 72:(j + 1) * 72]
                out = struct.unpack_from(fmt, chunk, 0)
                eid_raw = out[0]
                th_raw = out[1].decode("latin1", errors="ignore").strip()
                if eid_raw > 0:
                    curr_eid = eid_raw
                    if th_raw:
                        curr_th = th_raw
                eids[j] = curr_eid
                theories.append(curr_th)
                pids[j] = out[2]
                direct_fi[j] = out[3]
                shear_fi[j] = out[5]
                max_fi[j] = out[6]

        results[subcase] = FailureIndices(
            subcase=subcase,
            element_ids=eids,
            ply_ids=pids,
            theories=theories,
            direct_index=direct_fi,
            shear_index=shear_fi,
            max_index=max_fi,
        )

    return results


def read_element_table(op2: "FastOP2", table_name: str) -> dict[int, dict[str, ElementTable]]:
    """Reads element stresses, strains, or forces tables (OES1, OSTR1, OEF1).

    Returns
    -------
    results : dict[int, dict[str, ElementTable]]
        Map of {subcase_id: {element_name: ElementTable}}.
    """
    if table_name not in op2.blocks:
        raise KeyError(f"Element table '{table_name}' not found. Available: {op2.block_names}")

    recs = op2.records(table_name)
    results: dict[int, dict[str, ElementTable]] = {}
    w = op2.word_size
    int_dtype = np.dtype(op2.endian + ("i8" if w == 8 else "i4"))
    flt_dtype = np.dtype(op2.endian + ("f8" if w == 8 else "f4"))

    for k in range(1, len(recs) - 1, 2):
        hdr_rec = recs[k]
        data_rec = recs[k + 1]

        if hdr_rec.nbytes < 10 * w or data_rec.nbytes < 2 * w:
            continue

        hdr_data = op2.read_record_bytes(hdr_rec)
        ints = struct.unpack_from(f"{op2.endian}10{op2.mmap_io.int_fmt}", hdr_data, 0)
        subcase = int(ints[3])
        etype = int(ints[2])
        numwide = int(ints[9])

        dbytes = op2.read_record_bytes(data_rec)
        entry_size = numwide * w
        if entry_size == 0 or len(dbytes) % entry_size != 0:
            continue

        nentries = len(dbytes) // entry_size
        if nentries == 0:
            continue

        ename = ELEMENT_TYPE_TO_NAME.get(etype, f"TYPE_{etype}")

        raw_ints = np.frombuffer(dbytes, dtype=int_dtype).reshape(nentries, numwide)
        raw_flts = np.frombuffer(dbytes, dtype=flt_dtype).reshape(nentries, numwide)

        raw_eids = raw_ints[:, 0]
        # Nastran element headers encode element_id as eid*10 + device_code
        eids = (raw_eids // 10).copy() if (np.all(raw_eids >= 10) and not np.all(raw_eids % 10 == 0)) else raw_eids.copy()
        data_cols = raw_flts[:, 1:].copy()

        if subcase not in results:
            results[subcase] = {}

        results[subcase][ename] = ElementTable(
            subcase=subcase,
            element_type=etype,
            element_name=ename,
            numwide=numwide,
            element_ids=eids,
            data=data_cols,
        )

    return results


def read_grid_point_weight(op2: "FastOP2", table_name: str = "OGPWG") -> GridPointWeightData:
    """Reads Grid Point Weight Generator (OGPWG) mass and CG properties."""
    if table_name not in op2.blocks:
        raise KeyError(f"Table '{table_name}' not found. Available: {op2.block_names}")

    recs = op2.records(table_name)
    w = op2.word_size
    ref_point = 0
    if len(recs) > 1:
        hdr_data = op2.read_record_bytes(recs[1])
        if len(hdr_data) >= 12 * w:
            ints = struct.unpack_from(f"{op2.endian}12{op2.mmap_io.int_fmt}", hdr_data, 0)
            ref_point = int(ints[2])

    data = op2.read_record_bytes(recs[-1])
    flt_dtype = np.dtype(op2.endian + ("f8" if w == 8 else "f4"))
    floats = np.frombuffer(data, dtype=flt_dtype)

    MO = floats[:36].reshape(6, 6).copy()
    S = floats[36:45].reshape(3, 3).copy()
    mxyz = floats[45:57].reshape(3, 4)
    mass = mxyz[:, 0].copy()
    cg = mxyz[:, 1:].copy()
    IS = floats[57:66].reshape(3, 3).copy()
    IQ = floats[66:69].copy()
    Q = floats[69:78].reshape(3, 3).copy()

    return GridPointWeightData(
        reference_point=ref_point,
        MO=MO, S=S, mass=mass, cg=cg, IS=IS, IQ=IQ, Q=Q,
    )


def read_strain_energy(op2: "FastOP2", table_name: str = "ONRGY1") -> dict[int, dict[str, StrainEnergyTable]]:
    """Reads element strain energy results (ONRGY1 / ONRGY2)."""
    if table_name not in op2.blocks:
        raise KeyError(f"Table '{table_name}' not found. Available: {op2.block_names}")

    recs = op2.records(table_name)
    results: dict[int, dict[str, StrainEnergyTable]] = {}
    w = op2.word_size
    int_dtype = np.dtype(op2.endian + ("i8" if w == 8 else "i4"))
    flt_dtype = np.dtype(op2.endian + ("f8" if w == 8 else "f4"))

    for k in range(1, len(recs) - 1, 2):
        hdr_rec = recs[k]
        data_rec = recs[k + 1]

        if hdr_rec.nbytes < 10 * w or data_rec.nbytes < 4 * w:
            continue

        hdr_data = op2.read_record_bytes(hdr_rec)
        ints = struct.unpack_from(f"{op2.endian}10{op2.mmap_io.int_fmt}", hdr_data, 0)
        subcase = int(ints[3])

        # Element name in ONRGY header: words 5..6 (8 bytes in 32-bit, 16 in 64-bit)
        from pyNastran.op2.fast.mmap_io import decode_name
        ename = decode_name(hdr_data[5 * w: 7 * w], w)
        if not ename:
            ename = ELEMENT_TYPE_TO_NAME.get(int(ints[2]), f"TYPE_{ints[2]}")

        dbytes = op2.read_record_bytes(data_rec)
        entry_size = 4 * w
        if entry_size == 0 or len(dbytes) % entry_size != 0:
            continue

        nentries = len(dbytes) // entry_size
        if nentries == 0:
            continue

        raw_ints = np.frombuffer(dbytes, dtype=int_dtype).reshape(nentries, 4)
        raw_flts = np.frombuffer(dbytes, dtype=flt_dtype).reshape(nentries, 4)

        raw_eids = raw_ints[:, 0]
        eids = (raw_eids // 10).copy() if (np.all(raw_eids >= 10) and not np.all(raw_eids % 10 == 0)) else raw_eids.copy()
        energy = raw_flts[:, 1].copy()
        percent = raw_flts[:, 2].copy()
        density = raw_flts[:, 3].copy()

        if subcase not in results:
            results[subcase] = {}

        results[subcase][ename] = StrainEnergyTable(
            subcase=subcase,
            element_name=ename,
            element_ids=eids,
            energy=energy,
            percent=percent,
            density=density,
        )

    return results


def read_grid_point_forces(op2: "FastOP2", table_name: str = "OGPFB1") -> dict[int, GridPointForcesTable]:
    """Reads Grid Point Force Balance results (OGPFB1 / OGPFB2)."""
    if table_name not in op2.blocks:
        raise KeyError(f"Table '{table_name}' not found. Available: {op2.block_names}")

    recs = op2.records(table_name)
    results: dict[int, GridPointForcesTable] = {}
    w = op2.word_size
    int_dtype = np.dtype(op2.endian + ("i8" if w == 8 else "i4"))
    flt_dtype = np.dtype(op2.endian + ("f8" if w == 8 else "f4"))

    for k in range(1, len(recs) - 1, 2):
        hdr_rec = recs[k]
        data_rec = recs[k + 1]

        if hdr_rec.nbytes < 10 * w or data_rec.nbytes < 10 * w:
            continue

        hdr_data = op2.read_record_bytes(hdr_rec)
        ints = struct.unpack_from(f"{op2.endian}10{op2.mmap_io.int_fmt}", hdr_data, 0)
        subcase = int(ints[3])

        dbytes = op2.read_record_bytes(data_rec)
        entry_size = 10 * w
        if entry_size == 0 or len(dbytes) % entry_size != 0:
            continue

        nentries = len(dbytes) // entry_size
        if nentries == 0:
            continue

        raw_ints = np.frombuffer(dbytes, dtype=int_dtype).reshape(nentries, 10)
        raw_flts = np.frombuffer(dbytes, dtype=flt_dtype).reshape(nentries, 10)

        nids = (raw_ints[:, 0] // 10).copy()
        eids = raw_ints[:, 1].copy()
        fm = raw_flts[:, 4:10].copy()

        results[subcase] = GridPointForcesTable(
            subcase=subcase,
            node_ids=nids,
            element_ids=eids,
            data=fm,
        )

    return results


def read_grid_point_stresses(op2: "FastOP2", table_name: str = "OGS1") -> dict[int, GridPointStressTable]:
    """Reads Grid Point Stress results (OGS1 / OGS2)."""
    if table_name not in op2.blocks:
        raise KeyError(f"Table '{table_name}' not found. Available: {op2.block_names}")

    recs = op2.records(table_name)
    results: dict[int, GridPointStressTable] = {}
    w = op2.word_size
    int_dtype = np.dtype(op2.endian + ("i8" if w == 8 else "i4"))
    flt_dtype = np.dtype(op2.endian + ("f8" if w == 8 else "f4"))

    for k in range(1, len(recs) - 1, 2):
        hdr_rec = recs[k]
        data_rec = recs[k + 1]

        if hdr_rec.nbytes < 10 * w or data_rec.nbytes < 2 * w:
            continue

        hdr_data = op2.read_record_bytes(hdr_rec)
        ints = struct.unpack_from(f"{op2.endian}10{op2.mmap_io.int_fmt}", hdr_data, 0)
        subcase = int(ints[3])
        numwide = int(ints[9]) if len(ints) > 9 else 11

        dbytes = op2.read_record_bytes(data_rec)
        entry_size = numwide * w
        if entry_size == 0 or len(dbytes) % entry_size != 0:
            continue

        nentries = len(dbytes) // entry_size
        if nentries == 0:
            continue

        raw_ints = np.frombuffer(dbytes, dtype=int_dtype).reshape(nentries, numwide)
        raw_flts = np.frombuffer(dbytes, dtype=flt_dtype).reshape(nentries, numwide)

        nids = (raw_ints[:, 0] // 10).copy() if np.all(raw_ints[:, 0] >= 10) else raw_ints[:, 0].copy()
        stress_vals = raw_flts[:, 1:].copy()

        results[subcase] = GridPointStressTable(
            subcase=subcase,
            numwide=numwide,
            node_ids=nids,
            data=stress_vals,
        )

    return results


def read_bolt_results(op2: "FastOP2", table_name: str = "OBOLT1") -> dict[int, BoltResultsTable]:
    """Reads Bolt pretension results (OBOLT1 / OBOLT2)."""
    if table_name not in op2.blocks:
        raise KeyError(f"Table '{table_name}' not found. Available: {op2.block_names}")

    recs = op2.records(table_name)
    results: dict[int, BoltResultsTable] = {}
    w = op2.word_size
    int_dtype = np.dtype(op2.endian + ("i8" if w == 8 else "i4"))
    flt_dtype = np.dtype(op2.endian + ("f8" if w == 8 else "f4"))

    for k in range(1, len(recs) - 1, 2):
        hdr_rec = recs[k]
        data_rec = recs[k + 1]

        if hdr_rec.nbytes < 10 * w or data_rec.nbytes < 7 * w:
            continue

        hdr_data = op2.read_record_bytes(hdr_rec)
        ints = struct.unpack_from(f"{op2.endian}10{op2.mmap_io.int_fmt}", hdr_data, 0)
        subcase = int(ints[3])
        numwide = int(ints[9]) if len(ints) > 9 else 7

        dbytes = op2.read_record_bytes(data_rec)
        entry_size = numwide * w
        if entry_size == 0 or len(dbytes) % entry_size != 0:
            continue

        nentries = len(dbytes) // entry_size
        if nentries == 0:
            continue

        raw_ints = np.frombuffer(dbytes, dtype=int_dtype).reshape(nentries, numwide)
        raw_flts = np.frombuffer(dbytes, dtype=flt_dtype).reshape(nentries, numwide)

        bolt_ids = (raw_ints[:, 0] // 10).copy() if np.all(raw_ints[:, 0] >= 10) else raw_ints[:, 0].copy()
        element_ids = raw_ints[:, 1].copy()
        data_vals = raw_flts[:, 2:].copy()

        results[subcase] = BoltResultsTable(
            subcase=subcase,
            bolt_ids=bolt_ids,
            element_ids=element_ids,
            data=data_vals,
        )

    return results


def read_geometry_coords(op2: "FastOP2", table_name: str = "BGPDT") -> GeometryCoordsTable:
    """Reads basic grid point coordinates (BGPDT / GPDT)."""
    if table_name not in op2.blocks:
        raise KeyError(f"Table '{table_name}' not found. Available: {op2.block_names}")

    recs = op2.records(table_name)
    data = op2.read_record_bytes(recs[-1])
    w = op2.word_size
    int_dtype = np.dtype(op2.endian + ("i8" if w == 8 else "i4"))
    flt_dtype = np.dtype(op2.endian + ("f8" if w == 8 else "f4"))

    entry_size = 4 * w
    if len(data) == 0 or len(data) % entry_size != 0:
        raise FastOP2Error(f"Table '{table_name}' payload size {len(data)} is not a multiple of entry size {entry_size}")

    nentries = len(data) // entry_size
    raw_flts = np.frombuffer(data, dtype=flt_dtype).reshape(nentries, 4)

    node_ids = np.arange(1, nentries + 1, dtype=np.int32)
    xyz = raw_flts[:, 1:4].copy()

    return GeometryCoordsTable(
        name=table_name,
        node_ids=node_ids,
        xyz=xyz,
    )


def read_design_variables(op2: "FastOP2", table_name: str = "DBCOPT") -> DesignVariablesTable:
    """Reads SOL 200 optimization design variable history (DBCOPT / DESCYC)."""
    if table_name not in op2.blocks:
        raise KeyError(f"Table '{table_name}' not found. Available: {op2.block_names}")

    recs = op2.records(table_name)
    w = op2.word_size
    int_dtype = np.dtype(op2.endian + ("i8" if w == 8 else "i4"))
    flt_dtype = np.dtype(op2.endian + ("f8" if w == 8 else "f4"))

    if len(recs) >= 2:
        id_data = op2.read_record_bytes(recs[-2])
        val_data = op2.read_record_bytes(recs[-1])
        if len(id_data) > 0 and len(id_data) == len(val_data):
            desvar_ids = np.frombuffer(id_data, dtype=int_dtype).copy()
            values = np.frombuffer(val_data, dtype=flt_dtype).copy()
            return DesignVariablesTable(desvar_ids=desvar_ids, values=values)

    return DesignVariablesTable(desvar_ids=np.array([], dtype=np.int32), values=np.array([], dtype=np.float32))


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
    "RADCONS": read_displacements,
    "RADEATC": read_displacements,

    # Failure Indices & Strength Ratios
    "OEFIT": read_failure_indices,
    "OEFITSTN": read_failure_indices,
    "OESRT": read_failure_indices,

    # Element Stresses
    "OES1": read_element_table,
    "OES1C": read_element_table,
    "OES1X": read_element_table,
    "OES1X1": read_element_table,
    "OESVM1": read_element_table,
    "OESVM1C": read_element_table,
    "RASCONS": read_element_table,
    "RASEATC": read_element_table,

    # Element Strains
    "OSTR1": read_element_table,
    "OSTR1C": read_element_table,
    "OSTR1X": read_element_table,
    "OSTR1ELC": read_element_table,
    "OSTR1PLC": read_element_table,
    "OSTR1THC": read_element_table,
    "RAECONS": read_element_table,

    # Element Forces
    "OEF1": read_element_table,
    "OEF1X": read_element_table,
    "RAFCONS": read_element_table,
    "RAFEATC": read_element_table,

    # Grid Point Weight Generator (Mass & CG)
    "OGPWG": read_grid_point_weight,

    # Strain Energy
    "ONRGY1": read_strain_energy,
    "ONRGY2": read_strain_energy,
    "RANCONS": read_strain_energy,

    # Grid Point Force Balance
    "OGPFB1": read_grid_point_forces,
    "OGPFB2": read_grid_point_forces,
    "RAGCONS": read_grid_point_forces,
    "RAGEATC": read_grid_point_forces,

    # Grid Point Stresses
    "OGS1": read_grid_point_stresses,
    "OGS2": read_grid_point_stresses,

    # Bolt results
    "OBOLT1": read_bolt_results,
    "OBOLT2": read_bolt_results,

    # Geometry coordinates
    "BGPDT": read_geometry_coords,
    "BGPDTS": read_geometry_coords,
    "GPDT": read_geometry_coords,
    "GPDTS": read_geometry_coords,

    # Design history
    "DBCOPT": read_design_variables,
    "DESCYC": read_design_variables,

    # Random element responses
    "OES1XRM": read_element_table,
    "OSTR1XRM": read_element_table,
    "OEF1XRM": read_element_table,
    "CRMS": read_element_table,
    "PSDF": read_element_table,
}
