"""Specialized table decoders and dispatchers for FastOP2."""
from __future__ import annotations

import struct
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any, Callable, Optional, Union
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
    144: "CQUAD4_BILINEAR",
    232: "CQUADR_COMPOSITE",
    233: "CTRIAR_COMPOSITE",
}


def polar_to_cartesian(mag: np.ndarray, phase_deg: np.ndarray) -> np.ndarray:
    """Converts Nastran polar (magnitude, phase in degrees) to complex rectangular (real + 1j*imag)."""
    with np.errstate(all="ignore"):
        ph_rad = np.radians(phase_deg)
        return mag * np.cos(ph_rad) + 1j * mag * np.sin(ph_rad)


@dataclass
class Eigenvalues:
    """Container for real eigenvalue extraction results (LAMA, BLAMA)."""
    title: str
    modes: np.ndarray
    eigenvalues: np.ndarray
    radians: np.ndarray
    cycles: np.ndarray
    generalized_mass: np.ndarray
    generalized_stiffness: np.ndarray
    extraction_order: np.ndarray = field(default_factory=lambda: np.array([], dtype=np.int32))

    def __repr__(self) -> str:
        return (f"Eigenvalues(modes={len(self.modes)}, "
                f"freq_range=[{self.cycles[0]:.2f}..{self.cycles[-1]:.2f}] Hz)"
                if len(self.cycles) > 0 else "Eigenvalues(empty)")


@dataclass
class ComplexEigenvalues:
    """Container for complex eigenvalue extraction results (CLAMA)."""
    title: str
    modes: np.ndarray             # (N,) root / mode numbers
    extraction_order: np.ndarray  # (N,) extraction order
    eigenvalues: np.ndarray       # (N,) complex eigenvalues (eigr + 1j * eigi)
    cycles: np.ndarray            # (N,) frequency in Hz
    damping: np.ndarray           # (N,) damping coefficient

    def __repr__(self) -> str:
        return (f"ComplexEigenvalues(modes={len(self.modes)}, "
                f"freq_range=[{self.cycles[0]:.2f}..{self.cycles[-1]:.2f}] Hz)"
                if len(self.cycles) > 0 else "ComplexEigenvalues(empty)")


@dataclass
class VectorTable:
    """Container for nodal displacement, velocity, acceleration, force, or eigenvector tables."""
    subcase: int
    table_name: str
    table_code: int
    sort_code: int
    is_sort1: bool
    is_sort2: bool
    is_thermal: bool
    format_code: int
    steps: np.ndarray             # (N_steps,) step values (time, freq, mode_id, or eigenvalue)
    modes: np.ndarray             # (N_steps,) mode numbers if modal, else 0
    node_ids: np.ndarray          # (N_nodes,) node IDs
    grid_type: np.ndarray         # (N_nodes,) grid point type (1=GRID, 2=SPOINT, 7=EPOINT)
    data: np.ndarray              # (N_steps, N_nodes, 6) [T1, T2, T3, R1, R2, R3] (float or complex)

    @property
    def dofs(self) -> np.ndarray:
        """Convenience property: if 1 step returns (N_nodes, 6), else (N_steps, N_nodes, 6)."""
        if len(self.steps) == 1:
            return self.data[0]
        return self.data

    def __iter__(self):
        """Allows unpacking: node_ids, dofs = vector_table."""
        return iter((self.node_ids, self.dofs))

    def __getitem__(self, idx: Any) -> Any:
        return self.data[idx]

    def __len__(self) -> int:
        return len(self.steps)

    def __repr__(self) -> str:
        kind = "complex" if np.iscomplexobj(self.data) else "real"
        return (f"VectorTable({self.table_name}, subcase={self.subcase}, "
                f"steps={len(self.steps)}, nodes={len(self.node_ids)}, {kind})")


class VectorDict(dict):
    """Dictionary holding VectorTable results with fallback lookup by subcase or mode number."""
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self._mode_map: dict[int, tuple[np.ndarray, np.ndarray]] = {}

    def get_table(self, key: Union[int, tuple[int, int]]) -> VectorTable:
        """Returns the underlying VectorTable for a subcase or (subcase, table_code)."""
        if isinstance(key, tuple) and key in self:
            return super().__getitem__(key)
        for k, vtab in self.items():
            if (isinstance(k, tuple) and k[0] == key) or k == key:
                return vtab
        raise KeyError(key)

    def __getitem__(self, key: Any) -> Any:
        try:
            return super().__getitem__(key)
        except KeyError:
            pass

        if isinstance(key, int):
            if key in self._mode_map:
                return self._mode_map[key]
            for k, vtab in self.items():
                if isinstance(k, tuple) and k[0] == key:
                    return vtab
        raise KeyError(key)

    def __contains__(self, key: Any) -> bool:
        if super().__contains__(key):
            return True
        if isinstance(key, int):
            if key in self._mode_map:
                return True
            for k in self.keys():
                if isinstance(k, tuple) and k[0] == key:
                    return True
        return False

    def __len__(self) -> int:
        if len(self._mode_map) > 0:
            return len(self._mode_map)
        return super().__len__()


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
    """Container for element stresses, strains, or forces for a specific element type across steps."""
    subcase: int
    element_type: int
    element_name: str
    numwide: int
    element_ids: np.ndarray       # (N,) element IDs
    steps: np.ndarray             # (N_steps,) step values (time, freq, mode_id, etc.)
    data: np.ndarray              # (N_steps, N_elements, N_cols) or (N_elements, N_cols) if 1 step
    is_sort1: bool = True
    table_code: int = 1
    format_code: int = 1

    def __repr__(self) -> str:
        cols = self.data.shape[-1] if self.data.ndim > 1 else 1
        return (f"ElementTable({self.element_name}, subcase={self.subcase}, "
                f"steps={len(self.steps)}, elements={len(self.element_ids)}, cols={cols})")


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


def read_complex_eigenvalues(op2: "FastOP2", table_name: str = "CLAMA") -> ComplexEigenvalues:
    """Reads complex eigenvalue summary table (CLAMA)."""
    if table_name not in op2.blocks:
        raise KeyError(f"Complex eigenvalue table '{table_name}' not found. Available: {op2.block_names}")

    recs = op2.records(table_name)
    if len(recs) < 2:
        raise FastOP2Error(f"Table '{table_name}' has insufficient records ({len(recs)})")

    w = op2.word_size
    title = ""
    entry_size = 6 * w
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
        return ComplexEigenvalues(title=title, modes=np.array([], dtype=np.int32),
                                  extraction_order=np.array([], dtype=np.int32),
                                  eigenvalues=np.array([], dtype=complex),
                                  cycles=np.array([]), damping=np.array([]))

    int_fmt = f"{op2.endian}2{op2.mmap_io.int_fmt}"
    flt_fmt = f"{op2.endian}4{'d' if w == 8 else 'f'}"
    flt_offset = 2 * w

    modes = np.empty(nmodes, dtype=np.int32)
    order = np.empty(nmodes, dtype=np.int32)
    eigenvals = np.empty(nmodes, dtype=np.complex128 if w == 8 else np.complex64)
    cycles = np.empty(nmodes, dtype=np.float64 if w == 8 else np.float32)
    damping = np.empty(nmodes, dtype=np.float64 if w == 8 else np.float32)

    for i in range(nmodes):
        chunk = data[i * entry_size:(i + 1) * entry_size]
        m, o = struct.unpack_from(int_fmt, chunk, 0)
        eigr, eigi, cyc, damp = struct.unpack_from(flt_fmt, chunk, flt_offset)
        modes[i] = int(m)
        order[i] = int(o)
        eigenvals[i] = complex(eigr, eigi)
        cycles[i] = cyc
        damping[i] = damp

    return ComplexEigenvalues(title=title, modes=modes, extraction_order=order,
                              eigenvalues=eigenvals, cycles=cycles, damping=damping)


def read_eigenvalues(op2: "FastOP2", table_name: str = "LAMA") -> Union[Eigenvalues, ComplexEigenvalues]:
    """Reads real or complex eigenvalue summary table (LAMA, BLAMA, or CLAMA)."""
    if table_name == "CLAMA":
        return read_complex_eigenvalues(op2, table_name)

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
        return Eigenvalues(title=title, modes=np.array([], dtype=np.int32),
                           extraction_order=np.array([], dtype=np.int32),
                           eigenvalues=np.array([]), radians=np.array([]),
                           cycles=np.array([]), generalized_mass=np.array([]),
                           generalized_stiffness=np.array([]))

    int_fmt = f"{op2.endian}2{op2.mmap_io.int_fmt}"
    flt_fmt = f"{op2.endian}5{'d' if w == 8 else 'f'}"
    flt_offset = 2 * w

    modes = np.empty(nmodes, dtype=np.int32)
    order = np.empty(nmodes, dtype=np.int32)
    eigenvals = np.empty(nmodes, dtype=np.float64 if w == 8 else np.float32)
    radians = np.empty(nmodes, dtype=np.float64 if w == 8 else np.float32)
    cycles = np.empty(nmodes, dtype=np.float64 if w == 8 else np.float32)
    gen_m = np.empty(nmodes, dtype=np.float64 if w == 8 else np.float32)
    gen_k = np.empty(nmodes, dtype=np.float64 if w == 8 else np.float32)

    for i in range(nmodes):
        chunk = data[i * entry_size:(i + 1) * entry_size]
        m, o = struct.unpack_from(int_fmt, chunk, 0)
        eig, rad, cyc, gm, gk = struct.unpack_from(flt_fmt, chunk, flt_offset)
        modes[i] = int(m)
        order[i] = int(o)
        eigenvals[i] = eig
        radians[i] = rad
        cycles[i] = cyc
        gen_m[i] = gm
        gen_k[i] = gk

    return Eigenvalues(title=title, modes=modes, extraction_order=order,
                       eigenvalues=eigenvals, radians=radians, cycles=cycles,
                       generalized_mass=gen_m, generalized_stiffness=gen_k)


def read_displacements(op2: "FastOP2", table_name: str = "OUGV1") -> VectorDict:
    """Reads nodal displacements, velocities, accelerations, or mode shapes.

    Returns
    -------
    results : VectorDict
        Map of {(subcase, table_code): VectorTable, subcase: VectorTable},
        with backward-compatible support for indexing by mode number.
    """
    if table_name not in op2.blocks:
        raise KeyError(f"Vector table '{table_name}' not found. Available: {op2.block_names}")

    blocks = op2.get_blocks(table_name)
    w = op2.word_size
    int_dtype = np.dtype(op2.endian + ("i8" if w == 8 else "i4"))
    flt_dtype = np.dtype(op2.endian + ("f8" if w == 8 else "f4"))

    tables: dict[tuple[int, int], dict[str, Any]] = {}

    for blk in blocks:
        recs = op2.records(blk)
        for k in range(1, len(recs) - 1, 2):
            hdr_rec = recs[k]
            data_rec = recs[k + 1]

            if hdr_rec.nbytes < 10 * w or data_rec.nbytes < 8 * w:
                continue

            hdr_data = op2.read_record_bytes(hdr_rec)
            ints = struct.unpack_from(f"{op2.endian}10{op2.mmap_io.int_fmt}", hdr_data, 0)
            flts = struct.unpack_from(f"{op2.endian}10{'d' if w == 8 else 'f'}", hdr_data, 0)

            approach_code = int(ints[0])
            tCode = int(ints[1])
            table_code = tCode % 1000
            sort_code = tCode // 1000
            sort_method = 2 if sort_code in (2, 3, 6) else 1
            is_sort1 = (sort_method == 1)
            is_sort2 = (sort_method == 2)
            subcase = int(ints[3])
            mode_num = int(ints[4])
            format_code = int(ints[8])
            numwide = int(ints[9]) if len(ints) > 9 else 8

            is_thermal = False
            if len(hdr_data) >= 23 * w:
                thermal_int = struct.unpack_from(f"{op2.endian}{op2.mmap_io.int_fmt}", hdr_data, 22 * w)[0]
                is_thermal = (thermal_int == 1)

            device_code = approach_code % 10
            analysis_code = (approach_code - device_code) // 10

            if analysis_code == 1:
                step_val = float(ints[4])
            elif analysis_code == 2:
                step_val = float(mode_num if mode_num > 0 else ints[4])
            elif analysis_code in (5, 6, 10):
                step_val = float(flts[4])
            elif analysis_code in (8, 9):
                step_val = float(flts[5] if len(flts) > 5 else flts[4])
            else:
                step_val = float(flts[4] if flts[4] != 0.0 else (mode_num if mode_num > 0 else len(tables)))

            dbytes = op2.read_record_bytes(data_rec)
            entry_size = numwide * w
            if entry_size == 0 or len(dbytes) % entry_size != 0:
                continue

            nentries = len(dbytes) // entry_size
            if nentries == 0:
                continue

            raw_ints = np.frombuffer(dbytes, dtype=int_dtype).reshape(nentries, numwide)
            raw_flts = np.frombuffer(dbytes, dtype=flt_dtype).reshape(nentries, numwide)

            node_ids = (raw_ints[:, 0] // 10).astype(np.int32)
            grid_type = raw_ints[:, 1].astype(np.int32).copy()

            if numwide == 8:
                dofs = raw_flts[:, 2:8].copy()
            elif numwide == 14:
                re = raw_flts[:, 2:8]
                im = raw_flts[:, 8:14]
                if format_code == 3:
                    dofs = polar_to_cartesian(re, im)
                else:
                    dofs = (re + 1j * im).copy()
            else:
                continue

            grp_key = (subcase, table_code)
            if grp_key not in tables:
                tables[grp_key] = {
                    "subcase": subcase,
                    "table_name": table_name,
                    "table_code": table_code,
                    "sort_code": sort_code,
                    "is_sort1": is_sort1,
                    "is_sort2": is_sort2,
                    "is_thermal": is_thermal,
                    "format_code": format_code,
                    "steps": [],
                    "modes": [],
                    "node_ids": node_ids,
                    "grid_type": grid_type,
                    "dofs_list": [],
                }

            tables[grp_key]["steps"].append(step_val)
            tables[grp_key]["modes"].append(mode_num)
            tables[grp_key]["dofs_list"].append(dofs)

    results = VectorDict()
    for grp_key, grp in tables.items():
        steps_arr = np.array(grp["steps"])
        modes_arr = np.array(grp["modes"], dtype=np.int32)
        dofs_stack = np.stack(grp["dofs_list"], axis=0)

        vtab = VectorTable(
            subcase=grp["subcase"],
            table_name=grp["table_name"],
            table_code=grp["table_code"],
            sort_code=grp["sort_code"],
            is_sort1=grp["is_sort1"],
            is_sort2=grp["is_sort2"],
            is_thermal=grp["is_thermal"],
            format_code=grp["format_code"],
            steps=steps_arr,
            modes=modes_arr,
            node_ids=grp["node_ids"],
            grid_type=grp["grid_type"],
            data=dofs_stack,
        )
        results[grp_key] = vtab
        if grp["subcase"] not in results:
            results[grp["subcase"]] = vtab

        for s_idx, m_id in enumerate(grp["modes"]):
            if m_id > 0:
                results._mode_map[m_id] = (grp["node_ids"], dofs_stack[s_idx])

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

    blocks = op2.get_blocks(table_name)
    w = op2.word_size
    int_dtype = np.dtype(op2.endian + ("i8" if w == 8 else "i4"))
    flt_dtype = np.dtype(op2.endian + ("f8" if w == 8 else "f4"))

    # Map: (subcase, ename) -> metadata + step data
    grouped: dict[tuple[int, str], dict[str, Any]] = {}

    for blk in blocks:
        recs = op2.records(blk)
        for k in range(1, len(recs) - 1, 2):
            hdr_rec = recs[k]
            data_rec = recs[k + 1]

            if hdr_rec.nbytes < 10 * w or data_rec.nbytes < 2 * w:
                continue

            hdr_data = op2.read_record_bytes(hdr_rec)
            ints = struct.unpack_from(f"{op2.endian}10{op2.mmap_io.int_fmt}", hdr_data, 0)
            flts = struct.unpack_from(f"{op2.endian}10{'d' if w == 8 else 'f'}", hdr_data, 0)

            approach_code = int(ints[0])
            tCode = int(ints[1])
            table_code = tCode % 1000
            sort_code = tCode // 1000
            sort_method = 2 if sort_code in (2, 3, 6) else 1
            is_sort1 = (sort_method == 1)

            subcase = int(ints[3])
            etype = int(ints[2])
            format_code = int(ints[8])
            numwide = int(ints[9])

            ename = ELEMENT_TYPE_TO_NAME.get(etype, f"TYPE_{etype}")

            device_code = approach_code % 10
            analysis_code = (approach_code - device_code) // 10
            if analysis_code == 1:
                step_val = float(ints[4])
            elif analysis_code in (5, 6, 10):
                step_val = float(flts[4])
            else:
                step_val = float(flts[4] if flts[4] != 0.0 else ints[4])

            dbytes = op2.read_record_bytes(data_rec)
            entry_size = numwide * w
            if entry_size == 0 or len(dbytes) % entry_size != 0:
                continue

            nentries = len(dbytes) // entry_size
            if nentries == 0:
                continue

            raw_ints = np.frombuffer(dbytes, dtype=int_dtype).reshape(nentries, numwide)
            raw_flts = np.frombuffer(dbytes, dtype=flt_dtype).reshape(nentries, numwide)

            raw_eids = raw_ints[:, 0]
            # Nastran SORT1 element headers encode element_id as eid*10 + device_code
            eids = (raw_eids // 10).copy() if is_sort1 else raw_eids.copy()
            data_cols = raw_flts[:, 1:].copy()

            if format_code == 3:
                ncols = data_cols.shape[1]
                if ncols % 2 == 0:
                    half = ncols // 2
                    mag = data_cols[:, :half]
                    phase = data_cols[:, half:]
                    data_cols = polar_to_cartesian(mag, phase)

            key = (subcase, ename)
            if key not in grouped:
                grouped[key] = {
                    "subcase": subcase,
                    "element_type": etype,
                    "element_name": ename,
                    "numwide": numwide,
                    "element_ids": eids,
                    "steps": [],
                    "data_list": [],
                    "is_sort1": is_sort1,
                    "table_code": table_code,
                    "format_code": format_code,
                }

            grouped[key]["steps"].append(step_val)
            grouped[key]["data_list"].append(data_cols)

    results: dict[int, dict[str, ElementTable]] = {}
    for (subcase, ename), grp in grouped.items():
        steps_arr = np.array(grp["steps"])
        data_list = grp["data_list"]
        if len(data_list) == 1:
            data_arr = data_list[0]
        else:
            try:
                data_arr = np.stack(data_list, axis=0)
            except ValueError:
                data_arr = np.array(data_list, dtype=object)

        elem_table = ElementTable(
            subcase=subcase,
            element_type=grp["element_type"],
            element_name=ename,
            numwide=grp["numwide"],
            element_ids=grp["element_ids"],
            steps=steps_arr,
            data=data_arr,
            is_sort1=grp["is_sort1"],
            table_code=grp["table_code"],
            format_code=grp["format_code"],
        )

        if subcase not in results:
            results[subcase] = {}
        results[subcase][ename] = elem_table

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

    blocks = op2.get_blocks(table_name)
    results: dict[int, dict[str, StrainEnergyTable]] = {}
    w = op2.word_size
    int_dtype = np.dtype(op2.endian + ("i8" if w == 8 else "i4"))
    flt_dtype = np.dtype(op2.endian + ("f8" if w == 8 else "f4"))

    for blk in blocks:
        recs = op2.records(blk)
        for k in range(1, len(recs) - 1, 2):
            hdr_rec = recs[k]
            data_rec = recs[k + 1]

            if hdr_rec.nbytes < 10 * w or data_rec.nbytes < 4 * w:
                continue

            hdr_data = op2.read_record_bytes(hdr_rec)
            ints = struct.unpack_from(f"{op2.endian}10{op2.mmap_io.int_fmt}", hdr_data, 0)
            subcase = int(ints[3])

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
            eids = (raw_eids // 10).copy()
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

    blocks = op2.get_blocks(table_name)
    results: dict[int, GridPointForcesTable] = {}
    w = op2.word_size
    int_dtype = np.dtype(op2.endian + ("i8" if w == 8 else "i4"))
    flt_dtype = np.dtype(op2.endian + ("f8" if w == 8 else "f4"))

    for blk in blocks:
        recs = op2.records(blk)
        for k in range(1, len(recs) - 1, 2):
            hdr_rec = recs[k]
            data_rec = recs[k + 1]

            if hdr_rec.nbytes < 10 * w or data_rec.nbytes < 10 * w:
                continue

            hdr_data = op2.read_record_bytes(hdr_rec)
            ints = struct.unpack_from(f"{op2.endian}10{op2.mmap_io.int_fmt}", hdr_data, 0)
            subcase = int(ints[3])
            format_code = int(ints[8])
            numwide = int(ints[9]) if len(ints) > 9 else 10

            dbytes = op2.read_record_bytes(data_rec)
            entry_size = numwide * w
            if entry_size == 0 or len(dbytes) % entry_size != 0:
                continue

            nentries = len(dbytes) // entry_size
            if nentries == 0:
                continue

            raw_ints = np.frombuffer(dbytes, dtype=int_dtype).reshape(nentries, numwide)
            raw_flts = np.frombuffer(dbytes, dtype=flt_dtype).reshape(nentries, numwide)

            nids = (raw_ints[:, 0] // 10).copy()
            eids = raw_ints[:, 1].copy()

            if numwide == 10:
                fm = raw_flts[:, 4:10].copy()
            elif numwide == 16:
                re = raw_flts[:, 4:10]
                im = raw_flts[:, 10:16]
                if format_code == 3:
                    fm = polar_to_cartesian(re, im)
                else:
                    fm = (re + 1j * im).copy()
            else:
                continue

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
    """Reads basic grid point coordinates (BGPDT / BGPDTS) or model coordinates (GPDT / GPDTS)."""
    if table_name not in op2.blocks:
        raise KeyError(f"Table '{table_name}' not found. Available: {op2.block_names}")

    recs = op2.records(table_name)
    w = op2.word_size
    flt_dtype = np.dtype(op2.endian + ("f8" if w == 8 else "f4"))
    int_dtype = np.dtype(op2.endian + ("i8" if w == 8 else "i4"))

    is_gpdt = table_name.startswith("GPDT")
    # GPDT has 7 words per node: [node_id, cp, cd, ps, x, y, z]
    # BGPDT has 4 words per node: [cid, x, y, z]
    numwide = 7 if is_gpdt else 4
    entry_size = numwide * w

    data_rec = None
    for r in recs:
        if r.nbytes > 0 and r.nbytes % entry_size == 0 and r.nbytes != entry_size:
            data_rec = r
            break

    if data_rec is None:
        data_rec = recs[-1]

    data = op2.read_record_bytes(data_rec)
    if len(data) == 0 or len(data) % entry_size != 0:
        raise FastOP2Error(f"Table '{table_name}' payload size {len(data)} is not a multiple of entry size {entry_size}")

    nentries = len(data) // entry_size
    if is_gpdt:
        raw_ints = np.frombuffer(data, dtype=int_dtype).reshape(nentries, 7)
        raw_flts = np.frombuffer(data, dtype=flt_dtype).reshape(nentries, 7)
        node_ids = raw_ints[:, 0].astype(np.int32).copy()
        xyz = raw_flts[:, 4:7].copy()
    else:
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
    "CLAMA": read_complex_eigenvalues,

    # Nodal displacement and mode shape vectors
    "OUGV1": read_displacements,
    "OUGV2": read_displacements,
    "BOUGV1": read_displacements,
    "OUG1": read_displacements,
    "OPG1": read_displacements,
    "OQG1": read_displacements,
    "OQGV1": read_displacements,
    "OQMG1": read_displacements,
    "OPHIG": read_displacements,
    "BOPHIG": read_displacements,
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
