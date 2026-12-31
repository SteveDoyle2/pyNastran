"""Specialized table decoders and dispatchers for FastOP2."""
from __future__ import annotations

import struct
from dataclasses import dataclass, field, replace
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
    69: "CBEND",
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

# Legacy pyNastran element name aliases for backward compatibility with downstream converters
ELEMENT_ALIASES: dict[str, list[str]] = {
    "CBAR": ["CBAR-34"],
    "CQUAD4": ["CQUAD144"],
    "CQUAD4_COMPOSITE": ["QUAD4-nonlinear", "CQUAD4-composite"],
    "CQUADR_COMPOSITE": ["CQUADR-composite"],
    "CTRIA3_COMPOSITE": ["TRIA3-nonlinear", "CTRIA3-composite"],
    "CTRIAR_COMPOSITE": ["CTRIAR-composite"],
}


def polar_to_cartesian(mag: np.ndarray, phase_deg: np.ndarray) -> np.ndarray:
    """Converts Nastran polar (magnitude, phase in degrees) to complex rectangular (real + 1j*imag).

    The conversion is done in double precision and rounded once to the precision of the file (complex64 for float32 data)."""
    mag = np.asarray(mag)
    out = np.empty(mag.shape, dtype=np.complex64 if mag.dtype == np.float32 else np.complex128)
    with np.errstate(all="ignore"):
        ph = np.asarray(phase_deg, dtype=np.float64)
        ph = ph * (np.pi / 180.0)
        m = mag.astype(np.float64)
        out.real = m * np.cos(ph)
        out.imag = m * np.sin(ph)
    return out


def _polar_inplace(res: np.ndarray, raw: np.ndarray, mag_cols: slice, phase_cols: slice) -> None:
    c = polar_to_cartesian(raw[:, mag_cols], raw[:, phase_cols])
    res[:, mag_cols] = c.real
    res[:, phase_cols] = c.imag


def _text_field(raw: bytes, w: int) -> str:
    """Decodes a 128-character header text field (stored with 8-byte words in 64-bit files)."""
    if w == 8:
        raw = b"".join(raw[i:i + 4] for i in range(0, len(raw), 8))
    return raw.decode("latin1", errors="ignore")


def read_block_identity(hdr_data: bytes, w: int) -> dict[str, Any]:
    """Title, subtitle, label and the superelement of an identification record (the 584-byte, or 1168 in 64 bit, header).

    The superelement text is the tail (characters 99..) of the subtitle field, e.g. ``SUPERELEMENT 2       ,   1``.
    Returns superelement ('SUPERELEMENT 2,1' or '' when absent), se_id (the first number, 0 when absent), title,
    subtitle (first 67 characters) and label.
    """
    n = 32 * w  # bytes of one text field (128 characters)
    first = 50 * w
    out = {"superelement": "", "se_id": 0, "title": "", "subtitle": "", "label": ""}
    if len(hdr_data) < first + 3 * n:
        return out
    title = _text_field(hdr_data[first:first + n], w)
    subtitle = _text_field(hdr_data[first + n:first + 2 * n], w)
    label = _text_field(hdr_data[first + 2 * n:first + 3 * n], w)
    out["title"] = title.strip()
    out["subtitle"] = subtitle[:67].strip()
    out["label"] = label.strip()
    tail = subtitle[99:].strip()
    if tail.startswith("SUPERELEMENT"):
        parts = tail.replace(",", " ").split()
        if len(parts) > 1 and parts[1].isdigit():
            out["se_id"] = int(parts[1])
            out["superelement"] = "SUPERELEMENT " + ",".join(parts[1:3])
    return out


def design_cycles_by_block(op2: "FastOP2") -> dict[int, tuple[int, int]]:
    """Optimisation position of every block: {block index: (design cycle, ordinal)}.

    design cycle is the number in the last DESCYC block in front of the block (0 without DESCYC); ordinal counts the
    DESCYC and R1TABRG blocks in front of it (each design cycle writes one of each). read_op2 keeps results of
    different ordinals apart, results of equal ordinals are merged.
    """
    cached = op2.__dict__.get("_design_cycles")
    if cached is not None:
        return cached
    w = op2.word_size
    cur = 0
    count = 0
    out: dict[int, tuple[int, int]] = {}
    for blk in op2.block_list:
        if blk.name == "DESCYC":
            count += 1
            recs = op2.records(blk)
            if len(recs) > 1 and recs[1].nbytes >= w:
                cur = int(struct.unpack_from(op2.endian + op2.mmap_io.int_fmt, op2.read_record_bytes(recs[1], 0, w), 0)[0])
        elif blk.name == "R1TABRG":
            count += 1
        out[blk.index] = (cur, count)
    op2.__dict__["_design_cycles"] = out
    return out


def convert_element_polar_channels(etype: int, numwide: int, raw_flts: np.ndarray, format_code: int,
                                   table_name: str = "") -> np.ndarray:
    """Converts polar magnitude/phase in format_code 3 to Cartesian without corrupting stations/grid IDs.

    The word layout depends on the table: kind F = element forces (OEF*), V = von Mises stress/strain (OESVM*, OSTRVM*),
    S = everything else (stress/strain)."""
    kind = "F" if table_name.startswith("OEF") else "V" if ("VM" in table_name) else "S"
    if format_code != 3:
        return raw_flts
    res = raw_flts.copy()
    if etype == 4 and numwide == 5 and kind == "V":  # CSHEAR von Mises: [max_shear mag, phase, avg_shear mag, phase] -> halves [re, re, im, im]
        c = polar_to_cartesian(raw_flts[:, 1:5:2], raw_flts[:, 2:5:2])
        res[:, 1:3] = c.real
        res[:, 3:5] = c.imag
    elif etype in (1, 3, 4, 10, 11, 12, 13, 14, 20, 21, 22, 23, 24, 102) or (etype == 34 and numwide == 17):
        ncols = raw_flts.shape[1] - 1
        half = ncols // 2
        mag = raw_flts[:, 1:1 + half]
        phase = raw_flts[:, 1 + half:1 + 2 * half]
        c = polar_to_cartesian(mag, phase)
        res[:, 1:1 + half] = c.real
        res[:, 1 + half:1 + 2 * half] = c.imag
    elif etype == 34 and numwide == 19:
        ca = polar_to_cartesian(raw_flts[:, 1:6], raw_flts[:, 6:11])
        cb = polar_to_cartesian(raw_flts[:, 11:15], raw_flts[:, 15:19])
        res[:, 1:6] = ca.real
        res[:, 6:11] = ca.imag
        res[:, 11:15] = cb.real
        res[:, 15:19] = cb.imag
    elif etype == 2 and numwide == 111:
        for s in range(10):
            base = 1 + s * 11
            cm = polar_to_cartesian(raw_flts[:, base + 2:base + 6], raw_flts[:, base + 6:base + 10])
            res[:, base + 2:base + 6] = cm.real
            res[:, base + 6:base + 10] = cm.imag
    elif etype in (33, 74) and numwide == 17 and kind == "F":  # CQUAD4/CTRIA3 element forces: 8 magnitudes, 8 phases
        _polar_inplace(res, raw_flts, slice(1, 9), slice(9, 17))
    elif etype in (64, 70, 75, 82, 144) and numwide in (70, 87) and kind == "F":  # nodal shell forces: [grid, 8 mag, 8 phase] per node
        for base in range(2, numwide, 17):
            _polar_inplace(res, raw_flts, slice(base + 1, base + 9), slice(base + 9, base + 17))
    elif etype in (64, 70, 75, 82, 144) and numwide in (70, 87) and kind == "V":  # nodal shell von Mises: per layer [fd, 3 x (mag, phase), vm]
        for base in range(2, numwide, 17):
            for lay in (base + 1, base + 9):
                _polar_inplace(res, raw_flts, slice(lay + 1, lay + 6, 2), slice(lay + 2, lay + 7, 2))
    elif etype == 74 and numwide == 17 and kind == "V":  # CTRIA3 von Mises: two layers [fd, 3 x (mag, phase), vm] without grid word
        for lay in (1, 9):
            _polar_inplace(res, raw_flts, slice(lay + 1, lay + 6, 2), slice(lay + 2, lay + 7, 2))
    elif etype in (64, 70, 75, 82, 144) and numwide in (62, 77) and kind == "S":  # nodal shell stresses: per layer [fd, 3 x (mag, phase)]
        for base in range(2, numwide, 15):
            for lay in (base + 1, base + 8):
                _polar_inplace(res, raw_flts, slice(lay + 1, lay + 6, 2), slice(lay + 2, lay + 7, 2))
    elif etype in (39, 67, 68) and numwide in (69, 95, 121) and kind == "S":  # solid stresses: [grid, 6 mag, 6 phase] per node
        for base in range(4, numwide, 13):
            _polar_inplace(res, raw_flts, slice(base + 1, base + 7), slice(base + 7, base + 13))
    elif etype in (39, 67, 68) and numwide in (74, 102, 130) and kind == "V":  # solid von Mises: [grid, 6 mag, 6 phase, vm] per node
        for base in range(4, numwide, 14):
            _polar_inplace(res, raw_flts, slice(base + 1, base + 7), slice(base + 7, base + 13))
    elif etype == 2 and numwide == 177 and kind == "F":  # CBEAM forces: 11 stations [grid, sd, 7 mag, 7 phase]
        for base in range(1, numwide, 16):
            _polar_inplace(res, raw_flts, slice(base + 2, base + 9), slice(base + 9, base + 16))
    elif etype == 69 and numwide == 27 and kind == "F":  # CBEND forces: 2 ends [grid, 6 mag, 6 phase]
        for base in range(1, numwide, 13):
            _polar_inplace(res, raw_flts, slice(base + 1, base + 7), slice(base + 7, base + 13))
    elif etype == 69 and numwide == 21 and kind == "S":  # CBEND stresses: 2 ends [grid, angle, 4 mag, 4 phase]
        for base in range(1, numwide, 10):
            _polar_inplace(res, raw_flts, slice(base + 2, base + 6), slice(base + 6, base + 10))
    elif etype in (95, 97, 232, 233) and numwide in (12, 13):  # composite shell (OES1C, OESVM1C): [eid, layer, 5 mag, 5 phase, (vm)]
        _polar_inplace(res, raw_flts, slice(2, 7), slice(7, 12))
    elif etype in (33, 74) and numwide == 15:
        c1 = polar_to_cartesian(raw_flts[:, [2, 4, 6]], raw_flts[:, [3, 5, 7]])
        c2 = polar_to_cartesian(raw_flts[:, [9, 11, 13]], raw_flts[:, [10, 12, 14]])
        res[:, [2, 4, 6]] = c1.real
        res[:, [3, 5, 7]] = c1.imag
        res[:, [9, 11, 13]] = c2.real
        res[:, [10, 12, 14]] = c2.imag
    return res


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
    superelement: str = ""
    block_index: int = 0
    design_cycle: int = 0
    se_id: int = 0
    title: str = ""
    subtitle: str = ""
    label: str = ""
    analysis_code: int = 0
    step_block_index: Optional[np.ndarray] = None
    step_design_cycle: Optional[np.ndarray] = None

    @property
    def dofs(self) -> np.ndarray:
        """Convenience property: if 1 step returns (N_nodes, 6), else (N_steps, N_nodes, 6)."""
        if len(self.steps) == 1:
            return self.data[0]
        return self.data

    @property
    def translations(self) -> np.ndarray:
        """Returns translational DOFs [T1, T2, T3]."""
        return self.data[..., :3]

    @property
    def rotations(self) -> np.ndarray:
        """Returns rotational DOFs [R1, R2, R3]."""
        return self.data[..., 3:]

    @property
    def node_gridtype(self) -> np.ndarray:
        """Returns (nnodes, 2) array of [node_id, grid_type] matching legacy pyNastran."""
        return np.column_stack([self.node_ids, self.grid_type])

    def transform(self, R: np.ndarray) -> "VectorTable":
        """Transforms translational and rotational DOFs by 3x3 or (N_nodes, 3, 3) matrix.

        Parameters
        ----------
        R : np.ndarray
            (3, 3) global transformation matrix or (N_nodes, 3, 3) per-node transformation matrices.

        Returns
        -------
        transformed : VectorTable
            A new VectorTable with transformed DOF data.
        """
        new_data = self.data.copy()
        if R.shape == (3, 3):
            new_data[..., :3] = np.dot(self.data[..., :3], R.T)
            new_data[..., 3:] = np.dot(self.data[..., 3:], R.T)
        elif R.ndim == 3 and R.shape[1:] == (3, 3):
            for s in range(len(self.steps)):
                new_data[s, :, :3] = np.einsum("nij,nj->ni", R, self.data[s, :, :3])
                new_data[s, :, 3:] = np.einsum("nij,nj->ni", R, self.data[s, :, 3:])
        else:
            raise ValueError(f"Expected R with shape (3, 3) or ({len(self.node_ids)}, 3, 3), got {R.shape}")

        return replace(self, data=new_data)

    def transform_to_cid(self, cid: int, coords: dict[int, Any] | None = None,
                         node_cds: dict[int, int] | None = None,
                         nodes: dict[int, np.ndarray] | None = None) -> "VectorTable":
        """Transforms nodal DOFs to target coordinate system CID.

        Parameters
        ----------
        cid : int
            Target coordinate system ID (0 for basic rectangular).
        coords : dict[int, CoordSystem], optional
            Mapping of {cid: CoordSystem}.
        node_cds : dict[int, int], optional
            Per-node displacement coordinate system IDs {node_id: cd}.
            When provided, DOFs are first rotated from each node's CD to basic (CID=0).
        nodes : dict[int, np.ndarray], optional
            Per-node basic coordinates {node_id: xyz_basic}, required for
            cylindrical ('C') or spherical ('S') coordinate systems.

        Returns
        -------
        transformed : VectorTable
        """
        vtab = self
        if node_cds and coords:
            vtab = vtab.transform_to_global(coords=coords, node_cds=node_cds, nodes=nodes)

        if cid == 0:
            return vtab

        if coords is None or cid not in coords:
            raise KeyError(f"Coordinate system {cid} not found in provided coords.")

        target = coords[cid]
        if target.coord_type == "R" or not nodes:
            return vtab.transform(target.rotation_matrix)

        nnodes = len(vtab.node_ids)
        R_per_node = np.empty((nnodes, 3, 3), dtype=float)
        for idx, nid in enumerate(vtab.node_ids):
            xyz = nodes.get(int(nid))
            R_per_node[idx] = target.local_to_basic_matrix(xyz).T
        return vtab.transform(R_per_node)

    def transform_to_global(self, coords: dict[int, Any] | None = None,
                            node_cds: dict[int, int] | None = None,
                            nodes: dict[int, np.ndarray] | None = None) -> "VectorTable":
        """Transforms nodal DOFs from each node's CD to basic/global rectangular (CID=0)."""
        if not coords or not node_cds:
            return self
        nnodes = len(self.node_ids)
        R_per_node = np.broadcast_to(np.eye(3, dtype=float), (nnodes, 3, 3)).copy()
        any_nonbasic = False
        for idx, nid in enumerate(self.node_ids):
            cd = node_cds.get(int(nid), 0)
            if cd != 0 and cd in coords:
                xyz = nodes.get(int(nid)) if nodes is not None else None
                R_per_node[idx] = coords[cd].local_to_basic_matrix(xyz)
                any_nonbasic = True
        if not any_nonbasic:
            return self
        return self.transform(R_per_node)

    def build_dataframe(self):
        """Builds a pandas DataFrame from nodal vector data."""
        import pandas as pd
        cols = ["T1", "T2", "T3", "R1", "R2", "R3"]
        if len(self.steps) == 1:
            return pd.DataFrame(self.dofs, index=self.node_ids, columns=cols)
        idx = pd.MultiIndex.from_product([self.steps, self.node_ids], names=["Step", "NodeID"])
        return pd.DataFrame(self.data.reshape(-1, 6), index=idx, columns=cols)

    def __iter__(self):
        """Allows unpacking: node_ids, dofs = vector_table."""
        return iter((self.node_ids, self.dofs))

    def __getitem__(self, idx: Any) -> Any:
        return self.data[idx]

    def __len__(self) -> int:
        return len(self.steps)

    def __repr__(self) -> str:
        kind = "complex" if np.iscomplexobj(self.data) else "real"
        se_str = f", se={self.superelement!r}" if self.superelement else ""
        return (f"VectorTable({self.table_name}, subcase={self.subcase}{se_str}, "
                f"steps={len(self.steps)}, nodes={len(self.node_ids)}, {kind})")


class VectorDict(dict):
    """Dictionary holding VectorTable results with fallback lookup by subcase or mode number."""
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self._mode_map: dict[int, tuple[np.ndarray, np.ndarray]] = {}

    def get_tables(self, subcase: int) -> list[VectorTable]:
        """Returns all distinct VectorTables matching a subcase ID."""
        subcase = int(subcase)
        matches: list[VectorTable] = []
        seen = set()
        for k, vtab in self.items():
            if isinstance(k, tuple) and k[0] == subcase:
                if id(vtab) not in seen:
                    seen.add(id(vtab))
                    matches.append(vtab)
            elif k == subcase:
                if id(vtab) not in seen:
                    seen.add(id(vtab))
                    matches.append(vtab)
        return matches

    def get_table(self, key: Union[int, tuple]) -> VectorTable:
        """Returns the underlying VectorTable for a subcase, (subcase, table_code), or full tuple key."""
        if isinstance(key, (int, np.integer)):
            key = int(key)
        if isinstance(key, tuple) and key in self:
            return super().__getitem__(key)
        for k, vtab in self.items():
            if (isinstance(k, tuple) and k[0] == key) or k == key:
                return vtab
        raise KeyError(key)

    def __getitem__(self, key: Any) -> Any:
        if isinstance(key, (int, np.integer)):
            key = int(key)
            if key in self._mode_map:
                return self._mode_map[key]
            for k, vtab in self.items():
                if (isinstance(k, tuple) and k[0] == key) or k == key:
                    return vtab

        try:
            return super().__getitem__(key)
        except KeyError:
            pass

        if isinstance(key, tuple):
            for k, vtab in self.items():
                if isinstance(k, tuple) and len(key) <= len(k) and k[:len(key)] == key:
                    return vtab
        raise KeyError(key)

    def __contains__(self, key: Any) -> bool:
        if super().__contains__(key):
            return True
        if isinstance(key, (int, np.integer)):
            key = int(key)
            if key in self._mode_map:
                return True
            for k in self.keys():
                if (isinstance(k, tuple) and k[0] == key) or k == key:
                    return True
        elif isinstance(key, tuple):
            for k in self.keys():
                if isinstance(k, tuple) and len(key) <= len(k) and k[:len(key)] == key:
                    return True
        return False

    def __len__(self) -> int:
        if len(self._mode_map) > 0:
            return len(self._mode_map)
        return super().__len__()


class ElementDict(dict):
    """Dictionary holding ElementTable results with fallback lookup by subcase or full key."""
    def get_tables(self, subcase: int) -> list[dict[str, ElementTable]]:
        """Returns all element table dictionaries matching a subcase ID."""
        subcase = int(subcase)
        matches: list[dict[str, ElementTable]] = []
        seen = set()
        for k, v in self.items():
            if (isinstance(k, tuple) and k[0] == subcase) or k == subcase:
                if id(v) not in seen:
                    seen.add(id(v))
                    matches.append(v)
        return matches

    def get_table(self, key: Union[int, tuple]) -> dict[str, ElementTable]:
        if isinstance(key, (int, np.integer)):
            key = int(key)
        if key in self:
            return super().__getitem__(key)
        if isinstance(key, int):
            for k, v in self.items():
                if (isinstance(k, tuple) and k[0] == key) or k == key:
                    return v
        elif isinstance(key, tuple):
            for k, v in self.items():
                if isinstance(k, tuple) and len(key) <= len(k) and k[:len(key)] == key:
                    return v
        raise KeyError(key)

    def __getitem__(self, key: Any) -> Any:
        try:
            return super().__getitem__(key)
        except KeyError:
            pass
        if isinstance(key, (int, np.integer)):
            key = int(key)
            if key in self:
                return super().__getitem__(key)
            for k, v in self.items():
                if (isinstance(k, tuple) and k[0] == key) or k == key:
                    return v
        elif isinstance(key, tuple):
            sc = int(key[0]) if isinstance(key[0], (int, np.integer)) else key[0]
            if sc in self:
                return super().__getitem__(sc)
            for k, v in self.items():
                if isinstance(k, tuple) and len(key) <= len(k) and k[:len(key)] == key:
                    return v
        raise KeyError(key)

    def __contains__(self, key: Any) -> bool:
        if super().__contains__(key):
            return True
        if isinstance(key, (int, np.integer)):
            key = int(key)
            if super().__contains__(key):
                return True
            for k in self.keys():
                if (isinstance(k, tuple) and k[0] == key) or k == key:
                    return True
        elif isinstance(key, tuple):
            sc = int(key[0]) if isinstance(key[0], (int, np.integer)) else key[0]
            if super().__contains__(sc):
                return True
            for k in self.keys():
                if isinstance(k, tuple) and len(key) <= len(k) and k[:len(key)] == key:
                    return True
        return False


class CaseElementDict(dict):
    """Subcase element table dictionary supporting both canonical and legacy element names."""
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self._aliases: dict[str, str] = {}

    def add_alias(self, alias: str, canonical: str) -> None:
        self._aliases[alias] = canonical

    def __getitem__(self, key: str) -> ElementTable:
        if super().__contains__(key):
            return super().__getitem__(key)
        if key in self._aliases:
            return super().__getitem__(self._aliases[key])
        if isinstance(key, str):
            ukey = key.upper()
            if super().__contains__(ukey):
                return super().__getitem__(ukey)
            if ukey in self._aliases:
                return super().__getitem__(self._aliases[ukey])
        raise KeyError(key)

    def __contains__(self, key: Any) -> bool:
        if super().__contains__(key):
            return True
        if key in self._aliases:
            return True
        if isinstance(key, str):
            ukey = key.upper()
            return super().__contains__(ukey) or ukey in self._aliases
        return False

    def get(self, key: Any, default: Any = None) -> Any:
        try:
            return self[key]
        except KeyError:
            return default


@dataclass
class FailureIndices:
    """Container for composite failure index or strength ratio results."""
    subcase: int
    element_ids: np.ndarray       # (N,) element IDs
    ply_ids: np.ndarray           # (N,) layer / ply IDs
    theories: list[str]           # (N,) failure theories (e.g. 'TSAI-WU', 'HILL')
    direct_index: np.ndarray      # (N_steps, N) or (N,)
    shear_index: np.ndarray       # (N_steps, N) or (N,)
    max_index: np.ndarray         # (N_steps, N) or (N,)
    steps: np.ndarray = field(default_factory=lambda: np.array([], dtype=float))

    def __repr__(self) -> str:
        s_str = f", steps={len(self.steps)}" if len(self.steps) > 1 else ""
        return (f"FailureIndices(subcase={self.subcase}{s_str}, entries={len(self.element_ids)}, "
                f"elements={len(np.unique(self.element_ids))})")


def element_node_ids(etype: int, numwide: int, format_code: int, raw_ints: np.ndarray) -> Optional[np.ndarray]:
    """Grid ids of complex corner shell forces, solid stresses/strains and nodal shell von Mises, from the int32 view.

    Returns an (N, npoints) integer array (0 for the element centre point: its id word holds the node count, not a grid) or None for any other table. The ids are
    read from the integer view of the record, never from the float view (that would give denormals).
    """
    if format_code not in (2, 3):
        return None
    if etype in (64, 70, 75, 82, 144) and numwide in (70, 87):
        cols = [None] + [2 + i * 17 for i in range(1, (numwide - 2) // 17)]
    elif etype in (39, 67, 68) and numwide in (74, 102, 130):
        cols = [None] + [18 + k * 14 for k in range((numwide - 18) // 14)]
    else:
        return None
    return np.stack([np.zeros(len(raw_ints), dtype=raw_ints.dtype) if c is None else raw_ints[:, c] for c in cols], axis=1).copy()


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
    superelement: str = ""
    block_index: int = 0
    design_cycle: int = 0
    se_id: int = 0
    layer_ids: Optional[np.ndarray] = None
    element_node: Optional[np.ndarray] = None  # (N, npoints) integer grid ids of complex corner/solid/nodal-shell tables (0 = element centre)

    @property
    def is_complex(self) -> bool:
        """True for complex and polar tables; decided by the table format code, never by the data values."""
        return self.format_code in (2, 3)

    @property
    def element(self) -> np.ndarray:
        """Returns element IDs array matching legacy pyNastran attribute."""
        return self.element_ids

    @property
    def element_layer(self) -> Optional[np.ndarray]:
        """Returns (N, 2) array of [eid, layer_id] matching legacy pyNastran composite elements."""
        if self.layer_ids is not None:
            return np.column_stack([self.element_ids, self.layer_ids])
        return None

    def build_dataframe(self):
        """Builds a pandas DataFrame from element table data."""
        import pandas as pd
        cols = [f"col_{i}" for i in range(self.data.shape[-1])]
        if len(self.steps) == 1:
            arr = self.data if self.data.ndim == 2 else self.data[0]
            return pd.DataFrame(arr, index=self.element_ids, columns=cols)
        idx = pd.MultiIndex.from_product([self.steps, self.element_ids], names=["Step", "ElementID"])
        return pd.DataFrame(self.data.reshape(-1, self.data.shape[-1]), index=idx, columns=cols)

    def _expand_kind(self):
        """Returns (kind, points) of the row expansion that applies to this table, or (None, 0).

        Only complex/polar tables (format code 2 or 3) expand; real tables never do, whatever their width.
        kinds: "corner" (nodal shell forces, element_node is set), "solid" (CHEXA/CPENTA/CTETRA stresses
        and strains), "nodal" (CQUAD4/CQUAD8/CQUADR/CTRIA6/CTRIAR nodal von Mises), "tria" (CTRIA3).
        """
        if not self.is_complex:
            return None, 0
        ename = self.element_name
        ncols = self.data.shape[-1]
        if self.element_node is not None and ename in ("CQUAD4", "CQUAD8", "CTRIA6", "CQUADR", "CTRIAR") \
                and np.iscomplexobj(self.data) and ncols == 8 * self.element_node.shape[1]:
            return "corner", self.element_node.shape[1]
        if np.iscomplexobj(self.data):
            return None, 0
        if ename in ("CHEXA", "CPENTA", "CTETRA") and ncols in (73, 101, 129):
            return "solid", 9 if ename == "CHEXA" else (7 if ename == "CPENTA" else 5)
        if ename in ("CQUAD4", "CQUAD8", "CQUADR") and ncols == 86:
            return "nodal", 5
        if ename in ("CTRIA6", "CTRIAR") and ncols == 69:
            return "nodal", 4
        if ename == "CTRIA3" and ncols == 16:
            return "tria", 2
        return None, 0

    def expand_rows(self) -> np.ndarray:
        """Returns a COPY of the data with one row per node / layer / point, matching the read_op2 element_node layout.

        Applies to complex and polar tables (format code 2 or 3) only: corner shell forces (8 complex columns per
        node), solid stresses/strains (CHEXA, CPENTA, CTETRA: 6 complex stresses + von Mises per point),
        CQUAD4/CQUAD8/CQUADR/CTRIA6/CTRIAR nodal von Mises (3 complex + von Mises per node and surface), CTRIA3
        von Mises (3 complex + von Mises per surface). The result dtype is complex whenever the table is complex,
        also when every imaginary part is zero. Real tables and other elements are returned unchanged (not copied).
        expand_ids() gives the element and grid ids of the rows.
        """
        f = self.data
        kind, npts = self._expand_kind()
        if kind is None:
            return f
        nsteps = f.shape[0] if f.ndim == 3 else 1
        nelems = f.shape[1] if f.ndim == 3 else f.shape[0]
        if kind == "corner":
            reshaped = f.reshape(nsteps, nelems * npts, 8)
            return reshaped if f.ndim == 3 else reshaped[0]
        if kind == "solid":
            re0 = f[..., 4:10]
            im0 = f[..., 10:16]
            c0 = re0 + 1j * im0
            pts = [np.concatenate([c0, (f[..., 16:17] + 0j).astype(c0.dtype)], axis=-1)]
            for k in range(1, npts):
                base = 17 + (k - 1) * 14
                ck = f[..., base+1:base+7] + 1j * f[..., base+7:base+13]
                pts.append(np.concatenate([ck, (f[..., base+13:base+14] + 0j).astype(ck.dtype)], axis=-1))
            stacked = np.stack(pts, axis=2).reshape(nsteps, nelems * npts, 7)
            return stacked if f.ndim == 3 else stacked[0]
        if kind == "nodal":
            layers = []
            for i in range(npts):
                base = 1 + i * 17
                c1 = f[..., base+2:base+7:2] + 1j * f[..., base+3:base+8:2]
                layers.append(np.concatenate([c1, (f[..., base+8:base+9] + 0j).astype(c1.dtype)], axis=-1))
                c2 = f[..., base+10:base+15:2] + 1j * f[..., base+11:base+16:2]
                layers.append(np.concatenate([c2, (f[..., base+16:base+17] + 0j).astype(c2.dtype)], axis=-1))
            stacked = np.stack(layers, axis=2).reshape(nsteps, nelems * 2 * npts, 4)
            return stacked if f.ndim == 3 else stacked[0]
        layers = []
        for lay in (0, 8):
            c = f[..., lay+1:lay+6:2] + 1j * f[..., lay+2:lay+7:2]
            layers.append(np.concatenate([c, (f[..., lay+7:lay+8] + 0j).astype(c.dtype)], axis=-1))
        stacked = np.stack(layers, axis=2).reshape(nsteps, nelems * 2, 4)
        return stacked if f.ndim == 3 else stacked[0]

    def expand_ids(self):
        """Returns (element_ids, node_ids) of the rows of expand_rows() (copies).

        node_ids is the integer grid id of each row (0 = element centre), None where the table holds none
        (CTRIA surfaces). For a table that does not expand, returns (element_ids, None).
        """
        kind, npts = self._expand_kind()
        if kind is None:
            return self.element_ids, None
        if kind == "tria":
            return np.repeat(self.element_ids, 2), None
        nodes = self.element_node
        if nodes is None:
            return np.repeat(self.element_ids, 2 * npts if kind == "nodal" else npts), None
        if kind == "nodal":
            return np.repeat(self.element_ids, 2 * npts), np.repeat(nodes, 2, axis=1).ravel()
        return np.repeat(self.element_ids, npts), nodes.ravel()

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
    superelement: str = ""

    def __repr__(self) -> str:
        se_str = f", se={self.superelement!r}" if self.superelement else ""
        return f"GridPointWeightData(ref_point={self.reference_point}, mass={self.mass[0]:.2e}{se_str})"


class GridPointWeightDict(dict):
    """Dictionary of GridPointWeightData objects by superelement/reference point with attribute forwarding."""
    def __getattr__(self, name: str) -> Any:
        if self:
            first = next(iter(self.values()))
            if hasattr(first, name):
                return getattr(first, name)
        raise AttributeError(f"'GridPointWeightDict' object has no attribute '{name}'")


@dataclass
class StrainEnergyTable:
    """Container for element strain or kinetic energy results (ONRGY1 / ONRGY2 / OEKE1)."""
    subcase: int
    element_name: str
    element_ids: np.ndarray       # (N,) element IDs (int or str for DMIG)
    energy: np.ndarray            # (N_steps, N) or (N,) strain or kinetic energy
    percent: np.ndarray           # (N_steps, N) or (N,) percent of total energy
    density: np.ndarray           # (N_steps, N) or (N,) energy density
    steps: np.ndarray = field(default_factory=lambda: np.array([], dtype=float))
    superelement: str = ""
    block_index: int = 0
    design_cycle: int = 0
    se_id: int = 0
    aux: Optional[np.ndarray] = None
    eigns: Optional[np.ndarray] = None
    mode_cycles: Optional[np.ndarray] = None
    table_name: str = "ONRGY1"

    def __repr__(self) -> str:
        s_str = f", steps={len(self.steps)}" if len(self.steps) > 1 else ""
        return f"StrainEnergyTable({self.element_name}, subcase={self.subcase}{s_str}, elements={len(self.element_ids)})"


@dataclass
class GridPointForcesTable:
    """Container for Grid Point Force Balance results (OGPFB1 / OGPFB2)."""
    subcase: int
    node_ids: np.ndarray          # (N,) node IDs
    element_ids: np.ndarray       # (N,) element IDs (or 0 for total/app-load/spc)
    data: np.ndarray              # (N_steps, N, 6) or (N, 6) [Fx, Fy, Fz, Mx, My, Mz]
    steps: np.ndarray = field(default_factory=lambda: np.array([], dtype=float))
    node_ids_by_step: Optional[np.ndarray] = None      # (N_steps, N)
    element_ids_by_step: Optional[np.ndarray] = None   # (N_steps, N)
    n_rows: Optional[np.ndarray] = None                # (N_steps,)

    def __repr__(self) -> str:
        s_str = f", steps={len(self.steps)}" if len(self.steps) > 1 else ""
        return f"GridPointForcesTable(subcase={self.subcase}{s_str}, entries={len(self.node_ids)})"


@dataclass
class GridPointStressTable:
    """Container for Grid Point Stress results (OGS1 / OGS2)."""
    subcase: int
    numwide: int
    node_ids: np.ndarray          # (N,) node IDs
    data: np.ndarray              # (N_steps, N, cols) or (N, cols) stress values
    steps: np.ndarray = field(default_factory=lambda: np.array([], dtype=float))
    table_code: int = 26

    def __repr__(self) -> str:
        s_str = f", steps={len(self.steps)}" if len(self.steps) > 1 else ""
        return f"GridPointStressTable(subcase={self.subcase}{s_str}, nodes={len(self.node_ids)})"


class GridPointStressDict(dict):
    """Dictionary holding GridPointStressTable results by (subcase, table_code) with fallback lookup."""
    def __getitem__(self, key: Any) -> Any:
        try:
            return super().__getitem__(key)
        except KeyError:
            pass
        if isinstance(key, (int, np.integer)):
            key = int(key)
            for k, v in self.items():
                if isinstance(k, tuple) and k[0] == key:
                    return v
        raise KeyError(key)

    def __contains__(self, key: Any) -> bool:
        if super().__contains__(key):
            return True
        if isinstance(key, (int, np.integer)):
            key = int(key)
            for k in self.keys():
                if isinstance(k, tuple) and k[0] == key:
                    return True
        return False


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
        with backward-compatible support for indexing by mode number and superelement.
    """
    if table_name not in op2.blocks:
        raise KeyError(f"Vector table '{table_name}' not found. Available: {op2.block_names}")

    blocks = op2.get_blocks(table_name)
    w = op2.word_size
    int_dtype = np.dtype(op2.endian + ("i8" if w == 8 else "i4"))
    flt_dtype = np.dtype(op2.endian + ("f8" if w == 8 else "f4"))

    tables: dict[tuple, dict[str, Any]] = {}
    dcycles = design_cycles_by_block(op2)

    for blk_idx, blk in enumerate(blocks):
        recs = op2.records(blk)
        b_idx = getattr(blk, "index", blk_idx)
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
            format_code = int(ints[8])
            numwide = int(ints[9]) if len(ints) > 9 else 8
            device_code = approach_code % 10
            analysis_code = (approach_code - device_code) // 10
            mode_num = int(ints[4]) if analysis_code in (2, 9) else 0

            is_thermal = False
            if len(hdr_data) >= 23 * w:
                thermal_int = struct.unpack_from(f"{op2.endian}{op2.mmap_io.int_fmt}", hdr_data, 22 * w)[0]
                is_thermal = (thermal_int == 1)

            ident = read_block_identity(hdr_data, w)
            superelement = ident["superelement"]
            se_id = ident["se_id"]
            design_cycle, opt_count = dcycles.get(b_idx, (0, 0))

            if analysis_code in (2, 9):
                step_val = float(ints[4])
            elif analysis_code == 1:
                step_val = float(ints[4])
            elif analysis_code in (5, 6, 10):
                step_val = float(flts[4])
            elif analysis_code in (8,):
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

            if is_sort2:
                # SORT2: header word 4 is node_id * 10 + device_code; data word 0 is step value across all steps
                nid = int(ints[4]) // 10
                gtype = int(raw_ints[0, 1])
                step_vals = (raw_ints[:, 0].astype(float) if analysis_code in (1, 2, 9)
                             else raw_flts[:, 0].astype(float))
                mode_vals = (raw_ints[:, 0].copy() if analysis_code in (2, 9)
                             else np.zeros(nentries, dtype=int_dtype))

                grp_key = (subcase, table_code, analysis_code, sort_method, opt_count, superelement, 0)
                while grp_key in tables and (len(tables[grp_key]["steps"]) != len(step_vals)
                                             or not np.array_equal(tables[grp_key]["steps"], step_vals)):
                    grp_key = grp_key[:-1] + (grp_key[-1] + 1,)

                if grp_key not in tables:
                    tables[grp_key] = {
                        "subcase": subcase,
                        "table_name": table_name,
                        "table_code": table_code,
                        "analysis_code": analysis_code,
                        "sort_code": sort_code,
                        "is_sort1": is_sort1,
                        "is_sort2": is_sort2,
                        "is_thermal": is_thermal,
                        "format_code": format_code,
                        "steps": step_vals,
                        "modes": mode_vals,
                        "node_ids": [],
                        "grid_type": [],
                        "dofs_list": [],
                        "superelement": superelement,
                        "block_index": b_idx,
                        "design_cycle": design_cycle,
                        "se_id": se_id,
                        "title": ident["title"],
                        "subtitle": ident["subtitle"],
                        "label": ident["label"],
                        "step_block": [b_idx] * nentries,
                        "step_cycle": [design_cycle] * nentries,
                    }

                tables[grp_key]["node_ids"].append(nid)
                tables[grp_key]["grid_type"].append(gtype)
                tables[grp_key]["dofs_list"].append(dofs)
            else:
                node_ids = (raw_ints[:, 0] // 10).copy()
                grid_type = raw_ints[:, 1].copy()

                grp_key = (subcase, table_code, analysis_code, sort_method, opt_count, superelement, 0)
                while grp_key in tables and (len(tables[grp_key]["node_ids"]) != len(node_ids)
                                             or not np.array_equal(tables[grp_key]["node_ids"], node_ids)):
                    grp_key = grp_key[:-1] + (grp_key[-1] + 1,)

                if grp_key not in tables:
                    tables[grp_key] = {
                        "subcase": subcase,
                        "table_name": table_name,
                        "table_code": table_code,
                        "analysis_code": analysis_code,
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
                        "superelement": superelement,
                        "block_index": b_idx,
                        "design_cycle": design_cycle,
                        "se_id": se_id,
                        "title": ident["title"],
                        "subtitle": ident["subtitle"],
                        "label": ident["label"],
                        "step_block": [],
                        "step_cycle": [],
                    }

                tables[grp_key]["step_block"].append(b_idx)
                tables[grp_key]["step_cycle"].append(design_cycle)
                tables[grp_key]["steps"].append(step_val)
                tables[grp_key]["modes"].append(mode_num)
                tables[grp_key]["dofs_list"].append(dofs)

    results = VectorDict()
    for ordinal, (grp_key, grp) in enumerate(tables.items()):
        if grp["is_sort2"]:
            steps_arr = np.asarray(grp["steps"])
            modes_arr = np.asarray(grp["modes"], dtype=int_dtype)
            node_ids_arr = np.array(grp["node_ids"], dtype=int_dtype)
            grid_type_arr = np.array(grp["grid_type"], dtype=int_dtype)
            dofs_stack = np.stack(grp["dofs_list"], axis=1)
        else:
            steps_arr = np.array(grp["steps"])
            modes_arr = np.array(grp["modes"], dtype=int_dtype)
            node_ids_arr = grp["node_ids"]
            grid_type_arr = grp["grid_type"]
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
            analysis_code=grp["analysis_code"],
            steps=steps_arr,
            modes=modes_arr,
            node_ids=node_ids_arr,
            grid_type=grid_type_arr,
            data=dofs_stack,
            superelement=grp["superelement"],
            block_index=grp["block_index"],
            design_cycle=grp["design_cycle"],
            se_id=grp["se_id"],
            title=grp["title"],
            subtitle=grp["subtitle"],
            label=grp["label"],
            step_block_index=np.array(grp["step_block"], dtype=np.int64),
            step_design_cycle=np.array(grp["step_cycle"], dtype=np.int64),
        )

        short = (grp["subcase"], grp["table_code"])
        key = short
        if dict.__contains__(results, key):
            key = short + (grp["superelement"],) if grp["superelement"] else short + (ordinal,)
            if dict.__contains__(results, key):
                key = short + (grp["superelement"], ordinal)
        dict.__setitem__(results, key, vtab)

        # Also store under canonical block identity and fallback keys
        dict.__setitem__(results, (grp["subcase"], grp["table_code"], grp["se_id"], grp["design_cycle"]), vtab)
        if not dict.__contains__(results, (grp["subcase"], grp["table_code"], grp["se_id"])):
            dict.__setitem__(results, (grp["subcase"], grp["table_code"], grp["se_id"]), vtab)
        if not dict.__contains__(results, grp["subcase"]):
            dict.__setitem__(results, grp["subcase"], vtab)
        if grp["superelement"] and not dict.__contains__(results, (grp["subcase"], grp["table_code"], grp["superelement"])):
            dict.__setitem__(results, (grp["subcase"], grp["table_code"], grp["superelement"]), vtab)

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

    blocks = op2.get_blocks(table_name)
    w = op2.word_size
    int_dtype = np.dtype(op2.endian + ("i8" if w == 8 else "i4"))
    flt_dtype = np.dtype(op2.endian + ("f8" if w == 8 else "f4"))

    grouped: dict[int, dict[str, Any]] = {}

    for blk in blocks:
        recs = op2.records(blk)
        for k in range(1, len(recs) - 1, 2):
            hdr_rec = recs[k]
            data_rec = recs[k + 1]

            if hdr_rec.nbytes < 10 * w or data_rec.nbytes < 9 * w:
                continue

            hdr_data = op2.read_record_bytes(hdr_rec)
            ints = struct.unpack_from(f"{op2.endian}10{op2.mmap_io.int_fmt}", hdr_data, 0)
            flts = struct.unpack_from(f"{op2.endian}10{'d' if w == 8 else 'f'}", hdr_data, 0)
            subcase = int(ints[3])
            mode_num = int(ints[4])
            step_val = float(flts[4] if flts[4] != 0.0 else (mode_num if mode_num > 0 else len(grouped)))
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
                eids = np.empty(nentries, dtype=int_dtype)
                pids = np.empty(nentries, dtype=int_dtype)
                theories: list[str] = []
                direct_fi = np.empty(nentries, dtype=flt_dtype)
                shear_fi = np.empty(nentries, dtype=flt_dtype)
                max_fi = np.empty(nentries, dtype=flt_dtype)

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
                eids = np.empty(nentries, dtype=int_dtype)
                pids = np.empty(nentries, dtype=int_dtype)
                theories = []
                direct_fi = np.empty(nentries, dtype=flt_dtype)
                shear_fi = np.empty(nentries, dtype=flt_dtype)
                max_fi = np.empty(nentries, dtype=flt_dtype)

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

            if subcase not in grouped:
                grouped[subcase] = {
                    "subcase": subcase,
                    "element_ids": eids,
                    "ply_ids": pids,
                    "theories": theories,
                    "steps": [],
                    "direct_list": [],
                    "shear_list": [],
                    "max_list": [],
                }

            grouped[subcase]["steps"].append(step_val)
            grouped[subcase]["direct_list"].append(direct_fi)
            grouped[subcase]["shear_list"].append(shear_fi)
            grouped[subcase]["max_list"].append(max_fi)

    results: dict[int, FailureIndices] = {}
    for subcase, grp in grouped.items():
        steps_arr = np.array(grp["steps"])
        d_list = grp["direct_list"]
        s_list = grp["shear_list"]
        m_list = grp["max_list"]

        if len(d_list) == 1:
            direct_arr = d_list[0]
            shear_arr = s_list[0]
            max_arr = m_list[0]
        else:
            try:
                direct_arr = np.stack(d_list, axis=0)
                shear_arr = np.stack(s_list, axis=0)
                max_arr = np.stack(m_list, axis=0)
            except ValueError:
                direct_arr = np.array(d_list, dtype=object)
                shear_arr = np.array(s_list, dtype=object)
                max_arr = np.array(m_list, dtype=object)

        results[subcase] = FailureIndices(
            subcase=subcase,
            element_ids=grp["element_ids"],
            ply_ids=grp["ply_ids"],
            theories=grp["theories"],
            direct_index=direct_arr,
            shear_index=shear_arr,
            max_index=max_arr,
            steps=steps_arr,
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
    dcycles = design_cycles_by_block(op2)

    for blk_idx, blk in enumerate(blocks):
        recs = op2.records(blk)
        b_idx = getattr(blk, "index", blk_idx)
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

            ident = read_block_identity(hdr_data, w)
            superelement = ident["superelement"]
            se_id = ident["se_id"]
            design_cycle = dcycles.get(b_idx, (0, 0))[0]

            device_code = approach_code % 10
            analysis_code = (approach_code - device_code) // 10
            if analysis_code in (2, 9):
                step_val = float(ints[4])
            elif analysis_code == 1:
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

            if is_sort1:
                raw_eids = raw_ints[:, 0]
                # Nastran SORT1 element headers encode element_id as eid*10 + device_code
                eids = (raw_eids // 10).copy()
            else:
                # Nastran SORT2: header word 4 is eid*10 + device_code; data word 0 is step value
                sort2_eid = int(ints[4]) // 10
                sort2_steps = (raw_ints[:, 0].astype(float) if analysis_code in (1, 2, 9)
                               else raw_flts[:, 0].astype(float))
                eids = np.array([sort2_eid], dtype=int_dtype)

            conv_flts = convert_element_polar_channels(etype, numwide, raw_flts, format_code, table_name)
            data_cols = conv_flts[:, 1:].copy()
            layer_ids = None
            if etype in (95, 96, 97, 98, 232, 233):
                layer_ids = raw_ints[:, 1].copy()
            element_node = element_node_ids(etype, numwide, format_code, raw_ints)

            if format_code in (2, 3):
                if etype in (1, 3, 4, 10, 11, 12, 13, 14, 20, 21, 22, 23, 24, 34, 102):
                    ncols = data_cols.shape[1]
                    if ncols % 2 == 0:
                        half = ncols // 2
                        data_cols = (data_cols[:, :half] + 1j * data_cols[:, half:]).copy()
                elif etype in (33, 74) and numwide == 17 and table_name.startswith("OEF"):
                    # CQUAD4 / CTRIA3 element forces: 8 real, 8 imag -> 8 complex forces
                    data_cols = (data_cols[:, :8] + 1j * data_cols[:, 8:16]).copy()
                elif etype in (64, 70, 75, 82, 144) and numwide in (70, 87) and table_name.startswith("OEF"):
                    # Nodal shell forces: 8 complex per node; the grid ids stay an integer array (element_node)
                    nnodes = 5 if numwide == 87 else 4
                    node_blocks = []
                    for i in range(nnodes):
                        base = 1 + i * 17
                        node_blocks.append(data_cols[:, base+1:base+9] + 1j * data_cols[:, base+9:base+17])
                    data_cols = np.concatenate(node_blocks, axis=-1)
                elif etype in (95, 97, 232, 233):
                    if numwide == 13:
                        # Composite shell von Mises (OESVM1C, OSTRVM1C): [layer, 5 real, 5 imag, von_mises]
                        c_stresses = data_cols[:, 1:6] + 1j * data_cols[:, 6:11]
                        vm = (data_cols[:, 11:12] + 0j).astype(c_stresses.dtype)
                        data_cols = np.concatenate([c_stresses, vm], axis=-1)
                    elif numwide == 12:
                        # Standard composite stress/strain (OES1C, OSTR1C): [layer, 5 real, 5 imag]
                        data_cols = (data_cols[:, 1:6] + 1j * data_cols[:, 6:11]).copy()

            if is_sort1 and analysis_code in (2, 9) and step_val > 0:
                cand_key = (subcase, table_code, se_id, 0, ename)
                if cand_key in grouped and len(grouped[cand_key]["element_ids"]) == len(eids) and np.array_equal(grouped[cand_key]["element_ids"], eids):
                    key = cand_key
                else:
                    key = (subcase, table_code, se_id, design_cycle, ename)
            else:
                key = (subcase, table_code, se_id, design_cycle, ename)

            if is_sort1:
                if key not in grouped:
                    grouped[key] = {
                        "subcase": subcase,
                        "element_type": etype,
                        "element_name": ename,
                        "numwide": numwide,
                        "element_ids": eids,
                        "layer_ids": layer_ids,
                        "element_node": element_node,
                        "steps": [],
                        "data_list": [],
                        "is_sort1": is_sort1,
                        "table_code": table_code,
                        "format_code": format_code,
                        "superelement": superelement,
                        "block_index": b_idx,
                        "design_cycle": design_cycle,
                        "se_id": se_id,
                    }

                grouped[key]["steps"].append(step_val)
                grouped[key]["data_list"].append(data_cols)
            else:
                if key not in grouped:
                    grouped[key] = {
                        "subcase": subcase,
                        "element_type": etype,
                        "element_name": ename,
                        "numwide": numwide,
                        "element_ids": [],
                        "layer_ids": [] if layer_ids is not None else None,
                        "element_node": [] if element_node is not None else None,
                        "steps": sort2_steps,
                        "data_list": [],
                        "is_sort1": is_sort1,
                        "table_code": table_code,
                        "format_code": format_code,
                        "superelement": superelement,
                        "block_index": b_idx,
                        "design_cycle": design_cycle,
                        "se_id": se_id,
                    }

                grouped[key]["element_ids"].append(sort2_eid)
                if grouped[key]["layer_ids"] is not None and layer_ids is not None:
                    grouped[key]["layer_ids"].append(int(layer_ids[0]))
                if grouped[key]["element_node"] is not None and element_node is not None:
                    grouped[key]["element_node"].append(element_node[0])
                grouped[key]["data_list"].append(data_cols)

    results = ElementDict()
    block_tables: dict[tuple, dict[str, ElementTable]] = {}

    for (subcase, table_code, se_id, design_cycle, ename), grp in grouped.items():
        blk_key = (subcase, table_code, se_id, design_cycle)
        if blk_key not in block_tables:
            block_tables[blk_key] = CaseElementDict()

        data_list = grp["data_list"]
        if grp["is_sort1"]:
            steps_arr = np.array(grp["steps"])
            eids_arr = grp["element_ids"]
            lids_arr = grp["layer_ids"]
            enode_arr = grp["element_node"]
            if len(data_list) == 1:
                data_arr = data_list[0]
            else:
                try:
                    data_arr = np.stack(data_list, axis=0)
                except ValueError:
                    data_arr = np.array(data_list, dtype=object)
        else:
            steps_arr = np.asarray(grp["steps"])
            eids_arr = np.array(grp["element_ids"], dtype=int_dtype)
            lids_arr = np.array(grp["layer_ids"], dtype=int_dtype) if grp["layer_ids"] is not None else None
            enode_arr = np.stack(grp["element_node"], axis=0) if grp["element_node"] else None
            try:
                stacked = np.stack(data_list, axis=1)  # (nsteps, nelems, ncols)
                data_arr = stacked[0] if len(steps_arr) == 1 else stacked
            except ValueError:
                data_arr = np.array(data_list, dtype=object)

        elem_table = ElementTable(
            subcase=subcase,
            element_type=grp["element_type"],
            element_name=ename,
            numwide=grp["numwide"],
            element_ids=eids_arr,
            steps=steps_arr,
            data=data_arr,
            is_sort1=grp["is_sort1"],
            table_code=table_code,
            format_code=grp["format_code"],
            superelement=grp["superelement"],
            block_index=grp["block_index"],
            design_cycle=design_cycle,
            se_id=se_id,
            layer_ids=lids_arr,
            element_node=enode_arr,
        )
        block_tables[blk_key][ename] = elem_table
        for alias in ELEMENT_ALIASES.get(ename, []):
            block_tables[blk_key].add_alias(alias, ename)

    for blk_key, edict in block_tables.items():
        subcase, table_code, se_id, design_cycle = blk_key
        if not dict.__contains__(results, subcase):
            dict.__setitem__(results, subcase, edict)

    return results


def read_grid_point_weight(op2: "FastOP2", table_name: str = "OGPWG") -> Union[GridPointWeightData, GridPointWeightDict]:
    """Reads Grid Point Weight Generator (OGPWG) mass and CG properties across all blocks."""
    if table_name not in op2.blocks:
        raise KeyError(f"Table '{table_name}' not found. Available: {op2.block_names}")

    blocks = op2.get_blocks(table_name)
    w = op2.word_size
    flt_dtype = np.dtype(op2.endian + ("f8" if w == 8 else "f4"))
    results = GridPointWeightDict()

    for idx, blk in enumerate(blocks):
        recs = op2.records(blk)
        ref_point = 0
        superelement = ""
        if len(recs) > 1:
            hdr_data = op2.read_record_bytes(recs[1])
            if len(hdr_data) >= 12 * w:
                ints = struct.unpack_from(f"{op2.endian}12{op2.mmap_io.int_fmt}", hdr_data, 0)
                ref_point = int(ints[2])
            pos = hdr_data.find(b"SUPERELEMENT")
            if pos != -1:
                superelement = hdr_data[pos:pos + 30].decode("latin1", errors="ignore").strip().rstrip(",").strip()

        data = op2.read_record_bytes(recs[-1])
        if len(data) < 78 * w:
            continue
        floats = np.frombuffer(data, dtype=flt_dtype)

        MO = floats[:36].reshape(6, 6).copy()
        S = floats[36:45].reshape(3, 3).copy()
        mxyz = floats[45:57].reshape(3, 4)
        mass = mxyz[:, 0].copy()
        cg = mxyz[:, 1:].copy()
        IS = floats[57:66].reshape(3, 3).copy()
        IQ = floats[66:69].copy()
        Q = floats[69:78].reshape(3, 3).copy()

        gpw = GridPointWeightData(
            reference_point=ref_point,
            MO=MO, S=S, mass=mass, cg=cg, IS=IS, IQ=IQ, Q=Q,
            superelement=superelement,
        )
        key = superelement if superelement else (ref_point if ref_point not in results else idx)
        results[key] = gpw

    if len(results) == 1 and not next(iter(results.values())).superelement:
        return next(iter(results.values()))
    return results


def read_strain_energy(op2: "FastOP2", table_name: str = "ONRGY1") -> dict[int, dict[str, StrainEnergyTable]]:
    """Reads element strain energy results (ONRGY1 / ONRGY2)."""
    if table_name not in op2.blocks:
        raise KeyError(f"Table '{table_name}' not found. Available: {op2.block_names}")

    blocks = op2.get_blocks(table_name)
    w = op2.word_size
    int_dtype = np.dtype(op2.endian + ("i8" if w == 8 else "i4"))
    flt_dtype = np.dtype(op2.endian + ("f8" if w == 8 else "f4"))

    # Group by (subcase, ename)
    grouped: dict[tuple[int, str], dict[str, Any]] = {}
    dcycles = design_cycles_by_block(op2)

    for blk_idx, blk in enumerate(blocks):
        recs = op2.records(blk)
        b_idx = getattr(blk, "index", blk_idx)
        for k in range(1, len(recs) - 1, 2):
            hdr_rec = recs[k]
            data_rec = recs[k + 1]

            if hdr_rec.nbytes < 10 * w or data_rec.nbytes < 4 * w:
                continue

            hdr_data = op2.read_record_bytes(hdr_rec)
            nwords_hdr = min(len(hdr_data) // w, 20)
            ints = struct.unpack_from(f"{op2.endian}{nwords_hdr}{op2.mmap_io.int_fmt}", hdr_data, 0)
            flts = struct.unpack_from(f"{op2.endian}{nwords_hdr}{'d' if w == 8 else 'f'}", hdr_data, 0)
            approach_code = int(ints[0])
            subcase = int(ints[3])
            mode_num = int(ints[4])
            device_code = approach_code % 10
            analysis_code = (approach_code - device_code) // 10
            eigr = float(flts[13]) if len(flts) > 13 else 0.0
            freq = float(flts[15]) if len(flts) > 15 else 0.0

            ident = read_block_identity(hdr_data, w)
            superelement = ident["superelement"]
            se_id = ident["se_id"]
            design_cycle = dcycles.get(b_idx, (0, 0))[0]

            if analysis_code in (2, 9):
                step_val = float(mode_num)
            elif analysis_code in (5, 6, 10):
                step_val = float(flts[4])
            else:
                step_val = float(flts[4] if flts[4] != 0.0 else (mode_num if mode_num > 0 else len(grouped)))

            from pyNastran.op2.fast.mmap_io import decode_name
            ename = decode_name(hdr_data[5 * w: 7 * w], w)
            if not ename:
                ename = ELEMENT_TYPE_TO_NAME.get(int(ints[2]), f"TYPE_{ints[2]}")

            numwide = int(ints[9]) if len(ints) > 9 else 4
            entry_size = numwide * w

            dbytes = op2.read_record_bytes(data_rec)
            if entry_size == 0 or len(dbytes) % entry_size != 0:
                continue

            nentries = len(dbytes) // entry_size
            if nentries == 0:
                continue

            raw_ints = np.frombuffer(dbytes, dtype=int_dtype).reshape(nentries, numwide)
            raw_flts = np.frombuffer(dbytes, dtype=flt_dtype).reshape(nentries, numwide)

            if ename == "DMIG":
                eids = np.array([dbytes[i * entry_size: i * entry_size + 2 * w].decode("latin1", errors="ignore").strip() for i in range(nentries)], dtype=object)
                energy = raw_flts[:, 2].copy()
                percent = raw_flts[:, 3].copy()
                density = raw_flts[:, 4].copy() if numwide > 4 else np.zeros(nentries, dtype=raw_flts.dtype)
            else:
                raw_eids = raw_ints[:, 0]
                eids = (raw_eids // 10).copy()
                energy = raw_flts[:, 1].copy()
                percent = raw_flts[:, 2].copy()
                density = raw_flts[:, 3].copy()
            aux = raw_flts[:, 4].copy() if (numwide >= 5 and ename != "DMIG") else None

            key = (subcase, ename)
            if key not in grouped:
                grouped[key] = {
                    "subcase": subcase,
                    "element_name": ename,
                    "all_eids": [],
                    "steps": [],
                    "eigns": [],
                    "mode_cycles": [],
                    "eid_list": [],
                    "energy_list": [],
                    "percent_list": [],
                    "density_list": [],
                    "aux_list": [],
                    "superelement": superelement,
                    "block_index": b_idx,
                    "design_cycle": design_cycle,
                    "se_id": se_id,
                }

            for eid in eids:
                if eid not in grouped[key]["all_eids"]:
                    grouped[key]["all_eids"].append(eid)

            grouped[key]["steps"].append(step_val)
            grouped[key]["eigns"].append(eigr)
            grouped[key]["mode_cycles"].append(freq)
            grouped[key]["eid_list"].append(eids)
            grouped[key]["energy_list"].append(energy)
            grouped[key]["percent_list"].append(percent)
            grouped[key]["density_list"].append(density)
            grouped[key]["aux_list"].append(aux)

    results: dict[int, dict[str, StrainEnergyTable]] = {}
    for (subcase, ename), grp in grouped.items():
        steps_arr = np.array(grp["steps"])
        e_list = grp["energy_list"]
        p_list = grp["percent_list"]
        d_list = grp["density_list"]
        is_dmig = (ename == "DMIG")
        full_eids = np.array(grp["all_eids"], dtype=object if is_dmig else int_dtype)

        all_same = all(len(s_eids) == len(full_eids) and np.array_equal(s_eids, full_eids) for s_eids in grp["eid_list"])
        if all_same:
            if len(e_list) == 1:
                e_arr, p_arr, d_arr = e_list[0], p_list[0], d_list[0]
            else:
                e_arr = np.stack(e_list, axis=0)
                p_arr = np.stack(p_list, axis=0)
                d_arr = np.stack(d_list, axis=0)
        else:
            aligned_e, aligned_p, aligned_d = [], [], []
            for s_eids, s_e, s_p, s_d in zip(grp["eid_list"], e_list, p_list, d_list):
                e_map = dict(zip(s_eids, s_e))
                p_map = dict(zip(s_eids, s_p))
                d_map = dict(zip(s_eids, s_d))
                aligned_e.append(np.array([e_map.get(eid, 0.0) for eid in full_eids], dtype=s_e.dtype))
                aligned_p.append(np.array([p_map.get(eid, 0.0) for eid in full_eids], dtype=s_p.dtype))
                aligned_d.append(np.array([d_map.get(eid, 0.0) for eid in full_eids], dtype=s_d.dtype))
            e_arr = np.stack(aligned_e, axis=0)
            p_arr = np.stack(aligned_p, axis=0)
            d_arr = np.stack(aligned_d, axis=0)

        aux_arr = None
        a_list = grp["aux_list"]
        if a_list and all(a is not None for a in a_list):
            if all_same:
                aux_arr = a_list[0] if len(a_list) == 1 else np.stack(a_list, axis=0)
            else:
                aligned_a = []
                for s_eids, s_a in zip(grp["eid_list"], a_list):
                    a_map = dict(zip(s_eids, s_a))
                    aligned_a.append(np.array([a_map.get(eid, 0.0) for eid in full_eids], dtype=s_a.dtype))
                aux_arr = np.stack(aligned_a, axis=0)

        table = StrainEnergyTable(
            subcase=subcase,
            element_name=ename,
            element_ids=full_eids,
            energy=e_arr,
            percent=p_arr,
            density=d_arr,
            steps=steps_arr,
            superelement=grp["superelement"],
            block_index=grp["block_index"],
            design_cycle=grp["design_cycle"],
            se_id=grp["se_id"],
            aux=aux_arr,
            eigns=np.array(grp["eigns"], dtype=np.float64 if w == 8 else np.float32),
            mode_cycles=np.array(grp["mode_cycles"], dtype=np.float64),
            table_name=table_name,
        )

        if subcase not in results:
            results[subcase] = {}
        results[subcase][ename] = table

    return results


def read_unit_kinetic_energy(op2: "FastOP2", table_name: str = "ONRGY2") -> dict[int, dict[str, StrainEnergyTable]]:
    """Reads element unit kinetic energy results (ONRGY2 / PARAM,OUMU)."""
    return read_strain_energy(op2, table_name=table_name)


def read_kinetic_energy(op2: "FastOP2", table_name: str = "OEKE1") -> dict[int, dict[str, StrainEnergyTable]]:
    """Reads element kinetic energy results (OEKE1)."""
    return read_strain_energy(op2, table_name=table_name)


def read_grid_point_forces(op2: "FastOP2", table_name: str = "OGPFB1") -> dict[int, GridPointForcesTable]:
    """Reads Grid Point Force Balance results (OGPFB1 / OGPFB2)."""
    if table_name not in op2.blocks:
        raise KeyError(f"Table '{table_name}' not found. Available: {op2.block_names}")

    blocks = op2.get_blocks(table_name)
    w = op2.word_size
    int_dtype = np.dtype(op2.endian + ("i8" if w == 8 else "i4"))
    flt_dtype = np.dtype(op2.endian + ("f8" if w == 8 else "f4"))

    grouped: dict[int, dict[str, Any]] = {}

    for blk in blocks:
        recs = op2.records(blk)
        for k in range(1, len(recs) - 1, 2):
            hdr_rec = recs[k]
            data_rec = recs[k + 1]

            if hdr_rec.nbytes < 10 * w or data_rec.nbytes < 10 * w:
                continue

            hdr_data = op2.read_record_bytes(hdr_rec)
            ints = struct.unpack_from(f"{op2.endian}10{op2.mmap_io.int_fmt}", hdr_data, 0)
            flts = struct.unpack_from(f"{op2.endian}10{'d' if w == 8 else 'f'}", hdr_data, 0)
            subcase = int(ints[3])
            mode_num = int(ints[4])
            step_val = float(flts[4] if flts[4] != 0.0 else (mode_num if mode_num > 0 else len(grouped)))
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

            if subcase not in grouped:
                grouped[subcase] = {
                    "subcase": subcase,
                    "node_ids_list": [],
                    "element_ids_list": [],
                    "steps": [],
                    "data_list": [],
                }

            grouped[subcase]["steps"].append(step_val)
            grouped[subcase]["node_ids_list"].append(nids)
            grouped[subcase]["element_ids_list"].append(eids)
            grouped[subcase]["data_list"].append(fm)

    results: dict[int, GridPointForcesTable] = {}
    for subcase, grp in grouped.items():
        steps_arr = np.array(grp["steps"])
        d_list = grp["data_list"]
        by_step = None
        n_list = grp["node_ids_list"]
        e_list = grp["element_ids_list"]

        if len(d_list) == 1:
            data_arr = d_list[0]
            node_ids = n_list[0]
            element_ids = e_list[0]
        else:
            max_n = max(len(x) for x in d_list)
            longest_idx = int(np.argmax([len(x) for x in d_list]))
            node_ids = n_list[longest_idx]
            element_ids = e_list[longest_idx]
            aligned = []
            nid_by_step = np.zeros((len(d_list), max_n), dtype=node_ids.dtype)
            eid_by_step = np.zeros((len(d_list), max_n), dtype=element_ids.dtype)
            for i, x in enumerate(d_list):
                arr = np.zeros((max_n, 6), dtype=x.dtype)
                arr[:len(x)] = x
                aligned.append(arr)
                nid_by_step[i, :len(x)] = n_list[i]
                eid_by_step[i, :len(x)] = e_list[i]
            data_arr = np.stack(aligned, axis=0)
            by_step = (nid_by_step, eid_by_step, np.array([len(x) for x in d_list]))

        results[subcase] = GridPointForcesTable(
            subcase=subcase,
            node_ids=node_ids,
            element_ids=element_ids,
            data=data_arr,
            steps=steps_arr,
            node_ids_by_step=by_step[0] if by_step else None,
            element_ids_by_step=by_step[1] if by_step else None,
            n_rows=by_step[2] if by_step else None,
        )

    return results


def read_grid_point_stresses(op2: "FastOP2", table_name: str = "OGS1") -> GridPointStressDict:
    """Reads Grid Point Stress results (OGS1 / OGS2)."""
    if table_name not in op2.blocks:
        raise KeyError(f"Table '{table_name}' not found. Available: {op2.block_names}")

    blocks = op2.get_blocks(table_name)
    w = op2.word_size
    int_dtype = np.dtype(op2.endian + ("i8" if w == 8 else "i4"))
    flt_dtype = np.dtype(op2.endian + ("f8" if w == 8 else "f4"))

    grouped: dict[tuple[int, int], dict[str, Any]] = {}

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
            device_code = approach_code % 10
            analysis_code = (approach_code - device_code) // 10
            tCode = int(ints[1])
            table_code = tCode % 1000
            subcase = int(ints[3])
            mode_num = int(ints[4])
            if analysis_code in (2, 9):
                step_val = float(mode_num)
            elif analysis_code == 1:
                step_val = float(ints[4])
            elif analysis_code in (5, 6, 10):
                step_val = float(flts[4])
            else:
                step_val = float(flts[4] if flts[4] != 0.0 else (mode_num if mode_num > 0 else len(grouped)))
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

            key = (subcase, table_code)
            if key not in grouped:
                grouped[key] = {
                    "subcase": subcase,
                    "table_code": table_code,
                    "numwide": numwide,
                    "node_ids": nids,
                    "steps": [],
                    "data_list": [],
                }

            grouped[key]["steps"].append(step_val)
            grouped[key]["data_list"].append(stress_vals)

    results = GridPointStressDict()
    for (subcase, table_code), grp in grouped.items():
        steps_arr = np.array(grp["steps"])
        d_list = grp["data_list"]
        if len(d_list) == 1:
            data_arr = d_list[0]
        else:
            try:
                data_arr = np.stack(d_list, axis=0)
            except ValueError:
                data_arr = np.empty(len(d_list), dtype=object)
                for i, arr in enumerate(d_list):
                    data_arr[i] = arr

        tbl = GridPointStressTable(
            subcase=subcase,
            numwide=grp["numwide"],
            node_ids=grp["node_ids"],
            data=data_arr,
            steps=steps_arr,
            table_code=table_code,
        )
        results[(subcase, table_code)] = tbl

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
    data_rec = None
    for r in recs[1:]:
        if r.nbytes > 0:
            if not is_gpdt and r.nbytes % (4 * w) == 0:
                data_rec = r
                break
            elif is_gpdt and (r.nbytes % (7 * w) == 0 or r.nbytes % 40 == 0 or r.nbytes % 112 == 0):
                data_rec = r
                break

    if data_rec is None:
        data_rec = recs[1] if len(recs) > 1 else recs[-1]

    data = op2.read_record_bytes(data_rec)

    if not is_gpdt:
        # BGPDT: 4 words per node: [cid, x, y, z]
        entry_size = 4 * w
        if len(data) == 0 or len(data) % entry_size != 0:
            raise FastOP2Error(f"Table '{table_name}' payload size {len(data)} is not a multiple of entry size {entry_size}")
        nentries = len(data) // entry_size
        raw_flts = np.frombuffer(data, dtype=flt_dtype).reshape(nentries, 4)
        node_ids = np.arange(1, nentries + 1, dtype=int_dtype)
        xyz = raw_flts[:, 1:4].copy()
    else:
        # GPDT: 10-word (double precision, 40 bytes) or 7-word (single precision, 28 bytes in 32-bit, 56 bytes in 64-bit),
        # or 14-word (112 bytes in 64-bit)
        if w == 8:
            if len(data) % (7 * 8) == 0:
                entry_size = 56
                nentries = len(data) // 56
                raw_ints = np.frombuffer(data, dtype=int_dtype).reshape(nentries, 7)
                raw_flts = np.frombuffer(data, dtype=flt_dtype).reshape(nentries, 7)
                node_ids = raw_ints[:, 0].copy()
                xyz = raw_flts[:, 2:5].copy()
            elif len(data) % (14 * 8) == 0:
                entry_size = 112
                nentries = len(data) // 112
                raw_ints = np.frombuffer(data, dtype=int_dtype).reshape(nentries, 14)
                raw_flts = np.frombuffer(data, dtype=flt_dtype).reshape(nentries, 14)
                node_ids = raw_ints[:, 0].copy()
                xyz = raw_flts[:, 2:5].copy()
            else:
                raise FastOP2Error(f"Table '{table_name}' payload size {len(data)} is not a multiple of entry size 56 or 112")
        elif len(data) % 40 == 0:
            entry_size = 40
            nentries = len(data) // 40
            raw_ints = np.frombuffer(data, dtype=int_dtype).reshape(nentries, 10)
            raw_doubles = np.frombuffer(data, dtype=np.dtype(op2.endian + "f8")).reshape(nentries, 5)
            node_ids = raw_ints[:, 0].copy()
            xyz = raw_doubles[:, 1:4].copy()
        elif len(data) % 28 == 0:
            entry_size = 28
            nentries = len(data) // 28
            raw_ints = np.frombuffer(data, dtype=int_dtype).reshape(nentries, 7)
            raw_flts = np.frombuffer(data, dtype=flt_dtype).reshape(nentries, 7)
            node_ids = raw_ints[:, 0].copy()
            xyz = raw_flts[:, 2:5].copy()
        else:
            raise FastOP2Error(f"Table '{table_name}' payload size {len(data)} is not a multiple of entry size 28 or 40")

    return GeometryCoordsTable(
        name=table_name,
        node_ids=node_ids,
        xyz=xyz,
    )


def read_design_variables(op2: "FastOP2", table_name: str = "DBCOPT") -> DesignVariablesTable:
    """Reads SOL 200 optimization design variable history (DBCOPT)."""
    if table_name not in op2.blocks:
        raise KeyError(f"Table '{table_name}' not found. Available: {op2.block_names}")

    recs = op2.records(table_name)
    w = op2.word_size
    int_dtype = np.dtype(op2.endian + ("i8" if w == 8 else "i4"))
    flt_dtype = np.dtype(op2.endian + ("f8" if w == 8 else "f4"))

    # Standard DBCOPT layout (7 records):
    # 0: header, 1: obj, 2: approx, 3: constr, 4: desvar_ids, 5: cycle_1_vals, 6: cycle_n_vals
    if len(recs) >= 6:
        id_data = op2.read_record_bytes(recs[4])
        val1_data = op2.read_record_bytes(recs[5])
        desvar_ids = np.frombuffer(id_data, dtype=int_dtype).copy()
        nvars = len(desvar_ids)
        if nvars > 0:
            val1 = np.frombuffer(val1_data, dtype=flt_dtype).copy()
            if len(recs) > 6 and recs[6].nbytes > 0:
                valn_data = op2.read_record_bytes(recs[6])
                valn = np.frombuffer(valn_data, dtype=flt_dtype)
                if len(valn) % nvars == 0:
                    valn_2d = valn.reshape(len(valn) // nvars, nvars)
                    all_vals = np.vstack([val1.reshape(1, nvars), valn_2d])
                else:
                    all_vals = val1
            else:
                all_vals = val1

            return DesignVariablesTable(desvar_ids=desvar_ids, values=all_vals)

    elif len(recs) >= 2:
        id_data = op2.read_record_bytes(recs[-2])
        val_data = op2.read_record_bytes(recs[-1])
        if len(id_data) > 0 and len(id_data) == len(val_data):
            desvar_ids = np.frombuffer(id_data, dtype=int_dtype).copy()
            values = np.frombuffer(val_data, dtype=flt_dtype).copy()
            return DesignVariablesTable(desvar_ids=desvar_ids, values=values)

    return DesignVariablesTable(desvar_ids=np.array([], dtype=int_dtype), values=np.array([], dtype=flt_dtype))


def read_descyc(op2: "FastOP2", table_name: str = "DESCYC") -> int:
    """Reads the design cycle number from DESCYC."""
    if table_name not in op2.blocks:
        raise KeyError(f"Table '{table_name}' not found. Available: {op2.block_names}")
    w = op2.word_size
    blocks = op2.get_blocks(table_name)
    last_block = blocks[-1]
    recs = op2.records(last_block)
    if len(recs) > 1 and recs[1].nbytes >= w:
        data = op2.read_record_bytes(recs[1], 0, w)
        return int(struct.unpack_from(op2.endian + op2.mmap_io.int_fmt, data, 0)[0])
    return 0


RESPONSE_TYPE_NAMES: dict[int, str] = {
    1: "WEIGHT",
    2: "VOLUME",
    4: "EIGN",
    5: "DISP",
    6: "STRESS",
    7: "STRAIN",
    8: "FORCE",
    10: "CFAILURE",
    15: "CEIG",
    23: "FRACMASS",
    84: "FLUTTER",
}


@dataclass
class OptimizationResponse:
    """A single design response definition from R1TABRG."""
    internal_id: int
    dresp_id: int
    response_type: int
    response_type_name: str
    response_label: str
    region: int
    subcase: int
    seid: int


@dataclass
class OptimizationResponsesTable:
    """SOL 200 Design Responses Table (R1TABRG)."""
    table_name: str
    responses: list[OptimizationResponse]

    def build_dataframe(self):
        """Builds a pandas DataFrame from optimization responses."""
        import pandas as pd
        records = [
            {
                "internal_id": r.internal_id,
                "dresp_id": r.dresp_id,
                "response_type": r.response_type,
                "type_name": r.response_type_name,
                "label": r.response_label,
                "region": r.region,
                "subcase": r.subcase,
                "seid": r.seid,
            }
            for r in self.responses
        ]
        return pd.DataFrame(records)

    def __len__(self) -> int:
        return len(self.responses)

    def __iter__(self):
        return iter(self.responses)

    def __getitem__(self, idx: int) -> OptimizationResponse:
        return self.responses[idx]

    def __repr__(self) -> str:
        return f"OptimizationResponsesTable({self.table_name}, {len(self.responses)} responses)"


@dataclass
class OptimizationConvergenceHistory:
    """SOL 200 Optimization Convergence History (HISADD)."""
    table_name: str
    iterations: np.ndarray          # (N_iter,)
    iconvergence: np.ndarray        # (N_iter,)
    conv_result: np.ndarray         # (N_iter,)
    objective_initial: np.ndarray   # (N_iter,)
    objective_final: np.ndarray     # (N_iter,)
    constraint_max: np.ndarray      # (N_iter,)
    row_constraint_max: np.ndarray  # (N_iter,)
    desvar_values: np.ndarray       # (N_iter, N_dvs)

    def build_dataframe(self):
        """Builds a pandas DataFrame of the optimization convergence history."""
        import pandas as pd
        data = {
            "Iteration": self.iterations,
            "Obj_Initial": self.objective_initial,
            "Obj_Final": self.objective_final,
            "Constraint_Max": self.constraint_max,
            "Row_Max": self.row_constraint_max,
        }
        if self.desvar_values.ndim == 2 and self.desvar_values.shape[1] > 0:
            for d in range(self.desvar_values.shape[1]):
                data[f"DESVAR_{d+1}"] = self.desvar_values[:, d]
        return pd.DataFrame(data).set_index("Iteration")

    def __len__(self) -> int:
        return len(self.iterations)

    def __repr__(self) -> str:
        final_val = self.objective_final[-1] if len(self.objective_final) else None
        return (f"OptimizationConvergenceHistory({self.table_name}, "
                f"iterations={len(self.iterations)}, "
                f"final_obj={final_val})")


def read_r1tabrg(op2: "FastOP2", table_name: str = "R1TABRG") -> OptimizationResponsesTable:
    """Reads SOL 200 optimization design responses from R1TABRG."""
    if table_name not in op2.blocks:
        raise KeyError(f"Optimization table '{table_name}' not found. Available: {op2.block_names}")

    blocks = op2.get_blocks(table_name)
    w = op2.word_size
    responses: list[OptimizationResponse] = []
    seen_ids = set()

    for blk in blocks:
        recs = op2.records(blk)
        for r_idx in range(1, len(recs)):
            rec = recs[r_idx]
            if rec.nbytes < 15 * w:
                continue
            data = op2.read_record_bytes(rec)
            fmt = f"{op2.endian}3i8s4ii5i" if w == 4 else f"{op2.endian}3q16s4qq5q"
            entry_len = struct.calcsize(fmt)
            if len(data) < entry_len:
                continue
            out = struct.unpack_from(fmt, data, 0)
            int_id = int(out[0])
            dresp_id = int(out[1])
            resp_type = int(out[2])
            raw_label = out[3]
            resp_label = raw_label.decode("latin1", errors="ignore").strip()
            region = int(out[4])
            subcase = int(out[5])
            seid = int(out[13]) if len(out) > 13 else 0

            key = (int_id, dresp_id, resp_type, resp_label, subcase)
            if key in seen_ids:
                continue
            seen_ids.add(key)

            responses.append(OptimizationResponse(
                internal_id=int_id,
                dresp_id=dresp_id,
                response_type=resp_type,
                response_type_name=RESPONSE_TYPE_NAMES.get(resp_type, f"TYPE_{resp_type}"),
                response_label=resp_label,
                region=region,
                subcase=subcase,
                seid=seid,
            ))

    return OptimizationResponsesTable(table_name=table_name, responses=responses)


def read_hisadd(op2: "FastOP2", table_name: str = "HISADD") -> OptimizationConvergenceHistory:
    """Reads SOL 200 optimization iteration history and convergence data from HISADD."""
    if table_name not in op2.blocks:
        raise KeyError(f"Optimization history table '{table_name}' not found. Available: {op2.block_names}")

    blocks = op2.get_blocks(table_name)
    w = op2.word_size
    flt_fmt = "d" if w == 8 else "f"
    int_fmt = op2.mmap_io.int_fmt

    iters = []
    iconvs = []
    conv_results = []
    obj_inits = []
    obj_fins = []
    constr_maxs = []
    row_maxs = []
    desvars_list = []

    for blk in blocks:
        recs = op2.records(blk)
        for rec in recs:
            if rec.nbytes < 7 * w:
                continue
            data = op2.read_record_bytes(rec)
            fmt = f"{op2.endian}3{int_fmt}3{flt_fmt}{int_fmt}"
            header_size = struct.calcsize(fmt)
            if len(data) < header_size:
                continue
            out = struct.unpack_from(fmt, data, 0)
            d_iter, iconv, c_res = int(out[0]), int(out[1]), int(out[2])
            o_init, o_fin, c_max = float(out[3]), float(out[4]), float(out[5])
            r_max = int(out[6])

            ndvs = (len(data) - header_size) // w
            if ndvs > 0:
                dvs = struct.unpack_from(f"{op2.endian}{ndvs}{flt_fmt}", data, header_size)
                dvs_arr = np.array(dvs, dtype=np.float64)
            else:
                dvs_arr = np.empty((0,), dtype=np.float64)

            iters.append(d_iter)
            iconvs.append(iconv)
            conv_results.append(c_res)
            obj_inits.append(o_init)
            obj_fins.append(o_fin)
            constr_maxs.append(c_max)
            row_maxs.append(r_max)
            desvars_list.append(dvs_arr)

    iters_arr = np.array(iters, dtype=int)
    iconvs_arr = np.array(iconvs, dtype=int)
    cres_arr = np.array(conv_results, dtype=int)
    oinit_arr = np.array(obj_inits, dtype=np.float64)
    ofin_arr = np.array(obj_fins, dtype=np.float64)
    cmax_arr = np.array(constr_maxs, dtype=np.float64)
    rmax_arr = np.array(row_maxs, dtype=int)

    if len(desvars_list) > 0 and len(desvars_list[0]) > 0:
        try:
            dvs_matrix = np.vstack(desvars_list)
        except ValueError:
            dvs_matrix = np.array(desvars_list, dtype=object)
    else:
        dvs_matrix = np.empty((len(iters), 0), dtype=np.float64)

    return OptimizationConvergenceHistory(
        table_name=table_name,
        iterations=iters_arr,
        iconvergence=iconvs_arr,
        conv_result=cres_arr,
        objective_initial=oinit_arr,
        objective_final=ofin_arr,
        constraint_max=cmax_arr,
        row_constraint_max=rmax_arr,
        desvar_values=dvs_matrix,
    )


def _seek_read_op2_blocks(
    helper: Any,
    op2_path: Any,
    blocks: list[Any],
    read_mode: int,
    mode: Optional[str] = None,
    encoding: Optional[str] = None,
    passes: Optional[list[tuple[int, list[Any]]]] = None,
) -> None:
    """Reads selected OP2 blocks via direct file seek (non-mmapped) using pyNastran's OP2 reader."""
    block_passes = passes if passes is not None else [(read_mode, blocks)]
    if not any(blks for _, blks in block_passes):
        return
    if encoding is None:
        import locale
        encoding = locale.getpreferredencoding(False)
    helper.encoding = encoding
    helper.read_mode = 1
    helper._close_op2 = False
    helper._setup_filenames(str(op2_path), force=True)
    helper._create_binary_debug()
    helper._setup_op2()
    try:
        helper.op2_reader.read_nastran_version(mode)
        helper._make_tables()
        helper.table_mapper = helper._get_table_mapper()
        op2_reader = helper.op2_reader
        for rmode, blks in block_passes:
            if not blks:
                continue
            helper.read_mode = rmode
            helper.table_count.clear()
            for blk in blks:
                helper.f.seek(blk.header_start)
                helper.n = blk.header_start
                table_name = op2_reader._read_table_name(rewind=True, stop_on_failure=False)
                if table_name is None:
                    continue
                helper.table_name = table_name
                helper.table_count[table_name] += 1
                op2_reader.read_geom_table()
    finally:
        helper.close_op2(force=True)


def read_params(op2: "FastOP2", table_name: Optional[str] = None) -> dict[str, Any]:
    """Reads PARAM cards from PVT / PVT0 / PVTS using pyNastran's OP2 reader (non-mmapped)."""
    if table_name is not None:
        blocks = op2.get_blocks(table_name)
    else:
        blocks = [b for b in op2.block_list if b.name.upper() in ("PVT", "PVT0", "PVTS")]
    if not blocks:
        return {}

    from pyNastran.op2.op2 import OP2
    helper = OP2(debug=False)
    _seek_read_op2_blocks(helper, op2.path, blocks, read_mode=1)
    return helper.params


# Dispatcher map connecting table names to their specialized reader functions
TABLE_DISPATCHERS: dict[str, Callable[["FastOP2", str], Any]] = {
    # PARAM cards (non-mmapped via pyNastran OP2._read_pvto_4)
    "PVT": read_params,
    "PVT0": read_params,
    "PVTS": read_params,
    # Optimization responses and convergence history
    "R1TABRG": read_r1tabrg,
    "HISADD": read_hisadd,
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
    "OES2": read_element_table,
    "OES2C": read_element_table,
    "OESVM1": read_element_table,
    "OESVM1C": read_element_table,
    "OESVM2": read_element_table,
    "OESVM2C": read_element_table,
    "RASCONS": read_element_table,
    "RASEATC": read_element_table,

    # Element Strains
    "OSTR1": read_element_table,
    "OSTR1C": read_element_table,
    "OSTR1X": read_element_table,
    "OSTR2": read_element_table,
    "OSTR2C": read_element_table,
    "OSTR1ELC": read_element_table,
    "OSTR1PLC": read_element_table,
    "OSTR1THC": read_element_table,
    "OSTRVM1": read_element_table,
    "OSTRVM1C": read_element_table,
    "OSTRVM2": read_element_table,
    "OSTRVM2C": read_element_table,
    "RAECONS": read_element_table,

    # Element Forces
    "OEF1": read_element_table,
    "OEF1X": read_element_table,
    "OEF2": read_element_table,
    "RAFCONS": read_element_table,
    "RAFEATC": read_element_table,

    # Grid Point Weight Generator (Mass & CG)
    "OGPWG": read_grid_point_weight,

    # Strain / Kinetic Energy
    "ONRGY1": read_strain_energy,
    "ONRGY2": read_unit_kinetic_energy,
    "OEKE1": read_kinetic_energy,
    "RANCONS": read_strain_energy,

    # Grid Point Force Balance
    "OGPFB1": read_grid_point_forces,
    "OGPFB2": read_grid_point_forces,
    "RAGCONS": read_grid_point_forces,
    "RAGEATC": read_grid_point_forces,

    # Grid Point Stresses & Strains
    "OGS1": read_grid_point_stresses,
    "OGS2": read_grid_point_stresses,
    "OGSTR1": read_grid_point_stresses,
    "OGSTR2": read_grid_point_stresses,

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
    "DESCYC": read_descyc,

    # Random element responses
    "OES1XRM": read_element_table,
    "OSTR1XRM": read_element_table,
    "OEF1XRM": read_element_table,
    "CRMS": read_element_table,
    "PSDF": read_element_table,
}
