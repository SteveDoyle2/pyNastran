"""Standalone geometry and topology reader for FastOP2.

Reads grid points (coordinates) and element connectivities directly from OP2
records without requiring BDF card class instantiation.
"""
from __future__ import annotations

import struct
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any, Optional
import numpy as np

if TYPE_CHECKING:
    from pyNastran.op2.fast.core import FastOP2


@dataclass
class ElementTopology:
    """Represents element topology: type, property ID, and connected node IDs."""
    element_id: int
    element_name: str
    property_id: int
    node_ids: list[int]

    def __repr__(self) -> str:
        return f"ElementTopology({self.element_name}, eid={self.element_id}, pid={self.property_id}, nodes={self.node_ids})"


# GEOM2 card identification keys: (header_int1, header_int2, header_int3)
GEOM2_CARD_INFO: dict[tuple[int, int, int], tuple[str, int, int]] = {
    # (name, words_per_entry, num_nodes)
    (2408, 24, 180): ("CBAR", 16, 2),
    (5408, 54, 261): ("CBEAM", 18, 2),
    (2958, 51, 177): ("CQUAD4", 14, 4),
    (2901, 29, 9600): ("CQUAD4", 14, 4),
    (9101, 91, 792): ("CQUAD4", 14, 4),
    (5959, 59, 282): ("CTRIA3", 13, 3),
    (5953, 96, 688): ("CTRIA3", 13, 3),
    (7308, 73, 253): ("CHEXA", 14, 8),
    (4108, 41, 280): ("CPENTA", 12, 6),
    (5508, 55, 217): ("CTETRA", 10, 4),
    (5551, 49, 105): ("CBUSH", 12, 2),
    (2608, 26, 60): ("CBUSH", 12, 2),
    (8901, 89, 922): ("CROD", 4, 2),
    (3001, 30, 277): ("CONROD", 4, 2),
    (3701, 37, 49): ("CTUBE", 4, 2),
    (3101, 31, 61): ("CSHEAR", 6, 4),
    (4701, 47, 326): ("CQUAD8", 17, 8),
    (4801, 48, 327): ("CTRIA6", 13, 6),
    (8009, 80, 367): ("CQUADR", 14, 4),
    (9200, 92, 385): ("CTRIAR", 13, 3),
}


def read_nodes(op2: "FastOP2") -> dict[int, np.ndarray]:
    """Reads basic grid point coordinates (x, y, z) from BGPDT, BGPDTS, or GPDT."""
    for tbl_name in ("BGPDT", "BGPDTS", "GPDT", "GPDTS"):
        if tbl_name in op2:
            coords = op2.read_geometry_coords(tbl_name)
            return {int(nid): coords.xyz[idx] for idx, nid in enumerate(coords.node_ids)}
    return {}


def read_elements(op2: "FastOP2") -> dict[int, ElementTopology]:
    """Reads element connectivities and types from GEOM2 or GEOM2S data blocks."""
    elements: dict[int, ElementTopology] = {}
    w = op2.word_size
    int_dtype = np.dtype(op2.endian + ("i8" if w == 8 else "i4"))

    for tbl_name in ("GEOM2", "GEOM2S"):
        if tbl_name not in op2:
            continue
        recs = op2.records(tbl_name)
        for r_idx in range(1, len(recs)):
            rec = recs[r_idx]
            if rec.nbytes < 3 * w:
                continue
            hdr_bytes = op2.read_record_bytes(rec, 0, 3 * w)
            key_ints = struct.unpack_from(f"{op2.endian}3{op2.mmap_io.int_fmt}", hdr_bytes, 0)
            card_key = (int(key_ints[0]), int(key_ints[1]), int(key_ints[2]))

            info = GEOM2_CARD_INFO.get(card_key)
            if info is None:
                continue

            ename, words_per_entry, nnodes = info
            entry_bytes = words_per_entry * w
            payload_bytes = rec.nbytes - 3 * w
            if payload_bytes <= 0 or payload_bytes % entry_bytes != 0:
                continue

            nentries = payload_bytes // entry_bytes
            data = op2.read_record_bytes(rec, 3 * w)
            raw_ints = np.frombuffer(data, dtype=int_dtype).reshape(nentries, words_per_entry)

            for j in range(nentries):
                eid = int(raw_ints[j, 0])
                pid = int(raw_ints[j, 1]) if words_per_entry > 1 else 0
                nodes = [int(x) for x in raw_ints[j, 2:2 + nnodes]]
                elements[eid] = ElementTopology(
                    element_id=eid,
                    element_name=ename,
                    property_id=pid,
                    node_ids=nodes,
                )

    return elements


@dataclass
class ShellProperty:
    """Represents a PSHELL property card."""
    pid: int
    mid1: int
    thickness: float
    mid2: int
    bending_moment_of_inertia_ratio: float
    mid3: int
    shear_thickness_ratio: float
    non_structural_mass: float
    z1: float
    z2: float
    mid4: int

    def __repr__(self) -> str:
        return f"ShellProperty(pid={self.pid}, t={self.thickness}, mid1={self.mid1})"


@dataclass
class CoordSystem:
    """Represents a coordinate system (CORD2R, CORD2C, CORD2S)."""
    cid: int
    coord_type: str  # 'R', 'C', or 'S'
    rid: int
    origin: np.ndarray          # (3,)
    z_axis_point: np.ndarray    # (3,)
    xz_plane_point: np.ndarray  # (3,)

    @property
    def transformation_matrix(self) -> np.ndarray:
        """3x3 transformation matrix M = [i, j, k] such that v_basic = M @ v_local."""
        k = self.z_axis_point - self.origin
        norm_k = np.linalg.norm(k)
        k = k / norm_k if norm_k > 0 else np.array([0.0, 0.0, 1.0])

        v = self.xz_plane_point - self.origin
        j = np.cross(k, v)
        norm_j = np.linalg.norm(j)
        j = j / norm_j if norm_j > 0 else np.array([0.0, 1.0, 0.0])

        i = np.cross(j, k)
        norm_i = np.linalg.norm(i)
        i = i / norm_i if norm_i > 0 else np.array([1.0, 0.0, 0.0])

        return np.column_stack([i, j, k])

    @property
    def rotation_matrix(self) -> np.ndarray:
        """3x3 rotation matrix R = M.T such that v_local = R @ v_basic."""
        return self.transformation_matrix.T

    def __repr__(self) -> str:
        return f"CoordSystem(cid={self.cid}, type={self.coord_type!r}, rid={self.rid}, origin={self.origin.tolist()})"


def read_pshell(op2: "FastOP2") -> dict[int, ShellProperty]:
    """Reads PSHELL shell properties from EPT or EPTS data blocks."""
    props: dict[int, ShellProperty] = {}
    w = op2.word_size
    flt_fmt = "d" if w == 8 else "f"
    int_fmt = op2.mmap_io.int_fmt

    fmt = f"{op2.endian}2{int_fmt}{flt_fmt}{int_fmt}{flt_fmt}{int_fmt}4{flt_fmt}{int_fmt}"
    entry_bytes = 11 * w

    for tbl_name in ("EPT", "EPTS"):
        if tbl_name not in op2:
            continue
        recs = op2.records(tbl_name)
        for r_idx in range(1, len(recs)):
            rec = recs[r_idx]
            if rec.nbytes < 3 * w:
                continue
            hdr = op2.read_record_bytes(rec, 0, 3 * w)
            key_ints = struct.unpack_from(f"{op2.endian}3{int_fmt}", hdr, 0)
            if (key_ints[0], key_ints[1], key_ints[2]) != (2302, 23, 283):
                continue

            payload = op2.read_record_bytes(rec, 3 * w)
            if len(payload) < entry_bytes:
                continue
            nentries = len(payload) // entry_bytes
            for j in range(nentries):
                out = struct.unpack_from(fmt, payload, j * entry_bytes)
                pid = int(out[0])
                props[pid] = ShellProperty(
                    pid=pid,
                    mid1=int(out[1]),
                    thickness=float(out[2]),
                    mid2=int(out[3]),
                    bending_moment_of_inertia_ratio=float(out[4]),
                    mid3=int(out[5]),
                    shear_thickness_ratio=float(out[6]),
                    non_structural_mass=float(out[7]),
                    z1=float(out[8]),
                    z2=float(out[9]),
                    mid4=int(out[10]),
                )
    return props


def read_properties(op2: "FastOP2") -> dict[int, Any]:
    """Reads element properties from EPT / EPTS blocks (currently PSHELL)."""
    return read_pshell(op2)


def read_coords(op2: "FastOP2") -> dict[int, CoordSystem]:
    """Reads coordinate systems (CORD2R, CORD2C, CORD2S) from GEOM1 or GEOM1S data blocks."""
    coords: dict[int, CoordSystem] = {}
    w = op2.word_size
    flt_fmt = "d" if w == 8 else "f"
    int_fmt = op2.mmap_io.int_fmt

    fmt = f"{op2.endian}4{int_fmt}9{flt_fmt}"
    entry_bytes = 13 * w

    coord_keys = {
        (2101, 21, 8): "R",
        (2201, 22, 9): "C",
        (2301, 23, 10): "S",
    }

    for tbl_name in ("GEOM1", "GEOM1S"):
        if tbl_name not in op2:
            continue
        recs = op2.records(tbl_name)
        for r_idx in range(1, len(recs)):
            rec = recs[r_idx]
            if rec.nbytes < 3 * w:
                continue
            hdr = op2.read_record_bytes(rec, 0, 3 * w)
            key_ints = struct.unpack_from(f"{op2.endian}3{int_fmt}", hdr, 0)
            card_key = (int(key_ints[0]), int(key_ints[1]), int(key_ints[2]))
            coord_type = coord_keys.get(card_key)
            if coord_type is None:
                continue

            payload = op2.read_record_bytes(rec, 3 * w)
            if len(payload) < entry_bytes:
                continue
            nentries = len(payload) // entry_bytes
            for j in range(nentries):
                out = struct.unpack_from(fmt, payload, j * entry_bytes)
                cid = int(out[0])
                rid = int(out[3])
                orig = np.array(out[4:7], dtype=float)
                z_pt = np.array(out[7:10], dtype=float)
                xz_pt = np.array(out[10:13], dtype=float)

                coords[cid] = CoordSystem(
                    cid=cid,
                    coord_type=coord_type,
                    rid=rid,
                    origin=orig,
                    z_axis_point=z_pt,
                    xz_plane_point=xz_pt,
                )
    return coords
