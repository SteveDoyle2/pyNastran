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
    (7308, 73, 253): ("CHEXA", 22, 8),
    (4108, 41, 280): ("CPENTA", 17, 6),
    (5508, 55, 217): ("CTETRA", 12, 4),
    (5551, 49, 105): ("CBUSH", 12, 2),
    (2608, 26, 60): ("CBUSH", 12, 2),
    (8901, 89, 922): ("CROD", 4, 2),
    (3001, 30, 48): ("CROD", 4, 2),
    (3001, 30, 277): ("CONROD", 4, 2),
    (1601, 16, 47): ("CONROD", 8, 2),
    (3701, 37, 49): ("CTUBE", 4, 2),
    (3101, 31, 61): ("CSHEAR", 6, 4),
    (4701, 47, 326): ("CQUAD8", 17, 8),
    (4801, 48, 327): ("CTRIA6", 14, 6),
    (8009, 80, 367): ("CQUADR", 14, 4),
    (9200, 92, 385): ("CTRIAR", 13, 3),
    (201, 2, 69): ("CDAMP1", 6, 2),
    (301, 3, 70): ("CDAMP2", 6, 2),
    (401, 4, 71): ("CDAMP3", 4, 2),
    (501, 5, 72): ("CDAMP4", 4, 2),
    (601, 6, 73): ("CELAS1", 6, 2),
    (701, 7, 74): ("CELAS2", 8, 2),
    (801, 8, 75): ("CELAS3", 4, 2),
    (901, 9, 76): ("CELAS4", 4, 2),
    (3901, 39, 50): ("CVISC", 4, 2),
}


def read_nodes(op2: "FastOP2") -> dict[int, np.ndarray]:
    """Reads basic grid point coordinates (x, y, z) from GEOM1, GEOM1S, BGPDT, BGPDTS, or GPDT."""
    w = op2.word_size
    flt_fmt = "d" if w == 8 else "f"
    int_fmt = op2.mmap_io.int_fmt
    fmt = f"{op2.endian}2{int_fmt}3{flt_fmt}3{int_fmt}"
    entry_bytes = 8 * w

    # 1. Primary: GEOM1 / GEOM1S GRID cards (4501, 45, 1) for true external node IDs
    for tbl in ("GEOM1", "GEOM1S"):
        if tbl in op2:
            coords_dict = op2.coords
            nodes: dict[int, np.ndarray] = {}
            recs = op2.records(tbl)
            for r in recs[1:]:
                if r.nbytes < 3 * w:
                    continue
                k = struct.unpack_from(f"{op2.endian}3{int_fmt}", op2.read_record_bytes(r, 0, 3 * w), 0)
                if (k[0], k[1], k[2]) == (4501, 45, 1):
                    payload = op2.read_record_bytes(r, 3 * w)
                    nentries = len(payload) // entry_bytes
                    for j in range(nentries):
                        out = struct.unpack_from(fmt, payload, j * entry_bytes)
                        nid = int(out[0])
                        cp = int(out[1])
                        xyz = np.array(out[2:5], dtype=float)
                        if cp != 0 and cp in coords_dict:
                            xyz = coords_dict[cp].to_basic(xyz)
                        nodes[nid] = xyz
            if nodes:
                return nodes

    # 2. Fallback: BGPDT / BGPDTS / GPDT / GPDTS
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
                if ename == "CONROD":
                    pid = 0
                    nodes = [int(raw_ints[j, 1]), int(raw_ints[j, 2])]
                elif ename in ("CELAS2", "CELAS4", "CDAMP2", "CDAMP4"):
                    pid = 0
                    nodes = [int(raw_ints[j, 2]), int(raw_ints[j, 3])]
                elif ename == "CHEXA" and words_per_entry >= 22:
                    pid = int(raw_ints[j, 1])
                    if any(int(x) > 0 for x in raw_ints[j, 10:22]):
                        nodes = [int(x) for x in raw_ints[j, 2:22]]
                    else:
                        nodes = [int(x) for x in raw_ints[j, 2:10]]
                elif ename == "CPENTA" and words_per_entry >= 17:
                    pid = int(raw_ints[j, 1])
                    if any(int(x) > 0 for x in raw_ints[j, 8:17]):
                        nodes = [int(x) for x in raw_ints[j, 2:17]]
                    else:
                        nodes = [int(x) for x in raw_ints[j, 2:8]]
                elif ename == "CTETRA" and words_per_entry >= 12:
                    pid = int(raw_ints[j, 1])
                    if any(int(x) > 0 for x in raw_ints[j, 6:12]):
                        nodes = [int(x) for x in raw_ints[j, 2:12]]
                    else:
                        nodes = [int(x) for x in raw_ints[j, 2:6]]
                else:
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

    def to_basic(self, xyz: np.ndarray) -> np.ndarray:
        """Converts a point in this coordinate system (R, C, or S) to basic (CID=0)."""
        p = np.asarray(xyz, dtype=float)
        if self.coord_type == "C":
            r, theta_deg, z = p[0], p[1], p[2]
            th = np.deg2rad(theta_deg)
            local = np.array([r * np.cos(th), r * np.sin(th), z], dtype=float)
        elif self.coord_type == "S":
            rho, theta_deg, phi_deg = p[0], p[1], p[2]
            th = np.deg2rad(theta_deg)
            ph = np.deg2rad(phi_deg)
            sin_th = np.sin(th)
            local = np.array([
                rho * sin_th * np.cos(ph),
                rho * sin_th * np.sin(ph),
                rho * np.cos(th),
            ], dtype=float)
        else:
            local = p
        return self.transformation_matrix @ local + self.origin

    def local_to_basic_matrix(self, xyz_basic: Optional[np.ndarray] = None) -> np.ndarray:
        """Returns 3x3 matrix mapping a vector from local displacement frame to basic (CID=0).

        For rectangular ('R') systems this is constant; for cylindrical ('C') and
        spherical ('S') systems it depends on the node position ``xyz_basic``.
        """
        M = self.transformation_matrix
        if self.coord_type == "R" or xyz_basic is None:
            return M
        local = M.T @ (np.asarray(xyz_basic, dtype=float) - self.origin)
        xl, yl, zl = float(local[0]), float(local[1]), float(local[2])
        if self.coord_type == "C":
            r_xy = np.hypot(xl, yl)
            if r_xy == 0.0:
                return M
            c, s = xl / r_xy, yl / r_xy
            R_local = np.array([
                [c, -s, 0.0],
                [s,  c, 0.0],
                [0.0, 0.0, 1.0],
            ], dtype=float)
            return M @ R_local
        if self.coord_type == "S":
            rho = np.sqrt(xl * xl + yl * yl + zl * zl)
            if rho == 0.0:
                return M
            r_xy = np.hypot(xl, yl)
            cos_th = zl / rho
            sin_th = r_xy / rho
            if r_xy == 0.0:
                cos_ph, sin_ph = 1.0, 0.0
            else:
                cos_ph, sin_ph = xl / r_xy, yl / r_xy
            R_local = np.array([
                [sin_th * cos_ph, cos_th * cos_ph, -sin_ph],
                [sin_th * sin_ph, cos_th * sin_ph,  cos_ph],
                [cos_th,         -sin_th,           0.0],
            ], dtype=float)
            return M @ R_local
        return M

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
                mid1 = int(out[1])
                mid2 = int(out[3])
                mid3 = int(out[5])
                mid4 = int(out[10])
                if max(mid1, mid2, mid3, mid4) > 100_000_000:
                    # Skip fake PSHELL generated by Nastran for PCOMP / PCOMPG
                    continue
                props[pid] = ShellProperty(
                    pid=pid,
                    mid1=mid1,
                    thickness=float(out[2]),
                    mid2=mid2,
                    bending_moment_of_inertia_ratio=float(out[4]),
                    mid3=mid3,
                    shear_thickness_ratio=float(out[6]),
                    non_structural_mass=float(out[7]),
                    z1=float(out[8]),
                    z2=float(out[9]),
                    mid4=mid4,
                )
    return props


@dataclass
class CompositeProperty:
    """Represents a PCOMP composite property card."""
    pid: int
    nplies: int
    thickness: float
    mids: list[int]
    thicknesses: list[float]
    thetas: list[float]
    souts: list[int]
    z0: float = 0.0
    nsm: float = 0.0

    def __repr__(self) -> str:
        return f"CompositeProperty(pid={self.pid}, nplies={self.nplies}, t={self.thickness:.4f})"


def read_pcomp(op2: "FastOP2") -> dict[int, CompositeProperty]:
    """Reads PCOMP composite properties from EPT or EPTS data blocks."""
    props: dict[int, CompositeProperty] = {}
    w = op2.word_size
    flt_fmt = "d" if w == 8 else "f"
    int_fmt = op2.mmap_io.int_fmt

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
            if (key_ints[0], key_ints[1], key_ints[2]) != (2706, 27, 287):
                continue

            payload = op2.read_record_bytes(rec, 3 * w)
            header_bytes = 8 * w
            ply_bytes = 4 * w
            n = 0
            while n + header_bytes <= len(payload):
                h_out = struct.unpack_from(f"{op2.endian}2{int_fmt}6{flt_fmt}", payload, n)
                pid = int(h_out[0])
                nplies = int(h_out[1])
                z0 = float(h_out[2])
                nsm = float(h_out[3])
                n += header_bytes
                mids, ts, thetas, souts = [], [], [], []
                if nplies > 0:
                    for _ in range(nplies):
                        if n + ply_bytes > len(payload):
                            break
                        p_out = struct.unpack_from(f"{op2.endian}{int_fmt}2{flt_fmt}{int_fmt}", payload, n)
                        mids.append(int(p_out[0]))
                        ts.append(float(p_out[1]))
                        thetas.append(float(p_out[2]))
                        souts.append(int(p_out[3]))
                        n += ply_bytes
                else:
                    while n + ply_bytes <= len(payload):
                        p_ints = struct.unpack_from(f"{op2.endian}4{int_fmt}", payload, n)
                        if p_ints == (-1, -1, -1, -1):
                            n += ply_bytes
                            break
                        p_out = struct.unpack_from(f"{op2.endian}{int_fmt}2{flt_fmt}{int_fmt}", payload, n)
                        mids.append(int(p_out[0]))
                        ts.append(float(p_out[1]))
                        thetas.append(float(p_out[2]))
                        souts.append(int(p_out[3]))
                        n += ply_bytes

                props[pid] = CompositeProperty(
                    pid=pid,
                    nplies=len(mids),
                    thickness=float(sum(ts)),
                    mids=mids,
                    thicknesses=ts,
                    thetas=thetas,
                    souts=souts,
                    z0=z0,
                    nsm=nsm,
                )
    return props


def read_properties(op2: "FastOP2") -> dict[int, Any]:
    """Reads element properties from EPT / EPTS blocks (PSHELL, PCOMP, etc.)."""
    props: dict[int, Any] = {}
    props.update(read_pcomp(op2))
    props.update(read_pshell(op2))
    return props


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

    # Resolve chained coordinate systems (rid != 0) into basic (CID=0)
    resolved: dict[int, CoordSystem] = {}
    resolving: set[int] = set()

    def _resolve(cid: int) -> CoordSystem:
        if cid in resolved:
            return resolved[cid]
        c = coords[cid]
        if c.rid == 0 or c.rid not in coords or cid in resolving:
            resolved[cid] = c
            return c
        resolving.add(cid)
        ref = _resolve(c.rid)
        resolving.discard(cid)
        resolved_c = CoordSystem(
            cid=c.cid,
            coord_type=c.coord_type,
            rid=0,
            origin=ref.to_basic(c.origin),
            z_axis_point=ref.to_basic(c.z_axis_point),
            xz_plane_point=ref.to_basic(c.xz_plane_point),
        )
        resolved[cid] = resolved_c
        return resolved_c

    for cid in list(coords.keys()):
        _resolve(cid)
    return resolved


def read_node_cds(op2: "FastOP2") -> dict[int, int]:
    """Reads each grid point's displacement coordinate system ID (CD) from GEOM1/GEOM1S."""
    w = op2.word_size
    flt_fmt = "d" if w == 8 else "f"
    int_fmt = op2.mmap_io.int_fmt
    fmt = f"{op2.endian}2{int_fmt}3{flt_fmt}3{int_fmt}"
    entry_bytes = 8 * w

    cds: dict[int, int] = {}
    for tbl in ("GEOM1", "GEOM1S"):
        if tbl in op2:
            for r in op2.records(tbl)[1:]:
                if r.nbytes < 3 * w:
                    continue
                k = struct.unpack_from(f"{op2.endian}3{int_fmt}", op2.read_record_bytes(r, 0, 3 * w), 0)
                if (k[0], k[1], k[2]) == (4501, 45, 1):
                    payload = op2.read_record_bytes(r, 3 * w)
                    nentries = len(payload) // entry_bytes
                    for j in range(nentries):
                        out = struct.unpack_from(fmt, payload, j * entry_bytes)
                        cds[int(out[0])] = int(out[5])
            if cds:
                return cds
    return cds
