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
