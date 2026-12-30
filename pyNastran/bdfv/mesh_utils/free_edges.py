"""
Vectorized free-edge and non-paired-edge detection for shell elements.

defines:
 - edges = free_edges(model, eids=None, maps=None)
 - edges = non_paired_edges(model, eids=None, maps=None)
 - edges_arr = free_edges_array(model, eids=None)
 - edges_arr = non_paired_edges_array(model, eids=None)

"""
from __future__ import annotations
from typing import Iterable, Optional, TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdfv.bdf import BDF

# (attribute_name, n_corner_nodes)
_SHELL_CARD_SPECS: tuple[tuple[str, int], ...] = (
    ('ctria3', 3),
    ('ctria6', 3),
    ('ctriar', 3),
    ('ctriax', 3),
    ('ctriax6', 3),
    ('ctrax3', 3),
    ('ctrax6', 3),
    ('cquad4', 4),
    ('cquad8', 4),
    ('cquadr', 4),
    ('cquad', 4),
    ('cshear', 4),
    ('cquadx', 4),
    ('cquadx4', 4),
    ('cquadx8', 4),
)

_TRI_EDGE_IDX = np.array([[0, 1], [1, 2], [2, 0]], dtype='int32')
_QUAD_EDGE_IDX = np.array([[0, 1], [1, 2], [2, 3], [3, 0]], dtype='int32')


def _get_unique_edges_and_counts(
    model: BDF,
    eids: Optional[Iterable[int] | int] = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Extract all sorted shell corner edges and their element incidence counts.

    Returns
    -------
    unique_edges : (m, 2) int ndarray
        Sorted unique edge node pairs ``(n_min, n_max)``.
    counts : (m,) int64 ndarray
        Number of shell elements sharing each edge.
    """
    eids_arr: Optional[np.ndarray]
    if eids is None:
        eids_arr = None
    elif isinstance(eids, (int, np.integer)):
        eids_arr = np.array([int(eids)], dtype=model.idtype)
    else:
        eids_arr = np.asarray(list(eids), dtype=model.idtype)
        if eids_arr.size == 0:
            return np.zeros((0, 2), dtype=model.idtype), np.zeros(0, dtype='int64')

    edges_list: list[np.ndarray] = []
    for attr_name, ncorners in _SHELL_CARD_SPECS:
        card = getattr(model, attr_name, None)
        if card is None or card.n == 0:
            continue

        if eids_arr is not None:
            mask = np.isin(card.element_id, eids_arr)
            if not np.any(mask):
                continue
            corners = card.nodes[mask, :ncorners]
        else:
            corners = card.nodes[:, :ncorners]

        edge_idx = _TRI_EDGE_IDX if ncorners == 3 else _QUAD_EDGE_IDX
        card_edges = corners[:, edge_idx].reshape(-1, 2)
        edges_list.append(card_edges)

    if not edges_list:
        return np.zeros((0, 2), dtype=model.idtype), np.zeros(0, dtype='int64')

    all_edges = np.vstack(edges_list)
    all_edges = np.sort(all_edges, axis=1)

    # Filter out degenerate/collapsed edges (e.g., node == 0 or n1 == n2)
    valid = (all_edges[:, 0] > 0) & (all_edges[:, 0] != all_edges[:, 1])
    if not np.all(valid):
        all_edges = all_edges[valid]

    if all_edges.shape[0] == 0:
        return np.zeros((0, 2), dtype=model.idtype), np.zeros(0, dtype='int64')

    unique_edges, counts = np.unique(all_edges, axis=0, return_counts=True)
    return unique_edges, counts


def free_edges_array(
    model: BDF,
    eids: Optional[Iterable[int] | int] = None,
) -> np.ndarray:
    """Vectorized free edges for shell elements as an ``(n, 2)`` array.

    A free edge is an edge connected to exactly 1 shell element.
    """
    unique_edges, counts = _get_unique_edges_and_counts(model, eids=eids)
    return unique_edges[counts == 1]


def non_paired_edges_array(
    model: BDF,
    eids: Optional[Iterable[int] | int] = None,
) -> np.ndarray:
    """Vectorized non-paired edges for shell elements as an ``(n, 2)`` array.

    A non-paired edge is an edge not shared by exactly 2 shell elements
    (i.e. free edges with count == 1 and T-junction/non-manifold edges with count >= 3).
    """
    unique_edges, counts = _get_unique_edges_and_counts(model, eids=eids)
    return unique_edges[counts != 2]


def free_edges(
    model: BDF,
    eids: Optional[Iterable[int] | int] = None,
    maps=None,
) -> list[tuple[int, int]]:
    """Gets the free edges for shell elements.

    A free edge is an edge that is only connected to 1 shell element.

    Parameters
    ----------
    model : BDF
        the vectorized BDF model
    eids : Iterable[int] | int | None; default=None
        a subset of element IDs to consider
    maps : dict | None; default=None
        optional precomputed map dict containing ``'edge_to_eid_map'``
        (kept for API compatibility with ``pyNastran.bdf.mesh_utils.free_edges``)

    Returns
    -------
    edges : list[tuple[int, int]]
        list of sorted ``(nid1, nid2)`` pairs for each free edge

    """
    if maps is not None and 'edge_to_eid_map' in maps:
        return [edge for edge, edge_eids in maps['edge_to_eid_map'].items()
                if len(edge_eids) == 1]
    arr = free_edges_array(model, eids=eids)
    return [(a, b) for a, b in arr.tolist()]


def non_paired_edges(
    model: BDF,
    eids: Optional[Iterable[int] | int] = None,
    maps=None,
) -> list[tuple[int, int]]:
    """Gets the edges not shared by exactly 2 shell elements.

    This is useful for identifying free boundaries as well as rib/spar
    intersections (T-junctions where 3+ shells meet).

    Parameters
    ----------
    model : BDF
        the vectorized BDF model
    eids : Iterable[int] | int | None; default=None
        a subset of element IDs to consider
    maps : dict | None; default=None
        optional precomputed map dict containing ``'edge_to_eid_map'``
        (kept for API compatibility with ``pyNastran.bdf.mesh_utils.free_edges``)

    Returns
    -------
    edges : list[tuple[int, int]]
        list of sorted ``(nid1, nid2)`` pairs for each non-paired edge

    """
    if maps is not None and 'edge_to_eid_map' in maps:
        return [edge for edge, edge_eids in maps['edge_to_eid_map'].items()
                if len(edge_eids) != 2]
    arr = non_paired_edges_array(model, eids=eids)
    return [(a, b) for a, b in arr.tolist()]
