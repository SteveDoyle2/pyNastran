"""
Vectorized mesh sanity checks for ``pyNastran.bdfv``:
- ``find_coincident_nodes`` : pairs of GRIDs within ``tol`` (cKDTree on xyz_cid0) - requires scipy
- ``find_unconnected_nodes`` : GRIDs not referenced by any element, mass, or rigid card
- ``find_duplicate_elements`` : structural elements sharing (card_type, sorted nodes)
- ``mesh_check`` : runs all checks (plus free edges and element quality) in one call
"""
from __future__ import annotations
from typing import Any, Optional, TYPE_CHECKING
import warnings

import numpy as np

from pyNastran.bdfv.mesh_utils.free_edges import free_edges_array

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdfv.bdf import BDF

_DUPLICATE_SKIP_PREFIXES = ('CONM', 'CMASS', 'RBE', 'RBAR', 'RROD', 'RSPLINE')
_SHELL_TYPES = {
    'CQUAD4', 'CQUAD8', 'CQUAD', 'CQUADR',
    'CTRIA3', 'CTRIA6', 'CTRIAR', 'CSHEAR',
}


def find_coincident_nodes(
    model: BDF,
    tol: Optional[float] = None,
) -> tuple[np.ndarray, np.ndarray, float]:
    """
    Finds pairs of GRIDs whose basic distance is <= ``tol``.

    Parameters
    ----------
    model : BDF
        vectorized BDF model
    tol : float | None; default=None
        distance threshold (default: 1e-6 * bounding-box diagonal)

    Returns
    -------
    pairs_nids : (m, 2) int64 ndarray
        node ID pairs ``[nid_i, nid_j]``
    distances : (m,) float64 ndarray
        Euclidean distance for each pair
    tol : float
        distance threshold used
    """
    from scipy.spatial import cKDTree
    grid = model.grid
    if grid.n <= 1:
        used_tol = 0.0 if tol is None else float(tol)
        return (np.zeros((0, 2), dtype='int64'),
                np.zeros(0, dtype='float64'),
                used_tol)
    xyz = grid.xyz_cid0()
    nids = grid.node_id
    if tol is None:
        diag = float(np.linalg.norm(xyz.max(axis=0) - xyz.min(axis=0)))
        tol = 1e-6 * diag
    else:
        tol = float(tol)
    raw_pairs = sorted(cKDTree(xyz).query_pairs(tol))
    if not raw_pairs:
        return (np.zeros((0, 2), dtype='int64'),
                np.zeros(0, dtype='float64'),
                tol)
    idx = np.asarray(raw_pairs, dtype='int64')
    pairs_nids = np.column_stack([nids[idx[:, 0]], nids[idx[:, 1]]]).astype('int64')
    distances = np.linalg.norm(xyz[idx[:, 0]] - xyz[idx[:, 1]], axis=1)
    return pairs_nids, distances, tol


def _card_node_ids(card: Any) -> Optional[np.ndarray]:
    """Flat 1D array of positive node IDs referenced by an element/mass/rigid card."""
    for attr in ('nodes', 'node_id', 'ref_grid_id', 'independent_nodes', 'dependent_nodes'):
        arr = getattr(card, attr, None)
        if arr is not None and isinstance(arr, np.ndarray) and arr.size > 0:
            break
    else:
        arr = None

    parts: list[np.ndarray] = []
    for attr in ('nodes', 'node_id', 'ref_grid_id', 'independent_nodes', 'dependent_nodes',
                 'ga', 'gb', 'gn', 'gm', 'g1', 'g2', 'g3', 'g4'):
        val = getattr(card, attr, None)
        if isinstance(val, np.ndarray) and val.size > 0 and val.dtype.kind in ('i', 'u'):
            parts.append(val.ravel())
    if not parts:
        return None
    flat = np.concatenate(parts)
    flat = flat[flat > 0]
    return flat if flat.size > 0 else None


def find_unconnected_nodes(model: BDF) -> np.ndarray:
    """
    Returns sorted GRID IDs not referenced by any element, mass, or rigid element.
    """
    nids = model.grid.node_id
    if len(nids) == 0:
        return np.zeros(0, dtype='int64')
    used_parts: list[np.ndarray] = []
    cards = list(model.element_cards) + list(getattr(model, 'rigid_element_cards', []))
    for card in cards:
        if card.n == 0:
            continue
        flat = _card_node_ids(card)
        if flat is not None:
            used_parts.append(flat)
    if not used_parts:
        return nids.astype('int64').copy()
    used = np.unique(np.concatenate(used_parts))
    return np.setdiff1d(nids.astype('int64'), used.astype('int64'))


def find_duplicate_elements(model: BDF) -> np.ndarray:
    """
    Finds structural elements of the same card type that share the exact same
    sorted node set (excluding mass and rigid elements).

    Returns
    -------
    duplicates : (m, 2) int64 ndarray
        pairs ``[first_eid, duplicate_eid]``
    """
    dup_rows: list[tuple[int, int]] = []
    for card in model.element_cards:
        if card.n <= 1 or card.type.startswith(_DUPLICATE_SKIP_PREFIXES):
            continue
        nodes = getattr(card, 'nodes', None)
        if not isinstance(nodes, np.ndarray) or nodes.ndim != 2 or len(nodes) != card.n:
            continue
        eids = np.asarray(card.element_id, dtype='int64')
        # Sort each row's node IDs so element node permutation matches
        sorted_nodes = np.sort(nodes, axis=1)
        # Lexicographic sort of rows to bring identical signatures adjacent
        order = np.lexsort(sorted_nodes[:, ::-1].T)
        sn = sorted_nodes[order]
        se = eids[order]
        same_as_prev = np.all(sn[1:] == sn[:-1], axis=1)
        if not np.any(same_as_prev):
            continue
        # Track the smallest eid of each duplicate run
        run_first = int(se[0])
        for i in range(1, len(se)):
            if same_as_prev[i - 1]:
                dup_rows.append((run_first, int(se[i])))
            else:
                run_first = int(se[i])
    if not dup_rows:
        return np.zeros((0, 2), dtype='int64')
    dup_rows.sort()
    return np.asarray(dup_rows, dtype='int64')


def mesh_check(
    model: BDF,
    coincident_tol: Optional[float] = None,
    free_edges: bool = True,
    quality: bool = True,
) -> dict[str, Any]:
    """
    Vectorized mesh sanity check on a ``pyNastran.bdfv.BDF`` model.

    Returns
    -------
    out : dict
        - ``ngrids`` : int
        - ``nelements`` : int
        - ``coincident_tol`` : float (if ngrids > 1)
        - ``coincident_pairs`` : (m, 2) int64 ndarray
        - ``coincident_distances`` : (m,) float64 ndarray
        - ``unconnected_grids`` : (k,) int64 ndarray
        - ``duplicate_elements`` : (d, 2) int64 ndarray
        - ``free_edges`` : (e, 2) int64 ndarray (when ``free_edges=True`` and shells exist)
        - ``quality`` : dict with ``element_id``, ``element_type``, and metric arrays
          (angles in degrees) when ``quality=True`` and elements exist
    """
    active_elements = [card for card in model.element_cards if card.n > 0]
    nelements = sum(int(card.n) for card in active_elements)
    out: dict[str, Any] = {
        'ngrids': int(model.grid.n),
        'nelements': nelements,
    }

    if model.grid.n > 1:
        pairs, dists, tol = find_coincident_nodes(model, tol=coincident_tol)
        out['coincident_tol'] = tol
        out['coincident_pairs'] = pairs
        out['coincident_distances'] = dists

    out['unconnected_grids'] = find_unconnected_nodes(model)
    out['duplicate_elements'] = find_duplicate_elements(model)

    if free_edges and any(card.type in _SHELL_TYPES for card in active_elements):
        out['free_edges'] = free_edges_array(model).astype('int64')

    if quality and active_elements:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            (element_ids, taper_ratio, area_ratio, max_skew, aspect_ratio,
             min_theta, max_theta, _dideal_theta, min_edge_length, max_warp,
             _nastran_skew, _nastran_taper, _nastran_warp) = model.quality()
        type_parts = [np.full(card.n, card.type, dtype=object) for card in active_elements]
        element_types = np.concatenate(type_parts) if type_parts else np.array([], dtype=object)
        out['quality'] = {
            'element_id': np.asarray(element_ids, dtype='int64'),
            'element_type': element_types,
            'max_aspect_ratio': np.asarray(aspect_ratio, dtype='float64'),
            'max_warp_angle': np.asarray(max_warp, dtype='float64'),
            'max_skew_angle': np.asarray(max_skew, dtype='float64'),
            'taper_ratio': np.asarray(taper_ratio, dtype='float64'),
            'min_interior_angle': np.asarray(min_theta, dtype='float64'),
            'max_interior_angle': np.asarray(max_theta, dtype='float64'),
            'area_ratio': np.asarray(area_ratio, dtype='float64'),
            'min_edge_length': np.asarray(min_edge_length, dtype='float64'),
        }
    return out
