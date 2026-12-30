"""
defines:
  - extract_bodies(bdf_filename, mpc_id=0, element_ids=None, include_masses=True)
  - get_connected_bodies(bdf_filename, mpc_id=0, element_ids=None, include_masses=True)
  - extract_bodies_from_connectivity(element_node_ids, rigid_element_node_ids=None,
                                     mpc_node_ids=None)
  - get_free_node_ids(bdf_filename, mpc_id=0, include_masses=False)

"""
from __future__ import annotations
from collections.abc import Sequence
from typing import TYPE_CHECKING

import numpy as np

try:
    import scipy.sparse as sp
    from scipy.sparse.csgraph import connected_components as _scipy_connected_components
    IS_SCIPY = True
except ImportError:  # pragma: no cover
    sp = None
    _scipy_connected_components = None
    IS_SCIPY = False

from pyNastran.bdfv.bdf import BDF, read_bdf
from pyNastran.bdfv.cards.base_card import hslice_by_idim

if TYPE_CHECKING:  # pragma: no cover
    from io import StringIO
    from pyNastran.utils import PathLike
    from pyNastran.bdfv.cards.base_card import VectorizedBaseCard

MASS_ELEMENT_TYPES = {
    'CONM1', 'CONM2', 'CMASS1', 'CMASS2', 'CMASS3', 'CMASS4',
}


def extract_bodies(bdf_filename: PathLike | StringIO | BDF,
                   mpc_id: int | None=0,
                   element_ids: np.ndarray | list[int] | None=None,
                   include_masses: bool=True,
                   ) -> dict[int, list[np.ndarray]]:
    """
    Finds the isolated bodies (connected components) of a vectorized BDF model.

    Used to find the extent of a model and verify there aren't
    unconnected pieces (a model with more than 1 body has a mechanism
    unless each body is constrained).

    Parameters
    ----------
    bdf_filename : PathLike | StringIO | BDF
        PathLike | StringIO : the path to the *.bdf file or StringIO
        BDF : a vectorized BDF() object
    mpc_id : int | None; default=0
        None : ignore MPCs
        0 : consider all MPC sets
        >0 : use this MPC/MPCADD set
    element_ids : (n, ) int ndarray | list[int] | None; default=None
        None : every element and rigid element
        else : only these element/rigid element ids connect nodes
        (e.g., the elements shown in a GUI view); MPCs are still
        considered per ``mpc_id``
    include_masses : bool; default=True
        True : include mass elements (CONM1, CONM2, CMASS1-4)
        False : skip mass elements

    Returns
    -------
    body_eids : dict[int, list[np.ndarray]]
        ibody : [element_ids, rigid_element_ids]
        element_ids : (nelements, ) int64 ndarray
            sorted ids from model.element_cards in this body
        rigid_element_ids : (nrigid, ) int64 ndarray
            sorted ids from model.rigid_element_cards in this body
        Bodies are sorted by number of nodes (largest first), so body 0
        is the main structure.  Returns {} for an empty model.

    Considers:
     - structural element cards (1D/2D/3D/0D/springs/dampers/bushes/etc.)
     - mass elements (CONM1, CONM2, CMASS1-4) when ``include_masses=True``
     - rigid elements (RBAR, RBAR1, RBE1, RBE2, RBE3, RROD, RSPLINE, RSSCON)
     - MPC / MPCADD (connect bodies, but aren't returned)
     - GRID, SPOINT, EPOINT

    Doesn't consider:
     - DMIG/DMIx
     - plotels

    Notes
    -----
    Nodes that are not attached to any element/rigid element/MPC
    (free nodes) are not a body.  Use ``get_free_node_ids`` to find them.

    Grounded nodes (node id 0, e.g., on CELAS2, CBUSH, CTETRA midside
    zero-padding) are ignored so separate bodies are never spuriously
    connected through node 0.

    """
    model = _get_model(bdf_filename)
    (unused_all_nids, labels, elem_eids, elem_rep_nids,
     rigid_eids, rigid_rep_nids, unused_connected_nids) = _get_components(
        model, mpc_id, element_ids=element_ids, include_masses=include_masses)
    if labels is None:
        return {}

    body_eids = _bodies_from_labels(
        unused_all_nids, labels, elem_eids, elem_rep_nids,
        rigid_eids, rigid_rep_nids)
    nbodies = len(body_eids)
    if nbodies > 1:
        model.log.info(f'nbodies = {nbodies}')
    return body_eids


def get_connected_bodies(bdf_filename: PathLike | StringIO | BDF,
                         mpc_id: int | None=0,
                         element_ids: np.ndarray | list[int] | None=None,
                         include_masses: bool=True,
                         ) -> list[dict[str, np.ndarray]]:
    """
    Returns detailed node and element groups for each connected body.

    Parameters
    ----------
    bdf_filename : PathLike | StringIO | BDF
        PathLike | StringIO : the path to the *.bdf file or StringIO
        BDF : a vectorized BDF() object
    mpc_id : int | None; default=0
        None : ignore MPCs
        0 : consider all MPC sets
        >0 : use this MPC/MPCADD set
    element_ids : (n, ) int ndarray | list[int] | None; default=None
        only these element/rigid element ids connect nodes (None: all)
    include_masses : bool; default=True
        True : include mass elements (CONM1, CONM2, CMASS1-4)
        False : skip mass elements

    Returns
    -------
    bodies : list[dict[str, np.ndarray]]
        Ordered largest body (most nodes) first; each entry has keys:
        - ``'node_ids'`` : (nnodes, ) int64 ndarray (sorted)
        - ``'element_ids'`` : (nelems, ) int64 ndarray (sorted)
        - ``'rigid_element_ids'`` : (nrigids, ) int64 ndarray (sorted)

    """
    model = _get_model(bdf_filename)
    (all_nids, labels, elem_eids, elem_rep_nids,
     rigid_eids, rigid_rep_nids, unused_connected_nids) = _get_components(
        model, mpc_id, element_ids=element_ids, include_masses=include_masses)
    if labels is None:
        return []

    return _body_dicts_from_labels(
        all_nids, labels, elem_eids, elem_rep_nids,
        rigid_eids, rigid_rep_nids)


def extract_bodies_from_connectivity(
        element_node_ids: dict[int, Sequence[int | None]],
        rigid_element_node_ids: dict[int, Sequence[int | None]] | None=None,
        mpc_node_ids: Sequence[Sequence[int | None]] | None=None,
        ) -> dict[int, list[np.ndarray]]:
    """
    Finds the isolated bodies from element connectivity alone (no BDF),
    e.g., connectivity read from a pre-processor.

    Parameters
    ----------
    element_node_ids : dict[int, Sequence[int | None]]
        element id -> node ids (None/0 are skipped)
    rigid_element_node_ids : dict[int, Sequence[int | None]] | None
        rigid element id -> all of its node ids (independent + dependent)
    mpc_node_ids : Sequence[Sequence[int | None]] | None
        node ids of each MPC equation (they connect, but aren't returned)

    Returns
    -------
    body_eids : dict[int, list[np.ndarray]]
        same as ``extract_bodies``: ibody -> [element_ids,
        rigid_element_ids], largest body (most nodes) first

    """
    elem_eids_list: list[int] = []
    elem_rep_list: list[int] = []
    rigid_eids_list: list[int] = []
    rigid_rep_list: list[int] = []
    edge_u_list: list[np.ndarray] = []
    edge_v_list: list[np.ndarray] = []
    all_ref_list: list[np.ndarray] = []

    def _collect_group(node_ids: Sequence[int | None]) -> int | None:
        valid = [int(nid) for nid in node_ids if nid is not None and nid > 0]
        if not valid:
            return None
        arr = np.unique(np.array(valid, dtype='int64'))
        all_ref_list.append(arr)
        rep = int(arr[0])
        if len(arr) > 1:
            edge_u_list.append(np.full(len(arr) - 1, rep, dtype='int64'))
            edge_v_list.append(arr[1:])
        return rep

    for eid, node_ids in element_node_ids.items():
        rep = _collect_group(node_ids)
        if rep is not None:
            elem_eids_list.append(int(eid))
            elem_rep_list.append(rep)

    for eid, node_ids in (rigid_element_node_ids or {}).items():
        rep = _collect_group(node_ids)
        if rep is not None:
            rigid_eids_list.append(int(eid))
            rigid_rep_list.append(rep)

    for node_ids in mpc_node_ids or []:
        _collect_group(node_ids)

    if not all_ref_list:
        return {}

    all_nids = np.unique(np.hstack(all_ref_list))
    nnodes = len(all_nids)
    if edge_u_list:
        irow = np.searchsorted(all_nids, np.hstack(edge_u_list))
        icol = np.searchsorted(all_nids, np.hstack(edge_v_list))
    else:
        irow = icol = np.zeros(0, dtype='int64')

    labels = _connected_components(nnodes, irow, icol)
    elem_eids = np.array(elem_eids_list, dtype='int64')
    elem_rep_nids = np.array(elem_rep_list, dtype='int64')
    rigid_eids = np.array(rigid_eids_list, dtype='int64')
    rigid_rep_nids = np.array(rigid_rep_list, dtype='int64')
    return _bodies_from_labels(
        all_nids, labels, elem_eids, elem_rep_nids,
        rigid_eids, rigid_rep_nids)


def get_free_node_ids(bdf_filename: PathLike | StringIO | BDF,
                      mpc_id: int | None=0,
                      include_masses: bool=False) -> np.ndarray:
    """
    Gets the GRID/SPOINT/EPOINT ids that aren't connected to an
    element, rigid element, or MPC.

    Parameters
    ----------
    bdf_filename : PathLike | StringIO | BDF
        PathLike | StringIO : the path to the *.bdf file or StringIO
        BDF : a vectorized BDF() object
    mpc_id : int | None; default=0
        see ``extract_bodies``
    include_masses : bool; default=False
        False : a node with only a mass element (e.g., CONM2) is free
        True : mass elements count as connected

    Returns
    -------
    free_nids : (nfree, ) int64 ndarray
        the sorted free node ids

    """
    model = _get_model(bdf_filename)
    (all_nids, labels, unused_elem_eids, unused_elem_rep_nids,
     unused_rigid_eids, unused_rigid_rep_nids, connected_nids) = _get_components(
        model, mpc_id, element_ids=None, include_masses=include_masses)
    if labels is None or len(all_nids) == 0:
        return np.zeros(0, dtype='int64')
    if len(connected_nids) == 0:
        return all_nids.copy()
    is_connected = np.isin(all_nids, connected_nids)
    return all_nids[~is_connected]


def _get_model(bdf_filename: PathLike | StringIO | BDF) -> BDF:
    """loads the model if necessary and ensures cards are parsed"""
    if isinstance(bdf_filename, BDF):
        model = bdf_filename
        # Parse any cards added via model.add_* that haven't been setup() yet
        for card in model._cards_to_setup:
            if card.n > 0 and len(card.cards) > 0:
                card.parse_cards()
        return model
    return read_bdf(bdf_filename, xref=False)


def _unique_cards(cards: list[VectorizedBaseCard]) -> list[VectorizedBaseCard]:
    """removes duplicate card objects (e.g., CTRIAX appears twice in element_cards)"""
    out = []
    seen = set()
    for card in cards:
        cid = id(card)
        if cid not in seen:
            seen.add(cid)
            out.append(card)
    return out


def _dense_star_edges(
        eids: np.ndarray,
        nodes: np.ndarray,
        ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Extracts star-graph edges and representative node ids from a 2D
    zero-padded node array of shape (n, k).

    Returns
    -------
    eids_valid : (m, ) int64 ndarray
    rep_nids : (m, ) int64 ndarray
    edge_u : (nedges, ) int64 ndarray
    edge_v : (nedges, ) int64 ndarray
    ref_nids : (nref, ) int64 ndarray
        all positive node ids referenced by these rows
    """
    empty = np.zeros(0, dtype='int64')
    if len(eids) == 0 or nodes.size == 0:
        return empty, empty, empty, empty, empty

    nodes64 = np.asarray(nodes, dtype='int64')
    if nodes64.ndim == 1:
        nodes64 = nodes64[:, np.newaxis]

    valid = nodes64 > 0
    has_any = np.any(valid, axis=1)
    if not np.any(has_any):
        return empty, empty, empty, empty, empty

    eids_valid = np.asarray(eids[has_any], dtype='int64')
    nodes_valid = nodes64[has_any]
    valid_mask = valid[has_any]

    first_col = np.argmax(valid_mask, axis=1)
    rep_nids = nodes_valid[np.arange(len(eids_valid)), first_col]

    r_idx, c_idx = np.nonzero(valid_mask)
    v = nodes_valid[r_idx, c_idx]
    u = rep_nids[r_idx]
    keep = u != v
    return eids_valid, rep_nids, u[keep], v[keep], v


def _ragged_star_edges(
        eids: np.ndarray | None,
        row_idx: np.ndarray,
        flat_nodes: np.ndarray,
        nrows: int,
        ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Extracts star-graph edges and representative node ids from ragged
    per-row node lists represented by (row_idx, flat_nodes).

    Parameters
    ----------
    eids : (nrows, ) int ndarray | None
        element ids per row, or None (e.g., for MPC equations)
    row_idx : (m, ) int ndarray
        row index in [0, nrows) for each entry in flat_nodes
    flat_nodes : (m, ) int ndarray
        node id for each entry (<= 0 are ignored)
    nrows : int
        total number of rows

    Returns
    -------
    eids_valid, rep_nids, edge_u, edge_v, ref_nids
    """
    empty = np.zeros(0, dtype='int64')
    if nrows == 0 or len(flat_nodes) == 0:
        return empty, empty, empty, empty, empty

    flat64 = np.asarray(flat_nodes, dtype='int64')
    mask = flat64 > 0
    if not np.any(mask):
        return empty, empty, empty, empty, empty

    r = np.asarray(row_idx[mask], dtype='int64')
    v = flat64[mask]

    rep = np.zeros(nrows, dtype='int64')
    rep[r] = v
    u = rep[r]
    keep = u != v

    has_rep = rep > 0
    if eids is not None:
        eids_valid = np.asarray(eids[has_rep], dtype='int64')
    else:
        eids_valid = empty
    rep_nids = rep[has_rep]
    return eids_valid, rep_nids, u[keep], v[keep], v


def _extract_element_card_edges(
        card: VectorizedBaseCard,
        allowed_eids: np.ndarray | None,
        ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """extracts (eids, rep_nids, edge_u, edge_v, ref_nids) from one element card"""
    empty = np.zeros(0, dtype='int64')
    if card.n == 0:
        return empty, empty, empty, empty, empty

    eids = np.asarray(card.element_id, dtype='int64')
    if allowed_eids is not None:
        row_mask = np.isin(eids, allowed_eids)
        if not np.any(row_mask):
            return empty, empty, empty, empty, empty
        row_sel = np.nonzero(row_mask)[0]
    else:
        row_sel = None

    ctype = card.type
    if ctype == 'GENEL':
        nrows = card.n
        idx = np.arange(nrows, dtype='int64')
        r_parts = []
        n_parts = []
        if len(card.ul):
            r_parts.append(np.repeat(idx, card.nul))
            n_parts.append(card.ul[:, 0])
        if len(card.ud):
            r_parts.append(np.repeat(idx, card.nud))
            n_parts.append(card.ud[:, 0])
        if not r_parts:
            return empty, empty, empty, empty, empty
        row_idx = np.hstack(r_parts)
        flat_nodes = np.hstack(n_parts)
        if row_sel is not None:
            keep = np.isin(row_idx, row_sel)
            if not np.any(keep):
                return empty, empty, empty, empty, empty
            row_idx = np.searchsorted(row_sel, row_idx[keep])
            flat_nodes = flat_nodes[keep]
            eids = eids[row_sel]
            nrows = len(row_sel)
        return _ragged_star_edges(eids, row_idx, flat_nodes, nrows)

    if ctype in ('CONM1', 'CONM2'):
        nodes = card.node_id if row_sel is None else card.node_id[row_sel]
        eids_sel = eids if row_sel is None else eids[row_sel]
        return _dense_star_edges(eids_sel, nodes)

    if ctype in ('CELAS3', 'CELAS4', 'CDAMP3', 'CDAMP4', 'CMASS3', 'CMASS4'):
        nodes = card.spoints if row_sel is None else card.spoints[row_sel]
        eids_sel = eids if row_sel is None else eids[row_sel]
        return _dense_star_edges(eids_sel, nodes)

    if ctype == 'CFAST':
        nodes = np.column_stack([card.nodes, card.fastener_node])
        if row_sel is not None:
            nodes = nodes[row_sel]
            eids = eids[row_sel]
        return _dense_star_edges(eids, nodes)

    if ctype == 'CWELD':
        nodes = np.column_stack([card.nodes, card.gs])
        if row_sel is not None:
            nodes = nodes[row_sel]
            eids = eids[row_sel]
        return _dense_star_edges(eids, nodes)

    if hasattr(card, 'nodes'):
        nodes = card.nodes if row_sel is None else card.nodes[row_sel]
        eids_sel = eids if row_sel is None else eids[row_sel]
        return _dense_star_edges(eids_sel, nodes)

    if hasattr(card, 'node_id'):
        nodes = card.node_id if row_sel is None else card.node_id[row_sel]
        eids_sel = eids if row_sel is None else eids[row_sel]
        return _dense_star_edges(eids_sel, nodes)

    return empty, empty, empty, empty, empty


def _extract_rigid_card_edges(
        model: BDF,
        card: VectorizedBaseCard,
        allowed_eids: np.ndarray | None,
        elem_eids_sorted: np.ndarray,
        elem_rep_sorted: np.ndarray,
        ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """extracts (eids, rep_nids, edge_u, edge_v, ref_nids) from one rigid element card"""
    empty = np.zeros(0, dtype='int64')
    if card.n == 0:
        return empty, empty, empty, empty, empty

    eids = np.asarray(card.element_id, dtype='int64')
    if allowed_eids is not None:
        row_mask = np.isin(eids, allowed_eids)
        if not np.any(row_mask):
            return empty, empty, empty, empty, empty
        row_sel = np.nonzero(row_mask)[0]
    else:
        row_sel = None

    ctype = card.type
    if ctype in ('RBAR', 'RBAR1', 'RROD'):
        nodes = card.nodes if row_sel is None else card.nodes[row_sel]
        eids_sel = eids if row_sel is None else eids[row_sel]
        return _dense_star_edges(eids_sel, nodes)

    if ctype == 'RBE2':
        nrows = card.n
        idx = np.arange(nrows, dtype='int64')
        row_idx = np.hstack([idx, np.repeat(idx, card.nnode)])
        flat_nodes = np.hstack([card.independent_node, card.dependent_nodes])
        if row_sel is not None:
            keep = np.isin(row_idx, row_sel)
            if not np.any(keep):
                return empty, empty, empty, empty, empty
            row_idx = np.searchsorted(row_sel, row_idx[keep])
            flat_nodes = flat_nodes[keep]
            eids = eids[row_sel]
            nrows = len(row_sel)
        return _ragged_star_edges(eids, row_idx, flat_nodes, nrows)

    if ctype == 'RBE3':
        nrows = card.n
        idx = np.arange(nrows, dtype='int64')
        r_parts = [idx]
        n_parts = [card.ref_grid]
        if len(card.independent_nodes):
            weight_row = np.repeat(idx, card.nweight)
            ind_row = np.repeat(weight_row, card.ngrid_per_weight)
            r_parts.append(ind_row)
            n_parts.append(card.independent_nodes)
        if len(card.dependent_nodes):
            r_parts.append(np.repeat(idx, card.ndependent))
            n_parts.append(card.dependent_nodes)
        row_idx = np.hstack(r_parts)
        flat_nodes = np.hstack(n_parts)
        if row_sel is not None:
            keep = np.isin(row_idx, row_sel)
            if not np.any(keep):
                return empty, empty, empty, empty, empty
            row_idx = np.searchsorted(row_sel, row_idx[keep])
            flat_nodes = flat_nodes[keep]
            eids = eids[row_sel]
            nrows = len(row_sel)
        return _ragged_star_edges(eids, row_idx, flat_nodes, nrows)

    if ctype == 'RBE1':
        nrows = card.n
        idx = np.arange(nrows, dtype='int64')
        r_parts = []
        n_parts = []
        if len(card.dependent_node):
            r_parts.append(np.repeat(idx, card.ndependent))
            n_parts.append(card.dependent_node)
        if len(card.independent_node):
            r_parts.append(np.repeat(idx, card.nindependent))
            n_parts.append(card.independent_node)
        if not r_parts:
            return empty, empty, empty, empty, empty
        row_idx = np.hstack(r_parts)
        flat_nodes = np.hstack(n_parts)
        if row_sel is not None:
            keep = np.isin(row_idx, row_sel)
            if not np.any(keep):
                return empty, empty, empty, empty, empty
            row_idx = np.searchsorted(row_sel, row_idx[keep])
            flat_nodes = flat_nodes[keep]
            eids = eids[row_sel]
            nrows = len(row_sel)
        return _ragged_star_edges(eids, row_idx, flat_nodes, nrows)

    if ctype == 'RSPLINE':
        nrows = card.n
        idx = np.arange(nrows, dtype='int64')
        row_idx = np.repeat(idx, card.nnode)
        flat_nodes = card.nodes
        if row_sel is not None:
            keep = np.isin(row_idx, row_sel)
            if not np.any(keep):
                return empty, empty, empty, empty, empty
            row_idx = np.searchsorted(row_sel, row_idx[keep])
            flat_nodes = flat_nodes[keep]
            eids = eids[row_sel]
            nrows = len(row_sel)
        return _ragged_star_edges(eids, row_idx, flat_nodes, nrows)

    if ctype == 'RSSCON':
        return _extract_rsscon_edges(
            model, card, row_sel, elem_eids_sorted, elem_rep_sorted)

    if hasattr(card, 'nodes'):
        nodes = card.nodes if row_sel is None else card.nodes[row_sel]
        eids_sel = eids if row_sel is None else eids[row_sel]
        return _dense_star_edges(eids_sel, nodes)

    return empty, empty, empty, empty, empty


def _extract_rsscon_edges(
        model: BDF,
        card: VectorizedBaseCard,
        row_sel: np.ndarray | None,
        elem_eids_sorted: np.ndarray,
        elem_rep_sorted: np.ndarray,
        ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """extracts edges from RSSCON (GRID, ELEM, and INTC types)"""
    empty = np.zeros(0, dtype='int64')
    if row_sel is None:
        sel = np.arange(card.n, dtype='int64')
    else:
        sel = row_sel

    eids = np.asarray(card.element_id[sel], dtype='int64')
    rtypes = card.rigid_type[sel]

    out_eids: list[np.ndarray] = []
    out_reps: list[np.ndarray] = []
    out_u: list[np.ndarray] = []
    out_v: list[np.ndarray] = []
    out_refs: list[np.ndarray] = []

    is_grid = (rtypes == 'GRID')
    if np.any(is_grid):
        g_sel = sel[is_grid]
        nodes = np.hstack([
            card.shell_grids[g_sel, :2],
            card.a_solid_grids[g_sel, :],
            card.b_solid_grids[g_sel, :],
        ])
        ev, rep, u, v, refs = _dense_star_edges(eids[is_grid], nodes)
        if len(ev):
            out_eids.append(ev)
            out_reps.append(rep)
            out_u.append(u)
            out_v.append(v)
            out_refs.append(refs)

    is_intc = (rtypes == 'INTC')
    if np.any(is_intc):
        i_sel = sel[is_intc]
        nodes = card.shell_grids[i_sel, :]
        ev, rep, u, v, refs = _dense_star_edges(eids[is_intc], nodes)
        if len(ev):
            out_eids.append(ev)
            out_reps.append(rep)
            out_u.append(u)
            out_v.append(v)
            out_refs.append(refs)

    is_elem = (rtypes == 'ELEM')
    if np.any(is_elem) and len(elem_eids_sorted) > 0:
        e_sel = sel[is_elem]
        sh_eids = np.asarray(card.shell_eid[e_sel], dtype='int64')
        so_eids = np.asarray(card.solid_eid[e_sel], dtype='int64')

        sh_idx = np.searchsorted(elem_eids_sorted, sh_eids)
        so_idx = np.searchsorted(elem_eids_sorted, so_eids)
        sh_ok = (sh_idx < len(elem_eids_sorted))
        sh_ok[sh_ok] &= (elem_eids_sorted[sh_idx[sh_ok]] == sh_eids[sh_ok])
        so_ok = (so_idx < len(elem_eids_sorted))
        so_ok[so_ok] &= (elem_eids_sorted[so_idx[so_ok]] == so_eids[so_ok])
        both_ok = sh_ok & so_ok

        if not np.all(both_ok):
            for bad_eid in eids[is_elem][~both_ok]:
                model.log.warning(
                    f'RSSCON eid={bad_eid} references missing element; skipping it')

        if np.any(both_ok):
            rep_sh = elem_rep_sorted[sh_idx[both_ok]]
            rep_so = elem_rep_sorted[so_idx[both_ok]]
            nodes = np.column_stack([rep_sh, rep_so])
            ev, rep, u, v, refs = _dense_star_edges(eids[is_elem][both_ok], nodes)
            if len(ev):
                out_eids.append(ev)
                out_reps.append(rep)
                out_u.append(u)
                out_v.append(v)
                out_refs.append(refs)
    elif np.any(is_elem):
        for bad_eid in eids[is_elem]:
            model.log.warning(
                f'RSSCON eid={bad_eid} references missing element; skipping it')

    if not out_eids:
        return empty, empty, empty, empty, empty
    return (np.hstack(out_eids), np.hstack(out_reps),
            np.hstack(out_u), np.hstack(out_v), np.hstack(out_refs))


def _resolve_mpc_set_ids(model: BDF, mpc_id: int) -> np.ndarray:
    """resolves MPCADD chains starting from mpc_id to all referenced MPC set ids"""
    target_sids = {int(mpc_id)}
    mpcadd = model.mpcadd
    if mpcadd.n > 0:
        queue = [int(mpc_id)]
        visited: set[int] = set()
        idim = mpcadd.idim
        while queue:
            sid = queue.pop()
            if sid in visited:
                continue
            visited.add(sid)
            matches = np.nonzero(mpcadd.mpc_id == sid)[0]
            for idx in matches:
                i0, i1 = idim[idx]
                for child_sid in mpcadd.mpc_ids[i0:i1]:
                    child_int = int(child_sid)
                    target_sids.add(child_int)
                    if child_int not in visited:
                        queue.append(child_int)
    return np.array(sorted(target_sids), dtype='int64')


def _extract_mpc_edges(
        model: BDF,
        mpc_id: int | None,
        ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """extracts (edge_u, edge_v, ref_nids) from active MPC equations"""
    empty = np.zeros(0, dtype='int64')
    if mpc_id is None or model.mpc.n == 0:
        return empty, empty, empty

    mpc = model.mpc
    if mpc_id == 0:
        nrows = mpc.n
        row_idx = np.repeat(np.arange(nrows, dtype='int64'), mpc.nnode)
        flat_nodes = mpc.node_id
    else:
        target_sids = _resolve_mpc_set_ids(model, mpc_id)
        sel = np.nonzero(np.isin(mpc.mpc_id, target_sids))[0]
        if len(sel) == 0:
            return empty, empty, empty
        nrows = len(sel)
        nnode_sel = mpc.nnode[sel]
        row_idx = np.repeat(np.arange(nrows, dtype='int64'), nnode_sel)
        flat_nodes = hslice_by_idim(sel, mpc.idim, mpc.node_id)

    unused_eids, unused_rep, edge_u, edge_v, ref_nids = _ragged_star_edges(
        None, row_idx, flat_nodes, nrows)
    return edge_u, edge_v, ref_nids


def _get_components(
        model: BDF,
        mpc_id: int | None,
        element_ids: np.ndarray | list[int] | None=None,
        include_masses: bool=True,
        ) -> tuple[np.ndarray, np.ndarray | None,
                   np.ndarray, np.ndarray,
                   np.ndarray, np.ndarray,
                   np.ndarray]:
    """
    Builds the vectorized node connectivity graph and computes connected components.

    Returns
    -------
    all_nids : (nnodes, ) int64 ndarray
        sorted unique positive node ids in the graph
    labels : (nnodes, ) int ndarray | None
        component label for each node in all_nids; None if nnodes == 0
    elem_eids : (nelem, ) int64 ndarray
        element ids with at least one valid node
    elem_rep_nids : (nelem, ) int64 ndarray
        representative node id for each element
    rigid_eids : (nrigid, ) int64 ndarray
        rigid element ids with at least one valid node
    rigid_rep_nids : (nrigid, ) int64 ndarray
        representative node id for each rigid element
    connected_nids : (nconn, ) int64 ndarray
        sorted unique node ids referenced by any active element, rigid element, or MPC
    """
    empty = np.zeros(0, dtype='int64')
    defined_parts = []
    if model.grid.n > 0:
        defined_parts.append(np.asarray(model.grid.node_id, dtype='int64'))
    if model.spoint.n > 0:
        defined_parts.append(np.asarray(model.spoint.ids, dtype='int64'))
    if model.epoint.n > 0:
        defined_parts.append(np.asarray(model.epoint.ids, dtype='int64'))
    if defined_parts:
        defined_nids = np.unique(np.hstack(defined_parts))
        defined_nids = defined_nids[defined_nids > 0]
    else:
        defined_nids = empty

    if element_ids is None:
        allowed_eids = None
    else:
        allowed_eids = np.unique(np.asarray(list(element_ids), dtype='int64'))

    elem_eids_list: list[np.ndarray] = []
    elem_rep_list: list[np.ndarray] = []
    rigid_eids_list: list[np.ndarray] = []
    rigid_rep_list: list[np.ndarray] = []
    edge_u_list: list[np.ndarray] = []
    edge_v_list: list[np.ndarray] = []
    ref_nids_list: list[np.ndarray] = []

    if allowed_eids is None or len(allowed_eids) > 0:
        for card in _unique_cards(model.element_cards):
            if card.n == 0:
                continue
            if not include_masses and card.type in MASS_ELEMENT_TYPES:
                continue
            ev, rep, u, v, refs = _extract_element_card_edges(card, allowed_eids)
            if len(ev):
                elem_eids_list.append(ev)
                elem_rep_list.append(rep)
            if len(u):
                edge_u_list.append(u)
                edge_v_list.append(v)
            if len(refs):
                ref_nids_list.append(refs)

    if elem_eids_list:
        elem_eids = np.hstack(elem_eids_list)
        elem_rep_nids = np.hstack(elem_rep_list)
        order = np.argsort(elem_eids)
        elem_eids_sorted = elem_eids[order]
        elem_rep_sorted = elem_rep_nids[order]
    else:
        elem_eids = elem_rep_nids = elem_eids_sorted = elem_rep_sorted = empty

    if allowed_eids is None or len(allowed_eids) > 0:
        for card in _unique_cards(model.rigid_element_cards):
            if card.n == 0:
                continue
            ev, rep, u, v, refs = _extract_rigid_card_edges(
                model, card, allowed_eids, elem_eids_sorted, elem_rep_sorted)
            if len(ev):
                rigid_eids_list.append(ev)
                rigid_rep_list.append(rep)
            if len(u):
                edge_u_list.append(u)
                edge_v_list.append(v)
            if len(refs):
                ref_nids_list.append(refs)

    if rigid_eids_list:
        rigid_eids = np.hstack(rigid_eids_list)
        rigid_rep_nids = np.hstack(rigid_rep_list)
    else:
        rigid_eids = rigid_rep_nids = empty

    mpc_u, mpc_v, mpc_refs = _extract_mpc_edges(model, mpc_id)
    if len(mpc_u):
        edge_u_list.append(mpc_u)
        edge_v_list.append(mpc_v)
    if len(mpc_refs):
        ref_nids_list.append(mpc_refs)

    if ref_nids_list:
        connected_nids = np.unique(np.hstack(ref_nids_list))
    else:
        connected_nids = empty

    if len(connected_nids):
        missing_nids = np.setdiff1d(connected_nids, defined_nids)
        if len(missing_nids):
            model.log.warning(
                f'{len(missing_nids)} node ids are referenced, but are not a '
                f'GRID/SPOINT/EPOINT (e.g., implicit SPOINTs); '
                f'nids={missing_nids[:20].tolist()}')
        all_nids = np.union1d(defined_nids, connected_nids)
    else:
        all_nids = defined_nids

    nnodes = len(all_nids)
    if nnodes == 0:
        return (all_nids, None, elem_eids, elem_rep_nids,
                rigid_eids, rigid_rep_nids, connected_nids)

    if edge_u_list:
        edge_u = np.hstack(edge_u_list)
        edge_v = np.hstack(edge_v_list)
        irow = np.searchsorted(all_nids, edge_u)
        icol = np.searchsorted(all_nids, edge_v)
    else:
        irow = icol = empty

    labels = _connected_components(nnodes, irow, icol)
    return (all_nids, labels, elem_eids, elem_rep_nids,
            rigid_eids, rigid_rep_nids, connected_nids)


def _group_by_label(
        all_nids: np.ndarray,
        labels: np.ndarray,
        elem_eids: np.ndarray,
        elem_rep_nids: np.ndarray,
        rigid_eids: np.ndarray,
        rigid_rep_nids: np.ndarray,
        ) -> tuple[list[int], dict[int, np.ndarray], dict[int, np.ndarray]]:
    """groups element and rigid element ids by component label, largest body first"""
    elem_labels = (labels[np.searchsorted(all_nids, elem_rep_nids)]
                   if len(elem_eids) else np.zeros(0, dtype='int64'))
    rigid_labels = (labels[np.searchsorted(all_nids, rigid_rep_nids)]
                    if len(rigid_eids) else np.zeros(0, dtype='int64'))

    used_labels_arr = np.union1d(elem_labels, rigid_labels)
    if len(used_labels_arr) == 0:
        return [], {}, {}

    nnodes_per_label = np.bincount(labels)
    # largest body first; tie-break on label for determinism
    sorted_labels = sorted(
        (int(lbl) for lbl in used_labels_arr),
        key=lambda lbl: (-int(nnodes_per_label[lbl]), lbl))

    body_elems = _split_ids_by_label(elem_eids, elem_labels)
    body_rigids = _split_ids_by_label(rigid_eids, rigid_labels)
    return sorted_labels, body_elems, body_rigids


def _split_ids_by_label(ids: np.ndarray, id_labels: np.ndarray) -> dict[int, np.ndarray]:
    """vectorized grouping of ids by integer label, sorted ascending within each group"""
    if len(ids) == 0:
        return {}
    # lexsort sorts by last key first -> primary: id_labels, secondary: ids
    order = np.lexsort((ids, id_labels))
    sorted_labels = id_labels[order]
    sorted_ids = ids[order]
    unique_labels, split_idx = np.unique(sorted_labels, return_index=True)
    groups = np.split(sorted_ids, split_idx[1:])
    return {int(lbl): np.asarray(grp, dtype='int64')
            for lbl, grp in zip(unique_labels, groups)}


def _bodies_from_labels(
        all_nids: np.ndarray,
        labels: np.ndarray,
        elem_eids: np.ndarray,
        elem_rep_nids: np.ndarray,
        rigid_eids: np.ndarray,
        rigid_rep_nids: np.ndarray,
        ) -> dict[int, list[np.ndarray]]:
    """returns ibody -> [element_ids, rigid_element_ids], largest body first"""
    sorted_labels, body_elems, body_rigids = _group_by_label(
        all_nids, labels, elem_eids, elem_rep_nids, rigid_eids, rigid_rep_nids)
    empty = np.zeros(0, dtype='int64')
    return {
        ibody: [body_elems.get(lbl, empty), body_rigids.get(lbl, empty)]
        for ibody, lbl in enumerate(sorted_labels)
    }


def _body_dicts_from_labels(
        all_nids: np.ndarray,
        labels: np.ndarray,
        elem_eids: np.ndarray,
        elem_rep_nids: np.ndarray,
        rigid_eids: np.ndarray,
        rigid_rep_nids: np.ndarray,
        ) -> list[dict[str, np.ndarray]]:
    """returns list of {'node_ids', 'element_ids', 'rigid_element_ids'} per body"""
    sorted_labels, body_elems, body_rigids = _group_by_label(
        all_nids, labels, elem_eids, elem_rep_nids, rigid_eids, rigid_rep_nids)
    if not sorted_labels:
        return []

    body_nodes = _split_ids_by_label(all_nids, labels)
    empty = np.zeros(0, dtype='int64')
    return [
        {
            'node_ids': body_nodes.get(lbl, empty),
            'element_ids': body_elems.get(lbl, empty),
            'rigid_element_ids': body_rigids.get(lbl, empty),
        }
        for lbl in sorted_labels
    ]


def _connected_components(nnodes: int, irow: np.ndarray,
                          icol: np.ndarray) -> np.ndarray:
    """
    Labels the connected components of an undirected graph.

    Parameters
    ----------
    nnodes : int
        the number of nodes in the graph
    irow, icol : (nedges, ) int ndarray
        the node indices at the two ends of each edge

    Returns
    -------
    labels : (nnodes, ) int ndarray
        the component of each node, numbered 0 to ncomponents-1
        in order of each component's lowest node index

    Notes
    -----
    Uses scipy.sparse.csgraph when scipy is installed. Without scipy
    (the minimal install), it falls back to numpy min-label propagation
    with pointer jumping, which gives the same labels.
    """
    if IS_SCIPY:
        data = np.ones(len(irow), dtype='int8')
        graph = sp.coo_matrix((data, (irow, icol)), shape=(nnodes, nnodes))
        unused_ncomponents, labels = _scipy_connected_components(graph, directed=False)
        return labels
    return _connected_components_numpy(nnodes, irow, icol)


def _connected_components_numpy(nnodes: int, irow: np.ndarray,
                                icol: np.ndarray) -> np.ndarray:
    """numpy-only version of ``_connected_components`` (same arguments/labels)"""
    parent = np.arange(nnodes, dtype='int64')
    if len(irow) > 0:
        while True:
            old_parent = parent.copy()
            lowest = np.minimum(parent[irow], parent[icol])
            np.minimum.at(parent, irow, lowest)
            np.minimum.at(parent, icol, lowest)
            # pointer jumping: follow the chain to its root
            while True:
                grandparent = parent[parent]
                if np.array_equal(grandparent, parent):
                    break
                parent = grandparent
            if np.array_equal(parent, old_parent):
                break
    unused_roots, labels = np.unique(parent, return_inverse=True)
    return labels
