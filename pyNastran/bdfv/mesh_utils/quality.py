from __future__ import annotations
from typing import Optional, TYPE_CHECKING
import numpy as np

if TYPE_CHECKING:
    from pyNastran.bdfv.bdf import BDF

SHELL_TYPES = {
    'CTRIA3', 'CTRIA6', 'CTRIAR',
    'CQUAD4', 'CQUAD8', 'CQUADR',
}


def get_bad_shells(model: BDF,
                   min_theta: float = 0.1,
                   max_theta: float = 175.,
                   max_skew: float = 70.,
                   max_aspect_ratio: float = 100.,
                   max_taper_ratio: float = 4.0,
                   max_warp: float = 90.,
                   min_edge_length: float = 0.0,
                   max_dideal_theta: Optional[float] = None,
                   max_area_ratio: Optional[float] = None,
                   eids_to_check: Optional[np.ndarray] = None) -> np.ndarray:
    """
    Gets element IDs of shells that exceed quality thresholds.

    Parameters
    ----------
    model : BDF
        the model (must have been setup)
    min_theta : float; default=0.1
        minimum interior angle (degrees)
    max_theta : float; default=175.
        maximum interior angle (degrees)
    max_skew : float; default=70.
        maximum skew angle (degrees)
    max_aspect_ratio : float; default=100.
        maximum aspect ratio
    max_taper_ratio : float; default=4.0
        maximum taper ratio (quads only)
    max_warp : float; default=90.
        maximum warp angle (degrees)
    min_edge_length : float; default=0.0
        minimum edge length threshold; elements with shorter edges are flagged
    max_dideal_theta : float | None; default=None
        maximum deviation from ideal interior angle (degrees)
    max_area_ratio : float | None; default=None
        maximum quad sub-triangle area ratio
    eids_to_check : (n,) int ndarray | None; default=None
        if provided, only consider shell elements in this array

    Returns
    -------
    bad_eids : (n,) int ndarray
        element IDs that fail one or more quality criteria

    """
    (element_ids, taper_ratio, area_ratio, max_skew_arr, aspect_ratio,
     min_theta_arr, max_theta_arr, dideal_theta, min_edge_length_arr, max_warp_arr,
     _nastran_skew, _nastran_taper, _nastran_warp) = model.quality()

    shell_mask = np.zeros(len(element_ids), dtype=bool)
    for card in model.element_cards:
        if card.n > 0 and card.type in SHELL_TYPES:
            shell_mask |= np.isin(element_ids, card.element_id)

    if eids_to_check is not None:
        shell_mask &= np.isin(element_ids, eids_to_check)

    bad = np.zeros(len(element_ids), dtype=bool)
    with np.errstate(invalid='ignore'):
        bad |= (min_theta_arr < min_theta)
        bad |= (max_theta_arr > max_theta)
        bad |= (max_skew_arr > max_skew)
        bad |= (aspect_ratio > max_aspect_ratio)
        bad |= (taper_ratio > max_taper_ratio)
        bad |= (max_warp_arr > max_warp)
        if min_edge_length > 0.0:
            bad |= (min_edge_length_arr < min_edge_length)
        if max_dideal_theta is not None:
            bad |= (dideal_theta > max_dideal_theta)
        if max_area_ratio is not None:
            bad |= (area_ratio > max_area_ratio)

    bad &= shell_mask
    bad_eids = element_ids[bad]
    return bad_eids


def delete_bad_shells(model: BDF,
                      min_theta: float = 0.1,
                      max_theta: float = 175.,
                      max_skew: float = 70.,
                      max_aspect_ratio: float = 100.,
                      max_taper_ratio: float = 4.0,
                      max_warp: float = 90.,
                      min_edge_length: float = 0.0,
                      max_dideal_theta: Optional[float] = None,
                      max_area_ratio: Optional[float] = None,
                      eids_to_check: Optional[np.ndarray] = None) -> np.ndarray:
    """
    Removes shell elements that exceed quality thresholds.

    Parameters
    ----------
    model : BDF
        the model (must have been setup)
    min_theta / max_theta / max_skew / max_aspect_ratio /
    max_taper_ratio / max_warp / min_edge_length /
    max_dideal_theta / max_area_ratio : float
        quality thresholds (degrees for angles)
    eids_to_check : (n,) int ndarray | None; default=None
        if provided, only consider shell elements in this array

    Returns
    -------
    bad_eids : (n,) int ndarray
        element IDs that were removed

    """
    bad_eids = get_bad_shells(
        model,
        min_theta=min_theta, max_theta=max_theta,
        max_skew=max_skew, max_aspect_ratio=max_aspect_ratio,
        max_taper_ratio=max_taper_ratio, max_warp=max_warp,
        min_edge_length=min_edge_length,
        max_dideal_theta=max_dideal_theta,
        max_area_ratio=max_area_ratio,
        eids_to_check=eids_to_check)

    if len(bad_eids) == 0:
        return bad_eids

    for card in model.element_cards:
        if card.n > 0 and card.type in SHELL_TYPES:
            keep = ~np.isin(card.element_id, bad_eids)
            if not np.all(keep):
                i_keep = np.where(keep)[0]
                card.__apply_slice__(card, i_keep)

    model.log.info(f'deleted {len(bad_eids)} bad shells')
    return bad_eids


def convert_bad_quads_to_tris(model: BDF,
                              min_edge_length: float = 0.0) -> int:
    """
    Converts degenerate CQUAD4 elements (with collapsed or short edges) to CTRIA3,
    preserving material orientation (``theta``/``mcid``), ``zoffset``, ``tflag``,
    nodal thicknesses, and normal orientation.

    Parameters
    ----------
    model : BDF
        the model (must have been setup)
    min_edge_length : float; default=0.0
        minimum edge length; elements with shorter edges have their shortest
        edge collapsed into a CTRIA3

    Returns
    -------
    nconverted : int
        number of quads converted to tris

    """
    cquad4 = model.cquad4
    if cquad4.n == 0:
        return 0

    nodes = cquad4.nodes
    n1 = nodes[:, 0]
    n2 = nodes[:, 1]
    n3 = nodes[:, 2]
    n4 = nodes[:, 3]

    collapsed_12 = (n1 == n2)
    collapsed_23 = (n2 == n3)
    collapsed_34 = (n3 == n4)
    collapsed_41 = (n4 == n1)
    is_collapsed = collapsed_12 | collapsed_23 | collapsed_34 | collapsed_41

    edge_lengths = None
    if min_edge_length > 0.0:
        xyz = model.grid.xyz_cid0()
        nid = model.grid.node_id
        inode = np.searchsorted(nid, nodes)
        p1 = xyz[inode[:, 0]]
        p2 = xyz[inode[:, 1]]
        p3 = xyz[inode[:, 2]]
        p4 = xyz[inode[:, 3]]
        len12 = np.linalg.norm(p2 - p1, axis=1)
        len23 = np.linalg.norm(p3 - p2, axis=1)
        len34 = np.linalg.norm(p4 - p3, axis=1)
        len41 = np.linalg.norm(p1 - p4, axis=1)
        edge_lengths = np.column_stack([len12, len23, len34, len41])
        short_edge = np.min(edge_lengths, axis=1) < min_edge_length
        is_collapsed |= short_edge

    if not np.any(is_collapsed):
        return 0

    i_bad = np.where(is_collapsed)[0]
    nconverted = 0

    for idx in i_bad:
        eid = int(cquad4.element_id[idx])
        pid = int(cquad4.property_id[idx])
        ns = nodes[idx]

        # Determine which vertex index (0..3) to drop so the collapsed/shortest edge is removed
        unique_indices: list[int] = []
        seen: set[int] = set()
        for k, n in enumerate(ns):
            n_int = int(n)
            if n_int not in seen:
                unique_indices.append(k)
                seen.add(n_int)

        if len(unique_indices) < 3:
            # Fully degenerate (< 3 unique nodes); drop without creating an invalid CTRIA3
            continue

        if len(unique_indices) == 4 and edge_lengths is not None:
            # Drop the second vertex of the shortest edge:
            # edge 0=(0,1) -> drop 1; edge 1=(1,2) -> drop 2;
            # edge 2=(2,3) -> drop 3; edge 3=(3,0) -> drop 0.
            shortest_edge = int(np.argmin(edge_lengths[idx]))
            drop_vertex = (shortest_edge + 1) % 4
            keep_indices = [k for k in range(4) if k != drop_vertex]
        else:
            keep_indices = unique_indices[:3]

        tri_nodes = [int(ns[k]) for k in keep_indices]
        mcid_i = int(cquad4.mcid[idx])
        theta_mcid = mcid_i if mcid_i >= 0 else float(cquad4.theta[idx])
        zoffset_i = float(cquad4.zoffset[idx])
        tflag_i = int(cquad4.tflag[idx])
        T_vals = [None if np.isnan(cquad4.T[idx, k]) else float(cquad4.T[idx, k])
                  for k in keep_indices]

        model.ctria3.add(
            eid, pid, tri_nodes,
            theta_mcid=theta_mcid,
            zoffset=zoffset_i,
            tflag=tflag_i,
            T1=T_vals[0], T2=T_vals[1], T3=T_vals[2],
        )
        nconverted += 1

    model.ctria3.parse_cards()

    i_keep = np.where(~is_collapsed)[0]
    cquad4.__apply_slice__(cquad4, i_keep)

    model.log.info(f'converted {nconverted} CQUAD4s to CTRIA3s')
    return nconverted
