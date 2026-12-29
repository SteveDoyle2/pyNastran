"""
defines:
  - extract_bodies(bdf_filename, mpc_id=0, element_ids=None, include_masses=False)
  - get_connected_bodies(bdf_filename, mpc_id=0, element_ids=None, include_masses=True)
  - extract_bodies_from_connectivity(element_node_ids, rigid_element_node_ids=None,
                                     mpc_node_ids=None)
  - get_free_node_ids(bdf_filename, mpc_id=0, include_masses=False)

"""
from __future__ import annotations
from collections.abc import Sequence
from typing import TYPE_CHECKING

import numpy as np

from pyNastran.bdf.bdf import BDF, read_bdf
if TYPE_CHECKING:  # pragma: no cover
    from io import StringIO
    from pyNastran.utils import PathLike
    from pyNastran.bdf.cards.elements.rigid import RSSCON


def extract_bodies(bdf_filename: PathLike | StringIO | BDF,
                   mpc_id: int | None=0,
                   element_ids: np.ndarray | list[int] | None=None,
                   include_masses: bool=False,
                   ) -> dict[int, list[np.ndarray]]:
    """
    Finds the isolated bodies (connected components) of a model.

    Used to find the extent of a model and verify there aren't
    unconnected pieces (a model with more than 1 body has a mechanism
    unless each body is constrained).

    Parameters
    ----------
    bdf_filename : PathLike | StringIO | BDF
        PathLike | StringIO : the path to the *.bdf file or StringIO
        BDF : a BDF() object
    mpc_id : int | None; default=0
        None : ignore MPCs
        0 : consider all MPC sets
        >0 : use this MPC/MPCADD set
    element_ids : (n, ) int ndarray | list[int] | None; default=None
        None : every element and rigid element
        else : only these element/rigid element ids connect nodes
        (e.g., the elements shown in a GUI view); MPCs are still
        considered per ``mpc_id``
    include_masses : bool; default=False
        False : skip mass elements (CONM1, CONM2, CMASS1-4)
        True : include mass elements from ``model.masses``

    Returns
    -------
    body_eids : dict[int, list[np.ndarray, np.ndarray]]
        ibody : [element_ids, rigid_element_ids]
        element_ids : (nelements, ) int64 ndarray
            sorted ids from model.elements (and model.masses if
            ``include_masses=True``) in this body
        rigid_element_ids : (nrigid, ) int64 ndarray
            sorted ids from model.rigid_elements in this body
        Bodies are sorted by number of nodes (largest first), so body 0
        is the main structure.  Returns {} for an empty model.

    Considers:
     - elements
     - masses (CONM1, CONM2, CMASS1-4) when ``include_masses=True``
     - rigid_elements (RBAR, RBAR1, RBE1, RBE2, RBE3, RROD, RSPLINE, RSSCON)
     - MPC / MPCADD (connect bodies, but aren't returned)
     - GRID, SPOINT, EPOINT

    Doesn't consider:
      - masses when ``include_masses=False`` (a CONM2 on a node with no
        elements is a free node; see ``get_free_node_ids``)
      - DMIG/DMIx
      - plotels

    Notes
    -----
    Nodes that are not attached to any element/rigid element/MPC
    (free nodes) are not a body.  Use ``get_free_node_ids`` to find them.

    Grounded nodes (node id 0 or None, e.g., on CELAS2, CBUSH, CMASS2,
    or CTETRA midside zero-padding) are ignored so separate bodies are
    never spuriously connected through node 0.

    An RSSCON with type=ELEM is only considered if both the shell and
    solid element are in model.elements.

    Node ids referenced by an element that aren't a GRID/SPOINT/EPOINT
    (e.g., implicit SPOINTs on a CELAS3, GRIDB, or a missing GRID) are
    added to the graph and a warning is logged.

    Elements whose node ids require cross-referencing (e.g., CFAST with
    the PROP/ELEM option) are skipped with a warning when the model
    isn't cross-referenced.

    """
    model = _get_model(bdf_filename)
    unused_nid_to_inode, labels, elem_inodes, rigid_inodes, unused_mpc_inodes = (
        _get_components(model, mpc_id, element_ids, include_masses=include_masses))
    if labels is None:
        return {}

    body_eids = _bodies_from_labels(labels, elem_inodes, rigid_inodes)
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
        BDF : a BDF() object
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
    nid_to_inode, labels, elem_inodes, rigid_inodes, unused_mpc_inodes = (
        _get_components(model, mpc_id, element_ids, include_masses=include_masses))
    if labels is None:
        return []

    return _body_dicts_from_labels(nid_to_inode, labels, elem_inodes, rigid_inodes)


def extract_bodies_from_connectivity(
        element_node_ids: dict[int, Sequence[int]],
        rigid_element_node_ids: dict[int, Sequence[int]] | None=None,
        mpc_node_ids: Sequence[Sequence[int]] | None=None,
        ) -> dict[int, list[np.ndarray]]:
    """
    Finds the isolated bodies from element connectivity alone (no BDF),
    e.g., connectivity read from a pre-processor.

    Parameters
    ----------
    element_node_ids : dict[int, Sequence[int]]
        element id -> node ids (None/0 are skipped)
    rigid_element_node_ids : dict[int, Sequence[int]] | None
        rigid element id -> all of its node ids (independent + dependent)
    mpc_node_ids : Sequence[Sequence[int]] | None
        node ids of each MPC equation (they connect, but aren't returned)

    Returns
    -------
    body_eids : dict[int, list[np.ndarray, np.ndarray]]
        same as ``extract_bodies``: ibody -> [element_ids,
        rigid_element_ids], largest body (most nodes) first

    """
    nid_to_inode: dict[int, int] = {}
    unused_missing: set[int] = set()  # every node id is "missing" here
    elem_inodes = {}
    for eid, node_ids in element_node_ids.items():
        inodes = _nids_to_inodes(node_ids, nid_to_inode, unused_missing)
        if len(inodes):
            elem_inodes[eid] = inodes
    rigid_inodes = {}
    for eid, node_ids in (rigid_element_node_ids or {}).items():
        inodes = _nids_to_inodes(node_ids, nid_to_inode, unused_missing)
        if len(inodes):
            rigid_inodes[eid] = inodes
    mpc_inodes = []
    for node_ids in mpc_node_ids or []:
        inodes = _nids_to_inodes(node_ids, nid_to_inode, unused_missing)
        if len(inodes):
            mpc_inodes.append(inodes)
    if not nid_to_inode:
        return {}
    labels = _label_nodes(len(nid_to_inode), elem_inodes, rigid_inodes, mpc_inodes)
    return _bodies_from_labels(labels, elem_inodes, rigid_inodes)


def _group_bodies(labels: np.ndarray,
                  elem_inodes: dict[int, np.ndarray],
                  rigid_inodes: dict[int, np.ndarray],
                  ) -> tuple[list[int], dict[int, list[int]], dict[int, list[int]]]:
    """groups element and rigid element ids by component label, largest body first"""
    # MPCs merge bodies, but nodes only connected by MPCs (no elements)
    # aren't a body
    body_elems: dict[int, list[int]] = {}
    body_rigids: dict[int, list[int]] = {}
    for eid, inodes in elem_inodes.items():
        body_elems.setdefault(int(labels[inodes[0]]), []).append(eid)
    for eid, inodes in rigid_inodes.items():
        body_rigids.setdefault(int(labels[inodes[0]]), []).append(eid)

    used_labels = set(body_elems) | set(body_rigids)
    nnodes_per_label = np.bincount(labels)
    # largest body first; tie-break on label for determinism
    sorted_labels = sorted(used_labels,
                           key=lambda label: (-int(nnodes_per_label[label]), label))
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


def _bodies_from_labels(labels: np.ndarray,
                        elem_inodes: dict[int, np.ndarray],
                        rigid_inodes: dict[int, np.ndarray],
                        ) -> dict[int, list[np.ndarray]]:
    """groups the element ids by component label, largest body first"""
    sorted_labels, body_elems, body_rigids = _group_bodies(
        labels, elem_inodes, rigid_inodes)

    body_eids = {}
    for ibody, label in enumerate(sorted_labels):
        body_eids[ibody] = [
            np.array(sorted(body_elems.get(label, [])), dtype='int64'),
            np.array(sorted(body_rigids.get(label, [])), dtype='int64'),
        ]
    return body_eids


def _body_dicts_from_labels(nid_to_inode: dict[int, int],
                            labels: np.ndarray,
                            elem_inodes: dict[int, np.ndarray],
                            rigid_inodes: dict[int, np.ndarray],
                            ) -> list[dict[str, np.ndarray]]:
    """returns list of {'node_ids', 'element_ids', 'rigid_element_ids'} per body"""
    sorted_labels, body_elems, body_rigids = _group_bodies(
        labels, elem_inodes, rigid_inodes)
    if not sorted_labels:
        return []

    all_nids = np.array(list(nid_to_inode), dtype='int64')
    body_nodes = _split_ids_by_label(all_nids, labels)
    return [
        {
            'node_ids': body_nodes.get(label, np.zeros(0, dtype='int64')),
            'element_ids': np.array(sorted(body_elems.get(label, [])), dtype='int64'),
            'rigid_element_ids': np.array(sorted(body_rigids.get(label, [])), dtype='int64'),
        }
        for label in sorted_labels
    ]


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
        BDF : a BDF() object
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
    nid_to_inode, labels, elem_inodes, rigid_inodes, mpc_inodes = (
        _get_components(model, mpc_id, include_masses=include_masses))
    all_nids = np.array(list(nid_to_inode), dtype='int64')
    if labels is None:
        return np.unique(all_nids)

    # a node referenced by any element (including a 1-noded CELAS1 to
    # ground), rigid element, or MPC isn't free
    connected = np.zeros(len(all_nids), dtype='bool')
    for inodes in elem_inodes.values():
        connected[inodes] = True
    for inodes in rigid_inodes.values():
        connected[inodes] = True
    for inodes in mpc_inodes:
        connected[inodes] = True
    return np.sort(all_nids[~connected])


def _get_model(bdf_filename: PathLike | StringIO | BDF) -> BDF:
    """loads the model if necessary"""
    if isinstance(bdf_filename, BDF):
        return bdf_filename
    return read_bdf(bdf_filename, xref=False)


def _get_components(model: BDF,
                    mpc_id: int | None,
                    element_ids: np.ndarray | list[int] | None=None,
                    include_masses: bool=False,
                    ) -> tuple[dict[int, int], np.ndarray | None,
                               dict[int, np.ndarray], dict[int, np.ndarray],
                               list[np.ndarray]]:
    """
    Builds the node graph and finds the connected components

    Parameters
    ----------
    element_ids : (n, ) int ndarray | list[int] | None
        only these element/rigid element ids are edges (None: all)
    include_masses : bool; default=False
        whether to include mass elements from ``model.masses``

    Returns
    -------
    nid_to_inode : dict[int, int]
        node id -> graph index
    labels : (nnodes, ) int ndarray | None
        the component label for each node; None if there are no nodes
    elem_inodes : dict[int, (n, ) int ndarray]
        element id -> graph indices of the element's nodes
    rigid_inodes : dict[int, (n, ) int ndarray]
        rigid element id -> graph indices of the rigid element's nodes
    mpc_inodes : list[(n, ) int ndarray]
        graph indices of each MPC equation's nodes

    """
    nids = [nid for nid in model.nodes if nid > 0]
    if model.spoints:
        nids.extend(nid for nid in model.spoints if nid > 0)
    if model.epoints:
        nids.extend(nid for nid in model.epoints if nid > 0)
    nid_to_inode = {nid: inode for inode, nid in enumerate(nids)}

    missing_nids: set[int] = set()
    if element_ids is None:
        elements = model.elements
        masses = model.masses if include_masses else {}
        rigid_elements = model.rigid_elements
    else:
        eids = {int(eid) for eid in element_ids}
        elements = {eid: elem for eid, elem in model.elements.items() if eid in eids}
        masses = ({eid: elem for eid, elem in model.masses.items() if eid in eids}
                  if include_masses else {})
        rigid_elements = {eid: elem for eid, elem in model.rigid_elements.items()
                          if eid in eids}

    elem_inodes = {}
    for source in (elements, masses):
        for eid, elem in source.items():
            try:
                node_ids = elem.node_ids
            except (RuntimeError, AttributeError, NotImplementedError) as error:
                # some elements (e.g., CFAST with PROP/ELEM) can only find
                # their nodes when cross-referenced
                model.log.warning(f'skipping {elem.type} eid={eid}: '
                                  f'node_ids not available ({error})')
                continue
            inodes = _nids_to_inodes(node_ids, nid_to_inode, missing_nids)
            if len(inodes):
                elem_inodes[eid] = inodes

    rigid_inodes = {}
    for eid, elem in rigid_elements.items():
        if elem.type == 'RSSCON':
            node_ids = _rsscon_node_ids(model, elem)
        else:
            node_ids = elem.independent_nodes + elem.dependent_nodes
        inodes = _nids_to_inodes(node_ids, nid_to_inode, missing_nids)
        if len(inodes):
            rigid_inodes[eid] = inodes

    mpc_inodes = _get_mpc_inodes(model, mpc_id, nid_to_inode, missing_nids)
    if missing_nids:
        model.log.warning(
            f'{len(missing_nids)} node ids are referenced, but are not a '
            f'GRID/SPOINT/EPOINT (e.g., implicit SPOINTs); '
            f'nids={sorted(missing_nids)[:20]}')

    nnodes = len(nid_to_inode)
    if nnodes == 0:
        return nid_to_inode, None, elem_inodes, rigid_inodes, mpc_inodes

    labels = _label_nodes(nnodes, elem_inodes, rigid_inodes, mpc_inodes)
    return nid_to_inode, labels, elem_inodes, rigid_inodes, mpc_inodes


def _label_nodes(nnodes: int,
                 elem_inodes: dict[int, np.ndarray],
                 rigid_inodes: dict[int, np.ndarray],
                 mpc_inodes: list[np.ndarray]) -> np.ndarray:
    """connected-component label of each graph node"""
    # star graph: connect every node of an element to its first node
    rows = []
    cols = []
    groups = (list(elem_inodes.values()) + list(rigid_inodes.values()) +
              mpc_inodes)
    for inodes in groups:
        if len(inodes) > 1:
            rows.append(np.full(len(inodes) - 1, inodes[0]))
            cols.append(inodes[1:])
    if rows:
        irow = np.hstack(rows)
        icol = np.hstack(cols)
    else:
        irow = icol = np.zeros(0, dtype='int64')
    return _connected_components(nnodes, irow, icol)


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
    try:
        # imported here, not at module level, so BDF/test_bdf still import
        # in the minimal no-scipy install
        import scipy.sparse as sp
        from scipy.sparse.csgraph import connected_components
    except ImportError:
        sp = None

    if sp is not None:
        data = np.ones(len(irow), dtype='int8')
        graph = sp.coo_matrix((data, (irow, icol)), shape=(nnodes, nnodes))
        unused_ncomponents, labels = connected_components(graph, directed=False)
        return labels
    return _connected_components_numpy(nnodes, irow, icol)


def _connected_components_numpy(nnodes: int, irow: np.ndarray,
                                icol: np.ndarray) -> np.ndarray:
    """numpy-only version of ``_connected_components`` (same arguments/labels)"""
    # every node points at the lowest node index it is known to connect to
    # (always <= itself); repeat until no edge lowers either end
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


def _nids_to_inodes(node_ids: Sequence[int | None],
                    nid_to_inode: dict[int, int],
                    missing_nids: set[int]) -> np.ndarray:
    """
    Maps node ids to graph indices, skipping None/<=0 (e.g., a CELAS1
    to ground or a CTETRA10 without midside nodes).

    Undefined node ids (e.g., implicit SPOINTs) are added to
    nid_to_inode and missing_nids.
    """
    inodes = []
    for nid in node_ids:
        if nid is None or nid <= 0:
            continue
        if nid not in nid_to_inode:
            missing_nids.add(nid)
            nid_to_inode[nid] = len(nid_to_inode)
        inodes.append(nid_to_inode[nid])
    return np.unique(np.array(inodes, dtype='int64'))


def _rsscon_node_ids(model: BDF, elem: RSSCON) -> list[int]:
    """
    RSSCON.independent_nodes/dependent_nodes are empty, so get the nodes
    from the grids (type=GRID) or the shell/solid elements (type=ELEM)
    """
    if elem.rigid_type == 'GRID':
        node_ids = []
        for grids in (elem.shell_grids, elem.a_solid_grids, elem.b_solid_grids):
            if grids is not None:
                node_ids.extend(grids)
        return node_ids

    assert elem.rigid_type == 'ELEM', elem.rigid_type
    node_ids = []
    for eid in (elem.shell_eid, elem.solid_eid):
        if eid in model.elements:
            node_ids.extend(model.elements[eid].node_ids)
        else:
            model.log.warning(f'RSSCON eid={elem.eid} references missing '
                              f'element {eid}; skipping it')
            return []
    return node_ids


def _get_mpc_inodes(model: BDF, mpc_id: int | None,
                    nid_to_inode: dict[int, int],
                    missing_nids: set[int]) -> list[np.ndarray]:
    """gets the graph indices for each MPC equation"""
    if mpc_id is None:
        return []
    if mpc_id == 0:
        mpcs = [mpc for mpcs in model.mpcs.values() for mpc in mpcs]
    else:
        mpcs = model.get_reduced_mpcs(mpc_id, consider_mpcadd=True)

    mpc_inodes = []
    for mpc in mpcs:
        inodes = _nids_to_inodes(mpc.node_ids, nid_to_inode, missing_nids)
        if len(inodes):
            mpc_inodes.append(inodes)
    return mpc_inodes
