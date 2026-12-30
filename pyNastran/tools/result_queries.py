"""Pure BDF/OP2 geometric result queries (no VTK or Qt required):
- ``section_cut_result``: slices a nodal or elemental scalar result on a plane
  ``dot(x - origin, normal) = 0`` by intersecting element edges with the plane.
- ``path_probe``: samples a nodal or elemental scalar result along a straight
  line or polyline (``start`` -> ``waypoints`` -> ``end``).
- ``extract_op2_scalar``: extracts ``(ids, values, location)`` from an ``OP2``
  table so callers can query OP2 results directly without VTK/GUI.

The pyNastran GUI keeps its own pure-VTK implementations
(``pyNastran.gui.headless_section_cut`` and ``pyNastran.gui.utils.path_probe``)
which work on any VTK geometry format and derived GUI cases.
"""
from __future__ import annotations
import csv
from typing import Any, Iterable, Optional, TYPE_CHECKING

import numpy as np
try:
    from scipy.spatial import cKDTree
except ImportError:  # pragma: no cover
    cKDTree = None

from pyNastran.bdf.bdf import BDF, read_bdf

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.op2.op2 import OP2


def _is_bdfv(model: Any) -> bool:
    """Duck-typed check for vectorized ``pyNastran.bdfv.bdf.BDF`` (no bdfv import)."""
    return hasattr(model, 'grid') and hasattr(model, 'element_cards')


def _as_bdf(bdf: Any) -> Any:
    if isinstance(bdf, BDF) or _is_bdfv(bdf):
        return bdf
    return read_bdf(str(bdf), xref=True, debug=False)


def _node_xyz_map(model: Any) -> tuple[np.ndarray, np.ndarray, dict[int, int]]:
    if _is_bdfv(model):
        nids = np.asarray(model.grid.node_id, dtype='int64')
        xyz = np.asarray(model.grid.xyz_cid0(), dtype='float64')
        order = np.argsort(nids)
        nids = nids[order]
        xyz = xyz[order]
    else:
        nids = np.array(sorted(model.nodes.keys()), dtype='int64')
        xyz = np.array([model.nodes[nid].get_position() for nid in nids], dtype='float64')
    nid_to_idx = {int(nid): i for i, nid in enumerate(nids)}
    return nids, xyz, nid_to_idx


def _edges_for_nodes(etype: str, nids: list[int]) -> list[tuple[int, int]]:
    """Returns boundary/connectivity node-ID pairs for common 1D/2D/3D Nastran elements."""
    n = len(nids)
    if n < 2:
        return []
    if n == 2 or etype in {'CROD', 'CONROD', 'CTUBE', 'CBAR', 'CBEAM', 'CBUSH', 'CELAS1', 'CELAS2'}:
        return [(nids[0], nids[1])]
    if etype in {'CTRIA3', 'CTRIA6', 'CTRIAR'}:
        return [(nids[0], nids[1]), (nids[1], nids[2]), (nids[2], nids[0])]
    if etype in {'CQUAD4', 'CQUAD8', 'CQUADR', 'CSHEAR'}:
        return [(nids[0], nids[1]), (nids[1], nids[2]), (nids[2], nids[3]), (nids[3], nids[0])]
    if etype in {'CTETRA'}:
        return [
            (nids[0], nids[1]), (nids[1], nids[2]), (nids[2], nids[0]),
            (nids[0], nids[3]), (nids[1], nids[3]), (nids[2], nids[3]),
        ]
    if etype in {'CPENTA'} and n >= 6:
        return [
            (nids[0], nids[1]), (nids[1], nids[2]), (nids[2], nids[0]),
            (nids[3], nids[4]), (nids[4], nids[5]), (nids[5], nids[3]),
            (nids[0], nids[3]), (nids[1], nids[4]), (nids[2], nids[5]),
        ]
    if etype in {'CHEXA'} and n >= 8:
        return [
            (nids[0], nids[1]), (nids[1], nids[2]), (nids[2], nids[3]), (nids[3], nids[0]),
            (nids[4], nids[5]), (nids[5], nids[6]), (nids[6], nids[7]), (nids[7], nids[4]),
            (nids[0], nids[4]), (nids[1], nids[5]), (nids[2], nids[6]), (nids[3], nids[7]),
        ]
    return [(nids[i], nids[(i + 1) % n]) for i in range(n)]


def _iter_elements(model: Any,
                   element_ids: Optional[Iterable[int]]=None,
                   property_ids: Optional[Iterable[int]]=None,
                   material_ids: Optional[Iterable[int]]=None,
                   ) -> list[tuple[int, str, list[int]]]:
    """Returns sorted ``[(eid, etype, node_ids), ...]`` for either ``BDF`` or ``BDFv``."""
    allowed_eids = {int(e) for e in element_ids} if element_ids is not None else None
    pids = {int(p) for p in property_ids} if property_ids is not None else None
    mids = {int(m) for m in material_ids} if material_ids is not None else None
    items: list[tuple[int, str, list[int]]] = []

    if _is_bdfv(model):
        for card in model.element_cards:
            if getattr(card, 'n', 0) <= 0:
                continue
            nodes_arr = getattr(card, 'nodes', None)
            if nodes_arr is None:
                continue
            card_eids = np.asarray(card.element_id, dtype='int64')
            card_pids = getattr(card, 'property_id', None)
            card_mids = getattr(card, 'material_id', None)
            etype = str(card.type)
            for k in range(len(card_eids)):
                eid = int(card_eids[k])
                if allowed_eids is not None and eid not in allowed_eids:
                    continue
                if pids is not None:
                    if card_pids is None or int(card_pids[k]) not in pids:
                        continue
                if mids is not None:
                    if card_mids is None or int(card_mids[k]) not in mids:
                        continue
                row_nids = [int(nid) for nid in np.asarray(nodes_arr[k]).ravel() if int(nid) > 0]
                items.append((eid, etype, row_nids))
        items.sort(key=lambda t: t[0])
        return items

    eids = sorted(allowed_eids) if allowed_eids is not None else sorted(model.elements.keys())
    for eid in eids:
        elem = model.elements.get(eid)
        if elem is None:
            continue
        if pids is not None:
            epid = getattr(elem, 'pid', None)
            if epid is None or int(epid) not in pids:
                continue
        if mids is not None:
            emids: set[int] = set()
            if hasattr(elem, 'Mid'):
                try:
                    emids.add(int(elem.Mid()))
                except Exception:
                    pass
            prop = getattr(elem, 'pid_ref', None)
            if prop is not None:
                for attr in ('mid', 'mid1', 'mid2', 'mid3', 'mid4'):
                    val = getattr(prop, attr, None)
                    if isinstance(val, (int, np.integer)):
                        emids.add(int(val))
                if hasattr(prop, 'mids'):
                    emids.update(int(m) for m in prop.mids if isinstance(m, (int, np.integer)))
            if not (emids & mids):
                continue
        row_nids = [int(nid) for nid in getattr(elem, 'node_ids', []) if nid is not None]
        items.append((int(eid), str(getattr(elem, 'type', '')), row_nids))
    return items


def _element_centroids(model: Any,
                       eids: Optional[Iterable[int]]=None,
                       ) -> tuple[np.ndarray, np.ndarray]:
    _, node_xyz, nid_to_idx = _node_xyz_map(model)
    out_eids: list[int] = []
    centroids: list[np.ndarray] = []
    for eid, _etype, nids in _iter_elements(model, element_ids=eids):
        idxs = [nid_to_idx[nid] for nid in nids if nid in nid_to_idx]
        if not idxs:
            continue
        out_eids.append(eid)
        centroids.append(node_xyz[idxs].mean(axis=0))
    if not out_eids:
        return np.empty(0, dtype='int64'), np.empty((0, 3), dtype='float64')
    return np.array(out_eids, dtype='int64'), np.vstack(centroids)


def _nearest_lookup(points: np.ndarray, queries: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Returns ``(distances, indices)`` of nearest ``points`` for each row of ``queries``."""
    if len(points) == 0:
        return np.full(len(queries), np.nan), np.full(len(queries), -1, dtype='int64')
    if cKDTree is not None:
        tree = cKDTree(points)
        dists, idx = tree.query(queries)
        return np.asarray(dists, dtype='float64'), np.asarray(idx, dtype='int64')
    # Pure-NumPy fallback
    diff = queries[:, np.newaxis, :] - points[np.newaxis, :, :]
    d2 = np.sum(diff * diff, axis=2)
    idx = np.argmin(d2, axis=1).astype('int64')
    dists = np.sqrt(d2[np.arange(len(queries)), idx])
    return dists, idx


def extract_op2_scalar(op2: OP2, result_name: str, subcase_id: int,
                       column: str, itime: int=0,
                       ) -> tuple[np.ndarray, np.ndarray, str]:
    """
    Extracts ``(ids, values, location)`` from an ``OP2`` table.

    Parameters
    ----------
    op2 : OP2
        loaded pyNastran OP2 object
    result_name : str
        dotted attribute path on ``op2`` (e.g., ``'displacements'`` or
        ``'op2_results.stress.cquad4_stress'``)
    subcase_id : int
        subcase id key in the table dict
    column : str
        header name (e.g., ``'t3'``, ``'von_mises'``, ``'omax'``) or
        ``'magnitude'`` for nodal translation vectors (``t1, t2, t3``)
    itime : int; default=0
        time / mode / frequency index

    Returns
    -------
    ids : (n, ) int64 ndarray
        node or element IDs
    values : (n, ) float64 ndarray
        scalar values (when an element has multiple rows such as corners/fibers,
        takes the max-abs row per element)
    location : str
        ``'node'`` or ``'centroid'``
    """
    obj: Any = op2
    for part in result_name.split('.'):
        obj = getattr(obj, part)
    if subcase_id not in obj:
        # Match tuple keys (combine=False) by subcase_id
        matches = [k for k in obj if isinstance(k, tuple) and k[0] == subcase_id]
        if not matches:
            raise KeyError(f'subcase_id={subcase_id} not in {result_name!r}: {list(obj)}')
        table = obj[matches[0]]
    else:
        table = obj[subcase_id]

    headers = list(table.get_headers())
    data = np.asarray(table.data[itime])
    if np.iscomplexobj(data):
        data = np.abs(data)
    data = data.astype('float64')

    if column.lower() == 'magnitude' and data.shape[1] >= 3:
        raw_vals = np.linalg.norm(data[:, :3], axis=1)
    else:
        if column not in headers:
            raise ValueError(f'column={column!r} not in {headers}')
        raw_vals = data[:, headers.index(column)]

    if hasattr(table, 'node_gridtype'):
        ids = np.asarray(table.node_gridtype[:, 0], dtype='int64')
        return ids, raw_vals, 'node'

    if hasattr(table, 'element_node'):
        raw_eids = np.asarray(table.element_node[:, 0], dtype='int64')
    elif hasattr(table, 'element'):
        raw_eids = np.asarray(table.element, dtype='int64')
    else:
        raise ValueError(f'unsupported OP2 table {type(table).__name__}')

    # Reduce multi-row element tables (fibers/corners/plies) to one value per element
    unique_eids, inv = np.unique(raw_eids, return_inverse=True)
    out = np.full(len(unique_eids), np.nan, dtype='float64')
    for k in range(len(unique_eids)):
        sub = raw_vals[inv == k]
        finite = sub[np.isfinite(sub)]
        if finite.size:
            out[k] = float(finite[int(np.argmax(np.abs(finite)))])
    return unique_eids, out, 'centroid'


def _filter_element_ids(model: BDF,
                        element_ids: Optional[Iterable[int]]=None,
                        property_ids: Optional[Iterable[int]]=None,
                        material_ids: Optional[Iterable[int]]=None,
                        ) -> Optional[list[int]]:
    """Filters BDF element IDs by explicit element_ids, property_ids, and/or material_ids."""
    if element_ids is None and property_ids is None and material_ids is None:
        return None
    allowed_eids = (
        {int(e) for e in element_ids} if element_ids is not None
        else set(model.elements.keys())
    )
    pids = {int(p) for p in property_ids} if property_ids is not None else None
    mids = {int(m) for m in material_ids} if material_ids is not None else None
    out: list[int] = []
    for eid in sorted(allowed_eids):
        elem = model.elements.get(eid)
        if elem is None:
            continue
        if pids is not None:
            epid = getattr(elem, 'pid', None)
            if epid is None or int(epid) not in pids:
                continue
        if mids is not None:
            emids: set[int] = set()
            if hasattr(elem, 'Mid'):
                try:
                    emids.add(int(elem.Mid()))
                except Exception:
                    pass
            prop = getattr(elem, 'pid_ref', None)
            if prop is not None:
                for attr in ('mid', 'mid1', 'mid2', 'mid3', 'mid4'):
                    val = getattr(prop, attr, None)
                    if isinstance(val, (int, np.integer)):
                        emids.add(int(val))
                if hasattr(prop, 'mids'):
                    emids.update(int(m) for m in prop.mids if isinstance(m, (int, np.integer)))
            if not (emids & mids):
                continue
        out.append(int(eid))
    return out


def section_cut_result(bdf: BDF | str,
                       values: np.ndarray,
                       origin: Iterable[float],
                       normal: Iterable[float],
                       location: str='node',
                       ids: Optional[Iterable[int]]=None,
                       element_ids: Optional[Iterable[int]]=None,
                       property_ids: Optional[Iterable[int]]=None,
                       material_ids: Optional[Iterable[int]]=None,
                       axis: Optional[Iterable[float]]=None,
                       csv_filename: Optional[str]=None,
                       ) -> dict[str, Any]:
    """
    Pure BDF/OP2 plane section cut of a scalar result (no VTK/Qt required).

    Intersects element edges with the plane ``dot(x - origin, normal) = 0``.
    - ``location='node'``: linearly interpolates nodal values at each plane-edge
      intersection point.
    - ``location='centroid'``: assigns each cut element's scalar value at the
      centroid of its plane-edge intersection points.

    Parameters
    ----------
    bdf : BDF or str
        loaded ``BDF`` or path to a BDF file
    values : (n, ) float ndarray
        scalar values corresponding to ``ids`` (or sorted model node/element IDs
        when ``ids`` is None)
    origin : (3, ) float
        point on the cut plane (basic coordinates)
    normal : (3, ) float
        cut plane normal vector (normalized internally)
    location : str; default='node'
        ``'node'`` or ``'centroid'``
    ids : iterable[int]; default=None
        node or element IDs matching ``values``
    element_ids : iterable[int]; default=None
        optional subset of elements to cut
    axis : (3, ) float; default=None
        in-plane direction used to compute and sort the coordinate ``s`` along
        the cut (defaults to an arbitrary unit vector orthogonal to ``normal``)
    csv_filename : str; default=None
        optional CSV file path to write ``s, x, y, z, value, element_id``

    Returns
    -------
    result : dict
        ``origin``, ``normal``, ``axis``, ``location``, ``npoints``,
        ``nelements_cut``, ``element_ids``, ``s``, ``xyz``, ``values``,
        ``min``, ``max``, ``mean``, and ``csv_filename`` (if written)
    """
    if location not in {'node', 'centroid'}:
        raise ValueError(f"location={location!r}; use 'node' or 'centroid'")
    model = _as_bdf(bdf)
    origin_arr = np.asarray(list(origin), dtype='float64').ravel()
    normal_arr = np.asarray(list(normal), dtype='float64').ravel()
    if origin_arr.shape != (3,) or normal_arr.shape != (3,):
        raise ValueError('origin and normal must each be 3-element vectors')
    n_norm = float(np.linalg.norm(normal_arr))
    if n_norm <= 0.0:
        raise ValueError('normal must be non-zero')
    nhat = normal_arr / n_norm

    if axis is not None:
        a = np.asarray(list(axis), dtype='float64').ravel()
        a = a - np.dot(a, nhat) * nhat
        a_norm = float(np.linalg.norm(a))
        if a_norm <= 0.0:
            raise ValueError('axis must not be parallel to normal')
        ahat = a / a_norm
    else:
        ref = np.array([1.0, 0.0, 0.0]) if abs(nhat[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        ahat = np.cross(nhat, ref)
        ahat /= float(np.linalg.norm(ahat))

    val_arr = np.asarray(values, dtype='float64').ravel()
    nids_all, node_xyz, nid_to_idx = _node_xyz_map(model)

    if location == 'node':
        if ids is None:
            if len(val_arr) != len(nids_all):
                raise ValueError(f'len(values)={len(val_arr)} != nnodes={len(nids_all)}')
            node_val = {int(nid): float(v) for nid, v in zip(nids_all, val_arr)}
        else:
            id_list = [int(i) for i in ids]
            if len(id_list) != len(val_arr):
                raise ValueError(f'len(ids)={len(id_list)} != len(values)={len(val_arr)}')
            node_val = {nid: float(v) for nid, v in zip(id_list, val_arr)}
        elem_val: dict[int, float] = {}
    else:
        if ids is None:
            eids_all = [eid for eid, _, _ in _iter_elements(model)]
            if len(val_arr) != len(eids_all):
                raise ValueError(f'len(values)={len(val_arr)} != nelements={len(eids_all)}')
            elem_val = {int(eid): float(v) for eid, v in zip(eids_all, val_arr)}
        else:
            id_list = [int(i) for i in ids]
            if len(id_list) != len(val_arr):
                raise ValueError(f'len(ids)={len(id_list)} != len(values)={len(val_arr)}')
            elem_val = {eid: float(v) for eid, v in zip(id_list, val_arr)}
        node_val = {}

    signed_d = (node_xyz - origin_arr) @ nhat

    elems_to_check = _iter_elements(
        model, element_ids=element_ids,
        property_ids=property_ids, material_ids=material_ids)

    cut_xyz: list[np.ndarray] = []
    cut_vals: list[float] = []
    cut_eids: list[int] = []
    seen_edges: set[tuple[int, int]] = set()
    touched_eids: set[int] = set()

    for eid, etype, row_nids in elems_to_check:
        edges = _edges_for_nodes(etype, row_nids)
        elem_pts: list[np.ndarray] = []
        for n1, n2 in edges:
            if n1 not in nid_to_idx or n2 not in nid_to_idx:
                continue
            i1, i2 = nid_to_idx[n1], nid_to_idx[n2]
            d1, d2 = float(signed_d[i1]), float(signed_d[i2])
            if (d1 > 0.0 and d2 > 0.0) or (d1 < 0.0 and d2 < 0.0):
                continue
            if d1 == 0.0 and d2 == 0.0:
                t = 0.5
            else:
                denom = d1 - d2
                if denom == 0.0:
                    continue
                t = d1 / denom
            if not (0.0 <= t <= 1.0):
                continue
            pt = (1.0 - t) * node_xyz[i1] + t * node_xyz[i2]
            elem_pts.append(pt)
            touched_eids.add(int(eid))
            if location == 'node':
                ekey = (min(n1, n2), max(n1, n2))
                if ekey in seen_edges:
                    continue
                seen_edges.add(ekey)
                v1 = node_val.get(n1, np.nan)
                v2 = node_val.get(n2, np.nan)
                cut_xyz.append(pt)
                cut_vals.append(float((1.0 - t) * v1 + t * v2))
                cut_eids.append(int(eid))

        if location == 'centroid' and elem_pts:
            cut_xyz.append(np.mean(elem_pts, axis=0))
            cut_vals.append(float(elem_val.get(int(eid), np.nan)))
            cut_eids.append(int(eid))

    if cut_xyz:
        xyz_arr = np.vstack(cut_xyz)
        vals_arr = np.asarray(cut_vals, dtype='float64')
        eids_arr = np.asarray(cut_eids, dtype='int64')
        s_arr = (xyz_arr - origin_arr) @ ahat
        order = np.argsort(s_arr)
        s_arr = s_arr[order]
        xyz_arr = xyz_arr[order]
        vals_arr = vals_arr[order]
        eids_arr = eids_arr[order]
    else:
        s_arr = np.empty(0, dtype='float64')
        xyz_arr = np.empty((0, 3), dtype='float64')
        vals_arr = np.empty(0, dtype='float64')
        eids_arr = np.empty(0, dtype='int64')

    finite = vals_arr[np.isfinite(vals_arr)]
    out: dict[str, Any] = {
        'origin': origin_arr.tolist(),
        'normal': nhat.tolist(),
        'axis': ahat.tolist(),
        'location': location,
        'npoints': int(len(vals_arr)),
        'nelements_cut': int(len(touched_eids)),
        'element_ids': sorted(touched_eids),
        's': s_arr,
        'xyz': xyz_arr,
        'values': vals_arr,
        'point_element_ids': eids_arr,
        'min': float(finite.min()) if finite.size else None,
        'max': float(finite.max()) if finite.size else None,
        'mean': float(finite.mean()) if finite.size else None,
    }
    if csv_filename is not None:
        with open(csv_filename, 'w', newline='', encoding='utf-8') as fh:
            writer = csv.writer(fh)
            writer.writerow(['s', 'x', 'y', 'z', 'value', 'element_id'])
            for s_i, p_i, v_i, eid_i in zip(s_arr, xyz_arr, vals_arr, eids_arr):
                writer.writerow([float(s_i), float(p_i[0]), float(p_i[1]), float(p_i[2]),
                                 float(v_i), int(eid_i)])
        out['csv_filename'] = str(csv_filename)
    return out


def path_probe(bdf: BDF | str,
               values: np.ndarray,
               start: int | Iterable[float],
               end: int | Iterable[float],
               location: str='node',
               ids: Optional[Iterable[int]]=None,
               npoints: int=100,
               waypoints: Optional[Iterable[int | Iterable[float]]]=None,
               max_distance: Optional[float]=None,
               csv_filename: Optional[str]=None,
               ) -> dict[str, Any]:
    """
    Pure BDF/OP2 path probe (no VTK/Qt required): samples a nodal or elemental
    scalar result at ``npoints`` evenly spaced arc-length stations along a line
    or polyline (``start`` -> ``waypoints`` -> ``end``) using nearest-neighbor
    lookup (``scipy.spatial.cKDTree`` with pure-NumPy fallback).

    Parameters
    ----------
    bdf : BDF or str
        loaded ``BDF`` or path to a BDF file
    values : (n, ) float ndarray
        scalar values matching ``ids`` (or sorted model node/element IDs)
    start, end : int (node ID) or (3, ) float
        path endpoints in basic coordinates
    location : str; default='node'
        ``'node'`` or ``'centroid'``
    ids : iterable[int]; default=None
        node or element IDs matching ``values``
    npoints : int; default=100
        number of sample stations along the path (>= 2)
    waypoints : iterable of int or (3, ) float; default=None
        optional intermediate polyline vertices
    max_distance : float; default=None
        if set, stations farther than ``max_distance`` from any node/centroid
        get ``NaN``
    csv_filename : str; default=None
        optional CSV export path

    Returns
    -------
    result : dict
        ``location``, ``npoints``, ``length``, ``s``, ``xyz``, ``values``,
        ``entity_ids``, ``distances``, ``min``, ``max``, ``mean``, ``integral``
    """
    if location not in {'node', 'centroid'}:
        raise ValueError(f"location={location!r}; use 'node' or 'centroid'")
    if npoints < 2:
        raise ValueError(f'npoints must be >= 2; got {npoints}')
    model = _as_bdf(bdf)
    all_nids, all_node_xyz, nid_to_idx = _node_xyz_map(model)

    def _resolve_pt(pt: int | Iterable[float]) -> np.ndarray:
        if isinstance(pt, (int, np.integer)):
            nid = int(pt)
            if nid not in nid_to_idx:
                raise KeyError(f'node id {nid} not found in model')
            return all_node_xyz[nid_to_idx[nid]].copy()
        arr = np.asarray(list(pt), dtype='float64').ravel()
        if arr.shape != (3,):
            raise ValueError(f'point must be a node id or 3-vector; got {pt!r}')
        return arr

    vertices = [_resolve_pt(start)]
    if waypoints is not None:
        vertices.extend(_resolve_pt(wp) for wp in waypoints)
    vertices.append(_resolve_pt(end))
    verts = np.vstack(vertices)

    seg_lens = np.linalg.norm(np.diff(verts, axis=0), axis=1)
    cum_s = np.concatenate(([0.0], np.cumsum(seg_lens)))
    total_len = float(cum_s[-1])
    if total_len <= 0.0:
        raise ValueError('path length must be > 0')

    s_query = np.linspace(0.0, total_len, int(npoints))
    xyz_query = np.column_stack([
        np.interp(s_query, cum_s, verts[:, col]) for col in range(3)
    ])

    val_arr = np.asarray(values, dtype='float64').ravel()
    if location == 'node':
        if ids is None:
            ent_ids, ent_xyz = all_nids, all_node_xyz
        else:
            id_list = [int(i) for i in ids]
            ent_ids = np.array(id_list, dtype='int64')
            ent_xyz = np.array([all_node_xyz[nid_to_idx[nid]] for nid in id_list], dtype='float64')
    else:
        ent_ids, ent_xyz = _element_centroids(model, eids=ids)

    if len(val_arr) != len(ent_ids):
        raise ValueError(f'len(values)={len(val_arr)} != len(entities)={len(ent_ids)}')

    dists, idx = _nearest_lookup(ent_xyz, xyz_query)
    sampled_vals = val_arr[idx].copy()
    sampled_ids = ent_ids[idx].copy()
    if max_distance is not None:
        too_far = dists > float(max_distance)
        sampled_vals[too_far] = np.nan

    finite = np.isfinite(sampled_vals)
    integral = (float(np.trapezoid(sampled_vals[finite], s_query[finite]))
                if hasattr(np, 'trapezoid') and finite.sum() >= 2
                else (float(np.trapz(sampled_vals[finite], s_query[finite]))
                      if finite.sum() >= 2 else None))

    out: dict[str, Any] = {
        'location': location,
        'npoints': int(npoints),
        'length': total_len,
        's': s_query,
        'xyz': xyz_query,
        'values': sampled_vals,
        'entity_ids': sampled_ids,
        'distances': dists,
        'min': float(sampled_vals[finite].min()) if finite.any() else None,
        'max': float(sampled_vals[finite].max()) if finite.any() else None,
        'mean': float(sampled_vals[finite].mean()) if finite.any() else None,
        'integral': integral,
    }
    if csv_filename is not None:
        with open(csv_filename, 'w', newline='', encoding='utf-8') as fh:
            writer = csv.writer(fh)
            writer.writerow(['s', 'x', 'y', 'z', 'value', 'entity_id', 'distance'])
            for s_i, p_i, v_i, id_i, d_i in zip(s_query, xyz_query, sampled_vals,
                                                sampled_ids, dists):
                writer.writerow([float(s_i), float(p_i[0]), float(p_i[1]), float(p_i[2]),
                                 float(v_i), int(id_i), float(d_i)])
        out['csv_filename'] = str(csv_filename)
    return out
