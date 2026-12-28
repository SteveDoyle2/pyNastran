"""
Vectorized force, moment, pressure, and temperature utilities for ``pyNastran.bdfv``.

defines:
  - get_temperatures_array(model, loadcase_id, fdtype='float32')
  - get_reduced_static_loads(model, loadcase_id, filter_zero_scale_factors=True)
  - get_pressure_array(model, loadcase_id, eids, fdtype='float64')
  - sum_forces_moments(model, p0, loadcase_id, include_grav=False)
  - get_forces_moments_array(model, loadcase_id, fdtype='float64')

"""
from __future__ import annotations
from typing import TYPE_CHECKING
import numpy as np

from pyNastran.utils.numpy_utils import integer_types
from pyNastran.bdfv.mesh_utils.mass_properties import mass_properties

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdfv.bdf import BDF


def get_temperatures_array(model: BDF, loadcase_id: int,
                           fdtype: str='float32') -> np.ndarray:
    """gets a static temperature array; supports GRID/SPOINT"""
    ngrid = len(model.grid)
    nspoint = len(model.spoint)
    ndof = ngrid + nspoint

    default_temp = 0.0
    if len(model.tempd) and loadcase_id in model.tempd.load_id:
        tempd = model.tempd.slice_card_by_id(loadcase_id)
        default_temp = float(tempd.temperature[0])
    temperature = np.full(ndof, default_temp, dtype=fdtype)

    if len(model.temp) and loadcase_id in model.temp.load_id:
        itemp_rows = np.flatnonzero(model.temp.load_id == loadcase_id)
        temp = model.temp.slice_card_by_index(itemp_rows)
        # temp.node_id may not be sorted; sort a local view for searchsorted
        order = np.argsort(temp.node_id, kind='mergesort')
        temp_nids = temp.node_id[order]
        temp_vals = temp.temperature[order]

        if ngrid:
            grid_id = model.grid.node_id
            grid_temps = temperature[:ngrid]
            ugrid_id = np.intersect1d(grid_id, temp_nids)
            if len(ugrid_id):
                igrid = np.searchsorted(grid_id, ugrid_id)
                itemp = np.searchsorted(temp_nids, ugrid_id)
                grid_temps[igrid] = temp_vals[itemp]
        if nspoint:
            spoint_id = model.spoint.ids
            uspoint_id = np.intersect1d(spoint_id, temp_nids)
            spoint_temps = temperature[ngrid:]
            if len(uspoint_id):
                ispoint = np.searchsorted(spoint_id, uspoint_id)
                itemp = np.searchsorted(temp_nids, uspoint_id)
                spoint_temps[ispoint] = temp_vals[itemp]
    return temperature


def _get_static_load_cards(model: BDF) -> list:
    """Returns non-empty static load cards (excluding LOAD combination cards)."""
    static_cards = [
        model.force, model.force1, model.force2,
        model.moment, model.moment1, model.moment2,
        model.pload, model.pload1, model.pload2, model.pload4,
        model.grav, model.accel, model.accel1,
        model.spcd,
    ]
    return [card for card in static_cards if card.n > 0]


def get_reduced_static_loads(
    model: BDF,
    loadcase_id: int,
    filter_zero_scale_factors: bool=True,
) -> list[tuple[float, object]]:
    """
    Resolves a static load set ID (including recursive ``LOAD`` combinations)
    into a flat list of ``(scale_factor, sliced_load_card)`` pairs.
    """
    static_cards = _get_static_load_cards(model)
    reduced: list[tuple[float, object]] = []
    visited_loads: set[int] = set()

    def _collect(sid: int, scale: float) -> None:
        if filter_zero_scale_factors and scale == 0.0:
            return
        if model.load_card.n > 0 and sid in model.load_card.load_id:
            if sid in visited_loads:
                return
            visited_loads.add(sid)
            iload = np.flatnonzero(model.load_card.load_id == sid)
            load_card = model.load_card.slice_card_by_index(iload)
            i0 = 0
            for global_sf, nloads in zip(load_card.scale, load_card.nloads):
                i1 = i0 + int(nloads)
                for sfi, sub_sid in zip(load_card.scale_factors[i0:i1],
                                        load_card.load_ids[i0:i1]):
                    _collect(int(sub_sid), scale * float(global_sf) * float(sfi))
                i0 = i1
            visited_loads.discard(sid)
            return

        for card in static_cards:
            irows = np.flatnonzero(card.load_id == sid)
            if len(irows):
                reduced.append((scale, card.slice_card_by_index(irows)))

    _collect(int(loadcase_id), 1.0)
    return reduced


_QUAD_MASS_W = np.array([
    [4., 2., 1., 2.],
    [2., 4., 2., 1.],
    [1., 2., 4., 2.],
    [2., 1., 2., 4.],
], dtype='float64') / 36.0

_TRIA_MASS_W = np.array([
    [2., 1., 1.],
    [1., 2., 1.],
    [1., 1., 2.],
], dtype='float64') / 12.0


def _pload4_shell_nodal_forces(
    model: BDF,
    card,
    scale: float,
) -> tuple[list[tuple[np.ndarray, np.ndarray]], np.ndarray]:
    """
    Computes consistent nodal forces for shell elements in a PLOAD4 card.

    Returns
    -------
    shell_nodal : list[(nodes_2d, f_nodal_3d)]
        per-shell-card corner node IDs ``(m, nc)`` and nodal forces ``(m, nc, 3)``
    handled_mask : (nelem_total,) bool ndarray
        True for each element entry in ``card.element_ids`` handled as a shell
    """
    eids = card.element_ids
    n_total = len(eids)
    handled = np.zeros(n_total, dtype=bool)
    p_rows = card.pressure.copy()
    p_rows = np.where(np.isnan(p_rows), p_rows[:, 0:1], p_rows) * scale
    p_per_elem = np.repeat(p_rows, card.nelement, axis=0)  # (n_total, 4)

    # Check if nvector is specified per row
    nvec_per_elem = np.repeat(card.nvector, card.nelement, axis=0)
    cid_per_elem = np.repeat(card.coord_id, card.nelement)
    has_nvec = np.linalg.norm(nvec_per_elem, axis=1) > 0.0
    if np.any(has_nvec):
        nvec_basic = _transform_vectors_to_basic(model, cid_per_elem[has_nvec], nvec_per_elem[has_nvec])
        nvec_basic /= np.linalg.norm(nvec_basic, axis=1, keepdims=True)
    else:
        nvec_basic = None

    shell_nodal: list[tuple[np.ndarray, np.ndarray]] = []
    for shell_card in (model.ctria3, model.cquad4, model.ctria6,
                       model.cquad8, model.ctriar, model.cquadr):
        if shell_card.n == 0:
            continue
        idx = np.searchsorted(shell_card.element_id, eids)
        valid = idx < shell_card.n
        valid[valid] = (shell_card.element_id[idx[valid]] == eids[valid])
        if not np.any(valid):
            continue
        handled |= valid
        sub_idx = idx[valid]
        base_nodes = shell_card.base_nodes[sub_idx]  # (m, 3) or (m, 4)
        area, _centroid, normal = shell_card.area_centroid_normal()
        areai = area[sub_idx]  # (m,)
        normali = normal[sub_idx].copy()  # (m, 3)

        # Override direction if nvector is specified on any of these rows
        if nvec_basic is not None:
            valid_indices = np.flatnonzero(valid)
            local_has_nvec = has_nvec[valid_indices]
            if np.any(local_has_nvec):
                # map global has_nvec indices to nvec_basic
                nvec_full = np.zeros((n_total, 3), dtype='float64')
                nvec_full[has_nvec] = nvec_basic
                normali[local_has_nvec] = nvec_full[valid_indices[local_has_nvec]]

        nc = base_nodes.shape[1]
        pi = p_per_elem[valid, :nc]  # (m, nc)
        W = _TRIA_MASS_W if nc == 3 else _QUAD_MASS_W
        # Consistent nodal pressure-area: (m, nc)
        f_mag = (pi @ W.T) * areai[:, np.newaxis]
        f_nodal = f_mag[:, :, np.newaxis] * normali[:, np.newaxis, :]  # (m, nc, 3)
        shell_nodal.append((base_nodes, f_nodal))

    return shell_nodal, handled


def _mean_pload4_pressure(pressure: np.ndarray) -> np.ndarray:
    """Computes the mean pressure per PLOAD4 row, treating NaN p2..p4 as p1."""
    p = pressure.copy()
    p1 = p[:, 0:1]
    p = np.where(np.isnan(p), p1, p)
    return p.mean(axis=1)


def get_pressure_array(model: BDF,
                       loadcase_id: int,
                       eids: np.ndarray,
                       fdtype: str='float64') -> np.ndarray:
    """
    Gets the centroidal pressure array over ``eids`` for ``loadcase_id``.

    Supports ``LOAD``, ``PLOAD2``, and ``PLOAD4`` cards.

    Parameters
    ----------
    model : BDF
        the vectorized BDF model
    loadcase_id : int
        the static load set ID
    eids : (nelements,) int ndarray
        element IDs to evaluate (need not be sorted)
    fdtype : str; default='float64'
        output float dtype

    Returns
    -------
    pressures : (nelements,) float ndarray
        accumulated centroidal pressure on each element in ``eids``

    """
    eids_arr = np.asarray(eids, dtype='int64')
    pressures = np.zeros(len(eids_arr), dtype=fdtype)
    if len(eids_arr) == 0:
        return pressures

    order = np.argsort(eids_arr)
    eids_sorted = eids_arr[order]

    reduced = get_reduced_static_loads(model, loadcase_id, filter_zero_scale_factors=True)
    for scale, card in reduced:
        if card.type == 'PLOAD2':
            row_p = np.repeat(card.pressure * scale, card.nelement)
            card_eids = card.element_ids
        elif card.type == 'PLOAD4':
            mean_p = _mean_pload4_pressure(card.pressure) * scale
            row_p = np.repeat(mean_p, card.nelement)
            card_eids = card.element_ids
        else:
            continue

        idx = np.searchsorted(eids_sorted, card_eids)
        valid = (idx < len(eids_sorted))
        valid[valid] = (eids_sorted[idx[valid]] == card_eids[valid])
        if np.any(valid):
            np.add.at(pressures, order[idx[valid]], row_p[valid])

    return pressures


def _resolve_p0(model: BDF, p0: int | np.ndarray | list[float]) -> np.ndarray:
    """Resolves reference point p0 (3-vector or GRID ID) to a basic (3,) float array."""
    if isinstance(p0, integer_types):
        node = model.grid.slice_card_by_node_id(int(p0))
        return node.xyz_cid0().reshape(3).astype('float64')
    p0_arr = np.asarray(p0, dtype='float64')
    if p0_arr.shape != (3,):
        raise ValueError(f'p0 must be a GRID ID or (3,) array, got {p0!r}')
    return p0_arr


def _transform_vectors_to_basic(model: BDF,
                                coord_ids: np.ndarray,
                                vecs: np.ndarray) -> np.ndarray:
    """Rotates (n, 3) vectors from their rectangular coordinate systems to basic."""
    out = vecs.astype('float64', copy=True)
    for cid in np.unique(coord_ids):
        if cid == 0:
            continue
        mask = (coord_ids == cid)
        R = model.coord.xyz_to_global_transform[int(cid)]  # (3, 3): v_basic = v_local @ R
        out[mask] = out[mask] @ R
    return out


def sum_forces_moments(model: BDF,
                       p0: int | np.ndarray | list[float],
                       loadcase_id: int,
                       include_grav: bool=False) -> tuple[np.ndarray, np.ndarray]:
    """
    Sums the resultant force and moment about reference point ``p0`` in the
    basic coordinate system for ``loadcase_id``.

    Parameters
    ----------
    model : BDF
        the vectorized BDF model
    p0 : int | (3,) float array-like
        reference point (GRID ID or basic XYZ coordinates)
    loadcase_id : int
        the static load set ID
    include_grav : bool; default=False
        include ``GRAV`` inertial loads (using ``mass_properties`` with WTMASS)

    Returns
    -------
    force : (3,) float64 ndarray
        resultant force in basic frame
    moment : (3,) float64 ndarray
        resultant moment about ``p0`` in basic frame

    """
    p0_xyz = _resolve_p0(model, p0)
    total_force = np.zeros(3, dtype='float64')
    total_moment = np.zeros(3, dtype='float64')

    grid_nids = model.grid.node_id
    grid_xyz = model.grid.xyz_cid0()

    reduced = get_reduced_static_loads(model, loadcase_id, filter_zero_scale_factors=True)
    for scale, card in reduced:
        ctype = card.type
        if ctype == 'FORCE':
            f = _transform_vectors_to_basic(
                model, card.coord_id, card.mag[:, np.newaxis] * card.xyz) * scale
            inode = np.searchsorted(grid_nids, card.node_id)
            r = grid_xyz[inode] - p0_xyz
            total_force += f.sum(axis=0)
            total_moment += np.cross(r, f).sum(axis=0)
        elif ctype in {'FORCE1', 'FORCE2'}:
            fm = card.sum_forces_moments() * scale
            f = fm[:, :3]
            inode = np.searchsorted(grid_nids, card.node_id)
            r = grid_xyz[inode] - p0_xyz
            total_force += f.sum(axis=0)
            total_moment += np.cross(r, f).sum(axis=0)
        elif ctype == 'MOMENT':
            m = _transform_vectors_to_basic(
                model, card.coord_id, card.mag[:, np.newaxis] * card.xyz) * scale
            total_moment += m.sum(axis=0)
        elif ctype in {'MOMENT1', 'MOMENT2'}:
            fm = card.sum_forces_moments() * scale
            total_moment += fm[:, 3:].sum(axis=0)
        elif ctype in {'PLOAD', 'PLOAD1', 'PLOAD2'}:
            # card.sum_forces_moments() returns [Fx, Fy, Fz, Mx0, My0, Mz0] about origin
            fm = card.sum_forces_moments() * scale
            f = fm[:, :3].sum(axis=0)
            m0 = fm[:, 3:].sum(axis=0)
            # Shift moment from origin to p0: M_p0 = M_0 - p0 x F
            total_force += f
            total_moment += m0 - np.cross(p0_xyz, f)
        elif ctype == 'PLOAD4':
            shell_nodal, handled = _pload4_shell_nodal_forces(model, card, scale)
            for base_nodes, f_nodal in shell_nodal:
                nc = base_nodes.shape[1]
                for col in range(nc):
                    inode = np.searchsorted(grid_nids, base_nodes[:, col])
                    r = grid_xyz[inode] - p0_xyz
                    fc = f_nodal[:, col, :]
                    total_force += fc.sum(axis=0)
                    total_moment += np.cross(r, fc).sum(axis=0)
            if not np.all(handled):
                fm = card.sum_forces_moments() * scale
                unhandled = ~handled
                f = fm[unhandled, :3].sum(axis=0)
                m0 = fm[unhandled, 3:].sum(axis=0)
                total_force += f
                total_moment += m0 - np.cross(p0_xyz, f)
        elif ctype == 'GRAV' and include_grav:
            _, mass, com, _ = mass_properties(model, sym_axis='no')
            mass_total = mass.sum()
            if mass_total != 0.0:
                cg = (mass[:, np.newaxis] * com).sum(axis=0) / mass_total
                g_vecs = _transform_vectors_to_basic(
                    model, card.coord_id, card.scale[:, np.newaxis] * card.N) * scale
                g_total = g_vecs.sum(axis=0)
                f_grav = mass_total * g_total
                total_force += f_grav
                total_moment += np.cross(cg - p0_xyz, f_grav)

    return total_force, total_moment


def get_forces_moments_array(
    model: BDF,
    loadcase_id: int,
    fdtype: str='float64',
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Assembles per-GRID ``(forces, moments, spcd)`` arrays of shape ``(ngrid, 3)``
    in the basic coordinate system, ordered by ``model.grid.node_id``.

    Supports ``LOAD``, ``FORCE``, ``FORCE1``, ``FORCE2``, ``MOMENT``,
    ``MOMENT1``, ``MOMENT2``, ``PLOAD``, ``PLOAD2``, ``PLOAD4``, and ``SPCD``.
    """
    grid_nids = model.grid.node_id
    ngrid = len(grid_nids)
    forces = np.zeros((ngrid, 3), dtype=fdtype)
    moments = np.zeros((ngrid, 3), dtype=fdtype)
    spcd = np.zeros((ngrid, 3), dtype=fdtype)
    if ngrid == 0:
        return forces, moments, spcd

    reduced = get_reduced_static_loads(model, loadcase_id, filter_zero_scale_factors=True)
    for scale, card in reduced:
        ctype = card.type
        if ctype == 'FORCE':
            f = _transform_vectors_to_basic(
                model, card.coord_id, card.mag[:, np.newaxis] * card.xyz) * scale
            inode = np.searchsorted(grid_nids, card.node_id)
            np.add.at(forces, inode, f)
        elif ctype in {'FORCE1', 'FORCE2'}:
            fm = card.sum_forces_moments() * scale
            inode = np.searchsorted(grid_nids, card.node_id)
            np.add.at(forces, inode, fm[:, :3])
        elif ctype == 'MOMENT':
            m = _transform_vectors_to_basic(
                model, card.coord_id, card.mag[:, np.newaxis] * card.xyz) * scale
            inode = np.searchsorted(grid_nids, card.node_id)
            np.add.at(moments, inode, m)
        elif ctype in {'MOMENT1', 'MOMENT2'}:
            fm = card.sum_forces_moments() * scale
            inode = np.searchsorted(grid_nids, card.node_id)
            np.add.at(moments, inode, fm[:, 3:])
        elif ctype == 'PLOAD':
            fm = card.sum_forces_moments() * scale
            f_elem = fm[:, :3]
            for row_nodes, fi in zip(card.node_id, f_elem):
                pos = row_nodes[row_nodes > 0]
                if len(pos):
                    inode = np.searchsorted(grid_nids, pos)
                    np.add.at(forces, inode, fi / len(pos))
        elif ctype == 'PLOAD2':
            fm = card.sum_forces_moments() * scale
            f_elem = fm[:, :3]
            eids = card.element_ids
            for shell_card in (model.ctria3, model.cquad4, model.ctria6,
                               model.cquad8, model.ctriar, model.cquadr):
                if shell_card.n == 0:
                    continue
                idx = np.searchsorted(shell_card.element_id, eids)
                valid = idx < shell_card.n
                valid[valid] = (shell_card.element_id[idx[valid]] == eids[valid])
                if not np.any(valid):
                    continue
                base_nodes = shell_card.base_nodes[idx[valid]]
                n_corner = base_nodes.shape[1]
                f_per_node = f_elem[valid] / n_corner
                for col in range(n_corner):
                    inode = np.searchsorted(grid_nids, base_nodes[:, col])
                    np.add.at(forces, inode, f_per_node)
        elif ctype == 'PLOAD4':
            shell_nodal, _handled = _pload4_shell_nodal_forces(model, card, scale)
            for base_nodes, f_nodal in shell_nodal:
                nc = base_nodes.shape[1]
                for col in range(nc):
                    inode = np.searchsorted(grid_nids, base_nodes[:, col])
                    np.add.at(forces, inode, f_nodal[:, col, :])
        elif ctype == 'SPCD':
            inode = np.searchsorted(grid_nids, card.nodes)
            for idx_n, comp, val in zip(inode, card.components, card.enforced * scale):
                for ch in str(comp):
                    if ch in {'1', '2', '3'}:
                        spcd[idx_n, int(ch) - 1] += val

    return forces, moments, spcd
