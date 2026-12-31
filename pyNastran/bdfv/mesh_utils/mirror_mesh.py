# coding: utf-8
"""
Vectorized BDF mirroring for ``pyNastran.bdfv``.

This file defines:
  - model, nid_offset, eid_offset = bdf_mirror(
        bdf_filename, plane='xz', log=None, debug=True, keep_ids=True, is_aero=True)
  - model, mirror_model, nid_offset, eid_offset = bdf_mirror_plane(
        bdf_filename, plane, mirror_model=None, log=None, debug=True, use_nid_offset=True)
  - model, nid_offset, eid_offset = write_bdf_symmetric(
        bdf_filename, out_filename=None, encoding=None,
        size=8, is_double=False,
        enddata=None, close=True, plane='xz', log=None)
"""
from __future__ import annotations
from io import StringIO, IOBase
from typing import Optional, Any, TYPE_CHECKING
import numpy as np

from pyNastran.bdfv.bdf import BDF
if TYPE_CHECKING:  # pragma: no cover
    from cpylog import SimpleLogger
    from pyNastran.utils import PathLike
    from pyNastran.nptyping_interface import NDArray33float


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def bdf_mirror(bdf_filename: PathLike | StringIO | BDF,
               plane: str='xz',
               log: Optional[SimpleLogger]=None,
               debug: bool=True,
               keep_ids: bool=True,
               is_aero: bool=True) -> tuple[BDF, int, int]:
    """
    Mirrors a vectorized BDF model in-place about a coordinate symmetry plane.

    Parameters
    ----------
    bdf_filename : PathLike | StringIO | BDF
        PathLike | StringIO : the bdf filename or StringIO
        BDF : the vectorized BDF model object
    plane : str; {'xy', 'yz', 'xz'}; default='xz'
        the plane to mirror about:
          - 'xz' : flip Y (+y / -y)
          - 'yz' : flip X (+x / -x)
          - 'xy' : flip Z (+z / -z)
    log : SimpleLogger | None; default=None
        the logger
    debug : bool | str; default=True
        debug flag (True=debug, False=warning, info, error)
    keep_ids : bool; default=True
        if True, keep original IDs and offset mirrored IDs by nid_offset/eid_offset
    is_aero : bool; default=True
        if True, mirror aerodynamic cards (AEROS, CAERO1/2, SPLINE1, SET1, AELIST, AESURF)

    Returns
    -------
    model : BDF
        the mirrored vectorized BDF model object
    nid_offset : int
        the node ID offset applied to mirrored nodes
    eid_offset : int
        the element ID offset applied to mirrored elements
    """
    model = _get_bdf_model(bdf_filename, log=log, debug=debug)
    iy, plane_sorted = _plane_to_iy(plane)
    origin = np.zeros(3, dtype='float64')
    normal = np.zeros(3, dtype='float64')
    normal[iy] = 1.0
    R = np.eye(3, dtype='float64')
    R[iy, iy] = -1.0

    nid_offset = _mirror_nodes(model, model, origin, normal, use_nid_offset=True)
    eid_offset = _mirror_elements(
        model, model, nid_offset, origin, normal, R,
        use_eid_offset=True, plane=plane_sorted)
    _mirror_loads(model, model, nid_offset, eid_offset, R)
    _mirror_constraints(model, model, nid_offset)
    if is_aero:
        _mirror_aero(model, model, nid_offset, plane=plane_sorted)

    model.setup(run_geom_check=True)
    return model, nid_offset, eid_offset


def bdf_mirror_plane(bdf_filename: PathLike | StringIO | BDF,
                     plane: NDArray33float,
                     mirror_model: Optional[BDF]=None,
                     log: Optional[SimpleLogger]=None,
                     debug: bool=True,
                     use_nid_offset: bool=True) -> tuple[BDF, BDF, int, int]:
    """
    Mirrors a vectorized BDF model about an arbitrary plane defined by 3 points.

    Parameters
    ----------
    bdf_filename : PathLike | StringIO | BDF
        the input BDF filename, StringIO, or vectorized BDF object
    plane : (3, 3) float ndarray
        3 points defining the mirror plane: ``[origin, p2, p3]``.
        The plane passes through ``origin`` with normal ``(p2 - origin) x (p3 - origin)``.
    mirror_model : BDF | None; default=None
        target BDF to receive the mirrored entities. If None, a new BDF is created.
        Pass ``mirror_model=model`` to mirror in-place.
    log : SimpleLogger | None; default=None
        the logger
    debug : bool | str; default=True
        debug flag
    use_nid_offset : bool; default=True
        whether to offset mirrored node IDs by ``nid_offset``

    Returns
    -------
    model : BDF
        the original BDF model
    mirror_model : BDF
        the BDF model containing the mirrored entities
    nid_offset : int
        the node ID offset applied to mirrored nodes
    eid_offset : int
        the element ID offset applied to mirrored elements
    """
    model = _get_bdf_model(bdf_filename, log=log, debug=debug)
    in_place = mirror_model is model
    if mirror_model is None:
        mirror_model = BDF(debug=debug, log=log)

    plane_arr = np.asarray(plane, dtype='float64')
    if plane_arr.shape != (3, 3):
        raise ValueError(f'plane must have shape (3, 3), got {plane_arr.shape}')
    origin = plane_arr[0, :]
    n_vec = np.cross(plane_arr[1, :] - origin, plane_arr[2, :] - origin)
    n_norm = np.linalg.norm(n_vec)
    if n_norm == 0.0:
        raise ValueError('plane points are collinear; normal vector has zero length')
    normal = n_vec / n_norm
    R = np.eye(3, dtype='float64') - 2.0 * np.outer(normal, normal)

    nid_offset = _mirror_nodes(model, mirror_model, origin, normal,
                               use_nid_offset=use_nid_offset)
    eid_offset = _mirror_elements(
        model, mirror_model, nid_offset, origin, normal, R,
        use_eid_offset=True, plane=None)
    _mirror_loads(model, mirror_model, nid_offset, eid_offset, R)
    _mirror_constraints(model, mirror_model, nid_offset)

    mirror_model.setup(run_geom_check=in_place)
    return model, mirror_model, nid_offset, eid_offset


def write_bdf_symmetric(bdf_filename: PathLike | StringIO | BDF,
                        out_filename: Optional[PathLike | IOBase]=None,
                        encoding: Optional[str]=None,
                        size: int=8,
                        is_double: bool=False,
                        enddata: Optional[bool]=None,
                        close: bool=True,
                        plane: str='xz',
                        log: Optional[SimpleLogger]=None,
                        debug: bool=True) -> tuple[BDF, int, int]:
    """
    Mirrors a vectorized BDF model about a symmetry plane and writes it to disk.

    Parameters
    ----------
    bdf_filename : PathLike | StringIO | BDF
        input BDF path, StringIO, or vectorized BDF object
    out_filename : PathLike | IOBase | None; default=None
        output BDF filename or file-like object
    encoding : str | None; default=None
        file encoding
    size : int; {8, 16}; default=8
        BDF field width
    is_double : bool; default=False
        whether to write double-precision (16-char D-format) floats
    enddata : bool | None; default=None
        whether to write ENDDATA
    close : bool; default=True
        whether to close ``out_filename`` after writing
    plane : str; {'xy', 'yz', 'xz'}; default='xz'
        symmetry plane
    log : SimpleLogger | None; default=None
        logger
    debug : bool; default=True
        debug flag

    Returns
    -------
    model : BDF
        the mirrored vectorized BDF model
    nid_offset : int
        the node ID offset
    eid_offset : int
        the element ID offset
    """
    model, nid_offset, eid_offset = bdf_mirror(
        bdf_filename, plane=plane, log=log, debug=debug)
    model.write_bdf(
        out_filename=out_filename, encoding=encoding,
        size=size, is_double=is_double,
        interspersed=False, enddata=enddata, close=close)
    return model, nid_offset, eid_offset


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

def _get_bdf_model(bdf_filename: PathLike | StringIO | BDF,
                   log: Optional[SimpleLogger]=None,
                   debug: bool=True) -> BDF:
    """Loads a vectorized BDF model or ensures an existing one is parsed."""
    if isinstance(bdf_filename, BDF):
        model = bdf_filename
        model.setup(run_geom_check=False)
    else:
        model = BDF(log=log, debug=debug)
        model.read_bdf(bdf_filename)
    return model


def _plane_to_iy(plane: str) -> tuple[int, str]:
    """Maps a symmetry plane string ('xz', 'yz', 'xy') to flipped axis index."""
    plane_clean = plane.strip().lower()
    plane_sorted = ''.join(sorted(set(plane_clean)))
    if plane_sorted == 'yz':
        iy = 0
    elif plane_sorted == 'xz':
        iy = 1
    elif plane_sorted == 'xy':
        iy = 2
    else:
        raise NotImplementedError(
            f"plane={plane!r} and must be 'yz', 'xz', or 'xy'.")
    return iy, plane_sorted


def _reflect_points(xyz: np.ndarray,
                    origin: np.ndarray,
                    normal: np.ndarray) -> np.ndarray:
    """Reflects ``(N, 3)`` points across the plane ``(origin, normal)``."""
    d = (xyz - origin) @ normal
    return xyz - 2.0 * d[:, np.newaxis] * normal[np.newaxis, :]


def _reflect_vectors(vec: np.ndarray, R: np.ndarray) -> np.ndarray:
    """Reflects ``(N, 3)`` vectors by reflection matrix ``R`` (preserving NaNs)."""
    out = vec.copy()
    if out.size == 0:
        return out
    finite = np.all(np.isfinite(out), axis=1)
    if np.any(finite):
        out[finite] = out[finite] @ R.T
    return out


def _offset_ids(arr: np.ndarray, offset: int) -> np.ndarray:
    """Adds ``offset`` to all strictly positive IDs in ``arr``."""
    out = arr.copy()
    if offset == 0 or out.size == 0:
        return out
    mask = out > 0
    out[mask] += offset
    return out


def _append_card_arrays(card: Any,
                        arrays: dict[str, np.ndarray],
                        n_new: int) -> None:
    """
    Appends (or sets, if empty) vectorized arrays on a ``bdfv`` card in-place.

    This avoids calling card-specific ``_save()`` methods whose append behavior
    varies across card classes in ``pyNastran.bdfv``.
    """
    if n_new == 0:
        return
    if card.n == 0:
        for attr, arr in arrays.items():
            setattr(card, attr, arr)
        if hasattr(card, 'ifile_iline'):
            card.ifile_iline = np.column_stack([
                np.zeros(n_new, dtype='int32'),
                np.full(n_new, -1, dtype='int32'),
            ])
        card.n = n_new
    else:
        for attr, arr in arrays.items():
            old = getattr(card, attr)
            merged = np.concatenate([old, arr], axis=0)
            setattr(card, attr, merged)
        if hasattr(card, 'ifile_iline'):
            old_ifile_iline = card.ifile_iline
            new_ifile_iline = np.column_stack([
                np.zeros(n_new, dtype='int32'),
                np.full(n_new, -1, dtype='int32'),
            ])
            if old_ifile_iline is not None and len(old_ifile_iline) == card.n:
                card.ifile_iline = np.vstack([old_ifile_iline, new_ifile_iline])
            else:
                card.ifile_iline = np.column_stack([
                    np.zeros(card.n + n_new, dtype='int32'),
                    np.full(card.n + n_new, -1, dtype='int32'),
                ])
        card.n += n_new
    if hasattr(card, '_is_sorted'):
        card._is_sorted = False


def _get_nid_offset(model: BDF, use_nid_offset: bool) -> int:
    """Computes the maximum node/spoint/epoint ID in ``model``."""
    if not use_nid_offset:
        return 0
    nid_offset = 0
    if model.grid.n > 0:
        nid_offset = max(nid_offset, int(model.grid.node_id.max()))
    if model.spoint.n > 0:
        nid_offset = max(nid_offset, int(model.spoint.ids.max()))
    if model.epoint.n > 0:
        nid_offset = max(nid_offset, int(model.epoint.ids.max()))
    return nid_offset


def _get_eid_offset(model: BDF, use_eid_offset: bool) -> int:
    """Computes the maximum element ID across all element, mass, rigid, and plot cards."""
    if not use_eid_offset:
        return 0
    eid_offset = 0
    card_lists = (
        list(model.element_cards)
        + list(model.rigid_element_cards)
        + list(model.plot_element_cards)
        + [model.conm1, model.conm2,
           model.cmass1, model.cmass2, model.cmass3, model.cmass4]
    )
    seen = set()
    for card in card_lists:
        if id(card) in seen or card.n == 0:
            continue
        seen.add(id(card))
        if hasattr(card, 'element_id') and len(card.element_id) > 0:
            eid_offset = max(eid_offset, int(card.element_id.max()))
    return eid_offset


def _get_cid_offset(model: BDF) -> int:
    """Computes the maximum coordinate system ID (0 if only basic coord exists)."""
    if model.coord.n <= 1:
        return 0
    return int(model.coord.coord_id.max())


# ---------------------------------------------------------------------------
# Node mirroring
# ---------------------------------------------------------------------------

def _mirror_nodes(model: BDF,
                  mirror_model: BDF,
                  origin: np.ndarray,
                  normal: np.ndarray,
                  use_nid_offset: bool=True) -> int:
    """Mirrors GRID, SPOINT, and EPOINT cards in basic coordinates."""
    nid_offset = _get_nid_offset(model, use_nid_offset)

    if model.grid.n > 0:
        grid = model.grid
        xyz_cid0 = grid.xyz_cid0().copy()
        xyz2 = _reflect_points(xyz_cid0, origin, normal)
        n_new = grid.n
        nid2 = grid.node_id + nid_offset
        cp2 = np.zeros(n_new, dtype=grid.cp.dtype)
        cd2 = grid.cd.copy()
        ps2 = grid.ps.copy()
        seid2 = grid.seid.copy()

        target_grid = mirror_model.grid
        _append_card_arrays(target_grid, {
            'node_id': nid2,
            'xyz': xyz2,
            '_xyz_cid0': xyz2.copy(),
            'cp': cp2,
            'cd': cd2,
            'ps': ps2,
            'seid': seid2,
        }, n_new)
        target_grid.sort()

    if model.spoint.n > 0:
        spoint2 = model.spoint.ids + nid_offset
        target_spoint = mirror_model.spoint
        if target_spoint.n == 0:
            target_spoint.ids = spoint2
            target_spoint.n = len(spoint2)
        else:
            target_spoint.ids = np.hstack([target_spoint.ids, spoint2])
            target_spoint.n = len(target_spoint.ids)
        target_spoint._sort()

    if model.epoint.n > 0:
        epoint2 = model.epoint.ids + nid_offset
        target_epoint = mirror_model.epoint
        if target_epoint.n == 0:
            target_epoint.ids = epoint2
            target_epoint.n = len(epoint2)
        else:
            target_epoint.ids = np.hstack([target_epoint.ids, epoint2])
            target_epoint.n = len(target_epoint.ids)
        target_epoint._sort()

    return nid_offset


# ---------------------------------------------------------------------------
# Element mirroring
# ---------------------------------------------------------------------------

# Node-flip permutations to maintain outward normals (shells) and positive
# Jacobians / volumes (solids) after reflection (det(R) = -1).
_SHELL_NODE_PERMS: dict[tuple[str, int], list[int]] = {
    ('CTRIA3', 3): [0, 2, 1],
    ('CTRIAR', 3): [0, 2, 1],
    ('CTRIA6', 3): [0, 2, 1],
    ('CTRIA6', 6): [0, 2, 1, 5, 4, 3],
    ('CQUAD4', 4): [0, 3, 2, 1],
    ('CQUADR', 4): [0, 3, 2, 1],
    ('CQUAD8', 4): [0, 3, 2, 1],
    ('CQUAD8', 8): [0, 3, 2, 1, 7, 6, 5, 4],
    ('CSHEAR', 4): [0, 3, 2, 1],
}

_SOLID_NODE_PERMS: dict[tuple[str, int], list[int]] = {
    ('CTETRA', 4): [2, 1, 0, 3],
    ('CTETRA', 10): [2, 1, 0, 3, 5, 4, 6, 9, 8, 7],
    ('CPENTA', 6): [2, 1, 0, 5, 4, 3],
    ('CPENTA', 15): [2, 1, 0, 5, 4, 3, 7, 6, 8, 11, 10, 9, 13, 12, 14],
    ('CPYRAM', 5): [3, 2, 1, 0, 4],
    ('CPYRAM', 13): [3, 2, 1, 0, 4, 7, 6, 5, 8, 12, 11, 10, 9],
    ('CHEXA', 8): [3, 2, 1, 0, 7, 6, 5, 4],
    ('CHEXA', 20): [
        3, 2, 1, 0,
        7, 6, 5, 4,
        10, 9, 8, 11,
        15, 14, 13, 12,
        18, 17, 16, 19,
    ],
}


def _mirror_elements(model: BDF,
                     mirror_model: BDF,
                     nid_offset: int,
                     origin: np.ndarray,
                     normal: np.ndarray,
                     R: np.ndarray,
                     use_eid_offset: bool=True,
                     plane: Optional[str]='xz') -> int:
    """Mirrors all structural, mass, rigid, and plot elements."""
    eid_offset = _get_eid_offset(model, use_eid_offset)

    _mirror_shells(model, mirror_model, nid_offset, eid_offset)
    _mirror_solids(model, mirror_model, nid_offset, eid_offset)
    _mirror_1d_elements(model, mirror_model, nid_offset, eid_offset, origin, normal, R, plane=plane)
    _mirror_springs_dampers(model, mirror_model, nid_offset, eid_offset)
    _mirror_masses(model, mirror_model, nid_offset, eid_offset, origin, normal, R)
    _mirror_rigid_elements(model, mirror_model, nid_offset, eid_offset)
    _mirror_plotels(model, mirror_model, nid_offset, eid_offset)

    return eid_offset


def _mirror_shells(model: BDF,
                   mirror_model: BDF,
                   nid_offset: int,
                   eid_offset: int) -> None:
    """Mirrors CTRIA3, CTRIA6, CTRIAR, CQUAD4, CQUAD8, CQUADR, CSHEAR."""
    for attr in ('ctria3', 'ctria6', 'ctriar', 'cquad4', 'cquad8', 'cquadr'):
        card = getattr(model, attr)
        if card.n == 0:
            continue
        target = getattr(mirror_model, attr)
        n = card.n
        nnode = card.nodes.shape[1]
        perm = _SHELL_NODE_PERMS[(card.type, nnode)]
        nodes2 = _offset_ids(card.nodes, nid_offset)[:, perm]

        t_perm = perm[:card.T.shape[1]]
        T2 = card.T[:, t_perm].copy()

        _append_card_arrays(target, {
            'element_id': card.element_id + eid_offset,
            'property_id': card.property_id.copy(),
            'nodes': nodes2,
            'mcid': card.mcid.copy(),
            'theta': card.theta.copy(),
            'zoffset': card.zoffset.copy(),
            'tflag': card.tflag.copy(),
            'T': T2,
        }, n)

    if model.cshear.n > 0:
        card = model.cshear
        target = mirror_model.cshear
        perm = _SHELL_NODE_PERMS[('CSHEAR', 4)]
        nodes2 = _offset_ids(card.nodes, nid_offset)[:, perm]
        _append_card_arrays(target, {
            'element_id': card.element_id + eid_offset,
            'property_id': card.property_id.copy(),
            'nodes': nodes2,
        }, card.n)


def _mirror_solids(model: BDF,
                   mirror_model: BDF,
                   nid_offset: int,
                   eid_offset: int) -> None:
    """Mirrors CTETRA (4/10), CPENTA (6/15), CPYRAM (5/13), CHEXA (8/20)."""
    for attr in ('ctetra', 'cpenta', 'cpyram', 'chexa'):
        card = getattr(model, attr)
        if card.n == 0:
            continue
        target = getattr(mirror_model, attr)
        nnode = card.nodes.shape[1]
        perm = _SOLID_NODE_PERMS[(card.type, nnode)]
        nodes2 = _offset_ids(card.nodes, nid_offset)[:, perm]
        _append_card_arrays(target, {
            'element_id': card.element_id + eid_offset,
            'property_id': card.property_id.copy(),
            'nodes': nodes2,
        }, card.n)


def _mirror_1d_elements(model: BDF,
                        mirror_model: BDF,
                        nid_offset: int,
                        eid_offset: int,
                        origin: np.ndarray,
                        normal: np.ndarray,
                        R: np.ndarray,
                        plane: Optional[str]='xz') -> None:
    """Mirrors CROD, CONROD, CTUBE, CBAR, CBEAM, CBUSH, CBUSH1D, CGAP, CFAST."""
    for attr in ('crod', 'ctube'):
        card = getattr(model, attr)
        if card.n == 0:
            continue
        target = getattr(mirror_model, attr)
        _append_card_arrays(target, {
            'element_id': card.element_id + eid_offset,
            'property_id': card.property_id.copy(),
            'nodes': _offset_ids(card.nodes, nid_offset),
        }, card.n)

    if model.conrod.n > 0:
        card = model.conrod
        _append_card_arrays(mirror_model.conrod, {
            'element_id': card.element_id + eid_offset,
            'material_id': card.material_id.copy(),
            'nodes': _offset_ids(card.nodes, nid_offset),
            'A': card.A.copy(),
            'J': card.J.copy(),
            'c': card.c.copy(),
            'nsm': card.nsm.copy(),
        }, card.n)

    if model.cbar.n > 0:
        card = model.cbar
        x2 = _reflect_vectors(card.x, R)
        wa2 = card.wa.copy()
        wb2 = card.wb.copy()
        # Reflect wa/wb when expressed in global/basic coordinates (OFFT char 1/2 == 'G')
        is_global_a = np.array([len(o) >= 2 and o[1] == 'G' for o in card.offt], dtype=bool)
        is_global_b = np.array([len(o) >= 3 and o[2] == 'G' for o in card.offt], dtype=bool)
        if np.any(is_global_a):
            wa2[is_global_a] = _reflect_vectors(wa2[is_global_a], R)
        if np.any(is_global_b):
            wb2[is_global_b] = _reflect_vectors(wb2[is_global_b], R)

        _append_card_arrays(mirror_model.cbar, {
            'element_id': card.element_id + eid_offset,
            'property_id': card.property_id.copy(),
            'nodes': _offset_ids(card.nodes, nid_offset),
            'offt': card.offt.copy(),
            'g0': _offset_ids(card.g0, nid_offset),
            'x': x2,
            'pa': card.pa.copy(),
            'pb': card.pb.copy(),
            'wa': wa2,
            'wb': wb2,
        }, card.n)

    if model.cbeam.n > 0:
        card = model.cbeam
        x2 = _reflect_vectors(card.x, R)
        wa2 = card.wa.copy()
        wb2 = card.wb.copy()
        is_global_a = np.array([len(o) >= 2 and o[1] == 'G' for o in card.offt], dtype=bool)
        is_global_b = np.array([len(o) >= 3 and o[2] == 'G' for o in card.offt], dtype=bool)
        if np.any(is_global_a):
            wa2[is_global_a] = _reflect_vectors(wa2[is_global_a], R)
        if np.any(is_global_b):
            wb2[is_global_b] = _reflect_vectors(wb2[is_global_b], R)

        _append_card_arrays(mirror_model.cbeam, {
            'element_id': card.element_id + eid_offset,
            'property_id': card.property_id.copy(),
            'nodes': _offset_ids(card.nodes, nid_offset),
            'offt': card.offt.copy(),
            'bit': card.bit.copy(),
            'g0': _offset_ids(card.g0, nid_offset),
            'x': x2,
            'pa': card.pa.copy(),
            'pb': card.pb.copy(),
            'wa': wa2,
            'wb': wb2,
            'sa': card.sa.copy(),
            'sb': card.sb.copy(),
        }, card.n)

    if model.cbush.n > 0:
        card = model.cbush
        x2 = _reflect_vectors(card.x, R)
        cid2 = card.coord_id.copy()
        ocid2 = card.ocid.copy()
        ocid_offset2 = card.ocid_offset.copy()

        # Mirror local CBUSH element coordinate systems (cid > 0) when plane is axis-aligned
        pos_cid = cid2 > 0
        if np.any(pos_cid) and plane is not None:
            cid_offset = _get_cid_offset(model)
            cbush_cids = {int(c) for c in cid2[pos_cid]}
            _asymmetrically_mirror_coords(
                model, mirror_model, cbush_cids, cid_offset, plane=plane)
            cid2[pos_cid] += cid_offset

        # Mirror spring-damper offset si (ocid == 0 in basic; ocid > 0 transformed to basic)
        is_ocid0 = ocid2 == 0
        if np.any(is_ocid0):
            ocid_offset2[is_ocid0] = _reflect_vectors(ocid_offset2[is_ocid0], R)
        pos_ocid = ocid2 > 0
        if np.any(pos_ocid):
            coord = model.coord
            icid = np.searchsorted(coord.coord_id, ocid2[pos_ocid])
            si_local = ocid_offset2[pos_ocid]
            finite = np.all(np.isfinite(si_local), axis=1)
            if np.any(finite):
                si_basic = np.einsum('ni,nij->nj', si_local[finite], coord.T[icid[finite]])
                si_local[finite] = si_basic @ R.T
            ocid_offset2[pos_ocid] = si_local
            ocid2[pos_ocid] = 0

        _append_card_arrays(mirror_model.cbush, {
            'element_id': card.element_id + eid_offset,
            'property_id': card.property_id.copy(),
            'nodes': _offset_ids(card.nodes, nid_offset),
            'x': x2,
            'g0': _offset_ids(card.g0, nid_offset),
            's': card.s.copy(),
            'coord_id': cid2,
            'ocid': ocid2,
            'ocid_offset': ocid_offset2,
        }, card.n)

    if model.cbush1d.n > 0:
        card = model.cbush1d
        _append_card_arrays(mirror_model.cbush1d, {
            'element_id': card.element_id + eid_offset,
            'property_id': card.property_id.copy(),
            'nodes': _offset_ids(card.nodes, nid_offset),
            'coord_id': card.coord_id.copy(),
        }, card.n)

    if model.cgap.n > 0:
        card = model.cgap
        _append_card_arrays(mirror_model.cgap, {
            'element_id': card.element_id + eid_offset,
            'property_id': card.property_id.copy(),
            'nodes': _offset_ids(card.nodes, nid_offset),
            'coord_id': card.coord_id.copy(),
            'x': _reflect_vectors(card.x, R),
            'g0': _offset_ids(card.g0, nid_offset),
        }, card.n)

    if model.cfast.n > 0:
        card = model.cfast
        fastener_xyz2 = card.fastener_xyz.copy()
        finite = np.all(np.isfinite(fastener_xyz2), axis=1)
        if np.any(finite):
            fastener_xyz2[finite] = _reflect_points(fastener_xyz2[finite], origin, normal)
        _append_card_arrays(mirror_model.cfast, {
            'element_id': card.element_id + eid_offset,
            'property_id': card.property_id.copy(),
            'nodes': _offset_ids(card.nodes, nid_offset),
            'fast_type': card.fast_type.copy(),
            'ids': card.ids.copy(),
            'fastener_node': _offset_ids(card.fastener_node, nid_offset),
            'fastener_xyz': fastener_xyz2,
        }, card.n)


def _mirror_springs_dampers(model: BDF,
                            mirror_model: BDF,
                            nid_offset: int,
                            eid_offset: int) -> None:
    """Mirrors CELAS1-4, CDAMP1-5, and CVISC."""
    if model.celas1.n > 0:
        card = model.celas1
        _append_card_arrays(mirror_model.celas1, {
            'element_id': card.element_id + eid_offset,
            'property_id': card.property_id.copy(),
            'nodes': _offset_ids(card.nodes, nid_offset),
            'components': card.components.copy(),
        }, card.n)

    if model.celas2.n > 0:
        card = model.celas2
        _append_card_arrays(mirror_model.celas2, {
            'element_id': card.element_id + eid_offset,
            'nodes': _offset_ids(card.nodes, nid_offset),
            'components': card.components.copy(),
            'k': card.k.copy(),
            'ge': card.ge.copy(),
            's': card.s.copy(),
        }, card.n)

    if model.celas3.n > 0:
        card = model.celas3
        _append_card_arrays(mirror_model.celas3, {
            'element_id': card.element_id + eid_offset,
            'property_id': card.property_id.copy(),
            'spoints': _offset_ids(card.spoints, nid_offset),
        }, card.n)

    if model.celas4.n > 0:
        card = model.celas4
        _append_card_arrays(mirror_model.celas4, {
            'element_id': card.element_id + eid_offset,
            'k': card.k.copy(),
            'spoints': _offset_ids(card.spoints, nid_offset),
        }, card.n)

    if model.cdamp1.n > 0:
        card = model.cdamp1
        _append_card_arrays(mirror_model.cdamp1, {
            'element_id': card.element_id + eid_offset,
            'property_id': card.property_id.copy(),
            'nodes': _offset_ids(card.nodes, nid_offset),
            'components': card.components.copy(),
        }, card.n)

    if model.cdamp2.n > 0:
        card = model.cdamp2
        _append_card_arrays(mirror_model.cdamp2, {
            'element_id': card.element_id + eid_offset,
            'nodes': _offset_ids(card.nodes, nid_offset),
            'components': card.components.copy(),
            'b': card.b.copy(),
        }, card.n)

    if model.cdamp3.n > 0:
        card = model.cdamp3
        _append_card_arrays(mirror_model.cdamp3, {
            'element_id': card.element_id + eid_offset,
            'property_id': card.property_id.copy(),
            'spoints': _offset_ids(card.spoints, nid_offset),
        }, card.n)

    if model.cdamp4.n > 0:
        card = model.cdamp4
        _append_card_arrays(mirror_model.cdamp4, {
            'element_id': card.element_id + eid_offset,
            'b': card.b.copy(),
            'spoints': _offset_ids(card.spoints, nid_offset),
        }, card.n)

    if model.cdamp5.n > 0:
        card = model.cdamp5
        _append_card_arrays(mirror_model.cdamp5, {
            'element_id': card.element_id + eid_offset,
            'property_id': card.property_id.copy(),
            'nodes': _offset_ids(card.nodes, nid_offset),
        }, card.n)

    if model.cvisc.n > 0:
        card = model.cvisc
        _append_card_arrays(mirror_model.cvisc, {
            'element_id': card.element_id + eid_offset,
            'property_id': card.property_id.copy(),
            'nodes': _offset_ids(card.nodes, nid_offset),
        }, card.n)


def _mirror_masses(model: BDF,
                   mirror_model: BDF,
                   nid_offset: int,
                   eid_offset: int,
                   origin: np.ndarray,
                   normal: np.ndarray,
                   R: np.ndarray) -> None:
    """
    Mirrors CONM2, CONM1, CMASS1, CMASS2, CMASS3, CMASS4.

    For CONM2, the offset vector ``X`` is reflected across the plane and the
    3x3 inertia tensor ``I`` transforms as ``R @ I @ R.T`` (which flips the
    appropriate off-diagonal inertia products ``I21``, ``I31``, ``I32`` so that
    total mirrored inertia is exactly symmetric).
    """
    if model.conm2.n > 0:
        card = model.conm2
        n = card.n
        cid = card.coord_id.copy()
        X = card.xyz_offset.copy()
        I = card.inertia.copy()

        # Build (n, 3, 3) symmetric inertia matrices
        I_mat = np.zeros((n, 3, 3), dtype='float64')
        I_mat[:, 0, 0] = I[:, 0]  # I11
        I_mat[:, 1, 0] = I[:, 1]  # I21
        I_mat[:, 0, 1] = I[:, 1]
        I_mat[:, 1, 1] = I[:, 2]  # I22
        I_mat[:, 2, 0] = I[:, 3]  # I31
        I_mat[:, 0, 2] = I[:, 3]
        I_mat[:, 2, 1] = I[:, 4]  # I32
        I_mat[:, 1, 2] = I[:, 4]
        I_mat[:, 2, 2] = I[:, 5]  # I33

        # Transform any local-cid CONM2 (cid > 0) to basic (cid = 0) before reflecting
        pos_cid = cid > 0
        if np.any(pos_cid):
            coord = model.coord
            icid = np.searchsorted(coord.coord_id, cid[pos_cid])
            # coord.T[icid] has rows [i, j, k] in basic frame: v_basic = v_local @ T
            T_loc = coord.T[icid]  # (m, 3, 3)
            X[pos_cid] = np.einsum('ni,nij->nj', X[pos_cid], T_loc)
            # I_basic = T.T @ I_local @ T
            I_mat[pos_cid] = np.einsum('nji,njk,nkl->nil', T_loc, I_mat[pos_cid], T_loc)
            cid[pos_cid] = 0

        # Reflect X: cid == -1 is absolute basic coordinates (point reflection),
        # cid == 0 is relative offset vector in basic coordinates (vector reflection).
        is_abs = cid == -1
        is_rel = ~is_abs
        X2 = X.copy()
        if np.any(is_rel):
            X2[is_rel] = X2[is_rel] @ R.T
        if np.any(is_abs):
            X2[is_abs] = _reflect_points(X2[is_abs], origin, normal)

        # Reflect inertia tensor: I_mirror = R @ I_mat @ R.T
        I_mat2 = np.einsum('ij,njk,lk->nil', R, I_mat, R)
        I2 = np.column_stack([
            I_mat2[:, 0, 0],  # I11
            I_mat2[:, 1, 0],  # I21
            I_mat2[:, 1, 1],  # I22
            I_mat2[:, 2, 0],  # I31
            I_mat2[:, 2, 1],  # I32
            I_mat2[:, 2, 2],  # I33
        ])

        _append_card_arrays(mirror_model.conm2, {
            'element_id': card.element_id + eid_offset,
            '_mass': card._mass.copy(),
            'coord_id': cid,
            'node_id': _offset_ids(card.node_id, nid_offset),
            'xyz_offset': X2,
            'inertia': I2,
        }, n)

    if model.conm1.n > 0:
        card = model.conm1
        # 6x6 reflection matrix: translations -> R, rotations (pseudovectors) -> -R
        S = np.zeros((6, 6), dtype='float64')
        S[:3, :3] = R
        S[3:, 3:] = -R
        M2 = np.einsum('ij,njk,lk->nil', S, card._mass, S)
        _append_card_arrays(mirror_model.conm1, {
            'element_id': card.element_id + eid_offset,
            'node_id': _offset_ids(card.node_id, nid_offset),
            'coord_id': card.coord_id.copy(),
            '_mass': M2,
        }, card.n)

    if model.cmass1.n > 0:
        card = model.cmass1
        _append_card_arrays(mirror_model.cmass1, {
            'element_id': card.element_id + eid_offset,
            'property_id': card.property_id.copy(),
            'nodes': _offset_ids(card.nodes, nid_offset),
            'components': card.components.copy(),
        }, card.n)

    if model.cmass2.n > 0:
        card = model.cmass2
        _append_card_arrays(mirror_model.cmass2, {
            'element_id': card.element_id + eid_offset,
            '_mass': card._mass.copy(),
            'nodes': _offset_ids(card.nodes, nid_offset),
            'components': card.components.copy(),
        }, card.n)

    if model.cmass3.n > 0:
        card = model.cmass3
        _append_card_arrays(mirror_model.cmass3, {
            'element_id': card.element_id + eid_offset,
            'property_id': card.property_id.copy(),
            'spoints': _offset_ids(card.spoints, nid_offset),
        }, card.n)

    if model.cmass4.n > 0:
        card = model.cmass4
        _append_card_arrays(mirror_model.cmass4, {
            'element_id': card.element_id + eid_offset,
            '_mass': card._mass.copy(),
            'spoints': _offset_ids(card.spoints, nid_offset),
        }, card.n)


def _mirror_rigid_elements(model: BDF,
                           mirror_model: BDF,
                           nid_offset: int,
                           eid_offset: int) -> None:
    """Mirrors RBE1, RBE2, RBE3, RBAR, RBAR1, RROD."""
    if model.rbe2.n > 0:
        card = model.rbe2
        _append_card_arrays(mirror_model.rbe2, {
            'element_id': card.element_id + eid_offset,
            'independent_node': _offset_ids(card.independent_node, nid_offset),
            'independent_dof': card.independent_dof.copy(),
            'dependent_nodes': _offset_ids(card.dependent_nodes, nid_offset),
            'nnode': card.nnode.copy(),
            'alpha': card.alpha.copy(),
            'tref': card.tref.copy(),
        }, card.n)

    if model.rbe3.n > 0:
        card = model.rbe3
        _append_card_arrays(mirror_model.rbe3, {
            'element_id': card.element_id + eid_offset,
            'ref_grid': _offset_ids(card.ref_grid, nid_offset),
            'ref_component': card.ref_component.copy(),
            'tref': card.tref.copy(),
            'alpha': card.alpha.copy(),
            'nweight': card.nweight.copy(),
            'ndependent': card.ndependent.copy(),
            'weight': card.weight.copy(),
            'independent_nodes': _offset_ids(card.independent_nodes, nid_offset),
            'independent_dofs': card.independent_dofs.copy(),
            'ngrid_per_weight': card.ngrid_per_weight.copy(),
            'dependent_nodes': _offset_ids(card.dependent_nodes, nid_offset),
            'dependent_dofs': card.dependent_dofs.copy(),
        }, card.n)

    if model.rbar.n > 0:
        card = model.rbar
        _append_card_arrays(mirror_model.rbar, {
            'element_id': card.element_id + eid_offset,
            'nodes': _offset_ids(card.nodes, nid_offset),
            'independent_dof': card.independent_dof.copy(),
            'dependent_dof': card.dependent_dof.copy(),
            'alpha': card.alpha.copy(),
            'tref': card.tref.copy(),
        }, card.n)

    if model.rbar1.n > 0:
        card = model.rbar1
        _append_card_arrays(mirror_model.rbar1, {
            'element_id': card.element_id + eid_offset,
            'nodes': _offset_ids(card.nodes, nid_offset),
            'dependent_dof': card.dependent_dof.copy(),
            'alpha': card.alpha.copy(),
        }, card.n)

    if model.rrod.n > 0:
        card = model.rrod
        _append_card_arrays(mirror_model.rrod, {
            'element_id': card.element_id + eid_offset,
            'nodes': _offset_ids(card.nodes, nid_offset),
            'dependent_dof': card.dependent_dof.copy(),
            'alpha': card.alpha.copy(),
        }, card.n)

    if model.rbe1.n > 0:
        card = model.rbe1
        _append_card_arrays(mirror_model.rbe1, {
            'element_id': card.element_id + eid_offset,
            'ndependent': card.ndependent.copy(),
            'dependent_node': _offset_ids(card.dependent_node, nid_offset),
            'dependent_dof': card.dependent_dof.copy(),
            'nindependent': card.nindependent.copy(),
            'independent_node': _offset_ids(card.independent_node, nid_offset),
            'independent_dof': card.independent_dof.copy(),
            'tref': card.tref.copy(),
            'alpha': card.alpha.copy(),
        }, card.n)


def _mirror_plotels(model: BDF,
                    mirror_model: BDF,
                    nid_offset: int,
                    eid_offset: int) -> None:
    """Mirrors PLOTEL, PLOTEL3, PLOTEL4."""
    for attr in ('plotel', 'plotel3', 'plotel4'):
        card = getattr(model, attr)
        if card.n == 0:
            continue
        target = getattr(mirror_model, attr)
        _append_card_arrays(target, {
            'element_id': card.element_id + eid_offset,
            'nodes': _offset_ids(card.nodes, nid_offset),
        }, card.n)


# ---------------------------------------------------------------------------
# Load & constraint mirroring
# ---------------------------------------------------------------------------

def _mirror_loads(model: BDF,
                  mirror_model: BDF,
                  nid_offset: int,
                  eid_offset: int,
                  R: np.ndarray) -> None:
    """
    Mirrors static and thermal loads.

    - ``FORCE`` direction vector is reflected as a true vector: ``v' = R @ v``.
    - ``MOMENT`` direction vector is reflected as a pseudovector: ``m' = -R @ m``.
    - ``PLOAD`` node winding is flipped so pressure normal reflects consistently.
    - ``PLOAD4`` element IDs and ``G1``/``G34`` are offset; ``nvector`` is reflected.
    """
    if model.force.n > 0:
        card = model.force
        cid2 = card.coord_id.copy()
        xyz2 = card.xyz.copy()
        pos_cid = cid2 > 0
        if np.any(pos_cid):
            coord = model.coord
            icid = np.searchsorted(coord.coord_id, cid2[pos_cid])
            xyz2[pos_cid] = np.einsum('ni,nij->nj', xyz2[pos_cid], coord.T[icid])
            cid2[pos_cid] = 0
        xyz2 = _reflect_vectors(xyz2, R)
        _append_card_arrays(mirror_model.force, {
            'load_id': card.load_id.copy(),
            'node_id': _offset_ids(card.node_id, nid_offset),
            'coord_id': cid2,
            'mag': card.mag.copy(),
            'xyz': xyz2,
        }, card.n)

    for attr in ('force1', 'force2'):
        card = getattr(model, attr)
        if card.n == 0:
            continue
        _append_card_arrays(getattr(mirror_model, attr), {
            'load_id': card.load_id.copy(),
            'node_id': _offset_ids(card.node_id, nid_offset),
            'mag': card.mag.copy(),
            'nodes': _offset_ids(card.nodes, nid_offset),
        }, card.n)

    if model.moment.n > 0:
        card = model.moment
        cid2 = card.coord_id.copy()
        xyz2 = card.xyz.copy()
        pos_cid = cid2 > 0
        if np.any(pos_cid):
            coord = model.coord
            icid = np.searchsorted(coord.coord_id, cid2[pos_cid])
            xyz2[pos_cid] = np.einsum('ni,nij->nj', xyz2[pos_cid], coord.T[icid])
            cid2[pos_cid] = 0
        # Moment is a pseudovector: M' = -R @ M
        xyz2 = _reflect_vectors(xyz2, -R)
        _append_card_arrays(mirror_model.moment, {
            'load_id': card.load_id.copy(),
            'node_id': _offset_ids(card.node_id, nid_offset),
            'coord_id': cid2,
            'mag': card.mag.copy(),
            'xyz': xyz2,
        }, card.n)

    for attr in ('moment1', 'moment2'):
        card = getattr(model, attr)
        if card.n == 0:
            continue
        _append_card_arrays(getattr(mirror_model, attr), {
            'load_id': card.load_id.copy(),
            'node_id': _offset_ids(card.node_id, nid_offset),
            'mag': card.mag.copy(),
            'nodes': _offset_ids(card.nodes, nid_offset),
        }, card.n)

    if model.pload.n > 0:
        card = model.pload
        nodes2 = _offset_ids(card.node_id, nid_offset)
        is_tri = nodes2[:, 3] == 0
        is_quad = ~is_tri
        if np.any(is_tri):
            nodes2[is_tri] = nodes2[is_tri][:, [0, 2, 1, 3]]
        if np.any(is_quad):
            nodes2[is_quad] = nodes2[is_quad][:, [0, 3, 2, 1]]
        _append_card_arrays(mirror_model.pload, {
            'load_id': card.load_id.copy(),
            'pressure': card.pressure.copy(),
            'node_id': nodes2,
        }, card.n)

    if model.pload2.n > 0:
        card = model.pload2
        _append_card_arrays(mirror_model.pload2, {
            'load_id': card.load_id.copy(),
            'pressure': card.pressure.copy(),
            'element_ids': _offset_ids(card.element_ids, eid_offset),
            'nelement': card.nelement.copy(),
        }, card.n)

    if model.pload4.n > 0:
        card = model.pload4
        nvector2 = _reflect_vectors(card.nvector, R)
        _append_card_arrays(mirror_model.pload4, {
            'load_id': card.load_id.copy(),
            'element_ids': _offset_ids(card.element_ids, eid_offset),
            'coord_id': card.coord_id.copy(),
            'pressure': card.pressure.copy(),
            'nodes_g1_g34': _offset_ids(card.nodes_g1_g34, nid_offset),
            'surf_or_line': card.surf_or_line.copy(),
            'line_load_dir': card.line_load_dir.copy(),
            'nvector': nvector2,
            'nelement': card.nelement.copy(),
        }, card.n)

    # Thermal loads
    if model.temp.n > 0:
        card = model.temp
        _append_card_arrays(mirror_model.temp, {
            'load_id': card.load_id.copy(),
            'node_id': _offset_ids(card.node_id, nid_offset),
            'temperature': card.temperature.copy(),
            'nnodes': card.nnodes.copy(),
        }, card.n)

    if model.qvol.n > 0:
        card = model.qvol
        _append_card_arrays(mirror_model.qvol, {
            'load_id': card.load_id.copy(),
            'qvol': card.qvol.copy(),
            'control_node': _offset_ids(card.control_node, nid_offset),
            'elements': _offset_ids(card.elements, eid_offset),
            'nelement': card.nelement.copy(),
        }, card.n)

    if model.qbdy1.n > 0:
        card = model.qbdy1
        _append_card_arrays(mirror_model.qbdy1, {
            'load_id': card.load_id.copy(),
            'qflux': card.qflux.copy(),
            'elements': _offset_ids(card.elements, eid_offset),
            'nelement': card.nelement.copy(),
        }, card.n)

    if model.qbdy2.n > 0:
        card = model.qbdy2
        _append_card_arrays(mirror_model.qbdy2, {
            'load_id': card.load_id.copy(),
            'element_id': _offset_ids(card.element_id, eid_offset),
            'qflux': card.qflux.copy(),
            'nflux': card.nflux.copy(),
        }, card.n)

    if model.qbdy3.n > 0:
        card = model.qbdy3
        _append_card_arrays(mirror_model.qbdy3, {
            'load_id': card.load_id.copy(),
            'q0': card.q0.copy(),
            'control_node': _offset_ids(card.control_node, nid_offset),
            'elements': _offset_ids(card.elements, eid_offset),
            'nelement': card.nelement.copy(),
        }, card.n)

    if model.qhbdy.n > 0:
        card = model.qhbdy
        _append_card_arrays(mirror_model.qhbdy, {
            'load_id': card.load_id.copy(),
            'q0': card.q0.copy(),
            'flag': card.flag.copy(),
            'area_factor': card.area_factor.copy(),
            'grids': _offset_ids(card.grids, nid_offset),
            'ngrid': card.ngrid.copy(),
        }, card.n)


def _mirror_constraints(model: BDF,
                        mirror_model: BDF,
                        nid_offset: int) -> None:
    """Mirrors SPC, SPC1, and MPC cards."""
    if model.spc.n > 0:
        card = model.spc
        _append_card_arrays(mirror_model.spc, {
            'spc_id': card.spc_id.copy(),
            'node_id': _offset_ids(card.node_id, nid_offset),
            'components': card.components.copy(),
            'enforced': card.enforced.copy(),
        }, card.n)

    if model.spc1.n > 0:
        card = model.spc1
        _append_card_arrays(mirror_model.spc1, {
            'spc_id': card.spc_id.copy(),
            'node_id': _offset_ids(card.node_id, nid_offset),
            'components': card.components.copy(),
            'nnodes': card.nnodes.copy(),
        }, card.n)

    if model.mpc.n > 0:
        card = model.mpc
        _append_card_arrays(mirror_model.mpc, {
            'mpc_id': card.mpc_id.copy(),
            'nnode': card.nnode.copy(),
            'node_id': _offset_ids(card.node_id, nid_offset),
            'components': card.components.copy(),
            'coefficients': card.coefficients.copy(),
        }, card.n)


# ---------------------------------------------------------------------------
# Aero & Coordinate System mirroring
# ---------------------------------------------------------------------------

def _mirror_aero(model: BDF,
                 mirror_model: BDF,
                 nid_offset: int,
                 plane: str='xz') -> None:
    """
    Mirrors aerodynamic cards: AEROS, CAERO1, CAERO2, SPLINE1, SET1, AELIST, AESURF.
    """
    log = model.log
    iy, plane_sorted = _plane_to_iy(plane)
    is_aero = False
    aero_cids_set: set[int] = set()

    if model.aeros is not None:
        is_aero = True
        aeros = model.aeros
        if aeros.acsid > 0:
            log.error('Sideslip coordinate system (ACSID) mirroring is not supported')
        aeros.sref *= 2.0
        if plane_sorted == 'xz':
            aeros.sym_xz = 0
        elif plane_sorted == 'xy':
            aeros.sym_xy = 0
        else:
            log.error(f'not mirroring AEROS symmetry for plane {plane_sorted!r}; only xz, xy')

    caero_id_offset = 0
    if model.caero1.n > 0:
        caero_id_offset = max(caero_id_offset, int(model.caero1.min_max_eid[1]))
    if model.caero2.n > 0:
        caero2 = model.caero2
        caero_id_offset = max(caero_id_offset, int(caero2.element_id.max()) + 1000)

    if model.caero1.n > 0:
        is_aero = True
        card = model.caero1
        p1, p4 = card.get_leading_edge_points()
        p1 = p1.copy()
        p4 = p4.copy()

        # Skip panels lying directly on the symmetry plane
        on_plane = np.isclose(p1[:, iy], 0.0) & np.isclose(p4[:, iy], 0.0)
        keep = ~on_plane
        if np.any(on_plane):
            log.warning(f'skipping {int(on_plane.sum())} CAERO1 panel(s) on {plane_sorted} plane')

        if np.any(keep):
            p1_m = p1[keep].copy()
            p4_m = p4[keep].copy()
            p1_m[:, iy] *= -1.0
            p4_m[:, iy] *= -1.0
            x12_m = card.x12[keep].copy()
            x43_m = card.x43[keep].copy()
            n_keep = int(keep.sum())

            # Swap (p1, x12) <-> (p4, x43) so the panel normal reflects consistently
            _append_card_arrays(mirror_model.caero1, {
                'element_id': card.element_id[keep] + caero_id_offset,
                'property_id': card.property_id[keep].copy(),
                'igroup': card.igroup[keep].copy(),
                'p1': p4_m,
                'p4': p1_m,
                'x12': x43_m,
                'x43': x12_m,
                'cp': np.zeros(n_keep, dtype=card.cp.dtype),
                'nspan': card.nspan[keep].copy(),
                'lspan': card.lspan[keep].copy(),
                'nchord': card.nchord[keep].copy(),
                'lchord': card.lchord[keep].copy(),
            }, n_keep)

    if model.caero2.n > 0:
        is_aero = True
        card = model.caero2
        p1 = card.p1.copy()
        icps = np.where(card.cp != 0)[0]
        for idx in icps:
            p1[idx, :] = model.coord.transform_local_xyz_to_global(p1[idx, :], int(card.cp[idx]))[0]
        keep = ~np.isclose(p1[:, iy], 0.0)
        if np.any(keep):
            p1_m = p1[keep].copy()
            p1_m[:, iy] *= -1.0
            n_keep = int(keep.sum())
            _append_card_arrays(mirror_model.caero2, {
                'element_id': card.element_id[keep] + caero_id_offset,
                'property_id': card.property_id[keep].copy(),
                'igroup': card.igroup[keep].copy(),
                'p1': p1_m,
                'x12': card.x12[keep].copy(),
                'cp': np.zeros(n_keep, dtype=card.cp.dtype),
                'nsb': card.nsb[keep].copy(),
                'lsb': card.lsb[keep].copy(),
                'nint': card.nint[keep].copy(),
                'lint': card.lint[keep].copy(),
            }, n_keep)

    # Mirror SPLINE1 and referenced SET1
    if model.spline1.n > 0 and caero_id_offset > 0 and model.set1.n > 0:
        is_aero = True
        sp = model.spline1
        spline_offset = int(sp.spline_id.max())
        set_offset = int(model.set1.set_id.max())

        spline_set_ids = np.unique(sp.set_id)

        _append_card_arrays(mirror_model.spline1, {
            'spline_id': sp.spline_id + spline_offset,
            'caero_id': sp.caero_id + caero_id_offset,
            'box_id': sp.box_id + caero_id_offset,
            'set_id': sp.set_id + set_offset,
            'dz': sp.dz.copy(),
            'method': sp.method.copy(),
            'usage': sp.usage.copy(),
            'nelement': sp.nelement.copy(),
            'melement': sp.melement.copy(),
        }, sp.n)

        # Duplicate the SET1 cards referenced by SPLINE1
        set1 = model.set1
        in_spline = np.isin(set1.set_id, spline_set_ids)
        if np.any(in_spline):
            idxs = np.where(in_spline)[0]
            ends = np.cumsum(set1.num_ids)
            starts = np.empty_like(ends)
            starts[0] = 0
            starts[1:] = ends[:-1]
            new_ids_chunks = [
                _offset_ids(set1.ids[starts[i]:ends[i]], nid_offset)
                for i in idxs
            ]
            new_ids = np.hstack(new_ids_chunks) if new_ids_chunks else np.array([], dtype=set1.ids.dtype)
            _append_card_arrays(mirror_model.set1, {
                'set_id': set1.set_id[idxs] + set_offset,
                'is_skin': set1.is_skin[idxs].copy(),
                'num_ids': set1.num_ids[idxs].copy(),
                'ids': new_ids,
            }, len(idxs))

    # Mirror AELIST and AESURF
    aelist_id_offset = int(model.aelist.aelist_id.max()) if model.aelist.n > 0 else 0
    cid_offset = _get_cid_offset(model)

    if model.aesurf.n > 0:
        is_aero = True
        if model.aelist.n > 0:
            al = model.aelist
            _append_card_arrays(mirror_model.aelist, {
                'aelist_id': al.aelist_id + aelist_id_offset,
                'nelements': al.nelements.copy(),
                'elements': al.elements + caero_id_offset,
            }, al.n)

        aes = model.aesurf
        aesurf_id_offset = int(aes.aesurf_id.max())
        labels2 = np.array([f'{lbl}M' for lbl in aes.label])
        cid_new = aes.coord_id.copy()
        aelist_new = aes.aelist_id.copy()
        # coord_id / aelist_id on AESURF have shape (n, 2)
        if cid_new.ndim == 2:
            for c in cid_new[:, 0]:
                if c > 0:
                    aero_cids_set.add(int(c))
            mask0 = cid_new[:, 0] > 0
            cid_new[mask0, 0] += cid_offset
            cid_new[:, 1] = 0
            mask_al0 = aelist_new[:, 0] > 0
            aelist_new[mask_al0, 0] += aelist_id_offset
            aelist_new[:, 1] = 0
        else:
            for c in cid_new:
                if c > 0:
                    aero_cids_set.add(int(c))
            mask0 = cid_new > 0
            cid_new[mask0] += cid_offset
            mask_al0 = aelist_new > 0
            aelist_new[mask_al0] += aelist_id_offset

        _append_card_arrays(mirror_model.aesurf, {
            'aesurf_id': aes.aesurf_id + aesurf_id_offset,
            'label': labels2,
            'coord_id': cid_new,
            'aelist_id': aelist_new,
            'eff': aes.eff.copy(),
            'ldw': aes.ldw.copy(),
            'refc': aes.refc.copy(),
            'refs': aes.refs.copy(),
            'pllim': aes.pllim.copy(),
            'pulim': aes.pulim.copy(),
            'hmllim': aes.hmllim.copy(),
            'hmulim': aes.hmulim.copy(),
            'tqllim': aes.tqllim.copy(),
            'tqulim': aes.tqulim.copy(),
        }, aes.n)

    if is_aero and aero_cids_set:
        _asymmetrically_mirror_coords(
            model, mirror_model, aero_cids_set, cid_offset, plane=plane_sorted)


def _asymmetrically_mirror_coords(model: BDF,
                                  mirror_model: BDF,
                                  cids_nominal_set: set[int],
                                  cid_offset: int,
                                  plane: str='xz') -> None:
    """
    Reflects ``origin``, ``i``, and ``j`` of each CORD2x in ``cids_nominal_set``
    about ``plane`` so that ``k = i x j = -reflect(k)`` (right-handed).
    """
    iy, _ = _plane_to_iy(plane)
    coord = model.coord
    log = model.log
    cids = sorted(cids_nominal_set)
    added = False
    for cid in cids:
        if cid <= 0:
            continue
        idx = int(np.searchsorted(coord.coord_id, cid))
        if idx >= len(coord.coord_id) or coord.coord_id[idx] != cid:
            log.warning(f'coord_id={cid} not found; skipping')
            continue
        if coord.icoord[idx] != 2:
            log.warning(f'skipping CORD1x coord_id={cid}')
            continue
        cid_new = cid + cid_offset
        if np.any(mirror_model.coord.coord_id == cid_new):
            continue
        origin = coord.origin[idx].copy()
        i_vec = coord.i[idx].copy()
        j_vec = coord.j[idx].copy()
        origin[iy] *= -1.0
        i_vec[iy] *= -1.0
        j_vec[iy] *= -1.0
        ctype = str(coord.coord_type[idx])
        mirror_model.coord.add_ijk(
            cid_new, ctype, origin=origin, i=i_vec, j=j_vec, k=None, rid=0)
        added = True
    if added:
        mirror_model.coord.parse_cards()
        mirror_model.coord.setup()
