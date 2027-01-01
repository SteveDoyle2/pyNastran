"""
Vectorized BDF diffing for ``pyNastran.bdfv``.

Defines:
 - diff_bdfs(...) -> BDFDiffResult
 - get_diff_bdfs(...) -> tuple[bool, bool, BDF, BDF]
"""
from __future__ import annotations
import os
from collections import defaultdict
from typing import Any, Optional

import numpy as np

from pyNastran.utils import PathLike
from pyNastran.bdfv.bdf import read_bdf, BDF
from pyNastran.bdfv.cards.base_card import VectorizedBaseCard
from pyNastran.bdf.mesh_utils.bdf_diff import (
    CardDiffSummary,
    BDFDiffResult,
    format_float_eng,
    format_diff_value,
    _save_executive_control,
    _save_case_control,
    _save_scalars,
    _save_dict_cards,
    _save_dict_list_cards,
    _save_list_cards,
)

_SKIP_CARD_ATTRS = frozenset({
    'model', 'cards', 'cards1', 'cards2',
    'comment', '_comment_list', '_pending_ifile_iline',
    'debug', 'write_default_fields',
    '_is_writing_comments', '_is_sorted', 'n',
    'ifile_iline', 'ifile', 'iline',
    'id', '_id_name',
})

_SCALAR_CARD_ATTRS: list[str] = [
    'sol',
    'aero', 'aeros', 'dtable', 'doptprm', 'mdlprm',
    'grdset', 'baror', 'beamor', 'bdyor', 'acmodpe',
]

_DICT_CARD_ATTRS: list[str] = [
    'params',
    'tables', 'tables_d', 'tables_m', 'tables_sdamping', 'random_tables',
    'methods', 'cMethods', 'nlparms', 'nlpcis', 'tsteps', 'tstepnls', 'nxstrats',
    'dequations', 'dampings', 'group',
    'bctpara', 'bctparm', 'bcpara', 'bgparm',
    'acplnw', 'panels', 'aloads', 'iplanes',
    'dmi', 'dmig', 'dmij', 'dmiji', 'dmik', 'dmiax', 'dti',
]

_DICT_OF_LISTS_CARD_ATTRS: list[str] = [
    'frequencies', 'rcrosses', 'acoustic_loads',
]

_LIST_CARD_ATTRS: list[str] = [
    'mkaeros', 'rvdofs',
]


def _iter_vectorized_card_attrs(model: BDF) -> list[str]:
    """Returns attribute names on ``model`` holding ``VectorizedBaseCard`` instances."""
    attrs: list[str] = []
    seen_ids: set[int] = set()
    for name, val in model.__dict__.items():
        if name.startswith('_'):
            continue
        if isinstance(val, VectorizedBaseCard):
            obj_id = id(val)
            if obj_id not in seen_ids:
                seen_ids.add(obj_id)
                attrs.append(name)
    return attrs


def _get_comparable_array_attrs(card: VectorizedBaseCard,
                                extra_skip: frozenset[str]=frozenset()) -> tuple[list[str], list[str]]:
    """
    Splits numpy array attributes on a ``VectorizedBaseCard`` into:
      - ``fixed_attrs``: arrays whose axis-0 length equals ``card.n``
      - ``ragged_attrs``: arrays whose axis-0 length differs from ``card.n``
    """
    skip = _SKIP_CARD_ATTRS | extra_skip
    skip_eq = getattr(card, '_skip_equal_check', None)
    if skip_eq:
        skip = skip | frozenset(skip_eq)
    id_name = getattr(card, '_id_name', '')
    if id_name:
        skip = skip | {id_name}

    fixed_attrs: list[str] = []
    ragged_attrs: list[str] = []
    n = card.n
    for name, val in card.__dict__.items():
        if name.startswith('_') or name in skip:
            continue
        if not isinstance(val, np.ndarray):
            continue
        if val.ndim >= 1 and val.shape[0] == n:
            fixed_attrs.append(name)
        else:
            ragged_attrs.append(name)
    return fixed_attrs, ragged_attrs


def _array_row_diff_mask(a1: np.ndarray, a2: np.ndarray,
                         atol: float=0.0, rtol: float=0.0) -> np.ndarray:
    """
    Given two arrays of identical shape ``(k, ...)``, returns a ``(k,)`` bool mask
    indicating which rows differ.
    """
    if a1.shape != a2.shape:
        return np.ones(a1.shape[0], dtype=bool)
    if np.issubdtype(a1.dtype, np.floating) or np.issubdtype(a2.dtype, np.floating):
        if atol > 0.0 or rtol > 0.0:
            eq = np.isclose(a1, a2, rtol=rtol, atol=atol, equal_nan=True)
        else:
            nan_both = np.isnan(a1) & np.isnan(a2)
            eq = (a1 == a2) | nan_both
    else:
        eq = (a1 == a2)
    if eq.ndim == 1:
        return ~eq
    reduce_axes = tuple(range(1, eq.ndim))
    return ~np.all(eq, axis=reduce_axes)


def _arrays_equal(a1: np.ndarray, a2: np.ndarray,
                  atol: float=0.0, rtol: float=0.0) -> bool:
    if a1.shape != a2.shape:
        return False
    if np.issubdtype(a1.dtype, np.floating) or np.issubdtype(a2.dtype, np.floating):
        if atol > 0.0 or rtol > 0.0:
            return bool(np.allclose(a1, a2, rtol=rtol, atol=atol, equal_nan=True))
        return bool(np.array_equal(a1, a2, equal_nan=True))
    return bool(np.array_equal(a1, a2))


def _single_cards_equal(s1: VectorizedBaseCard, s2: VectorizedBaseCard,
                        array_attrs: list[str],
                        atol: float=0.0, rtol: float=0.0) -> bool:
    for attr in array_attrs:
        v1 = getattr(s1, attr, None)
        v2 = getattr(s2, attr, None)
        if v1 is None and v2 is None:
            continue
        if v1 is None or v2 is None:
            return False
        if isinstance(v1, np.ndarray) and isinstance(v2, np.ndarray):
            if not _arrays_equal(v1, v2, atol=atol, rtol=rtol):
                return False
        elif v1 != v2:
            return False
    return True


def _slice_into_model(target_model: BDF, attr_name: str,
                      source_card: VectorizedBaseCard,
                      indices: np.ndarray) -> None:
    """Slices ``source_card`` by ``indices`` and attaches it to ``target_model``."""
    if len(indices) == 0:
        return
    indices = np.sort(indices)
    sliced = source_card.slice_card_by_index(indices)
    sliced.model = target_model
    setattr(target_model, attr_name, sliced)


def _diff_unique_id_card(attr_name: str,
                         card1: VectorizedBaseCard,
                         card2: VectorizedBaseCard,
                         added_model: BDF,
                         removed_model: BDF,
                         atol: float=0.0,
                         rtol: float=0.0,
                         compare_global_xyz: bool=False,
                         max_field_diffs: int=50) -> tuple[bool, bool, CardDiffSummary]:
    """Fast O(N log N) vectorized diff for a card with unique IDs."""
    summary = CardDiffSummary(name=attr_name)
    ids1 = card1._ids
    ids2 = card2._ids

    # Build sorted index maps without mutating card1 / card2
    order1 = np.argsort(ids1)
    order2 = np.argsort(ids2)
    sids1 = ids1[order1]
    sids2 = ids2[order2]

    in2_mask = np.isin(sids1, sids2, assume_unique=True)
    in1_mask = np.isin(sids2, sids1, assume_unique=True)

    rem_only_idx = order1[~in2_mask]
    add_only_idx = order2[~in1_mask]

    common_idx1 = order1[in2_mask]
    common_idx2 = order2[in1_mask]
    common_ids = sids1[in2_mask]

    # Compare common IDs
    is_grid_global = (attr_name == 'grid' and compare_global_xyz)
    extra_skip = frozenset({'cp', 'xyz'}) if is_grid_global else frozenset()
    fixed_attrs, ragged_attrs = _get_comparable_array_attrs(card1, extra_skip=extra_skip)
    # Only compare attributes present on both cards
    fixed_attrs = [a for a in fixed_attrs if hasattr(card2, a)]
    ragged_attrs = [a for a in ragged_attrs if hasattr(card2, a)]

    ncommon = len(common_ids)
    diff_mask = np.zeros(ncommon, dtype=bool)
    diff_attr_masks: dict[str, np.ndarray] = {}

    if ncommon > 0:
        if is_grid_global:
            xyz1 = card1.xyz_cid0()[common_idx1]
            xyz2 = card2.xyz_cid0()[common_idx2]
            m_xyz = _array_row_diff_mask(xyz1, xyz2, atol=atol, rtol=rtol)
            if np.any(m_xyz):
                diff_mask |= m_xyz
                diff_attr_masks['xyz_global'] = m_xyz

        for attr in fixed_attrs:
            a1 = getattr(card1, attr)
            a2 = getattr(card2, attr)
            if not (isinstance(a1, np.ndarray) and isinstance(a2, np.ndarray)):
                continue
            if a1.shape[0] != card1.n or a2.shape[0] != card2.n:
                ragged_attrs.append(attr)
                continue
            m = _array_row_diff_mask(a1[common_idx1], a2[common_idx2], atol=atol, rtol=rtol)
            if np.any(m):
                diff_mask |= m
                diff_attr_masks[attr] = m

        if ragged_attrs:
            # Only check ragged arrays on rows not already flagged as different
            check_positions = np.where(~diff_mask)[0]
            for pos in check_positions:
                s1 = card1.slice_card_by_index(np.array([common_idx1[pos]]))
                s2 = card2.slice_card_by_index(np.array([common_idx2[pos]]))
                if not _single_cards_equal(s1, s2, ragged_attrs, atol=atol, rtol=rtol):
                    diff_mask[pos] = True

    mod_positions = np.where(diff_mask)[0]
    mod_idx1 = common_idx1[mod_positions]
    mod_idx2 = common_idx2[mod_positions]
    mod_ids = common_ids[mod_positions]

    # Populate summary
    if len(add_only_idx):
        summary.added_ids = ids2[add_only_idx].tolist()
        summary.nadded = len(add_only_idx)
    if len(rem_only_idx):
        summary.removed_ids = ids1[rem_only_idx].tolist()
        summary.nremoved = len(rem_only_idx)
    if len(mod_ids):
        summary.modified_ids = mod_ids.tolist()
        summary.nmodified = len(mod_ids)
        # Collect field-level diffs for up to max_field_diffs modified entries
        n_record = len(mod_positions) if max_field_diffs <= 0 else min(len(mod_positions), max_field_diffs)
        xyz1_g = card1.xyz_cid0() if (is_grid_global and 'xyz_global' in diff_attr_masks) else None
        xyz2_g = card2.xyz_cid0() if (is_grid_global and 'xyz_global' in diff_attr_masks) else None
        for k in range(n_record):
            pos = mod_positions[k]
            cid = common_ids[pos].item() if hasattr(common_ids[pos], 'item') else common_ids[pos]
            i1 = common_idx1[pos]
            i2 = common_idx2[pos]
            fdiffs: list[tuple[str, Any, Any]] = []
            for attr, mask in diff_attr_masks.items():
                if mask[pos]:
                    if attr == 'xyz_global' and xyz1_g is not None and xyz2_g is not None:
                        fdiffs.append((attr, xyz1_g[i1].tolist(), xyz2_g[i2].tolist()))
                    else:
                        v1 = getattr(card1, attr)[i1]
                        v2 = getattr(card2, attr)[i2]
                        fdiffs.append((
                            attr,
                            v1.tolist() if isinstance(v1, np.ndarray) else v1.item() if hasattr(v1, 'item') else v1,
                            v2.tolist() if isinstance(v2, np.ndarray) else v2.item() if hasattr(v2, 'item') else v2,
                        ))
            if ragged_attrs:
                s1 = card1.slice_card_by_index(np.array([i1]))
                s2 = card2.slice_card_by_index(np.array([i2]))
                for rattr in ragged_attrs:
                    rv1 = getattr(s1, rattr, None)
                    rv2 = getattr(s2, rattr, None)
                    if isinstance(rv1, np.ndarray) and isinstance(rv2, np.ndarray):
                        if not _arrays_equal(rv1, rv2, atol=atol, rtol=rtol):
                            fdiffs.append((rattr, rv1.tolist(), rv2.tolist()))
                    elif rv1 != rv2:
                        fdiffs.append((rattr, rv1, rv2))
            summary.field_diffs[cid] = fdiffs

    added_indices = np.concatenate([add_only_idx, mod_idx2]) if (len(add_only_idx) or len(mod_idx2)) else np.array([], dtype='int32')
    removed_indices = np.concatenate([rem_only_idx, mod_idx1]) if (len(rem_only_idx) or len(mod_idx1)) else np.array([], dtype='int32')

    _slice_into_model(added_model, attr_name, card2, added_indices)
    _slice_into_model(removed_model, attr_name, card1, removed_indices)

    return len(added_indices) > 0, len(removed_indices) > 0, summary


def _diff_duplicate_id_card(attr_name: str,
                            card1: VectorizedBaseCard,
                            card2: VectorizedBaseCard,
                            added_model: BDF,
                            removed_model: BDF,
                            atol: float=0.0,
                            rtol: float=0.0) -> tuple[bool, bool, CardDiffSummary]:
    """Multiset diff for vectorized cards that allow duplicate IDs (e.g., SPC1, FORCE, LOAD)."""
    summary = CardDiffSummary(name=attr_name)
    ids1 = card1._ids
    ids2 = card2._ids

    groups1: dict[Any, list[int]] = defaultdict(list)
    groups2: dict[Any, list[int]] = defaultdict(list)
    for i, val in enumerate(ids1.tolist()):
        groups1[val].append(i)
    for i, val in enumerate(ids2.tolist()):
        groups2[val].append(i)

    fixed_attrs, ragged_attrs = _get_comparable_array_attrs(card1)
    all_attrs = [a for a in (fixed_attrs + ragged_attrs) if hasattr(card2, a)]

    added_idx_list: list[int] = []
    removed_idx_list: list[int] = []

    all_keys = sorted(set(groups1) | set(groups2), key=lambda x: (type(x).__name__, str(x)))
    for key in all_keys:
        if key not in groups1:
            added_idx_list.extend(groups2[key])
            summary.added_ids.append(key)
            summary.nadded += 1
            continue
        if key not in groups2:
            removed_idx_list.extend(groups1[key])
            summary.removed_ids.append(key)
            summary.nremoved += 1
            continue

        idx1_list = groups1[key]
        idx2_list = groups2[key]
        views1 = [card1.slice_card_by_index(np.array([i])) for i in idx1_list]
        views2 = [card2.slice_card_by_index(np.array([i])) for i in idx2_list]

        matched2 = [False] * len(views2)
        local_rem: list[int] = []
        local_add: list[int] = []
        for i1, v1 in zip(idx1_list, views1):
            found = False
            for j, v2 in enumerate(views2):
                if not matched2[j] and _single_cards_equal(v1, v2, all_attrs, atol=atol, rtol=rtol):
                    matched2[j] = True
                    found = True
                    break
            if not found:
                local_rem.append(i1)
        for j, i2 in enumerate(idx2_list):
            if not matched2[j]:
                local_add.append(i2)

        if local_add or local_rem:
            added_idx_list.extend(local_add)
            removed_idx_list.extend(local_rem)
            summary.modified_ids.append(key)
            summary.nmodified += 1

    added_indices = np.array(added_idx_list, dtype='int32')
    removed_indices = np.array(removed_idx_list, dtype='int32')
    _slice_into_model(added_model, attr_name, card2, added_indices)
    _slice_into_model(removed_model, attr_name, card1, removed_indices)
    return len(added_indices) > 0, len(removed_indices) > 0, summary


def _diff_vectorized_card(attr_name: str,
                          card1: VectorizedBaseCard,
                          card2: VectorizedBaseCard,
                          added_model: BDF,
                          removed_model: BDF,
                          atol: float=0.0,
                          rtol: float=0.0,
                          compare_global_xyz: bool=False) -> tuple[bool, bool, Optional[CardDiffSummary]]:
    """Diffs a single ``VectorizedBaseCard`` pair."""
    if card1.n == 0 and card2.n == 0:
        return False, False, None

    if card1.n == 0:
        ids2 = card2._ids
        idx2 = np.arange(card2.n, dtype='int32')
        _slice_into_model(added_model, attr_name, card2, idx2)
        summary = CardDiffSummary(
            name=attr_name,
            added_ids=ids2.tolist(),
            nadded=card2.n,
        )
        return True, False, summary

    if card2.n == 0:
        ids1 = card1._ids
        idx1 = np.arange(card1.n, dtype='int32')
        _slice_into_model(removed_model, attr_name, card1, idx1)
        summary = CardDiffSummary(
            name=attr_name,
            removed_ids=ids1.tolist(),
            nremoved=card1.n,
        )
        return False, True, summary

    ids1 = card1._ids
    ids2 = card2._ids
    unique1 = (len(np.unique(ids1)) == card1.n)
    unique2 = (len(np.unique(ids2)) == card2.n)

    if unique1 and unique2:
        return _diff_unique_id_card(
            attr_name, card1, card2, added_model, removed_model,
            atol=atol, rtol=rtol, compare_global_xyz=compare_global_xyz,
        )
    return _diff_duplicate_id_card(
        attr_name, card1, card2, added_model, removed_model,
        atol=atol, rtol=rtol,
    )


def build_diff_geometries(old_model: BDF, new_model: BDF,
                          categories: dict[str, CardDiffSummary],
                          log=None) -> tuple[BDF, BDF, BDF]:
    """
    Builds self-contained, renderable ``bdfv.BDF`` models for:
      - ``added_geometry``: purely added elements & nodes from ``new_model``
        plus all referenced GRIDs/COORDs/properties/materials.
      - ``removed_geometry``: purely removed elements & nodes from ``old_model``
        plus all referenced GRIDs/COORDs/properties/materials.
      - ``modified_geometry``: modified elements (plus elements referencing
        modified properties) & modified nodes from ``new_model`` plus all
        referenced GRIDs/COORDs/properties/materials.
    """
    from pyNastran.bdfv.mesh_utils.extract_subset import extract_subset

    log = log if log is not None else old_model.log
    elem_attr_names = {
        card.type.lower()
        for card in (old_model.element_cards + old_model.rigid_element_cards + old_model.plot_element_cards)
    }
    prop_attr_names = {card.type.lower() for card in old_model.property_cards}

    added_eids: set[int] = set()
    removed_eids: set[int] = set()
    modified_eids: set[int] = set()
    for name in elem_attr_names:
        cat = categories.get(name)
        if cat is None:
            continue
        added_eids.update(int(i) for i in cat.added_ids)
        removed_eids.update(int(i) for i in cat.removed_ids)
        modified_eids.update(int(i) for i in cat.modified_ids)

    # Propagate changed materials (modified, or card-type swapped e.g. MAT1 -> MAT8)
    # -> properties -> elements
    mat_attr_names = {
        card.type.lower()
        for card in (old_model.material_cards + getattr(old_model, 'thermal_material_cards', []))
    }
    changed_mids: set[int] = set()
    for name in mat_attr_names:
        cat = categories.get(name)
        if cat is not None:
            changed_mids.update(int(i) for i in cat.modified_ids)
            changed_mids.update(int(i) for i in cat.added_ids)
            changed_mids.update(int(i) for i in cat.removed_ids)

    changed_pids: set[int] = set()
    for name in prop_attr_names:
        cat = categories.get(name)
        if cat is not None:
            changed_pids.update(int(i) for i in cat.modified_ids)
            changed_pids.update(int(i) for i in cat.added_ids)
            changed_pids.update(int(i) for i in cat.removed_ids)

    if changed_mids:
        mid_arr = np.array(sorted(changed_mids), dtype='int64')
        for pcard in new_model.property_cards:
            if pcard.n == 0 or not hasattr(pcard, 'property_id'):
                continue
            if hasattr(pcard, 'material_id'):
                mids = pcard.material_id
                if isinstance(mids, np.ndarray):
                    if mids.ndim == 1 and len(mids) == pcard.n:
                        mask = np.isin(mids, mid_arr)
                    elif mids.ndim == 2 and mids.shape[0] == pcard.n:
                        mask = np.any(np.isin(mids, mid_arr), axis=1)
                    elif hasattr(pcard, 'ilayer'):
                        # Ragged PCOMP / PCOMPG
                        mask = np.array([
                            bool(np.any(np.isin(mids[i0:i1], mid_arr)))
                            for i0, i1 in pcard.ilayer
                        ], dtype=bool)
                    else:
                        mask = None
                    if mask is not None and np.any(mask):
                        changed_pids.update(int(p) for p in pcard.property_id[mask].tolist())

    if changed_pids:
        pid_arr = np.array(sorted(changed_pids), dtype='int64')
        for card in new_model.element_cards:
            if card.n > 0 and hasattr(card, 'property_id'):
                mask = np.isin(card.property_id, pid_arr)
                if np.any(mask):
                    for e in card.element_id[mask].tolist():
                        ie = int(e)
                        if ie not in added_eids:
                            modified_eids.add(ie)

    grid_cat = categories.get('grid')
    added_nids = sorted(int(i) for i in grid_cat.added_ids) if grid_cat else []
    removed_nids = sorted(int(i) for i in grid_cat.removed_ids) if grid_cat else []
    modified_nids = sorted(int(i) for i in grid_cat.modified_ids) if grid_cat else []

    def _extract(src: BDF, nids: list[int], eids: set[int],
                 caero_ids_by_attr: dict[str, list[int]]) -> BDF:
        has_caero = any(caero_ids_by_attr.values())
        if not nids and not eids and not has_caero:
            return BDF(log=log)
        cids_extra: set[int] = set()
        if has_caero:
            for attr_name, c_ids in caero_ids_by_attr.items():
                if not c_ids:
                    continue
                card = getattr(src, attr_name, None)
                if card is not None and card.n > 0 and hasattr(card, 'cp'):
                    mask = np.isin(card._ids, np.asarray(c_ids, dtype=card._ids.dtype))
                    cids_extra.update(int(c) for c in card.cp[mask].tolist() if int(c) != 0)
            for scalar in ('aero', 'aeros'):
                sobj = getattr(src, scalar, None)
                if sobj is not None and hasattr(sobj, 'Acsid'):
                    acsid = sobj.Acsid()
                    if acsid:
                        cids_extra.add(int(acsid))

        if nids or eids or cids_extra:
            geom = extract_subset(
                src,
                nids=nids if nids else None,
                eids=sorted(eids) if eids else None,
                cids=sorted(cids_extra) if cids_extra else None,
                add_dependencies=True,
                copy=True,
                log=log,
            )
        else:
            geom = BDF(log=log)

        if has_caero:
            geom.aero = src.aero
            geom.aeros = src.aeros
            for attr_name, c_ids in caero_ids_by_attr.items():
                if not c_ids:
                    continue
                card = getattr(src, attr_name, None)
                if card is not None and card.n > 0:
                    idx = np.where(np.isin(card._ids, np.asarray(c_ids, dtype=card._ids.dtype)))[0]
                    _slice_into_model(geom, attr_name, card, idx)
        return geom

    caero_attrs = ('caero1', 'caero2', 'caero3', 'caero4', 'caero5')
    add_caero = {a: [int(i) for i in categories[a].added_ids] for a in caero_attrs if a in categories}
    rem_caero = {a: [int(i) for i in categories[a].removed_ids] for a in caero_attrs if a in categories}
    mod_caero = {a: [int(i) for i in categories[a].modified_ids] for a in caero_attrs if a in categories}

    added_geom = _extract(new_model, added_nids, added_eids, add_caero)
    removed_geom = _extract(old_model, removed_nids, removed_eids, rem_caero)
    modified_geom = _extract(new_model, modified_nids, modified_eids, mod_caero)
    return added_geom, removed_geom, modified_geom


def diff_bdfs(bdf_filename1: PathLike | BDF,
              bdf_filename2: PathLike | BDF,
              added_bdf_filename: PathLike='',
              removed_bdf_filename: PathLike='',
              skip_cards: list[str] | None=None,
              punch: bool=False,
              encoding: Optional[str]=None,
              atol: float=0.0,
              rtol: float=0.0,
              compare_global_xyz: bool=False,
              include_geometry: bool=False,
              write_files: bool=True,
              size: int=8,
              is_double: bool=False,
              log=None) -> BDFDiffResult:
    """
    Vectorized diff of two BDF files or ``pyNastran.bdfv.bdf.BDF`` models.

    Parameters
    ----------
    bdf_filename1 : PathLike | BDF
        Old/baseline BDF filename or ``bdfv.BDF`` model.
    bdf_filename2 : PathLike | BDF
        New/comparison BDF filename or ``bdfv.BDF`` model.
    added_bdf_filename : PathLike; default=''
        Output path for added/new-version cards.
    removed_bdf_filename : PathLike; default=''
        Output path for removed/old-version cards.
    skip_cards : list[str] | None; default=None
        Card names to skip when reading BDF files.
    punch : bool; default=False
        Whether input files are punch files.
    encoding : str | None; default=None
        File encoding.
    atol : float; default=0.0
        Absolute floating-point tolerance.
    rtol : float; default=0.0
        Relative floating-point tolerance.
    compare_global_xyz : bool; default=False
        If True, compare GRID nodes in global (CID 0) coordinates.
    write_files : bool; default=True
        If True, write ``added_bdf_filename`` and ``removed_bdf_filename``.
    size : int; default=8
        Output BDF field width (8 or 16).
    is_double : bool; default=False
        Whether to write double precision fields.
    log : SimpleLogger | None; default=None
        Optional logger.

    Returns
    -------
    result : BDFDiffResult
        Structured diff summary plus ``added_model`` and ``removed_model``.
    """
    if isinstance(bdf_filename1, BDF):
        old_model = bdf_filename1
        name1 = str(getattr(old_model, 'bdf_filename', '') or '<BDFv1>')
    else:
        name1 = str(bdf_filename1)
        old_model = read_bdf(bdf_filename1, xref=False, punch=punch,
                             encoding=encoding, log=log, skip_cards=skip_cards)

    if isinstance(bdf_filename2, BDF):
        new_model = bdf_filename2
        name2 = str(getattr(new_model, 'bdf_filename', '') or '<BDFv2>')
    else:
        name2 = str(bdf_filename2)
        new_model = read_bdf(bdf_filename2, xref=False, punch=punch,
                             encoding=encoding, log=log, skip_cards=skip_cards)

    log = log if log is not None else old_model.log

    if write_files:
        if added_bdf_filename == '':
            if not isinstance(bdf_filename1, BDF):
                base1, ext1 = os.path.splitext(str(bdf_filename1))
                added_bdf_filename = base1 + '.added' + ext1
            else:
                added_bdf_filename = 'diff.added.bdf'
        if removed_bdf_filename == '':
            if not isinstance(bdf_filename2, BDF):
                base2, ext2 = os.path.splitext(str(bdf_filename2))
                removed_bdf_filename = base2 + '.removed' + ext2
            else:
                removed_bdf_filename = 'diff.removed.bdf'

    added_model = BDF(log=log)
    removed_model = BDF(log=log)
    categories: dict[str, CardDiffSummary] = {}

    added_cards = False
    removed_cards = False

    # Executive & case control
    added_cards, removed_cards = _save_executive_control(
        old_model, new_model,
        added_model, removed_model,
        added_cards, removed_cards,
        categories=categories,
    )
    added_cards, removed_cards = _save_case_control(
        old_model, new_model,
        added_model, removed_model,
        added_cards, removed_cards,
        categories=categories,
    )

    # Non-vectorized containers
    added_cards, removed_cards = _save_scalars(
        old_model, new_model,
        added_model, removed_model,
        _SCALAR_CARD_ATTRS,
        added_cards, removed_cards,
        atol=atol, rtol=rtol,
        categories=categories,
    )
    added_cards, removed_cards = _save_dict_cards(
        old_model, new_model,
        added_model, removed_model,
        _DICT_CARD_ATTRS,
        added_cards, removed_cards,
        atol=atol, rtol=rtol,
        categories=categories,
    )
    added_cards, removed_cards = _save_dict_list_cards(
        old_model, new_model,
        added_model, removed_model,
        _DICT_OF_LISTS_CARD_ATTRS,
        added_cards, removed_cards,
        atol=atol, rtol=rtol,
        categories=categories,
    )
    added_cards, removed_cards = _save_list_cards(
        old_model, new_model,
        added_model, removed_model,
        _LIST_CARD_ATTRS,
        added_cards, removed_cards,
        atol=atol, rtol=rtol,
        categories=categories,
    )

    # Vectorized cards
    vec_attrs = _iter_vectorized_card_attrs(old_model)
    for attr_name in vec_attrs:
        card1 = getattr(old_model, attr_name)
        card2 = getattr(new_model, attr_name, None)
        if not isinstance(card2, VectorizedBaseCard):
            continue
        is_add, is_rem, summary = _diff_vectorized_card(
            attr_name, card1, card2,
            added_model, removed_model,
            atol=atol, rtol=rtol,
            compare_global_xyz=compare_global_xyz,
        )
        if is_add:
            added_cards = True
        if is_rem:
            removed_cards = True
        if summary is not None and summary.has_diff:
            categories[attr_name] = summary

    if write_files:
        if not added_cards:
            log.warning(f'added_bdf={added_bdf_filename} is empty...')
        added_model.write_bdf(added_bdf_filename, encoding=encoding,
                              size=size, is_double=is_double)
        if not removed_cards:
            log.warning(f'removed_bdf={removed_bdf_filename} is empty...')
        removed_model.write_bdf(removed_bdf_filename, encoding=encoding,
                                size=size, is_double=is_double)

    added_geom = removed_geom = modified_geom = None
    if include_geometry:
        added_geom, removed_geom, modified_geom = build_diff_geometries(
            old_model, new_model, categories, log=log)

    return BDFDiffResult(
        added_cards=added_cards,
        removed_cards=removed_cards,
        added_model=added_model,
        removed_model=removed_model,
        categories=categories,
        bdf_filename1=name1,
        bdf_filename2=name2,
        added_bdf_filename=str(added_bdf_filename),
        removed_bdf_filename=str(removed_bdf_filename),
        added_geometry=added_geom,
        removed_geometry=removed_geom,
        modified_geometry=modified_geom,
        old_model=old_model if include_geometry else None,
        new_model=new_model if include_geometry else None,
    )


def get_diff_bdfs(bdf_filename1: PathLike | BDF,
                  bdf_filename2: PathLike | BDF,
                  added_bdf_filename: PathLike='',
                  removed_bdf_filename: PathLike='',
                  skip_cards: list[str] | None=None,
                  log=None,
                  punch: bool=False,
                  encoding: Optional[str]=None,
                  atol: float=0.0,
                  rtol: float=0.0,
                  compare_global_xyz: bool=False,
                  write_files: bool=True,
                  size: int=8,
                  is_double: bool=False) -> tuple[bool, bool, BDF, BDF]:
    """
    Vectorized diff of two BDFs returning ``(added_cards, removed_cards, added_model, removed_model)``.
    """
    res = diff_bdfs(
        bdf_filename1, bdf_filename2,
        added_bdf_filename=added_bdf_filename,
        removed_bdf_filename=removed_bdf_filename,
        skip_cards=skip_cards,
        punch=punch,
        encoding=encoding,
        atol=atol,
        rtol=rtol,
        compare_global_xyz=compare_global_xyz,
        write_files=write_files,
        size=size,
        is_double=is_double,
        log=log,
    )
    return res.added_cards, res.removed_cards, res.added_model, res.removed_model
