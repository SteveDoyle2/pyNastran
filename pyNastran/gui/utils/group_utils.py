"""
Shared, Qt-free element group resolution engine used by both the interactive
pyNastran GUI (``GroupActions`` / ``GroupsModify``) and headless workflows /
recipes (``headless_cases`` / ``headless_recipe``).

defines:
 - GROUP_KEYS
 - get_material_element_ids(gui, material_ids) -> eids
 - get_element_type_element_ids(gui, element_types) -> eids
 - get_set_element_ids(gui, set_ids, node_match='any') -> eids
 - get_spatial_element_ids(gui, bbox=None, clip=None) -> eids
 - validate_group_spec(spec, group_names=(), where='group') -> None
 - resolve_group_spec(gui, spec, existing_groups=None) -> eids
 - resolve_group_specs(gui, group_specs) -> {name: eids}
"""
from __future__ import annotations
import re
from typing import Any, Iterable, Optional, TYPE_CHECKING

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy

from pyNastran.bdf.patran_utils.colon_syntax import parse_patran_syntax
from pyNastran.converters.nastran.gui.element_groups import (
    get_bdf_element_type_groups, is_material_result_name)
from pyNastran.gui.menus.clipping.clip_utils import parse_clip, keep_mask

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow

GROUP_KEYS = (
    'element_ids',
    'property_ids',
    'material_ids',
    'element_types',
    'set_ids',
    'bbox',
    'clip',
    'group',
    'union',
    'intersect',
    'subtract',
    'invert',
)

_ID_SPEC_KEYS = ('element_ids', 'property_ids', 'material_ids', 'set_ids')


def _parse_ids(ids: int | str | Iterable[int], pound: Optional[int]=None) -> np.ndarray:
    """Parses an int, list/array of ints, or Patran syntax string into sorted unique int64."""
    if isinstance(ids, str):
        text = ids.replace(',', ' ').strip()
        if not text:
            return np.zeros(0, dtype='int64')
        arr = parse_patran_syntax(text, pound=pound)
        return np.unique(np.asarray(arr, dtype='int64'))
    if isinstance(ids, (int, np.integer)) and not isinstance(ids, bool):
        return np.array([int(ids)], dtype='int64')
    arr = np.asarray(list(ids), dtype='int64').ravel()
    if len(arr) == 0:
        return np.zeros(0, dtype='int64')
    return np.unique(arr)


def _get_bdf_model(gui: MainWindow) -> Any:
    """Gets the loaded BDF model from ``gui`` (None if unavailable)."""
    model = getattr(gui, 'model', None)
    if model is not None:
        return model
    models = getattr(gui, 'models', None)
    if isinstance(models, dict):
        return models.get('main')
    return None


def _get_property_eids(gui: MainWindow, property_ids: np.ndarray) -> np.ndarray:
    """Gets sorted unique int64 element IDs matching ``property_ids``."""
    pids_query = _parse_ids(property_ids)
    if len(pids_query) == 0:
        return np.zeros(0, dtype='int64')
    try:
        pids = np.asarray(gui.find_result_by_name('PropertyID', restype='fringe'))
    except RuntimeError:
        raise ValueError("the model has no 'PropertyID' result") from None
    pids = np.nan_to_num(pids, nan=0.).astype('int64')
    all_eids = np.asarray(gui.element_ids, dtype='int64')
    return np.unique(all_eids[np.isin(pids, pids_query)]).astype('int64')


def _get_centroids(gui: MainWindow) -> np.ndarray:
    """Gets the (ncells, 3) element centroids of ``gui.grid``."""
    npoints = gui.grid.GetNumberOfPoints()
    xyz = getattr(gui, 'xyz_cid0', None)
    if xyz is None or len(xyz) != npoints:
        xyz = vtk_to_numpy(gui.grid.GetPoints().GetData())
    xyz = np.asarray(xyz, dtype='float64')
    cells = gui.grid.GetCells()
    offsets = vtk_to_numpy(cells.GetOffsetsArray()).astype('int64')
    connectivity = vtk_to_numpy(cells.GetConnectivityArray()).astype('int64')
    counts = np.diff(offsets)
    centroids = np.full((len(counts), 3), np.nan)
    nonempty = counts > 0
    if nonempty.any():
        sums = np.add.reduceat(xyz[connectivity], offsets[:-1][nonempty], axis=0)
        centroids[nonempty] = sums / counts[nonempty, np.newaxis]
    return centroids


def _get_element_type_index_groups(gui: MainWindow) -> dict[str, np.ndarray]:
    """
    Gets {element_type: 0-based cell indices} from ``gui.model_browser_obj``
    if available, else from ``get_bdf_element_type_groups``.
    """
    browser = getattr(gui, 'model_browser_obj', None)
    categories = getattr(browser, 'categories', None) if browser is not None else None
    if isinstance(categories, dict):
        et_groups = categories.get('Element Type')
        if et_groups:
            return et_groups
    model = _get_bdf_model(gui)
    if model is None:
        raise ValueError('the model has no element type information')
    return get_bdf_element_type_groups(model, np.asarray(gui.element_ids, dtype='int64'))


def get_material_element_ids(gui: MainWindow,
                             material_ids: int | str | Iterable[int]) -> np.ndarray:
    """
    Gets sorted unique element IDs that reference any of ``material_ids``.

    Uses ``gui.group_actions._get_element_property_material_ids()`` so
    multi-layer PCOMP/PSHELL MID1-4 and vectorized BDF (``nastranv``) results
    all work, falling back to the ``MaterialID`` fringe if needed.

    Parameters
    ----------
    gui : MainWindow
        the GUI instance
    material_ids : int, str (Patran syntax), or iterable of int
        material IDs to match

    Returns
    -------
    eids : (n, ) int64 ndarray
        sorted unique element IDs from ``gui.element_ids``
    """
    mids_query = _parse_ids(material_ids)
    if len(mids_query) == 0:
        return np.zeros(0, dtype='int64')

    all_eids = np.asarray(gui.element_ids, dtype='int64')
    if len(all_eids) == 0:
        return np.zeros(0, dtype='int64')

    group_actions = getattr(gui, 'group_actions', None)
    if group_actions is not None and hasattr(group_actions, '_get_element_property_material_ids'):
        element_ids, unused_pids, mids = group_actions._get_element_property_material_ids()
        if mids.size > 0:
            mask = np.isin(mids, mids_query).any(axis=1)
            return np.unique(np.asarray(element_ids, dtype='int64')[mask]).astype('int64')

    # Fallback: scan result_cases for any material fringe, or direct MaterialID lookup
    fringes = []
    result_cases = getattr(gui, 'result_cases', None)
    if isinstance(result_cases, dict):
        for obj, (i, res_name) in result_cases.values():
            if isinstance(res_name, str) and is_material_result_name(res_name):
                fringe, unused_vec = obj.get_fringe_vector_result(i, res_name)
                if fringe is not None and len(fringe) == len(all_eids):
                    fringes.append(np.nan_to_num(fringe, nan=0.).astype('int64'))
    if fringes:
        mids = np.column_stack(fringes)
        mask = np.isin(mids, mids_query).any(axis=1)
        return np.unique(all_eids[mask]).astype('int64')

    try:
        fringe = np.asarray(gui.find_result_by_name('MaterialID', restype='fringe'))
    except RuntimeError:
        raise ValueError("the model has no 'MaterialID' result") from None
    fringe = np.nan_to_num(fringe, nan=0.).astype('int64')
    if fringe.ndim == 2:
        mask = np.isin(fringe, mids_query).any(axis=1)
    else:
        mask = np.isin(fringe, mids_query)
    return np.unique(all_eids[mask]).astype('int64')


def get_element_type_element_ids(gui: MainWindow,
                                 element_types: str | Iterable[str]) -> np.ndarray:
    """
    Gets sorted unique element IDs matching any of ``element_types``
    (case-insensitive, e.g. ``'CQUAD4'``, ``['cquad4', 'ctria3']``).

    Parameters
    ----------
    gui : MainWindow
        the GUI instance
    element_types : str or iterable of str
        Nastran element card types (case-insensitive)

    Returns
    -------
    eids : (n, ) int64 ndarray
        sorted unique element IDs from ``gui.element_ids``
    """
    if isinstance(element_types, str):
        tokens = [t for t in re.split(r'[,\s;]+', element_types.strip()) if t]
    else:
        tokens = [str(t).strip() for t in element_types if str(t).strip()]
    wanted = {t.upper() for t in tokens}
    if not wanted:
        return np.zeros(0, dtype='int64')

    et_groups = _get_element_type_index_groups(gui)
    all_eids = np.asarray(gui.element_ids, dtype='int64')
    parts = [
        all_eids[ielements]
        for etype, ielements in et_groups.items()
        if str(etype).upper() in wanted and len(ielements)
    ]
    if not parts:
        return np.zeros(0, dtype='int64')
    return np.unique(np.concatenate(parts)).astype('int64')


def _nodes_to_element_ids(gui: MainWindow, node_ids: np.ndarray,
                          node_match: str='any') -> np.ndarray:
    """Maps node IDs to element IDs via VTK cell connectivity."""
    all_nids = np.asarray(gui.node_ids, dtype='int64')
    all_eids = np.asarray(gui.element_ids, dtype='int64')
    is_target = np.isin(all_nids, node_ids)
    if not is_target.any():
        return np.zeros(0, dtype='int64')

    cells = gui.grid.GetCells()
    offsets = vtk_to_numpy(cells.GetOffsetsArray()).astype('int64')
    connectivity = vtk_to_numpy(cells.GetConnectivityArray()).astype('int64')
    counts = np.diff(offsets)
    nonempty = counts > 0
    if not nonempty.any():
        return np.zeros(0, dtype='int64')

    pt_hit = is_target[connectivity].astype('int64')
    cell_hits = np.zeros(len(counts), dtype='int64')
    cell_hits[nonempty] = np.add.reduceat(pt_hit, offsets[:-1][nonempty])
    if node_match == 'any':
        mask = cell_hits > 0
    else:
        mask = nonempty & (cell_hits == counts)
    return np.unique(all_eids[mask]).astype('int64')


def get_set_element_ids(gui: MainWindow,
                        set_ids: int | str | Iterable[int],
                        node_match: str='any') -> np.ndarray:
    """
    Gets sorted unique element IDs from BDF ``SET1`` / ``SET3`` cards in
    ``model.sets``.

    Parameters
    ----------
    gui : MainWindow
        the GUI instance
    set_ids : int, str (Patran syntax), or iterable of int
        BDF set IDs (``sid``) to look up in ``model.sets``
    node_match : str; default='any'
        for node sets (``SET3`` GRID/POINT or ``SET1`` of nodes):
        - ``'any'``: elements touching at least one node in the set
        - ``'all'``: elements with all of their nodes in the set

    Returns
    -------
    eids : (n, ) int64 ndarray
        sorted unique element IDs from ``gui.element_ids``
    """
    if node_match not in ('any', 'all'):
        raise ValueError(f"node_match={node_match!r} must be 'any' or 'all'")
    sids = _parse_ids(set_ids)
    if len(sids) == 0:
        return np.zeros(0, dtype='int64')

    model = _get_bdf_model(gui)
    sets = getattr(model, 'sets', None) if model is not None else None
    if sets is None:
        raise ValueError('the model has no BDF sets')

    all_eids = np.asarray(gui.element_ids, dtype='int64')
    all_nids = np.asarray(gui.node_ids, dtype='int64')
    parts: list[np.ndarray] = []

    for sid in sids.tolist():
        set_card = sets.get(sid)
        if set_card is None:
            raise ValueError(f'BDF SET {sid} not found; available sets: {sorted(sets)}')
        raw = set_card.get_ids() if hasattr(set_card, 'get_ids') else getattr(set_card, 'ids', [])
        raw_ids = np.asarray(raw, dtype='int64').ravel()
        if len(raw_ids) == 0:
            continue

        card_type = str(getattr(set_card, 'type', '')).upper()
        if card_type == 'SET3':
            desc = str(getattr(set_card, 'desc', '')).upper()
            if desc in ('ELEMENT', 'ELEM', 'RBEIN', 'RBEEX'):
                parts.append(all_eids[np.isin(all_eids, raw_ids)])
            elif desc == 'PROP':
                parts.append(_get_property_eids(gui, raw_ids))
            elif desc in ('GRID', 'POINT'):
                parts.append(_nodes_to_element_ids(gui, raw_ids, node_match=node_match))
            else:
                raise ValueError(f'SET3 sid={sid} has unsupported desc={set_card.desc!r}')
        elif card_type == 'SET1':
            xref_type = getattr(set_card, 'xref_type', None)
            if xref_type in ('Node', 'Point'):
                is_node_set = True
            else:
                in_nodes = int(np.isin(raw_ids, all_nids).sum())
                in_elems = int(np.isin(raw_ids, all_eids).sum())
                # SET1 is primarily a grid set in Nastran; treat as elements
                # only when strictly more IDs match elements than nodes.
                is_node_set = in_nodes >= in_elems
            if is_node_set:
                parts.append(_nodes_to_element_ids(gui, raw_ids, node_match=node_match))
            else:
                parts.append(all_eids[np.isin(all_eids, raw_ids)])
        else:
            # Generic fallback for other Set cards: match against element_ids
            parts.append(all_eids[np.isin(all_eids, raw_ids)])

    if not parts:
        return np.zeros(0, dtype='int64')
    return np.unique(np.concatenate(parts)).astype('int64')


def _validate_bbox(bbox: Any, where: str='group') -> list[Optional[float]]:
    """Validates a 6-element bbox [xmin, xmax, ymin, ymax, zmin, zmax]."""
    if not isinstance(bbox, (list, tuple, np.ndarray)) or len(bbox) != 6:
        raise ValueError(
            f'{where}: bbox must be a 6-element sequence '
            f'[xmin, xmax, ymin, ymax, zmin, zmax]; got {bbox!r}')
    parsed: list[Optional[float]] = []
    for val in bbox:
        if val is None:
            parsed.append(None)
        elif isinstance(val, bool) or not isinstance(val, (int, float, np.integer, np.floating)):
            raise ValueError(f'{where}: bbox entry {val!r} must be a finite number or None')
        else:
            fval = float(val)
            if not np.isfinite(fval):
                raise ValueError(f'{where}: bbox entry {val!r} must be finite')
            parsed.append(fval)
    axes = ('x', 'y', 'z')
    for iaxis, axis in enumerate(axes):
        lo, hi = parsed[2 * iaxis], parsed[2 * iaxis + 1]
        if lo is not None and hi is not None and lo > hi:
            raise ValueError(f'{where}: bbox {axis}min={lo} > {axis}max={hi}')
    return parsed


def get_spatial_element_ids(gui: MainWindow,
                            bbox: Optional[list[Optional[float]]]=None,
                            clip: Optional[str | list[str]]=None) -> np.ndarray:
    """
    Gets sorted unique element IDs whose centroids satisfy ``bbox`` and/or
    ``clip`` plane constraints.

    Parameters
    ----------
    gui : MainWindow
        the GUI instance
    bbox : list[float | None]; default=None
        ``[xmin, xmax, ymin, ymax, zmin, zmax]``; ``None`` leaves a bound open
    clip : str or list[str]; default=None
        clipping plane expressions (see ``clip_utils.parse_clip``), e.g.
        ``['y>0', 'z<10']``

    Returns
    -------
    eids : (n, ) int64 ndarray
        sorted unique element IDs from ``gui.element_ids``
    """
    centroids = _get_centroids(gui)
    mask = np.all(np.isfinite(centroids), axis=1)

    if bbox is not None:
        parsed_bbox = _validate_bbox(bbox)
        for iaxis in range(3):
            lo, hi = parsed_bbox[2 * iaxis], parsed_bbox[2 * iaxis + 1]
            if lo is not None:
                mask &= centroids[:, iaxis] >= lo
            if hi is not None:
                mask &= centroids[:, iaxis] <= hi

    if clip is not None:
        clips = [clip] if isinstance(clip, str) else list(clip)
        if clips:
            mask &= keep_mask(centroids, clips)

    all_eids = np.asarray(gui.element_ids, dtype='int64')
    return np.unique(all_eids[mask]).astype('int64')


def _validate_id_field(key: str, val: Any, where: str) -> None:
    """Validates an ID field (int, Patran syntax str, or iterable of ints)."""
    if isinstance(val, str):
        text = val.replace(',', ' ').strip()
        if not text:
            raise ValueError(f'{where}: {key} string must not be empty')
        try:
            parse_patran_syntax(text)
        except Exception as exc:
            raise ValueError(f'{where}: invalid Patran syntax for {key}={val!r}: {exc}') from exc
    elif isinstance(val, (int, np.integer)) and not isinstance(val, bool):
        return
    elif isinstance(val, (list, tuple, np.ndarray)):
        for item in val:
            if isinstance(item, bool) or not isinstance(item, (int, np.integer)):
                raise ValueError(f'{where}: {key} entries must be integers; got {item!r}')
    else:
        raise ValueError(
            f'{where}: {key} must be an int, list of ints, or Patran syntax string; got {val!r}')


def _validate_operand(operand: Any, group_names: set[str], where: str) -> None:
    """Validates a boolean operand (group name str or inline group spec dict)."""
    if isinstance(operand, str):
        if not operand.strip():
            raise ValueError(f'{where}: group name must not be empty')
        if group_names and operand not in group_names:
            raise ValueError(f'{where}: unknown group {operand!r}; known groups: {sorted(group_names)}')
    elif isinstance(operand, dict):
        validate_group_spec(operand, group_names=group_names, where=where)
    else:
        raise ValueError(f'{where}: operand must be a group name or spec dict; got {operand!r}')


def validate_group_spec(spec: Any,
                        group_names: Iterable[str]=(),
                        where: str='group') -> None:
    """
    Statically validates a group specification dict before loading a model.

    Parameters
    ----------
    spec : dict
        group specification using keys from ``GROUP_KEYS``
    group_names : iterable of str; default=()
        if non-empty, referenced group names (in ``group``, ``union``,
        ``intersect``, ``subtract``, ``invert``) must be in this collection
    where : str; default='group'
        context label for error messages

    Raises
    ------
    ValueError
        if the spec has unknown keys, invalid syntax, or bad references
    """
    if not isinstance(spec, dict):
        raise ValueError(f'{where}: must be a dict of {GROUP_KEYS}')
    bad = sorted(set(spec) - set(GROUP_KEYS))
    if bad:
        raise ValueError(f'{where}: keys {bad} not in {GROUP_KEYS}')

    known = set(group_names) if group_names else set()
    active_keys = [k for k in GROUP_KEYS if spec.get(k) is not None]
    if not active_keys:
        raise ValueError(f'{where}: needs at least one of {GROUP_KEYS}')

    non_invert_keys = [k for k in active_keys if k != 'invert']
    if not non_invert_keys:
        inv = spec.get('invert')
        if isinstance(inv, bool):
            raise ValueError(
                f"{where}: 'invert': {inv!r} requires another selector "
                '(or pass a group name / spec dict to invert)')

    for key in _ID_SPEC_KEYS:
        if spec.get(key) is not None:
            _validate_id_field(key, spec[key], where)

    if spec.get('element_types') is not None:
        etypes = spec['element_types']
        if isinstance(etypes, str):
            if not etypes.strip():
                raise ValueError(f'{where}: element_types must not be empty')
        elif isinstance(etypes, (list, tuple)):
            if not etypes or not all(isinstance(t, str) and t.strip() for t in etypes):
                raise ValueError(f'{where}: element_types must be a non-empty list of strings')
        else:
            raise ValueError(f'{where}: element_types must be a str or list of str')

    if spec.get('bbox') is not None:
        _validate_bbox(spec['bbox'], where=where)

    if spec.get('clip') is not None:
        clip = spec['clip']
        clips = [clip] if isinstance(clip, str) else clip
        if not isinstance(clips, (list, tuple)) or not clips:
            raise ValueError(f'{where}: clip must be a str or non-empty list of str')
        for iclip, clip_str in enumerate(clips):
            if not isinstance(clip_str, str):
                raise ValueError(f'{where}: clip[{iclip}] must be a str; got {clip_str!r}')
            parse_clip(clip_str)

    if spec.get('group') is not None:
        grp = spec['group']
        if not isinstance(grp, str) or not grp.strip():
            raise ValueError(f'{where}: group must be a non-empty string')
        if known and grp not in known:
            raise ValueError(f'{where}: unknown group {grp!r}; known groups: {sorted(known)}')

    for op in ('union', 'intersect'):
        if spec.get(op) is not None:
            items = spec[op]
            if not isinstance(items, (list, tuple)) or len(items) == 0:
                raise ValueError(f'{where}: {op} must be a non-empty list of group names or specs')
            for i, item in enumerate(items):
                _validate_operand(item, known, f'{where}.{op}[{i}]')

    if spec.get('subtract') is not None:
        sub = spec['subtract']
        if isinstance(sub, dict):
            bad_sub = sorted(set(sub) - {'base', 'remove'})
            if bad_sub or 'base' not in sub or 'remove' not in sub:
                raise ValueError(
                    f"{where}: subtract dict must have keys 'base' and 'remove'; got {sorted(sub)}")
            _validate_operand(sub['base'], known, f'{where}.subtract.base')
            rem = sub['remove']
            if isinstance(rem, (list, tuple)):
                if not rem:
                    raise ValueError(f'{where}.subtract.remove must not be empty')
                for i, item in enumerate(rem):
                    _validate_operand(item, known, f'{where}.subtract.remove[{i}]')
            else:
                _validate_operand(rem, known, f'{where}.subtract.remove')
        elif isinstance(sub, (list, tuple)):
            if len(sub) < 2:
                raise ValueError(f'{where}: subtract list needs at least 2 items [base, remove, ...]')
            for i, item in enumerate(sub):
                _validate_operand(item, known, f'{where}.subtract[{i}]')
        else:
            raise ValueError(
                f'{where}: subtract must be a list [base, remove, ...] or '
                "{'base': ..., 'remove': ...}")

    if spec.get('invert') is not None:
        inv = spec['invert']
        if not isinstance(inv, bool):
            _validate_operand(inv, known, f'{where}.invert')


def _lookup_group(gui: MainWindow, name: str,
                  existing_groups: Optional[dict[str, Any]]=None) -> np.ndarray:
    """Resolves a group name from ``existing_groups`` or ``gui.groups``."""
    if existing_groups is not None and name in existing_groups:
        val = existing_groups[name]
        if hasattr(val, 'element_ids'):
            return np.unique(np.asarray(val.element_ids, dtype='int64'))
        return np.unique(np.asarray(val, dtype='int64'))
    gui_groups = getattr(gui, 'groups', None)
    if isinstance(gui_groups, dict) and name in gui_groups:
        return np.unique(np.asarray(gui_groups[name].element_ids, dtype='int64'))
    raise ValueError(f'group {name!r} not found')


def resolve_group_spec(gui: MainWindow,
                       spec: dict[str, Any],
                       existing_groups: Optional[dict[str, Any]]=None) -> np.ndarray:
    """
    Resolves a group specification dict into sorted unique ``int64`` element IDs.

    Combination semantics
    ---------------------
    1. **ID / type / set / group selectors** (``element_ids``, ``property_ids``,
       ``material_ids``, ``element_types``, ``set_ids``, ``group``):
       If more than one is present, they are **unioned** (maintaining 100%
       backward compatibility with ``{'element_ids': ..., 'property_ids': ...}``).
    2. **Boolean operations** (``union``, ``intersect``, ``subtract``):
       Each evaluates its operands (group names or inline spec dicts). If
       combined with ID/type selectors, the results are **intersected**.
    3. **Spatial filters** (``bbox``, ``clip``):
       When combined with any ID/type/boolean selector, spatial filters are
       **intersected** with them — so ``{'property_ids': [10], 'clip': ['y>0']}``
       means "elements of PID 10 whose centroids have y >= 0". When used alone,
       they select from the whole model.
    4. **Invert** (``invert``):
       - ``invert: True``: complements the spec's resolved IDs against
         ``gui.element_ids`` (``main - eids``).
       - ``invert: <name or spec dict>``: resolves ``main - target`` (and
         intersects with any other selectors if present).

    Parameters
    ----------
    gui : MainWindow
        the GUI instance
    spec : dict
        group specification using keys from ``GROUP_KEYS``
    existing_groups : dict[str, ndarray | Group]; default=None
        additional named groups checked before ``gui.groups``

    Returns
    -------
    eids : (n, ) int64 ndarray
        sorted unique element IDs
    """
    validate_group_spec(spec)

    def resolve_operand(operand: Any) -> np.ndarray:
        if isinstance(operand, str):
            return _lookup_group(gui, operand, existing_groups=existing_groups)
        return resolve_group_spec(gui, operand, existing_groups=existing_groups)

    # 1. ID / type / set / group selectors (unioned)
    id_parts: list[np.ndarray] = []
    if spec.get('element_ids') is not None:
        id_parts.append(_parse_ids(spec['element_ids']))
    if spec.get('property_ids') is not None:
        id_parts.append(_get_property_eids(gui, spec['property_ids']))
    if spec.get('material_ids') is not None:
        id_parts.append(get_material_element_ids(gui, spec['material_ids']))
    if spec.get('element_types') is not None:
        id_parts.append(get_element_type_element_ids(gui, spec['element_types']))
    if spec.get('set_ids') is not None:
        id_parts.append(get_set_element_ids(gui, spec['set_ids']))
    if spec.get('group') is not None:
        id_parts.append(resolve_operand(spec['group']))

    base_eids: Optional[np.ndarray] = None
    if id_parts:
        base_eids = (id_parts[0] if len(id_parts) == 1
                     else np.unique(np.concatenate(id_parts)).astype('int64'))

    # 2. Boolean operations (intersected with base_eids if both present)
    def combine_intersect(current: Optional[np.ndarray], other: np.ndarray) -> np.ndarray:
        return other if current is None else np.intersect1d(current, other).astype('int64')

    if spec.get('union') is not None:
        parts = [resolve_operand(op) for op in spec['union']]
        u = np.unique(np.concatenate(parts)).astype('int64') if parts else np.zeros(0, dtype='int64')
        base_eids = combine_intersect(base_eids, u)

    if spec.get('intersect') is not None:
        parts = [resolve_operand(op) for op in spec['intersect']]
        inter = parts[0]
        for part in parts[1:]:
            inter = np.intersect1d(inter, part)
        base_eids = combine_intersect(base_eids, inter.astype('int64'))

    if spec.get('subtract') is not None:
        sub = spec['subtract']
        if isinstance(sub, dict):
            sub_base = resolve_operand(sub['base'])
            rem = sub['remove']
            rem_list = list(rem) if isinstance(rem, (list, tuple)) else [rem]
        else:
            sub_base = resolve_operand(sub[0])
            rem_list = list(sub[1:])
        rem_parts = [resolve_operand(r) for r in rem_list]
        rem_all = (np.unique(np.concatenate(rem_parts)).astype('int64')
                   if rem_parts else np.zeros(0, dtype='int64'))
        diff = np.setdiff1d(sub_base, rem_all).astype('int64')
        base_eids = combine_intersect(base_eids, diff)

    # 3. Spatial filters (intersected with any prior selection)
    if spec.get('bbox') is not None or spec.get('clip') is not None:
        spatial = get_spatial_element_ids(gui, bbox=spec.get('bbox'), clip=spec.get('clip'))
        base_eids = combine_intersect(base_eids, spatial)

    # 4. Invert
    inv = spec.get('invert')
    if inv is not None and inv is not False:
        all_eids = np.unique(np.asarray(gui.element_ids, dtype='int64'))
        if inv is True:
            if base_eids is None:
                raise ValueError("'invert': True requires another selector")
            base_eids = np.setdiff1d(all_eids, base_eids).astype('int64')
        else:
            inv_target = resolve_operand(inv)
            inv_eids = np.setdiff1d(all_eids, inv_target).astype('int64')
            base_eids = combine_intersect(base_eids, inv_eids)

    if base_eids is None:
        return np.zeros(0, dtype='int64')
    return np.unique(base_eids).astype('int64')


def _collect_referenced_groups(spec: dict[str, Any]) -> list[str]:
    """Collects all group names referenced directly or in nested inline specs."""
    refs: list[str] = []

    def visit_operand(op: Any) -> None:
        if isinstance(op, str):
            refs.append(op)
        elif isinstance(op, dict):
            refs.extend(_collect_referenced_groups(op))

    if isinstance(spec.get('group'), str):
        refs.append(spec['group'])
    for op_key in ('union', 'intersect'):
        if isinstance(spec.get(op_key), (list, tuple)):
            for item in spec[op_key]:
                visit_operand(item)
    sub = spec.get('subtract')
    if isinstance(sub, dict):
        if 'base' in sub:
            visit_operand(sub['base'])
        rem = sub.get('remove')
        if isinstance(rem, (list, tuple)):
            for item in rem:
                visit_operand(item)
        elif rem is not None:
            visit_operand(rem)
    elif isinstance(sub, (list, tuple)):
        for item in sub:
            visit_operand(item)
    inv = spec.get('invert')
    if isinstance(inv, (str, dict)):
        visit_operand(inv)
    return refs


def resolve_group_specs(gui: MainWindow,
                        group_specs: dict[str, dict[str, Any]]) -> dict[str, np.ndarray]:
    """
    Resolves a ``{name: spec}`` dictionary into ``{name: element_ids}``,
    handling out-of-order group references and raising ``ValueError`` on
    circular references.

    Parameters
    ----------
    gui : MainWindow
        the GUI instance
    group_specs : dict[str, dict]
        mapping from group name to group specification dict

    Returns
    -------
    resolved : dict[str, (n, ) int64 ndarray]
        resolved element IDs in the original key order of ``group_specs``
    """
    resolved: dict[str, np.ndarray] = {}
    visiting: list[str] = []

    def resolve_one(name: str) -> np.ndarray:
        if name in resolved:
            return resolved[name]
        if name in visiting:
            cycle = ' -> '.join(visiting[visiting.index(name):] + [name])
            raise ValueError(f'circular group reference: {cycle}')
        visiting.append(name)
        try:
            spec = group_specs[name]
            for ref in _collect_referenced_groups(spec):
                if ref in group_specs and ref not in resolved:
                    resolve_one(ref)
            resolved[name] = resolve_group_spec(gui, spec, existing_groups=resolved)
        finally:
            visiting.pop()
        return resolved[name]

    for name in group_specs:
        resolve_one(name)
    return {name: resolved[name] for name in group_specs}
