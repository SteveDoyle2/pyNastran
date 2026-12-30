"""
Vectorized BDF renumbering for ``pyNastran.bdfv``.

defines:
    bdf_renumber(bdf_filename, bdf_filename_out=None, size=8, is_double=False,
                 starting_id_dict=None, round_ids=False, cards_to_skip=None,
                 punch=False, log=None, debug=False)
    get_renumber_starting_ids_from_model(model)
    get_starting_ids_dict_from_mapper(model, mapper)
    superelement_renumber(bdf_filename, bdf_filename_out=None, size=8, is_double=False,
                          starting_id_dict=None, cards_to_skip=None,
                          log=None, debug=False)
"""
from __future__ import annotations
from io import StringIO, IOBase
from typing import Any, Optional, TYPE_CHECKING

import numpy as np

from pyNastran.bdfv.bdf import BDF
from pyNastran.bdf.cards.dynamic import RCROSS_ELEMENT_RTYPES
from pyNastran.utils import PathLike
from pyNastran.utils.numpy_utils import integer_types
from pyNastran.utils.mathematics import roundup

if TYPE_CHECKING:  # pragma: no cover
    from cpylog import SimpleLogger
    from pyNastran.bdfv.cards.base_card import VectorizedBaseCard


STARTING_ID_DICT_DEFAULT: dict[str, int] = {
    'cid': 1,
    'nid': 1,
    'eid': 1,
    'pid': 1,
    'mid': 1,
    'spc_id': 1,
    'mpc_id': 1,
    'load_id': 1,
    'set_id': 1,
    'dload_id': 1,
    'nsm_id': 1,

    'method_id': 1,
    'cmethod_id': 1,
    'spline_id': 1,
    'caero_id': 1,
    'table_id': 1,
    'flfact_id': 1,
    'flutter_id': 1,
    'freq_id': 1,
    'tstep_id': 1,
    'tstepnl_id': 1,
    'suport_id': 1,
    'suport1_id': 1,
    'tf_id': 1,
}

NSM_PROPERTY_TYPES = {
    'PROD', 'PTUBE', 'PBAR', 'PBARL', 'PBEAM', 'PBEAML', 'PBCOMP',
    'PSHELL', 'PCOMP', 'PCOMPG', 'PSHEAR', 'PSOLID', 'PLSOLID',
    'PCONROD', 'PBEND',
}
NSM_ELEMENT_TYPES = {
    'ELEMENT', 'CONROD',
    'CQUAD4', 'CQUAD8', 'CQUADR', 'CTRIA3', 'CTRIA6', 'CTRIAR',
    'CROD', 'CTUBE', 'CBAR', 'CBEAM', 'CSHEAR',
}


class _VectorMapper:
    """Fast vectorized integer ID mapper backed by ``np.searchsorted``."""

    def __init__(self, old_ids: np.ndarray, new_ids: np.ndarray) -> None:
        old_arr = np.asarray(old_ids, dtype='int64').ravel()
        new_arr = np.asarray(new_ids, dtype='int64').ravel()
        assert len(old_arr) == len(new_arr), (len(old_arr), len(new_arr))
        if len(old_arr) > 1 and not np.all(old_arr[:-1] < old_arr[1:]):
            isort = np.argsort(old_arr)
            old_arr = old_arr[isort]
            new_arr = new_arr[isort]
        self.old_ids = old_arr
        self.new_ids = new_arr

    @classmethod
    def empty(cls) -> _VectorMapper:
        empty = np.array([], dtype='int64')
        return cls(empty, empty)

    @classmethod
    def identity(cls, old_ids: np.ndarray) -> _VectorMapper:
        u = np.unique(np.asarray(old_ids, dtype='int64').ravel())
        return cls(u, u.copy())

    @classmethod
    def from_dict(cls, mapping: dict[int, int]) -> _VectorMapper:
        if not mapping:
            return cls.empty()
        old_ids = np.array(list(mapping.keys()), dtype='int64')
        new_ids = np.array(list(mapping.values()), dtype='int64')
        return cls(old_ids, new_ids)

    @property
    def is_empty(self) -> bool:
        return len(self.old_ids) == 0

    @property
    def max_new_id(self) -> int:
        if self.is_empty:
            return 0
        return int(self.new_ids.max())

    def to_dict(self) -> dict[int, int]:
        return {int(k): int(v) for k, v in zip(self.old_ids, self.new_ids)}

    def map_array(self, arr: Optional[np.ndarray], min_val: int=1) -> Optional[np.ndarray]:
        """
        Vectorized remap of an integer ndarray of arbitrary shape.

        Values ``< min_val`` (e.g., 0 or -1 sentinels) and values not present
        in ``self.old_ids`` are preserved unchanged.
        """
        if self.is_empty or arr is None:
            return arr
        arr_np = np.asarray(arr)
        if arr_np.size == 0:
            return arr
        if not np.issubdtype(arr_np.dtype, np.integer):
            return arr

        orig_shape = arr_np.shape
        orig_dtype = arr_np.dtype
        flat = arr_np.ravel()
        mask = flat >= min_val
        if not np.any(mask):
            return arr

        vals = flat[mask].astype('int64', copy=False)
        idx = np.searchsorted(self.old_ids, vals)
        in_bounds = idx < len(self.old_ids)
        idx_safe = np.where(in_bounds, idx, 0)
        matched = in_bounds & (self.old_ids[idx_safe] == vals)
        if not np.any(matched):
            return arr

        out = flat.copy()
        masked_positions = np.flatnonzero(mask)
        out[masked_positions[matched]] = self.new_ids[idx_safe[matched]].astype(
            orig_dtype, copy=False)
        return out.reshape(orig_shape)

    def map_scalar(self, val: Any, min_val: int=1) -> Any:
        if self.is_empty or val is None or not isinstance(val, integer_types):
            return val
        val_int = int(val)
        if val_int < min_val:
            return val
        idx = int(np.searchsorted(self.old_ids, val_int))
        if idx < len(self.old_ids) and self.old_ids[idx] == val_int:
            return int(self.new_ids[idx])
        return val


def _unique_cards(cards: list[VectorizedBaseCard]) -> list[VectorizedBaseCard]:
    """Removes duplicate card objects while preserving order."""
    out = []
    seen = set()
    for card in cards:
        cid = id(card)
        if cid not in seen:
            seen.add(cid)
            out.append(card)
    return out


def _collect_unique_ids(cards: list[VectorizedBaseCard],
                        attr_name: Optional[str]=None,
                        min_val: int=1) -> np.ndarray:
    """Collects sorted unique integer IDs >= min_val across a list of cards."""
    chunks = []
    for card in cards:
        if card.n == 0:
            continue
        ids = getattr(card, attr_name) if attr_name is not None else card._ids
        if ids is None:
            continue
        arr = np.asarray(ids, dtype='int64').ravel()
        if min_val is not None:
            arr = arr[arr >= min_val]
        if arr.size > 0:
            chunks.append(arr)
    if not chunks:
        return np.array([], dtype='int64')
    return np.unique(np.hstack(chunks))


def _build_sequential_mapper(old_ids: np.ndarray,
                             start_id: Optional[int],
                             banned_ids: Optional[np.ndarray]=None) -> _VectorMapper:
    """
    Builds a ``_VectorMapper`` mapping sorted ``old_ids`` sequentially from
    ``start_id`` (skipping any ``banned_ids``), or identity if ``start_id is None``.
    """
    old_u = np.unique(np.asarray(old_ids, dtype='int64').ravel())
    n = len(old_u)
    if n == 0:
        return _VectorMapper.empty()
    if start_id is None:
        return _VectorMapper(old_u, old_u.copy())

    start = int(start_id)
    if banned_ids is None or len(banned_ids) == 0:
        new_ids = np.arange(start, start + n, dtype='int64')
        return _VectorMapper(old_u, new_ids)

    banned = np.unique(np.asarray(banned_ids, dtype='int64').ravel())
    banned = banned[banned >= start]
    if len(banned) == 0:
        new_ids = np.arange(start, start + n, dtype='int64')
        return _VectorMapper(old_u, new_ids)

    new_ids = np.empty(n, dtype='int64')
    cur = start
    b_idx = 0
    nb = len(banned)
    out_idx = 0
    while out_idx < n:
        if b_idx < nb and cur == banned[b_idx]:
            cur += 1
            b_idx += 1
        elif b_idx < nb:
            chunk = min(n - out_idx, int(banned[b_idx] - cur))
            new_ids[out_idx:out_idx + chunk] = np.arange(cur, cur + chunk, dtype='int64')
            out_idx += chunk
            cur += chunk
        else:
            chunk = n - out_idx
            new_ids[out_idx:out_idx + chunk] = np.arange(cur, cur + chunk, dtype='int64')
            out_idx += chunk
    return _VectorMapper(old_u, new_ids)


def _remap_card_attr(card: VectorizedBaseCard, attr_name: str,
                     vmap: _VectorMapper, min_val: int=1) -> None:
    """Remaps an array attribute on a card in place if the card is non-empty."""
    if card.n == 0 or vmap.is_empty or not hasattr(card, attr_name):
        return
    arr = getattr(card, attr_name)
    if arr is None:
        return
    new_arr = vmap.map_array(arr, min_val=min_val)
    if new_arr is not arr:
        setattr(card, attr_name, new_arr)


def _remap_comments(card: VectorizedBaseCard, vmap: _VectorMapper) -> None:
    """Remaps integer comment keys on a card after its primary IDs are remapped."""
    if card.n == 0 or vmap.is_empty:
        return
    comment = getattr(card, 'comment', None)
    if isinstance(comment, dict) and comment:
        card.comment = {
            (vmap.map_scalar(k) if isinstance(k, integer_types) else k): v
            for k, v in comment.items()
        }
    comment_list = getattr(card, '_comment_list', None)
    if isinstance(comment_list, dict) and comment_list:
        card._comment_list = {
            (vmap.map_scalar(k) if isinstance(k, integer_types) else k): v
            for k, v in comment_list.items()
        }


def _renumber_dict(dict_obj: dict[int, Any],
                   attr_name: str,
                   start_id: Optional[int]) -> tuple[dict[int, Any], _VectorMapper, int]:
    """
    Renumbers a ``dict[int, Card]`` by updating ``setattr(card, attr_name, new_id)``
    and returning a new dict keyed by ``new_id``.
    """
    if not dict_obj:
        return dict_obj, _VectorMapper.empty(), (start_id or 1)
    old_keys = np.array(sorted(dict_obj.keys()), dtype='int64')
    vmap = _build_sequential_mapper(old_keys, start_id)
    new_dict: dict[int, Any] = {}
    for old_k, new_k in zip(vmap.old_ids, vmap.new_ids):
        old_i = int(old_k)
        new_i = int(new_k)
        obj = dict_obj[old_i]
        if start_id is not None and hasattr(obj, attr_name):
            setattr(obj, attr_name, new_i)
        new_dict[new_i] = obj
    next_id = int(vmap.max_new_id) + 1 if not vmap.is_empty else (start_id or 1)
    return new_dict, vmap, next_id


def _renumber_dict_of_lists(dict_obj: dict[int, list[Any]],
                            attr_name: str,
                            start_id: Optional[int]) -> tuple[dict[int, list[Any]], _VectorMapper, int]:
    """Renumbers a ``dict[int, list[Card]]`` (e.g., ``model.frequencies``)."""
    if not dict_obj:
        return dict_obj, _VectorMapper.empty(), (start_id or 1)
    old_keys = np.array(sorted(dict_obj.keys()), dtype='int64')
    vmap = _build_sequential_mapper(old_keys, start_id)
    new_dict: dict[int, list[Any]] = {}
    for old_k, new_k in zip(vmap.old_ids, vmap.new_ids):
        old_i = int(old_k)
        new_i = int(new_k)
        objs = dict_obj[old_i]
        if start_id is not None:
            for obj in objs:
                if hasattr(obj, attr_name):
                    setattr(obj, attr_name, new_i)
        new_dict[new_i] = objs
    next_id = int(vmap.max_new_id) + 1 if not vmap.is_empty else (start_id or 1)
    return new_dict, vmap, next_id


def _get_bdf_model(bdf_filename: PathLike | BDF | StringIO,
                   punch: bool=False,
                   xref: bool=True,
                   cards_to_skip: Optional[list[str]]=None,
                   log: Optional[SimpleLogger]=None,
                   debug: bool=False) -> BDF:
    """Loads a vectorized BDF model from a path/StringIO or returns an existing BDF."""
    if isinstance(bdf_filename, BDF):
        model = bdf_filename
        if xref and not model._xref:
            model.setup(run_geom_check=False)
    else:
        model = BDF(log=log, debug=debug)
        model.disable_cards(cards_to_skip)
        model.read_bdf(bdf_filename, punch=punch, xref=xref)
    return model


def _write_bdf(model: BDF,
               bdf_filename_out: Optional[PathLike | IOBase],
               size: int=8,
               is_double: bool=False) -> None:
    """Writes the BDF if ``bdf_filename_out`` is provided."""
    if bdf_filename_out is not None:
        close = not isinstance(bdf_filename_out, IOBase)
        model.write_bdf(bdf_filename_out, size=size, is_double=is_double,
                        interspersed=False, close=close)


def bdf_renumber(bdf_filename: PathLike | BDF | StringIO,
                 bdf_filename_out: Optional[PathLike | IOBase]=None,
                 size: int=8, is_double: bool=False,
                 starting_id_dict: Optional[dict[str, Optional[int]]]=None,
                 round_ids: bool=False,
                 cards_to_skip: Optional[list[str]]=None,
                 punch: bool=False,
                 log: Optional[SimpleLogger]=None,
                 debug: bool=False) -> tuple[BDF, dict[str, dict[int, int]]]:
    """
    Renumbers a vectorized BDF model (``pyNastran.bdfv.bdf.BDF``).

    Parameters
    ----------
    bdf_filename : PathLike | StringIO | BDF
        PathLike | StringIO : a bdf_filename or StringIO to read
        BDF : an existing vectorized BDF model (modified in place)
    bdf_filename_out : PathLike | IOBase | None; default=None
        PathLike | IOBase : destination to write the renumbered BDF
        None : don't write the BDF
    size : int; {8, 16}; default=8
        the BDF write field width
    is_double : bool; default=False
        whether to use double precision (16-char D-format) when writing
    starting_id_dict : dict[str, int | None] | None; default=None
        None : renumber everything starting from 1 (or rounded if ``round_ids=True``)
        dict : ``{key: starting_id}`` where ``starting_id`` is an int or ``None``
            (``None`` keeps that category's IDs unchanged).
            Valid keys: ``nid``, ``eid``, ``pid``, ``mid``, ``cid``, ``spc_id``,
            ``mpc_id``, ``load_id``, ``dload_id``, ``nsm_id``, ``set_id``,
            ``method_id``, ``cmethod_id``, ``spline_id``, ``caero_id``,
            ``table_id``, ``flfact_id``, ``flutter_id``, ``freq_id``,
            ``tstep_id``, ``tstepnl_id``, ``suport_id``, ``suport1_id``,
            ``tf_id``.
    round_ids : bool; default=False
        If True, rounds up starting IDs to multiples of 1000 + 1 for categories
        not explicitly provided in ``starting_id_dict``.
    cards_to_skip : list[str] | None; default=None
        Card names to disable when reading ``bdf_filename``.
    punch : bool; default=False
        Whether ``bdf_filename`` is a punch file.
    log : SimpleLogger | None; default=None
        Logger for reading the BDF.
    debug : bool; default=False
        Debug flag for reading the BDF.

    Returns
    -------
    model : BDF
        The renumbered vectorized BDF object.
    mapper : dict[str, dict[int, int]]
        Dictionary mapping category names (``'nodes'``, ``'elements'``,
        ``'masses'``, ``'rigid_elements'``, ``'properties'``,
        ``'properties_mass'``, ``'materials'``, ``'coords'``, ``'spcs'``,
        ``'mpcs'``, ``'LOAD'``, ``'DLOAD'``, ``'NSM'``, ``'METHOD'``, etc.)
        to ``{old_id: new_id}`` dicts.
    """
    assert size in (8, 16), size
    assert isinstance(is_double, bool), is_double

    user_keys: set[str] = set()
    if starting_id_dict is None:
        start_dict: dict[str, Optional[int]] = dict(STARTING_ID_DICT_DEFAULT)
    else:
        start_dict = {}
        for key, value in starting_id_dict.items():
            if key not in STARTING_ID_DICT_DEFAULT:
                raise KeyError(f'key={key!r} is invalid; allowed={sorted(STARTING_ID_DICT_DEFAULT)}')
            if value is not None and not isinstance(value, integer_types):
                raise TypeError(
                    f'key={key!r} value={value!r} must be an integer or None; '
                    f'type(value)={type(value)}')
            start_dict[key] = None if value is None else int(value)
            user_keys.add(key)
        for key, value in STARTING_ID_DICT_DEFAULT.items():
            if key not in start_dict:
                start_dict[key] = value

    model = _get_bdf_model(
        bdf_filename, cards_to_skip=cards_to_skip,
        punch=punch, log=log, debug=debug)

    def _next_start(key: str, prev_max: int) -> Optional[int]:
        val = start_dict[key]
        if val is None:
            return None
        if round_ids and key not in user_keys and prev_max > 0:
            return roundup(prev_max, 1000) + 1
        return val

    # ------------------------------------------------------------------
    # 1. Build primary ID mappers
    # ------------------------------------------------------------------
    running_max = 0

    # Nodes (GRID + POINT; SPOINT and EPOINT IDs are kept intact and skipped)
    nid_start = _next_start('nid', running_max)
    banned_nids = _collect_unique_ids([model.spoint, model.epoint], attr_name='ids', min_val=1)
    grid_nids = _collect_unique_ids([model.grid], attr_name='node_id', min_val=1)
    point_nids = _collect_unique_ids([model.point], attr_name='point_id', min_val=1)
    all_nids = np.unique(np.hstack([grid_nids, point_nids])) if (len(grid_nids) or len(point_nids)) else np.array([], dtype='int64')
    nid_vmap = _build_sequential_mapper(all_nids, nid_start, banned_ids=banned_nids)
    if nid_vmap.max_new_id > running_max:
        running_max = nid_vmap.max_new_id

    # Elements (structural, masses, rigid, plot, thermal surface elements)
    eid_start = _next_start('eid', running_max)
    mass_cards = _unique_cards([
        model.conm1, model.conm2,
        model.cmass1, model.cmass2, model.cmass3, model.cmass4,
    ])
    mass_card_ids = {id(c) for c in mass_cards}
    struct_elem_cards = _unique_cards([
        c for c in model.element_cards if id(c) not in mass_card_ids
    ])
    rigid_cards = _unique_cards(model.rigid_element_cards)
    plot_cards = _unique_cards(model.plot_element_cards)
    thermal_elem_cards = _unique_cards([model.chbdye, model.chbdyg, model.chbdyp])
    all_elem_cards = _unique_cards(
        struct_elem_cards + mass_cards + rigid_cards + plot_cards + thermal_elem_cards
    )

    old_eids = _collect_unique_ids(all_elem_cards, attr_name='element_id', min_val=1)
    eid_vmap = _build_sequential_mapper(old_eids, eid_start)
    if eid_vmap.max_new_id > running_max:
        running_max = eid_vmap.max_new_id

    old_mass_eids = _collect_unique_ids(mass_cards, attr_name='element_id', min_val=1)
    mass_id_map = {int(k): int(eid_vmap.map_scalar(int(k))) for k in old_mass_eids}
    old_rigid_eids = _collect_unique_ids(rigid_cards, attr_name='element_id', min_val=1)
    rigid_id_map = {int(k): int(eid_vmap.map_scalar(int(k))) for k in old_rigid_eids}

    # Properties (all property_cards + thermal properties PCONV/PCONVM/PHBDY)
    pid_start = _next_start('pid', running_max)
    prop_cards = _unique_cards(model.property_cards)
    thermal_prop_cards = _unique_cards([model.pconv, model.pconvm, model.phbdy])
    old_pids_main = _collect_unique_ids(prop_cards, min_val=1)
    old_pids_therm = _collect_unique_ids(thermal_prop_cards, min_val=1)
    old_pids = np.unique(np.hstack([old_pids_main, old_pids_therm])) if (len(old_pids_main) or len(old_pids_therm)) else np.array([], dtype='int64')
    pid_vmap = _build_sequential_mapper(old_pids, pid_start)
    if pid_vmap.max_new_id > running_max:
        running_max = pid_vmap.max_new_id

    old_pmass_pids = _collect_unique_ids([model.pmass], attr_name='property_id', min_val=1)
    properties_mass_map = {int(k): int(pid_vmap.map_scalar(int(k))) for k in old_pmass_pids}
    properties_map = pid_vmap.to_dict()

    # Materials (all material_cards + matf10c share the material_id namespace)
    mid_start = _next_start('mid', running_max)
    mat_cards = _unique_cards(model.material_cards + [model.matf10c])
    old_mids = _collect_unique_ids(mat_cards, attr_name='material_id', min_val=1)
    mid_vmap = _build_sequential_mapper(old_mids, mid_start)
    if mid_vmap.max_new_id > running_max:
        running_max = mid_vmap.max_new_id

    # Coordinate systems (cid=0 ALWAYS maps to 0; cid=-1 is never remapped)
    cid_start = _next_start('cid', running_max)
    old_cids_pos = _collect_unique_ids([model.coord], attr_name='coord_id', min_val=1)
    cid_vmap = _build_sequential_mapper(old_cids_pos, cid_start)
    cid_map = {0: 0}
    cid_map.update(cid_vmap.to_dict())
    if cid_vmap.max_new_id > running_max:
        running_max = cid_vmap.max_new_id

    # SPCs (SPC, SPC1, SPCADD, TEMPBC share the spc_id namespace)
    spc_start = _next_start('spc_id', running_max)
    old_spc_ids = np.unique(np.hstack([
        _collect_unique_ids([model.spc, model.spc1, model.tempbc], attr_name='spc_id', min_val=1),
        _collect_unique_ids([model.spcadd], attr_name='sid', min_val=1),
    ])) if (model.spc.n or model.spc1.n or model.spcadd.n or model.tempbc.n) else np.array([], dtype='int64')
    spc_vmap = _build_sequential_mapper(old_spc_ids, spc_start)
    if spc_vmap.max_new_id > running_max:
        running_max = spc_vmap.max_new_id

    # MPCs (MPC, MPCADD share the mpc_id namespace)
    mpc_start = _next_start('mpc_id', running_max)
    old_mpc_ids = np.unique(np.hstack([
        _collect_unique_ids([model.mpc], attr_name='mpc_id', min_val=1),
        _collect_unique_ids([model.mpcadd], attr_name='sid', min_val=1),
    ])) if (model.mpc.n or model.mpcadd.n) else np.array([], dtype='int64')
    mpc_vmap = _build_sequential_mapper(old_mpc_ids, mpc_start)
    if mpc_vmap.max_new_id > running_max:
        running_max = mpc_vmap.max_new_id

    # Static Loads + DAREA + LSEQ (all share static load / excite_id namespace)
    load_start = _next_start('load_id', running_max)
    static_load_cards = _unique_cards([
        c for c in model.load_cards
        if c not in (model.load_card, model.cload, model.lseq)
    ])
    load_id_chunks = [
        _collect_unique_ids([model.load_card, model.cload], attr_name='_idi', min_val=1),
        _collect_unique_ids([model.lseq], attr_name='lseq_id', min_val=1),
        _collect_unique_ids(static_load_cards, attr_name='load_id', min_val=1),
        _collect_unique_ids([model.darea], attr_name='load_id', min_val=1),
    ]
    load_id_chunks = [c for c in load_id_chunks if len(c)]
    old_load_ids = np.unique(np.hstack(load_id_chunks)) if load_id_chunks else np.array([], dtype='int64')
    load_vmap = _build_sequential_mapper(old_load_ids, load_start)
    if load_vmap.max_new_id > running_max:
        running_max = load_vmap.max_new_id

    # Dynamic Loads (DLOAD, TLOAD1/2, RLOAD1/2, ACSRCE, RANDPS, RANDT1, LOADCYN/H, NOLIN1-4)
    dload_start = _next_start('dload_id', running_max)
    dyn_entry_cards = _unique_cards([
        model.tload1, model.tload2, model.rload1, model.rload2,
        model.acsrce, model.randps, model.randt1,
        model.loadcyn, model.loadcyh,
        model.nolin1, model.nolin2, model.nolin3, model.nolin4,
    ])
    dload_id_chunks = [
        _collect_unique_ids([model.dload], attr_name='_idi', min_val=1),
        _collect_unique_ids(dyn_entry_cards, attr_name='load_id', min_val=1),
    ]
    dload_id_chunks = [c for c in dload_id_chunks if len(c)]
    old_dload_ids = np.unique(np.hstack(dload_id_chunks)) if dload_id_chunks else np.array([], dtype='int64')
    dload_vmap = _build_sequential_mapper(old_dload_ids, dload_start)
    if dload_vmap.max_new_id > running_max:
        running_max = dload_vmap.max_new_id

    # NSMs (NSM, NSM1, NSML, NSML1, NSMADD)
    nsm_start = _next_start('nsm_id', running_max)
    nsm_entry_cards = [model.nsm, model.nsm1, model.nsml, model.nsml1]
    nsm_chunks = [
        _collect_unique_ids(nsm_entry_cards, attr_name='nsm_id', min_val=1),
        _collect_unique_ids([model.nsmadd], attr_name='sid', min_val=1),
    ]
    nsm_chunks = [c for c in nsm_chunks if len(c)]
    old_nsm_ids = np.unique(np.hstack(nsm_chunks)) if nsm_chunks else np.array([], dtype='int64')
    nsm_vmap = _build_sequential_mapper(old_nsm_ids, nsm_start)
    if nsm_vmap.max_new_id > running_max:
        running_max = nsm_vmap.max_new_id

    # Sets (SET1, SET2, SET3, SET4)
    set_start = _next_start('set_id', running_max)
    setx_cards = _unique_cards(model.setx_cards)
    old_set_ids = _collect_unique_ids(setx_cards, attr_name='set_id', min_val=1)
    set_vmap = _build_sequential_mapper(old_set_ids, set_start)
    if set_vmap.max_new_id > running_max:
        running_max = set_vmap.max_new_id

    # SUPORT1 (suport_id > 0; suport_id == 0 is global SUPORT and stays 0)
    suport1_start = _next_start('suport1_id', running_max)
    old_suport1_ids = _collect_unique_ids([model.suport], attr_name='suport_id', min_val=1)
    suport1_vmap = _build_sequential_mapper(old_suport1_ids, suport1_start)
    if suport1_vmap.max_new_id > running_max:
        running_max = suport1_vmap.max_new_id

    # Transfer functions (TF)
    tf_start = _next_start('tf_id', running_max)
    old_tf_ids = _collect_unique_ids([model.tf], attr_name='tf_id', min_val=1)
    tf_vmap = _build_sequential_mapper(old_tf_ids, tf_start)
    if tf_vmap.max_new_id > running_max:
        running_max = tf_vmap.max_new_id

    # ------------------------------------------------------------------
    # 2. Aero: CAERO*, PAERO*, SPLINE*, FLFACT, FLUTTER, GUST, TRIM, CSSCHD
    # ------------------------------------------------------------------
    caero_start = _next_start('caero_id', running_max)
    caero_vmap, caero_delta_map = _build_caero_mapper(model, caero_start)
    if caero_vmap.max_new_id > running_max:
        running_max = caero_vmap.max_new_id

    spline_start = _next_start('spline_id', running_max)
    spline_cards = _unique_cards(model.aero_spline_cards)
    old_spline_ids = _collect_unique_ids(spline_cards, attr_name='spline_id', min_val=1)
    spline_vmap = _build_sequential_mapper(old_spline_ids, spline_start)
    if spline_vmap.max_new_id > running_max:
        running_max = spline_vmap.max_new_id

    flfact_start = _next_start('flfact_id', running_max)
    old_flfact_ids = _collect_unique_ids([model.flfact], attr_name='flfact_id', min_val=1)
    flfact_vmap = _build_sequential_mapper(old_flfact_ids, flfact_start)
    if flfact_vmap.max_new_id > running_max:
        running_max = flfact_vmap.max_new_id

    flutter_start = _next_start('flutter_id', running_max)
    old_flutter_ids = _collect_unique_ids([model.flutter], attr_name='flutter_id', min_val=1)
    flutter_vmap = _build_sequential_mapper(old_flutter_ids, flutter_start)
    if flutter_vmap.max_new_id > running_max:
        running_max = flutter_vmap.max_new_id

    paero_cards = _unique_cards(model.aero_property_cards)
    paero_start = roundup(running_max, 1000) + 1 if (round_ids and running_max > 0) else 1
    paero_vmap = _build_sequential_mapper(
        _collect_unique_ids(paero_cards, attr_name='property_id', min_val=1), paero_start)

    gust_vmap = _build_sequential_mapper(
        _collect_unique_ids([model.gust], attr_name='gust_id', min_val=1),
        roundup(running_max, 1000) + 1 if (round_ids and running_max > 0) else 1)
    trim_vmap = _build_sequential_mapper(
        _collect_unique_ids([model.trim, model.trim2], attr_name='trim_id', min_val=1),
        roundup(running_max, 1000) + 1 if (round_ids and running_max > 0) else 1)
    tic_vmap = _build_sequential_mapper(
        _collect_unique_ids([model.tic], attr_name='tic_id', min_val=1),
        roundup(running_max, 1000) + 1 if (round_ids and running_max > 0) else 1)
    csschd_vmap = _build_sequential_mapper(
        _collect_unique_ids([model.csschd], attr_name='csschd_id', min_val=1),
        roundup(running_max, 1000) + 1 if (round_ids and running_max > 0) else 1)

    # Optimization (DRESP1/2, DCONSTR/DCONADD)
    dresp_vmap = _build_sequential_mapper(
        _collect_unique_ids([model.dresp1, model.dresp2], attr_name='dresp_id', min_val=1),
        roundup(running_max, 1000) + 1 if (round_ids and running_max > 0) else 1)
    dconstr_chunks = [
        _collect_unique_ids([model.dconstr], attr_name='dconstr_id', min_val=1),
        _collect_unique_ids([model.dconadd], attr_name='sid', min_val=1),
    ]
    dconstr_chunks = [c for c in dconstr_chunks if len(c)]
    old_dconstr_ids = np.unique(np.hstack(dconstr_chunks)) if dconstr_chunks else np.array([], dtype='int64')
    dconstr_vmap = _build_sequential_mapper(
        old_dconstr_ids,
        roundup(running_max, 1000) + 1 if (round_ids and running_max > 0) else 1)

    # ------------------------------------------------------------------
    # 3. Non-vectorized dicts (methods, frequencies, tsteps, nlparms, tables)
    # ------------------------------------------------------------------
    method_start = _next_start('method_id', running_max)
    model.methods, method_vmap, _ = _renumber_dict(model.methods, 'sid', method_start)
    if method_vmap.max_new_id > running_max:
        running_max = method_vmap.max_new_id

    cmethod_start = _next_start('cmethod_id', running_max)
    model.cMethods, cmethod_vmap, _ = _renumber_dict(model.cMethods, 'sid', cmethod_start)
    if cmethod_vmap.max_new_id > running_max:
        running_max = cmethod_vmap.max_new_id

    freq_start = _next_start('freq_id', running_max)
    model.frequencies, freq_vmap, _ = _renumber_dict_of_lists(model.frequencies, 'sid', freq_start)
    if freq_vmap.max_new_id > running_max:
        running_max = freq_vmap.max_new_id

    tstep_start = _next_start('tstep_id', running_max)
    model.tsteps, tstep_vmap, _ = _renumber_dict(model.tsteps, 'sid', tstep_start)
    if tstep_vmap.max_new_id > running_max:
        running_max = tstep_vmap.max_new_id

    tstepnl_start = _next_start('tstepnl_id', running_max)
    model.tstepnls, tstepnl_vmap, _ = _renumber_dict(model.tstepnls, 'sid', tstepnl_start)
    if tstepnl_vmap.max_new_id > running_max:
        running_max = tstepnl_vmap.max_new_id

    nlparm_start = roundup(running_max, 1000) + 1 if (round_ids and running_max > 0) else 1
    model.nlparms, nlparm_vmap, _ = _renumber_dict(model.nlparms, 'nlparm_id', nlparm_start)

    nlpci_start = roundup(running_max, 1000) + 1 if (round_ids and running_max > 0) else 1
    model.nlpcis, nlpci_vmap, _ = _renumber_dict(model.nlpcis, 'nlpci_id', nlpci_start)

    damping_start = roundup(running_max, 1000) + 1 if (round_ids and running_max > 0) else 1
    model.dampings, damping_vmap, _ = _renumber_dict(model.dampings, 'sid', damping_start)

    sdamp_start = roundup(running_max, 1000) + 1 if (round_ids and running_max > 0) else 1
    model.tables_sdamping, table_sdamping_vmap, _ = _renumber_dict(
        model.tables_sdamping, 'tid', sdamp_start)

    # Tables (tables, tables_d, tables_m, random_tables share table_id)
    table_start = _next_start('table_id', running_max)
    table_vmap = _renumber_all_tables(model, table_start)
    if table_vmap.max_new_id > running_max:
        running_max = table_vmap.max_new_id

    # ------------------------------------------------------------------
    # 4. Apply vectorized remapping to all cards
    # ------------------------------------------------------------------
    _apply_node_renumbering(model, nid_vmap, eid_vmap, pid_vmap)
    _apply_coord_renumbering(model, cid_vmap)
    _apply_element_renumbering(model, all_elem_cards, eid_vmap, pid_vmap, mid_vmap)
    _apply_property_renumbering(model, prop_cards, thermal_prop_cards, pid_vmap, mid_vmap, table_vmap)
    _apply_material_renumbering(model, mat_cards, mid_vmap, table_vmap)
    _apply_constraint_renumbering(model, spc_vmap, mpc_vmap, suport1_vmap)
    _apply_load_renumbering(model, static_load_cards, dyn_entry_cards,
                            load_vmap, dload_vmap, table_vmap, tf_vmap, tic_vmap)
    _apply_nsm_renumbering(model, nsm_entry_cards, nsm_vmap, pid_vmap, eid_vmap)
    _apply_aero_renumbering(model, caero_vmap, caero_delta_map, paero_vmap,
                            spline_vmap, set_vmap, flfact_vmap, flutter_vmap,
                            gust_vmap, dload_vmap, trim_vmap, csschd_vmap)
    _apply_optimization_renumbering(model, dresp_vmap, dconstr_vmap, table_vmap)
    _apply_nonvectorized_renumbering(model, nid_vmap, eid_vmap)

    # ------------------------------------------------------------------
    # 5. Re-sort & re-setup the vectorized model
    # ------------------------------------------------------------------
    if model.coord.n > 0:
        model.coord.is_resolved[:] = False
        model.coord.sort()
        model.coord.setup()
    if model.grid.n > 0:
        model.grid.sort()
    model.setup(run_geom_check=True)

    # ------------------------------------------------------------------
    # 6. Build return mapper and update CaseControlDeck
    # ------------------------------------------------------------------
    load_map = load_vmap.to_dict()
    dload_map = dload_vmap.to_dict()
    dessub_map = dconstr_vmap.to_dict()
    dresp_map = dresp_vmap.to_dict()
    method_map = method_vmap.to_dict()
    table_sdamping_map = table_sdamping_vmap.to_dict()
    damping_map = damping_vmap.to_dict()

    mapper: dict[str, dict[int, int]] = {
        'elements': eid_vmap.to_dict(),
        'masses': mass_id_map,
        'rigid_elements': rigid_id_map,
        'nodes': nid_vmap.to_dict(),
        'coords': cid_map,
        'materials': mid_vmap.to_dict(),
        'properties': properties_map,
        'properties_mass': properties_mass_map,
        'spcs': spc_vmap.to_dict(),
        'mpcs': mpc_vmap.to_dict(),
        'NSM': nsm_vmap.to_dict(),
        'METHOD': method_map,
        'METHOD(FLUID)': method_map,
        'CMETHOD': cmethod_vmap.to_dict(),
        'FLFACT': flfact_vmap.to_dict(),
        'FMETHOD': flutter_vmap.to_dict(),
        'FREQUENCY': freq_vmap.to_dict(),
        'sets': set_vmap.to_dict(),
        'splines': spline_vmap.to_dict(),
        'caeros': caero_vmap.to_dict(),
        'tables': table_vmap.to_dict(),

        'DLOAD': dload_map,
        'RANDOM': dload_map,
        'LOAD': load_map,
        'LOADSET': load_map,
        'CLOAD': load_map,
        'DEFORM': load_map,
        'TSTEP': tstep_vmap.to_dict(),
        'TSTEPNL': tstepnl_vmap.to_dict(),
        'SUPORT1': suport1_vmap.to_dict(),
        'NLPARM': nlparm_vmap.to_dict(),
        'NLPCI': nlpci_vmap.to_dict(),
        'SDAMPING': table_sdamping_map,
        'SDAMPING(FLUID)': table_sdamping_map,
        'DAMPING': damping_map,
        'DAMPING(FLUID)': damping_map,
        'DESSUB': dessub_map,
        'DESGLB': dessub_map,
        'DESOBJ': dresp_map,
        'GUST': gust_vmap.to_dict(),
        'TRIM': trim_vmap.to_dict(),
        'IC': tic_vmap.to_dict(),
        'CSSCHD': csschd_vmap.to_dict(),
        'TFL': tf_vmap.to_dict(),
        'TEMP': load_map,
        'TEMPERATURE': load_map,
        'TEMPERATURE(LOAD)': load_map,
        'TEMPERATURE(INITIAL)': load_map,
        'TEMPERATURE(BOTH)': load_map,
        'TEMPERATURE(MATERIAL)': load_map,
    }

    _update_case_control(model, mapper)
    _write_bdf(model, bdf_filename_out, size=size, is_double=is_double)
    return model, mapper


# ======================================================================
# Internal remapping helpers
# ======================================================================

def _build_caero_mapper(model: BDF,
                        caero_start: Optional[int]) -> tuple[_VectorMapper, dict[int, int]]:
    """
    Builds the CAERO element ID mapper, reserving the full box-ID range for
    each CAERO panel, and returns ``(caero_vmap, caero_delta_map)`` where
    ``caero_delta_map[old_caero_id] = new_caero_id - old_caero_id``.
    """
    caero_entries: list[tuple[int, int]] = []  # (old_eid, nboxes)

    if model.caero1.n > 0:
        nchord, nspan = model.caero1.shape
        nboxes_arr = nchord * nspan
        for eid, nb in zip(model.caero1.element_id, nboxes_arr):
            caero_entries.append((int(eid), max(int(nb), 1)))
    if model.caero2.n > 0:
        for i, eid in enumerate(model.caero2.element_id):
            nsb = int(model.caero2.nsb[i])
            if nsb == 0 and model.caero2.lsb[i] > 0:
                af = model.aefact.slice_card_by_aefact_id(np.array([model.caero2.lsb[i]]))
                nsb = int(af.nfractions[0]) - 1
            nint = int(model.caero2.nint[i])
            if nint == 0 and model.caero2.lint[i] > 0:
                af = model.aefact.slice_card_by_aefact_id(np.array([model.caero2.lint[i]]))
                nint = int(af.nfractions[0]) - 1
            caero_entries.append((int(eid), max(nsb + nint, 1)))
    for caero in (model.caero3, model.caero4):
        if caero.n > 0:
            nchord, nspan = caero.shape
            nboxes_arr = nchord * nspan
            for eid, nb in zip(caero.element_id, nboxes_arr):
                caero_entries.append((int(eid), max(int(nb), 1)))
    for caero in (model.caero5, model.caero7):
        if caero.n > 0:
            for eid in caero.element_id:
                caero_entries.append((int(eid), 1))

    if not caero_entries:
        return _VectorMapper.empty(), {}

    caero_entries.sort(key=lambda item: item[0])
    old_ids = np.array([e[0] for e in caero_entries], dtype='int64')
    if caero_start is None:
        return _VectorMapper(old_ids, old_ids.copy()), {int(k): 0 for k in old_ids}

    new_ids = np.empty(len(caero_entries), dtype='int64')
    delta_map: dict[int, int] = {}
    cur = int(caero_start)
    for i, (old_eid, nboxes) in enumerate(caero_entries):
        new_ids[i] = cur
        delta_map[old_eid] = cur - old_eid
        cur += nboxes
    return _VectorMapper(old_ids, new_ids), delta_map


def _renumber_all_tables(model: BDF, table_start: Optional[int]) -> _VectorMapper:
    """Renumbers tables, tables_d, tables_m, and random_tables in a shared ID space."""
    table_dicts = (
        ('tables', model.tables),
        ('tables_d', model.tables_d),
        ('tables_m', model.tables_m),
        ('random_tables', model.random_tables),
    )
    all_keys: list[int] = []
    for _, d in table_dicts:
        all_keys.extend(d.keys())
    if not all_keys:
        return _VectorMapper.empty()

    old_ids = np.unique(np.array(all_keys, dtype='int64'))
    vmap = _build_sequential_mapper(old_ids, table_start)
    if table_start is None:
        return vmap

    for attr, d in table_dicts:
        if not d:
            continue
        new_d: dict[int, Any] = {}
        for old_k, obj in sorted(d.items()):
            new_k = vmap.map_scalar(old_k)
            if hasattr(obj, 'tid'):
                obj.tid = new_k
            new_d[new_k] = obj
        setattr(model, attr, new_d)
    return vmap


def _apply_node_renumbering(model: BDF,
                            nid_vmap: _VectorMapper,
                            eid_vmap: _VectorMapper,
                            pid_vmap: _VectorMapper) -> None:
    """Remaps node definitions and all node ID references across the model."""
    if nid_vmap.is_empty:
        return

    # Definitions
    _remap_card_attr(model.grid, 'node_id', nid_vmap)
    _remap_comments(model.grid, nid_vmap)
    _remap_card_attr(model.point, 'point_id', nid_vmap)
    _remap_comments(model.point, nid_vmap)

    # Coords (CORD1R/C/S nodes) & SNORM
    _remap_card_attr(model.coord, 'nodes', nid_vmap)
    _remap_card_attr(model.snorm, 'node_id', nid_vmap)

    # Elements (structural, masses, plot)
    for card in _unique_cards(model.element_cards + model.plot_element_cards):
        if card.n == 0:
            continue
        _remap_card_attr(card, 'nodes', nid_vmap)
        _remap_card_attr(card, 'node_id', nid_vmap)
        _remap_card_attr(card, 'g0', nid_vmap)
        _remap_card_attr(card, 'fastener_node', nid_vmap)
        _remap_card_attr(card, 'gs', nid_vmap)

    # Rigid elements
    for card in _unique_cards(model.rigid_element_cards):
        if card.n == 0:
            continue
        for attr in ('nodes', 'dependent_node', 'independent_node',
                     'dependent_nodes', 'independent_nodes', 'ref_grid',
                     'shell_grids', 'a_solid_grids', 'b_solid_grids'):
            _remap_card_attr(card, attr, nid_vmap)

    # Static, thermal, and dynamic loads
    for card in _unique_cards(model.load_cards + model.dynamic_load_cards + model.dynamic_cards):
        if card.n == 0:
            continue
        for attr in ('node_id', 'nodes', 'nodes_g1_g34', 'grids',
                     'control_node', 'gi', 'gj', 'gk'):
            _remap_card_attr(card, attr, nid_vmap)

    # Constraints
    for card in _unique_cards(model.spc_cards + model.mpc_cards + [model.suport, model.bndgrid, model.tempbc, model.radbc]):
        if card.n == 0:
            continue
        for attr in ('node_id', 'nodes', 'control_node'):
            _remap_card_attr(card, attr, nid_vmap)

    # Sets: ASET, BSET, CSET, QSET, OMIT, USET, SE*SET
    for card in _unique_cards(model.set_cards + [model.sebset, model.secset, model.seqset, model.seuset, model.seset]):
        if card.n == 0:
            continue
        _remap_card_attr(card, 'node_id', nid_vmap)

    # SET1: default is node IDs unless explicitly referenced as elem_set by MONPNT3
    if model.set1.n > 0:
        elem_set1_ids: set[int] = set()
        if model.monpnt3.n > 0 and hasattr(model.monpnt3, 'elem_set'):
            elem_set1_ids.update(int(x) for x in model.monpnt3.elem_set if x > 0)
        if not elem_set1_ids:
            _remap_card_attr(model.set1, 'ids', nid_vmap)
        else:
            idim = model.set1.iset
            new_ids = model.set1.ids.copy()
            for sid, (i0, i1) in zip(model.set1.set_id, idim):
                if int(sid) in elem_set1_ids:
                    new_ids[i0:i1] = eid_vmap.map_array(new_ids[i0:i1])
                else:
                    new_ids[i0:i1] = nid_vmap.map_array(new_ids[i0:i1])
            model.set1.ids = new_ids

    # SET3: dispatch by desc ('GRID', 'POINT', 'ELEM', 'PROP')
    if model.set3.n > 0:
        idim = model.set3.iset
        new_ids = model.set3.ids.copy()
        for desc, (i0, i1) in zip(model.set3.desc, idim):
            desc_u = str(desc).strip().upper()
            if desc_u in ('GRID', 'POINT'):
                new_ids[i0:i1] = nid_vmap.map_array(new_ids[i0:i1])
            elif desc_u == 'ELEM':
                new_ids[i0:i1] = eid_vmap.map_array(new_ids[i0:i1])
            elif desc_u == 'PROP':
                new_ids[i0:i1] = pid_vmap.map_array(new_ids[i0:i1])
        model.set3.ids = new_ids

    # Thermal elements & BCs
    _remap_card_attr(model.chbdyg, 'grid', nid_vmap)
    _remap_card_attr(model.chbdyp, 'nodes', nid_vmap)
    _remap_card_attr(model.chbdyp, 'g0', nid_vmap)
    _remap_card_attr(model.conv, 'film_node', nid_vmap)
    _remap_card_attr(model.conv, 'control_node', nid_vmap)
    _remap_card_attr(model.convm, 'film_node', nid_vmap)
    _remap_card_attr(model.convm, 'control_node_mdot', nid_vmap)
    _remap_card_attr(model.pconv, 'grid_inlet', nid_vmap)

    # Aero splines & contact & optimization
    _remap_card_attr(model.spline3, 'nodes', nid_vmap)
    _remap_card_attr(model.bsurfs, 'face_nodes', nid_vmap)
    _remap_card_attr(model.blseg, 'ids', nid_vmap)
    _remap_card_attr(model.dvgrid, 'node_id', nid_vmap)


def _apply_coord_renumbering(model: BDF, cid_vmap: _VectorMapper) -> None:
    """Remaps coordinate system IDs (keeping cid=0 and cid=-1 intact)."""
    if cid_vmap.is_empty:
        return

    # Definitions & RID
    _remap_card_attr(model.coord, 'coord_id', cid_vmap, min_val=1)
    _remap_card_attr(model.coord, 'ref_coord_id', cid_vmap, min_val=1)
    _remap_comments(model.coord, cid_vmap)

    # GRID, GRDSET, POINT, MATCID
    _remap_card_attr(model.grid, 'cp', cid_vmap, min_val=1)
    _remap_card_attr(model.grid, 'cd', cid_vmap, min_val=1)
    if model.grdset is not None:
        model.grdset.cp = cid_vmap.map_scalar(model.grdset.cp, min_val=1)
        model.grdset.cd = cid_vmap.map_scalar(model.grdset.cd, min_val=1)
    _remap_card_attr(model.point, 'cp', cid_vmap, min_val=1)
    _remap_card_attr(model.matcid, 'coord_id', cid_vmap, min_val=1)

    # Elements (CONM1/2, CBUSH*, CGAP, CWELD, shells mcid)
    for card in _unique_cards(model.element_cards):
        if card.n == 0:
            continue
        _remap_card_attr(card, 'coord_id', cid_vmap, min_val=1)
        _remap_card_attr(card, 'ocid', cid_vmap, min_val=1)
        _remap_card_attr(card, 'mcid', cid_vmap, min_val=1)

    # Properties (PSOLID, PCOMPS, PCOMPLS, PFAST)
    for card in _unique_cards(model.property_cards):
        if card.n == 0:
            continue
        _remap_card_attr(card, 'coord_id', cid_vmap, min_val=1)

    # Loads (FORCE, MOMENT, PLOAD4, GRAV, ACCEL, ACCEL1, RFORCE*)
    for card in _unique_cards(model.load_cards):
        if card.n == 0:
            continue
        _remap_card_attr(card, 'coord_id', cid_vmap, min_val=1)

    # Aero & monitor points & contact & optimization
    for card in _unique_cards(model.aero_element_cards):
        _remap_card_attr(card, 'cp', cid_vmap, min_val=1)
    _remap_card_attr(model.spline2, 'coord_id', cid_vmap, min_val=1)
    _remap_card_attr(model.spline5, 'coord_id', cid_vmap, min_val=1)
    _remap_card_attr(model.aesurf, 'coord_id', cid_vmap, min_val=1)
    for card in _unique_cards(model.monitor_point_cards):
        _remap_card_attr(card, 'cp', cid_vmap, min_val=1)
        _remap_card_attr(card, 'cd', cid_vmap, min_val=1)
    if model.aero is not None and getattr(model.aero, 'acsid', None) is not None:
        model.aero.acsid = cid_vmap.map_scalar(model.aero.acsid, min_val=1)
    if model.aeros is not None:
        if getattr(model.aeros, 'acsid', None) is not None:
            model.aeros.acsid = cid_vmap.map_scalar(model.aeros.acsid, min_val=1)
        if getattr(model.aeros, 'rcsid', None) is not None:
            model.aeros.rcsid = cid_vmap.map_scalar(model.aeros.rcsid, min_val=1)
    _remap_card_attr(model.dvgrid, 'coord_id', cid_vmap, min_val=1)
    _remap_card_attr(model.bconp, 'coord_id', cid_vmap, min_val=1)


def _apply_element_renumbering(model: BDF,
                               all_elem_cards: list[VectorizedBaseCard],
                               eid_vmap: _VectorMapper,
                               pid_vmap: _VectorMapper,
                               mid_vmap: _VectorMapper) -> None:
    """Remaps element IDs and element references across the model."""
    # Element definitions & their property_id / material_id references
    for card in all_elem_cards:
        if card.n == 0:
            continue
        _remap_card_attr(card, 'element_id', eid_vmap)
        _remap_comments(card, eid_vmap)
        _remap_card_attr(card, 'property_id', pid_vmap)
        _remap_card_attr(card, 'material_id', mid_vmap)

    if not eid_vmap.is_empty:
        # Element references on loads
        for card in _unique_cards(model.load_cards):
            if card.n == 0:
                continue
            for attr in ('element_id', 'element_ids', 'elements', 'element'):
                _remap_card_attr(card, attr, eid_vmap)

        # CBARAO, RSSCON, MATCID, CONV, CONVM, RADBC, BSURF, BSURFS, MONPNT2, DVCREL1/2
        _remap_card_attr(model.cbarao, 'element_id', eid_vmap)
        _remap_card_attr(model.rsscon, 'shell_eid', eid_vmap)
        _remap_card_attr(model.rsscon, 'solid_eid', eid_vmap)
        _remap_card_attr(model.matcid, 'element_id', eid_vmap)
        _remap_card_attr(model.conv, 'element_id', eid_vmap)
        _remap_card_attr(model.convm, 'element_id', eid_vmap)
        _remap_card_attr(model.radbc, 'elements', eid_vmap)
        _remap_card_attr(model.bsurf, 'ids', eid_vmap)
        _remap_card_attr(model.bsurfs, 'ids', eid_vmap)
        _remap_card_attr(model.monpnt2, 'element_id', eid_vmap)
        _remap_card_attr(model.dvcrel1, 'element_id', eid_vmap)
        _remap_card_attr(model.dvcrel2, 'element_id', eid_vmap)

    # CFAST ids depend on fast_type ('ELEM' vs 'PROP')
    if model.cfast.n > 0 and hasattr(model.cfast, 'ids') and hasattr(model.cfast, 'fast_type'):
        new_ids = model.cfast.ids.copy()
        for i, ftype in enumerate(model.cfast.fast_type):
            ft = str(ftype).strip().upper()
            if ft == 'ELEM':
                new_ids[i] = eid_vmap.map_array(new_ids[i])
            elif ft == 'PROP':
                new_ids[i] = pid_vmap.map_array(new_ids[i])
        model.cfast.ids = new_ids


def _apply_property_renumbering(model: BDF,
                                prop_cards: list[VectorizedBaseCard],
                                thermal_prop_cards: list[VectorizedBaseCard],
                                pid_vmap: _VectorMapper,
                                mid_vmap: _VectorMapper,
                                table_vmap: _VectorMapper) -> None:
    """Remaps property IDs and property references."""
    for card in prop_cards:
        if card.n == 0:
            continue
        _remap_card_attr(card, 'property_id', pid_vmap)
        _remap_comments(card, pid_vmap)
        _remap_card_attr(card, 'material_id', mid_vmap)
        _remap_card_attr(card, 'material_ids', mid_vmap)
        # Table references on PELAST, PDAMPT, PBUSHT, PBUSH1D, PBEAR
        for attr in ('table_k', 'table_ge', 'table_k_nonlinear', 'table_b',
                     'k_tables', 'b_tables', 'ge_tables', 'kn_tables',
                     'spring_table', 'damper_table', 'shock_table', 'tables'):
            _remap_card_attr(card, attr, table_vmap)

    # Thermal properties
    _remap_card_attr(model.pconv, 'pconv_id', pid_vmap)
    _remap_comments(model.pconv, pid_vmap)
    _remap_card_attr(model.pconv, 'material_id', mid_vmap)
    _remap_card_attr(model.pconv, 'table_id', table_vmap)

    _remap_card_attr(model.pconvm, 'pconvm_id', pid_vmap)
    _remap_comments(model.pconvm, pid_vmap)
    _remap_card_attr(model.pconvm, 'material_id', mid_vmap)

    _remap_card_attr(model.phbdy, 'property_id', pid_vmap)
    _remap_comments(model.phbdy, pid_vmap)

    # Property references elsewhere
    if not pid_vmap.is_empty:
        if model.baror is not None and getattr(model.baror, 'pid', None) is not None:
            model.baror.pid = pid_vmap.map_scalar(model.baror.pid)
        if model.beamor is not None and getattr(model.beamor, 'pid', None) is not None:
            model.beamor.pid = pid_vmap.map_scalar(model.beamor.pid)
        _remap_card_attr(model.conv, 'pconv_id', pid_vmap)
        _remap_card_attr(model.convm, 'pconvm_id', pid_vmap)
        _remap_card_attr(model.set4, 'property_ids', pid_vmap)
        _remap_card_attr(model.bcprop, 'ids', pid_vmap)
        _remap_card_attr(model.bcprops, 'ids', pid_vmap)
        _remap_card_attr(model.dvprel1, 'property_id', pid_vmap)
        _remap_card_attr(model.dvprel2, 'property_id', pid_vmap)


def _apply_material_renumbering(model: BDF,
                                mat_cards: list[VectorizedBaseCard],
                                mid_vmap: _VectorMapper,
                                table_vmap: _VectorMapper) -> None:
    """Remaps material IDs and material-table references."""
    for card in mat_cards:
        if card.n == 0:
            continue
        _remap_card_attr(card, 'material_id', mid_vmap)
        _remap_comments(card, mid_vmap)
        if not table_vmap.is_empty:
            # MATT*, MATS1, MATF10C table references
            for attr in list(card.__dict__.keys()):
                if attr.endswith('_table') or attr == 'table_id' or attr.startswith('table_'):
                    _remap_card_attr(card, attr, table_vmap)

    if not mid_vmap.is_empty:
        _remap_card_attr(model.dvmrel1, 'material_id', mid_vmap)
        _remap_card_attr(model.dvmrel2, 'material_id', mid_vmap)


def _apply_constraint_renumbering(model: BDF,
                                  spc_vmap: _VectorMapper,
                                  mpc_vmap: _VectorMapper,
                                  suport1_vmap: _VectorMapper) -> None:
    """Remaps SPC, MPC, and SUPORT1 set IDs."""
    if not spc_vmap.is_empty:
        _remap_card_attr(model.spc, 'spc_id', spc_vmap)
        _remap_comments(model.spc, spc_vmap)
        _remap_card_attr(model.spc1, 'spc_id', spc_vmap)
        _remap_comments(model.spc1, spc_vmap)
        _remap_card_attr(model.tempbc, 'spc_id', spc_vmap)
        _remap_comments(model.tempbc, spc_vmap)
        _remap_card_attr(model.spcadd, 'sid', spc_vmap)
        _remap_card_attr(model.spcadd, 'sids', spc_vmap)
        _remap_comments(model.spcadd, spc_vmap)

    if not mpc_vmap.is_empty:
        _remap_card_attr(model.mpc, 'mpc_id', mpc_vmap)
        _remap_comments(model.mpc, mpc_vmap)
        _remap_card_attr(model.mpcadd, 'sid', mpc_vmap)
        _remap_card_attr(model.mpcadd, 'sids', mpc_vmap)
        _remap_comments(model.mpcadd, mpc_vmap)

    if not suport1_vmap.is_empty:
        # suport_id == 0 is global SUPORT and preserved by min_val=1
        _remap_card_attr(model.suport, 'suport_id', suport1_vmap, min_val=1)
        _remap_comments(model.suport, suport1_vmap)


def _apply_load_renumbering(model: BDF,
                            static_load_cards: list[VectorizedBaseCard],
                            dyn_entry_cards: list[VectorizedBaseCard],
                            load_vmap: _VectorMapper,
                            dload_vmap: _VectorMapper,
                            table_vmap: _VectorMapper,
                            tf_vmap: _VectorMapper,
                            tic_vmap: _VectorMapper) -> None:
    """Remaps static/dynamic load IDs, TF, TIC, and table references on loads."""
    if not load_vmap.is_empty:
        _remap_card_attr(model.load_card, '_idi', load_vmap)
        _remap_card_attr(model.load_card, '_ids_data', load_vmap)
        _remap_comments(model.load_card, load_vmap)

        _remap_card_attr(model.cload, '_idi', load_vmap)
        _remap_card_attr(model.cload, '_ids_data', load_vmap)
        _remap_comments(model.cload, load_vmap)

        _remap_card_attr(model.lseq, 'lseq_id', load_vmap)
        _remap_card_attr(model.lseq, 'excite_id', load_vmap)
        _remap_card_attr(model.lseq, 'load_id', load_vmap)
        _remap_card_attr(model.lseq, 'temperature_id', load_vmap)
        _remap_comments(model.lseq, load_vmap)

        for card in static_load_cards:
            _remap_card_attr(card, 'load_id', load_vmap)
            _remap_comments(card, load_vmap)

        _remap_card_attr(model.darea, 'load_id', load_vmap)
        _remap_comments(model.darea, load_vmap)

        # Dynamic load entries reference static/DAREA/LSEQ IDs via excite_id
        for card in (model.tload1, model.tload2, model.rload1, model.rload2, model.acsrce):
            _remap_card_attr(card, 'excite_id', load_vmap)

    if not dload_vmap.is_empty:
        _remap_card_attr(model.dload, '_idi', dload_vmap)
        _remap_card_attr(model.dload, '_ids_data', dload_vmap)
        _remap_comments(model.dload, dload_vmap)

        for card in dyn_entry_cards:
            _remap_card_attr(card, 'load_id', dload_vmap)
            _remap_comments(card, dload_vmap)

    if not table_vmap.is_empty:
        _remap_card_attr(model.tload1, 'tabled_id', table_vmap)
        _remap_card_attr(model.rload1, 'tabled_c_int', table_vmap)
        _remap_card_attr(model.rload1, 'tabled_d_int', table_vmap)
        _remap_card_attr(model.rload2, 'tabled_b_int', table_vmap)
        _remap_card_attr(model.rload2, 'tabled_phi_int', table_vmap)
        _remap_card_attr(model.acsrce, 'power_int', table_vmap)
        _remap_card_attr(model.randps, 'tabrnd1_id', table_vmap)
        _remap_card_attr(model.nolin1, 'tid', table_vmap)
        _remap_card_attr(model.qvect, 'tableds', table_vmap)

    if not tf_vmap.is_empty:
        _remap_card_attr(model.tf, 'tf_id', tf_vmap)
        _remap_comments(model.tf, tf_vmap)

    if not tic_vmap.is_empty:
        _remap_card_attr(model.tic, 'tic_id', tic_vmap)
        _remap_comments(model.tic, tic_vmap)


def _apply_nsm_renumbering(model: BDF,
                           nsm_entry_cards: list[VectorizedBaseCard],
                           nsm_vmap: _VectorMapper,
                           pid_vmap: _VectorMapper,
                           eid_vmap: _VectorMapper) -> None:
    """Remaps NSM/NSM1/NSML/NSML1/NSMADD set IDs and their pid/eid targets."""
    if not nsm_vmap.is_empty:
        _remap_card_attr(model.nsmadd, 'sid', nsm_vmap)
        _remap_card_attr(model.nsmadd, 'sids', nsm_vmap)
        _remap_comments(model.nsmadd, nsm_vmap)

    for card in nsm_entry_cards:
        if card.n == 0:
            continue
        _remap_card_attr(card, 'nsm_id', nsm_vmap)
        _remap_comments(card, nsm_vmap)
        if not hasattr(card, 'pid_eid') or not hasattr(card, 'nsm_type'):
            continue
        if pid_vmap.is_empty and eid_vmap.is_empty:
            continue
        pid_eid = card.pid_eid.copy()
        if hasattr(card, 'ielement'):
            # NSM1, NSML1 (variable number of ids per row)
            for nsm_type, (i0, i1) in zip(card.nsm_type, card.ielement):
                nt = str(nsm_type).strip().upper()
                if nt in NSM_PROPERTY_TYPES:
                    pid_eid[i0:i1] = pid_vmap.map_array(pid_eid[i0:i1])
                elif nt in NSM_ELEMENT_TYPES:
                    pid_eid[i0:i1] = eid_vmap.map_array(pid_eid[i0:i1])
        else:
            # NSM, NSML (one pid_eid per row)
            nsm_types = np.array([str(t).strip().upper() for t in card.nsm_type])
            is_prop = np.isin(nsm_types, list(NSM_PROPERTY_TYPES))
            is_elem = np.isin(nsm_types, list(NSM_ELEMENT_TYPES))
            if np.any(is_prop):
                pid_eid[is_prop] = pid_vmap.map_array(pid_eid[is_prop])
            if np.any(is_elem):
                pid_eid[is_elem] = eid_vmap.map_array(pid_eid[is_elem])
        card.pid_eid = pid_eid


def _apply_aero_renumbering(model: BDF,
                            caero_vmap: _VectorMapper,
                            caero_delta_map: dict[int, int],
                            paero_vmap: _VectorMapper,
                            spline_vmap: _VectorMapper,
                            set_vmap: _VectorMapper,
                            flfact_vmap: _VectorMapper,
                            flutter_vmap: _VectorMapper,
                            gust_vmap: _VectorMapper,
                            dload_vmap: _VectorMapper,
                            trim_vmap: _VectorMapper,
                            csschd_vmap: _VectorMapper) -> None:
    """Remaps aero geometry, splines, sets, flutter, gust, trim, and csschd IDs."""
    # Sets (SET1-SET4 definitions)
    for card in _unique_cards(model.setx_cards):
        _remap_card_attr(card, 'set_id', set_vmap)
        _remap_comments(card, set_vmap)
    if model.monpnt3.n > 0:
        _remap_card_attr(model.monpnt3, 'grid_set', set_vmap)
        _remap_card_attr(model.monpnt3, 'elem_set', set_vmap)

    # PAERO*
    for card in _unique_cards(model.aero_property_cards):
        _remap_card_attr(card, 'property_id', paero_vmap)
        _remap_comments(card, paero_vmap)
    if model.paero1.n > 0 and not caero_vmap.is_empty:
        _remap_card_attr(model.paero1, 'caero_body_id', caero_vmap)

    # SPLINE1/2 box_id shifting MUST use old caero_id before remapping caero_id
    if not caero_vmap.is_empty:
        for spline in (model.spline1, model.spline2):
            if spline.n == 0:
                continue
            box_id = spline.box_id.copy()
            for i, old_cid in enumerate(spline.caero_id):
                delta = caero_delta_map.get(int(old_cid), 0)
                if delta:
                    box_id[i, :] += delta
            spline.box_id = box_id

        # SPLINE3 single box_id
        if model.spline3.n > 0:
            box_id = model.spline3.box_id.copy()
            for i, old_cid in enumerate(model.spline3.caero_id):
                delta = caero_delta_map.get(int(old_cid), 0)
                if delta:
                    box_id[i] += delta
            model.spline3.box_id = box_id

        # AELIST box IDs: shift each box ID belonging to a remapped CAERO panel
        if model.aelist.n > 0 and any(d != 0 for d in caero_delta_map.values()):
            old_starts = caero_vmap.old_ids
            deltas = np.array([caero_delta_map[int(k)] for k in old_starts], dtype='int64')
            elems = model.aelist.elements.copy()
            idx = np.searchsorted(old_starts, elems, side='right') - 1
            valid = idx >= 0
            if np.any(valid):
                elems[valid] = elems[valid] + deltas[idx[valid]].astype(elems.dtype)
                model.aelist.elements = elems

    # CAERO*
    for card in _unique_cards(model.aero_element_cards):
        _remap_card_attr(card, 'element_id', caero_vmap)
        _remap_comments(card, caero_vmap)
        _remap_card_attr(card, 'property_id', paero_vmap)

    # SPLINE*
    for card in _unique_cards(model.aero_spline_cards):
        _remap_card_attr(card, 'spline_id', spline_vmap)
        _remap_comments(card, spline_vmap)
        _remap_card_attr(card, 'caero_id', caero_vmap)
        _remap_card_attr(card, 'set_id', set_vmap)

    # AECOMP (lists can reference CAERO or SET1 depending on list_type)
    if model.aecomp.n > 0 and hasattr(model.aecomp, 'lists') and hasattr(model.aecomp, 'list_type'):
        idim = model.aecomp.ilist
        new_lists = model.aecomp.lists.copy()
        for ltype, (i0, i1) in zip(model.aecomp.list_type, idim):
            lt = str(ltype).strip().upper()
            if lt == 'CAERO' and not caero_vmap.is_empty:
                new_lists[i0:i1] = caero_vmap.map_array(new_lists[i0:i1])
            elif lt == 'SET1' and not set_vmap.is_empty:
                new_lists[i0:i1] = set_vmap.map_array(new_lists[i0:i1])
        model.aecomp.lists = new_lists

    # FLFACT / FLUTTER
    _remap_card_attr(model.flfact, 'flfact_id', flfact_vmap)
    _remap_comments(model.flfact, flfact_vmap)
    _remap_card_attr(model.flutter, 'flutter_id', flutter_vmap)
    _remap_comments(model.flutter, flutter_vmap)
    _remap_card_attr(model.flutter, 'density_flfact_id', flfact_vmap)
    _remap_card_attr(model.flutter, 'mach_flfact_id', flfact_vmap)
    _remap_card_attr(model.flutter, 'rfreq_velocity_flfact_id', flfact_vmap)

    # GUST / TRIM / CSSCHD
    _remap_card_attr(model.gust, 'gust_id', gust_vmap)
    _remap_card_attr(model.gust, 'dload_id', dload_vmap)
    _remap_comments(model.gust, gust_vmap)
    _remap_card_attr(model.trim, 'trim_id', trim_vmap)
    _remap_comments(model.trim, trim_vmap)
    _remap_card_attr(model.trim2, 'trim_id', trim_vmap)
    _remap_comments(model.trim2, trim_vmap)
    _remap_card_attr(model.csschd, 'csschd_id', csschd_vmap)
    _remap_comments(model.csschd, csschd_vmap)


def _apply_optimization_renumbering(model: BDF,
                                    dresp_vmap: _VectorMapper,
                                    dconstr_vmap: _VectorMapper,
                                    table_vmap: _VectorMapper) -> None:
    """Remaps DRESP1/2 and DCONSTR/DCONADD IDs."""
    _remap_card_attr(model.dresp1, 'dresp_id', dresp_vmap)
    _remap_comments(model.dresp1, dresp_vmap)
    _remap_card_attr(model.dresp2, 'dresp_id', dresp_vmap)
    _remap_comments(model.dresp2, dresp_vmap)

    _remap_card_attr(model.dconstr, 'dconstr_id', dconstr_vmap)
    _remap_card_attr(model.dconstr, 'dresp_id', dresp_vmap)
    _remap_card_attr(model.dconstr, 'lower_table', table_vmap)
    _remap_card_attr(model.dconstr, 'upper_table', table_vmap)
    _remap_comments(model.dconstr, dconstr_vmap)

    _remap_card_attr(model.dconadd, 'sid', dconstr_vmap)
    _remap_card_attr(model.dconadd, 'sids', dconstr_vmap)
    _remap_comments(model.dconadd, dconstr_vmap)


def _apply_nonvectorized_renumbering(model: BDF,
                                     nid_vmap: _VectorMapper,
                                     eid_vmap: _VectorMapper) -> None:
    """Updates node/element IDs on PARAM,GRDPNT, DMIG, RCROSS, and RVDOF."""
    # PARAM,GRDPNT
    if 'GRDPNT' in model.params and not nid_vmap.is_empty:
        param = model.params['GRDPNT']
        grdpnt = param.values[0]
        if isinstance(grdpnt, integer_types) and grdpnt > 0:
            param.values[0] = nid_vmap.map_scalar(grdpnt)

    # DMIG
    if not nid_vmap.is_empty:
        for name, dmig in model.dmig.items():
            if name == 'UACCEL':
                continue
            dmig.GCi = _renumber_dmig_gc(dmig.GCi, nid_vmap)
            dmig.GCj = _renumber_dmig_gc(dmig.GCj, nid_vmap)

    # RCROSS / RCROSSC
    for rcrosses in model.rcrosses.values():
        for rcross in rcrosses:
            (rtype1, _), (rtype2, _) = rcross.response_types_ids()
            vmap1 = eid_vmap if rtype1 in RCROSS_ELEMENT_RTYPES else nid_vmap
            vmap2 = eid_vmap if rtype2 in RCROSS_ELEMENT_RTYPES else nid_vmap
            rcross.id1 = vmap1.map_scalar(rcross.id1)
            rcross.id2 = vmap2.map_scalar(rcross.id2)


def _renumber_dmig_gc(gc: np.ndarray, nid_vmap: _VectorMapper) -> np.ndarray:
    """Vectorized remap of grid IDs in a DMIG GCi/GCj ``(nnz, 2)`` array."""
    gc_array = np.array(gc, dtype='int64')
    if gc_array.size == 0:
        return gc_array
    gc_array = gc_array.reshape(-1, 2)
    gc_array[:, 0] = nid_vmap.map_array(gc_array[:, 0], min_val=1)
    return gc_array


def _update_case_control(model: BDF,
                         mapper: dict[str, dict[int, int]]) -> None:
    """Updates Case Control Deck references to match renumbered Bulk Data IDs."""
    case_control = model.case_control_deck
    if case_control is None:
        return

    case_control_card_to_key = {
        'MPC': 'mpcs',
        'SPC': 'spcs',
    }

    elemental_quantities = {
        'STRESS', 'STRAIN', 'FORCE', 'ESE', 'EKE',
        'ELFORCE', 'ELSTRESS', 'FLUX', 'THERMAL',
    }
    nodal_quantities = {
        'DISPLACEMENT', 'VELOCITY', 'ACCELERATION', 'SPCFORCES', 'MPCFORCES',
        'GPFORCES', 'SDISPLACEMENT', 'OLOAD', 'GPFORCE',
        'DISP', 'VELO', 'ACCE', 'SPCF', 'MPCF',
    }
    mapper_quantities = {
        'FREQUENCY', 'DLOAD', 'LOAD', 'LOADSET', 'SPC', 'MPC',
        'METHOD', 'METHOD(FLUID)', 'CMETHOD',
        'TSTEP', 'TSTEPNL', 'NLPARM', 'NLPCI',
        'SDAMPING', 'SDAMPING(FLUID)',
        'DAMPING', 'DAMPING(FLUID)',
        'DESSUB', 'DESGLB', 'DESOBJ',
        'GUST', 'SUPORT1', 'TRIM', 'IC', 'CSSCHD', 'FMETHOD',
        'TFL', 'CLOAD', 'NSM', 'DEFORM',
        'TEMP', 'TEMPERATURE', 'TEMPERATURE(LOAD)',
        'TEMPERATURE(INITIAL)', 'TEMPERATURE(BOTH)', 'TEMPERATURE(MATERIAL)',
    }
    skip_keys = {
        'TITLE', 'ECHO', 'ANALYSIS', 'SUBTITLE', 'LABEL', 'SUBSEQ', 'OUTPUT',
        'TCURVE', 'XTITLE', 'YTITLE', 'AECONFIG', 'AESYMXZ', 'MAXLINES',
        'PARAM', 'CONTOUR', 'PTITLE', 'PLOTTER', 'K2PP', 'M2PP', 'B2PP',
        'CSCALE', 'XGRID LINES', 'YGRID LINES', 'YMIN', 'YMAX',
        'LINE', 'XAXIS', 'YAXIS', 'AUTOSPC', 'STATSUB', 'ADAPT', 'DATAREC',
        'CURVELINESYMBOL', 'SUPER', 'BOUTPUT', 'OUTRCV', 'RANDOM',
        'DSAPRT(END=SENS)=ALL', 'DSAPRT=(END=SENS)',
    }

    nid_map = mapper['nodes']
    eid_map = mapper['elements']
    sets_analyzed: set[tuple[int, int]] = set()
    global_subcase = case_control.subcases.get(0)

    for isubcase, subcase in sorted(case_control.subcases.items()):
        for key, values in sorted(subcase.params.items()):
            if key in skip_keys or key == '' or key.startswith('SET ') or key.startswith('XYPRINT'):
                continue

            value, options, param_type = values
            if not isinstance(value, integer_types):
                continue

            mapper_key = case_control_card_to_key.get(key, key)
            if key in mapper_quantities:
                kmap = mapper.get(mapper_key, {})
                if int(value) in kmap:
                    subcase.update(key, kmap[int(value)], options, param_type)
                elif kmap:
                    raise KeyError(
                        f'Could not find id={value} in {key} dictionary\n{kmap}'
                    )
            elif key in elemental_quantities or key in nodal_quantities:
                seti = f'SET {int(value)}'
                if seti not in subcase:
                    model.log.warning(f'CaseControl {key}={value}: {seti} not found; skipping')
                    continue
                set_vals, seti_key = subcase.get_parameter(seti)
                id_map = eid_map if key in elemental_quantities else nid_map

                # Update subcase's SET if defined there, and global_subcase's SET
                # if it was inherited from global_subcase (CaseControlDeck copies
                # global SETs into each subcase's params).
                targets = []
                if seti in subcase.params:
                    targets.append((isubcase, subcase))
                if (global_subcase is not None and global_subcase is not subcase
                        and seti in global_subcase.params):
                    gvals, _ = global_subcase.get_parameter(seti)
                    if gvals == set_vals:
                        targets.append((0, global_subcase))
                elif not targets and global_subcase is not None and seti in global_subcase.params:
                    targets.append((0, global_subcase))

                for owner_id, owner_subcase in targets:
                    if (owner_id, int(seti_key)) in sets_analyzed:
                        continue
                    sets_analyzed.add((owner_id, int(seti_key)))
                    new_vals = []
                    missing = []
                    for v in set_vals:
                        vi = int(v)
                        if vi in id_map:
                            new_vals.append(id_map[vi])
                        else:
                            missing.append(vi)
                    if missing:
                        model.log.warning(f'  CaseControl {seti} ({key}): missing ids={missing}...dropping')
                    if new_vals:
                        owner_subcase.update(seti, new_vals, seti_key, 'SET-type')
            else:
                model.log.warning(f'bdf_renumber: skipping unhandled CaseControl {key}={value}')


# ======================================================================
# Public helper functions matching pyNastran.bdf.mesh_utils.bdf_renumber
# ======================================================================

def get_renumber_starting_ids_from_model(model: BDF) -> dict[str, int]:
    """
    Gets a ``starting_id_dict`` with IDs strictly greater than the maximum
    existing IDs in ``model``.
    """
    all_elem_cards = _unique_cards(
        model.element_cards + model.rigid_element_cards + model.plot_element_cards
    )
    eids = _collect_unique_ids(all_elem_cards, attr_name='element_id', min_val=1)
    pids = _collect_unique_ids(model.property_cards, min_val=1)
    mids = _collect_unique_ids(model.material_cards + [model.matf10c], attr_name='material_id', min_val=1)
    cids = _collect_unique_ids([model.coord], attr_name='coord_id', min_val=0)
    nids = _collect_unique_ids([model.grid, model.point], min_val=1)
    spoint_ids = _collect_unique_ids([model.spoint, model.epoint], attr_name='ids', min_val=1)
    all_point_ids = np.hstack([nids, spoint_ids]) if (len(nids) or len(spoint_ids)) else np.array([], dtype='int64')
    set_ids = _collect_unique_ids(model.setx_cards, attr_name='set_id', min_val=1)
    spline_ids = _collect_unique_ids(model.aero_spline_cards, attr_name='spline_id', min_val=1)

    caero_max = 0
    if model.caero1.n > 0:
        nchord, nspan = model.caero1.shape
        caero_max = max(caero_max, int((model.caero1.element_id + nchord * nspan - 1).max()))
    for card in (model.caero2, model.caero3, model.caero4, model.caero5, model.caero7):
        if card.n > 0:
            caero_max = max(caero_max, int(card.element_id.max()))

    return {
        'cid': int(cids.max()) + 1 if len(cids) else 1,
        'nid': int(all_point_ids.max()) + 1 if len(all_point_ids) else 1,
        'eid': int(eids.max()) + 1 if len(eids) else 1,
        'pid': int(pids.max()) + 1 if len(pids) else 1,
        'mid': int(mids.max()) + 1 if len(mids) else 1,
        'set_id': int(set_ids.max()) + 1 if len(set_ids) else 1,
        'spline_id': int(spline_ids.max()) + 1 if len(spline_ids) else 1,
        'caero_id': caero_max + 1,
    }


def get_starting_ids_dict_from_mapper(model: BDF,
                                      mapper: dict[str, dict[int, int]]) -> dict[str, int]:
    """Converts a ``mapper`` returned by ``bdf_renumber`` into the next ``starting_id_dict``."""
    starting_id_dict2: dict[str, int] = {}
    missed_keys: list[str] = []
    name_map = {
        'nodes': 'nid',
        'elements': 'eid',
        'properties': 'pid',
        'materials': 'mid',
        'coords': 'cid',
        'TFL': 'tf_id',
        'FREQUENCY': 'freq_id',
        'splines': 'spline_id',
        'METHOD': 'method_id',
        'CMETHOD': 'cmethod_id',
        'caeros': 'caero_id',
        'TSTEP': 'tstep_id',
        'TSTEPNL': 'tstepnl_id',
        'FLFACT': 'flfact_id',
        'FMETHOD': 'flutter_id',
        'spcs': 'spc_id',
        'mpcs': 'mpc_id',
        'LOAD': 'load_id',
        'DLOAD': 'dload_id',
        'RANDOM': 'dload_id',
        'NSM': 'nsm_id',
        'SUPORT': 'suport_id',
        'SUPORT1': 'suport1_id',
        'sets': 'set_id',
        'tables': 'table_id',
    }
    for key, old_new_map in mapper.items():
        if key in name_map:
            if not old_new_map:
                continue
            key2 = name_map[key]
            next_val = max(old_new_map.values()) + 1
            if key2 not in starting_id_dict2 or next_val > starting_id_dict2[key2]:
                starting_id_dict2[key2] = next_val
        elif old_new_map:
            missed_keys.append(key)
    if missed_keys:
        model.log.debug(f'bdf_renumber: missed_keys = {missed_keys}')
    return starting_id_dict2


def superelement_renumber(bdf_filename: PathLike | BDF,
                          bdf_filename_out: Optional[PathLike]=None,
                          size: int=8, is_double: bool=False,
                          starting_id_dict: Optional[dict[str, Optional[int]]]=None,
                          cards_to_skip: Optional[list[str]]=None,
                          log: Optional[SimpleLogger]=None,
                          debug: bool=False) -> BDF:
    """Renumbers a model and its superelement sub-models sequentially."""
    if starting_id_dict is None:
        starting_id_dict = {'cid': 1, 'nid': 1, 'eid': 1, 'pid': 1, 'mid': 1}

    model = _get_bdf_model(bdf_filename, cards_to_skip=cards_to_skip, log=log, debug=debug)
    _model, mapper = bdf_renumber(
        model, None,
        size=size, is_double=is_double,
        starting_id_dict=starting_id_dict, round_ids=False,
        cards_to_skip=None, log=log, debug=debug)

    starting_id_dict_new = get_starting_ids_dict_from_mapper(model, mapper)
    for _super_id, superelement in sorted(model.superelement_models.items()):
        _smodel, se_mapper = bdf_renumber(
            superelement, None,
            size=size, is_double=is_double,
            starting_id_dict=starting_id_dict_new, round_ids=False,
            cards_to_skip=None, log=log, debug=debug)
        starting_id_dict_new = get_starting_ids_dict_from_mapper(model, se_mapper)

    _write_bdf(model, bdf_filename_out, size=size, is_double=is_double)
    return model
