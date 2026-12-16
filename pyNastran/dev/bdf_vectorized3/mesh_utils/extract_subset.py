"""
defines:
 - new_model = extract_subset(model, nids=None, eids=None, pids=None, mids=None,
                              cids=None, spc_ids=None, mpc_ids=None, load_ids=None,
                              add_dependencies=False, remove_unreferenced=False,
                              copy=True)

Same interface as pyNastran.bdf.mesh_utils.extract_subset, but for the
vectorized BDF.

"""
from __future__ import annotations
from collections import defaultdict
from typing import Iterable, Optional, TYPE_CHECKING

import numpy as np

from pyNastran.dev.bdf_vectorized3.bdf import BDF
from pyNastran.dev.bdf_vectorized3.cards.base_card import VectorizedBaseCard
if TYPE_CHECKING:  # pragma: no cover
    from cpylog import SimpleLogger

# remove_unreferenced: card type -> (ids attribute, ids-per-row attribute, kind)
#  - ids-per-row=None: 1 id per row (or a 2D array, zero padded; e.g., PLOAD)
#  - FORCE1/2 and MOMENT1/2 G1-G4 (``nodes``) only define the direction,
#    so they don't count
#  - an id of 0 (RFORCE/RFORCE1 NID=0) means the row is global
ATTACH_MAP = {
    'FORCE': ('node_id', None, 'node'),
    'FORCE1': ('node_id', None, 'node'),
    'FORCE2': ('node_id', None, 'node'),
    'MOMENT': ('node_id', None, 'node'),
    'MOMENT1': ('node_id', None, 'node'),
    'MOMENT2': ('node_id', None, 'node'),
    'RFORCE': ('node_id', None, 'node'),
    'RFORCE1': ('node_id', None, 'node'),
    'SPC': ('node_id', None, 'node'),
    'SLOAD': ('nodes', None, 'node'),
    'SPCD': ('nodes', None, 'node'),
    'PLOAD': ('node_id', None, 'node'),
    'SPC1': ('node_id', 'nnodes', 'node'),
    'MPC': ('node_id', 'nnode', 'node'),
    'ACCEL1': ('nodes', 'nnodes', 'node'),
    'TEMP': ('node_id', 'nnodes', 'node'),
    'PLOAD1': ('element_id', None, 'element'),
    'DEFORM': ('elements', None, 'element'),
    'PLOAD2': ('element_ids', 'nelement', 'element'),
    'PLOAD4': ('element_ids', 'nelement', 'element'),
}
# cards that don't attach to a node/element; always kept
GLOBAL_TYPES = {'GRAV', 'ACCEL', 'LOAD', 'SPCADD', 'MPCADD', 'TEMPD'}


def extract_subset(model: BDF,
                   nids: Optional[Iterable[int]]=None,
                   eids: Optional[Iterable[int]]=None,
                   pids: Optional[Iterable[int]]=None,
                   mids: Optional[Iterable[int]]=None,
                   cids: Optional[Iterable[int]]=None,
                   spc_ids: Optional[Iterable[int]]=None,
                   mpc_ids: Optional[Iterable[int]]=None,
                   load_ids: Optional[Iterable[int]]=None,
                   add_dependencies: bool=False,
                   remove_unreferenced: bool=False,
                   copy: bool=True,
                   log: Optional[SimpleLogger]=None) -> BDF:
    """
    Creates a new vectorized BDF containing only the requested cards.

    Parameters
    ----------
    model : BDF
        the source model (set up; e.g., from read_bdf)
    nids : list[int]; default=None
        GRID ids
    eids : list[int]; default=None
        element ids; searched in the elements (including masses),
        rigid elements, and plot elements
    pids : list[int]; default=None
        property ids
    mids : list[int]; default=None
        material ids; searched in the structural (MAT1, ...) and
        thermal (MAT4, MAT5) materials
    cids : list[int]; default=None
        coordinate system ids; cid=0 is always kept
    spc_ids : list[int]; default=None
        SPC set ids; all SPC/SPC1 and SPCADD cards with that id
    mpc_ids : list[int]; default=None
        MPC set ids; all MPC and MPCADD cards with that id
    load_ids : list[int]; default=None
        load set ids; all static loads (FORCE, PLOAD4, GRAV, ...),
        thermal loads, and LOAD cards with that id
    add_dependencies : bool; default=False
        False: add exactly the requested cards
        True: also add the cards they reference (from each card's
        ``set_used``):
         - elements/rigid elements/plot elements -> nodes, properties,
           coords (whatever set_used reports)
         - properties -> materials, coords
         - nodes -> CP/CD coords
         - coords -> RID coords, CORD1x nodes (and their coords)
    remove_unreferenced : bool; default=False
        False: add every SPC/MPC/load row in the requested sets
        True: skip SPC/MPC/load rows that don't attach to any of the
        new model's nodes (node cards; e.g., FORCE, SPC1, MPC) or
        elements (element cards; e.g., PLOAD4, PLOAD1). A row that
        attaches to at least one of them is added unchanged.
    copy : bool; default=True
        True: the new model gets independent copies of the cards
        False: a card whose rows are all kept is shared with ``model``
        (the same object). Partially kept cards are always copied
        (numpy fancy indexing). Don't modify the new model, since that
        can change ``model``.
    log : SimpleLogger; default=None
        the log for the new model; defaults to model.log

    Returns
    -------
    new_model : BDF
        the new model (set up, without the geometry check)

    Raises
    ------
    KeyError
        an id (requested or, with add_dependencies, referenced) was not
        found in any of the searched cards; all missing ids are listed

    Notes
    -----
    Executive control, case control, and PARAMs are not copied.

    The vectorized reader stores some cards as one row per node
    (SPC, SLOAD), so remove_unreferenced filters those per node
    (e.g., SPC 1 with nodes 2 and 8 keeps only node 2 if node 8 is not
    in the subset). Multi-node rows (SPC1, MPC, TEMP, ACCEL1, PLOAD,
    PLOAD2, PLOAD4) are kept whole if any id is in the subset.

    add_dependencies only finds what ``set_used`` reports; e.g., shell
    MCID coords and CBAR/CBEAM G0 nodes may be missed (TODO).
    It doesn't follow SPC/MPC/load cards (e.g., FORCE CID) or material
    tables (MATT1, MATS1, TABLEM1, ...).

    With remove_unreferenced=True:
     - Cards that don't attach to a node/element (GRAV, ACCEL, LOAD,
       SPCADD, MPCADD, TEMPD, RFORCE with NID=0) are always added.
     - Card types that aren't handled are added and a warning is logged.
     - A LOAD/SPCADD/MPCADD may reference a set that ends up empty.

    """
    if log is None:
        log = model.log
    new_model = BDF(log=log)

    node_cards = [model.grid]
    element_cards = _unique_cards(model.element_cards + model.rigid_element_cards +
                                  model.plot_element_cards)
    property_cards = _unique_cards(model.property_cards)
    material_cards = _unique_cards(model.structural_material_cards +
                                   model.thermal_material_cards)
    coord_cards = [model.coord]
    spc_cards = [model.spc, model.spc1, model.spcadd]
    mpc_cards = [model.mpc, model.mpcadd]
    load_cards = _unique_cards(model.load_cards)

    nids = _to_array(nids)
    eids = _to_array(eids)
    pids = _to_array(pids)
    mids = _to_array(mids)
    cids = _to_array(cids)
    if add_dependencies:
        nids, pids, mids, cids = _add_dependency_ids(
            log, node_cards, element_cards, property_cards, coord_cards,
            nids, eids, pids, mids, cids)
    if cids is not None:
        # cid=0 is created by BDF(); slicing COORD replaces it, so keep it
        cids = np.union1d(cids, [0])

    new_cards = _get_new_cards(model, new_model)
    missing: dict[str, list[int]] = {}
    add = dict(new_cards=new_cards, missing=missing, copy=copy)
    _add_by_id(nids, 'nids', node_cards, **add)
    _add_by_id(eids, 'eids', element_cards, **add)
    _add_by_id(pids, 'pids', property_cards, **add)
    _add_by_id(mids, 'mids', material_cards, **add)
    _add_by_id(cids, 'cids', coord_cards, **add)

    attached = None
    removed: dict[str, int] = {}
    unhandled_types: set[str] = set()
    if remove_unreferenced:
        nids_kept = new_model.grid.node_id
        eids_kept = _hstack_ids(new_model, element_cards, new_cards)
        attached = (nids_kept, eids_kept, removed, unhandled_types)

    add_sets = dict(attached=attached, **add)
    _add_by_id(_to_array(spc_ids), 'spc_ids', spc_cards, **add_sets)
    _add_by_id(_to_array(mpc_ids), 'mpc_ids', mpc_cards, **add_sets)
    _add_by_id(_to_array(load_ids), 'load_ids', load_cards, **add_sets)

    if missing:
        msg = 'extract_subset: ids not found\n'
        for name, ids in missing.items():
            msg += f'  {name} = {ids}\n'
        raise KeyError(msg)

    if remove_unreferenced:
        if unhandled_types:
            log.warning('extract_subset: remove_unreferenced is not supported for '
                        f'{sorted(unhandled_types)}; added them unchanged')
        if removed:
            log.info(f'extract_subset: removed unreferenced rows {removed}')
    # a subset without its dependencies (e.g., a CBAR without its PBAR)
    # fails the geometry check, so skip it
    new_model.setup(run_geom_check=False)
    return new_model


def _to_array(ids: Optional[Iterable[int]]) -> Optional[np.ndarray]:
    """converts the ids to a sorted, unique array, keeping None (not requested)"""
    if ids is None:
        return None
    return np.unique(np.asarray(list(ids), dtype='int64'))


def _unique_cards(cards: list[VectorizedBaseCard]) -> list[VectorizedBaseCard]:
    """removes duplicate cards (e.g., CTRIAX is in element_cards twice)"""
    out = []
    ids = set()
    for card in cards:
        if id(card) not in ids:
            ids.add(id(card))
            out.append(card)
    return out


def _get_new_cards(model: BDF, new_model: BDF) -> dict[int, tuple[str, VectorizedBaseCard]]:
    """maps id(source card) -> (attribute name, new model card)"""
    new_attrs = {id(card): name for name, card in vars(new_model).items()
                 if isinstance(card, VectorizedBaseCard)}
    new_cards = {}
    for card, new_card in zip(model._cards_to_setup, new_model._cards_to_setup):
        assert card.type == new_card.type, (card.type, new_card.type)
        new_cards[id(card)] = (new_attrs.get(id(new_card)), new_card)
    return new_cards


def _hstack_ids(new_model: BDF, cards: list[VectorizedBaseCard],
                new_cards: dict[int, tuple[str, VectorizedBaseCard]]) -> np.ndarray:
    """gets the ids of the new model's version of the cards"""
    ids = [getattr(new_model, new_cards[id(card)][0])._ids for card in cards
           if new_cards[id(card)][0] is not None]
    ids = [idsi for idsi in ids if len(idsi)]
    return np.hstack(ids) if ids else np.array([], dtype='int32')


def _add_dependency_ids(log: SimpleLogger,
                        node_cards: list[VectorizedBaseCard],
                        element_cards: list[VectorizedBaseCard],
                        property_cards: list[VectorizedBaseCard],
                        coord_cards: list[VectorizedBaseCard],
                        nids: Optional[np.ndarray],
                        eids: Optional[np.ndarray],
                        pids: Optional[np.ndarray],
                        mids: Optional[np.ndarray],
                        cids: Optional[np.ndarray],
                        ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Gets the requested ids plus the ids referenced by the requested
    elements, properties, nodes, and coords (using set_used).

    Returns
    -------
    nids, pids, mids, cids : np.ndarray
        the requested + referenced ids
    """
    used = defaultdict(list)
    _set_used(log, element_cards, eids, used)
    pids_all = _union(pids, used['property_id'])
    _set_used(log, property_cards, pids_all, used)
    mids_all = _union(mids, used['material_id'])

    # nodes and coords reference each other (CP/CD, CORD1x nodes, RID);
    # loop until nothing new is found
    nids_all = _union(nids, used['node_id'])
    cids_all = _union(cids, used['coord_id'])
    nids_checked = np.array([], dtype='int64')
    cids_checked = np.array([], dtype='int64')
    while True:
        nids_all = nids_all[nids_all > 0]
        cids_all = cids_all[cids_all >= 0]  # CONM2 CID=-1 is absolute basic
        new_nids = np.setdiff1d(nids_all, nids_checked)
        new_cids = np.setdiff1d(cids_all, cids_checked)
        if len(new_nids) == 0 and len(new_cids) == 0:
            break
        used = defaultdict(list)
        _set_used(log, node_cards, new_nids, used)
        _set_used(log, coord_cards, new_cids, used)
        nids_checked = np.union1d(nids_checked, new_nids)
        cids_checked = np.union1d(cids_checked, new_cids)
        nids_all = _union(nids_all, used['node_id'])
        cids_all = _union(cids_all, used['coord_id'])

    pids_all = pids_all[pids_all > 0]
    mids_all = mids_all[mids_all > 0]
    return nids_all, pids_all, mids_all, cids_all


def _union(ids: Optional[np.ndarray], used: list[np.ndarray]) -> np.ndarray:
    """gets the unique ids from ids (may be None) and the set_used arrays"""
    arrays = [np.asarray(arr, dtype='int64').ravel() for arr in used]
    if ids is not None:
        arrays.append(ids.astype('int64'))
    if not arrays:
        return np.array([], dtype='int64')
    return np.unique(np.hstack(arrays))


def _set_used(log: SimpleLogger,
              cards: list[VectorizedBaseCard],
              ids: Optional[np.ndarray],
              used: dict[str, list[np.ndarray]]) -> None:
    """calls set_used on the rows of each card with an id in ids"""
    if ids is None or len(ids) == 0:
        return
    for card in cards:
        if card.n == 0:
            continue
        i = np.flatnonzero(np.isin(card._ids, ids))
        if len(i) == 0:
            continue
        if not hasattr(card, 'set_used'):
            log.warning(f'extract_subset: {card.type} does not support set_used; '
                        'add_dependencies skips it')
            continue
        card.slice_card_by_index(i).set_used(used)


def _add_by_id(ids: Optional[np.ndarray],
               name: str,
               cards: list[VectorizedBaseCard],
               new_cards: dict[int, tuple[str, VectorizedBaseCard]],
               missing: dict[str, list[int]],
               copy: bool,
               attached: Optional[tuple]=None) -> None:
    """
    Adds the rows of each card with an id in ``ids`` to the new model.

    For set cards (SPC1, FORCE, ...), the id is the set id, so many rows
    may match. If ``attached`` is given, rows that don't attach to the
    kept nodes/elements are skipped (see remove_unreferenced).
    """
    if ids is None:
        return

    found = []
    for card in cards:
        if card.n == 0:
            continue
        card_ids = card._ids
        is_in = np.isin(card_ids, ids)
        if not is_in.any():
            continue
        found.append(card_ids[is_in])

        if attached is not None:
            nids_kept, eids_kept, removed, unhandled_types = attached
            is_attached = _is_attached(card, nids_kept, eids_kept, unhandled_types)
            nremoved = (is_in & ~is_attached).sum()
            if nremoved:
                removed[card.type] = removed.get(card.type, 0) + int(nremoved)
            is_in &= is_attached
            if not is_in.any():
                continue

        attr_name, new_card = new_cards[id(card)]
        if not copy and is_in.all() and attr_name is not None:
            # share the whole card
            setattr(new_card.model, attr_name, card)
            continue
        i = np.flatnonzero(is_in)
        card.__apply_slice__(new_card, i)

    found_ids = np.unique(np.hstack(found)) if found else np.array([], dtype=ids.dtype)
    missing_ids = np.setdiff1d(ids, found_ids)
    if len(missing_ids):
        missing[name] = missing_ids.tolist()


def _is_attached(card: VectorizedBaseCard,
                 nids: np.ndarray, eids: np.ndarray,
                 unhandled_types: set[str]) -> np.ndarray:
    """
    Is each SPC/MPC/load row attached to any of the nodes/elements?

    Global cards (e.g., GRAV) and unhandled card types are True;
    unhandled types are added to ``unhandled_types``.
    """
    n = card.n
    card_type = card.type
    if card_type in GLOBAL_TYPES:
        return np.ones(n, dtype='bool')
    if card_type not in ATTACH_MAP:
        unhandled_types.add(card_type)
        return np.ones(n, dtype='bool')

    ids_name, count_name, kind = ATTACH_MAP[card_type]
    ids = np.asarray(getattr(card, ids_name))
    if count_name is None:
        # 1 id per row or (n, m) zero padded (e.g., PLOAD)
        ids = ids.reshape(n, -1)
        counts = np.full(n, ids.shape[1], dtype='int64')
        ids = ids.ravel()
    else:
        counts = np.asarray(getattr(card, count_name), dtype='int64')
    assert len(counts) == n and counts.sum() == len(ids), (card_type, counts, ids)

    keep_ids = nids if kind == 'node' else eids
    irow = np.repeat(np.arange(n), counts)
    nin = np.bincount(irow, weights=np.isin(ids, keep_ids), minlength=n)
    # a row with no positive ids (RFORCE NID=0) is global
    npositive = np.bincount(irow, weights=(ids > 0), minlength=n)
    return (nin > 0) | (npositive == 0)
