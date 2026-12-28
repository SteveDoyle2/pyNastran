"""
defines:
 - new_model = extract_subset(model, nids=None, eids=None, pids=None, mids=None,
                              cids=None, spc_ids=None, mpc_ids=None, load_ids=None,
                              add_dependencies=False, remove_unreferenced=False,
                              copy=True)

"""
from __future__ import annotations
from collections import defaultdict
from typing import Any, Callable, Iterable, Optional, TYPE_CHECKING

from pyNastran.bdf.bdf import BDF
from pyNastran.bdf.mesh_utils.remove_unused import (
    PROPERTY_TYPES_WITH_REFS, _store_elements, _store_masses, _store_properties)
if TYPE_CHECKING:  # pragma: no cover
    from cpylog import SimpleLogger

# cards that attach to one node (FORCE1/2 and MOMENT1/2 G1-G4 only define
# the direction, so they don't count)
NODE_ID_TYPES = {'FORCE', 'FORCE1', 'FORCE2', 'MOMENT', 'MOMENT1', 'MOMENT2'}
# cards that attach to a list of nodes; an empty list (RFORCE/RFORCE1 with
# NID=0) means the card is global
NODE_IDS_TYPES = {'SPC', 'SPC1', 'MPC', 'SPCD', 'SLOAD', 'PLOAD', 'ACCEL1',
                  'RFORCE', 'RFORCE1'}
# cards that attach to a list of elements
ELEMENT_IDS_TYPES = {'PLOAD2', 'PLOAD4', 'QVOL', 'QBDY1', 'QBDY3'}
# cards that attach to one element
EID_TYPES = {'PLOAD1', 'PLOADX1', 'DEFORM', 'QBDY2'}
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
    Creates a new BDF containing only the requested cards.

    Parameters
    ----------
    model : BDF
        the source model (cross-referenced or not)
    nids : list[int]; default=None
        GRID ids (model.nodes)
    eids : list[int]; default=None
        element ids; searched in model.elements, model.rigid_elements,
        model.masses, and model.plotels
    pids : list[int]; default=None
        property ids; searched in model.properties and model.properties_mass
    mids : list[int]; default=None
        material ids; searched in model.materials and model.thermal_materials
    cids : list[int]; default=None
        coordinate system ids; cid=0 is skipped (it always exists)
    spc_ids : list[int]; default=None
        SPC set ids; all SPC/SPC1 and SPCADD cards with that id
    mpc_ids : list[int]; default=None
        MPC set ids; all MPC and MPCADD cards with that id
    load_ids : list[int]; default=None
        load set ids; all static loads (FORCE, PLOAD4, GRAV, ...) and
        LOAD cards with that id
    add_dependencies : bool; default=False
        False: add exactly the requested cards
        True: also add the cards they reference:
         - elements/rigid elements/masses/plotels -> nodes, properties,
           materials (e.g., CONROD), coords (e.g., CQUAD4 MCID, CBUSH CID),
           orientation nodes (CBAR/CBEAM/CBUSH/CGAP G0)
         - properties -> materials, coords (PCOMPS CORDM, PLPLANE CID)
         - nodes -> CP/CD coords
         - coords -> RID coords, CORD1x nodes (and their coords)
    remove_unreferenced : bool; default=False
        False: add every SPC/MPC/load card in the requested sets
        True: skip SPC/MPC/load cards that don't attach to any of the
        new model's nodes (node cards; e.g., FORCE, SPC1, MPC) or
        elements (element cards; e.g., PLOAD4, PLOAD1). A card that
        attaches to at least one of them is added unchanged (all of its fields).
    copy : bool; default=True
        True: the new model gets independent copies of the cards
        False: the new model holds the same card objects as ``model``.
        Much faster; use it to write out a subset. Don't modify or
        cross-reference the new model, since that changes ``model``.
    log : SimpleLogger; default=None
        the log for the new model; defaults to model.log

    Returns
    -------
    new_model : BDF
        the new model; with copy=True, it is un-cross-referenced

    Raises
    ------
    KeyError
        an id (requested or, with add_dependencies, referenced) was not
        found in any of the searched dictionaries; all missing ids are listed

    Notes
    -----
    copy=True re-adds ``card.repr_fields()`` (with the card comment), so
    the new model shares no objects with the old one.
    Executive control, case control, and PARAMs are not copied.

    add_dependencies doesn't follow SPC/MPC/load cards (e.g., FORCE CID)
    or material tables (MATT1, MATS1, TABLEM1, ...).

    With remove_unreferenced=True:
     - Cards that don't attach to a node/element (GRAV, ACCEL, LOAD,
       SPCADD, MPCADD, TEMPD, RFORCE with NID=0) are always added.
     - Card types that aren't handled are added and a warning is logged.
     - A LOAD/SPCADD/MPCADD may reference a set that ends up empty.

    """
    if log is None:
        log = model.log
    new_model = BDF(log=log)

    nids = _to_set(nids)
    eids = _to_set(eids)
    pids = _to_set(pids)
    mids = _to_set(mids)
    cids = _to_set(cids)
    if add_dependencies:
        nids, pids, mids, cids = _add_dependency_ids(model, nids, eids, pids, mids, cids)
    if cids is not None:
        # cid=0 is created by BDF()
        cids.discard(0)

    missing: dict[str, list[int]] = {}
    add = dict(model=model, new_model=new_model, missing=missing, copy=copy)
    _add_by_id(nids, 'nids', ['nodes'], **add)
    _add_by_id(eids, 'eids', ['elements', 'rigid_elements', 'masses', 'plotels'], **add)
    _add_by_id(pids, 'pids', ['properties', 'properties_mass'], **add)
    _add_by_id(mids, 'mids', ['materials', 'thermal_materials'], **add)
    _add_by_id(cids, 'cids', ['coords'], **add)

    is_kept = None
    if remove_unreferenced:
        nids_kept = set(new_model.nodes)
        eids_kept = (set(new_model.elements) | set(new_model.rigid_elements) |
                     set(new_model.masses) | set(new_model.plotels))
        unhandled_types: set[str] = set()

        def is_kept(card: Any) -> bool:
            return _is_attached(card, nids_kept, eids_kept, unhandled_types)

    # these dictionaries hold lists of cards per set id
    removed: dict[str, int] = {}
    add_sets = dict(is_list=True, is_kept=is_kept, removed=removed, **add)
    _add_by_id(spc_ids, 'spc_ids', ['spcs', 'spcadds'], **add_sets)
    _add_by_id(mpc_ids, 'mpc_ids', ['mpcs', 'mpcadds'], **add_sets)
    _add_by_id(load_ids, 'load_ids', ['loads', 'load_combinations'], **add_sets)

    if missing:
        msg = 'extract_subset: ids not found\n'
        for name, ids in missing.items():
            msg += f'  {name} = {ids}\n'
        raise KeyError(msg)

    # BDF.add_card stores parse errors instead of raising
    if new_model._iparse_errors:
        msg = f'extract_subset: {new_model._iparse_errors} card(s) failed to copy\n'
        for card, error in new_model._stored_parse_errors:
            msg += f'{card}\n{"".join(error)}\n'
        raise RuntimeError(msg)

    if remove_unreferenced:
        if unhandled_types:
            log.warning('extract_subset: remove_unreferenced is not supported for '
                        f'{sorted(unhandled_types)}; added them unchanged')
        if removed:
            log.info(f'extract_subset: removed unreferenced cards {removed}')
    return new_model


def _to_set(ids: Optional[Iterable[int]]) -> Optional[set[int]]:
    """converts the ids to a set, keeping None (not requested)"""
    return None if ids is None else set(ids)


def _add_dependency_ids(model: BDF,
                        nids: Optional[set[int]],
                        eids: Optional[set[int]],
                        pids: Optional[set[int]],
                        mids: Optional[set[int]],
                        cids: Optional[set[int]],
                        ) -> tuple[set[int], set[int], set[int], set[int]]:
    """
    Gets the requested ids plus the ids referenced by the requested
    elements, properties, nodes, and coords.

    Returns
    -------
    nids, pids, mids, cids : set[int]
        the requested + referenced ids
    """
    nids_used: set[int] = set()
    pids_used: set[int] = set()
    mids_used: set[int] = set()
    cids_used: set[int] = set()

    # elements -> nodes, properties, materials, coords
    elements_by_type = defaultdict(list)
    masses_by_type = defaultdict(list)
    for eid in (eids or ()):
        if eid in model.elements:
            elements_by_type[model.elements[eid].type].append(eid)
        elif eid in model.rigid_elements:
            elem = model.rigid_elements[eid]
            nids_used.update(elem.independent_nodes)
            nids_used.update(elem.dependent_nodes)
        elif eid in model.masses:
            masses_by_type[model.masses[eid].type].append(eid)
        elif eid in model.plotels:
            nids_used.update(model.plotels[eid].node_ids)
        # missing eids are reported by _add_by_id

    for card_type, eids_type in elements_by_type.items():
        try:
            _store_elements(card_type, model, eids_type,
                            nids_used, pids_used, mids_used, cids_used)
        except NotImplementedError:
            # _store_elements doesn't support every element; use the nodes
            # and property, which covers the common case
            model.log.warning(f'extract_subset: add_dependencies only uses the nodes '
                              f'and property of {card_type}')
            for eid in eids_type:
                elem = model.elements[eid]
                nids_used.update(elem.node_ids)
                if hasattr(elem, 'Pid'):
                    pids_used.add(elem.Pid())
    for card_type, eids_type in masses_by_type.items():
        _store_masses(card_type, model, eids_type, nids_used, pids_used, cids_used)

    # properties -> materials, coords, nodes
    pids_all = (pids or set()) | pids_used
    props_by_type = defaultdict(list)
    for pid in pids_all:
        if pid in model.properties and model.properties[pid].type in PROPERTY_TYPES_WITH_REFS:
            props_by_type[model.properties[pid].type].append(pid)
    for card_type, pids_type in props_by_type.items():
        # thermal materials (PDAMP5) are searched with the other materials
        _store_properties(card_type, model, pids_type,
                          nids_used, mids_used, mids_used, cids_used)

    # nodes and coords reference each other (CP/CD, CORD1x nodes, RID);
    # loop until nothing new is found
    nids_all = (nids or set()) | nids_used
    cids_all = (cids or set()) | cids_used
    nids_checked: set[int] = set()
    cids_checked: set[int] = set()
    while True:
        nids_all.discard(0)
        nids_all.discard(None)
        cids_all.discard(None)
        cids_all.discard(-1)  # CONM2 CID=-1 is absolute basic
        new_nids = nids_all - nids_checked
        new_cids = cids_all - cids_checked
        if not new_nids and not new_cids:
            break
        for nid in new_nids:
            if nid in model.nodes:
                node = model.nodes[nid]
                cids_all.add(node.Cp())
                cd = node.Cd()
                if cd >= 0:  # CD=-1 is a fluid grid
                    cids_all.add(cd)
        for cid in new_cids:
            if cid == 0 or cid not in model.coords:
                continue
            coord = model.coords[cid]
            if coord.type in {'CORD1R', 'CORD1C', 'CORD1S'}:
                nids_all.update(coord.node_ids)
            elif coord.type in {'CORD2R', 'CORD2C', 'CORD2S'}:
                cids_all.add(coord.Rid())
        nids_checked |= new_nids
        cids_checked |= new_cids

    pids_all.discard(None)
    mids_all = (mids or set()) | mids_used
    mids_all.discard(None)
    mids_all.discard(0)
    return nids_all, pids_all, mids_all, cids_all


def _add_by_id(ids: Optional[Iterable[int]],
               name: str,
               dict_names: list[str],
               model: BDF,
               new_model: BDF,
               missing: dict[str, list[int]],
               copy: bool,
               is_list: bool=False,
               is_kept: Optional[Callable[[Any], bool]]=None,
               removed: Optional[dict[str, int]]=None) -> None:
    """
    Adds each card with an id in ``ids`` from the first model dictionary
    in ``dict_names`` that has it.

    If ``is_list`` is True, each dictionary value is a list of cards
    (e.g., model.spcs) and every dictionary that has the id contributes
    its cards (e.g., SPC1s from model.spcs and the SPCADD from model.spcadds).
    Cards where ``is_kept(card)`` is False are skipped and counted in ``removed``.
    """
    if ids is None:
        return

    missing_ids = []
    for id_ in sorted(set(ids)):
        found = False
        for dict_name in dict_names:
            cards_dict = getattr(model, dict_name)
            if id_ not in cards_dict:
                continue
            found = True
            if is_list:
                for card in cards_dict[id_]:
                    if is_kept is not None and not is_kept(card):
                        removed[card.type] = removed.get(card.type, 0) + 1
                        continue
                    _add_card(new_model, dict_name, id_, card, is_list, copy)
            else:
                _add_card(new_model, dict_name, id_, cards_dict[id_], is_list, copy)
                break
        if not found:
            missing_ids.append(id_)

    if missing_ids:
        missing[name] = missing_ids


def _is_attached(card: Any, nids: set[int], eids: set[int],
                 unhandled_types: set[str]) -> bool:
    """
    Is an SPC/MPC/load card attached to any of the nodes/elements?

    Global cards (e.g., GRAV) and unhandled card types return True;
    unhandled types are added to ``unhandled_types``.
    """
    card_type = card.type
    if card_type in GLOBAL_TYPES:
        return True
    if card_type in NODE_ID_TYPES:
        return card.node_id in nids
    if card_type in NODE_IDS_TYPES:
        card_nids = card.node_ids
        return not card_nids or any(nid in nids for nid in card_nids)
    if card_type == 'TEMP':
        return any(nid in nids for nid in card.temperatures)
    if card_type in ELEMENT_IDS_TYPES:
        return any(eid in eids for eid in card.element_ids)
    if card_type in EID_TYPES:
        return card.Eid() in eids
    unhandled_types.add(card_type)
    return True


def _add_card(new_model: BDF, dict_name: str, key: int, card: Any,
              is_list: bool, copy: bool) -> None:
    """
    Adds a card to new_model.

    copy=True: re-parses the card fields (an independent copy)
    copy=False: stores the same object in the new model's dictionary
    """
    if copy:
        new_model.add_card(card.repr_fields(), card.type, comment=card.comment)
        return

    # mirrors the add_*_object methods without re-checking for duplicates
    new_dict = getattr(new_model, dict_name)
    type_ids = new_model._type_to_id_map[card.type]
    if not is_list:
        new_dict[key] = card
        type_ids.append(key)
    elif key not in new_dict:
        new_dict[key] = [card]
        type_ids.append(key)
    else:
        new_dict[key].append(card)
        # the set may hold several card types (e.g., SPC and SPC1)
        if key not in type_ids:
            type_ids.append(key)
    new_model.increase_card_count(card.type)
