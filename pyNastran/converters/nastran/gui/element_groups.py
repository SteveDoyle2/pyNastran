"""
Element groups the Nastran GUI creates automatically when a deck is loaded.

defines:
 - get_element_groups(element_ids, pids, mids, property_names, material_names,
                      model_groups, log)
 - get_model_group_element_groups(element_ids, pids, mids, model_groups, log)
 - get_id_groups(word, ids, names, log)
 - get_model_browser_categories(element_ids, pids, mids, property_names,
                                material_names, model_groups, log)
 - get_bdf_element_type_groups(model, element_ids)
 - get_bdf_include_file_groups(model, element_ids)
 - get_bdf_include_file_children(model)
 - get_bdf_property_names(model) / get_bdf_material_names(model)
 - get_bdfv_property_names(model) / get_bdfv_material_names(model)
 - get_bdfv_card_names(cards, id_name, entity)
 - type_title(card_type, title)
 - is_material_result_name(name)

The groups are:
 - one per property: 'PID 2 PSHELL: skin'
 - one per material: 'MID 1 MAT1: Al_7075_T73'
 - one per ``$ group:`` comment (``model.model_groups``), using its name
 - 'Ungrouped Elements': the elements in none of the above (e.g., CONM2,
   CELAS2, CONROD without a material); only made when some elements are
   grouped and some aren't

The element -> property/material maps are the GUI's own property and
material results (one value per element, in ``gui.element_ids`` order), so
the groups match the sidebar fringes and work for any loader that makes
those results (BDF and the vectorized BDF).  The loader only supplies the
card type and Femap/Patran title of each id (e.g., ``$ Femap Property 2 : skin``,
``$ Elements and Element Properties for region : skin``,
``$ Material Record : Aluminum``; the title is left off when the deck
doesn't have one).

"""
from __future__ import annotations
import os
import re
from typing import Any, TYPE_CHECKING

import numpy as np

from cpylog import SimpleLogger
from pyNastran.bdf.utils import (
    get_femap_title, get_comment_title, get_property_title, get_material_title)
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.bdf import BDF
    from pyNastran.bdf.bdf_interface.model_group import ModelGroup

#: the material results of the loaders:
#:  - BDF: 'MaterialID' (one per PSHELL MID1-4 / PCOMP ply)
#:  - vectorized BDF: 'Material', 'Material Layer 3', 'MID2 - Bending'
#: the group of the elements without a property/material/'$ group:' group
UNGROUPED_NAME = 'Ungrouped Elements'
MATERIAL_RESULT_REGEX = re.compile(r'^(MaterialID|Material|Material Layer \d+|MID\d - .+)$')


def is_material_result_name(name: str) -> bool:
    """Is this result an element material id result?"""
    return MATERIAL_RESULT_REGEX.match(name) is not None


def get_element_groups(element_ids: np.ndarray,
                       pids: np.ndarray, mids: np.ndarray,
                       property_names: dict[int, str],
                       material_names: dict[int, str],
                       model_groups: dict[str, ModelGroup],
                       log: SimpleLogger,
                       nlimit: int=1000) -> dict[str, np.ndarray]:
    """
    Gets the property, material and ``$ group:`` element groups.

    Parameters
    ----------
    element_ids : (nelements, ) int ndarray
        the GUI element ids (``gui.element_ids``; not sorted)
    pids : (nelements, ) int ndarray
        the property id result; <= 0 is no property
    mids : (nelements, nlayers) int ndarray
        the material id results (PSHELL MID1-4, PCOMP plies, ...)
        side by side; <= 0 is no material
    property_names / material_names : dict[int, str]
        id -> 'PSHELL: skin' (card type and Femap title); an id that's
        missing gets no suffix
    model_groups : dict[str, ModelGroup]
        the ``$ group:`` comments (``model.model_groups``)
    log : SimpleLogger
        the logger
    nlimit : int; default=1000
        the property (or material) groups are skipped when there are more
        than this many of them; the Groups menu becomes unusable

    Returns
    -------
    groups : dict[name, ielements]
        name : str
            the group name
        ielements : (n, ) int ndarray
            the 0-based element (vtk cell) indices; never empty

    """
    groups: dict[str, np.ndarray] = {}
    groups.update(get_id_groups('PID', pids[:, np.newaxis], property_names, log, nlimit=nlimit))
    groups.update(get_id_groups('MID', mids, material_names, log, nlimit=nlimit))

    # Automatic Fluid (MAT10) vs Structure split for coupled vibroacoustic decks
    fluid_mids = {int(mid) for mid, mname in material_names.items()
                  if str(mname).startswith('MAT10')}
    if fluid_mids and mids.size:
        is_fluid = np.any(np.isin(mids, list(fluid_mids)), axis=1)
        if is_fluid.any() and (~is_fluid).any():
            groups.setdefault('Fluid (MAT10)', np.flatnonzero(is_fluid))
            groups.setdefault('Structure (non-MAT10)', np.flatnonzero(~is_fluid))

    comment_groups = get_model_group_element_groups(element_ids, pids, mids, model_groups, log)
    for name, ielements in comment_groups.items():
        if name in groups:
            log.warning(f'group={name!r} already exists; renaming to {name + " (group)"!r}')
            name += ' (group)'
        groups[name] = ielements

    nelements = len(element_ids)
    is_grouped = np.zeros(nelements, dtype='bool')
    for ielements in groups.values():
        is_grouped[ielements] = True
    nungrouped = nelements - is_grouped.sum()
    # all ungrouped is the 'main' group, so it's skipped
    if 0 < nungrouped < nelements:
        name = UNGROUPED_NAME
        if name in groups:
            log.warning(f'group={name!r} already exists; renaming to {name + " (group)"!r}')
            name += ' (group)'
        groups[name] = np.flatnonzero(~is_grouped)
    return groups


def get_model_group_element_groups(element_ids: np.ndarray,
                                   pids: np.ndarray, mids: np.ndarray,
                                   model_groups: dict[str, ModelGroup],
                                   log: SimpleLogger) -> dict[str, np.ndarray]:
    """
    Gets the element groups (element indices) from the ``$ group:`` comments.

    The elements of a group are its ``elements`` plus the elements of its
    ``properties`` and ``materials``.  Element ids that aren't in the GUI
    are dropped with a warning; node-only groups are skipped (the GUI
    already draws them as point actors).
    """
    groups: dict[str, np.ndarray] = {}
    for name, group in model_groups.items():
        is_group = np.zeros(len(element_ids), dtype='bool')
        if group.elements is not None:
            eids = _expand_colon_tuples(group.elements)
            is_group |= np.isin(element_ids, eids)
            nmissing = len(np.setdiff1d(eids, element_ids))
            if nmissing:
                log.warning(f'group={name!r}: {nmissing} element ids are not in the model')
        if group.properties is not None:
            is_group |= np.isin(pids, _expand_colon_tuples(group.properties))
        if group.materials is not None:
            is_group |= np.isin(mids, _expand_colon_tuples(group.materials)).any(axis=1)
        if is_group.any():
            groups[_clean_name(name)] = np.where(is_group)[0]
    return groups


def get_id_groups(word: str, ids: np.ndarray, names: dict[int, str],
                  log: SimpleLogger, nlimit: int=1000) -> dict[str, np.ndarray]:
    """
    Gets one element group per id (e.g., one per property id).

    Parameters
    ----------
    word : str
        the name prefix (e.g., 'PID' -> 'PID 2 PSHELL: skin')
    ids : (nelements, ncolumns) int ndarray
        the id(s) of each element (e.g., PSHELL MID1-4 side by side);
        <= 0 is no id
    names : dict[int, str]
        id -> 'PSHELL: skin'; an id that's missing gets no suffix
    log : SimpleLogger
        the logger
    nlimit : int; default=1000
        no groups are made when there are more than this many ids

    Returns
    -------
    groups : dict[name, ielements]
        the 0-based element (vtk cell) indices; never empty

    Notes
    -----
    An element with several ids (e.g., a PSHELL with MID1 != MID2) is in
    several groups.
    """
    groups: dict[str, np.ndarray] = {}
    if ids.size == 0:
        return groups
    if ids.ndim == 2 and ids.shape[1] == 1:
        flat = ids[:, 0]
        rows = np.flatnonzero(flat > 0)
        if len(rows) == 0:
            return groups
        vals = flat[rows]
        has_dup_rows = False
    else:
        rows, cols = np.nonzero(ids > 0)
        if len(rows) == 0:
            return groups
        vals = ids[rows, cols]
        has_dup_rows = True

    order = np.argsort(vals, kind='mergesort')
    sorted_vals = vals[order]
    sorted_rows = rows[order]
    uids, splits = np.unique(sorted_vals, return_index=True)
    if len(uids) > nlimit:
        log.warning(f'skipping the {word} groups; {len(uids)} groups > nlimit={nlimit}')
        return groups
    ends = np.append(splits[1:], len(sorted_vals))
    for idi, s, e in zip(uids.tolist(), splits.tolist(), ends.tolist()):
        name = _clean_name(f'{word} {idi} {names.get(idi, "")}')
        r = sorted_rows[s:e]
        if has_dup_rows and len(r) > 1:
            r = r[np.concatenate(([True], r[1:] != r[:-1]))]
        groups[name] = r
    return groups


def get_element_groups_and_categories(
        element_ids: np.ndarray,
        pids: np.ndarray, mids: np.ndarray,
        property_names: dict[int, str],
        material_names: dict[int, str],
        model_groups: dict[str, ModelGroup],
        log: SimpleLogger,
        nlimit: int=1000,
) -> tuple[dict[str, np.ndarray], dict[str, dict[str, np.ndarray]]]:
    """
    Computes both ``get_element_groups`` and ``get_model_browser_categories``
    in a single pass (avoiding duplicate ``get_id_groups`` work).
    """
    pid_groups = get_id_groups('PID', pids[:, np.newaxis], property_names, log, nlimit=nlimit)
    mid_groups = get_id_groups('MID', mids, material_names, log, nlimit=nlimit)
    comment_groups = get_model_group_element_groups(element_ids, pids, mids, model_groups, log)

    groups: dict[str, np.ndarray] = {}
    groups.update(pid_groups)
    groups.update(mid_groups)
    for name, ielements in comment_groups.items():
        if name in groups:
            log.warning(f'group={name!r} already exists; renaming to {name + " (group)"!r}')
            name += ' (group)'
        groups[name] = ielements

    nelements = len(element_ids)
    is_grouped = np.zeros(nelements, dtype='bool')
    for ielements in groups.values():
        is_grouped[ielements] = True
    nungrouped = nelements - is_grouped.sum()
    # all ungrouped is the 'main' group, so it's skipped
    if 0 < nungrouped < nelements:
        name = UNGROUPED_NAME
        if name in groups:
            log.warning(f'group={name!r} already exists; renaming to {name + " (group)"!r}')
            name += ' (group)'
        groups[name] = np.flatnonzero(~is_grouped)

    cat_pid_groups = dict(pid_groups)
    if cat_pid_groups:
        no_pid = np.flatnonzero(pids <= 0)
        if len(no_pid):
            cat_pid_groups['No Property'] = no_pid
    cat_mid_groups = dict(mid_groups)
    if cat_mid_groups:
        no_mid = np.flatnonzero(~(mids > 0).any(axis=1))
        if len(no_mid):
            cat_mid_groups['No Material'] = no_mid
    categories = {
        'Property': cat_pid_groups,
        'Material': cat_mid_groups,
        'Model Group': comment_groups,
    }
    return groups, categories


def get_model_browser_categories(element_ids: np.ndarray,
                                 pids: np.ndarray, mids: np.ndarray,
                                 property_names: dict[int, str],
                                 material_names: dict[int, str],
                                 model_groups: dict[str, ModelGroup],
                                 log: SimpleLogger) -> dict[str, dict[str, np.ndarray]]:
    """
    Gets the Model Browser's 'Property', 'Material', and 'Model Group'
    categories (see ``get_element_groups`` for the arguments).

    The elements without a property (material) are in 'No Property'
    ('No Material'), so checking every item shows every element.

    Returns
    -------
    categories : dict[category, dict[item_name, ielements]]
        ielements are the 0-based element (vtk cell) indices
    """
    pid_groups = get_id_groups('PID', pids[:, np.newaxis], property_names, log)
    mid_groups = get_id_groups('MID', mids, material_names, log)
    if pid_groups:
        no_pid = np.flatnonzero(pids <= 0)
        if len(no_pid):
            pid_groups['No Property'] = no_pid
    if mid_groups:
        no_mid = np.flatnonzero(~(mids > 0).any(axis=1))
        if len(no_mid):
            mid_groups['No Material'] = no_mid
    categories = {
        'Property': pid_groups,
        'Material': mid_groups,
        'Model Group': get_model_group_element_groups(element_ids, pids, mids, model_groups, log),
    }
    return categories


def _get_bdf_element_cards(model: BDF, element_ids: np.ndarray) -> list:
    """
    Gets the card of each GUI element (None if the id isn't found).

    The GUI cells come from elements, masses, rigid elements, and plotels,
    so all of them are checked (in that order).
    """
    card_dicts = [model.elements, model.masses, model.rigid_elements, model.plotels]
    cards = []
    for eid in element_ids.tolist():
        card = None
        for card_dict in card_dicts:
            card = card_dict.get(eid)
            if card is not None:
                break
        cards.append(card)
    return cards


def _group_by_label(labels: list[str]) -> dict[str, np.ndarray]:
    """['CQUAD4', 'CTRIA3', 'CQUAD4'] -> {'CQUAD4': [0, 2], 'CTRIA3': [1]}"""
    ulabels, inverse = np.unique(np.array(labels, dtype='object'), return_inverse=True)
    return {str(label): np.flatnonzero(inverse == i) for i, label in enumerate(ulabels)}


def get_bdf_element_type_groups(model: BDF, element_ids: np.ndarray) -> dict[str, np.ndarray]:
    """
    Gets the elements of each card type (e.g., 'CQUAD4').

    Parameters
    ----------
    model : BDF
        the loaded model
    element_ids : (nelements, ) int ndarray
        the GUI element ids (``gui.element_ids``; not sorted)

    Returns
    -------
    groups : dict[card_type, ielements]
        the 0-based element (vtk cell) indices; ids that aren't in the
        model are 'Unknown'
    """
    cards = _get_bdf_element_cards(model, np.asarray(element_ids))
    labels = ['Unknown' if card is None else card.type for card in cards]
    return _group_by_label(labels)


def get_bdf_include_file_groups(model: BDF, element_ids: np.ndarray) -> dict[str, np.ndarray]:
    """
    Gets the elements defined in each file (the main deck and its INCLUDEs).

    Parameters
    ----------
    model : BDF
        the loaded model
    element_ids : (nelements, ) int ndarray
        the GUI element ids (``gui.element_ids``; not sorted)

    Returns
    -------
    groups : dict[filename, ielements]
        filename is relative to the main deck's folder; the 0-based element
        (vtk cell) indices; {} if the model wasn't read from a file (e.g.,
        an OP2 geometry), so there are no file names

    Notes
    -----
    Uses ``card.ifile`` (the index into ``model.active_filenames``), which
    ``read_bdf`` sets on every card.  Cards without it (e.g., made with
    ``add_*``) are 'Unknown'.
    """
    short_names = _get_short_filenames(model)
    if not short_names:
        return {}

    cards = _get_bdf_element_cards(model, np.asarray(element_ids))
    labels = []
    for card in cards:
        ifile = getattr(card, 'ifile', None)
        if ifile is None or not 0 <= ifile < len(short_names):
            labels.append('Unknown')
        else:
            labels.append(short_names[ifile])
    return _group_by_label(labels)


def _get_short_filenames(model: BDF) -> list[str]:
    """
    Gets ``model.active_filenames`` relative to the main deck's folder
    ([] if the model wasn't read from a file)
    """
    filenames = list(getattr(model, 'active_filenames', []))
    if not filenames:
        return []
    main_dirname = os.path.dirname(os.path.abspath(filenames[0]))
    short_names = []
    for filename in filenames:
        try:
            short_names.append(os.path.relpath(os.path.abspath(filename), main_dirname))
        except ValueError:
            # relpath fails for a file on another drive (Windows)
            short_names.append(filename)
    return short_names


def get_bdf_include_file_children(model: BDF) -> dict[str, list[str]]:
    """
    Gets the files each file INCLUDEs, directly or through other INCLUDEs.

    Parameters
    ----------
    model : BDF
        the loaded model

    Returns
    -------
    children : dict[filename, list[child_filename]]
        the names match ``get_bdf_include_file_groups`` (relative to the
        main deck's folder); only files with INCLUDEs are keys; {} if the
        model wasn't read from a file

    Notes
    -----
    ``model.include_filenames`` is {parent index into
    ``model.active_filenames``: [child filename, ...]}.  A file that's
    INCLUDEd twice is in ``active_filenames`` twice, so the child's index
    is the first match.
    """
    short_names = _get_short_filenames(model)
    if not short_names:
        return {}
    abs_names = [os.path.abspath(filename) for filename in model.active_filenames]
    direct: dict[int, list[int]] = {}
    for iparent, child_filenames in getattr(model, 'include_filenames', {}).items():
        for child_filename in child_filenames:
            child_filename = os.path.abspath(child_filename)
            if child_filename in abs_names:
                direct.setdefault(iparent, []).append(abs_names.index(child_filename))

    children: dict[str, list[str]] = {}
    for iparent in direct:
        found: list[int] = []
        stack = list(direct[iparent])
        while stack:
            ichild = stack.pop(0)
            if ichild in found or ichild == iparent:  # an INCLUDE loop
                continue
            found.append(ichild)
            stack.extend(direct.get(ichild, []))
        names = []
        for ichild in found:
            if short_names[ichild] not in names:
                names.append(short_names[ichild])
        children[short_names[iparent]] = names
    return children


def get_bdf_property_names(model: BDF) -> dict[int, str]:
    """pid -> 'PSHELL: skin' for a ``BDF`` (Femap or Patran comment title)"""
    return {pid: type_title(prop.type, get_property_title(prop.comment))
            for pid, prop in model.properties.items()}


def get_bdf_material_names(model: BDF) -> dict[int, str]:
    """mid -> 'MAT1: Al_7075_T73' for a ``BDF`` (Femap or Patran comment title)"""
    return {mid: type_title(mat.type, get_material_title(mat.comment))
            for mid, mat in model.materials.items()}


def get_bdfv_card_names(cards: list[Any], id_name: str, entity: str) -> dict[int, str]:
    """
    Gets id -> 'PSHELL: skin' (card type and Femap/Patran title) for
    vectorized BDF cards.

    Parameters
    ----------
    cards : list[VectorizedBaseCard]
        model.property_cards / model.material_cards
    id_name : str
        'property_id' / 'material_id'
    entity : str
        'property' / 'material' (or 'Femap Property' / 'Femap Material')
    """
    names: dict[int, str] = {}
    for card in cards:
        if card.n == 0 or not hasattr(card, id_name):
            continue
        for idi in getattr(card, id_name).tolist():
            title = get_comment_title(card.comment.get(idi, ''), entity)
            names[idi] = type_title(card.type, title)
    return names


def get_bdfv_property_names(model: Any) -> dict[int, str]:
    """pid -> 'PSHELL: skin' for a vectorized ``BDF`` (Femap or Patran comment title)"""
    return get_bdfv_card_names(model.property_cards, 'property_id', 'property')


def get_bdfv_material_names(model: Any) -> dict[int, str]:
    """mid -> 'MAT1: Al_7075_T73' for a vectorized ``BDF`` (Femap or Patran comment title)"""
    return get_bdfv_card_names(model.material_cards, 'material_id', 'material')


def _expand_colon_tuples(values: list[tuple[int, int, int]]) -> np.ndarray:
    """[(1, 5, 2), (10, 10, 1)] -> [1, 3, 5, 10]"""
    ids = [np.arange(start, stop + 1, step) for start, stop, step in values]
    return np.hstack(ids) if ids else np.zeros(0, dtype='int64')


def type_title(card_type: str, title: str) -> str:
    """('PSHELL', 'skin') -> 'PSHELL: skin'; ('PSHELL', '') -> 'PSHELL'"""
    title = _clean_name(title)
    return f'{card_type}: {title}' if title else card_type


def _clean_name(name: str) -> str:
    """Group names can't have tabs/newlines or a trailing space."""
    return ' '.join(name.split())
