"""
Element groups the Nastran GUI creates automatically when a deck is loaded.

defines:
 - get_element_groups(element_ids, pids, mids, property_names, material_names,
                      model_groups, log)
 - get_model_group_element_groups(element_ids, pids, mids, model_groups, log)
 - get_bdf_property_names(model) / get_bdf_material_names(model)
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
card type and Femap title of each id (``$ Femap Property 2 : skin``; the
title is left off when the deck doesn't have one).

"""
from __future__ import annotations
import re
from typing import TYPE_CHECKING

import numpy as np

from cpylog import SimpleLogger
from pyNastran.bdf.utils import get_femap_title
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
    for word, ids, names in [('PID', pids[:, np.newaxis], property_names),
                             ('MID', mids, material_names)]:
        uids = np.unique(ids[ids > 0]).tolist()
        if len(uids) > nlimit:
            log.warning(f'skipping the {word} groups; {len(uids)} groups > nlimit={nlimit}')
            continue
        for idi in uids:
            name = _clean_name(f'{word} {idi} {names.get(idi, "")}')
            groups[name] = np.where((ids == idi).any(axis=1))[0]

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


def get_bdf_property_names(model: BDF) -> dict[int, str]:
    """pid -> 'PSHELL: skin' for a ``BDF``"""
    return {pid: type_title(prop.type, get_femap_title(prop.comment, 'Femap Property'))
            for pid, prop in model.properties.items()}


def get_bdf_material_names(model: BDF) -> dict[int, str]:
    """mid -> 'MAT1: Al_7075_T73' for a ``BDF``"""
    return {mid: type_title(mat.type, get_femap_title(mat.comment, 'Femap Material'))
            for mid, mat in model.materials.items()}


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
