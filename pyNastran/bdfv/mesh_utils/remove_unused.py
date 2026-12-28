from __future__ import annotations
from copy import deepcopy
from pathlib import PurePath
from typing import TYPE_CHECKING
import numpy as np
from pyNastran.bdfv.bdf import BDF, read_bdf
from pyNastran.utils.numpy_utils import integer_types

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.utils import PathLike


NODE_CARD_TYPES = {'GRID', 'SPOINT', 'EPOINT', 'POINT'}
COORD_CARD_TYPES = {'COORD'}
SPC_CARD_TYPES = {'SPC', 'SPC1', 'SPCADD', 'SPCOFF', 'SPCOFF1'}
MPC_CARD_TYPES = {'MPC', 'MPCADD'}
OPTIMIZATION_CARD_TYPES = {
    'DESVAR', 'DDVAL', 'DLINK', 'DCONSTR', 'DCONADD', 'DEQATN',
    'DRESP1', 'DRESP2', 'DRESP3',
    'DVPREL1', 'DVPREL2', 'DVMREL1', 'DVMREL2', 'DVCREL1', 'DVCREL2',
    'DVGRID',
}


def remove_unused(model: BDF | PathLike,
                  inplace: bool=False,
                  remove_nids: bool=True,
                  remove_cids: bool=True,
                  remove_pids: bool=True,
                  remove_mids: bool=True,
                  remove_spcs: bool=True,
                  remove_mpcs: bool=True,
                  remove_loads: bool=True,
                  remove_optimization: bool=True) -> BDF:
    """
    Removes unused nodes, coords, properties, materials, SPCs, MPCs, loads, etc.

    Parameters
    ----------
    model : BDF | PathLike
        the model (or BDF file path) to clean up
    inplace : bool; default=False
        True: edit the model
        False: edit a deepcopy of the model
    remove_nids : bool; default=True
        remove unused GRID / SPOINT / EPOINT / POINT cards
    remove_cids : bool; default=True
        remove unused COORD cards
    remove_pids : bool; default=True
        remove unused property cards
    remove_mids : bool; default=True
        remove unused material cards
    remove_spcs : bool; default=True
        remove unused SPC / SPC1 / SPCADD cards
    remove_mpcs : bool; default=True
        remove unused MPC / MPCADD cards
    remove_loads : bool; default=True
        remove unused load cards
    remove_optimization : bool; default=True
        remove unused optimization cards

    Returns
    -------
    model : BDF
        the cleaned model

    Notes
    -----
    Removing a card can free up the cards it references (e.g., an unused
    PROD frees its MAT1), so passes repeat until nothing more is removed.
    Most cards keep everything (see ``VectorizedBaseCard.remove_unused``).
    """
    if isinstance(model, (str, PurePath)):
        model = read_bdf(model)
    elif not inplace:
        model = deepcopy(model)

    property_types = {card.type for card in model.property_cards}
    material_types = {card.type for card in (
        model.structural_material_cards + model.thermal_material_cards)}
    load_types = {card.type for card in model.load_cards}

    skip_remove_types: set[str] = set()
    if not remove_nids:
        skip_remove_types |= NODE_CARD_TYPES
    if not remove_cids:
        skip_remove_types |= COORD_CARD_TYPES
    if not remove_pids:
        skip_remove_types |= property_types
    if not remove_mids:
        skip_remove_types |= material_types
    if not remove_spcs:
        skip_remove_types |= SPC_CARD_TYPES
    if not remove_mpcs:
        skip_remove_types |= MPC_CARD_TYPES
    if not remove_loads:
        skip_remove_types |= load_types
    if not remove_optimization:
        skip_remove_types |= OPTIMIZATION_CARD_TYPES

    max_passes = 10
    for unused_ipass in range(max_passes):
        cards = [card for card in model._cards_to_setup if card.n > 0]
        if len(cards) == 0:
            break
        no_set_used = [card.type for card in cards if not hasattr(card, 'set_used')]
        if no_set_used:
            # the references of these cards are unknown, so removing anything is unsafe
            model.log.warning(f'{no_set_used} do not support set_used; skipping remove_unused')
            break
        used_arrays = _get_used_arrays(model, cards)
        ncards_removed = 0
        for card in cards:
            if card.type in skip_remove_types:
                continue
            # the VectorizedBaseCard default keeps every card
            ncards_removed += card.remove_unused(used_arrays) or 0
        if ncards_removed == 0:
            break
    return model


def _append_subcase_int(subcase, key: str, target_list: list) -> None:
    """Appends an integer case-control value to target_list if present."""
    if key in subcase:
        val, _options = subcase[key]
        if isinstance(val, integer_types) and val > 0:
            target_list.append(int(val))


def _get_used_arrays(model: BDF, cards: list) -> dict[str, np.ndarray]:
    """gets the ids referenced by the case control, PARAMs, and the cards"""
    used_dict = {
        'coord_id': [0],
        'spoint_id': [],
        'point_id': [],
        'node_id': [],
        'element_id': [],

        'property_id': [],
        'pelast_id': [],
        'pdampt_id': [],
        'pbusht_id': [],

        'material_id': [],
        'spc_id': [],          # SPCADD -> SPC
        'mpc_id': [],          # MPCADD -> MPC
        'load_id': [],         # LOAD -> FORCE, FORCE1
        'suport_id': [0],      # SUPORT, SUPORT1
        'delay_id': [],        # TLOAD1/2 -> DELAY
        'dphase_id': [],       # RLOAD1/2 -> DPHASE
        'tf_id': [],           # TF
        'nsm_id': [],          # NSM / NSMADD

        'desvar_id': [],       # DVPREL1/DVPREL2 -> DESVAR
        'dconstr_id': [],      # DCONADD -> DCONSTR
        'dvprel_id': [],       # DVPREL2 -> DVPREL1
        'dvmrel_id': [],       # DVMREL2 -> DVMREL1
        'dvcrel_id': [],       # DVCREL2 -> DVCREL1
        'dresp_id': [],        # DVPREL1/DVPREL2 -> DRESP1/DRESP2
        'ddval_id': [],
        'deqatn_id': [],

        'tablem_id': [],       # MATTx  -> TABLEMx
        'tabled_id': [0],      # TLOADx -> TABLEDx
        'contact_set_id': [],  # BCTADD -> BCTSET
        'glue_id': [],         # BGADD  -> BGSET
        'contact_id': [],      # BGSET/BCTSET -> BSURF/BSURFS
        'bfric_id': [],        # BCONP -> BFRIC
        'bolt_id': [],
    }

    # PARAM,GRDPNT references a GRID ID when > 0
    if 'GRDPNT' in model.params:
        grdpnt = model.params['GRDPNT'].values[0]
        if isinstance(grdpnt, integer_types) and grdpnt > 0:
            used_dict['node_id'].append(int(grdpnt))

    for subcase_id, subcase in model.subcases.items():
        _append_subcase_int(subcase, 'SPC', used_dict['spc_id'])
        _append_subcase_int(subcase, 'MPC', used_dict['mpc_id'])
        _append_subcase_int(subcase, 'SUPORT', used_dict['suport_id'])
        _append_subcase_int(subcase, 'SUPORT1', used_dict['suport_id'])
        for load_key in (
            'LOAD', 'DLOAD', 'CLOAD', 'DEFORM',
            'TEMP', 'TEMPERATURE',
            'TEMPERATURE(INITIAL)', 'TEMPERATURE(LOAD)',
            'TEMPERATURE(BOTH)', 'TEMPERATURE(MATERIAL)',
        ):
            _append_subcase_int(subcase, load_key, used_dict['load_id'])
        _append_subcase_int(subcase, 'NSM', used_dict['nsm_id'])
        # contact/glue sets: BCTSET/BCTADD and BGSET/BGADD
        _append_subcase_int(subcase, 'BCSET', used_dict['contact_id'])
        _append_subcase_int(subcase, 'BCONTACT', used_dict['contact_id'])
        _append_subcase_int(subcase, 'BGSET', used_dict['glue_id'])
        _append_subcase_int(subcase, 'TFL', used_dict['tf_id'])
        # optimization
        _append_subcase_int(subcase, 'DESOBJ', used_dict['dresp_id'])
        _append_subcase_int(subcase, 'DESSUB', used_dict['dconstr_id'])
        _append_subcase_int(subcase, 'DESGLB', used_dict['dconstr_id'])

    set_cards_to_skip = {'NSM1', 'NSML1'}
    for card in cards:
        if card.type in set_cards_to_skip:
            continue
        card.set_used(used_dict)
    used_arrays = to_dict_array(cards[-1], used_dict)
    assert -1 not in used_arrays['coord_id']
    assert len(used_arrays['coord_id']) > 0, used_arrays['coord_id']
    return used_arrays


def to_dict_array(card, used_dict: dict[str, list[np.ndarray]]) -> dict[str, np.ndarray]:
    assert isinstance(used_dict['coord_id'], list), card.type
    used_arrays = {}
    for key, used_list in used_dict.items():
        if len(used_list) == 0:
            used_arrays[key] = np.array([], dtype='int32')
            continue
        try:
            values_stacked = np.hstack(used_list)
        except ValueError:  # pragma: no cover
            raise RuntimeError((card.type, key))

        try:
            values = np.unique(values_stacked)
        except ValueError:  # pragma: no cover
            raise RuntimeError((card.type, key))

        min_value = 1
        if key == 'coord_id':
            # -1 is valid
            min_value = -1
        elif key == 'suport_id':
            min_value = 0
        elif key == 'node_id':
            min_value = 0
        elif key == 'tabled_id':
            min_value = 0
        elif key == 'tablem_id':
            min_value = 0

        if len(values):
            assert values.min() >= min_value, (card.type, key, values.min())
        used_arrays[key] = values

    coord_id = used_arrays['coord_id']
    assert coord_id.min() >= -1, (card.type, coord_id.min())
    return used_arrays
