from copy import deepcopy
import numpy as np
from pyNastran.bdfv.bdf import BDF


def remove_unused(model: BDF, inplace: bool=False) -> BDF:
    """
    Removes the unused nodes, coords, properties, materials, etc.

    Parameters
    ----------
    model : BDF
        the model to clean up
    inplace : bool; default=False
        True: edit the model
        False: edit a deepcopy of the model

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
    if not inplace:
        model = deepcopy(model)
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
            # the VectorizedBaseCard default keeps every card
            ncards_removed += card.remove_unused(used_arrays) or 0
        if ncards_removed == 0:
            break
    return model


def _get_used_arrays(model: BDF, cards: list) -> dict[str, np.ndarray]:
    """gets the ids referenced by the case control and the cards"""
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
        'tf_id': [],       # TF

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

    for subcase_id, subcase in model.subcases.items():
        if 'SPC' in subcase:
            spc_id, _options = subcase['SPC']
            used_dict['spc_id'].append(spc_id)
            del spc_id, _options
        if 'MPC' in subcase:
            mpc_id, _options = subcase['MPC']
            used_dict['mpc_id'].append(mpc_id)
            del mpc_id, _options
        if 'SUPORT' in subcase:
            suport_id, _options = subcase['SUPORT']
            used_dict['suport_id'].append(suport_id)
            del suport_id, _options
        for load_key in ('LOAD', 'DLOAD', 'CLOAD'):
            if load_key in subcase:
                load_id, _options = subcase[load_key]
                used_dict['load_id'].append(load_id)
                del load_id, _options
        # contact/glue sets: BCTSET/BCTADD and BGSET/BGADD
        if 'BCSET' in subcase:
            contact_id, _options = subcase['BCSET']
            used_dict['contact_id'].append(contact_id)
            del contact_id, _options
        if 'BGSET' in subcase:
            glue_id, _options = subcase['BGSET']
            used_dict['glue_id'].append(glue_id)
            del glue_id, _options
        if 'TFL' in subcase:
            tf_id, _options = subcase['TFL']
            used_dict['tf_id'].append(tf_id)
            del tf_id, _options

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
