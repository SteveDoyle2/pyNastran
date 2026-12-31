"""
Vectorized BDF merging for ``pyNastran.bdfv``.

defines:
 - bdf_merge(bdf_filenames, bdf_filename_out=None, renumber=True, encoding=None,
             size=8, is_double=False, cards_to_skip=None,
             skip_case_control_deck=False, blind=False, dup_node_tol=0.0,
             log=None)
 - bdf_merge_renumber(model, model2, starting_id_dict=None, renumber=True,
                      blind=False, dup_node_tol=0.0, bdf_filename=None,
                      log=None)
 - DuplicateNodeError

"""
from __future__ import annotations
from copy import deepcopy
from io import StringIO, IOBase
from pathlib import PurePath
from typing import Any, Optional, Sequence, TYPE_CHECKING

import numpy as np

from pyNastran.bdf.case_control_deck import CaseControlDeck
from pyNastran.bdfv.bdf import BDF
from pyNastran.bdfv.cards.base_card import VectorizedBaseCard, make_ifile_iline
from pyNastran.bdfv.mesh_utils.bdf_renumber import (
    bdf_renumber,
    get_renumber_starting_ids_from_model,
    get_starting_ids_dict_from_mapper,
    _collect_unique_ids,
    _unique_cards,
)
from pyNastran.utils import PathLike

if TYPE_CHECKING:  # pragma: no cover
    from cpylog import SimpleLogger
    MAPPER = dict[str, dict[int, int]]


class DuplicateNodeError(RuntimeError):
    """
    Raised by ``bdf_merge(blind=True)`` when one GRID id means two different
    locations.  A blind merge welds decks together *by node id*, so an id
    collision that is not a coincident point is a modeling error rather than
    something to silently renumber away.
    """


_SKIP_CARD_ATTRS = frozenset({
    'model', 'cards', 'cards1', 'cards2',
    'comment', '_comment_list', '_pending_ifile_iline',
    'debug', 'write_default_fields',
    '_is_writing_comments', '_is_sorted', 'n',
})

_SCALAR_CARD_ATTRS = (
    'aero', 'aeros', 'dtable', 'doptprm', 'mdlprm',
    'grdset', 'baror', 'beamor', 'bdyor', 'acmodpe',
)

_LIST_CARD_ATTRS = (
    'mkaeros', 'rvdofs',
)

_DICT_CARD_ATTRS = (
    'params',
    'tables', 'tables_d', 'tables_m', 'tables_sdamping', 'random_tables',
    'methods', 'cMethods', 'nlparms', 'nlpcis', 'tsteps', 'tstepnls', 'nxstrats',
    'dequations', 'dampings', 'group',
    'bctpara', 'bctparm', 'bcpara', 'bgparm',
    'acplnw', 'panels', 'aloads', 'iplanes',
    'dmi', 'dmig', 'dmij', 'dmiji', 'dmik', 'dmiax', 'dti',
)

_DICT_OF_LISTS_CARD_ATTRS = (
    'frequencies', 'rcrosses', 'acoustic_loads',
)


def bdf_merge(bdf_filenames: Sequence[PathLike | StringIO | BDF],
              bdf_filename_out: Optional[PathLike | IOBase]=None,
              renumber: bool=True,
              encoding: Optional[str]=None,
              size: int=8,
              is_double: bool=False,
              cards_to_skip: Optional[list[str]]=None,
              skip_case_control_deck: bool=False,
              blind: bool=False,
              dup_node_tol: float=0.0,
              log: Optional[SimpleLogger]=None) -> tuple[BDF, list[MAPPER]]:
    """
    Merges multiple vectorized BDFs (``pyNastran.bdfv.bdf.BDF``) into one model.

    Parameters
    ----------
    bdf_filenames : Sequence[PathLike | StringIO | BDF]
        List/tuple of BDF filenames, StringIO buffers, or ``bdfv.BDF`` models.
    bdf_filename_out : PathLike | IOBase | None; default=None
        The output BDF filename or stream (default=None -> no writing).
    renumber : bool; default=True
        If True, renumbers all secondary models to avoid collisions and runs a
        final 1..N compaction pass on the merged model.
        If False, preserves IDs of disjoint models (only renumbering colliding
        categories when IDs overlap) and skips the final 1..N compaction.
    encoding : str | None; default=None
        The unicode encoding (default=None -> system default).
    size : int; {8, 16}; default=8
        The BDF write field width.
    is_double : bool; default=False
        Whether to write double precision (16-char D-format) fields.
    cards_to_skip : list[str] | None; default=None
        Card names to disable when reading input BDF files.
    skip_case_control_deck : bool; default=False
        If True, clears the case control deck on the merged model.
    blind : bool; default=False
        Blind merge: do NOT renumber GRID IDs, welding decks together on shared
        node IDs when their global positions agree within ``dup_node_tol``
        (raising :class:`DuplicateNodeError` otherwise). All other categories
        are still renumbered to avoid collisions. Implies ``renumber=False``.
    dup_node_tol : float; default=0.0
        Distance tolerance below which two GRIDs sharing an ID in a blind merge
        are treated as the same point (0.0 requires an exact match).
    log : SimpleLogger | None; default=None
        Logger for reading/merging the BDFs.

    Returns
    -------
    model : BDF
        The merged vectorized BDF model.
    mappers_final : list[dict[str, dict[int, int]]]
        List of mapper dictionaries (one per input model) mapping original IDs
        to final IDs in the merged model.
    """
    if not isinstance(bdf_filenames, (list, tuple)):
        raise TypeError(f'bdf_filenames is not a list/tuple...{bdf_filenames!r}')
    if len(bdf_filenames) <= 1:
        raise RuntimeError(f"You can't merge one BDF...bdf_filenames={bdf_filenames!r}")
    for bdf_filename in bdf_filenames:
        if not isinstance(bdf_filename, (str, BDF, StringIO, PurePath)):
            raise TypeError(f'bdf_filenames element is not a string/Path/StringIO/BDF...{bdf_filename!r}')

    if blind and renumber:
        # Final 1..N compaction would undo the preserved welded GRID IDs.
        renumber = False

    bdf_filename0 = bdf_filenames[0]
    bdf_filenames_other = bdf_filenames[1:]

    model = _load_bdf_model(
        bdf_filename0,
        cards_to_skip=cards_to_skip,
        encoding=encoding,
        log=log,
    )
    if skip_case_control_deck:
        model.case_control_deck = CaseControlDeck([], log=None)
    model.log.info(f'primary={bdf_filename0}')

    mapper_0 = _get_identity_mapper(model)

    if blind:
        model.log.info('blind merge: GRID ids are preserved and welded across decks')

    mappers: list[MAPPER] = []
    nwelded_total = 0
    for bdf_filename in bdf_filenames_other:
        model.log.debug(f'secondary={bdf_filename}')
        model2 = _load_bdf_model(
            bdf_filename,
            cards_to_skip=cards_to_skip,
            encoding=encoding,
            log=log if log is not None else model.log,
        )
        mapperi, nwelded = bdf_merge_renumber(
            model, model2,
            renumber=renumber,
            blind=blind,
            dup_node_tol=dup_node_tol,
            bdf_filename=bdf_filename,
            log=model.log,
        )
        mappers.append(mapperi)
        nwelded_total += nwelded

    if blind:
        model.log.info(f'blind merge: {model.grid.n:d} GRIDs, '
                       f'{nwelded_total:d} welded on shared ids')

    _sort_unique_id_cards(model)

    mapper_renumber: Optional[MAPPER] = None
    if renumber:
        model.log.debug('final renumber...')
        _, mapper_renumber = bdf_renumber(
            model,
            bdf_filename_out=None,
            starting_id_dict=None,
            size=size,
            is_double=is_double,
            cards_to_skip=None,
            log=model.log,
            debug=False,
        )
    else:
        model.setup(run_geom_check=True)

    if bdf_filename_out is not None:
        close = not isinstance(bdf_filename_out, IOBase)
        model.write_bdf(
            out_filename=bdf_filename_out,
            encoding=encoding,
            size=size,
            is_double=is_double,
            interspersed=False,
            enddata=None,
            close=close,
        )

    mappers_final = _assemble_mapper(mappers, mapper_0, mapper_renumber=mapper_renumber)
    return model, mappers_final


def bdf_merge_renumber(model: BDF,
                       model2: BDF,
                       starting_id_dict: Optional[dict[str, Optional[int]]]=None,
                       renumber: bool=True,
                       blind: bool=False,
                       dup_node_tol: float=0.0,
                       bdf_filename: Any=None,
                       log: Optional[SimpleLogger]=None) -> tuple[MAPPER, int]:
    """
    Renumbers ``model2`` (as needed to avoid ID collisions) and merges all of
    its cards into ``model`` in place.

    Parameters
    ----------
    model : BDF
        Target base model (modified in place).
    model2 : BDF
        Secondary model to merge into ``model`` (may be renumbered in place).
    starting_id_dict : dict[str, int | None] | None; default=None
        Optional explicit starting ID dict for renumbering ``model2``. If None,
        computed automatically from ``model``.
    renumber : bool; default=True
        If False (and ``starting_id_dict is None`` and ``not blind``), only
        categories with ID collisions against ``model`` are renumbered; disjoint
        categories keep their original IDs.
    blind : bool; default=False
        If True, preserves GRID IDs and welds coincident shared GRIDs.
    dup_node_tol : float; default=0.0
        Coincident node tolerance for blind merges.
    bdf_filename : Any; default=None
        Label used in log/error messages for ``model2``.
    log : SimpleLogger | None; default=None
        Logger to use.

    Returns
    -------
    mapper : dict[str, dict[int, int]]
        ID mapping from ``model2``'s original IDs to its merged IDs.
    nwelded : int
        Number of GRIDs welded on shared IDs (0 unless ``blind=True``).
    """
    use_log = log if log is not None else model.log
    _clear_stale_cards(model)
    _clear_stale_cards(model2)

    if starting_id_dict is None:
        starting_id_dict = _get_full_starting_ids_from_model(model)
        if blind:
            starting_id_dict['nid'] = None
        elif not renumber:
            starting_id_dict = _keep_disjoint_categories(model, model2, starting_id_dict)

    needs_renumber = any(v is not None for v in starting_id_dict.values())
    if needs_renumber:
        _, mapper = bdf_renumber(
            model2,
            bdf_filename_out=None,
            starting_id_dict=starting_id_dict,
            cards_to_skip=None,
            log=use_log,
            debug=False,
        )
    else:
        mapper = _get_identity_mapper(model2)

    nwelded = _merge_models(
        model, model2,
        blind=blind,
        dup_node_tol=dup_node_tol,
        bdf_filename=bdf_filename,
        log=use_log,
    )
    return mapper, nwelded


# ======================================================================
# Internal loading and ID collection helpers
# ======================================================================

def _clear_stale_cards(model: BDF) -> None:
    """
    Clears leftover raw ``cards`` lists on already-parsed vectorized cards
    (some cards such as ``PBEAM`` do not clear ``self.cards`` in ``parse_cards``),
    preventing a subsequent ``setup()`` / ``bdf_renumber()`` from overwriting
    renumbered arrays with stale raw tuples.
    """
    if model.coord.n > 0 and len(model.coord.coord_id) == model.coord.n:
        model.coord.cards1 = []
        model.coord.cards2 = []
    for card in model._cards_to_setup:
        if card.n > 0 and card.cards:
            card.cards = []


def _load_bdf_model(bdf_filename: PathLike | StringIO | BDF,
                    cards_to_skip: Optional[list[str]]=None,
                    encoding: Optional[str]=None,
                    log: Optional[SimpleLogger]=None) -> BDF:
    """Loads a BDF from a path/StringIO or deep-copies an in-memory BDF."""
    if isinstance(bdf_filename, BDF):
        model = deepcopy(bdf_filename)
        if log is not None:
            model.log = log
        has_unparsed = (
            bool(model.coord.cards1) or bool(model.coord.cards2) or
            any(len(c.cards) > 0 for c in model._cards_to_setup)
        )
        if not model._xref or has_unparsed:
            model.setup(run_geom_check=False)
        _clear_stale_cards(model)
        return model

    model = BDF(debug=False, log=log)
    if cards_to_skip:
        model.disable_cards(cards_to_skip)
    model.read_bdf(bdf_filename, encoding=encoding, xref=True)
    _clear_stale_cards(model)
    return model


def _collect_category_ids(model: BDF) -> dict[str, np.ndarray]:
    """Collects sorted unique IDs per ``STARTING_ID_DICT_DEFAULT`` category."""
    all_elem_cards = _unique_cards(
        model.element_cards + model.rigid_element_cards + model.plot_element_cards +
        [model.chbdye, model.chbdyg, model.chbdyp]
    )
    eids = _collect_unique_ids(all_elem_cards, attr_name='element_id', min_val=1)

    prop_cards = _unique_cards(model.property_cards + [model.pconv, model.pconvm, model.phbdy])
    pids = _collect_unique_ids(prop_cards, min_val=1)

    mat_cards = _unique_cards(model.material_cards + [model.matf10c])
    mids = _collect_unique_ids(mat_cards, attr_name='material_id', min_val=1)

    cids = _collect_unique_ids([model.coord], attr_name='coord_id', min_val=1)

    grid_nids = _collect_unique_ids([model.grid], attr_name='node_id', min_val=1)
    point_nids = _collect_unique_ids([model.point], attr_name='point_id', min_val=1)
    spoint_ids = _collect_unique_ids([model.spoint, model.epoint], attr_name='ids', min_val=1)
    nid_chunks = [a for a in (grid_nids, point_nids, spoint_ids) if len(a)]
    nids = np.unique(np.hstack(nid_chunks)) if nid_chunks else np.array([], dtype='int64')

    spc_chunks = [
        _collect_unique_ids([model.spc, model.spc1, model.tempbc], attr_name='spc_id', min_val=1),
        _collect_unique_ids([model.spcadd], attr_name='sid', min_val=1),
    ]
    spc_chunks = [c for c in spc_chunks if len(c)]
    spc_ids = np.unique(np.hstack(spc_chunks)) if spc_chunks else np.array([], dtype='int64')

    mpc_chunks = [
        _collect_unique_ids([model.mpc], attr_name='mpc_id', min_val=1),
        _collect_unique_ids([model.mpcadd], attr_name='sid', min_val=1),
    ]
    mpc_chunks = [c for c in mpc_chunks if len(c)]
    mpc_ids = np.unique(np.hstack(mpc_chunks)) if mpc_chunks else np.array([], dtype='int64')

    static_load_cards = _unique_cards([
        c for c in model.load_cards
        if c not in (model.load_card, model.cload, model.lseq)
    ])
    load_chunks = [
        _collect_unique_ids([model.load_card, model.cload], attr_name='_idi', min_val=1),
        _collect_unique_ids([model.lseq], attr_name='lseq_id', min_val=1),
        _collect_unique_ids(static_load_cards, attr_name='load_id', min_val=1),
        _collect_unique_ids([model.darea], attr_name='load_id', min_val=1),
    ]
    load_chunks = [c for c in load_chunks if len(c)]
    load_ids = np.unique(np.hstack(load_chunks)) if load_chunks else np.array([], dtype='int64')

    dyn_entry_cards = _unique_cards([
        model.tload1, model.tload2, model.rload1, model.rload2,
        model.acsrce, model.randps, model.randt1,
        model.loadcyn, model.loadcyh,
        model.nolin1, model.nolin2, model.nolin3, model.nolin4,
    ])
    dload_chunks = [
        _collect_unique_ids([model.dload], attr_name='_idi', min_val=1),
        _collect_unique_ids(dyn_entry_cards, attr_name='load_id', min_val=1),
    ]
    dload_chunks = [c for c in dload_chunks if len(c)]
    dload_ids = np.unique(np.hstack(dload_chunks)) if dload_chunks else np.array([], dtype='int64')

    nsm_chunks = [
        _collect_unique_ids([model.nsm, model.nsm1, model.nsml, model.nsml1], attr_name='nsm_id', min_val=1),
        _collect_unique_ids([model.nsmadd], attr_name='sid', min_val=1),
    ]
    nsm_chunks = [c for c in nsm_chunks if len(c)]
    nsm_ids = np.unique(np.hstack(nsm_chunks)) if nsm_chunks else np.array([], dtype='int64')

    set_ids = _collect_unique_ids(model.setx_cards, attr_name='set_id', min_val=1)
    spline_ids = _collect_unique_ids(model.aero_spline_cards, attr_name='spline_id', min_val=1)
    caero_ids = _collect_unique_ids(model.aero_element_cards, attr_name='element_id', min_val=1)
    flfact_ids = _collect_unique_ids([model.flfact], attr_name='flfact_id', min_val=1)
    flutter_ids = _collect_unique_ids([model.flutter], attr_name='flutter_id', min_val=1)
    suport1_ids = _collect_unique_ids([model.suport], attr_name='suport_id', min_val=1)
    tf_ids = _collect_unique_ids([model.tf], attr_name='tf_id', min_val=1)

    table_keys: list[int] = []
    for tdict in (model.tables, model.tables_d, model.tables_m, model.random_tables):
        table_keys.extend(tdict.keys())
    table_ids = np.unique(np.array(table_keys, dtype='int64')) if table_keys else np.array([], dtype='int64')

    return {
        'cid': cids,
        'nid': nids,
        'eid': eids,
        'pid': pids,
        'mid': mids,
        'spc_id': spc_ids,
        'mpc_id': mpc_ids,
        'load_id': load_ids,
        'dload_id': dload_ids,
        'nsm_id': nsm_ids,
        'set_id': set_ids,
        'spline_id': spline_ids,
        'caero_id': caero_ids,
        'table_id': table_ids,
        'flfact_id': flfact_ids,
        'flutter_id': flutter_ids,
        'suport1_id': suport1_ids,
        'tf_id': tf_ids,
        'method_id': np.array(sorted(model.methods.keys()), dtype='int64'),
        'cmethod_id': np.array(sorted(model.cMethods.keys()), dtype='int64'),
        'freq_id': np.array(sorted(model.frequencies.keys()), dtype='int64'),
        'tstep_id': np.array(sorted(model.tsteps.keys()), dtype='int64'),
        'tstepnl_id': np.array(sorted(model.tstepnls.keys()), dtype='int64'),
    }


def _get_full_starting_ids_from_model(model: BDF) -> dict[str, Optional[int]]:
    """
    Computes next available starting IDs across all categories in ``model``,
    extending ``get_renumber_starting_ids_from_model`` to loads, SPCs, MPCs,
    NSMs, tables, methods, and dynamic cards.
    """
    starting_id_dict: dict[str, Optional[int]] = dict(
        get_renumber_starting_ids_from_model(model)
    )
    cat_ids = _collect_category_ids(model)
    for key, ids in cat_ids.items():
        if key not in starting_id_dict:
            starting_id_dict[key] = int(ids.max()) + 1 if len(ids) else 1
    return starting_id_dict


def _keep_disjoint_categories(model1: BDF,
                              model2: BDF,
                              starting_id_dict: dict[str, Optional[int]]) -> dict[str, Optional[int]]:
    """
    For ``renumber=False``, sets ``starting_id_dict[key] = None`` for every
    category whose IDs in ``model2`` do not collide with ``model1``.
    """
    ids1 = _collect_category_ids(model1)
    ids2 = _collect_category_ids(model2)
    out: dict[str, Optional[int]] = {}
    for key, start_val in starting_id_dict.items():
        a1 = ids1.get(key)
        a2 = ids2.get(key)
        if a1 is None or a2 is None or len(a1) == 0 or len(a2) == 0:
            out[key] = None
        elif np.any(np.isin(a2, a1)):
            out[key] = start_val
        else:
            out[key] = None
    return out


# ======================================================================
# Vectorized model & card merging
# ======================================================================

def _merge_comments(card1: VectorizedBaseCard, card2: VectorizedBaseCard,
                    skip_keys: Optional[set[Any]]=None) -> None:
    """Merges ``comment`` and ``_comment_list`` dicts from ``card2`` into ``card1``."""
    c2 = getattr(card2, 'comment', None)
    if isinstance(c2, dict) and c2:
        for k, v in c2.items():
            if skip_keys and k in skip_keys:
                continue
            if k not in card1.comment:
                card1.comment[k] = v
            elif v and v not in card1.comment[k]:
                card1.comment[k] = card1.comment[k] + v

    cl2 = getattr(card2, '_comment_list', None)
    if isinstance(cl2, dict) and cl2:
        if not hasattr(card1, '_comment_list') or card1._comment_list is None:
            card1._comment_list = {}
        for k, vals in cl2.items():
            if skip_keys and k in skip_keys:
                continue
            card1._comment_list.setdefault(k, []).extend(vals)


def _concat_ndarrays(val1: np.ndarray, val2: np.ndarray) -> np.ndarray:
    """Concatenates two numpy arrays along axis 0, handling empty/width edge cases."""
    if val1.size == 0 and val2.size == 0:
        return val1
    if val1.size == 0:
        return val2.copy()
    if val2.size == 0:
        return val1
    if val1.ndim == val2.ndim and val1.shape[1:] == val2.shape[1:]:
        return np.concatenate([val1, val2], axis=0)
    if val1.ndim == 2 and val2.ndim == 2:
        # Pad narrower 2D array along axis 1 to match
        c1, c2 = val1.shape[1], val2.shape[1]
        cmax = max(c1, c2)
        dtype = np.result_type(val1.dtype, val2.dtype)
        fill = np.nan if np.issubdtype(dtype, np.floating) else ('' if dtype.kind in ('U', 'S') else 0)
        out = np.full((val1.shape[0] + val2.shape[0], cmax), fill, dtype=dtype)
        out[:val1.shape[0], :c1] = val1
        out[val1.shape[0]:, :c2] = val2
        return out
    return np.concatenate([val1, val2], axis=0)


def _merge_vectorized_card(card1: VectorizedBaseCard,
                           card2: VectorizedBaseCard) -> None:
    """Merges ``card2`` into ``card1`` via vectorized numpy array concatenation."""
    if card2.n == 0:
        return

    if card1.n == 0:
        for key, val2 in card2.__dict__.items():
            if key in _SKIP_CARD_ATTRS:
                continue
            if isinstance(val2, np.ndarray):
                setattr(card1, key, val2.copy())
            else:
                setattr(card1, key, deepcopy(val2))
        card1.n = card2.n
        card1.cards = []
        _merge_comments(card1, card2)
        if hasattr(card1, '_is_sorted'):
            card1._is_sorted = False
        return

    n1 = card1.n
    n2 = card2.n
    for key, val2 in card2.__dict__.items():
        if key in _SKIP_CARD_ATTRS:
            continue
        val1 = getattr(card1, key, None)
        if isinstance(val2, np.ndarray):
            if val1 is None:
                setattr(card1, key, val2.copy())
            elif key == 'ifile_iline':
                if val1.size == 0 and val2.size == 0:
                    continue
                a1 = val1 if val1.size > 0 else make_ifile_iline(n1)
                a2 = val2 if val2.size > 0 else make_ifile_iline(n2)
                setattr(card1, key, np.vstack([a1, a2]))
            else:
                setattr(card1, key, _concat_ndarrays(val1, val2))
        elif isinstance(val2, list):
            if isinstance(val1, list):
                setattr(card1, key, val1 + deepcopy(val2))
            else:
                setattr(card1, key, deepcopy(val2))
        elif isinstance(val2, dict):
            if isinstance(val1, dict):
                val1.update(deepcopy(val2))
            else:
                setattr(card1, key, deepcopy(val2))
        elif val1 is None:
            setattr(card1, key, deepcopy(val2))

    card1.n = n1 + n2
    card1.cards = []
    _merge_comments(card1, card2)
    if hasattr(card1, '_is_sorted'):
        card1._is_sorted = False


def _merge_coord(coord1, coord2) -> None:
    """Merges ``coord2`` into ``coord1`` without duplicating ``cid=0``."""
    if coord2.n == 0:
        return
    mask = coord2.coord_id != 0
    if not np.any(mask):
        return

    n1 = coord1.n
    n2_keep = int(np.sum(mask))

    array_attrs = (
        'icoord', 'coord_type', 'coord_id', 'nodes', 'ref_coord_id',
        'e1', 'e2', 'e3', 'origin', 'z_axis', 'xz_plane',
        'i', 'j', 'k', 'T', 'is_resolved',
    )
    for attr in array_attrs:
        v1 = getattr(coord1, attr)
        v2 = getattr(coord2, attr)[mask]
        setattr(coord1, attr, np.concatenate([v1, v2], axis=0))

    if coord1.ifile_iline.size > 0 or coord2.ifile_iline.size > 0:
        a1 = coord1.ifile_iline if coord1.ifile_iline.size > 0 else make_ifile_iline(n1)
        a2 = coord2.ifile_iline[mask] if len(coord2.ifile_iline) == coord2.n else make_ifile_iline(n2_keep)
        coord1.ifile_iline = np.vstack([a1, a2])

    coord1.n = len(coord1.coord_id)
    coord1.cards1 = []
    coord1.cards2 = []
    _merge_comments(coord1, coord2, skip_keys={0})

    # Re-resolve all non-global coordinate transforms cleanly
    coord1.is_resolved[coord1.coord_id != 0] = False
    coord1.sort()
    coord1.setup()


def _merge_grid_blind(grid1, grid2, bdf_filename: Any,
                      dup_node_tol: float, log) -> int:
    """
    Merges ``grid2`` into ``grid1`` without renumbering GRID IDs.

    Shared node IDs are welded when their global positions (``xyz_cid0``)
    agree within ``dup_node_tol`` (0.0 -> exact match), and raise
    :class:`DuplicateNodeError` otherwise.
    """
    if grid2.n == 0:
        return 0
    if grid1.n == 0:
        _merge_vectorized_card(grid1, grid2)
        grid1.sort()
        return 0

    grid1.sort()
    xyz1 = grid1.xyz_cid0()
    xyz2 = grid2.xyz_cid0()

    is_shared = np.isin(grid2.node_id, grid1.node_id)
    nwelded = 0
    if np.any(is_shared):
        idx2_shared = np.flatnonzero(is_shared)
        shared_nids = grid2.node_id[idx2_shared]
        idx1_shared = np.searchsorted(grid1.node_id, shared_nids)

        bad: list[tuple[int, np.ndarray, np.ndarray, float]] = []
        for i1, i2, nid in zip(idx1_shared, idx2_shared, shared_nids):
            p1 = xyz1[i1]
            p2 = xyz2[i2]
            if np.array_equal(p1, p2):
                nwelded += 1
                continue
            dxyz = float(np.linalg.norm(p2 - p1))
            if dup_node_tol > 0.0 and dxyz <= dup_node_tol:
                nwelded += 1
                continue
            bad.append((int(nid), p1, p2, dxyz))

        if bad:
            bad.sort(key=lambda item: item[0])
            msg = (
                f'blind merge: {len(bad):d} GRID id(s) in {bdf_filename!s} already '
                f'exist at a different location; a blind merge welds decks by node '
                f'id, so these must be fixed in the source model (or raise '
                f'dup_node_tol={dup_node_tol!r} if this is round-off):\n'
            )
            for nid, p1, p2, dxyz in bad:
                msg += (
                    f'  nid={nid:d}: existing={p1.tolist()} '
                    f'new={p2.tolist()} d={dxyz:g}\n'
                )
            raise DuplicateNodeError(msg)

        if nwelded and log is not None:
            log.debug(f'  welded {nwelded:d} shared GRID(s) from {bdf_filename!s}')

        keep_idx = np.flatnonzero(~is_shared)
        if len(keep_idx) > 0:
            grid2_keep = grid2.slice_card_by_index(keep_idx)
            _merge_vectorized_card(grid1, grid2_keep)
    else:
        _merge_vectorized_card(grid1, grid2)

    grid1._is_sorted = False
    grid1.sort()
    return nwelded


def _merge_xpoint(card1, card2) -> None:
    """Merges SPOINT or EPOINT cards."""
    if card2.n == 0:
        return
    if card1.n == 0:
        card1.ids = card2.ids.copy()
    else:
        card1.ids = np.unique(np.concatenate([card1.ids, card2.ids]))
    card1.n = len(card1.ids)
    card1.cards = []


def _merge_models(model1: BDF,
                  model2: BDF,
                  blind: bool=False,
                  dup_node_tol: float=0.0,
                  bdf_filename: Any=None,
                  log: Optional[SimpleLogger]=None) -> int:
    """Merges all vectorized, dict, list, and scalar cards from ``model2`` into ``model1``."""
    # 1. Coordinate systems (must be merged before blind GRID xyz_cid0 lookup)
    _merge_coord(model1.coord, model2.coord)

    # 2. Nodes (GRID, SPOINT, EPOINT)
    nwelded = 0
    if blind:
        nwelded = _merge_grid_blind(
            model1.grid, model2.grid, bdf_filename, dup_node_tol, log)
    else:
        _merge_vectorized_card(model1.grid, model2.grid)
        if model1.grid.n > 0:
            model1.grid._is_sorted = False
            model1.grid.sort()

    _merge_xpoint(model1.spoint, model2.spoint)
    _merge_xpoint(model1.epoint, model2.epoint)

    # 3. All other VectorizedBaseCard attributes
    handled = {'coord', 'grid', 'spoint', 'epoint'}
    for attr_name, card2 in model2.__dict__.items():
        if attr_name in handled or not isinstance(card2, VectorizedBaseCard):
            continue
        if card2.n == 0:
            continue
        card1 = getattr(model1, attr_name)
        _merge_vectorized_card(card1, card2)

    # 4. Scalar cards (keep model1's if already set)
    for attr_name in _SCALAR_CARD_ATTRS:
        if getattr(model1, attr_name, None) is None:
            val2 = getattr(model2, attr_name, None)
            if val2 is not None:
                setattr(model1, attr_name, deepcopy(val2))

    # 5. List cards
    for attr_name in _LIST_CARD_ATTRS:
        list2 = getattr(model2, attr_name, None)
        if list2:
            getattr(model1, attr_name).extend(deepcopy(list2))

    # 6. Dict cards
    for attr_name in _DICT_CARD_ATTRS:
        dict1 = getattr(model1, attr_name, None)
        dict2 = getattr(model2, attr_name, None)
        if dict2:
            for key, val in dict2.items():
                if key not in dict1:
                    dict1[key] = deepcopy(val)

    # 7. Dict-of-list cards
    for attr_name in _DICT_OF_LISTS_CARD_ATTRS:
        dict1 = getattr(model1, attr_name, None)
        dict2 = getattr(model2, attr_name, None)
        if dict2:
            for key, vals in dict2.items():
                if key not in dict1:
                    dict1[key] = deepcopy(vals)
                else:
                    dict1[key].extend(deepcopy(vals))

    # 8. Update card_count
    for card_name, count in model2.card_count.items():
        if card_name == 'ENDDATA':
            model1.card_count['ENDDATA'] = 1
        else:
            model1.card_count[card_name] = model1.card_count.get(card_name, 0) + count

    return nwelded


def _sort_unique_id_cards(model: BDF) -> None:
    """Sorts unique-ID vectorized cards so ``searchsorted`` lookups in ``setup()`` succeed."""
    if model.coord.n > 0:
        model.coord.sort()
        model.coord.setup()
    if model.grid.n > 0:
        model.grid._is_sorted = False
        model.grid.sort()

    unique_id_cards = _unique_cards(
        [model.point] +
        model.element_cards +
        model.rigid_element_cards +
        model.plot_element_cards +
        model.property_cards +
        model.material_cards + [model.matf10c] +
        model.setx_cards +
        model.aero_element_cards +
        model.aero_property_cards +
        model.aero_spline_cards
    )
    for card in unique_id_cards:
        if card.n <= 1:
            continue
        ids = card._ids
        if len(ids) != card.n:
            continue
        # Only sort if IDs are unique and not already strictly ascending
        if np.all(ids[:-1] < ids[1:]):
            continue
        if len(np.unique(ids)) == len(ids):
            card.sort()


# ======================================================================
# Mapper construction & composition
# ======================================================================

def _identity_dict(ids: np.ndarray) -> dict[int, int]:
    return {int(v): int(v) for v in ids}


def _get_identity_mapper(model: BDF) -> MAPPER:
    """Builds an identity mapper matching the keys returned by ``bdf_renumber``."""
    cat = _collect_category_ids(model)

    mass_cards = _unique_cards([
        model.conm1, model.conm2,
        model.cmass1, model.cmass2, model.cmass3, model.cmass4,
    ])
    mass_eids = _collect_unique_ids(mass_cards, attr_name='element_id', min_val=1)
    rigid_eids = _collect_unique_ids(model.rigid_element_cards, attr_name='element_id', min_val=1)
    pmass_pids = _collect_unique_ids([model.pmass], attr_name='property_id', min_val=1)

    grid_nids = _collect_unique_ids([model.grid], attr_name='node_id', min_val=1)
    point_nids = _collect_unique_ids([model.point], attr_name='point_id', min_val=1)
    node_ids = np.unique(np.hstack([grid_nids, point_nids])) if (len(grid_nids) or len(point_nids)) else np.array([], dtype='int64')

    cid_map = {0: 0}
    cid_map.update(_identity_dict(cat['cid']))

    load_map = _identity_dict(cat['load_id'])
    dload_map = _identity_dict(cat['dload_id'])
    method_map = _identity_dict(cat['method_id'])
    table_sdamping_map = {int(k): int(k) for k in model.tables_sdamping}
    damping_map = {int(k): int(k) for k in model.dampings}

    dresp_ids = _collect_unique_ids([model.dresp1, model.dresp2], attr_name='dresp_id', min_val=1)
    dconstr_chunks = [
        _collect_unique_ids([model.dconstr], attr_name='dconstr_id', min_val=1),
        _collect_unique_ids([model.dconadd], attr_name='sid', min_val=1),
    ]
    dconstr_chunks = [c for c in dconstr_chunks if len(c)]
    dconstr_ids = np.unique(np.hstack(dconstr_chunks)) if dconstr_chunks else np.array([], dtype='int64')
    dessub_map = _identity_dict(dconstr_ids)
    dresp_map = _identity_dict(dresp_ids)

    gust_ids = _collect_unique_ids([model.gust], attr_name='gust_id', min_val=1)
    trim_ids = _collect_unique_ids([model.trim, model.trim2], attr_name='trim_id', min_val=1)
    tic_ids = _collect_unique_ids([model.tic], attr_name='tic_id', min_val=1)
    csschd_ids = _collect_unique_ids([model.csschd], attr_name='csschd_id', min_val=1)

    return {
        'elements': _identity_dict(cat['eid']),
        'masses': _identity_dict(mass_eids),
        'rigid_elements': _identity_dict(rigid_eids),
        'nodes': _identity_dict(node_ids),
        'coords': cid_map,
        'materials': _identity_dict(cat['mid']),
        'properties': _identity_dict(cat['pid']),
        'properties_mass': _identity_dict(pmass_pids),
        'spcs': _identity_dict(cat['spc_id']),
        'mpcs': _identity_dict(cat['mpc_id']),
        'NSM': _identity_dict(cat['nsm_id']),
        'METHOD': method_map,
        'METHOD(FLUID)': dict(method_map),
        'CMETHOD': _identity_dict(cat['cmethod_id']),
        'FLFACT': _identity_dict(cat['flfact_id']),
        'FMETHOD': _identity_dict(cat['flutter_id']),
        'FREQUENCY': _identity_dict(cat['freq_id']),
        'sets': _identity_dict(cat['set_id']),
        'splines': _identity_dict(cat['spline_id']),
        'caeros': _identity_dict(cat['caero_id']),
        'tables': _identity_dict(cat['table_id']),

        'DLOAD': dload_map,
        'RANDOM': dict(dload_map),
        'LOAD': load_map,
        'LOADSET': dict(load_map),
        'CLOAD': dict(load_map),
        'DEFORM': dict(load_map),
        'TSTEP': _identity_dict(cat['tstep_id']),
        'TSTEPNL': _identity_dict(cat['tstepnl_id']),
        'SUPORT1': _identity_dict(cat['suport1_id']),
        'NLPARM': {int(k): int(k) for k in model.nlparms},
        'NLPCI': {int(k): int(k) for k in model.nlpcis},
        'SDAMPING': table_sdamping_map,
        'SDAMPING(FLUID)': dict(table_sdamping_map),
        'DAMPING': damping_map,
        'DAMPING(FLUID)': dict(damping_map),
        'DESSUB': dessub_map,
        'DESGLB': dict(dessub_map),
        'DESOBJ': dresp_map,
        'GUST': _identity_dict(gust_ids),
        'TRIM': _identity_dict(trim_ids),
        'IC': _identity_dict(tic_ids),
        'CSSCHD': _identity_dict(csschd_ids),
        'TFL': _identity_dict(cat['tf_id']),
        'TEMP': dict(load_map),
        'TEMPERATURE': dict(load_map),
        'TEMPERATURE(LOAD)': dict(load_map),
        'TEMPERATURE(INITIAL)': dict(load_map),
        'TEMPERATURE(BOTH)': dict(load_map),
        'TEMPERATURE(MATERIAL)': dict(load_map),
    }


def _compose_mapper(mapper: MAPPER, mapper_renumber: MAPPER) -> MAPPER:
    """Composes ``mapper`` (orig -> merged) with ``mapper_renumber`` (merged -> final)."""
    composed: MAPPER = {}
    for map_type, sub_mapper in mapper.items():
        renum_sub = mapper_renumber.get(map_type, {})
        composed[map_type] = {
            id_orig: renum_sub.get(id_merge, id_merge)
            for id_orig, id_merge in sub_mapper.items()
        }
    return composed


def _assemble_mapper(mappers: list[MAPPER],
                     mapper_0: MAPPER,
                     mapper_renumber: Optional[MAPPER]=None) -> list[MAPPER]:
    """Assembles final per-model ID mappers from original IDs to merged model IDs."""
    all_raw = [mapper_0] + mappers
    if mapper_renumber is None:
        return all_raw
    return [_compose_mapper(m, mapper_renumber) for m in all_raw]
