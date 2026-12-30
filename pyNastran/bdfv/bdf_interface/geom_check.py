from __future__ import annotations
import numpy as np
from typing import TYPE_CHECKING
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdfv.cards.base_card import VectorizedBaseCard


def _is_sorted_unique(arr: np.ndarray) -> bool:
    """Check if array is sorted and unique using O(n) diff instead of O(n log n) np.unique."""
    if len(arr) <= 1:
        return True
    return bool(np.all(np.diff(arr) > 0))


def stack_ids(cards: list[VectorizedBaseCard], id_name: Optional[str]=None) -> np.ndarray:
    """
    Gets the sorted, unique ids of a list of cards

    Notes
    -----
    Unlike ``hstack_msg``, an empty list is allowed, so the ids referenced
    by the calling card are flagged as missing instead of raising.
    """
    if id_name is None or id_name == 'id':
        ids_list = [getattr(card, card._id_name) for card in cards if card.n > 0]
    else:
        ids_list = [getattr(card, id_name) for card in cards if card.n > 0]
    if len(ids_list) == 0:
        return np.array([], dtype='int32')
    return np.unique(np.hstack(ids_list))


def stack_node_ids(model) -> np.ndarray:
    """Gets sorted, unique node IDs across GRID, SPOINT, and EPOINT (including parent if superelement)."""
    grid_nids = model.grid.node_id
    parent = getattr(model, '_parent_model', None)
    if model.spoint.n == 0 and model.epoint.n == 0 and parent is None:
        return grid_nids
    parts = []
    if len(grid_nids):
        parts.append(grid_nids)
    if model.spoint.n > 0:
        parts.append(model.spoint.ids)
    if model.epoint.n > 0:
        parts.append(model.epoint.ids)
    if parent is not None:
        parent_nids = stack_node_ids(parent)
        if len(parent_nids):
            parts.append(parent_nids)
    if not parts:
        return np.array([], dtype='int32')
    return np.unique(np.hstack(parts))


def _sorted_dict_keys(d: dict) -> np.ndarray:
    if not d:
        return np.array([], dtype='int32')
    return np.unique(np.array(list(d.keys()), dtype='int32'))


def get_tabled_ids(model) -> np.ndarray:
    """Gets sorted, unique TABLEDi IDs from ``model.tables_d``."""
    return _sorted_dict_keys(model.tables_d)


def get_tablem_ids(model) -> np.ndarray:
    """Gets sorted, unique TABLEMi IDs from ``model.tables_m``."""
    return _sorted_dict_keys(model.tables_m)


def get_tables_ids(model) -> np.ndarray:
    """Gets sorted, unique TABLES1/TABLEST IDs from ``model.tables``."""
    keys = [k for k, t in model.tables.items() if t.type.startswith('TABLES')]
    if not keys:
        return np.array([], dtype='int32')
    return np.unique(np.array(keys, dtype='int32'))


def get_tableh_ids(model) -> np.ndarray:
    """Gets sorted, unique TABLEH1/TABLEHT IDs from ``model.tables``."""
    keys = [k for k, t in model.tables.items() if t.type.startswith('TABLEH')]
    if not keys:
        return np.array([], dtype='int32')
    return np.unique(np.array(keys, dtype='int32'))


def get_tabdmp_ids(model) -> np.ndarray:
    """Gets sorted, unique TABDMP1 IDs from ``model.tables_sdamping``."""
    return _sorted_dict_keys(model.tables_sdamping)


def get_tabrnd_ids(model) -> np.ndarray:
    """Gets sorted, unique TABRND1/TABRNDG IDs from ``model.random_tables``."""
    return _sorted_dict_keys(model.random_tables)


def get_deqatn_ids(model) -> np.ndarray:
    """Gets sorted, unique DEQATN IDs from ``model.dequations``."""
    return _sorted_dict_keys(model.dequations)


def check_dtable_labels(model, labels: np.ndarray, missing: dict[str, np.ndarray]) -> None:
    """Checks DTABLE constant labels against ``model.dtable.default_values``."""
    if len(labels) == 0:
        return
    used = np.unique(labels)
    used = used[used != '']
    if len(used) == 0:
        return
    if model.dtable is None or not model.dtable.default_values:
        missing['dtable_label'] = used
        return
    known = set(model.dtable.default_values.keys())
    umissing = np.array([lbl for lbl in used if lbl not in known], dtype=used.dtype)
    if len(umissing):
        missing['dtable_label'] = umissing


def geom_check(self: VectorizedBaseCard,
               missing: dict[str, np.ndarray],
               node=None, filter_node0: bool=False,
               coord=None,
               property_id=None, material_id=None,
               element_id=None,
               mpc=None, spc=None,
               spoint=None,
               aecomp=None,
               set1=None,
               set_id=None,
               caero=None,
               aesurf_id=None,
               aefact_id=None,
               aelist_id=None,
               flfact_id=None,
               delay=None,
               dphase=None,
               dconstr_id=None,
               desvar_id=None,
               ddval_id=None,
               dresp_id=None,
               deqatn_id=None,
               tabled_id=None,
               tablem_id=None,
               tables_id=None,
               tableh_id=None,
               tabdmp_id=None,
               tabrnd_id=None,
               load_id=None,
               dload_id=None,
               bolt_id=None,
               nsm_id=None,
               glue_id=None,
               contact_id=None,
               contact_region_id=None,
               imperf_id=None,
               pconv_id=None,
               pconvm_id=None,
               iview=None,
               rad_mid=None,
               icavity=None,
               ) -> None:

    _geom_check_node(missing, node, filter_node0=filter_node0)
    _geom_check(missing, coord, 'coord_id', 'coords')
    _geom_check(missing, property_id, 'property_id', 'properties')
    _geom_check(missing, element_id, 'element_id', 'elements')
    _geom_check(missing, material_id, 'material_id', 'materials')
    _geom_check(missing, mpc, 'mpc_id', 'mpcs')
    _geom_check(missing, spc, 'spc_id', 'spcs')
    _geom_check(missing, spoint, 'spoint_id', 'spoints')
    _geom_check(missing, aecomp, 'aecomp_id', 'aecomps')
    _geom_check(missing, set1, 'set1', 'set1s')
    _geom_check(missing, set_id, 'set_id', 'sets')
    _geom_check(missing, caero, 'caero_id', 'caeros')
    _geom_check(missing, aesurf_id, 'aesurf_id', 'aesurfs')
    _geom_check(missing, aefact_id, 'aefact_id', 'aefacts')
    _geom_check(missing, aelist_id, 'aelist_id', 'aelists')
    _geom_check(missing, flfact_id, 'flfact_id', 'flfacts')
    _geom_check(missing, delay, 'delay', 'delays', filter0=True)
    _geom_check(missing, dphase, 'dphase', 'dphases', filter0=True)
    _geom_check(missing, dconstr_id, 'dconstr_id', 'dconstr')
    _geom_check(missing, desvar_id, 'desvar_id', 'desvars')
    _geom_check(missing, ddval_id, 'ddval_id', 'ddvals')
    _geom_check(missing, dresp_id, 'dresp_id', 'dresps')
    _geom_check(missing, deqatn_id, 'deqatn_id', 'deqatns')
    _geom_check(missing, tabled_id, 'tabled_id', 'tableds')
    _geom_check(missing, tablem_id, 'tablem_id', 'tablems')
    _geom_check(missing, tables_id, 'tables_id', 'tables')
    _geom_check(missing, tableh_id, 'tableh_id', 'tablehs')
    _geom_check(missing, tabdmp_id, 'tabdmp_id', 'tabdmps')
    _geom_check(missing, tabrnd_id, 'tabrnd_id', 'tabrnds')
    _geom_check(missing, load_id, 'load_id', 'loads')
    _geom_check(missing, dload_id, 'dload_id', 'dloads')
    _geom_check(missing, bolt_id, 'bolt_id', 'bolts')
    _geom_check(missing, nsm_id, 'nsm_id', 'nsms')
    _geom_check(missing, glue_id, 'glue_id', 'bgsets')
    _geom_check(missing, contact_id, 'contact_id', 'bctsets')
    _geom_check(missing, contact_region_id, 'contact_region_id', 'contact_regions')
    _geom_check(missing, imperf_id, 'imperf_id', 'imperfs')
    _geom_check(missing, pconv_id, 'pconv_id', 'pconv')
    _geom_check(missing, pconvm_id, 'pconvm_id', 'pconvm')
    _geom_check(missing, iview, 'iview', 'views')
    _geom_check(missing, rad_mid, 'rad_mid', 'radm')
    _geom_check(missing, icavity, 'icavity', 'radcav')

def _geom_check_node(missing: dict[str, np.ndarray],
                     node, filter_node0: bool):
    if node is None:
        return
    nid, node_id = node
    if len(node_id) == 0:
        return
    if len(nid) == 0:
        unid = np.unique(node_id)
        if filter_node0:
            unid = np.setdiff1d(unid, [0])
        if len(unid):
            missing['node_id'] = unid
        return
    assert len(nid) > 0, nid
    inode, umissing = find_missing(nid, node_id, 'nodes')
    if filter_node0:
        umissing = np.setdiff1d(umissing, [0])
    if len(umissing):
        missing['node_id'] = umissing
    #del inode, umissing, nid, node_id

def _geom_check(missing: dict[str, np.ndarray],
                group: list[np.ndarray, np.ndarray],
                name: str,
                names: str, filter0: bool=True):
    """
    _geom_check(missing, coord, 'coord_id', 'coords')
    """
    if group is not None:
        all_ids, used_ids = group
        if not isinstance(all_ids, np.ndarray) and hasattr(all_ids, 'ids'):
            all_ids = all_ids.ids
        if filter0:
            # you don't need a DELAY if the only used ID=0
            used_ids = np.setdiff1d(used_ids, [0])
        if len(used_ids) == 0:
            return

        if len(all_ids) == 0:
            #log.warning(f'{name}: no ids: {all_ids}')
            umissing = np.unique(used_ids)
        else:
            if not _is_sorted_unique(all_ids):
                all_ids = np.unique(all_ids)
            iset, umissing = find_missing(all_ids, used_ids, names)
        if len(umissing):
            missing[name] = umissing

def find_missing(all_nodes_sorted: np.ndarray, my_nodes: np.ndarray,
                 name: str) -> tuple[np.ndarray, np.ndarray]:
    assert isinstance(all_nodes_sorted, np.ndarray), all_nodes_sorted
    assert isinstance(my_nodes, (np.ndarray, list)), my_nodes
    assert _is_sorted_unique(all_nodes_sorted), f'all_{name}_sorted is not sorted/unique'
    inode = np.searchsorted(all_nodes_sorted, my_nodes)
    if my_nodes.ndim == 1:
        nnodes = len(all_nodes_sorted)
        ibad = np.where(inode == nnodes)
        #if len(ibad[0]):
            #raise NotImplementedError('check this case...probably fine')
        inode[ibad] = -1
    elif my_nodes.ndim == 2:
        nnodes = len(all_nodes_sorted)
        ibad = np.where(inode == nnodes)
        inode[ibad] = -1
        #if len(ibad[0]):
            #print('all_nodes_sorted', all_nodes_sorted)
            #print('my_nodes\n', my_nodes)
            #print(inode)
            #raise NotImplementedError('check this case...probably fine')
    else:
        raise RuntimeError(my_nodes.shape)

    try:
        actual = all_nodes_sorted[inode]
    except IndexError:
        unique_my_nodes_sorted = np.unique(my_nodes.ravel())
        print(f'all_{name}_sorted={all_nodes_sorted}')
        print(f'unique_my_{name}_sorted={unique_my_nodes_sorted}')
        raise
    expected = my_nodes
    is_missing = (actual != expected)
    imissing = expected[is_missing]
    umissing = np.unique(imissing)
    return inode, umissing
