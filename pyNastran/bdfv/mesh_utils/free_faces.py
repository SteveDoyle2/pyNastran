"""
Vectorized solid element face extraction and free-face skinning.

defines:
 - get_element_faces_arrays(model, element_ids=None)
 - get_solid_skin_faces_arrays(model, element_ids=None)
 - get_element_faces(model, element_ids=None)
 - get_solid_skin_faces(model, element_ids=None)
 - write_skin_solid_faces(model, skin_filename,
                          write_solids=False, write_shells=True,
                          size=8, is_double=False, encoding=None,
                          punch=False, log=None)

"""
from __future__ import annotations
from pathlib import PurePath
from typing import Iterable, Optional, TYPE_CHECKING

import numpy as np

from pyNastran.bdf.field_writer_8 import print_card_8
from pyNastran.bdf.field_writer_16 import print_card_16
from pyNastran.bdfv.bdf import BDF, read_bdf

if TYPE_CHECKING:  # pragma: no cover
    from cpylog import SimpleLogger
    from pyNastran.utils import PathLike


# Outward-normal face node index tables (0-based into each solid's nodes array)
# following Nastran QRG node conventions for linear and quadratic solids.
CTETRA4_FACES = np.array([
    [0, 2, 1],
    [0, 1, 3],
    [1, 2, 3],
    [2, 0, 3],
], dtype='int32')

CTETRA10_FACES = np.array([
    [0, 2, 1, 6, 5, 4],
    [0, 1, 3, 4, 8, 7],
    [1, 2, 3, 5, 9, 8],
    [2, 0, 3, 6, 7, 9],
], dtype='int32')

CPENTA6_TRI_FACES = np.array([
    [0, 2, 1],
    [3, 4, 5],
], dtype='int32')

CPENTA6_QUAD_FACES = np.array([
    [0, 1, 4, 3],
    [1, 2, 5, 4],
    [2, 0, 3, 5],
], dtype='int32')

CPENTA15_TRI_FACES = np.array([
    [0, 2, 1, 8, 7, 6],
    [3, 4, 5, 12, 13, 14],
], dtype='int32')

CPENTA15_QUAD_FACES = np.array([
    [0, 1, 4, 3, 6, 10, 12, 9],
    [1, 2, 5, 4, 7, 11, 13, 10],
    [2, 0, 3, 5, 8, 9, 14, 11],
], dtype='int32')

CPYRAM5_QUAD_FACES = np.array([
    [0, 3, 2, 1],
], dtype='int32')

CPYRAM5_TRI_FACES = np.array([
    [0, 1, 4],
    [1, 2, 4],
    [2, 3, 4],
    [3, 0, 4],
], dtype='int32')

CPYRAM13_QUAD_FACES = np.array([
    [0, 3, 2, 1, 8, 7, 6, 5],
], dtype='int32')

CPYRAM13_TRI_FACES = np.array([
    [0, 1, 4, 5, 10, 9],
    [1, 2, 4, 6, 11, 10],
    [2, 3, 4, 7, 12, 11],
    [3, 0, 4, 8, 9, 12],
], dtype='int32')

CHEXA8_FACES = np.array([
    [0, 3, 2, 1],
    [4, 5, 6, 7],
    [0, 1, 5, 4],
    [1, 2, 6, 5],
    [2, 3, 7, 6],
    [3, 0, 4, 7],
], dtype='int32')

CHEXA20_FACES = np.array([
    [0, 3, 2, 1, 11, 10, 9, 8],
    [4, 5, 6, 7, 16, 17, 18, 19],
    [0, 1, 5, 4, 8, 13, 16, 12],
    [1, 2, 6, 5, 9, 14, 17, 13],
    [2, 3, 7, 6, 10, 15, 18, 14],
    [3, 0, 4, 7, 11, 12, 19, 15],
], dtype='int32')

# (card_attr, nnode_base, linear_face_tables, quad_face_tables)
_SOLID_FACE_SPECS: tuple[tuple[str, int, tuple[np.ndarray, ...], tuple[np.ndarray, ...]], ...] = (
    ('ctetra', 4, (CTETRA4_FACES,), (CTETRA10_FACES,)),
    ('cpenta', 6, (CPENTA6_TRI_FACES, CPENTA6_QUAD_FACES), (CPENTA15_TRI_FACES, CPENTA15_QUAD_FACES)),
    ('cpyram', 5, (CPYRAM5_QUAD_FACES, CPYRAM5_TRI_FACES), (CPYRAM13_QUAD_FACES, CPYRAM13_TRI_FACES)),
    ('chexa', 8, (CHEXA8_FACES,), (CHEXA20_FACES,)),
)


def get_element_faces_arrays(
    model: BDF,
    element_ids: Optional[Iterable[int] | int] = None,
) -> dict[int, tuple[np.ndarray, np.ndarray]]:
    """Vectorized extraction of all solid element faces (including internal faces).

    Parameters
    ----------
    model : BDF
        the vectorized BDF model
    element_ids : Iterable[int] | int | None; default=None
        subset of solid element IDs to consider (default=None -> all solids)

    Returns
    -------
    faces_by_nnode : dict[int, tuple[np.ndarray, np.ndarray]]
        Maps face node count ``k`` in ``{3, 4, 6, 8}`` to ``(eids, faces)``
        where ``eids`` has shape ``(m,)`` and ``faces`` has shape ``(m, k)``
        with outward-pointing Nastran node ordering.
    """
    eids_filter: Optional[np.ndarray]
    if element_ids is None:
        eids_filter = None
    elif isinstance(element_ids, (int, np.integer)):
        eids_filter = np.array([int(element_ids)], dtype=model.idtype)
    else:
        eids_filter = np.asarray(list(element_ids), dtype=model.idtype)
        if eids_filter.size == 0:
            return {}

    buckets: dict[int, list[tuple[np.ndarray, np.ndarray]]] = {3: [], 4: [], 6: [], 8: []}

    for attr_name, nbase, lin_tables, quad_tables in _SOLID_FACE_SPECS:
        card = getattr(model, attr_name, None)
        if card is None or card.n == 0:
            continue

        if eids_filter is not None:
            mask = np.isin(card.element_id, eids_filter)
            if not np.any(mask):
                continue
            card_eids = card.element_id[mask]
            card_nodes = card.nodes[mask]
        else:
            card_eids = card.element_id
            card_nodes = card.nodes

        if card_nodes.shape[1] > nbase:
            is_quad = np.any(card_nodes[:, nbase:] > 0, axis=1)
        else:
            is_quad = np.zeros(len(card_eids), dtype=bool)

        if np.any(~is_quad):
            lin_eids = card_eids[~is_quad]
            lin_nodes = card_nodes[~is_quad, :nbase]
            for table in lin_tables:
                nfaces, k = table.shape
                faces = lin_nodes[:, table].reshape(-1, k)
                eids_rep = np.repeat(lin_eids, nfaces)
                buckets[k].append((eids_rep, faces))

        if np.any(is_quad):
            quad_eids = card_eids[is_quad]
            quad_nodes = card_nodes[is_quad]
            for table in quad_tables:
                nfaces, k = table.shape
                faces = quad_nodes[:, table].reshape(-1, k)
                eids_rep = np.repeat(quad_eids, nfaces)
                buckets[k].append((eids_rep, faces))

    out: dict[int, tuple[np.ndarray, np.ndarray]] = {}
    for k, items in buckets.items():
        if not items:
            continue
        eids_all = np.concatenate([it[0] for it in items])
        faces_all = np.vstack([it[1] for it in items])
        out[k] = (eids_all, faces_all)
    return out


def get_solid_skin_faces_arrays(
    model: BDF,
    element_ids: Optional[Iterable[int] | int] = None,
) -> dict[int, tuple[np.ndarray, np.ndarray]]:
    """Vectorized extraction of solid skin (exterior/non-internal) faces.

    Internal faces shared by exactly 2 solid elements cancel out via
    vectorized sorted-key grouping (``np.unique(..., return_counts=True)``).

    Parameters
    ----------
    model : BDF
        the vectorized BDF model
    element_ids : Iterable[int] | int | None; default=None
        subset of solid element IDs to consider (default=None -> all solids)

    Returns
    -------
    skin_by_nnode : dict[int, tuple[np.ndarray, np.ndarray]]
        Maps face node count ``k`` in ``{3, 4, 6, 8}`` to ``(skin_eids, skin_faces)``
        where ``skin_eids`` has shape ``(s,)`` and ``skin_faces`` has shape ``(s, k)``
        with outward-pointing node ordering.
    """
    faces_by_nnode = get_element_faces_arrays(model, element_ids=element_ids)
    skin_by_nnode: dict[int, tuple[np.ndarray, np.ndarray]] = {}

    for k, (eids_all, faces_all) in faces_by_nnode.items():
        sorted_faces = np.sort(faces_all, axis=1)
        _uniq, first_idx, counts = np.unique(
            sorted_faces, axis=0, return_index=True, return_counts=True)
        keep_unique = counts != 2
        if not np.any(keep_unique):
            continue
        keep_idx = first_idx[keep_unique]
        # Preserve original element/face order for deterministic output
        keep_idx.sort()
        skin_by_nnode[k] = (eids_all[keep_idx], faces_all[keep_idx])

    return skin_by_nnode


def get_element_faces(
    model: BDF,
    element_ids: Optional[Iterable[int] | int] = None,
) -> list[tuple[int, list[int]]]:
    """Gets the elements and faces that are skinned from solid elements.

    This includes internal faces.

    Parameters
    ----------
    model : BDF
        the vectorized BDF model
    element_ids : Iterable[int] | int | None; default=None
        skin a subset of element faces (default=None -> all solid elements)

    Returns
    -------
    eid_faces : list[tuple[int, list[int]]]
        list of ``(eid, face_node_ids)`` pairs with outward face ordering
    """
    faces_by_nnode = get_element_faces_arrays(model, element_ids=element_ids)
    eid_faces: list[tuple[int, list[int]]] = []
    for k in (3, 4, 6, 8):
        if k not in faces_by_nnode:
            continue
        eids_all, faces_all = faces_by_nnode[k]
        for eid, face in zip(eids_all.tolist(), faces_all.tolist()):
            eid_faces.append((eid, face))
    return eid_faces


def get_solid_skin_faces(
    model: BDF,
    element_ids: Optional[Iterable[int] | int] = None,
) -> tuple[dict[tuple[int, ...], list[int]], dict[tuple[int, ...], list[int]]]:
    """Gets the elements and faces that are skinned from solid elements.

    Internal faces shared by 2 solid elements are excluded.

    Parameters
    ----------
    model : BDF
        the vectorized BDF model
    element_ids : Iterable[int] | int | None; default=None
        subset of solid element IDs to consider (default=None -> all solids)

    Returns
    -------
    eid_set : dict[tuple[int, ...], list[int]]
        key : sorted face node IDs tuple
        value : list of element IDs with that face
    face_map : dict[tuple[int, ...], list[int]]
        key : sorted face node IDs tuple
        value : raw (unsorted, outward-ordered) face node IDs list
    """
    faces_by_nnode = get_element_faces_arrays(model, element_ids=element_ids)
    eid_set: dict[tuple[int, ...], list[int]] = {}
    face_map: dict[tuple[int, ...], list[int]] = {}

    for k in (3, 4, 6, 8):
        if k not in faces_by_nnode:
            continue
        eids_all, faces_all = faces_by_nnode[k]
        sorted_faces = np.sort(faces_all, axis=1)
        uniq, first_idx, inv, counts = np.unique(
            sorted_faces, axis=0, return_index=True, return_inverse=True, return_counts=True)

        # Populate face_map for all faces (matching bdf.mesh_utils.free_faces)
        uniq_list = uniq.tolist()
        raw_list = faces_all[first_idx].tolist()
        for key_list, raw_face in zip(uniq_list, raw_list):
            face_map[tuple(key_list)] = raw_face

        # Fast path when no non-manifold faces (counts > 2) exist
        if np.all((counts == 1) | (counts == 2)):
            single_mask = counts == 1
            single_idx = first_idx[single_mask]
            single_keys = uniq[single_mask].tolist()
            single_eids = eids_all[single_idx].tolist()
            for key_list, eid in zip(single_keys, single_eids):
                eid_set[tuple(key_list)] = [eid]
        else:
            keep_uid = np.flatnonzero(counts != 2)
            keep_mask = counts[inv] != 2
            kept_inv = inv[keep_mask]
            kept_eids = eids_all[keep_mask]
            for uid in keep_uid.tolist():
                eid_set[tuple(uniq_list[uid])] = kept_eids[kept_inv == uid].tolist()

    return eid_set, face_map


def _get_solid_eid_to_mid_lookup(
    model: BDF,
) -> tuple[np.ndarray, np.ndarray]:
    """Build sorted ``(solid_eids, solid_mids)`` lookup arrays for solid elements.

    Returns ``(eids_sorted, mids_for_eids)`` where ``mids_for_eids[i] == 0`` if
    no solid property material ID could be resolved.
    """
    # Collect property_id -> material_id across solid property cards
    prop_pids: list[np.ndarray] = []
    prop_mids: list[np.ndarray] = []

    for prop_attr in ('psolid', 'plsolid'):
        prop = getattr(model, prop_attr, None)
        if prop is not None and prop.n > 0:
            prop_pids.append(prop.property_id)
            prop_mids.append(prop.material_id)

    for prop_attr, layer_attr in (('pcomps', 'ilayer'), ('pcompls', 'iply')):
        prop = getattr(model, prop_attr, None)
        if prop is not None and prop.n > 0:
            layers = getattr(prop, layer_attr)
            first_mids = prop.material_id[layers[:, 0]]
            prop_pids.append(prop.property_id)
            prop_mids.append(first_mids)

    if prop_pids:
        all_pids = np.concatenate(prop_pids)
        all_mids = np.concatenate(prop_mids)
        order = np.argsort(all_pids)
        all_pids = all_pids[order]
        all_mids = all_mids[order]
    else:
        all_pids = np.array([], dtype=model.idtype)
        all_mids = np.array([], dtype=model.idtype)

    # Collect solid element_id -> property_id -> material_id
    elem_eids: list[np.ndarray] = []
    elem_pids: list[np.ndarray] = []
    for attr_name in ('ctetra', 'cpenta', 'cpyram', 'chexa'):
        card = getattr(model, attr_name, None)
        if card is not None and card.n > 0:
            elem_eids.append(card.element_id)
            elem_pids.append(card.property_id)

    if not elem_eids:
        empty = np.array([], dtype=model.idtype)
        return empty, empty

    eids = np.concatenate(elem_eids)
    pids = np.concatenate(elem_pids)
    eorder = np.argsort(eids)
    eids = eids[eorder]
    pids = pids[eorder]

    mids = np.zeros(len(eids), dtype=model.idtype)
    if len(all_pids) > 0:
        idx = np.searchsorted(all_pids, pids)
        in_bounds = idx < len(all_pids)
        matched = np.zeros(len(eids), dtype=bool)
        matched[in_bounds] = all_pids[idx[in_bounds]] == pids[in_bounds]
        mids[matched] = all_mids[idx[matched]]

    return eids, mids


def _max_id_across_cards(cards: list, attr: str) -> int:
    """Return the maximum ID across a list of vectorized cards (0 if all empty)."""
    max_val = 0
    for card in cards:
        if card.n > 0:
            arr = getattr(card, attr, None)
            if arr is not None and len(arr) > 0:
                val = int(arr.max())
                if val > max_val:
                    max_val = val
    return max_val


def _print_card(card: list, size: int) -> str:
    """Format a BDF card with fallback from 8-char to 16-char if needed."""
    if size == 8:
        try:
            return print_card_8(card)
        except RuntimeError:
            return print_card_16(card)
    return print_card_16(card)


def write_skin_solid_faces(
    model: BDF | PathLike,
    skin_filename: PathLike,
    write_solids: bool = False,
    write_shells: bool = True,
    size: int = 8,
    is_double: bool = False,
    encoding: Optional[str] = None,
    punch: bool = False,
    log: Optional[SimpleLogger] = None,
) -> None:
    """Writes the skinned exterior faces of solid elements to a BDF file.

    Parameters
    ----------
    model : BDF | PathLike
        the vectorized BDF model (or path to a BDF file to read)
    skin_filename : PathLike
        the output BDF file path to write
    write_solids : bool; default=False
        write solid elements that have skinned faces (along with their
        properties and materials)
    write_shells : bool; default=True
        write newly created shell elements (``CTRIA3``, ``CQUAD4``,
        ``CTRIA6``, ``CQUAD8``) along with ``PSHELL`` and ``MAT1`` cards
    size : int; default=8
        the BDF field width (8 or 16)
    is_double : bool; default=False
        double precision flag (for 16-char cards)
    encoding : str | None; default=None
        file encoding (None -> model default)
    punch : bool; default=False
        passed to ``read_bdf`` if ``model`` is a path
    log : SimpleLogger | None; default=None
        logger passed to ``read_bdf`` if ``model`` is a path

    """
    if isinstance(model, (str, PurePath)):
        model = read_bdf(model, punch=punch, log=log)

    if not write_solids and not write_shells:
        raise RuntimeError('write_solids=False write_shells=False')

    nelements = sum(card.n for card in model.element_cards)
    nproperties = sum(card.n for card in model.property_cards)
    material_cards = model.structural_material_cards + model.thermal_material_cards
    nmaterials = sum(card.n for card in material_cards)

    if nelements == 0 or nmaterials == 0 or nproperties == 0:
        msg = (
            'returning due to no elements/materials/properties\n'
            f'  nelements={nelements} nmaterials={nmaterials} nproperties={nproperties}'
        )
        model.log.warning(msg)
        return

    skin_by_nnode = get_solid_skin_faces_arrays(model)
    if not skin_by_nnode:
        model.log.info('returning due to no elements in set')
        return

    solid_eids_sorted, solid_mids_sorted = _get_solid_eid_to_mid_lookup(model)

    # Collect eids, nids, and mids to write
    eids_list: list[np.ndarray] = []
    nids_list: list[np.ndarray] = []
    for _k, (skin_eids, skin_faces) in skin_by_nnode.items():
        eids_list.append(skin_eids)
        nids_list.append(skin_faces.ravel())

    eids_to_write = np.unique(np.concatenate(eids_list))

    if write_solids:
        # Include all nodes of the solid elements that touch the skin
        for attr_name in ('ctetra', 'cpenta', 'cpyram', 'chexa'):
            card = getattr(model, attr_name, None)
            if card is None or card.n == 0:
                continue
            mask = np.isin(card.element_id, eids_to_write)
            if np.any(mask):
                nids_list.append(card.nodes[mask].ravel())

    nids_all = np.unique(np.concatenate(nids_list))
    nids_to_write = nids_all[nids_all > 0]

    # Resolve unique solid material IDs used by skin elements
    idx_eids = np.searchsorted(solid_eids_sorted, eids_to_write)
    used_mids = solid_mids_sorted[idx_eids]
    mids_to_write = np.unique(used_mids[used_mids > 0])

    eid_shell = _max_id_across_cards(model.element_cards, 'element_id') + 1
    pid_shell = _max_id_across_cards(model.property_cards, 'property_id') + 1
    mid_shell = _max_id_across_cards(material_cards, 'material_id') + 1

    encoding_out = model.get_encoding(encoding)
    with open(skin_filename, 'w', encoding=encoding_out) as bdf_file:
        bdf_file.write('$ pyNastran: punch=True\n')

        # Write GRID cards
        if len(nids_to_write) > 0 and model.grid.n > 0:
            grid_sub = model.grid.slice_card_by_node_id(nids_to_write)
            grid_sub.write_file(bdf_file, size=size, is_double=is_double)

        # Write non-zero COORD cards
        if model.coord.n > 0:
            nonzero_cids = model.coord.coord_id[model.coord.coord_id != 0]
            if len(nonzero_cids) > 0:
                coord_sub = model.coord.slice_card_by_id(nonzero_cids)
                coord_sub.write_file(bdf_file, size=size, is_double=is_double)

        if write_solids:
            for attr_name in ('ctetra', 'cpenta', 'cpyram', 'chexa'):
                card = getattr(model, attr_name, None)
                if card is None or card.n == 0:
                    continue
                mask = np.isin(card.element_id, eids_to_write)
                if np.any(mask):
                    sub = card.slice_card_by_index(np.flatnonzero(mask))
                    sub.write_file(bdf_file, size=size, is_double=is_double)

            for prop_card in model.property_cards:
                if prop_card.n > 0:
                    prop_card.write_file(bdf_file, size=size, is_double=is_double)

            if len(mids_to_write) > 0:
                for mat_card in material_cards:
                    if mat_card.n == 0:
                        continue
                    mask = np.isin(mat_card.material_id, mids_to_write)
                    if np.any(mask):
                        sub = mat_card.slice_card_by_index(np.flatnonzero(mask))
                        sub.write_file(bdf_file, size=size, is_double=is_double)

        if write_shells:
            # Map each solid mid -> shell pid (pid_shell + imid)
            for imid, _mid in enumerate(mids_to_write.tolist()):
                bdf_file.write(_print_card(['PSHELL', pid_shell + imid, mid_shell + imid, 0.1], size))
                bdf_file.write(_print_card(['MAT1', mid_shell + imid, 3.0e7, None, 0.3], size))

            card_name_map = {
                3: 'CTRIA3',
                4: 'CQUAD4',
                6: 'CTRIA6',
                8: 'CQUAD8',
            }
            for k in (3, 4, 6, 8):
                if k not in skin_by_nnode:
                    continue
                card_name = card_name_map[k]
                skin_eids, skin_faces = skin_by_nnode[k]
                eidx = np.searchsorted(solid_eids_sorted, skin_eids)
                face_mids = solid_mids_sorted[eidx]
                valid_mid = face_mids > 0
                if not np.any(valid_mid):
                    continue
                skin_faces_valid = skin_faces[valid_mid]
                face_mids_valid = face_mids[valid_mid]
                imids = np.searchsorted(mids_to_write, face_mids_valid)
                pids = pid_shell + imids

                for pid, face in zip(pids.tolist(), skin_faces_valid.tolist()):
                    # Convert 0 midside nodes to None (blank field in Nastran)
                    nids_fields = [None if nid == 0 else nid for nid in face]
                    bdf_file.write(_print_card([card_name, eid_shell, pid] + nids_fields, size))
                    eid_shell += 1

        bdf_file.write('ENDDATA\n')
