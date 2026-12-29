"""
defines:
 - get_element_faces(model, element_ids=None)
 - get_solid_skin_faces(model, element_ids=None)
 - write_skin_solid_faces(model, skin_filename,
                          write_solids=False, write_shells=True,
                          size=8, is_double=False, encoding=None,
                          punch=False, log=None)

"""
from __future__ import annotations
from collections import defaultdict
from pathlib import PurePath
from typing import Iterable, Optional, Any

from pyNastran.bdf.field_writer_8 import print_card_8
from pyNastran.bdf.field_writer_16 import print_card_16
from pyNastran.bdf.bdf import read_bdf, BDF


# Outward-normal face node index tables (0-based into each solid's node_ids)
# following Nastran QRG node conventions for linear and quadratic solids.
_CTETRA4_FACES: tuple[tuple[int, ...], ...] = (
    (0, 2, 1),
    (0, 1, 3),
    (1, 2, 3),
    (2, 0, 3),
)

_CTETRA10_FACES: tuple[tuple[int, ...], ...] = (
    (0, 2, 1, 6, 5, 4),
    (0, 1, 3, 4, 8, 7),
    (1, 2, 3, 5, 9, 8),
    (2, 0, 3, 6, 7, 9),
)

_CPENTA6_FACES: tuple[tuple[int, ...], ...] = (
    (0, 2, 1),
    (3, 4, 5),
    (0, 1, 4, 3),
    (1, 2, 5, 4),
    (2, 0, 3, 5),
)

_CPENTA15_FACES: tuple[tuple[int, ...], ...] = (
    (0, 2, 1, 8, 7, 6),
    (3, 4, 5, 12, 13, 14),
    (0, 1, 4, 3, 6, 10, 12, 9),
    (1, 2, 5, 4, 7, 11, 13, 10),
    (2, 0, 3, 5, 8, 9, 14, 11),
)

_CPYRAM5_FACES: tuple[tuple[int, ...], ...] = (
    (0, 3, 2, 1),
    (0, 1, 4),
    (1, 2, 4),
    (2, 3, 4),
    (3, 0, 4),
)

_CPYRAM13_FACES: tuple[tuple[int, ...], ...] = (
    (0, 3, 2, 1, 8, 7, 6, 5),
    (0, 1, 4, 5, 10, 9),
    (1, 2, 4, 6, 11, 10),
    (2, 3, 4, 7, 12, 11),
    (3, 0, 4, 8, 9, 12),
)

_CHEXA8_FACES: tuple[tuple[int, ...], ...] = (
    (0, 3, 2, 1),
    (4, 5, 6, 7),
    (0, 1, 5, 4),
    (1, 2, 6, 5),
    (2, 3, 7, 6),
    (3, 0, 4, 7),
)

_CHEXA20_FACES: tuple[tuple[int, ...], ...] = (
    (0, 3, 2, 1, 11, 10, 9, 8),
    (4, 5, 6, 7, 16, 17, 18, 19),
    (0, 1, 5, 4, 8, 13, 16, 12),
    (1, 2, 6, 5, 9, 14, 17, 13),
    (2, 3, 7, 6, 10, 15, 18, 14),
    (3, 0, 4, 7, 11, 12, 19, 15),
)

_SOLID_FACE_TABLES: dict[str, tuple[int, tuple[tuple[int, ...], ...], tuple[tuple[int, ...], ...]]] = {
    'CTETRA': (4, _CTETRA4_FACES, _CTETRA10_FACES),
    'CPENTA': (6, _CPENTA6_FACES, _CPENTA15_FACES),
    'CPYRAM': (5, _CPYRAM5_FACES, _CPYRAM13_FACES),
    'CHEXA': (8, _CHEXA8_FACES, _CHEXA20_FACES),
}


def _get_solid_element_faces(elem) -> list[list[Optional[int]]]:
    """Return outward-normal face node ID lists for a linear or quadratic solid."""
    nbase, lin_faces, quad_faces = _SOLID_FACE_TABLES[elem.type]
    nids = elem.node_ids
    if any(nid is None for nid in nids[:nbase]):
        raise RuntimeError(f'There is a None in the face.\n{elem}')
    is_quad = len(nids) > nbase and any(nid is not None and nid != 0 for nid in nids[nbase:])
    face_table = quad_faces if is_quad else lin_faces
    faces: list[list[Optional[int]]] = []
    for idx_tuple in face_table:
        if is_quad:
            face = [None if nids[i] == 0 else nids[i] for i in idx_tuple]
        else:
            face = [nids[i] for i in idx_tuple]
        faces.append(face)
    return faces


def _sort_face_key(face: list[Optional[int]]) -> tuple[Optional[int], ...]:
    """Build a canonical sorted tuple key for face deduplication (None-safe)."""
    if None in face:
        return tuple(sorted(face, key=lambda nid: (nid is None, nid or 0)))
    return tuple(sorted(face))


def _get_solid_prop_mid(prop) -> Optional[int]:
    """Resolve a representative material ID from a solid property card."""
    if prop is None:
        return None
    if prop.type in ('PSOLID', 'PLSOLID'):
        return prop.Mid()
    if prop.type in ('PCOMPS', 'PCOMPLS', 'PCOMP', 'PCOMPG'):
        if hasattr(prop, 'mids') and len(prop.mids) > 0:
            return prop.mids[0]
        return prop.Mid()
    try:
        return prop.Mid()
    except AttributeError:
        return None


def _print_card(card: list, size: int = 8) -> str:
    """Format a BDF card with fallback from 8-char to 16-char if needed."""
    if size == 8:
        try:
            return print_card_8(card)
        except RuntimeError:
            return print_card_16(card)
    return print_card_16(card)


def get_element_faces(model: BDF,
                      element_ids: Optional[Iterable[int]]=None) -> list[tuple[int, list[Optional[int]]]]:
    """
    Gets the elements and faces that are skinned from solid elements.
    This includes internal faces.

    Supports both linear solids (``CTETRA4``, ``CPENTA6``, ``CPYRAM5``, ``CHEXA8``)
    and quadratic solids (``CTETRA10``, ``CPENTA15``, ``CPYRAM13``, ``CHEXA20``)
    with outward-pointing Nastran node ordering.

    Parameters
    ----------
    model : BDF()
        the BDF object
    element_ids : list[int] / None
        skin a subset of element faces
        default=None -> all elements

    Returns
    -------
    eid_faces : list[tuple[int, list[int | None]]]
       value1 : element id
       value2 : face node IDs in outward-normal order

    """
    if element_ids is None:
        element_ids = model.element_ids

    eid_faces: list[tuple[int, list[Optional[int]]]] = []
    for eid in element_ids:
        elem = model.elements[eid]
        if elem.type in _SOLID_FACE_TABLES:
            for face in _get_solid_element_faces(elem):
                eid_faces.append((eid, face))
    return eid_faces


def get_solid_skin_faces(
    model: BDF,
    element_ids: Optional[Iterable[int]]=None,
) -> tuple[dict[tuple[Optional[int], ...], list[int]], dict[tuple[Optional[int], ...], list[Optional[int]]]]:
    """
    Gets the elements and faces that are skinned from solid elements.
    This doesn't include internal faces shared by 2 solid elements.

    Parameters
    ----------
    model : BDF()
        the BDF object
    element_ids : list[int] / None
        skin a subset of element faces
        default=None -> all elements

    Returns
    -------
    eid_set : dict[tuple(int, int, ...)] = list[int]
       key : sorted face
       value : list of element ids with that face
    face_map : dict[tuple(int, int, ...)] = list[int]
       key : sorted face
       value : unsorted face (outward-normal order)

    """
    eid_faces = get_element_faces(model, element_ids=element_ids)
    face_set: dict[tuple[Optional[int], ...], int] = defaultdict(int)
    eid_set: dict[tuple[Optional[int], ...], list[int]] = defaultdict(list)
    face_map: dict[tuple[Optional[int], ...], list[Optional[int]]] = {}
    for eid, face in eid_faces:
        raw_face = list(face)
        tface = _sort_face_key(raw_face)
        face_set[tface] += 1
        eid_set[tface].append(eid)
        face_map[tface] = raw_face

    del_faces = []
    for face, face_count in face_set.items():
        if face_count == 2:
            del_faces.append(face)

    for face in del_faces:
        del face_set[face]
        del eid_set[face]
    return eid_set, face_map


def write_skin_solid_faces(model, skin_filename,
                           write_solids=False, write_shells=True,
                           size=8, is_double=False, encoding=None,
                           punch=False, log=None):
    """
    Writes the skinned elements

    Parameters
    ----------
    model : BDF() or str
        BDF : the BDF object
        str : bdf_filename and the read_bdf method is called
    skin_filename : str
        the file to write
    write_solids : bool; default=False
        write solid elements that have skinned faces
    write_shells : bool; default=True
        write shell elements (``CTRIA3``, ``CQUAD4``, ``CTRIA6``, ``CQUAD8``)
    size : int; default=8
        the field width
    is_double : bool; default=False
        double precision flag
    encoding : str; default=None -> system default
        the string encoding
    log : logger; default=None
        a python logging object
    punch : bool; default=False
        is this a punch file; passed to ``read_bdf`` if model is a path

    """
    if isinstance(model, (str, PurePath)):
        model = read_bdf(model, punch=punch, log=log)
    if(len(model.element_ids) == 0 or len(model.material_ids) == 0 or
       len(model.property_ids) == 0):
        msg = 'returning due to no elements/materials/properties\n'
        msg += '  nelements=%s nmaterials=%s nproperties=%s' % (
            len(model.element_ids), len(model.material_ids),
            len(model.property_ids)
        )
        model.log.warning(msg)
        return
    eid_set, face_map = get_solid_skin_faces(model)
    if len(eid_set) == 0:
        model.log.info('returning due to no elements in set')
        return

    eid_set_to_write = set()
    nid_set_to_write = set()
    mid_set_to_write = set()
    if write_solids:
        for face, eids in eid_set.items():
            eid_set_to_write.update(eids)
            for eid in eids:
                elem = model.elements[eid]
                pid = elem.Pid()
                prop = model.properties[pid]  # PSOLID
                mid = _get_solid_prop_mid(prop)
                nid_set_to_write.update(nid for nid in elem.node_ids if nid is not None)
                if mid is not None:
                    mid_set_to_write.add(mid)
    elif write_shells:
        for face, eids in eid_set.items():
            eid_set_to_write.update(eids)
            nid_set_to_write.update(nid for nid in face_map[face] if nid is not None)
            for eid in eids:
                elem = model.elements[eid]
                pid = elem.Pid()
                prop = model.properties[pid]  # PSOLID
                mid = _get_solid_prop_mid(prop)
                if mid is not None:
                    mid_set_to_write.add(mid)
    else:
        raise RuntimeError('write_solids=False write_shells=False')

    eids_to_write = list(eid_set_to_write)
    nids_to_write = list(nid_set_to_write)
    mids_to_write = list(mid_set_to_write)

    eid_shell = max(model.elements) + 1
    pid_shell = max(model.properties) + 1
    mid_shell = max(model.materials) + 1
    _write_skin_solid_faces(model, skin_filename, face_map,
                            nids_to_write, eids_to_write, mids_to_write, eid_set,
                            eid_shell, pid_shell, mid_shell,
                            write_solids=write_solids, write_shells=write_shells,
                            size=size, is_double=is_double, encoding=encoding)


def _write_skin_solid_faces(model: BDF, skin_filename: str, face_map,
                            nids_to_write: list[int], eids_to_write: list[int], mids_to_write: list[int],
                            eid_set,
                            eid_shell: int, pid_shell: int, mid_shell: int,
                            write_solids: bool=False, write_shells: bool=True,
                            size: int=8, is_double: bool=False, encoding=None):
    """
    helper method for ``write_skin_solid_faces``

    Parameters
    ----------
    model : BDF()
        the BDF object
    skin_filename : str
        the file to write
    face_map : dict[sorted_face] : face
        sorted_face : tuple[int, ...]
        face : list[int | None]
    nids_to_write : list[int, int, ...]
        list of node ids to write
    eids_to_write : list[int, int, ...]
        list of element ids to write
    mids_to_write : list[int, int, ...]
        list of material ids to write
    eid_set : dict[tuple[int, ...], list[int]]
        mapping of sorted face tuple to element ids
    eid_shell : int
        the next id to use for the shell id
    pid_shell : int
        the next id to use for the shell property
    mid_shell : int
        the next id to use for the shell material
    write_solids : bool; default=False
        write solid elements that have skinned faces
    write_shells : bool; default=True
        write shell elements
    size : int; default=8
        the field width
    is_double : bool; default=False
        double precision flag
    encoding : str; default=None -> system default
        the string encoding

    """
    encoding_out = model.get_encoding(encoding)
    with open(skin_filename, 'w', encoding=encoding_out) as bdf_file:
        bdf_file.write('$ pyNastran: punch=True\n')
        for nid in sorted(nids_to_write):
            if nid is None:
                continue
            node = model.nodes[nid]
            bdf_file.write(node.write_card(size=size, is_double=is_double))

        for cid, coord in model.coords.items():
            if cid == 0:
                continue
            bdf_file.write(coord.write_card(size=size, is_double=is_double))

        if write_solids:
            for eid in sorted(eids_to_write):
                elem = model.elements[eid]
                bdf_file.write(elem.write_card(size=size))
            for pid, prop in model.properties.items():
                bdf_file.write(prop.write_card(size=size, is_double=is_double))
            for mid in sorted(mids_to_write):
                material = model.materials[mid]
                bdf_file.write(material.write_card(size=size, is_double=is_double))
            del eid, pid, mid

        if write_shells:
            eid_shell = _write_shells(bdf_file, model, eid_set, face_map,
                                      eid_shell, pid_shell, mid_shell, mids_to_write,
                                      size=size)
        bdf_file.write('ENDDATA\n')


def _write_shells(bdf_file, model: BDF,
                  eid_set: dict, face_map: dict,
                  eid_shell: int, pid_shell: int, mid_shell: int, mids_to_write,
                  size: int=8):
    """helper method for ``_write_skin_solid_faces``"""
    mids_to_write.sort()
    for imid, _mid in enumerate(mids_to_write):
        card = ['PSHELL', pid_shell + imid, mid_shell + imid, 0.1]
        bdf_file.write(_print_card(card, size=size))

        card = ['MAT1', mid_shell + imid, 3.e7, None, 0.3]
        bdf_file.write(_print_card(card, size=size))

    for face, eids in eid_set.items():
        face_raw = face_map[face]
        nface = len(face_raw)

        elem = model.elements[eids[0]]
        pid = elem.Pid()
        prop = model.properties[pid]
        mid = _get_solid_prop_mid(prop)
        if mid is None:
            continue
        imid = mids_to_write.index(mid)

        if nface == 3:
            card = ['CTRIA3', eid_shell, pid_shell + imid] + list(face_raw)
        elif nface == 4:
            card = ['CQUAD4', eid_shell, pid_shell + imid] + list(face_raw)
        elif nface == 6:
            card = ['CTRIA6', eid_shell, pid_shell + imid] + list(face_raw)
        elif nface == 8:
            card = ['CQUAD8', eid_shell, pid_shell + imid] + list(face_raw)
        else:
            raise NotImplementedError('face=%s len(face)=%s' % (face, nface))
        bdf_file.write(_print_card(card, size=size))
        eid_shell += 1

    return eid_shell
