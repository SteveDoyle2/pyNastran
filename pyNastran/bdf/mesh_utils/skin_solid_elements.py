"""
Solid element skinning utilities.

defines:
 - get_solid_skin_faces(model, element_ids=None)
 - write_skin_solid_faces(model, skin_filename,
                          write_solids=False, write_shells=True,
                          size=8, is_double=False, encoding=None,
                          punch=False, log=None)
 - skin_solid_elements(model, skin_filename=None,
                       write_solids=False, write_shells=True,
                       size=8, is_double=False, encoding=None,
                       punch=False, log=None, xref=True)

"""
from __future__ import annotations
from pathlib import PurePath
from typing import Optional, TYPE_CHECKING

from pyNastran.bdf.bdf import BDF, read_bdf
from pyNastran.bdf.mesh_utils.free_faces import (
    get_solid_skin_faces,
    write_skin_solid_faces,
    _write_skin_solid_faces,
    _get_solid_prop_mid,
)

if TYPE_CHECKING:  # pragma: no cover
    from cpylog import SimpleLogger
    from pyNastran.utils import PathLike


def skin_solid_elements(
    model: BDF | PathLike,
    skin_filename: Optional[PathLike] = None,
    write_solids: bool = False,
    write_shells: bool = True,
    size: int = 8,
    is_double: bool = False,
    encoding: Optional[str] = None,
    punch: bool = False,
    log: Optional[SimpleLogger] = None,
    xref: bool = True,
) -> BDF:
    """Create an in-memory BDF model containing the skinned exterior faces of solid elements.

    Supports both linear solids (``CTETRA4``, ``CPENTA6``, ``CPYRAM5``, ``CHEXA8``)
    and quadratic solids (``CTETRA10``, ``CPENTA15``, ``CPYRAM13``, ``CHEXA20``).
    Optionally writes the resulting skin model to ``skin_filename``.

    Parameters
    ----------
    model : BDF | PathLike
        the BDF model (or path to a BDF file)
    skin_filename : PathLike | None; default=None
        if provided, writes the skinned BDF to this path
    write_solids : bool; default=False
        include solid elements that have skinned faces (along with their
        properties and materials)
    write_shells : bool; default=True
        create ``CTRIA3``/``CQUAD4``/``CTRIA6``/``CQUAD8`` shell elements
        and corresponding ``PSHELL``/``MAT1`` cards on the exterior faces
    size : int; default=8
        BDF field width when writing ``skin_filename``
    is_double : bool; default=False
        double precision flag when writing ``skin_filename``
    encoding : str | None; default=None
        file encoding when writing ``skin_filename``
    punch : bool; default=False
        passed to ``read_bdf`` if ``model`` is a path
    log : SimpleLogger | None; default=None
        logger for the skin model (defaults to ``model.log``)
    xref : bool; default=True
        cross-reference the returned skin model

    Returns
    -------
    skin_model : BDF
        the BDF model containing the skin mesh
    """
    if isinstance(model, (str, PurePath)):
        model = read_bdf(model, punch=punch, log=log)

    if not write_solids and not write_shells:
        raise RuntimeError('write_solids=False write_shells=False')

    if skin_filename is not None:
        write_skin_solid_faces(
            model,
            skin_filename,
            write_solids=write_solids,
            write_shells=write_shells,
            size=size,
            is_double=is_double,
            encoding=encoding,
            punch=punch,
            log=log,
        )

    skin_model = BDF(log=log if log is not None else model.log)
    eid_set, face_map = get_solid_skin_faces(model)
    if len(eid_set) == 0:
        return skin_model

    eid_set_to_write: set[int] = set()
    nid_set_to_write: set[int] = set()
    pid_set_to_write: set[int] = set()
    mid_set_to_write: set[int] = set()
    solid_mids_all: set[int] = set()

    for face, eids in eid_set.items():
        eid_set_to_write.update(eids)
        nid_set_to_write.update(nid for nid in face_map[face] if nid is not None)

    for eid in eid_set_to_write:
        elem = model.elements[eid]
        if write_solids:
            nid_set_to_write.update(nid for nid in elem.node_ids if nid is not None)
        pid = elem.Pid()
        if pid in model.properties:
            pid_set_to_write.add(pid)
            prop = model.properties[pid]
            mid = _get_solid_prop_mid(prop)
            if mid is not None:
                mid_set_to_write.add(mid)
                solid_mids_all.add(mid)
            if write_solids and hasattr(prop, 'mids'):
                solid_mids_all.update(m for m in prop.mids if m is not None)

    # Copy non-zero coordinate systems (and any CORD1* reference nodes)
    for cid, coord in model.coords.items():
        if cid == 0:
            continue
        skin_model.add_card(coord.raw_fields(), coord.type)
        if coord.type.startswith('CORD1'):
            nid_set_to_write.update(nid for nid in coord.node_ids if nid is not None)

    # Copy GRID cards
    for nid in sorted(nid_set_to_write):
        node = model.nodes[nid]
        skin_model.add_grid(
            nid,
            node.xyz.copy(),
            cp=node.Cp(),
            cd=node.Cd(),
            ps=node.ps,
            seid=node.SEid(),
        )

    eid_shell = (max(model.elements) + 1) if model.elements else 1
    pid_shell = (max(model.properties) + 1) if model.properties else 1
    mid_shell = (max(model.materials) + 1) if model.materials else 1

    if write_solids:
        add_solid_map = {
            'CTETRA': skin_model.add_ctetra,
            'CPENTA': skin_model.add_cpenta,
            'CPYRAM': skin_model.add_cpyram,
            'CHEXA': skin_model.add_chexa,
        }
        for eid in sorted(eid_set_to_write):
            elem = model.elements[eid]
            add_solid_map[elem.type](eid, elem.Pid(), list(elem.node_ids))

        for pid in sorted(pid_set_to_write):
            prop = model.properties[pid]
            skin_model.add_card(prop.raw_fields(), prop.type)

        for mid in sorted(solid_mids_all):
            if mid in model.materials:
                mat = model.materials[mid]
                skin_model.add_card(mat.raw_fields(), mat.type)

    if write_shells:
        mids_sorted = sorted(mid_set_to_write)
        if len(mids_sorted) == 0:
            skin_model.add_pshell(pid_shell, mid_shell, t=0.1)
            skin_model.add_mat1(mid_shell, 3.0e7, None, 0.3)
        else:
            for imid, _mid in enumerate(mids_sorted):
                skin_model.add_pshell(pid_shell + imid, mid_shell + imid, t=0.1)
                skin_model.add_mat1(mid_shell + imid, 3.0e7, None, 0.3)

        add_shell_map = {
            3: skin_model.add_ctria3,
            4: skin_model.add_cquad4,
            6: skin_model.add_ctria6,
            8: skin_model.add_cquad8,
        }
        for face, eids in eid_set.items():
            face_raw = face_map[face]
            nface = len(face_raw)
            if nface not in add_shell_map:
                raise NotImplementedError(f'face={face} len(face)={nface}')

            if len(mids_sorted) == 0:
                pid_out = pid_shell
            else:
                elem = model.elements[eids[0]]
                prop = model.properties.get(elem.Pid())
                mid = _get_solid_prop_mid(prop)
                if mid is None:
                    continue
                imid = mids_sorted.index(mid)
                pid_out = pid_shell + imid

            add_shell_map[nface](eid_shell, pid_out, list(face_raw))
            eid_shell += 1

    if xref:
        skin_model.cross_reference()
    return skin_model


__all__ = [
    'get_solid_skin_faces',
    'write_skin_solid_faces',
    '_write_skin_solid_faces',
    'skin_solid_elements',
]
