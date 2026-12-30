"""
Vectorized solid element skinning utilities.

defines:
 - get_solid_skin_faces(model, element_ids=None)
 - get_solid_skin_faces_arrays(model, element_ids=None)
 - write_skin_solid_faces(model, skin_filename,
                          write_solids=False, write_shells=True,
                          size=8, is_double=False, encoding=None,
                          punch=False, log=None)
 - skin_solid_elements(model, skin_filename=None,
                       write_solids=False, write_shells=True,
                       size=8, is_double=False, encoding=None,
                       punch=False, log=None)

"""
from __future__ import annotations
from pathlib import PurePath
from typing import Optional, TYPE_CHECKING

import numpy as np

from pyNastran.bdfv.bdf import BDF, read_bdf
from pyNastran.bdfv.mesh_utils.free_faces import (
    get_solid_skin_faces,
    get_solid_skin_faces_arrays,
    write_skin_solid_faces,
    _get_solid_eid_to_mid_lookup,
    _max_id_across_cards,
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
) -> BDF:
    """Create a vectorized BDF model containing the skinned exterior faces of solid elements.

    Optionally writes the resulting skin model to ``skin_filename``.

    Parameters
    ----------
    model : BDF | PathLike
        the vectorized BDF model (or path to a BDF file)
    skin_filename : PathLike | None; default=None
        if provided, writes the skinned BDF to this path
    write_solids : bool; default=False
        include solid elements that have skinned faces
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

    Returns
    -------
    skin_model : BDF
        the set-up vectorized BDF model containing the skin mesh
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
    skin_by_nnode = get_solid_skin_faces_arrays(model)
    if not skin_by_nnode:
        skin_model.setup(run_geom_check=False)
        return skin_model

    solid_eids_sorted, solid_mids_sorted = _get_solid_eid_to_mid_lookup(model)

    eids_list = [se for se, _sf in skin_by_nnode.values()]
    nids_list = [sf.ravel() for _se, sf in skin_by_nnode.values()]
    eids_to_write = np.unique(np.concatenate(eids_list))

    if write_solids:
        for attr_name in ('ctetra', 'cpenta', 'cpyram', 'chexa'):
            card = getattr(model, attr_name, None)
            if card is None or card.n == 0:
                continue
            mask = np.isin(card.element_id, eids_to_write)
            if np.any(mask):
                nids_list.append(card.nodes[mask].ravel())

    nids_all = np.unique(np.concatenate(nids_list))
    nids_to_write = nids_all[nids_all > 0]

    idx_eids = np.searchsorted(solid_eids_sorted, eids_to_write)
    used_mids = solid_mids_sorted[idx_eids]
    mids_to_write = np.unique(used_mids[used_mids > 0])

    # Copy nodes in-place so skin_model._cards_to_setup stays consistent
    if len(nids_to_write) > 0 and model.grid.n > 0:
        igrid = np.flatnonzero(np.isin(model.grid.node_id, nids_to_write))
        if len(igrid) > 0:
            model.grid.__apply_slice__(skin_model.grid, igrid)

    # Copy coordinate systems in-place
    if model.coord.n > 0:
        model.coord.__apply_slice__(skin_model.coord, np.arange(model.coord.n))

    material_cards = model.structural_material_cards + model.thermal_material_cards
    eid_shell = _max_id_across_cards(model.element_cards, 'element_id') + 1
    pid_shell = _max_id_across_cards(model.property_cards, 'property_id') + 1
    mid_shell = _max_id_across_cards(material_cards, 'material_id') + 1

    if write_solids:
        for attr_name in ('ctetra', 'cpenta', 'cpyram', 'chexa'):
            card = getattr(model, attr_name, None)
            if card is None or card.n == 0:
                continue
            mask = np.isin(card.element_id, eids_to_write)
            if np.any(mask):
                target = getattr(skin_model, attr_name)
                card.__apply_slice__(target, np.flatnonzero(mask))

        for prop_card in model.property_cards:
            if prop_card.n > 0:
                target = getattr(skin_model, prop_card.type.lower(), None)
                if target is not None:
                    prop_card.__apply_slice__(target, np.arange(prop_card.n))

        if len(mids_to_write) > 0:
            for mat_card in material_cards:
                if mat_card.n == 0:
                    continue
                mask = np.isin(mat_card.material_id, mids_to_write)
                if np.any(mask):
                    target = getattr(skin_model, mat_card.type.lower(), None)
                    if target is not None:
                        mat_card.__apply_slice__(target, np.flatnonzero(mask))

    if write_shells:
        # If no solid materials were found (e.g. model had no PSOLID), fall back to a single default PSHELL/MAT1
        if len(mids_to_write) == 0:
            skin_model.add_pshell(pid_shell, mid_shell, t=0.1)
            skin_model.add_mat1(mid_shell, 3.0e7, None, 0.3)
        else:
            for imid, _mid in enumerate(mids_to_write.tolist()):
                skin_model.add_pshell(pid_shell + imid, mid_shell + imid, t=0.1)
                skin_model.add_mat1(mid_shell + imid, 3.0e7, None, 0.3)

        add_methods = {
            3: skin_model.add_ctria3,
            4: skin_model.add_cquad4,
            6: skin_model.add_ctria6,
            8: skin_model.add_cquad8,
        }
        for k in (3, 4, 6, 8):
            if k not in skin_by_nnode:
                continue
            add_fn = add_methods[k]
            skin_eids, skin_faces = skin_by_nnode[k]
            if len(mids_to_write) == 0:
                pids = np.full(len(skin_eids), pid_shell, dtype=model.idtype)
                valid_faces = skin_faces
            else:
                eidx = np.searchsorted(solid_eids_sorted, skin_eids)
                face_mids = solid_mids_sorted[eidx]
                valid_mid = face_mids > 0
                if not np.any(valid_mid):
                    continue
                valid_faces = skin_faces[valid_mid]
                imids = np.searchsorted(mids_to_write, face_mids[valid_mid])
                pids = pid_shell + imids

            for pid, face in zip(pids.tolist(), valid_faces.tolist()):
                nids = [None if nid == 0 else nid for nid in face]
                add_fn(eid_shell, pid, nids)
                eid_shell += 1

    skin_model.setup(run_geom_check=False)
    return skin_model


__all__ = [
    'get_solid_skin_faces',
    'get_solid_skin_faces_arrays',
    'write_skin_solid_faces',
    'skin_solid_elements',
]
