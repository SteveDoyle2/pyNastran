"""
Inertia relief on a ``pyNastran.bdf.bdf.BDF`` model.

This mirrors ``pyNastran.bdfv.mesh_utils.inertia_relief_vectorized`` (and the
load-id wrappers in ``pyNastran.dev.solverv.loads.inertia_relief_loads``)
for the object-oriented BDF: it builds the per-grid lumped 6x6 mass blocks
(``loads.get_grid_mass_blocks``) and the per-grid applied loads, and hands them
to the model-agnostic ``pyNastran.femutils.inertia_relief.inertia_relief_6x6``.

Functions
---------
- ``inertia_relief_loads``: relief loads for given grid forces/moments
- ``get_grid_loads``: per-grid applied forces/moments for a load id
- ``inertia_relief_from_model``: the two above for a load id (accepts a filename)
- ``add_inertia_relief_cards``: balances a load id with one GRAV + one RFORCE

Assumptions
-----------
- Same as ``femutils.inertia_relief.inertia_relief``: rigid-body,
  quasi-static, free-free.
- Lumped mass (PARAM,COUPMASS,-1): structural element mass is split equally to
  its grids; a CONM2 adds its full 6x6 block (offset and rotary inertia).

Limitations
-----------
- GRIDs only; SPOINT/EPOINT mass and loads are ignored.
- Mass: CONM1 and CMASS1-4 are skipped with a warning, element offsets are
  ignored (see ``get_grid_mass_blocks``).  The vectorized version handles
  more mass types, so the two can differ on those models.
- Loads: FORCE/FORCE1/FORCE2, MOMENT/MOMENT1/MOMENT2, PLOAD, PLOAD2,
  PLOAD4 (SURF), GRAV, and RFORCE.
  TODO: PLOAD1 and PLOAD4 LINE are skipped with a warning.
  SPCD (enforced motion) is not a load and is ignored with a warning.
- Pressure loads are split equally to the face's corner grids using the mean
  pressure.  This gives the exact resultant force; the moment is exact for
  uniform pressure on triangles and parallelograms.  Mid-side grids
  (CTRIA6/CQUAD8/CTETRA10/...) get no load.
  TODO: consistent (shape function) pressure loads.

"""
from __future__ import annotations
from typing import TYPE_CHECKING

import numpy as np
try:
    from scipy import sparse
except ImportError:
    sparse = None

from pyNastran.bdf.bdf import read_bdf
from pyNastran.bdf.cards.loads.static_loads import update_pload4_vector
from pyNastran.bdf.mesh_utils.loads import (
    get_grid_mass_blocks, get_mass_load_grid,
    _get_area_normal, _get_pload4_area_centroid_normal_nface, _mean_pressure_on_pload4)
from pyNastran.bdf.utils import get_xyz_cid0_dict
from pyNastran.femutils.inertia_relief import (
    inertia_relief_6x6, inertia_relief_grav_rforce)

if TYPE_CHECKING:  # pragma: no cover
    from pathlib import PurePath
    from pyNastran.bdf.bdf import BDF


def get_mass_blocks_model(model: BDF,
                          wtmass: float | None = None,
                          ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Gets the lumped 6x6 mass block of every GRID (zero where there is no mass).

    Parameters
    ----------
    model : BDF
        the cross-referenced model
    wtmass : float; default=None
        PARAM,WTMASS; None uses ``model.wtmass``

    Returns
    -------
    grid_id : (ngrid,) int ndarray
        the sorted GRID ids defining the row order
    xyz : (ngrid,3) float ndarray
        the GRID locations in the basic frame
    mass_blocks : (ngrid,6,6) float ndarray
        the basic-frame mass blocks, scaled by wtmass

    """
    xyz_dict = get_xyz_cid0_dict(model)
    grid_id = np.array(sorted(model.nodes), dtype='int32')
    xyz = np.array([xyz_dict[nid] for nid in grid_id], dtype='float64').reshape(len(grid_id), 3)

    mass_nids, unused_xyz_mass, mass_blocks_mass = get_grid_mass_blocks(model, xyz_dict)
    mass_blocks = np.zeros((len(grid_id), 6, 6), dtype='float64')
    if len(mass_nids):
        imass = np.searchsorted(grid_id, mass_nids)
        assert np.array_equal(grid_id[imass], mass_nids), 'mass on a non-GRID'
        mass_blocks[imass] = mass_blocks_mass
    if wtmass is not None:
        # get_grid_mass_blocks scales by model.wtmass
        mass_blocks *= wtmass / model.wtmass
    return grid_id, xyz, mass_blocks


def inertia_relief_loads(model: BDF,
                         force: np.ndarray,
                         moment: np.ndarray,
                         wtmass: float | None = None,
                         debug: bool = False,
                         ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Computes the d'Alembert inertia relief loads for a BDF model.

    Parameters
    ----------
    model : BDF
        the cross-referenced model
    force : (ngrid,3) float ndarray
        applied forces in the basic frame, ordered by sorted GRID id
    moment : (ngrid,3) float ndarray
        applied moments in the basic frame, ordered by sorted GRID id
    wtmass : float; default=None
        PARAM,WTMASS; None uses ``model.wtmass``
    debug : bool; default=False
        passed to ``inertia_relief``

    Returns
    -------
    grid_id : (ngrid,) int ndarray
        the grid ids defining the row order
    dforce : (ngrid,3) float ndarray
        the inertial force increment, basic frame
    dmoment : (ngrid,3) float ndarray
        the inertial moment increment, basic frame

    The balanced loads are ``force + dforce`` and ``moment + dmoment``.

    """
    grid_id, xyz, mass_blocks = get_mass_blocks_model(model, wtmass=wtmass)
    ngrid = len(grid_id)
    assert force.shape == (ngrid, 3), (force.shape, ngrid)
    assert moment.shape == (ngrid, 3), (moment.shape, ngrid)
    dforce, dmoment = inertia_relief_6x6(mass_blocks, xyz, force, moment, debug=debug)
    return grid_id, dforce, dmoment


def get_grid_loads(model: BDF,
                   load_id: int,
                   wtmass: float | None = None,
                   ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Assembles the applied grid forces and moments for a static load set id.

    Parameters
    ----------
    model : BDF
        the cross-referenced model
    load_id : int
        the LOAD/FORCE/MOMENT/PLOAD4/GRAV/... set id (Case Control LOAD=...)
    wtmass : float; default=None
        PARAM,WTMASS for GRAV/RFORCE; None uses ``model.wtmass``

    Returns
    -------
    grid_id : (ngrid,) int ndarray
        the sorted GRID ids defining the row order
    force : (ngrid,3) float ndarray
        applied forces in the basic frame
    moment : (ngrid,3) float ndarray
        applied moments in the basic frame

    """
    assert load_id > 0, load_id
    log = model.log
    grid_id, xyz, mass_blocks = get_mass_blocks_model(model, wtmass=wtmass)
    xyz_dict = {nid: xyzi for nid, xyzi in zip(grid_id, xyz)}
    igrid = {nid: i for i, nid in enumerate(grid_id)}
    ngrid = len(grid_id)
    fm = np.zeros((ngrid, 6), dtype='float64')

    def add_split(nids: list[int], force: np.ndarray) -> None:
        """splits a force equally to the grids"""
        fi = force / len(nids)
        for nid in nids:
            fm[igrid[nid], :3] += fi

    loads, scale_factors = model.get_reduced_loads(load_id, skip_scale_factor0=True)[:2]
    skipped = set()
    for load, scale in zip(loads, scale_factors):
        load_type = load.type
        if load_type in {'FORCE', 'FORCE1', 'FORCE2'}:
            fm[igrid[load.node_id], :3] += load.to_global() * scale
        elif load_type == 'MOMENT':
            vector = load.mag * load.xyz
            if load.Cid() != 0:
                vector = load.cid_ref.transform_vector_to_global(vector)
            fm[igrid[load.node_id], 3:] += vector * scale
        elif load_type in {'MOMENT1', 'MOMENT2'}:
            fm[igrid[load.node_id], 3:] += load.mag * load.xyz * scale
        elif load_type == 'PLOAD':
            nids = load.node_ids
            n1, n2, n3 = xyz_dict[nids[0]], xyz_dict[nids[1]], xyz_dict[nids[2]]
            if len(nids) == 3:
                axb = np.cross(n1 - n2, n1 - n3)
            else:
                n4 = xyz_dict[nids[3]]
                axb = np.cross(n1 - n3, n2 - n4)
            area, normal = _get_area_normal(axb, nids, xyz_dict)
            add_split(nids, load.pressure * area * normal * scale)
        elif load_type == 'PLOAD2':
            for elem in load.eids_ref:
                if elem.type not in {'CTRIA3', 'CQUAD4', 'CSHEAR', 'CQUADR', 'CTRIAR'}:
                    skipped.add(f'PLOAD2-{elem.type}')
                    continue
                force = load.pressure * elem.Area() * elem.Normal() * scale
                add_split(elem.node_ids, force)
        elif load_type == 'PLOAD4':
            if load.surf_or_line != 'SURF':
                skipped.add(f'PLOAD4-{load.surf_or_line}')
                continue
            for elem in load.eids_ref:
                nids, area, unused_centroid, normal, nface = _get_pload4_area_centroid_normal_nface(
                    load_id, load, elem, xyz_dict)
                pressure = _mean_pressure_on_pload4(load.pressures[:nface], load, elem)
                load_dir = update_pload4_vector(load, normal, load.Cid())
                add_split(nids[:nface], pressure * area * load_dir * scale)
        elif load_type in {'GRAV', 'RFORCE'}:
            fm += get_mass_load_grid(load, scale, xyz_dict, xyz, mass_blocks)
        elif load_type == 'SPCD':
            log.warning(f'inertia relief ignores SPCD in load_id={load_id}')
        else:
            skipped.add(load_type)
    if skipped:
        log.warning(f'inertia relief skips {sorted(skipped)} in load_id={load_id}')
    return grid_id, fm[:, :3].copy(), fm[:, 3:].copy()


def inertia_relief_from_model(model: BDF | str | PurePath,
                              load_id: int,
                              wtmass: float | None = None,
                              debug: bool = False,
                              ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Inertia relieves a static load set on a BDF model.

    Parameters
    ----------
    model : BDF | str | PurePath
        the cross-referenced model or a bdf filename (read with xref=True)
    load_id : int
        the static load set id (e.g., Case Control LOAD=load_id)
    wtmass : float; default=None
        PARAM,WTMASS; None uses ``model.wtmass``
    debug : bool; default=False
        passed to ``inertia_relief``

    Returns
    -------
    grid_id : (ngrid,) int ndarray
        the sorted GRID ids defining the row order
    force : (ngrid,3) float ndarray
        the applied forces, basic frame
    moment : (ngrid,3) float ndarray
        the applied moments, basic frame
    dforce : (ngrid,3) float ndarray
        the inertial force increment, basic frame
    dmoment : (ngrid,3) float ndarray
        the inertial moment increment, basic frame

    The balanced loads are ``force + dforce`` and ``moment + dmoment``.

    """
    if not hasattr(model, 'nodes'):
        model = read_bdf(model, xref=True)
    grid_id, force, moment = get_grid_loads(model, load_id, wtmass=wtmass)
    unused_grid_id, dforce, dmoment = inertia_relief_loads(
        model, force, moment, wtmass=wtmass, debug=debug)
    return grid_id, force, moment, dforce, dmoment


def add_inertia_relief_cards(model: BDF,
                             load_id: int,
                             balanced_load_id: int,
                             grav_id: int,
                             rforce_id: int,
                             wtmass: float | None = None,
                             rforce_method: int = 1,
                             ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Balances a static load set with one GRAV, one RFORCE, and a LOAD card.

    Instead of writing a FORCE/MOMENT pair per grid, the rigid-body relief is
    expressed as a GRAV acceleration plus an RFORCE angular acceleration
    (A=0, about the basic origin), combined with the applied load::

        LOAD, balanced_load_id, 1.0, 1.0, load_id, 1.0, grav_id, 1.0, rforce_id

    A zero GRAV or RFORCE (e.g., a load with no net force) is omitted.
    The new cards are added to ``model`` and cross-referenced.

    Parameters
    ----------
    model : BDF
        the cross-referenced model
    load_id : int
        the applied static load set id
    balanced_load_id : int
        the new LOAD id (select with Case Control LOAD=balanced_load_id)
    grav_id : int
        the new GRAV id
    rforce_id : int
        the new RFORCE id
    wtmass : float; default=None
        PARAM,WTMASS; None uses ``model.wtmass``.  Nastran scales the mass for
        GRAV and RFORCE by WTMASS, so the accelerations are in true units.
    rforce_method : int; default=1
        the RFORCE METHOD field.  NX rejects METHOD=2 when any CONM2, shell,
        or beam has an offset (USER FATAL 6584); METHOD=1 is the QRG choice
        for lumped mass with offsets (RFORCE remark 7).

    Returns
    -------
    grav_accel : (3,) float ndarray
        the GRAV acceleration vector, basic frame
    alpha : (3,) float ndarray
        the RFORCE angular acceleration (rad/time^2), basic frame
    residual : (6,) float ndarray
        the unbalanced [force, moment] resultant about the origin (~0)

    Notes
    -----
    - See ``femutils.inertia_relief.inertia_relief_grav_rforce`` for how each
      card's load is modeled.
    - GRAV can't share a SID with FORCE/MOMENT cards (QRG GRAV remark 3),
      which is why the combination goes through a LOAD card.
    - Nastran does not allow a LOAD card to reference another LOAD card, so
      if ``load_id`` is a LOAD card, its components are copied into the new
      LOAD with their scale factors (``S * Si``).

    """
    grid_id, force, moment = get_grid_loads(model, load_id, wtmass=wtmass)
    unused_grid_id, xyz, mass_blocks = get_mass_blocks_model(model, wtmass=wtmass)
    ngrid = len(grid_id)
    mbb = sparse.bsr_array(
        (mass_blocks, np.arange(ngrid), np.arange(ngrid + 1)),
        shape=(6 * ngrid, 6 * ngrid)).tocsr()
    grav_accel, alpha, residual = inertia_relief_grav_rforce(
        mbb, xyz, force, moment, rforce_method=rforce_method)

    if load_id in model.load_combinations:
        # LOAD can't reference a LOAD; copy its components
        scale_factors = []
        load_ids = []
        for load in model.load_combinations[load_id]:
            scale_factors.extend([load.scale * sf for sf in load.scale_factors])
            load_ids.extend(load.get_load_ids())
    else:
        scale_factors = [1.0]
        load_ids = [load_id]

    new_cards = []
    accel_mag = np.linalg.norm(grav_accel)
    if accel_mag > 0.0:
        new_cards.append(model.add_grav(grav_id, accel_mag, grav_accel / accel_mag))
        load_ids.append(grav_id)
        scale_factors.append(1.0)
    alpha_mag = np.linalg.norm(alpha)
    if alpha_mag > 0.0:
        # RACC is in rev/time^2 and R is not normalized (QRG RFORCE remark 2)
        new_cards.append(model.add_rforce(
            rforce_id, 0, 0.0, alpha / alpha_mag, cid=0,
            method=rforce_method, racc=alpha_mag / (2 * np.pi)))
        load_ids.append(rforce_id)
        scale_factors.append(1.0)
    new_cards.append(model.add_load(balanced_load_id, 1.0, scale_factors, load_ids))
    for card in new_cards:
        card.cross_reference(model)
    return grav_accel, alpha, residual
