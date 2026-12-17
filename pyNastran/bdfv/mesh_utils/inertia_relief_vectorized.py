"""
Inertia relief on a ``pyNastran.bdfv`` model.

This is a thin adapter: it pulls the per-grid lumped 6x6 mass blocks out of
the basic-frame lumped mass matrix (``build_mgg_lumped``) and hands them to the
model-agnostic ``inertia_relief2.inertia_relief_6x6``.  All of the physics
lives in ``inertia_relief.py``, which has no ``pyNastran.bdf`` imports; a
different model type only needs to supply its own ``(ngrid,6,6)`` blocks.

Assumptions
-----------
- Same as ``inertia_relief2.inertia_relief``: rigid-body, quasi-static, free-free.
- Lumped mass (PARAM,COUPMASS,-1): structural element mass is split equally to
  its nodes, CONM2 offsets and inertias are rotated to basic.

Limitations
-----------
- GRIDs only; SPOINT/EPOINT mass and loads are ignored.
- Only the relief of given grid loads lives here.  Assembling the grid loads
  from a load set id (``get_grid_loads``, ``inertia_relief_from_model``,
  ``add_inertia_relief_cards``) needs the vectorized solver's load assembly,
  so it lives in ``pyNastran.dev.solverv.loads.inertia_relief_loads``.
- Mass coupling between grids (e.g. CMASS2 between two grids) is ignored and
  logged as a warning; see ``inertia_relief_6x6``.

"""

from __future__ import annotations
from typing import TYPE_CHECKING

import numpy as np
from scipy import sparse

from pyNastran.bdfv.mesh_utils.mass_matrix import build_mgg_lumped
from pyNastran.femutils.inertia_relief import get_mass_blocks, inertia_relief_6x6

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdfv.bdf import BDF


def inertia_relief_vectorized(
    model: BDF,
    force: np.ndarray,
    moment: np.ndarray,
    wtmass: float = 1.0,
    debug: bool = False,
    mbb: sparse.spmatrix | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Computes the d'Alembert inertia relief loads for a bdf_vectorized3 model.

    Parameters
    ----------
    model : pyNastran.bdfv.bdf.BDF
        the cross-referenced model
    force : (ngrid,3) float ndarray
        applied forces in the basic frame, ordered by ``model.grid.node_id``
    moment : (ngrid,3) float ndarray
        applied moments in the basic frame, ordered by ``model.grid.node_id``
    wtmass : float; default=1.0
        PARAM,WTMASS; ignored if ``mbb`` is given
    debug : bool; default=False
        passed to ``inertia_relief``
    mbb : (6*ngrid, 6*ngrid) sparse matrix; default=None
        the basic-frame lumped mass matrix (already scaled by wtmass);
        built with ``build_mgg_lumped`` if None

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
    grid_id = model.grid.node_id
    if mbb is None:
        mbb, grid_id, unused_total_mass = build_mgg_lumped(
            model=model, wtmass=wtmass, output_frame="basic"
        )
    assert np.array_equal(grid_id, model.grid.node_id), "grid order mismatch"
    ngrid = len(grid_id)
    assert force.shape == (ngrid, 3), (force.shape, ngrid)
    assert moment.shape == (ngrid, 3), (moment.shape, ngrid)

    mass_blocks, coupling_ratio = get_mass_blocks(mbb)
    if coupling_ratio > 1e-12:
        model.log.warning(
            f"inertia relief ignores mass coupling between grids "
            f"(off-block fraction={coupling_ratio:.3e})"
        )
    xyz = model.grid.xyz_cid0()
    dforce, dmoment = inertia_relief_6x6(mass_blocks, xyz, force, moment, debug=debug)
    return grid_id, dforce, dmoment
