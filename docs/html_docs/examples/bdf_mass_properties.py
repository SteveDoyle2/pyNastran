"""Example: Compute mass, center of gravity, and inertia for a BDF model."""
from pathlib import Path

import numpy as np
import pyNastran
from pyNastran.bdf.bdf import read_bdf
from pyNastran.bdf.mesh_utils.breakdowns import get_mass_breakdown
from pyNastran.bdf.mesh_utils.mass_properties import mass_properties

MODELS_DIR = Path(pyNastran.__file__).resolve().parent.parent / 'models'


def main() -> None:
    bdf_filename = MODELS_DIR / 'solid_bending' / 'solid_bending.bdf'
    model = read_bdf(bdf_filename, xref=True, debug=False)

    # Total mass, center of gravity, and inertia tensor [Ixx, Iyy, Izz, Ixy, Ixz, Iyz]
    mass, cg, inertia = mass_properties(model)
    assert mass > 0.0
    assert cg.shape == (3,)
    assert inertia.shape == (6,)

    # Mass breakdown by property ID
    pids_to_mass, _eid_type_to_mass, _mass_type_to_mass = get_mass_breakdown(model)
    assert np.isclose(sum(pids_to_mass.values()), mass)


if __name__ == '__main__':
    main()
