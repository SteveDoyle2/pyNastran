"""Example: Read and query a model with the vectorized BDF (pyNastran.bdfv)."""
from pathlib import Path

import numpy as np
import pyNastran
from pyNastran.bdfv.bdf import BDF as BDFv
from pyNastran.bdfv.to_bdf import bdfv_to_bdf

MODELS_DIR = Path(pyNastran.__file__).resolve().parent.parent / 'models'


def main() -> None:
    bdf_filename = MODELS_DIR / 'solid_bending' / 'solid_bending.bdf'

    # Read with the vectorized BDF
    model = BDFv(debug=False)
    model.read_bdf(bdf_filename)

    # Vectorized node arrays
    nids = model.grid.node_id
    xyz_cid0 = model.grid.xyz_cid0()
    assert len(nids) == 72
    assert xyz_cid0.shape == (72, 3)

    # Vectorized element arrays (volume and mass per element)
    volumes = model.ctetra.volume()
    masses = model.ctetra.mass()
    assert len(volumes) == 186
    assert np.all(volumes > 0.0)
    assert masses.sum() > 0.0

    # Convert back to standard object-oriented BDF if needed
    bdf_model = bdfv_to_bdf(model)
    assert len(bdf_model.nodes) == len(nids)
    assert len(bdf_model.elements) == len(volumes)


if __name__ == '__main__':
    main()
