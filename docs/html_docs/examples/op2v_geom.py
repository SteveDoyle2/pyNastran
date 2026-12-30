"""Example: Read OP2 results + vectorized geometry with pyNastran.op2v."""
from pathlib import Path

import pyNastran
from pyNastran.op2v.op2_geom import read_op2_geom

MODELS_DIR = Path(pyNastran.__file__).resolve().parent.parent / 'models'


def main() -> None:
    op2_filename = MODELS_DIR / 'solid_bending' / 'solid_bending.op2'
    model = read_op2_geom(op2_filename, debug=False)

    # Embedded geometry is stored in vectorized BDFv NumPy arrays
    assert len(model.grid.node_id) == 72
    assert model.grid.xyz_cid0().shape == (72, 3)
    assert len(model.ctetra.element_id) == 186

    # Results use the exact same OP2 interface as pyNastran.op2
    assert 1 in model.displacements
    assert 1 in model.op2_results.stress.ctetra_stress


if __name__ == '__main__':
    main()
