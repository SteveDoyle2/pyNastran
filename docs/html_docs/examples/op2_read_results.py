"""Example: Read Nastran OP2 results and extract displacement and stress arrays."""
from pathlib import Path

import numpy as np
import pyNastran
from pyNastran.op2.op2 import read_op2

MODELS_DIR = Path(pyNastran.__file__).resolve().parent.parent / 'models'


def main() -> None:
    op2_filename = MODELS_DIR / 'solid_bending' / 'solid_bending.op2'
    op2 = read_op2(op2_filename, debug=False)

    # Static displacement results for subcase 1
    assert 1 in op2.displacements
    disp = op2.displacements[1]
    # disp.data has shape (ntimes, nnodes, 6) -> [t1, t2, t3, r1, r2, r3]
    translations = disp.data[0, :, :3]
    mag = np.linalg.norm(translations, axis=1)
    assert mag.max() > 0.0

    # Solid element (CTETRA) stress results for subcase 1
    assert 1 in op2.op2_results.stress.ctetra_stress
    stress = op2.op2_results.stress.ctetra_stress[1]
    # Columns include [oxx, oyy, ozz, txy, tyz, txz, o1, o2, o3, ovm]
    ovm = stress.data[0, :, -1]
    assert np.isfinite(ovm).all()
    assert ovm.max() > 0.0


if __name__ == '__main__':
    main()
