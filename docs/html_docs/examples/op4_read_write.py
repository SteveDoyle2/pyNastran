"""Example: Write and read dense and sparse matrices in Nastran OP4 format."""
from pathlib import Path
import tempfile

import numpy as np
from scipy.sparse import coo_matrix
from pyNastran.op2.result_objects.matrix import Matrix
from pyNastran.op4.op4 import read_op4, write_op4


def main() -> None:
    dense_data = np.array([
        [1.0, 2.0],
        [2.0, 5.0],
    ], dtype=np.float64)
    sparse_data = coo_matrix(np.diag([10.0, 20.0, 30.0]))

    matrices_out = {
        'KMAT': Matrix('KMAT', form=6, data=dense_data),
        'MMAT': Matrix('MMAT', form=1, data=sparse_data),
    }

    with tempfile.TemporaryDirectory() as tmpdir:
        op4_filename = Path(tmpdir) / 'example_matrices.op4'
        write_op4(op4_filename, matrices_out, precision='double', is_binary=True)

        matrices_in = read_op4(op4_filename)
        assert set(matrices_in.keys()) == {'KMAT', 'MMAT'}
        assert np.allclose(matrices_in['KMAT'].data, dense_data)
        assert np.allclose(matrices_in['MMAT'].data.toarray(), sparse_data.toarray())


if __name__ == '__main__':
    main()
