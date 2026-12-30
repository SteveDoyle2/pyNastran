"""Example: Renumber, equivalence, and convert units on a BDF model."""
from pathlib import Path
import tempfile

import numpy as np
import pyNastran
from pyNastran.bdf.bdf import read_bdf
from pyNastran.bdf.mesh_utils.bdf_equivalence import bdf_equivalence_nodes
from pyNastran.bdf.mesh_utils.bdf_renumber import bdf_renumber
from pyNastran.bdf.mesh_utils.convert import convert

MODELS_DIR = Path(pyNastran.__file__).resolve().parent.parent / 'models'


def main() -> None:
    bdf_filename = MODELS_DIR / 'solid_bending' / 'solid_bending.bdf'

    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)

        # 1. Renumber nodes and elements starting from 1000
        renum_bdf = tmp / 'renumbered.bdf'
        _model_renum, mapper = bdf_renumber(
            bdf_filename,
            renum_bdf,
            starting_id_dict={'nid': 1000, 'eid': 1000},
            debug=False,
        )
        assert len(mapper['nodes']) == 72
        assert min(mapper['nodes'].values()) == 1000
        model_renum_check = read_bdf(renum_bdf, xref=False, debug=False)
        assert min(model_renum_check.nodes) == 1000
        assert min(model_renum_check.elements) == 1000

        # 2. Equivalence coincident nodes within a tolerance
        eq_bdf = tmp / 'equivalenced.bdf'
        model_eq = bdf_equivalence_nodes(
            bdf_filename, eq_bdf, tol=1e-4, debug=False,
        )
        assert len(model_eq.nodes) == 72

        # 3. Convert units (in, lbm, s -> mm, kg, s)
        model_mm = read_bdf(bdf_filename, xref=True, debug=False)
        x_in = model_mm.nodes[1].get_position().copy()
        convert(model_mm, units_to=['mm', 'kg', 's'], units=['in', 'lbm', 's'])
        x_mm = model_mm.nodes[1].get_position()
        assert np.allclose(x_mm, x_in * 25.4)


if __name__ == '__main__':
    main()
