"""Example: Read, inspect, edit, and write a Nastran BDF model."""
from pathlib import Path
import tempfile

import pyNastran
from pyNastran.bdf.bdf import read_bdf

MODELS_DIR = Path(pyNastran.__file__).resolve().parent.parent / 'models'


def main() -> None:
    bdf_filename = MODELS_DIR / 'solid_bending' / 'solid_bending.bdf'

    # Read and cross-reference the BDF model
    model = read_bdf(bdf_filename, xref=True, debug=False)

    assert len(model.nodes) == 72
    assert len(model.elements) == 186
    assert len(model.materials) == 1

    # Inspect a node and an element
    node1 = model.nodes[1]
    xyz = node1.get_position()
    assert xyz.shape == (3,)

    elem1 = model.elements[1]
    assert elem1.type == 'CTETRA'
    assert elem1.Volume() > 0.0

    # Edit the Young's modulus on MAT1 card 1
    mat = model.materials[1]
    original_e = mat.e
    mat.e = original_e * 1.10

    # Write the modified model to a temporary BDF file and verify
    with tempfile.TemporaryDirectory() as tmpdir:
        out_bdf = Path(tmpdir) / 'solid_bending_modified.bdf'
        model.write_bdf(out_bdf, size=16)

        model_check = read_bdf(out_bdf, xref=False, debug=False)
        assert abs(model_check.materials[1].e - original_e * 1.10) < 1e-6


if __name__ == '__main__':
    main()
