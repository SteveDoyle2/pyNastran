"""Example: Parse Nastran SOL 145 flutter tables from an F06 file."""
from pathlib import Path

import pyNastran
from pyNastran.f06.parse_flutter import make_flutter_response

MODELS_DIR = Path(pyNastran.__file__).resolve().parent.parent / 'models'


def main() -> None:
    f06_filename = MODELS_DIR / 'aero' / '2_mode_flutter' / '0012_flutter.f06'

    flutters, _data = make_flutter_response(f06_filename)
    assert 1 in flutters

    resp = flutters[1]
    # resp.results has shape (nmodes, nvelocities, ncolumns)
    assert len(resp.modes) == 2
    assert resp.results.ndim == 3
    assert resp.results.shape[0] == len(resp.modes)
    assert resp.results.shape[1] > 0


if __name__ == '__main__':
    main()
