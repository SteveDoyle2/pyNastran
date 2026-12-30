"""Example: Map CFD surface Cp onto a Nastran shell model using pressure_map."""
from pathlib import Path
import tempfile

import numpy as np
from cpylog import SimpleLogger

from pyNastran.bdf.bdf import BDF, read_bdf
from pyNastran.converters.cart3d.cart3d import Cart3D
from pyNastran.tools.pressure_map.pressure_map import pressure_map


def _build_plate_models(log: SimpleLogger) -> tuple[Cart3D, BDF]:
    """Create a matching 1x1 m Cart3D surface mesh and 1x1 m Nastran shell."""
    # Structural model: single 1x1 CQUAD4 panel on z=0
    bdf = BDF(log=log)
    bdf.add_grid(1, [0.0, 0.0, 0.0])
    bdf.add_grid(2, [1.0, 0.0, 0.0])
    bdf.add_grid(3, [1.0, 1.0, 0.0])
    bdf.add_grid(4, [0.0, 1.0, 0.0])
    bdf.add_mat1(1, 70e9, None, 0.33, rho=2700.0)
    bdf.add_pshell(1, mid1=1, t=0.01)
    bdf.add_cquad4(10, 1, [1, 2, 3, 4])
    bdf.cross_reference()

    # Aero surface mesh: two triangles covering the same 1x1 panel with Cp=0.5
    aero = Cart3D(log=log)
    aero.nodes = np.array([
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ], dtype=np.float64)
    aero.elements = np.array([
        [0, 1, 2],
        [0, 2, 3],
    ], dtype=np.int32)
    aero.regions = np.array([1, 1], dtype=np.int32)
    aero.loads['Cp'] = np.array([0.5, 0.5], dtype=np.float64)
    return aero, bdf


def main() -> None:
    log = SimpleLogger(level='warning')
    aero_model, bdf_model = _build_plate_models(log)

    qinf = 1000.0  # Pa (structure pressure units)

    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)
        bdf_filename = tmp / 'plate.bdf'
        bdf_model.write_bdf(bdf_filename)

        out_bdf = tmp / 'mapped_pressure.bdf'
        pressure_map(
            aero_model,
            bdf_filename,
            eid_load_id=-1,
            aero_format='cart3d',
            map_type='pressure',
            method='full_model',
            xyz_units_in='m',
            xyz_units_out='m',
            pressure_units='Pa',
            pressure_sid=1,
            pressure_filename=out_bdf,
            aero_xyz_scale=1.0,
            qinf=qinf,
            sref=1.0,
            cref=1.0,
            bref=1.0,
            log=log,
        )

        # Verify the generated PLOAD2 card: p = qinf * Cp = 500 Pa
        loads_bdf = read_bdf(out_bdf, punch=True, xref=False, log=log)
        assert 1 in loads_bdf.loads
        pload2 = loads_bdf.loads[1][0]
        assert pload2.type == 'PLOAD2'
        assert np.isclose(pload2.pressure, qinf * 0.5)


if __name__ == '__main__':
    main()
