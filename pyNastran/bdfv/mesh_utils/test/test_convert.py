"""Tests for pyNastran.bdfv.mesh_utils.convert against pyNastran.bdf.mesh_utils.convert."""
import unittest
from io import StringIO

import numpy as np

from pyNastran.bdf.bdf import read_bdf as read_bdf_std
from pyNastran.bdf.mesh_utils.convert import convert as convert_std
from pyNastran.bdf.mesh_utils.mass_properties import mass_properties as mass_properties_std
from pyNastran.bdfv.bdf import BDF
from pyNastran.bdfv.mesh_utils.convert import convert, scale_by_terms


SAMPLE_DECK = """\
SOL 101
CEND
BEGIN BULK
GRID,1,,0.,0.,0.
GRID,2,,10.,0.,0.
GRID,3,,10.,5.,0.
GRID,4,,0.,5.,0.
MAT1,1,1.0e7,,0.3,0.1,1.2e-5,70.0
PSHELL,10,1,0.25,,,,,0.05
CQUAD4,1,10,1,2,3,4
PBAR,20,1,2.0,1.5,0.8,0.5,0.02
CBAR,2,20,1,2,0.,1.,0.
CONM2,3,3,0,5.0,1.0,2.0,0.5
,10.,0.,20.,0.,0.,30.
FORCE,100,2,0,50.,0.,0.,-1.
MOMENT,100,3,0,25.,1.,0.,0.
PLOAD2,100,15.0,1
GRAV,100,0,386.088,0.,0.,-1.
PARAM,WTMASS,0.00259
ENDDATA
"""


class TestVectorConvert(unittest.TestCase):
    """Tests vectorized unit conversion against standard pyNastran convert."""

    def _compare_conversion(self, units_from: list[str], units_to: list[str]) -> None:
        model_v = BDF(debug=None)
        model_v.read_bdf(StringIO(SAMPLE_DECK))
        convert(model_v, units_to=units_to, units=units_from)

        model_s = read_bdf_std(StringIO(SAMPLE_DECK), debug=None)
        convert_std(model_s, units_to=units_to, units=units_from)

        # GRID coordinates
        for nid in model_v.grid.node_id:
            i = np.where(model_v.grid.node_id == nid)[0][0]
            assert np.allclose(model_v.grid.xyz[i], model_s.nodes[nid].xyz, rtol=1e-12)

        # MAT1 (E, G, rho, alpha, tref)
        mat_s = model_s.materials[1]
        assert np.isclose(model_v.mat1.E[0], mat_s.e, rtol=1e-12)
        assert np.isclose(model_v.mat1.rho[0], mat_s.rho, rtol=1e-12)
        assert np.isclose(model_v.mat1.alpha[0], mat_s.a, rtol=1e-12)
        assert np.isclose(model_v.mat1.tref[0], mat_s.tref, rtol=1e-12)

        # PSHELL (t, nsm)
        pshell_s = model_s.properties[10]
        assert np.isclose(model_v.pshell.t[0], pshell_s.t, rtol=1e-12)
        assert np.isclose(model_v.pshell.nsm[0], pshell_s.nsm, rtol=1e-12)

        # PBAR (A, I1, I2, J, nsm)
        pbar_s = model_s.properties[20]
        assert np.isclose(model_v.pbar.A[0], pbar_s.A, rtol=1e-12)
        assert np.isclose(model_v.pbar.i1[0], pbar_s.i1, rtol=1e-12)
        assert np.isclose(model_v.pbar.i2[0], pbar_s.i2, rtol=1e-12)
        assert np.isclose(model_v.pbar.j[0], pbar_s.j, rtol=1e-12)
        assert np.isclose(model_v.pbar.nsm[0], pbar_s.nsm, rtol=1e-12)

        # CONM2 (mass, X, I)
        conm2_s = model_s.masses[3]
        assert np.isclose(model_v.conm2.mass()[0], conm2_s.mass, rtol=1e-12)
        assert np.allclose(model_v.conm2.xyz_offset[0], conm2_s.X, rtol=1e-12)
        assert np.allclose(model_v.conm2.inertia[0], conm2_s.I, rtol=1e-12)

        # Loads (FORCE, MOMENT, PLOAD2, GRAV)
        force_s = [ld for ld in model_s.loads[100] if ld.type == 'FORCE'][0]
        moment_s = [ld for ld in model_s.loads[100] if ld.type == 'MOMENT'][0]
        pload2_s = [ld for ld in model_s.loads[100] if ld.type == 'PLOAD2'][0]
        assert np.isclose(model_v.force.mag[0], force_s.mag, rtol=1e-12)
        assert np.isclose(model_v.moment.mag[0], moment_s.mag, rtol=1e-12)
        assert np.isclose(model_v.pload2.pressure[0], pload2_s.pressure, rtol=1e-12)
        xyz_scale = model_v.grid.xyz[1, 0] / 10.0
        assert np.isclose(model_v.grav.scale[0], 386.088 * xyz_scale, rtol=1e-12)

        # PARAM,WTMASS
        assert np.isclose(model_v.wtmass, model_s.params['WTMASS'].values[0], rtol=1e-12)

        # Mass properties consistency
        mass_v, cg_v, inertia_v = model_v.inertia_sum()
        mass_s, cg_s, inertia_s = mass_properties_std(model_s)
        assert np.isclose(mass_v, mass_s, rtol=1e-12)
        assert np.allclose(cg_v, cg_s, rtol=1e-12)
        assert np.allclose(inertia_v, inertia_s, rtol=1e-12)

    def test_convert_in_lbm_to_m_kg(self):
        self._compare_conversion(['in', 'lbm', 's'], ['m', 'kg', 's'])

    def test_convert_in_slinch_to_mm_Mg(self):
        self._compare_conversion(['in', 'slinch', 's'], ['mm', 'Mg', 's'])

    def test_convert_m_kg_to_mm_Mg(self):
        self._compare_conversion(['m', 'kg', 's'], ['mm', 'Mg', 's'])

    def test_convert_uses_model_units_when_none(self):
        model_v = BDF(debug=None)
        model_v.read_bdf(StringIO(SAMPLE_DECK))
        model_v.units = ['m', 'kg', 's']
        convert(model_v, units_to=['mm', 'Mg', 's'])
        assert np.allclose(model_v.grid.xyz[1], [10000., 0., 0.], rtol=1e-12)
        assert np.isclose(model_v.mat1.E[0], 1.0e7 * 1e-6, rtol=1e-12)

    def test_scale_by_terms(self):
        model_v = BDF(debug=None)
        model_v.read_bdf(StringIO(SAMPLE_DECK))
        scale_by_terms(model_v, terms=['L', 'M', 'T'], scales=[2.0, 3.0, 1.0], debug=False)
        assert np.allclose(model_v.grid.xyz[1], [20., 0., 0.], rtol=1e-12)
        assert np.isclose(model_v.mat1.rho[0], 0.1 * 3.0 / 8.0, rtol=1e-12)
        assert np.isclose(model_v.force.mag[0], 50. * 6.0, rtol=1e-12)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
