"""Tests for pyNastran.bdfv.mesh_utils.forces_moments against pyNastran.bdf.mesh_utils."""
import unittest
from io import StringIO

import numpy as np

from pyNastran.bdf.bdf import read_bdf as read_bdf_std
from pyNastran.bdf.mesh_utils.loads import sum_forces_moments as sum_forces_moments_std
from pyNastran.bdfv.bdf import BDF
from pyNastran.bdfv.mesh_utils.forces_moments import (
    get_temperatures_array,
    get_pressure_array,
    sum_forces_moments,
    get_forces_moments_array,
)


LOAD_DECK = """\
SOL 101
CEND
BEGIN BULK
GRID,1,,0.,0.,0.
GRID,2,,2.,0.,0.
GRID,3,,2.,3.,0.
GRID,4,,0.,3.,0.
CORD2R,10,0,0.,0.,0.,0.,0.,1.
,0.,1.,0.
MAT1,1,1.0e7,,0.3,0.1
PSHELL,1,1,0.5
CQUAD4,100,1,1,2,3,4
FORCE,1,2,0,10.,0.,0.,-1.
FORCE,1,3,10,20.,1.,0.,0.
MOMENT,2,4,0,5.,0.,1.,0.
PLOAD2,3,4.0,100
PLOAD4,4,100,2.0,4.0,6.0,8.0
GRAV,5,0,10.0,0.,0.,-1.
LOAD,99,2.0,1.0,1,0.5,2,1.5,3
,0.25,4,1.0,5
TEMPD,50,70.0
TEMP,50,4,140.0
TEMP,50,2,120.0
ENDDATA
"""


class TestVectorForcesMoments(unittest.TestCase):
    """Tests vectorized force, moment, pressure, and temperature utilities."""

    def test_get_temperatures_array_unsorted(self):
        model = BDF(debug=None)
        model.read_bdf(StringIO(LOAD_DECK))
        temps = get_temperatures_array(model, 50, fdtype='float64')
        # GRIDs 1, 2, 3, 4 -> [70, 120, 70, 140]
        assert np.allclose(temps, [70., 120., 70., 140.], atol=1e-12), temps

    def test_get_pressure_array(self):
        model = BDF(debug=None)
        model.read_bdf(StringIO(LOAD_DECK))
        # LOAD 99: 2.0 * (1.5 * PLOAD2(4.0) + 0.25 * PLOAD4(mean(2,4,6,8)=5.0))
        #        = 2.0 * (6.0 + 1.25) = 14.5
        p = get_pressure_array(model, 99, np.array([100, 999]))
        assert np.allclose(p, [14.5, 0.0], rtol=1e-12), p

    def test_sum_forces_moments_matches_std(self):
        model_v = BDF(debug=None)
        model_v.read_bdf(StringIO(LOAD_DECK))
        model_s = read_bdf_std(StringIO(LOAD_DECK), debug=None)

        for p0 in (np.array([0., 0., 0.]), np.array([1., -2., 3.]), 3):
            for include_grav in (False, True):
                f_v, m_v = sum_forces_moments(model_v, p0, 99, include_grav=include_grav)
                f_s, m_s = sum_forces_moments_std(model_s, p0, 99, include_grav=include_grav)
                assert np.allclose(f_v, f_s, rtol=1e-12, atol=1e-12), (p0, include_grav, f_v, f_s)
                assert np.allclose(m_v, m_s, rtol=1e-12, atol=1e-12), (p0, include_grav, m_v, m_s)

    def test_get_forces_moments_array(self):
        model = BDF(debug=None)
        model.read_bdf(StringIO(LOAD_DECK))
        forces, moments, spcd = get_forces_moments_array(model, 99)
        f_tot, m_tot = sum_forces_moments(model, [0., 0., 0.], 99, include_grav=False)

        assert forces.shape == (4, 3)
        assert moments.shape == (4, 3)
        assert spcd.shape == (4, 3)
        assert np.allclose(forces.sum(axis=0), f_tot, rtol=1e-12, atol=1e-12)
        xyz = model.grid.xyz_cid0()
        m_from_nodes = moments.sum(axis=0) + np.cross(xyz, forces).sum(axis=0)
        assert np.allclose(m_from_nodes, m_tot, rtol=1e-12, atol=1e-12)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
