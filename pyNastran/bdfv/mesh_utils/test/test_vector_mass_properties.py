"""
Tests bdf_vectorized3 mass properties: CBAR/CBEAM offsets (WA/WB) and the
inertia of a symmetric (AEROS SYMXZ) model.
"""
import unittest
from io import StringIO

import numpy as np

from pyNastran.bdf.bdf import read_bdf as read_bdf_std
from pyNastran.bdf.mesh_utils.mass_properties import mass_properties as mass_properties_std
from pyNastran.bdfv.bdf import BDF
from pyNastran.bdfv.mesh_utils.mass_properties import mass_properties

# rho*A = 0.1*2.0 = 0.2 mass/length
#  CBAR 1: offsets normal to the axis   -> L=10, cg=(5, 0, -9), m=2.0
#  CBAR 2: offsets along the axis       -> L=8,  cg=(5, 10, 0), m=1.6
#  CBEAM 3: offset at end A along axis  -> L=8,  cg=(6, 20, 0), m=1.6
#  CBAR 4: no offsets (bad x vector is never used for the mass)
OFFSET_DECK = """\
SOL 101
CEND
BEGIN BULK
GRID,1,,0.,0.,0.
GRID,2,,10.,0.,0.
GRID,3,,0.,10.,0.
GRID,4,,10.,10.,0.
GRID,5,,0.,20.,0.
GRID,6,,10.,20.,0.
GRID,7,,0.,30.,0.
GRID,8,,10.,30.,0.
MAT1,1,3.0e7,,0.3,0.1
PBAR,10,1,2.0,1.0,1.0,1.0
PBEAM,20,1,2.0,1.0,1.0,0.,1.0
CBAR,1,10,1,2,0.,1.,0.
,,,0.,0.,-9.,0.,0.,-9.
CBAR,2,10,3,4,0.,1.,0.
,,,1.,0.,0.,-1.,0.,0.
CBEAM,3,20,5,6,0.,1.,0.
,,,2.,0.,0.,0.,0.,0.
CBAR,4,10,7,8,0.,1.,0.
ENDDATA
"""
EXPECTED = {  # eid: (mass, cg)
    1: (2.0, [5., 0., -9.]),
    2: (1.6, [5., 10., 0.]),
    3: (1.6, [6., 20., 0.]),
    4: (2.0, [5., 30., 0.]),
}


class TestMassProperties(unittest.TestCase):
    """tests vectorized mass properties against hand values and the standard reader"""

    def test_bar_beam_offsets(self):
        """
        Mass and center of mass of CBAR/CBEAM elements with WA/WB offsets
        (normal to and along the axis) are between the offset ends, as in
        Nastran and the standard reader.

        Tolerances: atol=1e-12 vs the hand values (exact arithmetic);
        rtol=1e-12 vs the standard reader totals.
        """
        model = BDF(debug=None)
        model.read_bdf(StringIO(OFFSET_DECK))
        eids, mass, cg, unused_inertia = mass_properties(model)
        for eid, (mass_expected, cg_expected) in EXPECTED.items():
            i = np.where(eids == eid)[0][0]
            assert np.isclose(mass[i], mass_expected, atol=1e-12), f'eid={eid} mass={mass[i]}'
            assert np.allclose(cg[i], cg_expected, atol=1e-12), f'eid={eid} cg={cg[i]}'

        assert np.allclose(model.cbar.offset_length(), [10., 8., 10.], atol=1e-12)
        assert np.allclose(model.cbeam.offset_length(), [8.], atol=1e-12)

        mass_total, cg_total, inertia_total = model.inertia_sum()
        std = read_bdf_std(StringIO(OFFSET_DECK), debug=None)
        mass2, cg2, inertia2 = mass_properties_std(std)
        assert np.isclose(mass_total, mass2, rtol=1e-12), (mass_total, mass2)
        assert np.allclose(cg_total, cg2, rtol=1e-12), (cg_total, cg2)
        assert np.allclose(inertia_total, inertia2, rtol=1e-12), (inertia_total, inertia2)

    def test_symmetric_inertia(self):
        """
        Inertia of a half model with AEROS SYMXZ=1: the model is mirrored
        about y=0, so the cg is on y=0 and the inertia about the cg must equal
        the inertia of the explicitly mirrored point masses.  The inertia
        about the cg was all zeros (each element was its own reference).

        Tolerances: rtol=1e-12 (same arithmetic, different order).
        """
        deck = OFFSET_DECK.replace('ENDDATA', 'AEROS,0,0,1.,10.,20.,1\nENDDATA')
        model = BDF(debug=None)
        model.read_bdf(StringIO(deck))

        # brute force: mirror the half model's point masses
        unused_eids, m, com, unused_inertia = mass_properties(model, sym_axis='no')
        masses = np.hstack([m, m])
        xyz = np.vstack([com, com * [1., -1., 1.]])
        cg_expected = (masses[:, np.newaxis] * xyz).sum(axis=0) / masses.sum()
        d = xyz - cg_expected
        inertia_expected = np.array([
            (masses * (d[:, 1]**2 + d[:, 2]**2)).sum(),
            (masses * (d[:, 0]**2 + d[:, 2]**2)).sum(),
            (masses * (d[:, 0]**2 + d[:, 1]**2)).sum(),
            (masses * d[:, 0] * d[:, 1]).sum(),
            (masses * d[:, 0] * d[:, 2]).sum(),
            (masses * d[:, 1] * d[:, 2]).sum(),
        ])

        mass_total, cg_total, inertia_total = model.inertia_sum()
        assert np.isclose(mass_total, masses.sum(), rtol=1e-12), mass_total
        assert np.allclose(cg_total, cg_expected, rtol=1e-12, atol=1e-12), cg_total
        assert np.allclose(inertia_total, inertia_expected, rtol=1e-12, atol=1e-9), (
            inertia_total, inertia_expected)
        assert inertia_total[0] > 0., inertia_total

    def test_conm2_rotated_cid_and_self_inertia(self):
        """CONM2 with rotated CID offset and full inertia tensor matches standard reader."""
        deck = """\
SOL 101
CEND
BEGIN BULK
GRID,1,,1.,2.,3.
CORD2R,10,0,0.,0.,0.,0.,0.,1.
,0.,1.,0.
CONM2,100,1,10,5.0,1.0,2.0,0.5
,10.,-2.,20.,3.,-4.,30.
ENDDATA
"""
        model_v = BDF(debug=None)
        model_v.read_bdf(StringIO(deck))
        mass_v, cg_v, inertia_v = model_v.inertia_sum()

        model_s = read_bdf_std(StringIO(deck), debug=None)
        mass_s, cg_s, inertia_s = mass_properties_std(model_s)

        assert np.isclose(mass_v, mass_s, rtol=1e-12), (mass_v, mass_s)
        assert np.allclose(cg_v, cg_s, rtol=1e-12, atol=1e-12), (cg_v, cg_s)
        assert np.allclose(inertia_v, inertia_s, rtol=1e-12, atol=1e-12), (inertia_v, inertia_s)

    def test_reference_point_grid_id_with_cd(self):
        """Integer GRID reference_point with rotated CD transforms inertia into CD frame."""
        deck = """\
SOL 101
CEND
BEGIN BULK
CORD2R,10,0,0.,0.,0.,0.,0.,1.
,0.,1.,0.
GRID,1,,0.,0.,0.,10
GRID,2,,3.,4.,0.
CONM2,100,2,0,2.0
ENDDATA
"""
        model_v = BDF(debug=None)
        model_v.read_bdf(StringIO(deck))
        _, m_v, _, I_v = mass_properties(model_v, reference_point=1, inertia_reference='ref')

        # In basic: mass=2 at (3,4,0) -> Ixx=2*16=32, Iyy=2*9=18, Izz=2*25=50, Ixy=2*12=24
        # CORD2R 10 has x_local = +y_basic, y_local = -x_basic, z_local = +z_basic:
        # In CD 10: (x', y', z') = (4, -3, 0) -> Ixx'=18, Iyy'=32, Izz'=50, Ixy'=-24
        expected = np.array([18., 32., 50., -24., 0., 0.])
        assert np.isclose(m_v.sum(), 2.0, atol=1e-12)
        assert np.allclose(I_v.sum(axis=0), expected, atol=1e-12), I_v.sum(axis=0)

    def test_symmetric_off_plane_reference_point(self):
        """sym_axis='xz' with inertia_reference='ref' off y=0 matches brute-force mirror."""
        deck = OFFSET_DECK.replace('ENDDATA', 'AEROS,0,0,1.,10.,20.,1\nENDDATA')
        model = BDF(debug=None)
        model.read_bdf(StringIO(deck))

        ref = np.array([1., 5., -2.])
        _, m, com, _ = mass_properties(model, sym_axis='no')
        masses = np.hstack([m, m])
        xyz = np.vstack([com, com * [1., -1., 1.]])
        d = xyz - ref
        inertia_expected = np.array([
            (masses * (d[:, 1]**2 + d[:, 2]**2)).sum(),
            (masses * (d[:, 0]**2 + d[:, 2]**2)).sum(),
            (masses * (d[:, 0]**2 + d[:, 1]**2)).sum(),
            (masses * d[:, 0] * d[:, 1]).sum(),
            (masses * d[:, 0] * d[:, 2]).sum(),
            (masses * d[:, 1] * d[:, 2]).sum(),
        ])

        _, m_sym, _, I_sym = mass_properties(
            model, reference_point=ref, inertia_reference='ref')
        assert np.isclose(m_sym.sum(), masses.sum(), rtol=1e-12)
        assert np.allclose(I_sym.sum(axis=0), inertia_expected, rtol=1e-12, atol=1e-9), (
            I_sym.sum(axis=0), inertia_expected)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
