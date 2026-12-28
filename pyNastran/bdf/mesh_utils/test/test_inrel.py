import os
import tempfile
import unittest

import numpy as np
from cpylog import SimpleLogger

from pyNastran.bdf.bdf import BDF
from pyNastran.bdf.mesh_utils.inertia_loads import inertia_loads
from pyNastran.bdf.mesh_utils.inertia_relief import (
    add_inertia_relief_cards, get_grid_loads, inertia_relief_from_model)
from pyNastran.bdf.mesh_utils.loads import sum_forces_moments
from pyNastran.femutils.inertia_relief import inertia_relief
from pyNastran import IS_CI

# quiet on CI; show warnings when running locally
LOG_LEVEL = 'error' if IS_CI else 'warning'


def _moment_residual(
    xyz: np.ndarray,
    force_out: np.ndarray,
    moment_out: np.ndarray,
    mass: np.ndarray,) -> np.ndarray:
    """Moment equilibrium residual about the CG.

    sum(moment_out) + sum(r_cg × force_out) should be ~0 for a
    correctly balanced load set.
    """
    cg = (xyz * mass[:, np.newaxis]).sum(axis=0) / mass.sum()
    r = xyz - cg[np.newaxis, :]
    return moment_out.sum(axis=0) + np.cross(r, force_out).sum(axis=0)


class TestInrel(unittest.TestCase):
    def test_inertia_relief_from_bdf_model(self):
        """
        Inertia relief on a pyNastran.bdf.BDF model and a bdf filename.

        Tests (tolerances):
        - get_grid_loads resultant about the origin matches sum_forces_moments
          for FORCE (one in a rotated CID), MOMENT, PLOAD4 and PLOAD2 on a
          rectangular CQUAD4, GRAV, and a scaled LOAD (rtol=1e-10, atol=1e-10)
        - the relieved loads are in force and moment equilibrium (atol=1e-9)
        - a bdf filename gives the same arrays as the model (atol=1e-9; the
          written deck rounds to 8 characters, so this uses a loose rtol)
        - add_inertia_relief_cards: the balanced LOAD (GRAV + RFORCE + the
          expanded LOAD components) sums to zero with sum_forces_moments
          (atol=1e-8), as do its get_grid_loads per-grid loads (atol=1e-8),
          and it never references a LOAD
        """
        log = SimpleLogger(level=LOG_LEVEL)
        model = _build_inrel_bdf_model(log)
        xyz = np.array([model.nodes[nid].get_position() for nid in sorted(model.nodes)])
        p0 = np.zeros(3)
        for load_id in (1, 2, 3, 200, 100):
            grid_id, force, moment, dforce, dmoment = inertia_relief_from_model(model, load_id)
            assert np.array_equal(grid_id, sorted(model.nodes))
            f_expected, m_expected = sum_forces_moments(
                model, p0, load_id, include_grav=True)
            resultant = _resultant(xyz, force, moment)
            assert np.abs(resultant).max() > 0.0, load_id
            assert np.allclose(resultant[:3], f_expected, rtol=1e-10, atol=1e-10), (
                load_id, resultant[:3], f_expected)
            assert np.allclose(resultant[3:], m_expected, rtol=1e-10, atol=1e-10), (
                load_id, resultant[3:], m_expected)
            balanced = _resultant(xyz, force + dforce, moment + dmoment)
            assert np.allclose(balanced, 0.0, atol=1e-9), (load_id, balanced)

        # filename input
        with tempfile.TemporaryDirectory() as dirname:
            bdf_filename = os.path.join(dirname, 'tmp_inrel.bdf')
            model.write_bdf(bdf_filename)
            out_file = inertia_relief_from_model(bdf_filename, 100)
        out_model = inertia_relief_from_model(model, 100)
        assert np.array_equal(out_file[0], out_model[0])
        for array_file, array_model in zip(out_file[1:], out_model[1:]):
            assert np.allclose(array_file, array_model, rtol=1e-5, atol=1e-9), (
                array_file - array_model)

        # GRAV + RFORCE cards
        unused_g, unused_alpha, residual = add_inertia_relief_cards(model, 100, 1000, 1001, 1002)
        assert np.allclose(residual, 0.0, atol=1e-9), residual
        load_ids = model.load_combinations[1000][0].get_load_ids()
        assert not set(load_ids) & set(model.load_combinations), load_ids
        f_sum, m_sum = sum_forces_moments(model, p0, 1000, include_grav=True, include_rforce=True)
        assert np.allclose(f_sum, 0.0, atol=1e-8), f_sum
        assert np.allclose(m_sum, 0.0, atol=1e-8), m_sum
        unused_grid_id, force, moment = get_grid_loads(model, 1000)
        balanced = _resultant(xyz, force, moment)
        assert np.allclose(balanced, 0.0, atol=1e-8), balanced

    def test_inrel_bar_force_constant(self):
        nnode = 11
        mass_total = 11.0
        xyz, mass = get_bar(mass_total=mass_total, nnode=nnode)
        gx = 0.1
        gy = 0.0
        gz = 0.5
        fx_expected = -gx * mass[0]
        fy_expected = -gy * mass[0]
        fz_expected = -gz * mass[0]

        fx = gx * mass
        fy = gy * mass
        fz = gz * mass
        force = np.column_stack([fx, fy, fz])
        moment = force * 0.0
        inertia = np.zeros((nnode, 6), dtype="float64")
        dforce, dmoment = inertia_relief(mass, xyz, inertia, force, moment)
        force_out = force + dforce
        moment_out = moment + dmoment
        # print('df:\n', dforce)
        # print('dm:\n', dmoment)
        assert np.allclose(dforce[0, 0], fx_expected), (dforce[0, 0], fx_expected)
        assert np.allclose(dforce[0, 1], fy_expected), (dforce[0, 1], fy_expected)
        assert np.allclose(dforce[0, 2], fz_expected), (dforce[0, 2], fz_expected)

        assert np.allclose(dforce[:, 0].max(), fx_expected), (dforce[:, 0].max(), fx_expected)
        assert np.allclose(dforce[:, 1].max(), fy_expected), (dforce[:, 1].max(), fy_expected)
        assert np.allclose(dforce[:, 2].max(), fz_expected), (dforce[:, 2].max(), fz_expected)

        assert np.allclose(dforce[:, 0].min(), fx_expected), (dforce[:, 0].min(), fx_expected)
        assert np.allclose(dforce[:, 1].min(), fy_expected), (dforce[:, 1].min(), fy_expected)
        assert np.allclose(dforce[:, 2].min(), fz_expected), (dforce[:, 2].min(), fz_expected)

        assert np.allclose(force_out.sum(), 0.0)
        m_resid = _moment_residual(xyz, force_out, moment_out, mass)
        assert np.allclose(m_resid, 0.0), m_resid
        # print('force_out:\n', force_out)

    def test_inrel_bar_moment_constant(self):
        nnode = 5
        mass_total = 0.02
        xyz, mass = get_bar(mass_total=mass_total, nnode=nnode)

        moment = np.zeros((nnode, 3))
        moment[:, 1] = 10.0
        force = np.zeros((nnode, 3))
        inertia = np.zeros((nnode, 6), dtype="float64")
        dforce, dmoment = inertia_relief(mass, xyz, inertia, force, moment)
        force_out = force + dforce
        moment_out = moment + dmoment
        # assert np.allclose(dforce[0, 0], gx/2)
        # assert np.allclose(dforce[0, 1], gy/2)
        # assert np.allclose(dforce[0, 2], gz/2)
        #
        # assert np.allclose(dforce[0, :].max(), gx/2)
        # assert np.allclose(dforce[1, :].max(), gy/2)
        # assert np.allclose(dforce[2, :].max(), gz/2)

        # assert np.allclose(dforce[0, :].min(), gx/2)
        # assert np.allclose(dforce[1, :].min(), gy/2)
        # assert np.allclose(dforce[2, :].min(), gz/2)

        assert np.allclose(force_out.sum(), 0.0)
        m_resid = _moment_residual(xyz, force_out, moment_out, mass)
        assert np.allclose(m_resid, 0.0), m_resid
        # print('df:\n', dforce)
        # print('dm:\n', dmoment)
        # print('force_out:\n', force_out)
        # print('moment_out:\n', moment_out)

    def test_inrel_bar_force_linear(self):
        """inertia1 = [0, 6250, 6250, 0, 0, 0]"""
        nnode = 5
        mass_total = 5.0
        xyz, mass = get_bar(mass_total=mass_total, nnode=nnode)
        # mass[0] = 5.

        linspace = np.linspace(-0.5, 0.5, num=nnode)
        fx = 0.0 * linspace
        fy = 0.0 * mass
        fz = linspace
        # print(f'mass = {mass}; sum={mass.sum():g}')
        # print(f'fz = {fz}; sum={fz.sum():g}')
        force = np.column_stack([fx, fy, fz])
        nz_expected = fz.sum() / mass_total
        # print(f'nz_expected = {nz_expected:g}')
        moment = force * 0.0
        inertia = np.zeros((nnode, 6), dtype="float64")
        dforce, dmoment = inertia_relief(mass, xyz, inertia, force, moment)
        force_out = force + dforce
        moment_out = moment + dmoment
        # print('df:\n', dforce)
        # print('dm:\n', dmoment)
        assert np.allclose(force_out.sum(), 0.0)
        m_resid = _moment_residual(xyz, force_out, moment_out, mass)
        assert np.allclose(m_resid, 0.0), m_resid
        # print('force_out:\n', force_out)

    def test_inrel_bar_force_linear_rotated(self):
        """
        Same bar as test_inrel_bar_force_linear, but rotated onto v=[1,2,3]
        so the principal axes no longer coincide with the global axes.

        This is the case that exercises the principal-frame transform: the
        products of inertia are non-zero, so S is not the identity.

        inertia1 = [370.646, 4576.892, 7552.462, 0, 0, 0]
        inertia_rotated = [0, 6250, 6250, 0, 0, 0]

        Note the bar is collinear, so the principal inertia about the bar
        axis is 0 (eigh returns ~1e-12); the degenerate axis must be skipped
        by a relative tolerance rather than an exact != 0 test.
        """
        nnode = 5
        mass_total = 5.0
        xyz, mass = get_bar(mass_total=mass_total, nnode=nnode)
        # mass[0] = 5.

        r = xyz[:, 0].copy()
        v = [1.0, 2.0, 3.0]
        v /= np.linalg.norm(v)
        p0 = np.zeros(3)
        xyz = p0[np.newaxis, :] + (v[np.newaxis, :] * r[:, np.newaxis])
        # r2 = np.linalg.norm(xyz, axis=1)
        # print('r2',r2)

        # theta = np.radians(45.)
        # xyz[:, 0] = r * np.cos(theta)
        # xyz[:, 1] = r * np.sin(theta)

        linspace = np.linspace(-0.5, 0.5, num=nnode)
        fx = 0.0 * linspace
        fy = 0.0 * mass
        fz = linspace
        # print(f'mass = {mass}; sum={mass.sum():g}')
        # print(f'fz = {fz}; sum={fz.sum():g}')
        force = np.column_stack([fx, fy, fz])
        nz_expected = fz.sum() / mass_total
        # print(f'nz_expected = {nz_expected:g}')
        moment = force * 0.0
        inertia = np.zeros((nnode, 6), dtype="float64")
        dforce, dmoment = inertia_relief(mass, xyz, inertia, force, moment)
        force_out = force + dforce
        moment_out = moment + dmoment

        # the net force and moment must both vanish component-by-component,
        # not just in total (a plain .sum() can cancel across components)
        assert np.allclose(force_out.sum(axis=0), 0.0), force_out.sum(axis=0)
        m_resid = _moment_residual(xyz, force_out, moment_out, mass)
        assert np.allclose(m_resid, 0.0), m_resid

        # the applied load is self-equilibrating in force, so the linear
        # relief is zero and the whole balance is carried by alpha.  The
        # rotational relief is applied as tangential forces -m (alpha x d),
        # so dforce is non-zero, perpendicular to the bar, and sums to zero
        assert np.abs(dforce).max() > 0.0, dforce
        assert np.allclose(dforce.sum(axis=0), 0.0), dforce.sum(axis=0)
        assert np.allclose(dforce @ v, 0.0), dforce @ v

        # point masses with no self-inertia carry no nodal moment
        assert np.allclose(dmoment, 0.0), dmoment

    def test_inrel_matches_inertia_loads(self):
        """
        inertia_relief vs the forward problem in inertia_loads.

        The rigid-body (a, alpha) is solved independently with a 3x3 solve
        about the cg, then inertia_loads distributes it.  The relief from
        inertia_relief must be the same per-node load, i.e. the rotational
        relief is a force -m (alpha x d) plus a self-inertia moment -I0 alpha.

        Tolerance: atol=1e-10 on dforce/dmoment (loads are O(1)).
        """
        rng = np.random.default_rng(7)
        nnode = 8
        xyz = rng.normal(scale=5.0, size=(nnode, 3))
        mass = rng.uniform(0.5, 2.0, nnode)
        inertia = np.zeros((nnode, 6), dtype="float64")
        inertia[:, :3] = rng.uniform(1.0, 4.0, (nnode, 3))
        inertia[:, 3:] = rng.uniform(-0.5, 0.5, (nnode, 3))
        force = rng.normal(size=(nnode, 3))
        moment = rng.normal(size=(nnode, 3))
        dforce, dmoment = inertia_relief(mass, xyz, inertia, force, moment)

        # independent rigid-body solve about the cg
        cg = (mass[:, np.newaxis] * xyz).sum(axis=0) / mass.sum()
        d = xyz - cg
        tensor = np.zeros((3, 3))
        for massi, di, (ixx, iyy, izz, ixy, ixz, iyz) in zip(mass, d, inertia):
            tensor += massi * (di @ di * np.eye(3) - np.outer(di, di))
            tensor += np.array([[ixx, -ixy, -ixz], [-ixy, iyy, -iyz], [-ixz, -iyz, izz]])
        accel = force.sum(axis=0) / mass.sum()
        alpha = np.linalg.solve(tensor, moment.sum(axis=0) + np.cross(d, force).sum(axis=0))

        dforce_expected, dmoment_expected = inertia_loads(mass, xyz, inertia, accel, alpha, cg)
        assert np.allclose(dforce, dforce_expected, atol=1e-10), dforce - dforce_expected
        assert np.allclose(dmoment, dmoment_expected, atol=1e-10), dmoment - dmoment_expected

    def test_inrel_rotated_with_self_inertia(self):
        """
        Rotated 3-D mass cloud carrying non-zero per-node self-inertia,
        including products of inertia.

        The self-inertia is supplied in the global frame while alpha is solved
        in the principal frame, so each node's tensor must be rotated before
        being contracted with alpha. Applying the raw diagonal instead mixes
        frames and leaves a visible moment residual.
        """
        rng = np.random.default_rng(11)
        nnode = 6
        xyz = rng.normal(scale=5.0, size=(nnode, 3))
        mass = np.ones(nnode)

        inertia = np.zeros((nnode, 6), dtype="float64")
        inertia[:, :3] = rng.uniform(1.0, 4.0, (nnode, 3))  # Ixx, Iyy, Izz
        inertia[:, 3:] = rng.uniform(-1.0, 1.0, (nnode, 3))  # Ixy, Ixz, Iyz

        force = rng.normal(size=(nnode, 3))
        moment = rng.normal(size=(nnode, 3))
        dforce, dmoment = inertia_relief(mass, xyz, inertia, force, moment)
        force_out = force + dforce
        moment_out = moment + dmoment

        assert np.allclose(force_out.sum(axis=0), 0.0), force_out.sum(axis=0)
        m_resid = _moment_residual(xyz, force_out, moment_out, mass)
        assert np.allclose(m_resid, 0.0), m_resid

    def test_inrel_near_collinear_degenerate_axis(self):
        """
        A *nearly* collinear bar loaded by a moment about the bar axis.

        The principal inertia about the bar axis is zero in exact arithmetic,
        but eigh returns a tiny value of either sign (here ~-7e-13) rather
        than exactly 0. An exact ``inertia != 0`` guard admits that value and
        computes alpha = M/~0, producing an enormous bogus relief; the guard
        must instead be a tolerance relative to the largest principal inertia.

        This load case is not physically solvable: there is no inertia about
        the bar axis, so no angular acceleration can react the applied axial
        moment. The correct behavior is to warn, apply no relief about that
        axis, and leave the axial moment visibly unbalanced, rather than to
        manufacture a huge alpha that corrupts the other two axes as well.
        """
        nnode = 5
        v = np.array([1.0, 2.0, 3.0])
        v /= np.linalg.norm(v)
        xyz = v[np.newaxis, :] * np.linspace(0.0, 100.0, nnode)[:, np.newaxis]
        # nudge off perfectly collinear so eigh cannot return an exact 0
        xyz = xyz + np.array([[0.0, 0.0, 1e-7]]) * np.arange(nnode)[:, np.newaxis]
        mass = np.ones(nnode)

        force = np.zeros((nnode, 3))
        # a pure moment along the bar axis -- about the zero-inertia axis
        moment_per_node = 10.0
        moment = np.tile((v * moment_per_node)[np.newaxis, :], (nnode, 1))
        inertia = np.zeros((nnode, 6), dtype="float64")
        with self.assertWarns(RuntimeWarning):
            dforce, dmoment = inertia_relief(mass, xyz, inertia, force, moment)
        force_out = force + dforce
        moment_out = moment + dmoment

        # the giveaway for a divide-by-~0 is a huge relief term
        assert np.abs(dmoment).max() < 1e-3, np.abs(dmoment).max()

        # no force was applied, so there is nothing to relieve linearly
        assert np.allclose(force_out.sum(axis=0), 0.0), force_out.sum(axis=0)

        # the unreacted moment must be exactly the applied axial moment: the
        # degenerate axis is skipped, and the other two axes are untouched
        moment_expected = v * moment_per_node * nnode
        m_resid = _moment_residual(xyz, force_out, moment_out, mass)
        assert np.allclose(m_resid, moment_expected), (m_resid, moment_expected)

    def test_inrel_large_forces(self):
        """
        Guards the removal of a hardcoded ``assert abs(f).max() < 1.``, which
        tripped on any realistic load magnitude.
        """
        rng = np.random.default_rng(5)
        nnode = 5
        xyz = rng.normal(scale=5.0, size=(nnode, 3))
        mass = np.ones(nnode)
        force = rng.normal(scale=1e5, size=(nnode, 3))
        moment = np.zeros((nnode, 3))
        inertia = np.zeros((nnode, 6), dtype="float64")
        dforce, dmoment = inertia_relief(mass, xyz, inertia, force, moment)
        force_out = force + dforce
        moment_out = moment + dmoment
        # scale the tolerance to the load magnitude
        assert np.abs(force_out.sum(axis=0)).max() < 1e-6, force_out.sum(axis=0)
        m_resid = _moment_residual(xyz, force_out, moment_out, mass)
        assert np.abs(m_resid).max() < 1e-6, m_resid


def _resultant(xyz: np.ndarray, force: np.ndarray, moment: np.ndarray) -> np.ndarray:
    """Net [force, moment] about the origin."""
    return np.hstack([force.sum(axis=0), moment.sum(axis=0) + np.cross(xyz, force).sum(axis=0)])


def _build_inrel_bdf_model(log: SimpleLogger) -> BDF:
    """Free-free model: offset/rotated CONM2s, a CONROD, a CQUAD4, and loads."""
    model = BDF(log=log)
    model.add_cord2r(10, [1.0, 2.0, 3.0], [1.0, 2.0, 4.0], [2.0, 3.0, 3.0])
    model.add_grid(1, [0.0, 0.0, 0.0])
    model.add_grid(2, [10.0, 1.0, 0.0])
    model.add_grid(3, [3.0, 8.0, 2.0])
    model.add_grid(4, [5.0, 3.0, 7.0])
    model.add_grid(5, [0.0, 0.0, 10.0])
    model.add_grid(6, [4.0, 0.0, 10.0])
    model.add_grid(7, [4.0, 2.0, 10.0])
    model.add_grid(8, [0.0, 2.0, 10.0])
    model.add_conm2(11, 1, 2.0, X=[0.5, -0.3, 0.2], I=[3.0, 0.4, 2.0, -0.3, 0.2, 1.5])
    model.add_conm2(12, 2, 1.5, cid=10, X=[0.1, 0.7, -0.4], I=[1.0, 0.3, 2.5, 0.1, -0.2, 0.8])
    model.add_conm2(13, 3, 3.0)
    model.add_conm2(14, 4, 0.5, cid=-1, X=[5.2, 2.6, 7.1], I=[0.2, 0.0, 0.3, 0.0, 0.0, 0.4])
    model.add_conrod(21, 100, [1, 3], A=0.5)
    model.add_cquad4(31, 300, [5, 6, 7, 8])
    model.add_pshell(300, mid1=100, t=0.1)
    model.add_mat1(100, 1.0e7, None, 0.3, rho=0.1)

    model.add_force(1, 2, 100.0, [0.0, 0.0, 1.0])
    model.add_force(1, 2, 50.0, [1.0, 0.0, 0.0], cid=10)
    model.add_force(1, 4, 30.0, [0.0, 1.0, 1.0])
    model.add_moment(2, 3, 20.0, [1.0, 1.0, 0.0])
    model.add_pload4(3, [31], [5.0, 5.0, 5.0, 5.0])
    model.add_pload2(3, -2.0, [31])
    model.add_grav(200, 9.81, [0.0, 0.3, -1.0])
    model.add_load(100, 2.0, [1.5, 0.5, 1.0, 0.1], [1, 2, 3, 200])
    model.cross_reference()
    return model


def get_bar(mass_total: float = 11.0, nnode: int = 11):
    x = np.linspace(0.0, 100.0, num=nnode)
    xyz = np.zeros((nnode, 3), dtype="float64")
    xyz[:, 0] = x

    mass = np.ones(nnode, dtype="float64") * mass_total / nnode
    return xyz, mass


if __name__ == "__main__":  # pragma: no cover
    unittest.main()
