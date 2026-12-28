"""Unit tests for TRMBU, TRMBD, CSTM OP2 read/write and axis-angle transforms."""
from __future__ import annotations
import tempfile
import unittest
from pathlib import Path

import numpy as np

from pyNastran.op2.op2 import OP2
from pyNastran.op2.result_objects.op2_results import CSTM, TRMBU, TRMBD
from pyNastran.op2.tools.trmb_transforms import (
    axis_angle_to_matrix,
    matrix_to_axis_angle,
    trmb_rotvec_to_material_to_basic,
    material_to_basic_to_trmb_rotvec,
    transform_tensor_3x3,
    transform_voigt_stress,
    transform_voigt_strain,
    coord_to_local_to_basic,
    rotation_between_coords,
    coords_to_trmb_rotvec,
    trmb_rotvec_to_cord2r,
    trmbd_from_trmbu_and_rotation,
    deformation_rotation_from_trmb,
)


def _make_trmbu(isubcase: int, times: list[float], eulers: dict[str, np.ndarray]) -> TRMBU:
    trmbu = TRMBU(
        len(times),
        isubcase=isubcase,
        analysis_code=6,
        device_code=0,
        sort_code=0,
        table_name=b'TRMBU',
        table_code=91,
        title='TRMBU TEST',
        subtitle='SUBTITLE',
        label='LABEL',
    )
    trmbu.time = np.array(times, dtype=np.float64)
    trmbu.eulers = eulers
    return trmbu


def _make_trmbd(
    isubcase: int,
    times: list[float],
    nodes: dict[str, np.ndarray],
    ex: dict[str, np.ndarray],
    ey: dict[str, np.ndarray],
    ez: dict[str, np.ndarray],
) -> TRMBD:
    trmbd = TRMBD(
        isubcase=isubcase,
        analysis_code=6,
        device_code=0,
        sort_code=0,
        table_name=b'TRMBD',
        table_code=90,
        title='TRMBD TEST',
        subtitle='SUBTITLE',
        label='LABEL',
    )
    trmbd.time = np.array(times, dtype=np.float64)
    trmbd.nodes = nodes
    trmbd.eulersx = ex
    trmbd.eulersy = ey
    trmbd.eulersz = ez
    return trmbd


class TestTrmbuTrmbd(unittest.TestCase):
    def test_axis_angle_roundtrip_special_cases(self):
        # Zero, tiny, arbitrary, and pi rotations
        rotvecs = np.array([
            [0.0, 0.0, 0.0],
            [1e-10, -2e-10, 3e-10],
            [0.3, -0.7, 1.1],
            [np.pi, 0.0, 0.0],
            [0.0, np.pi, 0.0],
            [0.0, 0.0, np.pi],
            np.pi * np.array([1.0, 1.0, 1.0]) / np.sqrt(3.0),
        ], dtype=np.float64)

        R = axis_angle_to_matrix(rotvecs)
        self.assertEqual(R.shape, (len(rotvecs), 3, 3))

        # Every matrix must be proper orthogonal: R^T R = I, det(R) = +1
        eye = np.broadcast_to(np.eye(3), R.shape)
        np.testing.assert_allclose(np.swapaxes(R, -1, -2) @ R, eye, atol=1e-12)
        np.testing.assert_allclose(np.linalg.det(R), np.ones(len(rotvecs)), atol=1e-12)

        # Round-trip matrix -> axis-angle -> matrix
        rv_back = matrix_to_axis_angle(R)
        R_back = axis_angle_to_matrix(rv_back)
        np.testing.assert_allclose(R_back, R, atol=1e-12)

    def test_issue_684_cstm_and_trmbu_convention(self):
        """Matches the exact (45 deg X, 30 deg Y, 12 deg Z) example from pyNastran#684."""
        e1, e2, e3 = np.radians([45.0, 30.0, 12.0])
        X1 = np.array([[1, 0, 0], [0, np.cos(e1), -np.sin(e1)], [0, np.sin(e1), np.cos(e1)]])
        Y2 = np.array([[np.cos(e2), 0, np.sin(e2)], [0, 1, 0], [-np.sin(e2), 0, np.cos(e2)]])
        Z3 = np.array([[np.cos(e3), -np.sin(e3), 0], [np.sin(e3), np.cos(e3), 0], [0, 0, 1]])
        R_cstm = X1 @ Y2 @ Z3

        # Convert material-to-basic rotation matrix to NX TRMBU/TRMBD axis-angle
        trmb_rv = material_to_basic_to_trmb_rotvec(R_cstm)
        np.testing.assert_allclose(
            np.degrees(trmb_rv),
            np.array([-46.928, -23.806, -22.923]),
            atol=1e-3,
        )

        # Convert back and verify exact match with CSTM
        R_back = trmb_rotvec_to_material_to_basic(trmb_rv)
        np.testing.assert_allclose(R_back, R_cstm, atol=1e-12)

        # CSTM helper lookup
        cstm = CSTM()
        cstm.data = np.array([[
            1.0, 1.0, 0.0, 0.0,
            0.0, 0.0, 0.0,
            *R_cstm.ravel(),
        ]], dtype=np.float64)
        np.testing.assert_allclose(cstm.get_local_to_basic_matrix(1), R_cstm, atol=1e-12)

    def test_voigt_stress_and_strain_transforms(self):
        R = trmb_rotvec_to_material_to_basic(np.array([-0.8, -0.4, -0.35]))
        stress_mat = np.array([100.0, 25.0, -10.0, 15.0, -7.5, 12.0])
        stress_basic = transform_voigt_stress(stress_mat, R)
        stress_back = transform_voigt_stress(stress_basic, R.T)
        np.testing.assert_allclose(stress_back, stress_mat, atol=1e-12)
        # Hydrostatic trace is invariant
        self.assertAlmostEqual(np.sum(stress_basic[:3]), np.sum(stress_mat[:3]), places=10)

        # Engineering strain (shears are gamma = 2 * eps)
        strain_mat = np.array([1e-3, -4e-4, 2e-4, 6e-4, -3e-4, 5e-4])
        strain_basic = transform_voigt_strain(strain_mat, R)
        strain_back = transform_voigt_strain(strain_basic, R.T)
        np.testing.assert_allclose(strain_back, strain_mat, atol=1e-15)
        self.assertAlmostEqual(np.sum(strain_basic[:3]), np.sum(strain_mat[:3]), places=12)

    def _run_op2_roundtrip(self, size: int):
        op2 = OP2(mode='nx', debug=False)

        # Subcase 1: 2 time steps, 2 element types (CQUAD4 + CTRIA3)
        times1 = [0.5, 1.0]
        q4_u = np.array([
            [[10, 0.1, -0.2, 0.3], [11, 0.0, 0.0, 0.0]],
            [[10, 0.1, -0.2, 0.3], [11, 0.0, 0.0, 0.0]],
        ], dtype=np.float64)
        t3_u = np.array([
            [[20, -0.4, 0.25, -0.15]],
            [[20, -0.4, 0.25, -0.15]],
        ], dtype=np.float64)
        op2.op2_results.trmbu[1] = _make_trmbu(1, times1, {'CQUAD4': q4_u, 'CTRIA3': t3_u})

        q4_nodes = np.array([[10, 1, 2, 3, 4], [11, 2, 5, 6, 3]], dtype=np.int32)
        t3_nodes = np.array([[20, 4, 3, 7]], dtype=np.int32)
        q4_ex = np.array([[[0.1, 0.11, 0.12, 0.13], [0.0, 0.01, 0.02, 0.03]],
                          [[0.2, 0.21, 0.22, 0.23], [0.05, 0.06, 0.07, 0.08]]], dtype=np.float64)
        q4_ey = -0.5 * q4_ex
        q4_ez = 0.25 * q4_ex
        t3_ex = np.array([[[-0.3, -0.31, -0.32]], [[-0.6, -0.61, -0.62]]], dtype=np.float64)
        t3_ey = 0.4 * t3_ex
        t3_ez = -0.2 * t3_ex
        op2.op2_results.trmbd[1] = _make_trmbd(
            1, times1,
            {'CQUAD4': q4_nodes, 'CTRIA3': t3_nodes},
            {'CQUAD4': q4_ex, 'CTRIA3': t3_ex},
            {'CQUAD4': q4_ey, 'CTRIA3': t3_ey},
            {'CQUAD4': q4_ez, 'CTRIA3': t3_ez},
        )

        # Subcase 2: 1 time step, CHEXA + CPLSTS6
        times2 = [1.0]
        hx_u = np.array([[[100, -0.81905, -0.41549, -0.40008]]], dtype=np.float64)
        ps6_u = np.array([[[200, 0.0, 0.5, 0.0]]], dtype=np.float64)
        op2.op2_results.trmbu[2] = _make_trmbu(2, times2, {'CHEXA': hx_u, 'CPLSTS6': ps6_u})

        hx_nodes = np.array([[100, 1, 2, 3, 4, 5, 6, 7, 8]], dtype=np.int32)
        ps6_nodes = np.array([[200, 10, 11, 12]], dtype=np.int32)
        hx_ex = np.full((1, 1, 8), -0.81905, dtype=np.float64)
        hx_ey = np.full((1, 1, 8), -0.41549, dtype=np.float64)
        hx_ez = np.full((1, 1, 8), -0.40008, dtype=np.float64)
        ps6_ex = np.zeros((1, 1, 3), dtype=np.float64)
        ps6_ey = np.full((1, 1, 3), 0.5, dtype=np.float64)
        ps6_ez = np.zeros((1, 1, 3), dtype=np.float64)
        op2.op2_results.trmbd[2] = _make_trmbd(
            2, times2,
            {'CHEXA': hx_nodes, 'CPLSTS6': ps6_nodes},
            {'CHEXA': hx_ex, 'CPLSTS6': ps6_ex},
            {'CHEXA': hx_ey, 'CPLSTS6': ps6_ey},
            {'CHEXA': hx_ez, 'CPLSTS6': ps6_ez},
        )

        with tempfile.TemporaryDirectory() as tmpdir:
            op2_path = Path(tmpdir) / f'trmb_size{size}.op2'
            op2.write_op2(str(op2_path), post=-1, nastran_format='nx', size=size)

            op2_in = OP2(mode='nx', debug=False)
            op2_in.read_op2(str(op2_path))

            self.assertEqual(sorted(op2_in.op2_results.trmbu.keys()), [1, 2])
            self.assertEqual(sorted(op2_in.op2_results.trmbd.keys()), [1, 2])

            rtol = 1e-6 if size == 4 else 1e-12
            atol = 1e-6 if size == 4 else 1e-12

            for sid in (1, 2):
                np.testing.assert_allclose(op2_in.op2_results.trmbu[sid].time, op2.op2_results.trmbu[sid].time, rtol=rtol, atol=atol)
                np.testing.assert_allclose(op2_in.op2_results.trmbu[sid].times, op2.op2_results.trmbu[sid].time, rtol=rtol, atol=atol)
                self.assertEqual(set(op2_in.op2_results.trmbu[sid].etypes()), set(op2.op2_results.trmbu[sid].etypes()))
                for etype in op2.op2_results.trmbu[sid].etypes():
                    np.testing.assert_allclose(
                        op2_in.op2_results.trmbu[sid].eulers[etype],
                        op2.op2_results.trmbu[sid].eulers[etype],
                        rtol=rtol, atol=atol,
                    )

                np.testing.assert_allclose(op2_in.op2_results.trmbd[sid].time, op2.op2_results.trmbd[sid].time, rtol=rtol, atol=atol)
                self.assertEqual(set(op2_in.op2_results.trmbd[sid].etypes()), set(op2.op2_results.trmbd[sid].etypes()))
                for etype in op2.op2_results.trmbd[sid].etypes():
                    np.testing.assert_array_equal(op2_in.op2_results.trmbd[sid].nodes[etype], op2.op2_results.trmbd[sid].nodes[etype])
                    np.testing.assert_allclose(op2_in.op2_results.trmbd[sid].eulersx[etype], op2.op2_results.trmbd[sid].eulersx[etype], rtol=rtol, atol=atol)
                    np.testing.assert_allclose(op2_in.op2_results.trmbd[sid].eulersy[etype], op2.op2_results.trmbd[sid].eulersy[etype], rtol=rtol, atol=atol)
                    np.testing.assert_allclose(op2_in.op2_results.trmbd[sid].eulersz[etype], op2.op2_results.trmbd[sid].eulersz[etype], rtol=rtol, atol=atol)

            # Verify get_material_to_basic_matrices on read-back objects
            eids_u, R_u = op2_in.op2_results.trmbu[2].get_material_to_basic_matrices('CHEXA', itime=0)
            np.testing.assert_array_equal(eids_u, np.array([100], dtype=np.int32))
            eids_d, grids_d, R_d = op2_in.op2_results.trmbd[2].get_material_to_basic_matrices('CHEXA', itime=0)
            np.testing.assert_array_equal(eids_d, np.array([100], dtype=np.int32))
            np.testing.assert_array_equal(grids_d, np.array([[1, 2, 3, 4, 5, 6, 7, 8]], dtype=np.int32))
            np.testing.assert_allclose(R_d[0, 0], R_u[0], rtol=rtol, atol=atol)

            # Stress tensor transform via R_d matches T^T @ S @ T
            S_mat = np.array([[100.0, 12.0, -5.0], [12.0, 40.0, 3.0], [-5.0, 3.0, 10.0]])
            S_basic = transform_tensor_3x3(S_mat, R_d[0, 0])
            np.testing.assert_allclose(S_basic, R_d[0, 0] @ S_mat @ R_d[0, 0].T, atol=1e-12)

    def test_op2_roundtrip_32bit(self):
        self._run_op2_roundtrip(size=4)

    def test_op2_roundtrip_64bit(self):
        self._run_op2_roundtrip(size=8)

    def test_two_coords_to_and_from_trmb(self):
        from pyNastran.bdf.cards.coordinate_systems import CORD2R, CORD2C

        # Two arbitrary rectangular coords
        coord_a = CORD2R(10, origin=[1.0, 2.0, 3.0], zaxis=[1.0, 2.0, 4.0], xzplane=[1.0, 3.0, 3.0])
        coord_b = CORD2R(20, origin=[0.0, 0.0, 0.0], zaxis=[1.0, 0.0, 1.0], xzplane=[0.0, 1.0, 0.0])

        # Relative rotation both directions
        R_ab = rotation_between_coords(coord_a, coord_b)
        R_ba = rotation_between_coords(coord_b, coord_a)
        np.testing.assert_allclose(R_ba, R_ab.T, atol=1e-12)

        # Coord pair -> TRMB rotvec -> matrix matches R_ab
        rv_ab = coords_to_trmb_rotvec(coord_a, coord_b)
        np.testing.assert_allclose(trmb_rotvec_to_material_to_basic(rv_ab), R_ab, atol=1e-12)
        # Reversing direction negates the axis-angle vector
        rv_ba = coords_to_trmb_rotvec(coord_b, coord_a)
        np.testing.assert_allclose(rv_ba, -rv_ab, atol=1e-12)

        # Coord -> TRMB rotvec -> CORD2R round-trip (accepts Coord directly for origin)
        rv_a = coords_to_trmb_rotvec(coord_a)
        coord_a_back = trmb_rotvec_to_cord2r(rv_a, cid=11, origin=coord_a)
        np.testing.assert_allclose(coord_a_back.beta(), coord_a.beta(), atol=1e-12)
        np.testing.assert_allclose(coord_a_back.origin, coord_a.origin, atol=1e-12)

        # Cylindrical coord at a point (0, 5, 0) -> local R = +Y, theta = -X, Z = +Z
        coord_c = CORD2C(30, origin=[0.0, 0.0, 0.0], zaxis=[0.0, 0.0, 1.0], xzplane=[1.0, 0.0, 0.0])
        R_cyl = coord_to_local_to_basic(coord_c, xyz=np.array([0.0, 5.0, 0.0]))
        np.testing.assert_allclose(
            R_cyl,
            np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]),
            atol=1e-12,
        )

        # TRMBD.from_matrices and get_material_to_coord_matrices
        R_mat = coord_to_local_to_basic(coord_a)
        trmbd = TRMBD.from_matrices(
            isubcase=1,
            times=[1.0],
            nodes_by_element={'CQUAD4': np.array([[100, 1, 2, 3, 4]], dtype=np.int32)},
            matrices_by_element={'CQUAD4': np.broadcast_to(R_mat, (1, 1, 4, 3, 3)).copy()},
        )
        _eids, _grids, R_to_b = trmbd.get_material_to_coord_matrices('CQUAD4', coord_to=coord_b, itime=0)
        np.testing.assert_allclose(R_to_b[0, 0], R_ab, atol=1e-12)

        trmbu = TRMBU.from_matrices(
            isubcase=1,
            times=[1.0],
            eids_by_element={'CQUAD4': np.array([100], dtype=np.int32)},
            matrices_by_element={'CQUAD4': R_mat[None, None, :, :]},
        )
        _eids_u, R_u_to_b = trmbu.get_material_to_coord_matrices('CQUAD4', coord_to=coord_b, itime=0)
        np.testing.assert_allclose(R_u_to_b[0], R_ab, atol=1e-12)

        # coord1 (TRMBU) + deformation rotation Q -> TRMBD and back
        Q_basic = axis_angle_to_matrix(np.array([0.2, -0.4, 0.5]))
        rv_trmbu = coords_to_trmb_rotvec(coord_a)
        rv_trmbd = trmbd_from_trmbu_and_rotation(coord_a, Q_basic, in_basic=True)
        rv_trmbd_from_rv = trmbd_from_trmbu_and_rotation(rv_trmbu, Q_basic, in_basic=True)
        np.testing.assert_allclose(rv_trmbd, rv_trmbd_from_rv, atol=1e-12)
        np.testing.assert_allclose(
            trmb_rotvec_to_material_to_basic(rv_trmbd),
            Q_basic @ coord_to_local_to_basic(coord_a),
            atol=1e-12,
        )
        Q_back = deformation_rotation_from_trmb(rv_trmbu, rv_trmbd, in_basic=True)
        np.testing.assert_allclose(Q_back, Q_basic, atol=1e-12)

        # Same when Q is defined in coord1's frame (in_basic=False)
        rv_trmbd_local = trmbd_from_trmbu_and_rotation(coord_a, coord_b, in_basic=False)
        Q_local_back = deformation_rotation_from_trmb(rv_trmbu, rv_trmbd_local, in_basic=False)
        np.testing.assert_allclose(Q_local_back, coord_to_local_to_basic(coord_b), atol=1e-12)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
