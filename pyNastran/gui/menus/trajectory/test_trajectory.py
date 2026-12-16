"""tests the Qt/vtk-free trajectory math"""
import os
import tempfile
import unittest

import numpy as np

from pyNastran.gui.menus.trajectory.trajectory import (
    read_trajectory_csv, make_trajectory, euler321_to_quat, quat_to_matrix,
    interp_quat, build_frames, frame_times, auto_path_scale)


def _rotation_321(roll: float, pitch: float, yaw: float) -> np.ndarray:
    """Rz(yaw) @ Ry(pitch) @ Rx(roll); body -> NED"""
    r, p, y = np.radians([roll, pitch, yaw])
    rx = np.array([[1., 0., 0.], [0., np.cos(r), -np.sin(r)], [0., np.sin(r), np.cos(r)]])
    ry = np.array([[np.cos(p), 0., np.sin(p)], [0., 1., 0.], [-np.sin(p), 0., np.cos(p)]])
    rz = np.array([[np.cos(y), -np.sin(y), 0.], [np.sin(y), np.cos(y), 0.], [0., 0., 1.]])
    return rz @ ry @ rx


def _level(n: int=3, frame: str='ENU'):
    """a level path at 100 altitude"""
    z = 100. if frame == 'ENU' else -100.
    time = np.arange(n, dtype='float64')
    xyz = np.column_stack([time * 10., np.zeros(n), np.full(n, z)])
    return time, xyz


class TestTrajectory(unittest.TestCase):
    def test_rotations(self) -> None:
        """
        Tests the quaternion math (atol=1e-12):
         - euler321_to_quat -> quat_to_matrix = Rz(yaw) @ Ry(pitch) @ Rx(roll)
         - slerp hits the end points and is unit length
         - slerp from yaw=170 to yaw=-170 goes through 180 (not 0)
        """
        rng = np.random.default_rng(42)
        euler = rng.uniform([-180., -89., -180.], [180., 89., 180.], size=(20, 3))
        matrices = quat_to_matrix(euler321_to_quat(euler))
        for (roll, pitch, yaw), matrix in zip(euler, matrices):
            np.testing.assert_allclose(matrix, _rotation_321(roll, pitch, yaw), atol=1e-12)

        time = np.array([0., 1.])
        quat = euler321_to_quat([[0., 0., 170.], [0., 0., -170.]])
        out = interp_quat(time, quat, np.array([0., 0.5, 1.]))
        np.testing.assert_allclose(np.linalg.norm(out, axis=1), 1., atol=1e-12)
        matrices = quat_to_matrix(out)
        np.testing.assert_allclose(matrices[0], _rotation_321(0., 0., 170.), atol=1e-12)
        np.testing.assert_allclose(matrices[1], _rotation_321(0., 0., 180.), atol=1e-12)
        np.testing.assert_allclose(matrices[2], _rotation_321(0., 0., -170.), atol=1e-12)

    def test_make_and_read(self) -> None:
        """
        Tests the input (exact):
         - altitude < 0 is removed (ENU: z < 0; NED: z > 0); it's counted
         - points are sorted by time; a duplicate time keeps the first
         - the csv reader takes aliases, any case, spaces/commas and # comments
         - a missing column, < 2 points or a bad frame raise
        """
        time = [2., 0., 1., 1., 3.]
        xyz = [[0., 0., 5.], [0., 0., 1.], [0., 0., 2.], [9., 9., 9.], [0., 0., -1.]]
        euler = np.zeros((5, 3))
        traj = make_trajectory(time, xyz, euler, frame='ENU')
        np.testing.assert_array_equal(traj.time, [0., 1., 2.])
        np.testing.assert_array_equal(traj.altitude, [1., 2., 5.])
        self.assertEqual(traj.ndropped, 1)

        xyz_ned = -np.array(xyz)
        traj = make_trajectory(time, xyz_ned, euler, frame='NED')
        np.testing.assert_array_equal(traj.altitude, [1., 2., 5.])

        with self.assertRaises(ValueError):
            make_trajectory([0., 1.], [[0., 0., -1.], [0., 0., 1.]], np.zeros((2, 3)))
        with self.assertRaises(ValueError):
            make_trajectory([0., 1.], np.zeros((2, 3)), np.zeros((2, 3)), frame='XYZ')

        with tempfile.TemporaryDirectory() as tmp_dir:
            csv_filename = os.path.join(tmp_dir, 'flight.csv')
            with open(csv_filename, 'w') as csv_file:
                csv_file.write('# a flight\n'
                               'T, X, Y, Z, Phi, Theta, Heading\n'
                               '0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0\n'
                               '1.0  7.0  8.0  9.0  10.0  11.0  12.0\n')
            traj = read_trajectory_csv(csv_filename, frame='ENU')
            np.testing.assert_array_equal(traj.xyz, [[1., 2., 3.], [7., 8., 9.]])
            np.testing.assert_array_equal(traj.euler_deg, [[4., 5., 6.], [10., 11., 12.]])
            self.assertEqual(traj.filename, csv_filename)

            bad_filename = os.path.join(tmp_dir, 'bad.csv')
            with open(bad_filename, 'w') as csv_file:
                csv_file.write('time, x, y, z, roll, pitch\n0, 0, 0, 1, 0, 0\n')
            with self.assertRaises(ValueError):
                read_trajectory_csv(bad_filename)
            with self.assertRaises(FileNotFoundError):
                read_trajectory_csv(os.path.join(tmp_dir, 'missing.csv'))

    def test_build_frames(self) -> None:
        """
        Tests the model -> display transforms (atol=1e-12):
         - every matrix is a rigid motion (R.T @ R = I, det = 1)
         - frame 0 puts the rotation point where it is in the model
         - the path moves by path_scale * units_scale * (P - P0)
         - for a 'x aft, y right, z up' model, the nose (-x) points north
           at yaw=0 and east at yaw=90 (ENU and NED), up at pitch=+30,
           and the right wing (+y) goes down at roll=+30
         - frame_times clips to the trajectory; auto_path_scale <= 1
        """
        cg = np.array([10., 0., 2.])
        nose = np.array([-1., 0., 0.])
        right = np.array([0., 1., 0.])
        for frame in ('ENU', 'NED'):
            time, xyz = _level(3, frame)
            euler = np.array([[0., 0., 0.], [0., 30., 90.], [30., 0., 0.]])
            traj = make_trajectory(time, xyz, euler, frame=frame)
            frames = build_frames(traj, time, 'x aft, y right, z up', cg,
                                  units_scale=12., path_scale=0.5)
            for matrix in frames.matrices:
                rotation = matrix[:3, :3]
                np.testing.assert_allclose(rotation.T @ rotation, np.eye(3), atol=1e-12)
                self.assertAlmostEqual(np.linalg.det(rotation), 1., places=12)
            np.testing.assert_allclose(frames.cg_xyz[0], cg, atol=1e-12)
            np.testing.assert_allclose(frames.matrices[0][:3, :3] @ cg + frames.matrices[0][:3, 3],
                                       cg, atol=1e-12)
            # 10 north per second (x is north for NED, east for ENU)
            north = np.array([0., 1., 0.]) if frame == 'ENU' else np.array([1., 0., 0.])
            east = np.array([1., 0., 0.]) if frame == 'ENU' else np.array([0., -1., 0.])
            dxyz = (np.array([1., 0., 0.]) if frame == 'ENU' else north) * 10. * 12. * 0.5
            np.testing.assert_allclose(frames.cg_xyz[1] - frames.cg_xyz[0], dxyz, atol=1e-12)

            rot0, rot1, rot2 = frames.matrices[:, :3, :3]
            np.testing.assert_allclose(rot0 @ nose, north, atol=1e-12)
            nose1 = rot1 @ nose
            np.testing.assert_allclose(nose1, np.cos(np.radians(30.)) * east +
                                       [0., 0., np.sin(np.radians(30.))], atol=1e-12)
            self.assertLess((rot2 @ right)[2], -0.49)
            np.testing.assert_allclose(frames.forward[1], east, atol=1e-12)

        times = frame_times(traj, 5, tstart=-10., tend=1.)
        np.testing.assert_allclose(times, [0., 0.25, 0.5, 0.75, 1.], atol=1e-14)
        with self.assertRaises(ValueError):
            frame_times(traj, 5, tstart=2., tend=1.)
        self.assertEqual(auto_path_scale(traj, 1., vehicle_size=1e6), 1.)
        self.assertAlmostEqual(auto_path_scale(traj, 12., vehicle_size=1.), 20. / 240.)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
