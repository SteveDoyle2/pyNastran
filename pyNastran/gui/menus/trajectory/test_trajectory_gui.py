"""tests flying the model along a trajectory in a headless GUI"""
import os
import tempfile
import unittest

import numpy as np

from pyNastran.bdf.bdf import BDF
from pyNastran.gui.headless import create_headless_gui, load_model
from pyNastran.gui.menus.legend.animation import AnimationWindow
from pyNastran.gui.menus.legend.test_animation import _animation_data
from pyNastran.gui.menus.legend.write_gif import IS_IMAGEIO


def _plate() -> BDF:
    """one CQUAD4 (x=0-2, y=0-1) in the xy plane"""
    model = BDF(debug=None)
    for nid, xyz in enumerate([[0., 0., 0.], [2., 0., 0.], [2., 1., 0.], [0., 1., 0.]], start=1):
        model.add_grid(nid, xyz)
    model.add_cquad4(1, 1, [1, 2, 3, 4])
    model.add_pshell(1, mid1=1, t=0.1)
    model.add_mat1(1, 1e7, None, 0.3)
    return model


def _write_csv(csv_filename: str) -> None:
    """a climbing turn (ENU) with one point below ground"""
    with open(csv_filename, 'w') as csv_file:
        csv_file.write('time, x, y, z, roll, pitch, yaw\n')
        csv_file.write('0., 0., 0., 100., 0., 0., 0.\n')
        csv_file.write('1., 0., 50., 110., 10., 5., 30.\n')
        csv_file.write('2., 20., 90., 130., 20., 10., 60.\n')
        csv_file.write('3., 60., 100., -5., 0., 0., 90.\n')


def _user_matrix(actor) -> np.ndarray:
    matrix = actor.GetUserMatrix()
    return np.array([[matrix.GetElement(i, j) for j in range(4)] for i in range(4)])


class TestTrajectoryGui(unittest.TestCase):
    def test_trajectory_object(self):
        """
        Tests TrajectoryObject (atol=1e-6; vtk matrices are doubles):
         - the point below ground is removed
         - every frame puts the frames' matrix on the model and edge actors
         - the path actor is drawn; Chase looks at the rotation point
         - reset removes the matrix and path and restores the camera
         - bad options raise
        """
        gui = create_headless_gui(200, 150, default_settings=True)
        load_model(gui, _plate())
        traj_obj = gui.trajectory_obj
        with tempfile.TemporaryDirectory() as tmp_dir:
            csv_filename = os.path.join(tmp_dir, 'flight.csv')
            _write_csv(csv_filename)
            trajectory = traj_obj.load_trajectory(csv_filename, frame='ENU')
        self.assertEqual(trajectory.npoints, 3)
        self.assertEqual(trajectory.ndropped, 1)

        center, size = traj_obj.vehicle_center_size()
        np.testing.assert_allclose(center, [1., 0.5, 0.], atol=1e-6)
        traj_obj.set_options(vehicle_axes='x aft, y right, z up', units_scale=1.,
                             path_scale=traj_obj.auto_path_scale(), camera_mode='Chase')
        self.assertLessEqual(traj_obj.path_scale, 1.)
        self.assertEqual(gui.settings.trajectory_camera_mode, 'Chase')
        with self.assertRaises(ValueError):
            traj_obj.set_options(camera_mode='Orbit')

        camera0 = gui.get_camera_data()
        frames = traj_obj.setup(5)
        self.assertTrue(traj_obj.is_active)
        self.assertIsNotNone(traj_obj.path_actor)
        for i in range(frames.nframes):
            traj_obj.update_frame(i)
            for actor in (gui.geom_actor, gui.edge_actor):
                np.testing.assert_allclose(_user_matrix(actor), frames.matrices[i], atol=1e-6)
            camera = gui.get_camera_data()
            np.testing.assert_allclose(camera['focal_point'], frames.cg_xyz[i], atol=1e-6)

        traj_obj.reset()
        self.assertFalse(traj_obj.is_active)
        self.assertIsNone(gui.geom_actor.GetUserMatrix())
        self.assertIsNone(traj_obj.path_actor)
        np.testing.assert_allclose(gui.get_camera_data()['position'], camera0['position'],
                                   atol=1e-6)

    def test_trajectory_gif_and_menu(self):
        """
        Tests make_gif(animate_trajectory=True) and the Animation menu:
         - time * fps pngs are written (and a gif if imageio is installed);
           the model is put back after the gif
         - the menu has Animate Trajectory; picking it shows the Trajectory
           section and hides Scale Profile/Time Steps; the step-through
           checkbox shows Time Steps
         - Load reads the file; validation sends the options to
           trajectory_obj; a bad rotation point fails validation
        """
        gui = create_headless_gui(200, 150, default_settings=True)
        load_model(gui, _plate())
        traj_obj = gui.trajectory_obj
        with tempfile.TemporaryDirectory() as tmp_dir:
            csv_filename = os.path.join(tmp_dir, 'flight.csv')
            _write_csv(csv_filename)
            traj_obj.load_trajectory(csv_filename)
            traj_obj.set_options(camera_mode='Fixed')

            gif_filename = os.path.join(tmp_dir, 'flight.gif')
            is_failed = gui.make_gif(
                gif_filename, 1.0, animate_trajectory=True, icase_fringe=0,
                animate_disp=False, time=1.0, fps=4,
                make_images=True, delete_images=False, make_gif=IS_IMAGEIO,
                animate_in_gui=False, stop_animation_after_cycle=True)
            self.assertFalse(is_failed)
            pngs = [fname for fname in os.listdir(tmp_dir) if fname.endswith('.png')]
            self.assertEqual(len(pngs), 4)
            self.assertEqual(os.path.exists(gif_filename), IS_IMAGEIO)
            self.assertFalse(traj_obj.is_active)
            self.assertIsNone(gui.geom_actor.GetUserMatrix())

            data = _animation_data(0, 0, 0)
            data['dirname'] = tmp_dir
            window = AnimationWindow(data, win_parent=gui, is_gui=True)
            self.assertIn('Animate Trajectory', window.animation_types)
            window.animation_type_edit.setCurrentIndex(
                window.animation_types.index('Animate Trajectory'))
            self.assertEqual(window._animate_type, 'trajectory')
            self.assertTrue(window.box_trajectory.isVisibleTo(window))
            self.assertFalse(window.box_scale.isVisibleTo(window))
            self.assertFalse(window.box_time.isVisibleTo(window))
            self.assertTrue(window.fps_edit.isEnabled())
            window.trajectory_time_cases_checkbox.setChecked(True)
            window.on_trajectory_time_cases()
            self.assertTrue(window.box_time.isVisibleTo(window))
            window.trajectory_time_cases_checkbox.setChecked(False)
            window.on_trajectory_time_cases()

            self.assertEqual(window.trajectory_file_edit.text(), csv_filename)
            self.assertTrue(window.on_load_trajectory())
            self.assertIn('3 points', window.trajectory_info_label.text())
            self.assertIn('removed', window.trajectory_info_label.text())

            window.trajectory_units_edit.setText('12.')
            window.trajectory_path_scale_edit.setText('0.1')
            window.trajectory_point_edit.setText('1, 2')
            self.assertFalse(window._validate_trajectory())
            window.trajectory_point_edit.setText('1, 2, 3')
            set_index = window.trajectory_camera_edit.findText('Track')
            window.trajectory_camera_edit.setCurrentIndex(set_index)
            self.assertTrue(window._validate_trajectory())
            self.assertEqual(traj_obj.units_scale, 12.)
            self.assertEqual(traj_obj.path_scale, 0.1)
            np.testing.assert_array_equal(traj_obj.rotation_point, [1., 2., 3.])
            self.assertEqual(traj_obj.camera_mode, 'Track')
            window.on_close()


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
