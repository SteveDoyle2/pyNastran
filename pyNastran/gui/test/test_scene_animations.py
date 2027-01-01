"""
Tests non-displacement scene animations:
 - sweep_fractions / resolve_axis
 - TurntableAnimator, ClipSweepAnimator, ExplodeSweepAnimator
 - gui.make_gif(..., scene_animator=...)
 - headless_animation._check_animation / _save_animation
"""
from __future__ import annotations
import os
import tempfile
import unittest

import numpy as np
try:
    import scipy
    IS_SCIPY = True
except ModuleNotFoundError:  # pragma: no cover
    IS_SCIPY = False

import pyNastran
from pyNastran.gui.headless import create_headless_gui, load_model, load_results
from pyNastran.gui.headless_animation import _check_animation, _save_animation
from pyNastran.gui.headless_cases import find_case
from pyNastran.gui.headless_view import set_view
from pyNastran.gui.menus.legend.write_gif import IS_IMAGEIO
from pyNastran.gui.utils.scene_animations import (
    TurntableAnimator, ClipSweepAnimator, ExplodeSweepAnimator,
    resolve_axis, sweep_fractions)

if IS_IMAGEIO:
    import imageio.v3 as imageio3

PKG_PATH = pyNastran.__path__[0]
MODEL_PATH = os.path.join(PKG_PATH, '..', 'models')
STATIC_BDF = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.bdf')
STATIC_OP2 = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.op2')


class TestSceneHelpers(unittest.TestCase):
    """Pure unit tests for sweep_fractions and resolve_axis."""

    def test_resolve_axis(self) -> None:
        np.testing.assert_allclose(resolve_axis('x'), [1.0, 0.0, 0.0])
        np.testing.assert_allclose(resolve_axis('-Y'), [0.0, -1.0, 0.0])
        np.testing.assert_allclose(resolve_axis('0, 3, 4'), [0.0, 0.6, 0.8])
        np.testing.assert_allclose(resolve_axis([2.0, 0.0, 0.0]), [1.0, 0.0, 0.0])
        with self.assertRaises(ValueError):
            resolve_axis('w')
        with self.assertRaises(ValueError):
            resolve_axis([0.0, 0.0, 0.0])
        with self.assertRaises(ValueError):
            resolve_axis([1.0, 2.0])

    def test_sweep_fractions(self) -> None:
        np.testing.assert_allclose(
            sweep_fractions(4, round_trip=False, periodic=True),
            [0.0, 0.25, 0.5, 0.75])
        np.testing.assert_allclose(
            sweep_fractions(5, round_trip=False, periodic=False),
            [0.0, 0.25, 0.5, 0.75, 1.0])
        np.testing.assert_allclose(
            sweep_fractions(5, round_trip=True, periodic=False),
            [0.0, 0.5, 1.0, 0.5, 0.0])
        np.testing.assert_allclose(
            sweep_fractions(4, round_trip=True, periodic=True),
            [0.0, 0.5, 1.0, 0.5])
        np.testing.assert_allclose(
            sweep_fractions(2, round_trip=True, periodic=False),
            [0.0, 1.0])
        np.testing.assert_allclose(
            sweep_fractions(1, round_trip=True),
            [0.0])
        with self.assertRaises(ValueError):
            sweep_fractions(0)


@unittest.skipUnless(IS_SCIPY, 'requires scipy')
class TestSceneAnimators(unittest.TestCase):
    """Tests TurntableAnimator, ClipSweepAnimator, and ExplodeSweepAnimator on a real headless GUI."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.gui = create_headless_gui(160, 120, default_settings=True)
        load_model(cls.gui, STATIC_BDF)
        load_results(cls.gui, STATIC_OP2)
        set_view(cls.gui, 'iso')

    def test_turntable_animator_direct(self) -> None:
        gui = self.gui
        cam0 = gui.get_camera_data()
        pos0 = np.asarray(cam0['position'], dtype='float64')
        fp0 = np.asarray(cam0['focal_point'], dtype='float64')
        r0 = np.linalg.norm(pos0 - fp0)

        anim = TurntableAnimator(gui, axis='z', angle=360.0, direction=1)
        anim.setup(4)
        assert anim.is_active
        np.testing.assert_allclose(anim._angles, [0.0, 90.0, 180.0, 270.0])

        anim.update_frame(1)
        cam1 = gui.get_camera_data()
        pos1 = np.asarray(cam1['position'], dtype='float64')
        # focal point and distance to focal point stay constant
        np.testing.assert_allclose(cam1['focal_point'], fp0, atol=1e-6)
        np.testing.assert_allclose(np.linalg.norm(pos1 - fp0), r0, rtol=1e-6)
        # position actually rotated 90 deg around z
        assert not np.allclose(pos1, pos0)

        anim.reset()
        assert not anim.is_active
        cam_restored = gui.get_camera_data()
        np.testing.assert_allclose(cam_restored['position'], cam0['position'], atol=1e-6)
        np.testing.assert_allclose(cam_restored['focal_point'], cam0['focal_point'], atol=1e-6)
        np.testing.assert_allclose(cam_restored['view_up'], cam0['view_up'], atol=1e-6)

    def test_clip_sweep_animator_direct(self) -> None:
        gui = self.gui
        clip_obj = gui.clipping_obj
        clip_obj.clear_clipping(render=False, show_log=False)
        assert not clip_obj.is_clipped

        # Pre-existing clip state should be restored on reset
        clip_obj.set_clip_planes(['z>-100'], mode='cut', render=False, show_log=False)
        orig_clips = list(clip_obj.clips)

        anim = ClipSweepAnimator(gui, axis='x', keep='>', clip_mode='cut',
                                 show_outlines=False, round_trip=True)
        anim.setup(5)
        assert anim.is_active
        assert len(anim._positions) == 5
        # round trip: start == end, midpoint is max
        np.testing.assert_allclose(anim._positions[0], anim._positions[-1])
        assert anim._positions[2] > anim._positions[0]

        anim.update_frame(2)
        assert clip_obj.is_clipped
        assert len(clip_obj.clips) == 1
        assert clip_obj.clips[0].startswith('x>')

        anim.reset()
        assert not anim.is_active
        assert clip_obj.clips == orig_clips
        clip_obj.clear_clipping(render=False, show_log=False)

    def test_explode_sweep_animator_direct(self) -> None:
        gui = self.gui
        nprops_before = gui.rend.GetViewProps().GetNumberOfItems()
        main_vis_before = gui.geometry_actors['main'].GetVisibility()

        anim = ExplodeSweepAnimator(gui, by='property', factor=0.5,
                                    axis=None, labels=True, round_trip=True)
        anim.setup(5)
        assert anim.is_active
        assert anim.fit_bounds is not None and len(anim.fit_bounds) == 6
        assert gui.geometry_actors['main'].GetVisibility() == 0
        assert len(anim._piece_transforms) >= 2
        assert len(anim._label_actors) == len(anim._piece_transforms)

        # Frame 0 -> zero translation; Frame 2 (midpoint) -> full offset
        anim.update_frame(0)
        for transform, _ in anim._piece_transforms:
            np.testing.assert_allclose(transform.GetPosition(), [0.0, 0.0, 0.0], atol=1e-12)

        anim.update_frame(2)
        any_moved = False
        for transform, offset in anim._piece_transforms:
            np.testing.assert_allclose(transform.GetPosition(), offset, atol=1e-12)
            if np.linalg.norm(offset) > 0.0:
                any_moved = True
        assert any_moved

        anim.reset()
        assert not anim.is_active
        assert gui.geometry_actors['main'].GetVisibility() == main_vis_before
        assert gui.rend.GetViewProps().GetNumberOfItems() == nprops_before

    @unittest.skipUnless(IS_IMAGEIO, 'imageio is required for GIF output')
    def test_make_gif_and_headless_scene_animations(self) -> None:
        gui = self.gui
        icase_fringe = find_case(gui, 'PropertyID')

        with tempfile.TemporaryDirectory() as tmpdir:
            # 1. Direct gui.make_gif with TurntableAnimator (geometry-only, no disp case)
            gif1 = os.path.join(tmpdir, 'turntable_direct.gif')
            cam0 = gui.get_camera_data()
            anim = TurntableAnimator(gui, axis='z', angle=180.0, direction=1)
            gui.make_gif(
                gif1, scale=1.0,
                animate_scale=False, animate_phase=False, animate_time=False,
                animate_fringe=False, animate_disp=False, animate_vector=False,
                time=0.5, fps=6,
                make_images=True, delete_images=True, make_gif=True,
                animate_in_gui=False, stop_animation_after_cycle=True,
                scene_animator=anim,
            )
            assert os.path.exists(gif1)
            frames = imageio3.imread(gif1)
            assert frames.shape[0] == 3
            assert not np.array_equal(frames[0], frames[1])
            assert not anim.is_active
            np.testing.assert_allclose(gui.get_camera_data()['position'], cam0['position'], atol=1e-6)

            # 2. Headless _check_animation + _save_animation: turntable (geometry-only)
            gif2 = os.path.join(tmpdir, 'headless_orbit.gif')
            kw = _check_animation(
                gui, {'type': 'orbit', 'axis': 'y', 'angle': 360.0, 'time': 0.5, 'fps': 6},
                icase=None, icase_disp=None, deflection_scale=None, png_filename=gif2)
            assert isinstance(kw['scene_animator'], TurntableAnimator)
            _save_animation(gui, gif2, kw, magnify=1)
            assert os.path.exists(gif2)
            assert imageio3.imread(gif2).shape[0] == 3

            # 3. Headless _check_animation + _save_animation: clip_sweep (with static fringe)
            gif3 = os.path.join(tmpdir, 'headless_clip.gif')
            kw = _check_animation(
                gui, {'type': 'clip', 'axis': 'x', 'keep': '>', 'clip_mode': 'cut',
                      'show_clip_outlines': True, 'round_trip': True,
                      'time': 0.5, 'fps': 10},
                icase=icase_fringe, icase_disp=None, deflection_scale=None, png_filename=gif3)
            assert isinstance(kw['scene_animator'], ClipSweepAnimator)
            _save_animation(gui, gif3, kw, magnify=1)
            assert os.path.exists(gif3)
            assert imageio3.imread(gif3).shape[0] == 5
            assert not gui.clipping_obj.is_clipped

            # 4. Headless _check_animation + _save_animation: explode_sweep (with static fringe)
            gif4 = os.path.join(tmpdir, 'headless_explode.gif')
            kw = _check_animation(
                gui, {'type': 'explode', 'by': 'property', 'factor': 0.6,
                      'axis': 'x', 'labels': False, 'round_trip': False,
                      'time': 0.5, 'fps': 6},
                icase=icase_fringe, icase_disp=None, deflection_scale=None, png_filename=gif4)
            assert isinstance(kw['scene_animator'], ExplodeSweepAnimator)
            _save_animation(gui, gif4, kw, magnify=1)
            assert os.path.exists(gif4)
            frames4 = imageio3.imread(gif4)
            assert frames4.shape[0] == 3
            assert not np.array_equal(frames4[0], frames4[-1])
            assert gui.geometry_actors['main'].GetVisibility() == 1

    def test_headless_validation_errors(self) -> None:
        gui = self.gui
        with self.assertRaises(ValueError):
            _check_animation(gui, {'type': 'bogus'}, None, None, None, 'out.gif')
        with self.assertRaises(ValueError):
            _check_animation(gui, {'type': 'turntable', 'angle': 0.0}, None, None, None, 'out.gif')
        with self.assertRaises(ValueError):
            _check_animation(gui, {'type': 'turntable', 'direction': 2}, None, None, None, 'out.gif')
        with self.assertRaises(ValueError):
            _check_animation(gui, {'type': 'clip_sweep', 'keep': '='}, None, None, None, 'out.gif')
        with self.assertRaises(ValueError):
            _check_animation(gui, {'type': 'explode', 'factor': -1.0}, None, None, None, 'out.gif')
        with self.assertRaises(ValueError):
            _check_animation(gui, {'type': 'explode', 'max_groups': 1}, None, None, None, 'out.gif')
        # Backward compat: type=None still requires icase_disp
        with self.assertRaises(ValueError):
            _check_animation(gui, {'time': 1.0}, None, None, None, 'out.gif')


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
