"""tests the AnimationWindow (requires qtpy)"""
import os
import unittest

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy

from pyNastran.gui.menus.test.test_gui_menu import UsesQApplication
from pyNastran.gui.menus.legend.animation import AnimationWindow, get_animation_flags
from pyNastran.gui.gui_objects.displacement_results import DisplacementResults2
from pyNastran.gui.utils.scene_animations import (
    TurntableAnimator, ClipSweepAnimator, ExplodeSweepAnimator)
from pyNastran.converters.nastran.test_nastran_gui import NastranGUI, MODEL_PATH


def _animation_data(icase_fringe: int, icase_disp: int, icase_vector: int) -> dict:
    """the inputs for AnimationWindow (same as animation.main)"""
    data = {
        'font_size': 8,
        'icase_fringe': icase_fringe,
        'icase_disp': icase_disp,
        'icase_vector': icase_vector,
        'title': 'cat',
        'time': 2,
        'frames/sec': 30,
        'resolution': 1,
        'iframe': 0,
        'is_scale': False,
        'dirname': os.getcwd(),
        'scale': 2.0,
        'default_scale': 10,
        'arrow_scale': 3.0,
        'default_arrow_scale': 30,
        'phase': 0.,
        'default_phase': 120.,
        'default_time': 0.,
        'icase_start': 10,
        'icase_delta': 3,
        'stress_min': 0.,
        'stress_max': 1000.,
    }
    return data


class TestAnimationWindow(UsesQApplication):
    def test_animation_case_options(self) -> None:
        """
        The animation menu shows the active result options (#810).

        Tests:
         - fringe/disp/vector labels show obj.get_annotation
         - the labels follow the iCase spinners
         - a Results sidebar change shows up after update_case_options
         - an invalid icase gives a blank label
        Tolerances: exact (strings)
        """
        dirname = MODEL_PATH / 'solid_bending'
        gui = NastranGUI()
        gui.load_nastran_geometry(dirname / 'solid_bending.bdf')
        gui.load_nastran_results(dirname / 'solid_bending.op2')

        icase_disp = 10    # Displacement T_XYZ
        icase_fringe = 23  # vonMises
        icase_vector = 9   # Force XYZ
        window = AnimationWindow(
            _animation_data(icase_fringe, icase_disp, icase_vector), is_gui=False)

        # PyDialog needs a QWidget parent, so attach the fake gui after
        assert window.fringe_options_label.text() == ''
        window.is_gui = True
        window.gui = gui
        window.update_case_options()

        def annotation(icase: int) -> str:
            obj, (i, name) = gui.result_cases[icase]
            return obj.get_annotation(i, name)

        assert window.fringe_options_label.text() == annotation(icase_fringe)
        assert window.disp_options_label.text() == 'Displacement T_XYZ (Magnitude, Static)'
        assert window.vector_options_label.text() == annotation(icase_vector)

        # the label follows the spinner
        window.icase_fringe_edit.setValue(icase_disp)
        assert window.fringe_options_label.text() == window.disp_options_label.text()

        # pick Tx/Value on the "sidebar"
        obj, (itime, res_name) = gui.result_cases[icase_disp]
        assert isinstance(obj, DisplacementResults2), obj
        obj.set_sidebar_args(itime, res_name, methods_keys=[1], min_max_method='Value')
        window.update_case_options()
        assert window.disp_options_label.text() == 'Displacement T_X (Value, Static)'

        window.icase_vector_edit.setValue(window.icase_vector_edit.maximum())
        missing = window.icase_vector_edit.value() not in gui.result_cases
        if missing:
            assert window.vector_options_label.text() == ''
        window.close()

    def test_animation_fringe_scale(self) -> None:
        """
        Animate Scale scales the fringe (stress + displacement animation).

        Tests (solid_bending; von Mises, which is never negative):
         - the vtk fringe array is the result times abs(scale) (rtol=1e-6; float32)
         - the legend keeps the unscaled min/max (exact)
        """
        dirname = MODEL_PATH / 'solid_bending'
        gui = NastranGUI()
        gui.load_nastran_geometry(dirname / 'solid_bending.bdf')
        gui.load_nastran_results(dirname / 'solid_bending.op2')
        icase_fringe = 23  # vonMises
        obj, (i, name) = gui.result_cases[icase_fringe]
        fringe = obj.get_fringe_result(i, name)
        min_max = obj.get_min_max(i, name)

        for scale in (1.0, 0.5, -0.25):
            # what animation_update_fringe calls for each frame
            is_valid, data = gui._update_vtk_fringe(icase_fringe, scale)
            assert is_valid
            assert (data.min_value, data.max_value) == min_max
            location_data = (gui.grid.GetCellData() if data.location == 'centroid'
                             else gui.grid.GetPointData())
            vtk_fringe = vtk_to_numpy(location_data.GetScalars())
            np.testing.assert_allclose(vtk_fringe, fringe * abs(scale), rtol=1e-6)
            assert obj.get_min_max(i, name) == min_max

    def test_animation_phase_and_scale(self) -> None:
        """
        Animate Phase follows the selected cases; True Scale is always shown.

        Tests (complex SOL 111 model):
         - Animate Phase is enabled only when the fringe or disp case is complex
           (not only when a deflection was shown when the menu was opened)
         - a selected Animate Phase falls back to Animate Scale when both
           cases become real
         - the True Scale box isn't hidden by Animate Time
        Tolerances: exact
        """
        dirname = MODEL_PATH / 'freq_sine'
        gui = NastranGUI()
        gui.load_nastran_geometry(dirname / 'good_sine.dat')
        gui.load_nastran_results(dirname / 'good_sine.op2')
        icase_real = 0  # NodeID
        icase_complex = next(
            icase for icase, (obj, (i, name)) in gui.result_cases.items()
            if isinstance(obj, DisplacementResults2) and not obj.is_real)

        data = _animation_data(icase_real, icase_real, icase_real)
        data['phase'] = None  # no deflection was shown
        data['default_phase'] = None
        window = AnimationWindow(data, is_gui=False)
        types = window.animation_types
        assert 'Animate Phase' not in types, types  # not a gui and no phase
        window.close()

        # PyDialog needs a QWidget parent, so attach the fake gui after;
        # (the real gui always lists Animate Phase)
        data['phase'] = 0.
        window = AnimationWindow(data, is_gui=False)
        window.is_gui = True
        window.gui = gui
        model = window.animation_type_edit.model()
        iphase = window.animation_types.index('Animate Phase')

        window.icase_fringe_edit.setValue(icase_real)
        window.icase_disp_edit.setValue(icase_real)
        window.update_case_options()
        assert not model.item(iphase).isEnabled()

        window.icase_disp_edit.setValue(icase_complex)
        assert model.item(iphase).isEnabled()
        window.animation_type_edit.setCurrentIndex(iphase)
        assert window._animate_type == 'phase'

        window.icase_disp_edit.setValue(icase_real)
        assert not model.item(iphase).isEnabled()
        assert window.animation_types[window.animation_type_edit.currentIndex()] == 'Animate Scale'

        window.icase_fringe_edit.setValue(icase_complex)
        assert model.item(iphase).isEnabled()

        # True Scale isn't in the Results box, which Animate Time hides
        window.show()
        window.animation_type_edit.setCurrentIndex(window.animation_types.index('Animate Time'))
        assert window._animate_type == 'time'
        assert not window.box_results.isVisible()
        assert window.box_deflection.isVisible()
        assert window.scale_edit.isVisible()
        window.close()

    def test_scene_animation_modes(self) -> None:
        """
        Tests the non-displacement scene animation modes in AnimationWindow:
         - Animate Turntable
         - Animate Clip Sweep
         - Animate Explode
        """
        dirname = MODEL_PATH / 'solid_bending'
        gui = NastranGUI()
        gui.load_nastran_geometry(dirname / 'solid_bending.bdf')

        data = _animation_data(0, 0, 0)
        data['scale'] = 0.0
        data['default_scale'] = 0.0
        data['phase'] = None
        data['default_phase'] = None
        window = AnimationWindow(data, is_gui=False)
        window.is_gui = True
        window.gui = gui
        window.show()

        for label, mode_key, box_attr, cls in [
            ('Animate Turntable', 'turntable', 'box_turntable', TurntableAnimator),
            ('Animate Clip Sweep', 'clip_sweep', 'box_clip_sweep', ClipSweepAnimator),
            ('Animate Explode', 'explode', 'box_explode', ExplodeSweepAnimator),
        ]:
            assert label in window.animation_types
            assert get_animation_flags(mode_key) == (False, False, False)
            idx = window.animation_types.index(label)
            window.animation_type_edit.setCurrentIndex(idx)
            assert window._animate_type == mode_key
            assert getattr(window, box_attr).isVisible()
            assert not window.box_results.isVisible()
            assert not window.box_deflection.isVisible()
            assert not window.box_scale.isVisible()
            assert not window.box_time.isVisible()
            assert not window.box_trajectory.isVisible()

            # scale == 0.0 and no displacement case must still validate cleanly
            passed, _ = window.on_validate()
            assert passed, f'{label} should validate with scale=0.0'
            animator = window._build_scene_animator()
            assert isinstance(animator, cls)

        # Validation rejects invalid mode-specific inputs
        window.animation_type_edit.setCurrentIndex(
            window.animation_types.index('Animate Turntable'))
        window.turntable_angle_edit.setText('0.0')
        passed, _ = window.on_validate()
        assert not passed
        window.turntable_angle_edit.setText('180.0')
        window.turntable_direction_edit.setCurrentIndex(1)
        passed, _ = window.on_validate()
        assert passed
        anim = window._build_scene_animator()
        assert isinstance(anim, TurntableAnimator)
        assert anim.angle == 180.0 and anim.direction == -1

        window.animation_type_edit.setCurrentIndex(
            window.animation_types.index('Animate Explode'))
        window.explode_factor_edit.setText('-0.5')
        passed, _ = window.on_validate()
        assert not passed
        window.explode_factor_edit.setText('0.75')
        window.explode_axis_edit.setText('z')
        passed, _ = window.on_validate()
        assert passed
        anim = window._build_scene_animator()
        assert isinstance(anim, ExplodeSweepAnimator)
        assert anim.factor == 0.75 and anim.axis == 'z'

        window.close()


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
