"""tests the AnimationWindow (requires qtpy)"""
import os
import unittest

from pyNastran.gui.menus.test.test_gui_menu import UsesQApplication
from pyNastran.gui.menus.legend.animation import AnimationWindow
from pyNastran.gui.gui_objects.displacement_results import DisplacementResults2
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


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
