"""
defines:
 - AnimationCallback
"""
from __future__ import annotations
from itertools import cycle
from typing import TYPE_CHECKING
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow


class AnimationCallback:
    """
    http://www.vtk.org/Wiki/VTK/Examples/Python/Animation
    """
    def __init__(self, parent: MainWindow, scales, phases,
                 icases_fringe, icases_disp, icases_vector,
                 animate_fringe, animate_vector,
                 min_value, max_value, animate_trajectory: bool=False,
                 scene_animator=None):
        """
        creates AnimationCallback

        animate_trajectory : bool; default=False
            moves the model along ``parent.trajectory_obj`` (frame i)
        scene_animator : object or None; default=None
            optional scene animator with ``update_frame(iframe)``
        """
        self.parent = parent
        self.timer_count = 0
        self.cycler = cycle(range(len(icases_disp)))

        self.icase_fringe0 = -1
        self.icase_disp0 = -1
        self.icase_vector0 = -1
        self.ncases = len(icases_disp)

        # print(f'animation callback: phases={phases}')
        self.scales = scales
        self.phases = phases
        self.icases_fringe = icases_fringe
        self.icases_disp = icases_disp
        self.icases_vector = icases_vector
        self.animate_fringe = animate_fringe
        self.animate_vector = animate_vector
        self.animate_trajectory = animate_trajectory
        self.scene_animator = scene_animator

        self.min_value = min_value
        self.max_value = max_value
        self.scale_max = max(abs(self.scales.max()), abs(self.scales.min()))
        #self.isteps = isteps

    def execute(self, obj, unused_event):
        """creates the ith frame"""
        unused_iren = obj
        i = self.timer_count % self.ncases
        #j = next(self.cycler)
        icase_fringe = self.icases_fringe[i]
        icase_disp = self.icases_disp[i]
        icase_vector = self.icases_vector[i]
        scale = self.scales[i]
        phase = self.phases[i]
        # no deflection (e.g., a fringe-only time animation): full fringe
        normalized_fringe_scale = scale / self.scale_max if self.scale_max > 0. else 1.
        is_valid = self.parent.animation_update(
            self.icase_fringe0, self.icase_disp0, self.icase_vector0,
            icase_fringe, icase_disp, icase_vector,
            scale, phase,
            self.animate_fringe, self.animate_vector,
            normalized_fringe_scale,
            self.min_value, self.max_value)
        if not is_valid:
            self.parent.stop_animation()
        else:
            if self.animate_trajectory:
                self.parent.trajectory_obj.update_frame(i)
            if self.scene_animator is not None:
                self.scene_animator.update_frame(i)

        self.icase_disp0 = icase_disp
        self.icase_fringe0 = icase_fringe
        self.icase_vector0 = icase_vector

        self.parent.vtk_interactor.Render()
        self.timer_count += 1
