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
                 scene_animator=None, view_id: int=1):
        """
        creates AnimationCallback

        animate_trajectory : bool; default=False
            moves the model along ``parent.trajectory_obj`` (frame i)
        scene_animator : object or None; default=None
            optional scene animator with ``update_frame(iframe)``
        view_id : int; default=1
            split-view pane ID (1..4) this callback animates
        """
        self.parent = parent
        self.view_id = int(view_id)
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

    def execute(self, obj=None, unused_event=None):
        """creates the ith frame on ``self.view_id``"""
        unused_iren = obj
        parent = self.parent
        mgr = getattr(parent, 'split_view_manager', None)
        swapped = False
        prev_view_id = None
        if mgr is not None and getattr(mgr, '_initialized', False):
            if self.view_id not in mgr.visible_view_ids:
                return
            if mgr.active_view_id != self.view_id:
                prev_view_id = mgr.active_view_id
                mgr._capture_from_gui(mgr.panes[prev_view_id])
                mgr._apply_to_gui(mgr.panes[self.view_id])
                swapped = True

        try:
            i = self.timer_count % self.ncases
            icase_fringe = self.icases_fringe[i]
            icase_disp = self.icases_disp[i]
            icase_vector = self.icases_vector[i]
            scale = self.scales[i]
            phase = self.phases[i]
            # no deflection (e.g., a fringe-only time animation): full fringe
            normalized_fringe_scale = scale / self.scale_max if self.scale_max > 0. else 1.
            is_valid = parent.animation_update(
                self.icase_fringe0, self.icase_disp0, self.icase_vector0,
                icase_fringe, icase_disp, icase_vector,
                scale, phase,
                self.animate_fringe, self.animate_vector,
                normalized_fringe_scale,
                self.min_value, self.max_value)
            if not is_valid:
                parent.stop_animation(view_id=self.view_id)
                return
            if self.animate_trajectory:
                parent.trajectory_obj.update_frame(i)
            if self.scene_animator is not None:
                self.scene_animator.update_frame(i)

            self.icase_disp0 = icase_disp
            self.icase_fringe0 = icase_fringe
            self.icase_vector0 = icase_vector

            parent.vtk_interactor.Render()
            self.timer_count += 1
        finally:
            if swapped:
                mgr._capture_from_gui(mgr.panes[self.view_id])
                mgr._apply_to_gui(mgr.panes[prev_view_id])
