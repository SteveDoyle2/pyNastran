"""defines the PolygonPickStyle class for freehand polygon picking."""
from __future__ import annotations
from typing import Callable, Optional, TYPE_CHECKING

import numpy as np
from vtkmodules.vtkInteractionStyle import vtkInteractorStyleDrawPolygon

from pyNastran.gui.utils.vtk.gui_utils import add_actors_to_gui
from pyNastran.gui.styles.area_pick_utils import get_actors_by_polygon

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.typing import Actor


class PolygonPickStyle(vtkInteractorStyleDrawPolygon):
    """Picks nodes & elements inside a user-drawn freehand polygon."""
    def __init__(self, parent=None,
                 is_eids: bool=True,
                 is_nids: bool=True,
                 representation: str='wire',
                 name: Optional[str]=None,
                 callback: Optional[Callable]=None,
                 cleanup: bool=True,
                 pick_visible: Optional[bool]=None):
        """Creates the PolygonPickStyle instance."""
        self.DrawPolygonPixelsOn()
        self.AddObserver('LeftButtonPressEvent', self._left_button_press_event)
        self.AddObserver('MouseMoveEvent', self._mouse_move_event)
        self.AddObserver('LeftButtonReleaseEvent', self._left_button_release_event)
        self.AddObserver('RightButtonPressEvent', self.right_button_press_event)
        self.parent = parent
        self.polygon_pick_button = self.parent.actions.get('polygon_pick')
        self.picker_points: list[tuple[int, int]] = []
        self._dragging = False
        self.is_eids = is_eids
        self.is_nids = is_nids
        self.representation = representation
        assert is_eids or is_nids, (
            f'is_eids={is_eids!r} is_nids={is_nids!r}, must not both be False')
        self.callback = callback
        self.cleanup = cleanup
        if pick_visible is None:
            is_vis_fn = getattr(parent, 'is_pick_visible', None)
            pick_visible = bool(is_vis_fn()) if callable(is_vis_fn) else False
        self._pick_visible = bool(pick_visible)
        self.name = name
        assert name is not None
        self.actors: list[Actor] = []

    def _left_button_press_event(self, obj, event) -> None:
        """Starts drawing the polygon."""
        self.OnLeftButtonDown()
        pixel_x, pixel_y = self.parent.vtk_interactor.GetEventPosition()
        self._dragging = True
        self.picker_points = [(int(pixel_x), int(pixel_y))]

    def _mouse_move_event(self, obj, event) -> None:
        """Records polygon vertices while left-dragging."""
        self.OnMouseMove()
        if not self._dragging:
            return
        pixel_x, pixel_y = self.parent.vtk_interactor.GetEventPosition()
        if self.picker_points:
            lx, ly = self.picker_points[-1]
            if (pixel_x - lx) ** 2 + (pixel_y - ly) ** 2 < 4:
                return
        self.picker_points.append((int(pixel_x), int(pixel_y)))

    def _left_button_release_event(self, obj, event) -> None:
        """Finishes the polygon and picks nodes/elements inside it."""
        self.OnLeftButtonUp()
        if not self._dragging:
            return
        self._dragging = False
        pixel_x, pixel_y = self.parent.vtk_interactor.GetEventPosition()
        if not self.picker_points or self.picker_points[-1] != (int(pixel_x), int(pixel_y)):
            self.picker_points.append((int(pixel_x), int(pixel_y)))

        pts = self.picker_points
        self.picker_points = []
        if len(pts) >= 3:
            self._pick_polygon_ids(np.asarray(pts, dtype=np.float64))
        self.parent.vtk_interactor.Render()

    def _pick_polygon_ids(self, polygon: np.ndarray) -> None:
        """Picks nodes/elements inside ``polygon`` (depth or front-face)."""
        gui = self.parent
        actors, eids, nids = get_actors_by_polygon(
            gui, polygon, self.name,
            is_nids=self.is_nids, is_eids=self.is_eids,
            representation=self.representation, add_actors=False,
            pick_visible=self._pick_visible)

        self.actors = actors
        add_actors_to_gui(gui, actors, render=False)

        if self.callback is not None:
            self.callback(eids, nids, self.name)

        if self.polygon_pick_button is not None:
            self.polygon_pick_button.setChecked(False)

        if self.cleanup:
            self.cleanup_observer = self.parent.setup_mouse_buttons(
                mode='default', left_button_down_cleanup=self.cleanup_callback)

    def remove_actors(self) -> None:
        if len(self.actors) == 0:
            return
        for actor in self.actors:
            self.parent.rend.RemoveActor(actor)
        self.actors = []

    def cleanup_callback(self, obj, event) -> None:
        """Removes the highlighted actor on the next left click."""
        self.remove_actors()
        self.parent.vtk_interactor.RemoveObserver(self.cleanup_observer)

    def right_button_press_event(self, obj, event) -> None:
        """Cancels polygon picking."""
        self._dragging = False
        self.picker_points = []
        if self.polygon_pick_button is not None:
            self.polygon_pick_button.setChecked(False)
        self.parent.setup_mouse_buttons(mode='default')
        self.parent.vtk_interactor.Render()
