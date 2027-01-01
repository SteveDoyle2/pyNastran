"""
PathProbeObject(BaseGui) controller managing PathProbeWindow and 3D VTK path actors.
"""
from __future__ import annotations
from typing import Any, Optional, Sequence, TYPE_CHECKING

import numpy as np

from pyNastran.gui.plugins.module import Module
from pyNastran.gui.menus.path_probe.path_probe import PathProbeWindow
from pyNastran.gui.utils.path_probe import (
    create_hover_marker_actor,
    draw_path_probe,
    probe_path,
    remove_path_probe_actors,
)

if TYPE_CHECKING:  # pragma: no cover
    from vtkmodules.vtkRenderingCore import vtkActor, vtkProp
    from pyNastran.gui.main_window import MainWindow


class PathProbeObject(Module):
    """Controller for the interactive Path Probe dialog and temporary 3D VTK actors."""
    formats: tuple[str, ...] = ()
    script_methods = ('run_probe', 'clear_path')

    def __init__(self, gui: MainWindow):
        super().__init__(gui)
        self._path_probe_window_shown = False
        self._path_probe_window: Optional[PathProbeWindow] = None
        self.path_actors: list[vtkProp] = []
        self.hover_actor: Optional[vtkActor] = None
        self.last_result: Optional[dict[str, Any]] = None

    def get_tools_checkables(self):
        """Returns the Tools menu entry for Path Probe."""
        tools = [
            ('path_probe', 'Path Probe...', '', None,
             'Probe results along a 2D or 3D surface path',
             self.set_path_probe_menu),
        ]
        return tools, {}

    def set_font_size(self, font_size: int) -> None:
        """Updates the font size for the open Path Probe dialog."""
        if self._path_probe_window_shown and self._path_probe_window is not None:
            self._path_probe_window.set_font_size(font_size)

    def _compute_hover_radius(self) -> float:
        total_len = float(self.last_result.get('total_length', 0.0)) if self.last_result else 0.0
        model_diag = 1.0
        if getattr(self.gui, 'grid', None) is not None and self.gui.grid.GetNumberOfPoints() > 0:
            b = self.gui.grid.GetBounds()
            model_diag = float(np.sqrt((b[1] - b[0]) ** 2 + (b[3] - b[2]) ** 2 + (b[5] - b[4]) ** 2))
        return max(total_len * 0.02, model_diag * 0.01, 1e-4)

    def run_probe(
        self,
        start: Any,
        end: Any,
        icase: Optional[int | str] = None,
        mode: str = '3d_geodesic',
        projection_dir: Optional[Sequence[float] | str] = None,
        npoints: int = 50,
        start_is_node: Optional[bool] = None,
        end_is_node: Optional[bool] = None,
        csv_filename: Optional[str] = None,
        plot_filename: Optional[str] = None,
        draw: bool = True,
    ) -> dict[str, Any]:
        """Runs probe_path and optionally draws the 3D path on gui.rend."""
        result = probe_path(
            self.gui,
            start=start,
            end=end,
            icase=icase,
            mode=mode,
            projection_dir=projection_dir,
            npoints=npoints,
            start_is_node=start_is_node,
            end_is_node=end_is_node,
            csv_filename=csv_filename,
            plot_filename=plot_filename,
        )
        self.last_result = result
        if draw:
            self.clear_path(render=False)
            self.path_actors = draw_path_probe(self.gui, result)
        return result

    def update_hover_marker(self, xyz: Optional[Sequence[float]]) -> None:
        """Creates or moves the 3D hover highlight sphere on gui.rend."""
        rend = getattr(self.gui, 'rend', None)
        if rend is None:
            return
        if self.hover_actor is not None:
            rend.RemoveActor(self.hover_actor)
            self.hover_actor = None

        if xyz is not None:
            radius = self._compute_hover_radius()
            self.hover_actor = create_hover_marker_actor(xyz, radius=radius)
            rend.AddActor(self.hover_actor)

        interactor = getattr(self.gui, 'vtk_interactor', None)
        if interactor is not None:
            interactor.Render()
        else:
            rend.Render()

    def clear_path(self, render: bool = True) -> None:
        """Removes all temporary 3D path and hover actors from gui.rend."""
        actors_to_remove: list[vtkProp] = list(self.path_actors)
        if self.hover_actor is not None:
            actors_to_remove.append(self.hover_actor)
        self.path_actors = []
        self.hover_actor = None
        if actors_to_remove:
            remove_path_probe_actors(self.gui, actors_to_remove, render=render)

    def open_menu(self, exec_dialog: bool = True) -> Optional[PathProbeWindow]:
        """Opens the Path Probe dialog (set exec_dialog=False for non-blocking/testing)."""
        gui = self.gui
        if not hasattr(gui, 'node_ids') or gui.node_ids is None or len(gui.node_ids) == 0:
            gui.log_error('No model has been loaded.')
            return None

        settings = gui.settings
        data = {
            'font_size': settings.font_size,
            'close': False,
        }
        if not self._path_probe_window_shown or self._path_probe_window is None:
            self._path_probe_window = PathProbeWindow(
                data,
                win_parent=gui,
                probe_callback=self.run_probe,
                clear_callback=self.clear_path,
                hover_callback=self.update_hover_marker,
            )
            self._path_probe_window.show()
            self._path_probe_window_shown = True
            if exec_dialog:
                self._path_probe_window.exec_()
        else:
            self._path_probe_window.activateWindow()

        if exec_dialog and data.get('close', False):
            self._path_probe_window = None
            self._path_probe_window_shown = False

        return self._path_probe_window

    def set_path_probe_menu(self) -> None:
        """Menu action entry point to open the Path Probe dialog."""
        self.open_menu(exec_dialog=True)
