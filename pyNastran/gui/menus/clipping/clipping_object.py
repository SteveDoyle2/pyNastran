"""
defines:
 - ClippingObject

The Clipping menu cuts the model with section planes, so you can see inside
it (e.g., a wing box or a fuselage).  A plane keeps the side its normal
points to and several planes keep the intersection of their kept sides
(e.g., a box).

Modes:
 - 'cut' : the mappers cut the picture on the GPU, slicing through the
   elements (main model, caero, ..., edges, arrows, contour lines)
 - 'elements' : whole elements of the main model are shown/hidden by their
   centroid (like a group); the other geometry is cut

Scripting::

    self.clipping_obj.set_clip_planes(['x>100', 'z<0'])
    self.clipping_obj.set_clip_planes(['0,0,0,0,1,1'], mode='elements')
    self.clipping_obj.clear_clipping()

"""
from __future__ import annotations
from typing import Any, Optional, TYPE_CHECKING

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkFiltersCore import vtkCellCenters

from pyNastran.gui.qt_files.base_gui import BaseGui
from pyNastran.gui.menus.clipping.clip_utils import (
    parse_clip, keep_mask, get_clippable_mappers, add_mapper_planes, remove_mapper_planes)
from pyNastran.gui.menus.clipping.clipping import ClippingWindow
if TYPE_CHECKING:  # pragma: no cover
    from vtkmodules.vtkCommonDataModel import vtkPlane
    from pyNastran.gui.main_window import MainWindow

CLIP_MODES = ('cut', 'elements')


class ClippingObject(BaseGui):
    """defines ClippingObject"""
    def __init__(self, gui: MainWindow):
        """creates ClippingObject"""
        super().__init__(gui)
        self._clipping_window_shown = False
        self._clipping_window: Optional[ClippingWindow] = None

        # all the rows of the menu (on or off), so reopening it shows them
        self.clips: list[str] = []
        self.enabled: list[bool] = []
        self.mode = 'cut'

        # what's currently applied
        self._mapper_planes: list[tuple[Any, vtkPlane]] = []
        # 0-based cells of the main model shown in 'elements' mode; None -> all
        self.ielement_visible: Optional[np.ndarray] = None

    @property
    def active_clips(self) -> list[str]:
        """the planes that are on"""
        return [clip for clip, is_on in zip(self.clips, self.enabled) if is_on]

    @property
    def is_clipped(self) -> bool:
        """is the model cut"""
        return len(self._mapper_planes) > 0 or self.ielement_visible is not None

    def set_font_size(self, font_size: int) -> None:
        """sets the font size for the clipping window"""
        if self._clipping_window_shown:
            self._clipping_window.set_font_size(font_size)

    #---------------------------------------------------------------------------
    # menu
    def set_clipping_menu(self) -> None:
        """opens the Clipping menu (non-modal, so the view stays live)"""
        if self._clipping_window_shown:
            self._clipping_window.activateWindow()
            return
        data = self.get_window_data()
        self._clipping_window = ClippingWindow(data, win_parent=self.gui)
        self._clipping_window.show()
        self._clipping_window_shown = True

    def get_window_data(self) -> dict[str, Any]:
        """the data that fills the Clipping menu"""
        return {
            'font_size': self.gui.settings.font_size,
            'clips': list(self.clips),
            'enabled': list(self.enabled),
            'mode': self.mode,
            'clicked_ok': False,
            'close': False,
        }

    def on_window_closed(self) -> None:
        """called by the window when it closes (the clipping is kept)"""
        self._clipping_window = None
        self._clipping_window_shown = False

    #---------------------------------------------------------------------------
    # geometry used by the menu
    def get_model_bounds(self) -> np.ndarray:
        """
        Gets the bounds of the main model (or of everything that's shown)

        Returns
        -------
        bounds : (6, ) float ndarray
            xmin, xmax, ymin, ymax, zmin, zmax
        """
        gui = self.gui
        grid = getattr(gui, 'grid', None)
        if grid is not None and grid.GetNumberOfPoints() > 0:
            return np.array(grid.GetBounds(), dtype='float64')
        return np.array(gui.rend.ComputeVisiblePropBounds(), dtype='float64')

    def get_view_plane(self) -> tuple[np.ndarray, np.ndarray]:
        """
        Gets a plane through the focal point that faces away from the camera

        The kept side is the far side, so the part of the model between
        the camera and the focal point is cut away.
        """
        camera = self.gui.rend.GetActiveCamera()
        origin = np.array(camera.GetFocalPoint(), dtype='float64')
        normal = np.array(camera.GetDirectionOfProjection(), dtype='float64')
        return origin, normal

    def get_element_centroids(self) -> np.ndarray:
        """
        Gets the centroids of the main model's cells

        Notes
        -----
        The current (possibly deformed) points are used.
        """
        cell_centers = vtkCellCenters()
        cell_centers.SetInputData(self.gui.grid)
        cell_centers.VertexCellsOff()
        cell_centers.Update()
        points = cell_centers.GetOutput().GetPoints()
        if points is None:
            return np.zeros((0, 3), dtype='float64')
        return vtk_to_numpy(points.GetData()).astype('float64')

    #---------------------------------------------------------------------------
    # apply
    def set_clip_planes(self, clips: list[str], mode: str='cut',
                        enabled: Optional[list[bool]]=None,
                        render: bool=True, show_log: bool=True) -> None:
        """
        Cuts the model with section planes

        Parameters
        ----------
        clips : list[str]
            the planes (see ``parse_clip``); 'x>100', 'z<0',
            'ox,oy,oz,nx,ny,nz' (keep the side the normal points to)
        mode : str; default='cut'
            'cut' : slice through the elements (GPU)
            'elements' : show/hide whole elements of the main model by centroid
        enabled : list[bool]; default=None -> all on
            the planes that are on (the off ones are kept for the menu)
        render : bool; default=True
            render the view
        show_log : bool; default=True
            log the command

        Raises
        ------
        ValueError : a plane or the mode is invalid (nothing is changed)
        """
        if mode not in CLIP_MODES:
            raise ValueError(f'mode={mode!r} must be in {CLIP_MODES}')
        clips = [str(clip) for clip in clips]
        for clip in clips:
            parse_clip(clip)  # check them all before changing the view
        if enabled is None:
            enabled = [True] * len(clips)
        enabled = [bool(is_on) for is_on in enabled]
        if len(enabled) != len(clips):
            raise ValueError(f'len(enabled)={len(enabled)} != len(clips)={len(clips)}')

        self._remove_clipping()
        self.clips = clips
        self.enabled = enabled
        self.mode = mode

        active_clips = self.active_clips
        if active_clips:
            gui = self.gui
            is_main = (mode == 'cut')
            mappers = get_clippable_mappers(gui, include_main=is_main)
            self._mapper_planes = add_mapper_planes(mappers, active_clips)
            if mode == 'elements':
                is_kept = keep_mask(self.get_element_centroids(), active_clips)
                self.ielement_visible = np.flatnonzero(is_kept)
                if len(self.ielement_visible) == 0:
                    # an empty view looks like a crash
                    self.gui.log_warning('all the elements are clipped')
                self._repost_group()
        if show_log:
            self.gui.log_command(
                f'self.clipping_obj.set_clip_planes({clips!r}, mode={mode!r}, '
                f'enabled={enabled!r})')
        if render:
            self.gui.Render()

    def clear_clipping(self, render: bool=True, show_log: bool=True) -> None:
        """removes the section planes (and forgets them)"""
        self._remove_clipping()
        self.clips = []
        self.enabled = []
        if show_log:
            self.gui.log_command('self.clipping_obj.clear_clipping()')
        if render:
            self.gui.Render()
        if self._clipping_window_shown:
            self._clipping_window.update_model(self.get_window_data())

    def clear(self) -> None:
        """forgets the planes when a new model is loaded (no render)"""
        # the main mapper is reused, so its planes must be removed; the
        # element mask is rebuilt by the loader, so it isn't re-posted
        remove_mapper_planes(self._mapper_planes)
        self._mapper_planes = []
        self.ielement_visible = None
        self.clips = []
        self.enabled = []
        if self._clipping_window_shown:
            self._clipping_window.update_model(self.get_window_data())

    def _remove_clipping(self) -> None:
        """removes the applied planes/element mask, but remembers the planes"""
        remove_mapper_planes(self._mapper_planes)
        self._mapper_planes = []
        if self.ielement_visible is not None:
            self.ielement_visible = None
            self._repost_group()

    def _repost_group(self) -> None:
        """re-shows the active group, so the element mask is updated"""
        gui = self.gui
        if len(gui.element_ids) == 0:
            return
        group = gui.groups.get(gui.group_active)
        eids = gui.element_ids if group is None else group.element_ids
        gui.show_eids(eids)

    def filter_ids_to_show(self, ids_to_show: np.ndarray) -> np.ndarray:
        """
        Removes the clipped cells from a list of 0-based cells to show

        Notes
        -----
        The GUI re-posts the active group when the result changes, which
        would otherwise re-show the clipped elements.
        """
        if self.ielement_visible is None:
            return ids_to_show
        return np.intersect1d(ids_to_show, self.ielement_visible)

    #---------------------------------------------------------------------------
    # camera near/far clipping range (not section planes)
    def apply_clipping(self, data: dict[str, Any]) -> None:
        """sets the camera clipping range from the Preferences menu"""
        min_clip = data['min_clip']
        max_clip = data['max_clip']
        self.on_update_clipping(min_clip, max_clip)

    def on_update_clipping(self, min_clip: Optional[float]=None,
                           max_clip: Optional[float]=None) -> None:
        """
        Sets the camera's near/far clipping range

        Notes
        -----
        VTK resets the range whenever the camera is reset, so this is
        temporary.  Use ``set_clip_planes`` to cut the model.
        """
        camera = self.gui.GetCamera()
        _min_clip, _max_clip = camera.GetClippingRange()
        if min_clip is None:
            min_clip = _min_clip
        if max_clip is None:
            max_clip = _max_clip
        camera.SetClippingRange(min_clip, max_clip)
        self.gui.log_command(f'self.clipping_obj.on_update_clipping(min_clip={min_clip}, max_clip={max_clip})')
