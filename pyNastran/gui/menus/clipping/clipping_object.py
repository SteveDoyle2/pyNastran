"""
defines:
 - ClippingObject

The Clipping menu cuts the model with section planes, so you can see inside
it (e.g., a wing box or a fuselage).  A plane keeps the side its normal
points to and several planes keep the intersection of their kept sides.
A clip box keeps the inside of a box (drawn as an outline); the box can be
rotated (box_axes) about any axis.

Modes:
 - 'cut' : the mappers cut the picture on the GPU, slicing through the
   elements (main model, caero, ..., edges, arrows, contour lines)
 - 'elements' : whole elements of the main model are shown/hidden by their
   centroid (like a group); the other geometry is cut

Scripting::

    self.clipping_obj.set_clip_planes(['x>100', 'z<0'])
    self.clipping_obj.set_clip_planes(['0,0,0,0,1,1'], mode='elements')
    self.clipping_obj.set_clip_planes([], box=[0., 10., -5., 5., 0., 2.])
    # a box rotated 30 degrees about z, centered at (5, 0, 1)
    R = rotation_matrix([0., 0., 1.], 30.)
    self.clipping_obj.set_clip_planes([], box=[-5., 5., -5., 5., -1., 1.],
                                      box_axes=R, box_origin=[5., 0., 1.])
    self.clipping_obj.clear_clipping()

"""
from __future__ import annotations
from typing import Any, Optional, TYPE_CHECKING

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkCommonDataModel import vtkPlane, vtkPolyData
from vtkmodules.vtkFiltersCore import vtkCellCenters, vtkAppendPolyData, vtkCutter
from vtkmodules.vtkFiltersSources import vtkCubeSource, vtkOutlineSource
from vtkmodules.vtkRenderingCore import vtkActor, vtkPolyDataMapper

from pyNastran.gui.qt_files.base_gui import BaseGui
from pyNastran.gui.menus.clipping.clip_utils import (
    CLIP_MODES, parse_clip, box_clips, box_corners, check_box, keep_mask, get_clippable_mappers,
    add_mapper_planes, remove_mapper_planes, MAX_GPU_PLANES, CpuClip)
from pyNastran.gui.menus.clipping.clipping import ClippingWindow
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow

# the clip plane/box outlines
OUTLINE_COLOR = (1.0, 0.65, 0.0)  # orange
OUTLINE_LINE_WIDTH = 2.0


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
        # xmin, xmax, ymin, ymax, zmin, zmax of the kept box; None -> no box
        self.box: Optional[np.ndarray] = None
        # the box frame: columns are the box x, y, z axes (global frame)
        # and the frame origin; a global point p is at (p - origin) @ axes
        self.box_axes = np.eye(3)
        self.box_origin = np.zeros(3)

        # draw the plane/box outlines (they still clip when they're hidden)
        self.show_outlines = True
        # the box outline (created on first use)
        self._box_source: Optional[vtkOutlineSource] = None
        self._box_actor: Optional[vtkActor] = None
        # the plane outlines (created on first use)
        self._plane_actor: Optional[vtkActor] = None

        # what's currently applied
        self._mapper_planes: list[tuple[Any, vtkPlane]] = []
        # used instead of _mapper_planes for more than MAX_GPU_PLANES planes
        self._cpu_clips: list[CpuClip] = []
        # 0-based cells of the main model shown in 'elements' mode; None -> all
        self.ielement_visible: Optional[np.ndarray] = None

    @property
    def active_clips(self) -> list[str]:
        """the planes that are on, including the 6 box planes"""
        clips = [clip for clip, is_on in zip(self.clips, self.enabled) if is_on]
        if self.box is not None:
            clips.extend(box_clips(self.box, self.box_axes, self.box_origin))
        return clips

    @property
    def is_clipped(self) -> bool:
        """is the model cut"""
        return (len(self._mapper_planes) > 0 or len(self._cpu_clips) > 0 or
                self.ielement_visible is not None)

    @property
    def is_cpu_cut(self) -> bool:
        """
        are there too many planes for the GPU (more than 6), so the
        model is cut on the CPU (slower)
        """
        return len(self._cpu_clips) > 0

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
            'box': None if self.box is None else self.box.tolist(),
            'box_axes': self.box_axes.tolist(),
            'show_outlines': self.show_outlines,
            'box_origin': self.box_origin.tolist(),
            'model_bounds': self.get_model_bounds(self.box_axes, self.box_origin).tolist(),
            'clicked_ok': False,
            'close': False,
        }

    def on_window_closed(self) -> None:
        """called by the window when it closes (the clipping is kept)"""
        self._clipping_window = None
        self._clipping_window_shown = False

    #---------------------------------------------------------------------------
    # geometry used by the menu
    def get_model_bounds(self, axes: Optional[np.ndarray]=None,
                         origin: Optional[np.ndarray]=None) -> np.ndarray:
        """
        Gets the bounds of the main model (or of everything that's shown)

        Parameters
        ----------
        axes : (3, 3) float ndarray; default=None -> global
            the columns are the frame's x, y, z axes
        origin : (3, ) float ndarray; default=None -> (0, 0, 0)
            the frame origin

        Returns
        -------
        bounds : (6, ) float ndarray
            xmin, xmax, ymin, ymax, zmin, zmax in the frame

        Notes
        -----
        In a rotated frame, the main model's points are projected (tight
        bounds); without a model, the corners of the shown props are.
        """
        gui = self.gui
        is_global = axes is None or np.array_equal(axes, np.eye(3))
        is_global = is_global and (origin is None or not np.any(origin))
        grid = getattr(gui, 'grid', None)
        has_points = grid is not None and grid.GetNumberOfPoints() > 0
        if is_global:
            if has_points:
                return np.array(grid.GetBounds(), dtype='float64')
            return np.array(gui.rend.ComputeVisiblePropBounds(), dtype='float64')

        axes = np.asarray(axes, dtype='float64').reshape(3, 3)
        origin = np.zeros(3) if origin is None else np.asarray(origin, dtype='float64')
        if has_points:
            xyz = vtk_to_numpy(grid.GetPoints().GetData()).astype('float64')
        else:
            xyz = box_corners(gui.rend.ComputeVisiblePropBounds())
        local = (xyz - origin) @ axes
        local_min = local.min(axis=0)
        local_max = local.max(axis=0)
        return np.column_stack([local_min, local_max]).ravel()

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
                        box: Optional[list[float] | np.ndarray]=None,
                        box_axes: Optional[np.ndarray | list[list[float]]]=None,
                        box_origin: Optional[np.ndarray | list[float]]=None,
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
        box : (xmin, xmax, ymin, ymax, zmin, zmax); default=None -> no box
            keep the inside of this box (and draw its outline); in the box frame
        box_axes : (3, 3) float ndarray; default=None -> global axes
            the columns are the box x, y, z axes (orthonormal; e.g., from
            ``rotation_matrix``)
        box_origin : (3, ) float ndarray; default=None -> (0, 0, 0)
            the box frame origin in the global frame
        render : bool; default=True
            render the view
        show_log : bool; default=True
            log the command

        Raises
        ------
        ValueError : a plane, the box, or the mode is invalid (nothing is changed)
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
        if box is not None:
            box, box_axes, box_origin = check_box(box, box_axes, box_origin)
        else:
            box_axes = np.eye(3)
            box_origin = np.zeros(3)

        self._remove_clipping()
        self.clips = clips
        self.enabled = enabled
        self.mode = mode
        self.box = box
        self.box_axes = box_axes
        self.box_origin = box_origin
        self._update_outlines()

        active_clips = self.active_clips
        if active_clips:
            gui = self.gui
            is_main = (mode == 'cut')
            mappers = get_clippable_mappers(gui, include_main=is_main)
            if len(active_clips) <= MAX_GPU_PLANES:
                self._mapper_planes = add_mapper_planes(mappers, active_clips)
            else:
                # VTK ignores all the planes past 6, so cut on the CPU
                main_mapper = getattr(gui, 'grid_mapper', None)
                self._cpu_clips = [
                    CpuClip(mapper, active_clips, add_cell_ids=mapper is main_mapper)
                    for mapper in mappers]
            if mode == 'elements':
                # whole elements: the main model isn't cut by the GPU
                is_kept = keep_mask(self.get_element_centroids(), active_clips)
                self.ielement_visible = np.flatnonzero(is_kept)
                if len(self.ielement_visible) == 0:
                    # an empty view looks like a crash
                    self.gui.log_warning('all the elements are clipped')
                self._repost_group()
        if show_log:
            box_str = '' if box is None else f', box={box.tolist()}'
            if box is not None and not np.array_equal(box_axes, np.eye(3)):
                box_str += f', box_axes={box_axes.tolist()}'
            if box is not None and np.any(box_origin):
                box_str += f', box_origin={box_origin.tolist()}'
            self.gui.log_command(
                f'self.clipping_obj.set_clip_planes({clips!r}, mode={mode!r}, '
                f'enabled={enabled!r}{box_str})')
        if render:
            self.gui.Render()

    def clear_clipping(self, render: bool=True, show_log: bool=True) -> None:
        """removes the section planes (and forgets them)"""
        self._remove_clipping()
        self.clips = []
        self.enabled = []
        self.box = None
        self.box_axes = np.eye(3)
        self.box_origin = np.zeros(3)
        self._update_outlines()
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
        for cpu_clip in self._cpu_clips:
            cpu_clip.disconnect()
        self._cpu_clips = []
        self.ielement_visible = None
        self.clips = []
        self.enabled = []
        self.box = None
        self.box_axes = np.eye(3)
        self.box_origin = np.zeros(3)
        self._update_outlines()
        if self._clipping_window_shown:
            self._clipping_window.update_model(self.get_window_data())

    def _remove_clipping(self) -> None:
        """removes the applied planes/element mask, but remembers the planes"""
        remove_mapper_planes(self._mapper_planes)
        self._mapper_planes = []
        for cpu_clip in self._cpu_clips:
            cpu_clip.disconnect()
        self._cpu_clips = []
        if self.ielement_visible is not None:
            self.ielement_visible = None
            self._repost_group()

    def set_outline_visibility(self, is_visible: bool, render: bool=True,
                               show_log: bool=True) -> None:
        """
        Shows/hides the outlines of the clip planes and the box

        The planes/box still clip the model when their outlines are hidden.
        """
        self.show_outlines = bool(is_visible)
        self._update_outlines()
        if show_log:
            self.gui.log_command(
                f'self.clipping_obj.set_outline_visibility({self.show_outlines})')
        if render:
            self.gui.Render()

    def _create_outline_actor(self) -> vtkActor:
        """an orange line actor that isn't clipped or picked"""
        mapper = vtkPolyDataMapper()
        actor = vtkActor()
        actor.SetMapper(mapper)
        actor.PickableOff()
        prop = actor.GetProperty()
        prop.SetColor(*OUTLINE_COLOR)
        prop.SetLineWidth(OUTLINE_LINE_WIDTH)
        prop.LightingOff()
        # not in geometry_actors, so it isn't clipped (or listed in
        # Edit Geometry Properties)
        self.gui.rend.AddActor(actor)
        return actor

    def _update_outlines(self) -> None:
        """draws the box and the planes (or hides them)"""
        self._update_box_actor()
        self._update_plane_actor()

    def _update_box_actor(self) -> None:
        """shows the clip box outline (or hides it if there's no box)"""
        if self.box is None or not self.show_outlines:
            if self._box_actor is not None:
                self._box_actor.VisibilityOff()
            return
        if self._box_actor is None:
            self._box_source = vtkOutlineSource()
            # the corners can be rotated
            self._box_source.SetBoxTypeToOriented()
            self._box_actor = self._create_outline_actor()
            self._box_actor.GetMapper().SetInputConnection(self._box_source.GetOutputPort())
        corners = box_corners(self.box, self.box_axes, self.box_origin)
        self._box_source.SetCorners(corners.ravel().tolist())
        self._box_source.Modified()
        self._box_actor.VisibilityOn()

    def _update_plane_actor(self) -> None:
        """
        Draws where the planes that are on cross the (padded) model bounds

        Notes
        -----
        Each plane's outline is the cut of the model's bounding box (padded
        by 2% of its diagonal), so it's a 3-6 sided polygon around the model.
        """
        plane_clips = [clip for clip, is_on in zip(self.clips, self.enabled) if is_on]
        if not plane_clips or not self.show_outlines:
            if self._plane_actor is not None:
                self._plane_actor.VisibilityOff()
            return
        if self._plane_actor is None:
            self._plane_actor = self._create_outline_actor()

        bounds = self.get_model_bounds()
        pad = 0.02 * np.linalg.norm(bounds[1::2] - bounds[0::2])
        cube = vtkCubeSource()
        cube.SetBounds(*(bounds + np.array([-pad, pad] * 3)))
        append = vtkAppendPolyData()
        for clip in plane_clips:
            origin, normal = parse_clip(clip)
            plane = vtkPlane()
            plane.SetOrigin(*origin)
            plane.SetNormal(*normal)
            cutter = vtkCutter()
            cutter.SetInputConnection(cube.GetOutputPort())
            cutter.SetCutFunction(plane)
            append.AddInputConnection(cutter.GetOutputPort())
        append.Update()
        polydata = vtkPolyData()
        polydata.ShallowCopy(append.GetOutput())
        self._plane_actor.GetMapper().SetInputData(polydata)
        self._plane_actor.VisibilityOn()

    def get_input_algorithm(self, mapper: Any) -> Any:
        """
        Gets the algorithm that feeds a mapper, skipping a CPU clip

        Use this instead of ``mapper.GetInputAlgorithm()`` to rewire a
        mapper's own filter (e.g., the edge filter), or the clip filter
        would be rewired instead.
        """
        for cpu_clip in self._cpu_clips:
            if cpu_clip.mapper is mapper and cpu_clip.input_connection is not None:
                return cpu_clip.input_connection.GetProducer()
        return mapper.GetInputAlgorithm()

    def on_mapper_inputs_changed(self) -> None:
        """
        Puts the CPU clips back after the GUI replaced a mapper's input

        Called when the shown elements change (groups); GPU planes are on
        the mapper, so they don't need this.
        """
        for cpu_clip in self._cpu_clips:
            cpu_clip.refresh()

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
        Posting a group would otherwise re-show the clipped elements.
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
