"""
Non-displacement scene animators shared by the interactive GUI and headless mode:
 - ``sweep_fractions``
 - ``TurntableAnimator`` (camera orbit around focal point)
 - ``ClipSweepAnimator`` (section/clipping plane sweep)
 - ``ExplodeSweepAnimator`` (exploded-view piece translation sweep)

Each animator implements the simple lifecycle::

    animator.setup(nframes)
    for iframe in range(nframes):
        animator.update_frame(iframe)
    animator.reset()
"""
from __future__ import annotations
from typing import Any, Optional, Sequence, TYPE_CHECKING

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkCommonCore import vtkIdList
from vtkmodules.vtkCommonTransforms import vtkTransform
from vtkmodules.vtkFiltersCore import vtkExtractCells
from vtkmodules.vtkRenderingCore import vtkActor, vtkDataSetMapper, vtkProp

from pyNastran.gui.gui_objects.coord_properties import CoordProperties
from pyNastran.gui.menus.clipping.clip_utils import (
    CLIP_MODES, box_corners, clip_to_str, rotation_matrix)
from pyNastran.gui.headless_cases import (
    get_element_centroids, get_group_cells, get_id_groups)
from pyNastran.gui.headless_draw import MAX_EXPLODE_GROUPS, _create_label

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow


_AXIS_VECTORS: dict[str, tuple[float, float, float]] = {
    'x': (1.0, 0.0, 0.0),
    '+x': (1.0, 0.0, 0.0),
    '-x': (-1.0, 0.0, 0.0),
    'y': (0.0, 1.0, 0.0),
    '+y': (0.0, 1.0, 0.0),
    '-y': (0.0, -1.0, 0.0),
    'z': (0.0, 0.0, 1.0),
    '+z': (0.0, 0.0, 1.0),
    '-z': (0.0, 0.0, -1.0),
}


def resolve_axis(axis: str | Sequence[float] | np.ndarray) -> np.ndarray:
    """
    Converts an axis name ('x', 'y', 'z', '+x', '-z', ...) or 3-vector
    into a unit ``(3,)`` float64 ndarray.
    """
    if isinstance(axis, str):
        key = axis.strip().lower()
        if key in _AXIS_VECTORS:
            return np.array(_AXIS_VECTORS[key], dtype='float64')
        # also allow comma/space separated '1, 0, 0'
        words = key.replace(',', ' ').split()
        if len(words) == 3:
            try:
                vec = np.array([float(w) for w in words], dtype='float64')
            except ValueError:
                raise ValueError(f"axis={axis!r} must be 'x', 'y', 'z', or a 3-vector") from None
        else:
            raise ValueError(f"axis={axis!r} must be 'x', 'y', 'z', or a 3-vector")
    else:
        vec = np.asarray(axis, dtype='float64').ravel()
        if vec.shape != (3,):
            raise ValueError(f'axis={axis!r} must be a 3-vector')
    length = float(np.linalg.norm(vec))
    if not np.isfinite(length) or length == 0.0:
        raise ValueError(f'axis={axis!r} must be a non-zero finite 3-vector')
    return vec / length


def sweep_fractions(nframes: int, round_trip: bool=True,
                    periodic: bool=False) -> np.ndarray:
    """
    Computes normalized sweep fractions in ``[0, 1]`` for ``nframes`` frames.

    Parameters
    ----------
    nframes : int
        Number of frames (>= 1).
    round_trip : bool; default=True
        If True, sweeps ``0 -> 1 -> 0``; if False, sweeps ``0 -> 1``.
    periodic : bool; default=False
        If True, omits the duplicate endpoint so the loop is seamless
        (e.g., 360-degree turntable orbit).

    Returns
    -------
    fracs : (nframes,) float64 ndarray
    """
    nframes = int(nframes)
    if nframes < 1:
        raise ValueError(f'nframes={nframes} must be >= 1')
    if nframes == 1:
        return np.array([0.0], dtype='float64')
    if not round_trip:
        return np.linspace(0.0, 1.0, num=nframes, endpoint=not periodic, dtype='float64')
    if nframes == 2:
        return np.array([0.0, 1.0], dtype='float64')
    t = np.linspace(0.0, 2.0, num=nframes, endpoint=not periodic, dtype='float64')
    return 1.0 - np.abs(t - 1.0)


class TurntableAnimator:
    """
    Orbits the active camera around its focal point about an axis.

    Parameters
    ----------
    gui : MainWindow
        The pyNastran GUI instance.
    axis : str or (3,) float; default='z'
        Orbit axis ('x', 'y', 'z', or 3-vector).
    angle : float; default=360.0
        Total orbit angle in degrees (non-zero). When ``abs(angle) == 360.0``,
        the endpoint is omitted so the loop is seamless.
    direction : int; default=1
        +1 for counter-clockwise (right-hand rule), -1 for clockwise.
    """
    def __init__(self, gui: MainWindow,
                 axis: str | Sequence[float] | np.ndarray='z',
                 angle: float=360.0,
                 direction: int=1):
        self.gui = gui
        self.axis = axis
        self._axis_vec = resolve_axis(axis)
        angle = float(angle)
        if not np.isfinite(angle) or angle == 0.0:
            raise ValueError(f'angle={angle} must be a non-zero finite float')
        direction = int(direction)
        if direction not in (-1, 1):
            raise ValueError(f'direction={direction} must be 1 or -1')
        self.angle = angle
        self.direction = direction

        self.is_active = False
        self._camera0: Optional[dict[str, Any]] = None
        self._pos0 = np.zeros(3, dtype='float64')
        self._fp0 = np.zeros(3, dtype='float64')
        self._up0 = np.array([0.0, 0.0, 1.0], dtype='float64')
        self._angles = np.zeros(1, dtype='float64')

    def setup(self, nframes: int) -> None:
        """Saves the initial camera and precomputes frame angles."""
        if self.is_active:
            self.reset()
        camera0 = self.gui.get_camera_data()
        self._camera0 = dict(camera0)
        self._pos0 = np.asarray(camera0['position'], dtype='float64')
        self._fp0 = np.asarray(camera0['focal_point'], dtype='float64')
        self._up0 = np.asarray(camera0['view_up'], dtype='float64')

        periodic = bool(np.isclose(abs(self.angle), 360.0))
        fracs = sweep_fractions(nframes, round_trip=False, periodic=periodic)
        self._angles = self.direction * self.angle * fracs
        self.is_active = True

    def update_frame(self, iframe: int) -> None:
        """Moves the camera to the ``iframe``-th orbit angle."""
        if not self.is_active:
            return
        theta = float(self._angles[int(iframe) % len(self._angles)])
        rot = rotation_matrix(self._axis_vec, theta)
        pos = self._fp0 + rot @ (self._pos0 - self._fp0)
        up = rot @ self._up0

        camera = self.gui.rend.GetActiveCamera()
        camera.SetPosition(*pos)
        camera.SetFocalPoint(*self._fp0)
        camera.SetViewUp(*up)
        camera.OrthogonalizeViewUp()
        self.gui.rend.ResetCameraClippingRange()
        camera.Modified()

    def reset(self) -> None:
        """Restores the saved initial camera."""
        if self.is_active and self._camera0 is not None:
            self.gui.on_set_camera_data(self._camera0, show_log=False)
        self.is_active = False
        self._camera0 = None


class ClipSweepAnimator:
    """
    Sweeps a section/clipping plane across the model.

    Parameters
    ----------
    gui : MainWindow
        The pyNastran GUI instance.
    axis : str or (3,) float; default='x'
        Normal direction along which the plane sweeps ('x', 'y', 'z', or 3-vector).
    start : float or None; default=None
        Starting signed coordinate along ``axis``. None -> model min along ``axis``.
    end : float or None; default=None
        Ending signed coordinate along ``axis``. None -> model max along ``axis``.
    keep : str; default='>'
        Which side of the plane to keep: ``'>'`` (positive normal) or ``'<'`` (negative normal).
    clip_mode : str; default='cut'
        ``'cut'`` (GPU slice through elements) or ``'elements'`` (whole elements by centroid).
    show_outlines : bool; default=True
        Whether to show the orange clip-plane outline during the sweep.
    round_trip : bool; default=True
        If True, sweeps ``start -> end -> start``; if False, ``start -> end``.
    """
    def __init__(self, gui: MainWindow,
                 axis: str | Sequence[float] | np.ndarray='x',
                 start: Optional[float]=None,
                 end: Optional[float]=None,
                 keep: str='>',
                 clip_mode: str='cut',
                 show_outlines: bool=True,
                 round_trip: bool=True):
        self.gui = gui
        self.axis = axis
        self._axis_vec = resolve_axis(axis)
        if start is not None:
            start = float(start)
            if not np.isfinite(start):
                raise ValueError(f'start={start} must be finite')
        if end is not None:
            end = float(end)
            if not np.isfinite(end):
                raise ValueError(f'end={end} must be finite')
        if keep not in ('>', '<'):
            raise ValueError(f"keep={keep!r} must be '>' or '<'")
        if clip_mode not in CLIP_MODES:
            raise ValueError(f'clip_mode={clip_mode!r} must be in {CLIP_MODES}')

        self.start = start
        self.end = end
        self.keep = keep
        self.clip_mode = clip_mode
        self.show_outlines = bool(show_outlines)
        self.round_trip = bool(round_trip)

        self.is_active = False
        self._clip_state0: Optional[tuple[Any, ...]] = None
        self._positions = np.zeros(1, dtype='float64')

    def _default_bounds_along_axis(self) -> tuple[float, float]:
        """Min/max projection of the model along ``self._axis_vec``."""
        grid = getattr(self.gui, 'grid', None)
        if grid is not None and grid.GetNumberOfPoints() > 0:
            xyz = vtk_to_numpy(grid.GetPoints().GetData()).astype('float64')
        else:
            bounds = self.gui.clipping_obj.get_model_bounds()
            xyz = box_corners(bounds)
        proj = xyz @ self._axis_vec
        return float(proj.min()), float(proj.max())

    def setup(self, nframes: int) -> None:
        """Saves current clipping state and precomputes plane positions."""
        if self.is_active:
            self.reset()
        clipping_obj = self.gui.clipping_obj
        self._clip_state0 = (
            list(clipping_obj.clips),
            list(clipping_obj.enabled),
            clipping_obj.mode,
            None if clipping_obj.box is None else clipping_obj.box.copy(),
            clipping_obj.box_axes.copy(),
            clipping_obj.box_origin.copy(),
            clipping_obj.show_outlines,
        )

        start = self.start
        end = self.end
        if start is None or end is None:
            pmin, pmax = self._default_bounds_along_axis()
            if start is None:
                start = pmin
            if end is None:
                end = pmax

        fracs = sweep_fractions(nframes, round_trip=self.round_trip, periodic=False)
        self._positions = start + (end - start) * fracs
        clipping_obj.set_outline_visibility(self.show_outlines, render=False, show_log=False)
        self.is_active = True

    def update_frame(self, iframe: int) -> None:
        """Moves the clip plane to the ``iframe``-th position."""
        if not self.is_active:
            return
        pos = float(self._positions[int(iframe) % len(self._positions)])
        origin = pos * self._axis_vec
        normal = self._axis_vec if self.keep == '>' else -self._axis_vec
        clip_str = clip_to_str(origin, normal)
        self.gui.clipping_obj.set_clip_planes(
            [clip_str], mode=self.clip_mode, render=False, show_log=False)

    def reset(self) -> None:
        """Restores the saved clipping state."""
        if self.is_active and self._clip_state0 is not None:
            clips0, enabled0, mode0, box0, box_axes0, box_origin0, show_outlines0 = self._clip_state0
            clipping_obj = self.gui.clipping_obj
            clipping_obj.set_outline_visibility(show_outlines0, render=False, show_log=False)
            clipping_obj.set_clip_planes(
                clips0, mode=mode0, enabled=enabled0, box=box0,
                box_axes=box_axes0, box_origin=box_origin0,
                render=False, show_log=False)
        self.is_active = False
        self._clip_state0 = None


class ExplodeSweepAnimator:
    """
    Animates an exploded view by sweeping group translations from 0 to ``factor``.

    Parameters
    ----------
    gui : MainWindow
        The pyNastran GUI instance.
    by : str or dict[str, ndarray]; default='property'
        Grouping specification: ``'property'``, ``'material'``, or
        ``{group_name: element_ids}``.
    factor : float; default=0.5
        Maximum explode factor (>= 0).
    axis : str, (3,) float, or None; default=None
        None explodes radially from model center; a direction stacks groups along it.
    labels : bool; default=True
        Whether to show 3D group labels that move with each piece.
    max_groups : int; default=200
        Maximum allowed number of groups.
    round_trip : bool; default=True
        If True, sweeps ``0 -> factor -> 0``; if False, ``0 -> factor``.
    """
    def __init__(self, gui: MainWindow,
                 by: str | dict[str, np.ndarray]='property',
                 factor: float=0.5,
                 axis: Optional[str | Sequence[float] | np.ndarray]=None,
                 labels: bool=True,
                 max_groups: int=MAX_EXPLODE_GROUPS,
                 round_trip: bool=True):
        self.gui = gui
        if not isinstance(by, (str, dict)):
            raise ValueError(f"by={by!r}; use 'property', 'material', or {{name: ids}}")
        factor = float(factor)
        if not np.isfinite(factor) or factor < 0.0:
            raise ValueError(f'factor={factor} must be >= 0')
        max_groups = int(max_groups)
        if max_groups < 1:
            raise ValueError(f'max_groups={max_groups} must be >= 1')

        self.by = by
        self.factor = factor
        self.axis = axis
        self._axis_vec: Optional[np.ndarray] = None if axis is None else resolve_axis(axis)
        self.labels = bool(labels)
        self.max_groups = max_groups
        self.round_trip = bool(round_trip)

        self.is_active = False
        self.fit_bounds: Optional[tuple[float, ...]] = None
        self._actors: list[vtkProp] = []
        self._piece_mappers: list[vtkDataSetMapper] = []
        self._piece_transforms: list[tuple[vtkTransform, np.ndarray]] = []
        self._label_actors: list[tuple[vtkProp, np.ndarray, np.ndarray]] = []
        self._saved_actor_visibility: list[tuple[Any, int]] = []
        self._fracs = np.zeros(1, dtype='float64')

    def _resolve_groups(self) -> dict[str, np.ndarray]:
        if isinstance(self.by, str):
            groups = get_id_groups(self.gui, self.by)
        else:
            groups = {str(key): np.asarray(val, dtype='int64')
                      for key, val in self.by.items()}
        if not groups:
            raise ValueError('explode has no groups')
        if len(groups) > self.max_groups:
            raise ValueError(
                f'{len(groups)} groups > max_groups={self.max_groups}; '
                'merge them or raise max_groups')
        return groups

    def setup(self, nframes: int) -> None:
        """Builds exploded piece actors and transforms once, hiding the assembled model."""
        if self.is_active:
            self.reset()

        gui = self.gui
        groups = self._resolve_groups()
        centroids = get_element_centroids(gui)
        xyz_min, xyz_max = np.array(gui.grid.GetBounds(), dtype='float64').reshape(3, 2).T
        model_center = (xyz_min + xyz_max) / 2.0
        model_size = float(np.linalg.norm(xyz_max - xyz_min)) or 1.0

        group_cells: dict[str, np.ndarray] = {}
        group_centers: dict[str, np.ndarray] = {}
        for group_name, eids in groups.items():
            icells = get_group_cells(gui, np.asarray(eids))
            if len(icells) == 0:
                gui.log.warning(f'group={group_name!r} has no elements in the model; skipping')
                continue
            group_cells[group_name] = icells
            group_centers[group_name] = centroids[icells].mean(axis=0)
        if not group_cells:
            raise ValueError('none of the groups have elements in the model')

        offsets: dict[str, np.ndarray] = {}
        if self._axis_vec is None:
            for group_name, center in group_centers.items():
                offsets[group_name] = self.factor * (center - model_center)
        else:
            direction = self._axis_vec
            order = sorted(group_centers, key=lambda key: float(group_centers[key] @ direction))
            middle = (len(order) - 1) / 2.0
            for rank, group_name in enumerate(order):
                offsets[group_name] = direction * (rank - middle) * self.factor * model_size

        grid_mapper = gui.grid_mapper
        main_prop = gui.geom_actor.GetProperty()
        bounds = np.array([np.inf, -np.inf] * 3, dtype='float64')

        actors: list[vtkProp] = []
        piece_mappers: list[vtkDataSetMapper] = []
        piece_transforms: list[tuple[vtkTransform, np.ndarray]] = []
        label_actors: list[tuple[vtkProp, np.ndarray, np.ndarray]] = []

        for group_name, icells in group_cells.items():
            id_list = vtkIdList()
            id_list.SetNumberOfIds(len(icells))
            for i, icell in enumerate(icells):
                id_list.SetId(i, int(icell))

            extract = vtkExtractCells()
            extract.SetInputData(gui.grid)
            extract.SetCellList(id_list)
            extract.Update()

            offset = offsets[group_name]
            boundsi = np.array(extract.GetOutput().GetBounds(), dtype='float64')
            boundsi[0::2] += offset
            boundsi[1::2] += offset
            bounds[0::2] = np.minimum(bounds[0::2], boundsi[0::2])
            bounds[1::2] = np.maximum(bounds[1::2], boundsi[1::2])

            transform = vtkTransform()

            mapper = vtkDataSetMapper()
            mapper.SetInputConnection(extract.GetOutputPort())
            mapper.SetLookupTable(grid_mapper.GetLookupTable())
            mapper.SetUseLookupTableScalarRange(grid_mapper.GetUseLookupTableScalarRange())
            mapper.SetScalarRange(grid_mapper.GetScalarRange())
            mapper.SetScalarVisibility(grid_mapper.GetScalarVisibility())
            mapper.SetScalarMode(grid_mapper.GetScalarMode())
            mapper.SetColorMode(grid_mapper.GetColorMode())
            mapper.SetInterpolateScalarsBeforeMapping(
                grid_mapper.GetInterpolateScalarsBeforeMapping())

            actor = vtkActor()
            actor.SetMapper(mapper)
            actor.SetUserTransform(transform)
            actor.GetProperty().DeepCopy(main_prop)
            actor.PickableOff()
            gui.rend.AddActor(actor)
            actors.append(actor)
            piece_mappers.append(mapper)
            piece_transforms.append((transform, offset))

            if self.labels:
                center = group_centers[group_name]
                label_actor = _create_label(gui, group_name, center, (0.0, 0.0, 0.0))
                actors.append(label_actor)
                label_actors.append((label_actor, center, offset))

        # Hide non-coord geometry actors (including 'main') and min/max markers
        saved_vis: list[tuple[Any, int]] = []
        geom_props = getattr(gui, 'geometry_properties', {})
        for actor_name, actor in gui.geometry_actors.items():
            if actor_name in geom_props and isinstance(geom_props[actor_name], CoordProperties):
                continue
            saved_vis.append((actor, actor.GetVisibility()))
            actor.VisibilityOff()
        for marker in getattr(gui, 'min_max_actors', []):
            saved_vis.append((marker, marker.GetVisibility()))
            marker.VisibilityOff()

        self.fit_bounds = tuple(float(v) for v in bounds)
        self._actors = actors
        self._piece_mappers = piece_mappers
        self._piece_transforms = piece_transforms
        self._label_actors = label_actors
        self._saved_actor_visibility = saved_vis
        self._fracs = sweep_fractions(nframes, round_trip=self.round_trip, periodic=False)
        self.is_active = True

    def update_frame(self, iframe: int) -> None:
        """Updates piece transforms and label positions for ``iframe``."""
        if not self.is_active:
            return
        grid_mapper = self.gui.grid_mapper
        lut = grid_mapper.GetLookupTable()
        use_lut_range = grid_mapper.GetUseLookupTableScalarRange()
        scalar_range = grid_mapper.GetScalarRange()
        scalar_vis = grid_mapper.GetScalarVisibility()
        scalar_mode = grid_mapper.GetScalarMode()
        color_mode = grid_mapper.GetColorMode()
        for mapper in self._piece_mappers:
            mapper.SetLookupTable(lut)
            mapper.SetUseLookupTableScalarRange(use_lut_range)
            mapper.SetScalarRange(scalar_range)
            mapper.SetScalarVisibility(scalar_vis)
            mapper.SetScalarMode(scalar_mode)
            mapper.SetColorMode(color_mode)

        frac = float(self._fracs[int(iframe) % len(self._fracs)])
        for transform, offset in self._piece_transforms:
            transform.Identity()
            transform.Translate(*(frac * offset))
            transform.Modified()
        for label_actor, center, offset in self._label_actors:
            xyz = center + frac * offset
            label_actor.SetPosition(*xyz)
            label_actor.Modified()
        self.gui.rend.ResetCameraClippingRange()

    def reset(self) -> None:
        """Removes exploded actors and restores original actor visibility."""
        if self.is_active:
            for actor in self._actors:
                self.gui.rend.RemoveActor(actor)
            for actor, vis in self._saved_actor_visibility:
                actor.SetVisibility(vis)
        self._actors = []
        self._piece_mappers = []
        self._piece_transforms = []
        self._label_actors = []
        self._saved_actor_visibility = []
        self.is_active = False
