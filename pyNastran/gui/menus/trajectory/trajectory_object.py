"""
defines:
 - TrajectoryObject

Flies the model along a trajectory in the Animation menu
(Animation Type = 'Animate Trajectory')::

    self.trajectory_obj.load_trajectory('flight.csv', frame='ENU')
    self.trajectory_obj.set_options(vehicle_axes='x aft, y right, z up',
                                    units_scale=12., path_scale=0.01,
                                    camera_mode='Chase')
    self.make_gif(None, 1.0, animate_trajectory=True, icase_fringe=0,
                  animate_disp=False, time=10., fps=10)

"""
from __future__ import annotations
from typing import Any, Optional, TYPE_CHECKING

import numpy as np
from vtkmodules.vtkCommonMath import vtkMatrix4x4

from pyNastran.gui.vtk_common_core import vtkPoints
from pyNastran.gui.vtk_interface import vtkPolyData, vtkCellArray
from pyNastran.gui.vtk_rendering_core import vtkActor, vtkPolyDataMapper
from pyNastran.gui.qt_files.base_gui import BaseGui
from pyNastran.gui.menus.trajectory.trajectory import (
    Trajectory, TrajectoryFrames, VEHICLE_AXES, CAMERA_MODES, read_trajectory_csv,
    build_frames, frame_times, auto_path_scale)
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow

PATH_COLOR = (1.0, 0.85, 0.0)


class TrajectoryObject(BaseGui):
    """the trajectory of the model for the Animation menu"""
    def __init__(self, gui: MainWindow):
        super().__init__(gui)
        self.trajectory: Optional[Trajectory] = None
        self.frames: Optional[TrajectoryFrames] = None

        # options (vehicle_axes/camera_mode/show_path also go in the settings)
        self.vehicle_axes = 'x aft, y right, z up'
        self.units_scale = 1.0
        self.path_scale = 1.0
        self.rotation_point: Optional[np.ndarray] = None  # None: the model center
        self.tstart: Optional[float] = None
        self.tend: Optional[float] = None
        self.camera_mode = 'Fixed'
        self.show_path = True

        self.path_actor: Optional[vtkActor] = None
        self._matrix = vtkMatrix4x4()
        self._moved_actors: list[vtkActor] = []
        self._camera0: Optional[dict[str, Any]] = None
        self._chase_distance = 1.0

    @property
    def is_active(self) -> bool:
        """is the model moved (an animation is running or was stepped)"""
        return len(self._moved_actors) > 0

    #---------------------------------------------------------------------------
    # setup
    def load_trajectory(self, csv_filename: str, frame: str='ENU') -> Trajectory:
        """reads a trajectory csv (see ``read_trajectory_csv``)"""
        self.reset()
        trajectory = read_trajectory_csv(csv_filename, frame=frame)
        self.trajectory = trajectory
        self.tstart = None
        self.tend = None
        if trajectory.ndropped:
            self.log.warning(f'removed {trajectory.ndropped} trajectory points '
                             f'with an altitude < 0')
        self.log.info(f'loaded {trajectory}')
        self.gui.log_command(f'self.trajectory_obj.load_trajectory({csv_filename!r}, '
                             f'frame={frame!r})')
        return trajectory

    def set_options(self, vehicle_axes: Optional[str]=None,
                    units_scale: Optional[float]=None,
                    path_scale: Optional[float]=None,
                    rotation_point: Optional[list[float]]=None,
                    tstart: Optional[float]=None, tend: Optional[float]=None,
                    camera_mode: Optional[str]=None,
                    show_path: Optional[bool]=None) -> None:
        """sets the options (None: unchanged); see the class attributes"""
        if vehicle_axes is not None:
            if vehicle_axes not in VEHICLE_AXES:
                raise ValueError(f'vehicle_axes={vehicle_axes!r} must be in {list(VEHICLE_AXES)}')
            self.vehicle_axes = vehicle_axes
        if camera_mode is not None:
            if camera_mode not in CAMERA_MODES:
                raise ValueError(f'camera_mode={camera_mode!r} must be in {CAMERA_MODES}')
            self.camera_mode = camera_mode
        if units_scale is not None:
            self.units_scale = float(units_scale)
        if path_scale is not None:
            self.path_scale = float(path_scale)
        if rotation_point is not None:
            self.rotation_point = np.asarray(rotation_point, dtype='float64').reshape(3)
        if tstart is not None:
            self.tstart = float(tstart)
        if tend is not None:
            self.tend = float(tend)
        if show_path is not None:
            self.show_path = bool(show_path)
        settings = self.gui.settings
        settings.trajectory_vehicle_axes = self.vehicle_axes
        settings.trajectory_camera_mode = self.camera_mode
        settings.trajectory_show_path = self.show_path

    def vehicle_center_size(self) -> tuple[np.ndarray, float]:
        """the center and diagonal length of the (undeformed) model bounds"""
        xmin, xmax, ymin, ymax, zmin, zmax = self.gui.grid.GetBounds()
        bounds = np.array([[xmin, ymin, zmin], [xmax, ymax, zmax]])
        if not np.all(np.isfinite(bounds)) or np.any(bounds[1] < bounds[0]):
            return np.zeros(3), 1.0
        size = float(np.linalg.norm(bounds[1] - bounds[0]))
        return bounds.mean(axis=0), (size if size > 0. else 1.0)

    def get_rotation_point(self) -> np.ndarray:
        """the rotation point (default: the center of the model)"""
        if self.rotation_point is not None:
            return self.rotation_point
        return self.vehicle_center_size()[0]

    def auto_path_scale(self, ratio: float=20.) -> float:
        """a path scale so the path is ~ratio vehicle lengths across (<= 1)"""
        if self.trajectory is None:
            return 1.0
        size = self.vehicle_center_size()[1]
        return auto_path_scale(self.trajectory, self.units_scale, size, ratio=ratio)

    def setup(self, nframes: int) -> TrajectoryFrames:
        """
        Builds the frames, draws the path and saves the camera (restored by
        ``reset``)
        """
        if self.trajectory is None:
            raise RuntimeError('a trajectory has not been loaded')
        self.reset()
        times = frame_times(self.trajectory, nframes, self.tstart, self.tend)
        frames = build_frames(self.trajectory, times, self.vehicle_axes,
                              self.get_rotation_point(),
                              units_scale=self.units_scale, path_scale=self.path_scale)
        self.frames = frames
        self._camera0 = self.gui.get_camera_data()
        self._chase_distance = 2.5 * self.vehicle_center_size()[1]
        if self.show_path:
            self._add_path_actor(frames.path_xyz)
        self._moved_actors = self._vehicle_actors()
        if self.camera_mode in {'Fixed', 'Track'}:
            self._fit_camera(frames)
        return frames

    def _vehicle_actors(self) -> list[vtkActor]:
        """
        the actors that make up the vehicle (not the path)

        Notes
        -----
        The coordinate systems (gui.axes) aren't moved; they're placed with
        their own UserTransform, which a UserMatrix would replace.
        TODO: move the coordinate systems and labels with the vehicle
        """
        gui = self.gui
        axes = list(gui.axes.values())
        actors = [actor for actor in gui.geometry_actors.values()
                  if all(actor is not axis for axis in axes)]
        for name in ('edge_actor', 'arrow_actor'):
            actor = getattr(gui, name, None)
            if actor is not None:
                actors.append(actor)
        unique = []
        for actor in actors:
            if actor is not self.path_actor and all(actor is not act for act in unique):
                unique.append(actor)
        return unique

    def _add_path_actor(self, path_xyz: np.ndarray) -> None:
        """the flight path as a polyline"""
        points = vtkPoints()
        npoints = len(path_xyz)
        points.SetNumberOfPoints(npoints)
        for i, xyz in enumerate(path_xyz):
            points.SetPoint(i, *xyz)
        lines = vtkCellArray()
        lines.InsertNextCell(npoints)
        for i in range(npoints):
            lines.InsertCellPoint(i)
        poly = vtkPolyData()
        poly.SetPoints(points)
        poly.SetLines(lines)
        mapper = vtkPolyDataMapper()
        mapper.SetInputData(poly)
        actor = vtkActor()
        actor.SetMapper(mapper)
        prop = actor.GetProperty()
        prop.SetColor(*PATH_COLOR)
        prop.SetLineWidth(2.0)
        actor.PickableOff()
        self.gui.rend.AddActor(actor)
        self.path_actor = actor

    def _fit_camera(self, frames: TrajectoryFrames) -> None:
        """zooms to fit the path and the vehicle (keeping the view direction)"""
        size = self.vehicle_center_size()[1]
        xyz = np.vstack([frames.path_xyz, frames.cg_xyz])
        xyz_min = xyz.min(axis=0) - size / 2.
        xyz_max = xyz.max(axis=0) + size / 2.
        bounds = [xyz_min[0], xyz_max[0], xyz_min[1], xyz_max[1], xyz_min[2], xyz_max[2]]
        self.gui.rend.ResetCamera(bounds)

    #---------------------------------------------------------------------------
    # animation
    def update_frame(self, iframe: int) -> None:
        """moves the vehicle (and camera) to the iframe-th frame"""
        frames = self.frames
        if frames is None:
            return
        i = iframe % frames.nframes
        self._matrix.DeepCopy(frames.matrices[i].ravel().tolist())
        for actor in self._moved_actors:
            actor.SetUserMatrix(self._matrix)
            actor.Modified()

        camera = self.gui.rend.GetActiveCamera()
        cg = frames.cg_xyz[i]
        if self.camera_mode == 'Track':
            camera.SetFocalPoint(*cg)
        elif self.camera_mode == 'Chase':
            distance = self._chase_distance
            position = cg - distance * frames.forward[i] + np.array([0., 0., 0.35 * distance])
            camera.SetFocalPoint(*cg)
            camera.SetPosition(*position)
            camera.SetViewUp(0., 0., 1.)
            if camera.GetParallelProjection():
                camera.SetParallelScale(distance / 2.)
        # the model moves, so the near/far planes have to follow it
        self.gui.rend.ResetCameraClippingRange()

    def reset(self) -> None:
        """puts the model (and camera) back and removes the path"""
        for actor in self._moved_actors:
            actor.SetUserMatrix(None)
            actor.Modified()
        self._moved_actors = []
        if self.path_actor is not None:
            self.gui.rend.RemoveActor(self.path_actor)
            self.path_actor = None
        if self._camera0 is not None:
            self.gui.on_set_camera_data(self._camera0, show_log=False)
            self._camera0 = None
        self.frames = None
