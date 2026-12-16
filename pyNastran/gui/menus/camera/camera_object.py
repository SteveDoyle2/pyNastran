"""
defines:
 - CameraObject

"""
import json
from typing import Any

from pyNastran.gui.qt_files.base_gui import BaseGui
from pyNastran.gui.menus.camera.camera import CameraWindow

REQUIRED_KEYS = ('position', 'focal_point', 'view_up')


class CameraObject(BaseGui):
    """
    The saved camera views (View > Camera View...)

    Scripting::

        self.camera_obj.save_camera('top')       # the current camera
        self.camera_obj.on_set_camera('top')
        self.camera_obj.export_cameras('cameras.json')
        self.camera_obj.import_cameras('cameras.json')

    The views are also saved in the settings file (``camera_views``), so
    they're kept across sessions.
    """
    def __init__(self, gui):
        """creates CameraObject"""
        super().__init__(gui)
        # name -> camera_data (see on_set_camera_data); in menu order
        self.cameras: dict[str, dict[str, Any]] = {}
        self._camera_window_shown = False
        self._camera_window = None

    def set_font_size(self, font_size: int) -> None:
        """sets the font size for the camera window"""
        if self._camera_window_shown:
            self._camera_window.set_font_size(font_size)

    def set_camera_menu(self) -> None:
        """shows the (non-modal) Camera Views menu"""
        if self._camera_window_shown and self._camera_window is not None:
            self._camera_window.update_table()
            self._camera_window.activateWindow()
            self._camera_window.raise_()
            return
        self._camera_window = CameraWindow({}, self, win_parent=self.gui)
        self._camera_window.set_font_size(self.gui.settings.font_size)
        self._camera_window.show()
        self._camera_window_shown = True

    def on_camera_window_closed(self) -> None:
        """the window was closed"""
        self._camera_window_shown = False
        self._camera_window = None

    def next_name(self) -> str:
        """the first unused 'Camera N'"""
        i = len(self.cameras) + 1
        while f'Camera {i}' in self.cameras:
            i += 1
        return f'Camera {i}'

    def save_camera(self, name: str, show_log: bool=True) -> None:
        """saves (or overwrites) a view with the current camera"""
        name = name.strip()
        if not name:
            raise ValueError('the camera name is blank')
        self.cameras[name] = self.get_camera_data()
        if show_log:
            self.gui.log_command(f'self.camera_obj.save_camera({name!r})')

    def delete_camera(self, name: str) -> None:
        """deletes a view"""
        del self.cameras[name]

    def rename_camera(self, old_name: str, new_name: str) -> None:
        """renames a view (keeping its place in the menu)"""
        new_name = new_name.strip()
        if old_name not in self.cameras:
            raise KeyError(f'{old_name!r} is not a camera; names={list(self.cameras)}')
        if new_name == old_name:
            return
        if not new_name:
            raise ValueError('the camera name is blank')
        if new_name in self.cameras:
            raise ValueError(f'{new_name!r} already exists')
        self.cameras = {(new_name if name == old_name else name): data
                        for name, data in self.cameras.items()}

    def move_camera(self, name: str, direction: int) -> None:
        """moves a view up (-1) or down (+1) in the menu (clipped at the ends)"""
        names = list(self.cameras)
        i = names.index(name)
        j = min(max(i + direction, 0), len(names) - 1)
        names.insert(j, names.pop(i))
        self.cameras = {namei: self.cameras[namei] for namei in names}

    def get_cameras_json(self) -> dict[str, dict[str, Any]]:
        """the views with tuples as lists (for ``export_cameras`` and the settings file)"""
        cameras = {name: {key: (list(value) if isinstance(value, (tuple, list)) else value)
                          for key, value in data.items()}
                   for name, data in self.cameras.items()}
        return cameras

    def export_cameras(self, json_filename: str) -> None:
        """writes the views to a json file ({'cameras': {name: camera_data}})"""
        cameras = self.get_cameras_json()
        with open(json_filename, 'w') as json_file:
            json.dump({'cameras': cameras}, json_file, indent=2)

    def import_cameras(self, json_filename: str) -> list[str]:
        """
        Loads views from a json file (written by ``export_cameras``)

        Returns
        -------
        names : list[str]
            the views that were loaded; an existing name is overwritten

        Notes
        -----
        A bare {name: camera_data} dict (no 'cameras' key) is also read.
        Every view is checked before any is added, so a bad file changes
        nothing.
        """
        with open(json_filename, 'r') as json_file:
            data = json.load(json_file)
        cameras = data.get('cameras', data) if isinstance(data, dict) else None
        check_cameras(cameras, json_filename)
        self.cameras.update(cameras)
        self.gui.log_command(f'self.camera_obj.import_cameras({json_filename!r})')
        return list(cameras)

    def set_cameras_from_settings(self, cameras: Any) -> bool:
        """
        Sets the views saved in the settings file (``camera_views``)

        Returns
        -------
        is_loaded : bool
            False if the views are invalid (they're skipped with a warning,
            so a bad settings file doesn't stop the GUI from starting)
        """
        try:
            check_cameras(cameras, 'camera_views')
        except (ValueError, KeyError) as error:
            self.gui.log_warning(f'skipping the saved camera views: {error}')
            return False
        self.cameras = dict(cameras)
        return True

    def get_camera_data(self) -> dict[str, Any]:
        """see ``on_set_camera_data`` for the keys"""
        camera = self.gui.rend.GetActiveCamera()
        camera_data = {
            'position': camera.GetPosition(),
            'focal_point': camera.GetFocalPoint(),
            'view_angle': camera.GetViewAngle(),
            'view_up': camera.GetViewUp(),
            'clip_range': camera.GetClippingRange(),
            'parallel_scale': camera.GetParallelScale(),
            'parallel_proj': bool(camera.GetParallelProjection()),
            'distance': camera.GetDistance(),
        }
        return camera_data

    def on_set_camera_data(self, camera_data: dict[str, Any],
                           show_log: bool=True) -> None:
        """
        Sets the current camera

        Parameters
        ----------
        camera_data : dict[key] : value
            defines the camera; position, focal_point, and view_up are
            required (the rest are optional, so it can be written by hand)
            position : (float, float, float)
                where am I is xyz space
            focal_point : (float, float, float)
                where am I looking
            view_up : (float, float, float)
                up on the screen vector; made perpendicular to the view
                direction
            view_angle : float
                field of view (deg) of the perspective projection
            clip_range : (float, float); default=fit the model
                near/far distances from the camera that are drawn
            parallel_scale : float
                half the window height in model units (parallel projection
                only; it's the zoom)
            parallel_proj : bool / None
                parallel (True) or perspective (False) projection;
                None keeps the current one.  'prallel_proj' (the old,
                misspelled key) is also read.
            distance : float
                distance from the camera to the focal point; it moves the
                position along the view direction

        Notes
        -----
        The old get_camera_data misspelled GetParallelProjection (as
        GetParralelProjection), so it always stored prallel_proj=None and
        a parallel-projection camera came back as perspective.
        """
        missing = [key for key in REQUIRED_KEYS if key not in camera_data]
        if missing:
            raise KeyError(f'camera_data is missing {missing}; keys={list(camera_data)}')
        camera = self.gui.rend.GetActiveCamera()
        camera.SetPosition(camera_data['position'])
        camera.SetFocalPoint(camera_data['focal_point'])
        camera.SetViewUp(camera_data['view_up'])
        camera.OrthogonalizeViewUp()
        if 'view_angle' in camera_data:
            camera.SetViewAngle(camera_data['view_angle'])

        parallel_proj = camera_data.get('parallel_proj', camera_data.get('prallel_proj'))
        if parallel_proj is not None:
            # keeps the preferences menu in sync
            self.gui.settings.set_parallel_projection(bool(parallel_proj), render=False)
        if 'parallel_scale' in camera_data:
            camera.SetParallelScale(camera_data['parallel_scale'])
        if 'distance' in camera_data:
            camera.SetDistance(camera_data['distance'])

        if 'clip_range' in camera_data:
            camera.SetClippingRange(camera_data['clip_range'])
        else:
            self.gui.rend.ResetCameraClippingRange()

        camera.Modified()
        self.gui.vtk_interactor.Render()
        if show_log:
            self.gui.log_command(f'self.on_set_camera_data({camera_data})')

    def on_set_camera(self, name: str, show_log: bool=True) -> None:
        """sets the camera to a saved view (see ``on_set_camera_data``)"""
        camera_data = self.cameras[name]
        self.on_set_camera_data(camera_data, show_log=False)
        if show_log:
            self.gui.log_command(f'self.on_set_camera({name!r})')


def check_cameras(cameras: Any, source: str) -> None:
    """
    Checks a {name: camera_data} dict of views (see ``on_set_camera_data``)

    Parameters
    ----------
    cameras : Any
        the views to check
    source : str
        where the views came from (for the error message)

    Raises
    ------
    ValueError
        cameras is not a dict or a view is not a dict
    KeyError
        a view is missing position, focal_point, or view_up
    """
    if not isinstance(cameras, dict):
        raise ValueError(f'{source!r} does not have a dict of cameras')
    for name, camera_data in cameras.items():
        if not isinstance(camera_data, dict):
            raise ValueError(f'camera {name!r} is not a dict')
        missing = [key for key in REQUIRED_KEYS if key not in camera_data]
        if missing:
            raise KeyError(f'camera {name!r} is missing {missing}')
