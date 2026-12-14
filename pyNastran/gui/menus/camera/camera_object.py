"""
defines:
 - CameraObject

"""
from copy import deepcopy
from typing import Any

from pyNastran.gui.qt_files.base_gui import BaseGui
from pyNastran.gui.menus.camera.camera import CameraWindow


class CameraObject(BaseGui):
    """defines CameraObject"""
    def __init__(self, gui):
        """creates CameraObject"""
        super().__init__(gui)
        #self.gui = gui
        self.cameras = {}
        self._camera_window_shown = False
        self._camera_window = None

    def set_font_size(self, font_size: int) -> None:
        """sets the font size for the camera window"""
        if self._camera_window_shown:
            self._camera_window.set_font_size(font_size)

    def set_camera_menu(self):
        """loads the camera window"""
        #camera = self.gui.rend.GetActiveCamera()
        #position = camera.GetPosition()
        #clip_range = camera.GetClippingRange()
        #focal_point = camera.GetFocalPoint()

        data = {'cameras': self.cameras}
        window = CameraWindow(data, win_parent=self.gui)
        window.show()
        window.exec_()

        if data['clicked_ok']:
            self.cameras = deepcopy(data['cameras'])
            #self._apply_camera(data)
        #self.log_info('position = %s' % str(position))
        #self.log_info('clip_range = %s' % str(clip_range))
        #self.log_info('focal_point = %s' % str(focal_point))

    #def _apply_camera(self, data):
        #name = data['name']
        #self.cameras = deepcopy(data['cameras'])
        #self.on_set_camera(name)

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
        missing = [key for key in ('position', 'focal_point', 'view_up')
                   if key not in camera_data]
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

    def on_set_camera(self, name, show_log=True):
        """see ``set_camera_data`` for arguments"""
        camera_data = self.cameras[name]
        self.on_set_camera_data(camera_data, show_log=show_log)
