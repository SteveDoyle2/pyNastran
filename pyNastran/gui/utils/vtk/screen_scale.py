"""
Keeps overlay actors a constant size on the screen while zooming.

Sized as a fraction of the visible view height (not the model size):

 - coordinate systems: ``settings.coord_scale`` x the view height at the
   coord origin
 - scaled point spheres (``set_point_scaling``): the largest radius is
   ``size`` x the view height at the focal point

The coordinate system text is a fixed font size in pixels
(see ``vtk_utils.update_axis_text_size``), so it doesn't need this.
"""
from __future__ import annotations
from typing import Optional, TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:  # pragma: no cover
    from vtkmodules.vtkRenderingCore import vtkCamera
    from pyNastran.gui.main_window import MainWindow


def view_height(camera: vtkCamera, xyz: Optional[np.ndarray]=None) -> float:
    """
    The height of the view in model units at the point ``xyz``

    Parameters
    ----------
    camera : vtkCamera
        the active camera
    xyz : (3,) float ndarray; default=None -> the focal point
        the point to measure at (only matters for a perspective view)

    Returns
    -------
    height : float
        the visible height of the view through ``xyz``

    Notes
    -----
    parallel    : 2 * parallel_scale
    perspective : 2 * depth * tan(view_angle / 2), where depth is the
                  distance from the camera to ``xyz`` along the view direction
    """
    if camera.GetParallelProjection():
        return 2. * camera.GetParallelScale()
    position = np.array(camera.GetPosition())
    if xyz is None:
        depth = camera.GetDistance()
    else:
        direction = np.array(camera.GetDirectionOfProjection())
        depth = abs(np.dot(np.asarray(xyz, dtype='float64') - position, direction))
    half_angle = np.radians(camera.GetViewAngle()) / 2.
    return 2. * depth * np.tan(half_angle)


def _set_if_changed(old: float, new: float) -> bool:
    """is the relative change big enough to update (avoids extra Modified())"""
    return new > 0. and abs(new - old) > 1e-6 * new


def update_screen_scaled_actors(gui: MainWindow) -> None:
    """
    Resizes the coordinate systems and scaled point spheres to the view

    Notes
    -----
    Called at the start of every render.  During a magnified screenshot,
    vtkRenderLargeImage renders tiles with a 1/magnify view, so the
    coordinate systems use ``axes.SetScale(magnify)`` (``scale_coord``) and
    the spheres use ``gui.screen_scale_magnify`` to keep their size
    relative to the image.
    """
    camera = gui.rend.GetActiveCamera()
    coord_scale = gui.settings.coord_scale
    for axes in gui.axes.values():
        transform = axes.GetUserTransform()
        origin = None if transform is None else transform.GetPosition()
        length = coord_scale * view_height(camera, origin)
        if _set_if_changed(axes.GetTotalLength()[0], length):
            axes.SetTotalLength(length, length, length)

    if gui.point_glyphs:
        # the diameters are built with dim_max (see set_point_scaling)
        dim_max = float(gui.settings.dim_max) or 1.0
        magnify = getattr(gui, 'screen_scale_magnify', 1.0)
        scale_factor = magnify * view_height(camera) / dim_max
        for unused_alt_grid, glyph in gui.point_glyphs.values():
            if _set_if_changed(glyph.GetScaleFactor(), scale_factor):
                glyph.SetScaleFactor(scale_factor)

    scale_bar = getattr(gui, 'scale_bar', None)
    if scale_bar is not None and scale_bar.is_shown:
        scale_bar.update()


def install_screen_scale_observer(gui: MainWindow) -> int:
    """
    Updates the screen-scaled actors at the start of every render

    Returns
    -------
    tag : int
        the observer tag on ``gui.rend``
    """
    return gui.rend.AddObserver(
        'StartEvent', lambda unused_obj, unused_event: update_screen_scaled_actors(gui))
