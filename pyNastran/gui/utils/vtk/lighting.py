"""
Lighting of the model actors (the Preferences "Lighting" setting)

defines:
 - LIGHTING_MODES
 - is_flat_lighting(lighting, has_fringe)
 - update_actor_lighting(gui)
 - install_lighting_observer(gui)

"""
from __future__ import annotations
from typing import TYPE_CHECKING
if TYPE_CHECKING:  # pragma: no cover
    from vtkmodules.vtkRenderingCore import vtkActor
    from pyNastran.gui.main_window import MainWindow

# shaded : the VTK headlight (shape cues; a fringe darkens on faces that
#          are angled away from the camera, so it no longer matches the legend)
# auto   : flat when a fringe is shown, shaded otherwise
# flat   : no shading; the pixel color is the fringe/group color exactly
LIGHTING_MODES = ('shaded', 'auto', 'flat')


def is_flat_lighting(lighting: str, has_fringe: bool) -> bool:
    """
    Is an actor drawn without lighting?

    Parameters
    ----------
    lighting : str
        'shaded', 'auto', 'flat'
    has_fringe : bool
        is the actor colored by a result (fringe)?

    Returns
    -------
    is_flat : bool
        True: lighting is off (exact colors)
    """
    if lighting == 'flat':
        return True
    if lighting == 'auto':
        return has_fringe
    assert lighting == 'shaded', f'lighting={lighting!r} not in {LIGHTING_MODES}'
    return False


def _set_actor_lighting(actor: vtkActor, is_flat: bool) -> None:
    """sets the lighting flag; only modifies the property on a change"""
    prop = actor.GetProperty()
    is_lit = not is_flat
    if bool(prop.GetLighting()) != is_lit:
        prop.SetLighting(is_lit)


def update_actor_lighting(gui: MainWindow) -> None:
    """
    Applies ``gui.settings.lighting`` to the main model and the group actors

    Notes
    -----
    The fringe is on when ``gui.icase_fringe`` is set and the main mapper
    shows scalars; a group's fringe also needs its own mapper to show
    scalars (use_fringe groups mirror the main mapper).

    TODO: the alternate geometry actors (CAERO, CONM2, ...) keep their own
          lighting; some turn it off on purpose (highlights, patches), so
          they'd need their original flag stored to go back to 'shaded'.
    """
    # grid_mapper/geom_actor are lookups by gui.name that raise a KeyError
    # until a model is loaded (renders happen before that)
    name = getattr(gui, 'name', None)
    settings = getattr(gui, 'settings', None)
    if (settings is None or
            name not in getattr(gui, 'main_grid_mappers', {}) or
            name not in getattr(gui, 'main_geometry_actors', {})):
        return
    grid_mapper = gui.grid_mapper
    geom_actor = gui.geom_actor
    lighting = settings.lighting
    has_main_fringe = (gui.icase_fringe is not None and
                       bool(grid_mapper.GetScalarVisibility()))
    _set_actor_lighting(geom_actor, is_flat_lighting(lighting, has_main_fringe))
    for actor in gui.group_actors.values():
        has_fringe = has_main_fringe and bool(actor.GetMapper().GetScalarVisibility())
        _set_actor_lighting(actor, is_flat_lighting(lighting, has_fringe))


def install_lighting_observer(gui: MainWindow) -> int:
    """
    Updates the actor lighting at the start of every render

    Returns
    -------
    tag : int
        the observer tag on ``gui.rend``

    Notes
    -----
    A render-time observer follows 'auto' through every way the fringe is
    turned on/off (result cases, the legend, groups, scripts) without each
    of them having to call ``update_actor_lighting``.  It only changes a
    property when the flag differs, so it doesn't trigger extra renders.
    """
    return gui.rend.AddObserver(
        'StartEvent', lambda unused_obj, unused_event: update_actor_lighting(gui))
