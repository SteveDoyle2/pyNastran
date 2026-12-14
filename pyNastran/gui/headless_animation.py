"""
Animated .gif options for ``headless.save_views(animation=...)``.
"""
from __future__ import annotations
import os
from typing import Any, Optional, TYPE_CHECKING

import numpy as np

from pyNastran.gui.menus.legend.write_gif import IS_IMAGEIO, _get_scale_profile_info
from pyNastran.gui.headless_cases import find_case, get_case_info

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow


# save_views(animation=...) profiles (see write_gif._get_scale_profile_info)
ANIMATION_PROFILES = (
    '0 to scale', '0 to scale to 0', '-scale to scale', '-scale to scale to -scale',
    '0 to scale to -scale to 0', 'sinusoidal: 0 to scale to -scale to 0',
    'sinusoidal: scale to -scale to scale')

# save_views(animation=...) options
#   profile : the deflection cycle (ANIMATION_PROFILES; not for phase/time)
#   time : the gif length in seconds (time steps: spread over it)
#   fps : frames per second (scale/phase)
#   nrepeat : 0 loops forever; n plays n times
#   phase : animate a complex result through 0-360 degrees of phase
#   animate_fringe : scale the fringe with the deflection (scale/phase)
#   icase_disp_end : time steps from icase_disp to this case
#   icase_fringe_end : time steps: the fringe goes from icase to this case
#   delta : time steps: the icase stride (None: the next case with the same title)
ANIMATION_DEFAULTS: dict[str, Any] = {
    'profile': 'sinusoidal: 0 to scale to -scale to 0',
    'time': 2.0, 'fps': 15, 'nrepeat': 0,
    'phase': False, 'animate_fringe': False,
    'icase_disp_end': None, 'icase_fringe_end': None, 'delta': None,
}


def _check_animation(gui: MainWindow, animation: dict[str, Any],
                     icase: Optional[int], icase_disp: Optional[int],
                     deflection_scale: Optional[float]) -> dict[str, Any]:
    """
    Checks ``save_views``' animation options (see ``ANIMATION_DEFAULTS``).

    Returns
    -------
    kwargs : dict
        the ``gui.make_gif`` keywords (except the filename and magnify)
    """
    if not IS_IMAGEIO:
        raise RuntimeError('animation requires imageio (pip install imageio)')
    unknown = sorted(set(animation) - set(ANIMATION_DEFAULTS))
    if unknown:
        raise ValueError(f'animation keys {unknown} not in {list(ANIMATION_DEFAULTS)}')
    options = {**ANIMATION_DEFAULTS, **animation}
    info = get_case_info(gui)
    if icase_disp is None:
        if icase is None or not info[icase]['is_displacement']:
            raise ValueError('animation requires icase_disp (or a displacement icase)')
        icase_disp = icase
    time = float(options['time'])
    fps = int(options['fps'])
    nrepeat = int(options['nrepeat'])
    if not np.isfinite(time) or time <= 0.:
        raise ValueError(f'animation time={time} must be > 0')
    if fps < 1 or nrepeat < 0:
        raise ValueError(f'animation fps={fps} must be >= 1 and nrepeat={nrepeat} >= 0')
    profile = str(options['profile']).lower()
    try:
        _get_scale_profile_info(profile)
    except NotImplementedError:
        raise ValueError(f'animation profile={profile!r} not in {ANIMATION_PROFILES}') from None

    obj, (i, resname) = gui.result_cases[icase_disp]
    scale = obj.get_scale(i, resname) if deflection_scale is None else deflection_scale
    kwargs: dict[str, Any] = {
        'scale': float(scale), 'time': time, 'fps': fps, 'nrepeat': nrepeat,
        'animation_profile': profile,
        'icase_fringe': icase, 'icase_disp': icase_disp, 'icase_vector': None,
        'animate_scale': True, 'animate_phase': False, 'animate_time': False,
        'animate_fringe': bool(options['animate_fringe']) and icase is not None,
        'animate_disp': True, 'animate_vector': False,
    }
    icase_disp_end = options['icase_disp_end']
    if icase_disp_end is not None:
        if options['phase']:
            raise ValueError('use animation phase or icase_disp_end, not both')
        icase_disp_end = find_case(gui, icase_disp_end)
        if icase_disp_end <= icase_disp:
            raise ValueError(f'icase_disp_end={icase_disp_end} must be > icase_disp={icase_disp}')
        delta = options['delta']
        delta = _time_step_delta(gui, icase_disp) if delta is None else int(delta)
        if delta < 1:
            raise ValueError(f'animation delta={delta} must be >= 1')
        kwargs.update({'animate_scale': False, 'animate_time': True,
                       'icase_disp_start': icase_disp, 'icase_disp_end': icase_disp_end,
                       'icase_disp_delta': delta})
        icase_fringe_end = options['icase_fringe_end']
        if icase_fringe_end is not None:
            if icase is None:
                raise ValueError('animation icase_fringe_end requires icase')
            icase_fringe_end = find_case(gui, icase_fringe_end)
            nfringe = len(range(icase, icase_fringe_end + 1, delta))
            ndisp = len(range(icase_disp, icase_disp_end + 1, delta))
            if nfringe != ndisp:
                raise ValueError(f'the fringe has {nfringe} steps and the deflection {ndisp}; '
                                 'icase_fringe_end must give as many as icase_disp_end')
            kwargs.update({'icase_fringe_start': icase, 'icase_fringe_end': icase_fringe_end,
                           'icase_fringe_delta': delta})
    elif options['phase']:
        kwargs.update({'animate_scale': False, 'animate_phase': True})
    return kwargs


def _time_step_delta(gui: MainWindow, icase_disp: int) -> int:
    """
    the icase stride to the next step (mode/time/frequency) of the same result

    Notes
    -----
    The steps of a result share one result object and name (the step is
    the index); the titles differ (they include the mode/time).
    """
    obj0, (unused_i, resname0) = gui.result_cases[icase_disp]
    for icase in sorted(gui.result_cases):
        if icase <= icase_disp:
            continue
        obj, (unused_i, resname) = gui.result_cases[icase]
        if obj is obj0 and resname == resname0:
            return icase - icase_disp
    raise ValueError(f'no later step of the icase_disp={icase_disp} result; pass animation delta')


def _save_animation(gui: MainWindow, gif_filename: str, kwargs: dict[str, Any],
                    magnify: int) -> None:
    """writes one gif with ``gui.make_gif`` (the frames are deleted)"""
    if os.path.exists(gif_filename):
        os.remove(gif_filename)
    gui.make_gif(gif_filename, magnify=magnify,
                 make_images=True, delete_images=True, make_gif=True,
                 animate_in_gui=False, stop_animation_after_cycle=True, **kwargs)
    if not os.path.exists(gif_filename):
        # make_gif logs its errors instead of raising
        raise RuntimeError(f'the animation {gif_filename} was not written; see the log')
