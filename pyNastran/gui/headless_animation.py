"""
Animated .gif, .mp4, and .webm options for ``headless.save_views(animation=...)``.
"""
from __future__ import annotations
import contextlib
import os
import shutil
import subprocess
import tempfile
import threading
from typing import Any, Optional, TYPE_CHECKING

import numpy as np

from pyNastran.gui.menus.legend.write_gif import (
    IS_IMAGEIO, _get_scale_profile_info, write_gif)
from pyNastran.gui.headless_cases import find_case, get_case_info
from pyNastran.gui.utils.scene_animations import (
    TurntableAnimator, ClipSweepAnimator, ExplodeSweepAnimator)

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow


# supported animation file extensions (.gif uses imageio; .mp4/.webm use ffmpeg)
VIDEO_EXTENSIONS = ('.mp4', '.webm')
ANIMATION_EXTENSIONS = ('.gif',) + VIDEO_EXTENSIONS
VIDEO_CODECS: dict[str, str] = {
    '.mp4': 'libx264',
    '.webm': 'libvpx-vp9',
}

# save_views(animation=...) profiles (see write_gif._get_scale_profile_info)
ANIMATION_PROFILES = (
    '0 to scale', '0 to scale to 0', '-scale to scale', '-scale to scale to -scale',
    '0 to scale to -scale to 0', 'sinusoidal: 0 to scale to -scale to 0',
    'sinusoidal: scale to -scale to scale')

# supported non-displacement scene animation types and aliases
SCENE_ANIMATION_ALIASES: dict[str, str] = {
    'turntable': 'turntable',
    'orbit': 'turntable',
    'clip': 'clip_sweep',
    'clip_sweep': 'clip_sweep',
    'explode': 'explode_sweep',
    'explode_sweep': 'explode_sweep',
}
ANIMATION_TYPES = (
    'scale', 'phase', 'time',
    'turntable', 'orbit', 'clip', 'clip_sweep', 'explode', 'explode_sweep',
)

# save_views(animation=...) options
#   type : None (auto-detect scale/phase/time), 'turntable'/'orbit',
#          'clip'/'clip_sweep', 'explode'/'explode_sweep'
#   profile : the deflection cycle (ANIMATION_PROFILES; not for phase/time/scene)
#   time : the animation length in seconds (time steps: spread over it)
#   fps : frames per second (scale/phase/scene)
#   nrepeat : .gif only; 0 loops forever; n plays n times
#   phase : animate a complex result through 0-360 degrees of phase
#   animate_fringe : scale the fringe with the deflection (scale/phase)
#   icase_disp_end : time steps from icase_disp to this case
#   icase_fringe_end : time steps: the fringe goes from icase to this case
#   delta : time steps: the icase stride (None: the next case with the same title)
#   codec : .mp4/.webm ffmpeg video codec (None -> libx264 / libvpx-vp9)
#   axis : orbit/clip/explode axis ('x'/'y'/'z' or 3-vector; None -> mode default)
#   angle : turntable total orbit angle in degrees (default 360.0)
#   direction : turntable orbit direction (+1 CCW, -1 CW)
#   start, end : clip sweep bounds along axis (None -> model bounds)
#   keep : clip sweep kept side ('>' or '<')
#   clip_mode : clip sweep mode ('cut' or 'elements')
#   show_clip_outlines : show orange clip-plane outline during clip sweep
#   round_trip : sweep 0 -> 1 -> 0 (True) or 0 -> 1 (False) for clip/explode
#   by : explode grouping ('property', 'material', or {name: element_ids})
#   factor : explode max factor (>= 0)
#   labels : show 3D group labels during explode sweep
#   max_groups : max groups allowed for explode sweep
ANIMATION_DEFAULTS: dict[str, Any] = {
    'type': None,
    'profile': 'sinusoidal: 0 to scale to -scale to 0',
    'time': 2.0, 'fps': 15, 'nrepeat': 0,
    'phase': False, 'animate_fringe': False,
    'icase_disp_end': None, 'icase_fringe_end': None, 'delta': None,
    'codec': None,
    # turntable / clip_sweep / explode_sweep options
    'axis': None, 'angle': 360.0, 'direction': 1,
    'start': None, 'end': None, 'keep': '>', 'clip_mode': 'cut',
    'show_clip_outlines': True, 'round_trip': True,
    'by': 'property', 'factor': 0.5, 'labels': True, 'max_groups': 200,
}


def _animation_ext(filename: str) -> str:
    """returns the animation extension (.gif, .mp4, or .webm); other extensions become .gif"""
    ext = os.path.splitext(filename)[1].lower()
    return ext if ext in ANIMATION_EXTENSIONS else '.gif'


def _find_ffmpeg() -> Optional[str]:
    """finds an ffmpeg executable (imageio-ffmpeg first, then PATH)"""
    try:
        import imageio_ffmpeg
        exe = imageio_ffmpeg.get_ffmpeg_exe()
        if exe:
            return exe
    except (ImportError, RuntimeError, OSError):
        pass
    return shutil.which('ffmpeg')


def _check_animation(gui: MainWindow, animation: dict[str, Any],
                     icase: Optional[int], icase_disp: Optional[int],
                     deflection_scale: Optional[float],
                     png_filename: str='') -> dict[str, Any]:
    """
    Checks ``save_views``' animation options (see ``ANIMATION_DEFAULTS``).

    Returns
    -------
    kwargs : dict
        the ``gui.make_gif`` keywords (except the filename and magnify),
        plus optional 'codec' for .mp4/.webm
    """
    ext = _animation_ext(png_filename)
    if ext == '.gif':
        if not IS_IMAGEIO:
            raise RuntimeError('animation requires imageio (pip install imageio)')
    elif _find_ffmpeg() is None:
        raise RuntimeError(
            f'{ext} animation requires imageio-ffmpeg (pip install imageio-ffmpeg) '
            'or ffmpeg on PATH')
    unknown = sorted(set(animation) - set(ANIMATION_DEFAULTS))
    if unknown:
        raise ValueError(f'animation keys {unknown} not in {list(ANIMATION_DEFAULTS)}')
    options = {**ANIMATION_DEFAULTS, **animation}
    time = float(options['time'])
    fps = int(options['fps'])
    nrepeat = int(options['nrepeat'])
    if not np.isfinite(time) or time <= 0.:
        raise ValueError(f'animation time={time} must be > 0')
    if fps < 1 or nrepeat < 0:
        raise ValueError(f'animation fps={fps} must be >= 1 and nrepeat={nrepeat} >= 0')

    raw_type = options['type']
    anim_type = None if raw_type is None else str(raw_type).strip().lower()
    if anim_type is not None and anim_type not in ANIMATION_TYPES:
        raise ValueError(f'animation type={raw_type!r} not in {ANIMATION_TYPES}')

    if anim_type in SCENE_ANIMATION_ALIASES:
        scene_mode = SCENE_ANIMATION_ALIASES[anim_type]
        if scene_mode == 'turntable':
            axis = 'z' if options['axis'] is None else options['axis']
            scene_animator = TurntableAnimator(
                gui, axis=axis,
                angle=options['angle'],
                direction=options['direction'],
            )
        elif scene_mode == 'clip_sweep':
            axis = 'x' if options['axis'] is None else options['axis']
            scene_animator = ClipSweepAnimator(
                gui, axis=axis,
                start=options['start'],
                end=options['end'],
                keep=options['keep'],
                clip_mode=options['clip_mode'],
                show_outlines=options['show_clip_outlines'],
                round_trip=options['round_trip'],
            )
        else:  # explode_sweep
            scene_animator = ExplodeSweepAnimator(
                gui, by=options['by'],
                factor=options['factor'],
                axis=options['axis'],
                labels=options['labels'],
                max_groups=options['max_groups'],
                round_trip=options['round_trip'],
            )
            # validate groups up front before rendering
            scene_animator._resolve_groups()

        kwargs: dict[str, Any] = {
            'scale': 1.0, 'time': time, 'fps': fps, 'nrepeat': nrepeat,
            'icase_fringe': icase, 'icase_disp': None, 'icase_vector': None,
            'animate_scale': False, 'animate_phase': False, 'animate_time': False,
            'animate_fringe': False, 'animate_disp': False, 'animate_vector': False,
            'scene_animator': scene_animator,
        }
        if options['codec'] is not None:
            kwargs['codec'] = str(options['codec'])
        return kwargs

    info = get_case_info(gui)
    if icase_disp is None:
        if icase is None or not info[icase]['is_displacement']:
            raise ValueError('animation requires icase_disp (or a displacement icase)')
        icase_disp = icase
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
    if options['codec'] is not None:
        kwargs['codec'] = str(options['codec'])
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


def _write_video(video_filename: str, png_filenames: list[str],
                 fps: float, codec: Optional[str]=None) -> None:
    """encodes PNG frames into an .mp4 or .webm video with ffmpeg"""
    ffmpeg_exe = _find_ffmpeg()
    if ffmpeg_exe is None:
        ext = os.path.splitext(video_filename)[1].lower()
        raise RuntimeError(
            f'{ext} animation requires imageio-ffmpeg (pip install imageio-ffmpeg) '
            'or ffmpeg on PATH')
    ext = os.path.splitext(video_filename)[1].lower()
    if ext not in VIDEO_CODECS:
        raise ValueError(f'video extension={ext!r} not in {VIDEO_EXTENSIONS}')
    codec = codec or VIDEO_CODECS[ext]
    out_dir = os.path.dirname(os.path.abspath(video_filename))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    duration = 1.0 / float(fps)
    list_filename = os.path.join(os.path.dirname(os.path.abspath(png_filenames[0])),
                                 'frames.txt')
    with open(list_filename, 'w', encoding='utf-8') as list_file:
        for png_filename in png_filenames:
            path = os.path.abspath(png_filename).replace('\\', '/').replace("'", "'\\''")
            list_file.write(f"file '{path}'\n")
            list_file.write(f'duration {duration:.8f}\n')
        last_path = os.path.abspath(png_filenames[-1]).replace('\\', '/').replace("'", "'\\''")
        list_file.write(f"file '{last_path}'\n")

    cmd = [
        ffmpeg_exe, '-y',
        '-f', 'concat', '-safe', '0', '-i', list_filename,
        '-vf', 'pad=ceil(iw/2)*2:ceil(ih/2)*2',
        '-r', f'{float(fps):g}',
        '-c:v', codec,
        '-pix_fmt', 'yuv420p',
    ]
    if ext == '.mp4':
        cmd.extend(['-movflags', '+faststart'])
    elif ext == '.webm' and codec == 'libvpx-vp9':
        cmd.extend(['-b:v', '0', '-crf', '30'])
    cmd.append(video_filename)
    result = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if result.returncode != 0 or not os.path.exists(video_filename):
        stderr = (result.stderr or '').strip()
        raise RuntimeError(f'ffmpeg failed writing {video_filename}: {stderr}')


_ANIMATION_CAPTURE = threading.local()


@contextlib.contextmanager
def capture_animation_frames(frame_dir: str):
    """
    Redirects ``_save_animation`` inside this block to render lossless PNG
    frames into ``frame_dir`` (instead of encoding a single-pane GIF/video).

    Yields a dict populated with ``'frames'`` (sorted PNG paths), ``'time'``,
    ``'nrepeat'``, and ``'codec'``.
    """
    os.makedirs(frame_dir, exist_ok=True)
    prev = getattr(_ANIMATION_CAPTURE, 'state', None)
    state: dict[str, Any] = {'frame_dir': frame_dir, 'frames': []}
    _ANIMATION_CAPTURE.state = state
    try:
        yield state
    finally:
        _ANIMATION_CAPTURE.state = prev


def encode_animation(anim_filename: str, png_filenames: list[str],
                     time: float, nrepeat: int=0,
                     codec: Optional[str]=None) -> None:
    """Encodes PNG frames into a ``.gif``, ``.mp4``, or ``.webm`` animation."""
    if not png_filenames:
        raise RuntimeError(f'no animation frames were rendered for {anim_filename}')
    ext = os.path.splitext(anim_filename)[1].lower()
    if ext == '.gif':
        if not IS_IMAGEIO:
            raise RuntimeError('animation requires imageio (pip install imageio)')
        ok = write_gif(anim_filename, png_filenames, time=float(time),
                       onesided=True, nrepeat=int(nrepeat),
                       delete_images=False, make_gif=True)
        if not ok or not os.path.exists(anim_filename):
            raise RuntimeError(f'the animation {anim_filename} was not written')
        return
    if ext not in VIDEO_EXTENSIONS:
        raise ValueError(f'animation extension={ext!r} not in {ANIMATION_EXTENSIONS}')
    fps = len(png_filenames) / float(time)
    _write_video(anim_filename, png_filenames, fps=fps, codec=codec)


def _save_animation(gui: MainWindow, anim_filename: str, kwargs: dict[str, Any],
                    magnify: int) -> None:
    """writes one .gif, .mp4, or .webm animation (the PNG frames are deleted)"""
    kwargs = dict(kwargs)
    codec = kwargs.pop('codec', None)
    capture = getattr(_ANIMATION_CAPTURE, 'state', None)
    if capture is not None:
        frame_dir = capture['frame_dir']
        stub = os.path.join(frame_dir, 'frame.gif')
        gui.make_gif(stub, magnify=magnify,
                     make_images=True, delete_images=False, make_gif=False,
                     animate_in_gui=False, stop_animation_after_cycle=True, **kwargs)
        pngs = [os.path.join(frame_dir, fname) for fname in os.listdir(frame_dir)
                if fname.startswith('frame_') and fname.endswith('.png')]
        pngs.sort(key=lambda p: int(os.path.splitext(os.path.basename(p))[0].rsplit('_', 1)[-1]))
        if not pngs:
            raise RuntimeError(f'no animation frames were rendered for {anim_filename}')
        capture['frames'] = pngs
        capture['time'] = float(kwargs['time'])
        capture['nrepeat'] = int(kwargs.get('nrepeat', 0))
        capture['codec'] = codec
        return
    if os.path.exists(anim_filename):
        os.remove(anim_filename)
    ext = os.path.splitext(anim_filename)[1].lower()
    if ext == '.gif':
        gui.make_gif(anim_filename, magnify=magnify,
                     make_images=True, delete_images=True, make_gif=True,
                     animate_in_gui=False, stop_animation_after_cycle=True, **kwargs)
        if not os.path.exists(anim_filename):
            # make_gif logs its errors instead of raising
            raise RuntimeError(f'the animation {anim_filename} was not written; see the log')
        return
    if ext not in VIDEO_EXTENSIONS:
        raise ValueError(f'animation extension={ext!r} not in {ANIMATION_EXTENSIONS}')
    with tempfile.TemporaryDirectory() as tmpdir:
        stub = os.path.join(tmpdir, 'frame.gif')
        gui.make_gif(stub, magnify=magnify,
                     make_images=True, delete_images=False, make_gif=False,
                     animate_in_gui=False, stop_animation_after_cycle=True, **kwargs)
        pngs = [os.path.join(tmpdir, fname) for fname in os.listdir(tmpdir)
                if fname.startswith('frame_') and fname.endswith('.png')]
        pngs.sort(key=lambda p: int(os.path.splitext(os.path.basename(p))[0].rsplit('_', 1)[-1]))
        if not pngs:
            raise RuntimeError(f'no animation frames were rendered for {anim_filename}')
        fps = len(pngs) / float(kwargs['time'])
        _write_video(anim_filename, pngs, fps=fps, codec=codec)
