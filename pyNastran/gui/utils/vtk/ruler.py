"""
Auto-scaling physical scale bar (1-2-5 nice-number ruler in model units).
"""
from __future__ import annotations
from typing import TYPE_CHECKING

import numpy as np
from vtkmodules.vtkCommonCore import vtkPoints
from vtkmodules.vtkCommonDataModel import vtkCellArray, vtkLine, vtkPolyData
from vtkmodules.vtkRenderingCore import (
    vtkActor2D, vtkCoordinate, vtkPolyDataMapper2D, vtkTextActor,
)

from pyNastran.gui.qt_files.scalar_bar import get_contrast_text_color
from pyNastran.gui.utils.vtk.screen_scale import view_height

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow


_NICE_MANTISSAS = (1.0, 2.0, 5.0, 10.0)


def nice_scale_length(target_length: float) -> float:
    """
    Rounds ``target_length`` to the nearest nice ``1, 2, 5 x 10^n`` value.

    Parameters
    ----------
    target_length : float
        Desired bar length in model units.

    Returns
    -------
    length : float
        Nearest ``1, 2, 5 x 10^n`` value, or ``0.0`` if non-finite or ``<= 0``.
    """
    try:
        val = float(target_length)
    except (TypeError, ValueError):
        return 0.0
    if not np.isfinite(val) or val <= 0.0:
        return 0.0

    exp = np.floor(np.log10(val))
    base = 10.0 ** exp
    frac = val / base
    log_frac = np.log10(frac)
    best_m = min(_NICE_MANTISSAS, key=lambda m: abs(log_frac - np.log10(m)))
    return float(f'{best_m * base:.1g}')


def format_scale_label(length: float, units: str = '') -> str:
    """
    Formats a scale bar length cleanly with optional unit suffix.

    Examples
    --------
    >>> format_scale_label(50.0)
    '50'
    >>> format_scale_label(50.0, 'in')
    '50 in'
    >>> format_scale_label(0.25, 'mm')
    '0.25 mm'
    >>> format_scale_label(10000.0)
    '1e4'
    """
    try:
        val = float(length)
    except (TypeError, ValueError):
        val = 0.0

    units_clean = '' if units is None else str(units).strip()

    if not np.isfinite(val) or val <= 0.0:
        num_str = '0'
    elif 1e-3 <= val < 1e4:
        rounded = round(val)
        if abs(val - rounded) <= 1e-9 * max(1.0, abs(val)):
            num_str = f'{int(rounded)}'
        else:
            num_str = f'{val:.6g}'
    else:
        mantissa_str, exp_str = f'{val:.6e}'.split('e')
        mantissa_str = mantissa_str.rstrip('0').rstrip('.')
        exp_int = int(exp_str)
        num_str = f'{mantissa_str}e{exp_int}'

    if units_clean:
        return f'{num_str} {units_clean}'
    return num_str


def auto_scale_divisions(length: float) -> int:
    """Picks clean engineering divisions for a 1-2-5 nice number (1->5, 2->4, 5->5)"""
    if not np.isfinite(length) or length <= 0.0:
        return 4
    exp = np.floor(np.log10(length))
    mantissa = length / (10.0 ** exp)
    if abs(mantissa - 2.0) < 0.25:
        return 4
    return 5


class Ruler:
    """
    2D VTK physical ruler (scale bar) overlay that auto-scales with camera zoom.

    Draws a horizontal ruler with configurable target width, major/minor
    divisions, and tick labels.  Uses normalized viewport coordinates so the
    ruler stays properly positioned and sized during magnified
    ``vtkRenderLargeImage`` screenshots.
    """
    def __init__(self, gui: MainWindow) -> None:
        self.gui = gui
        self.is_shown: bool = False
        self.units: str = ''
        self.width_fraction: float = 0.30
        self.divisions: int = 0  # 0 = Auto (4 or 5 matching 1-2-5)
        self.current_length: float = 0.0
        self.current_divisions: int = 0
        self.current_label: str = ''

        self.base_font_size: int = 14
        self.base_line_width: float = 2.0
        self.base_tick_height_px: float = 10.0
        self.base_mid_tick_height_px: float = 9.0
        self.base_major_tick_height_px: float = 7.0
        self.base_minor_tick_height_px: float = 4.0
        self.base_margin_y_px: float = 24.0

        # 2D ruler geometry (normalized viewport coordinates)
        self._points = vtkPoints()
        self._lines = vtkCellArray()
        self._polydata = vtkPolyData()
        self._polydata.SetPoints(self._points)
        self._polydata.SetLines(self._lines)

        self._coord = vtkCoordinate()
        self._coord.SetCoordinateSystemToNormalizedViewport()

        self._mapper = vtkPolyDataMapper2D()
        self._mapper.SetInputData(self._polydata)
        self._mapper.SetTransformCoordinate(self._coord)

        self.bar_actor = vtkActor2D()
        self.bar_actor.SetMapper(self._mapper)
        self.bar_actor.PickableOff()
        self.bar_actor.VisibilityOff()

        # Centered label above the bar
        self.text_actor = vtkTextActor()
        self.text_actor.PickableOff()
        self.text_actor.VisibilityOff()
        self.text_actor.GetPositionCoordinate().SetCoordinateSystemToNormalizedViewport()
        text_prop = self.text_actor.GetTextProperty()
        text_prop.SetFontFamilyToArial()
        text_prop.SetFontSize(self.base_font_size)
        text_prop.SetJustificationToCentered()
        text_prop.SetVerticalJustificationToBottom()
        text_prop.BoldOn()
        text_prop.ShadowOn()

        # Pool of additional tick labels (0 and intermediate divisions)
        self._tick_text_actors: list[vtkTextActor] = []

        rend = getattr(gui, 'rend', None)
        if rend is not None:
            add_prop = getattr(rend, 'AddViewProp', None) or getattr(rend, 'AddActor', None)
            if add_prop is not None:
                add_prop(self.bar_actor)
                add_prop(self.text_actor)

        self.set_style()

    def _get_tick_text_actor(self, index: int) -> vtkTextActor:
        """Returns (creating if needed) a pooled vtkTextActor for tick labels"""
        while len(self._tick_text_actors) <= index:
            actor = vtkTextActor()
            actor.PickableOff()
            actor.VisibilityOff()
            actor.GetPositionCoordinate().SetCoordinateSystemToNormalizedViewport()
            prop = actor.GetTextProperty()
            prop.SetFontFamilyToArial()
            prop.SetFontSize(self.base_font_size)
            prop.SetJustificationToCentered()
            prop.SetVerticalJustificationToBottom()
            prop.BoldOff()
            prop.ShadowOn()
            rend = getattr(self.gui, 'rend', None)
            if rend is not None:
                add_prop = getattr(rend, 'AddViewProp', None) or getattr(rend, 'AddActor', None)
                if add_prop is not None:
                    add_prop(actor)
            self._tick_text_actors.append(actor)
        return self._tick_text_actors[index]

    def _hide_actors(self) -> None:
        self.bar_actor.VisibilityOff()
        self.text_actor.VisibilityOff()
        self.bar_actor.Modified()
        self.text_actor.Modified()
        for actor in self._tick_text_actors:
            if actor.GetVisibility():
                actor.VisibilityOff()
                actor.Modified()

    def remove(self) -> None:
        """Removes the scale bar actors from the renderer."""
        rend = getattr(self.gui, 'rend', None)
        if rend is not None:
            remove_prop = getattr(rend, 'RemoveViewProp', None) or getattr(rend, 'RemoveActor', None)
            if remove_prop is not None:
                remove_prop(self.bar_actor)
                remove_prop(self.text_actor)
                for actor in self._tick_text_actors:
                    remove_prop(actor)

    def set_visible(self, show: bool) -> None:
        """Shows or hides the scale bar."""
        self.is_shown = bool(show)
        if self.is_shown:
            self.update()
        else:
            self.current_length = 0.0
            self.current_divisions = 0
            self.current_label = ''
            self._hide_actors()

    def set_units(self, units: str) -> None:
        """Sets the optional unit suffix (e.g., 'in', 'mm', 'm')."""
        self.units = '' if units is None else str(units).strip()
        if self.is_shown:
            self.update()

    def set_options(self, units: str | None=None,
                    width_fraction: float | None=None,
                    divisions: int | None=None,
                    font_size: int | None=None) -> None:
        """Updates ruler units, target width fraction, division count, and font size."""
        if units is not None:
            self.units = str(units).strip()
        if width_fraction is not None:
            self.width_fraction = float(width_fraction)
        if divisions is not None:
            self.divisions = int(divisions)
        if font_size is not None:
            self.base_font_size = int(font_size)
        if self.is_shown:
            self.update()
        else:
            self.set_style()

    def set_style(self) -> None:
        """Updates bar and label color/shadow for background contrast and font size."""
        settings = getattr(self.gui, 'settings', None)
        if settings is not None:
            if settings.use_gradient_background:
                backgrounds = [settings.background_color, settings.background_color2]
            else:
                backgrounds = [settings.background_color]
            color = get_contrast_text_color(backgrounds)
        else:
            color = (0.0, 0.0, 0.0)

        magnify = float(getattr(self.gui, 'screen_scale_magnify', 1.0))
        if not np.isfinite(magnify) or magnify <= 0.0:
            magnify = 1.0

        bar_prop = self.bar_actor.GetProperty()
        bar_prop.SetColor(*color)
        bar_prop.SetLineWidth(self.base_line_width * magnify)

        font_size = max(1, int(round(self.base_font_size * magnify)))
        tick_font_size = max(1, int(round(max(8, self.base_font_size - 2) * magnify)))
        text_prop = self.text_actor.GetTextProperty()
        text_prop.SetColor(*color)
        text_prop.SetShadow(color == (1.0, 1.0, 1.0))
        text_prop.SetFontSize(font_size)

        for actor in self._tick_text_actors:
            prop = actor.GetTextProperty()
            prop.SetColor(*color)
            prop.SetShadow(color == (1.0, 1.0, 1.0))
            prop.SetFontSize(tick_font_size)
            actor.Modified()

        self.bar_actor.Modified()
        self.text_actor.Modified()

    def _compute_y_nv(self, height: int) -> float:
        """Computes the bottom normalized-viewport y coordinate without colliding with a bottom legend."""
        y0 = self.base_margin_y_px / float(height)
        scalar_bar = getattr(self.gui, 'scalar_bar', None)
        if (scalar_bar is not None and
                getattr(scalar_bar, 'is_shown', False) and
                getattr(scalar_bar, 'is_horizontal', False)):
            actor = getattr(scalar_bar, 'scalar_bar', None)
            if actor is not None:
                sb_y = float(actor.GetPosition()[1])
                sb_h = float(actor.GetHeight())
                if sb_y < 0.25:
                    y0 = max(y0, sb_y + sb_h + 12.0 / float(height))
        return y0

    def update(self) -> None:
        """Recomputes scale bar geometry and label for the current camera and viewport."""
        if not self.is_shown:
            self._hide_actors()
            return

        rend = getattr(self.gui, 'rend', None)
        if rend is None:
            self._hide_actors()
            return

        width, height = rend.GetSize()
        if width <= 0 or height <= 0:
            self._hide_actors()
            return

        camera = rend.GetActiveCamera()
        if camera is None:
            self._hide_actors()
            return

        magnify = float(getattr(self.gui, 'screen_scale_magnify', 1.0))
        if not np.isfinite(magnify) or magnify <= 0.0:
            magnify = 1.0

        # During vtkRenderLargeImage, camera view_height is 1/magnify of the full view.
        vh = view_height(camera, xyz=camera.GetFocalPoint()) * magnify
        if not np.isfinite(vh) or vh <= 0.0:
            self._hide_actors()
            return

        world_per_px = vh / float(height)
        target_px = max(80.0, self.width_fraction * float(width))
        bar_len_world = nice_scale_length(target_px * world_per_px)
        if bar_len_world <= 0.0:
            self._hide_actors()
            return

        bar_px = bar_len_world / world_per_px
        max_bar_px = 0.85 * float(width)
        if bar_px > max_bar_px:
            bar_len_world = nice_scale_length(0.5 * target_px * world_per_px)
            if bar_len_world <= 0.0:
                self._hide_actors()
                return
            bar_px = bar_len_world / world_per_px

        ndiv = self.divisions if self.divisions > 0 else auto_scale_divisions(bar_len_world)
        ndiv = max(1, int(ndiv))

        bar_nv_w = bar_px / float(width)
        xc = 0.5
        x0 = xc - 0.5 * bar_nv_w
        x1 = xc + 0.5 * bar_nv_w
        y0 = self._compute_y_nv(height)

        end_tick_nv = self.base_tick_height_px / float(height)
        mid_tick_nv = self.base_mid_tick_height_px / float(height)
        major_tick_nv = self.base_major_tick_height_px / float(height)
        minor_tick_nv = self.base_minor_tick_height_px / float(height)
        text_y = y0 + end_tick_nv + 4.0 / float(height)

        points = self._points
        points.Reset()
        lines = self._lines
        lines.Reset()

        def _add_segment(xa: float, ya: float, xb: float, yb: float) -> None:
            p0 = points.InsertNextPoint(xa, ya, 0.0)
            p1 = points.InsertNextPoint(xb, yb, 0.0)
            line = vtkLine()
            line.GetPointIds().SetId(0, p0)
            line.GetPointIds().SetId(1, p1)
            lines.InsertNextCell(line)

        # baseline
        _add_segment(x0, y0, x1, y0)

        # major division ticks (0..ndiv)
        div_px = bar_px / float(ndiv)
        for i in range(ndiv + 1):
            xi = x0 + (i / float(ndiv)) * bar_nv_w
            if i == 0 or i == ndiv:
                th = end_tick_nv
            elif ndiv % 2 == 0 and i == ndiv // 2:
                th = mid_tick_nv
            else:
                th = major_tick_nv
            _add_segment(xi, y0, xi, y0 + th)

        # minor half-ticks when divisions are wide enough
        if ndiv <= 5 and div_px >= 30.0:
            for i in range(ndiv):
                xm = x0 + ((i + 0.5) / float(ndiv)) * bar_nv_w
                _add_segment(xm, y0, xm, y0 + minor_tick_nv)

        points.Modified()
        lines.Modified()
        self._polydata.Modified()

        label = format_scale_label(bar_len_world, self.units)
        self.current_length = bar_len_world
        self.current_divisions = ndiv
        self.current_label = label
        self.text_actor.SetInput(label)

        # Place full-length label at right end (or centered for 1 division),
        # plus '0' and intermediate tick numbers when spacing allows.
        used_ticks = 0
        if ndiv == 1:
            self.text_actor.SetPosition(xc, text_y)
        else:
            self.text_actor.SetPosition(x1, text_y)
            # '0' label at left end
            t0 = self._get_tick_text_actor(used_ticks)
            t0.SetInput('0')
            t0.SetPosition(x0, text_y)
            t0.VisibilityOn()
            used_ticks += 1

            # intermediate tick labels: step so adjacent labels are >= 45 px apart
            min_label_px = max(45.0, 3.2 * self.base_font_size)
            step = max(1, int(np.ceil(min_label_px / max(1.0, div_px))))
            for i in range(step, ndiv, step):
                if (ndiv - i) * div_px < 0.75 * min_label_px:
                    break
                xi = x0 + (i / float(ndiv)) * bar_nv_w
                val = bar_len_world * (i / float(ndiv))
                ti = self._get_tick_text_actor(used_ticks)
                ti.SetInput(format_scale_label(val))
                ti.SetPosition(xi, text_y)
                ti.VisibilityOn()
                used_ticks += 1

        for idx in range(used_ticks, len(self._tick_text_actors)):
            self._tick_text_actors[idx].VisibilityOff()

        self.set_style()
        self.bar_actor.VisibilityOn()
        self.text_actor.VisibilityOn()
        self.bar_actor.Modified()
        self.text_actor.Modified()
