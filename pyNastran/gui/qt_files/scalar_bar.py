"""interface to the ScalarBar"""
from __future__ import annotations
from typing import Optional, TYPE_CHECKING
import numpy as np
from vtkmodules.vtkCommonCore import (
    vtkVariant, vtkLookupTable, vtkDataArray, vtkPoints, VTK_FLOAT, VTK_DOUBLE)
from vtkmodules.vtkCommonDataModel import vtkCellArray, vtkPolyData, vtkQuad
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkRenderingCore import (
    vtkActor2D, vtkColorTransferFunction, vtkPolyDataMapper2D,
    vtkTextActor, vtkTextProperty, vtkMapper)
from vtkmodules.vtkRenderingAnnotation import vtkScalarBarActor

from pyNastran.gui.utils.colormaps import colormap_dict, RGB_MAPS, HSV_MAPS
from pyNastran.gui.qt_files.tool_actions import set_vtk_property_to_unicode
from pyNastran.gui import bi_font_file
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.gui_objects.settings import Settings

NCOLORS_DEFAULT = 11
# the legend bar's color resolution for a continuous (not discrete) fringe
NCOLORS_CONTINUOUS = 256
# the legend title is this much bigger than the labels (fixed text size)
TITLE_TO_LABEL_SIZE = 1.25
# the opacity of the (optional) legend background
BACKGROUND_OPACITY = 0.6

class ScalarBar:
    """defines the ScalarBar at the side of the vtk panel"""
    def set_visibility(self, is_visible: bool) -> None:
        """show/hide the scalar bar"""
        #print('is_visible=%s; is_shown=%s' % (is_visible, self.is_shown))
        if is_visible:
            self.VisibilityOn()
        else:
            self.VisibilityOff()

    def VisibilityOn(self):
        """shows the scalar bar"""
        if not self.is_shown:
            self.scalar_bar.VisibilityOn()
            self.scalar_bar.Modified()
            self.is_shown = True
            self.update_range_swatches()

    def VisibilityOff(self):
        """hides the scalar bar"""
        if self.is_shown:
            self.scalar_bar.VisibilityOff()
            self.scalar_bar.Modified()
            self.is_shown = False
            self._hide_range_swatches()

    def __init__(self, settings: Settings):
        """creates the scalar bar"""
        self.settings = settings
        self.is_horizontal = False

        self.scalar_bar = vtkScalarBarActor()
        prop = self.scalar_bar.GetTitleTextProperty()
        set_vtk_property_to_unicode(prop, bi_font_file)

        # these don't work...you have to change the font file
        #prop.BoldOn()
        #prop.ItalicOn()
        #prop.ShadowOn()

        self.color_function = vtkColorTransferFunction()
        # the model's colors when the NaN color is translucent (see model_lookup_table)
        self.lookup_table = vtkLookupTable()
        # does the model's active fringe have a NaN (set by apply_to_mapper)
        self.has_nan = False
        self.set_nan_color(settings.nan_color, settings.nan_opacity)

        self.is_shown = True
        self.colormap = 'jet'
        self.colormap_space = ''  # hsv, rgb
        self.is_low_to_high = True
        self.min_value = 10.
        self.max_value = 20.
        self.nlabels = 11
        self.ncolors = 11
        self.data_format = '%i'
        # the number of colors/discreteness the color function was filled with
        self.color_function_ncolors = NCOLORS_DEFAULT
        self.is_discrete = False
        # the label font size in pixels (None: VTK fits the text to the bar)
        self.text_size: Optional[int] = None
        # compact mode for split-view panes: prevents big numbers/titles from
        # clipping off narrow viewports
        self.compact_mode: bool = False
        self._last_fit_state: Optional[tuple] = None

        # custom above/below range swatches (VTK's built-in swatches are huge
        # squares with fixed padding and no size/gap API)
        self._above_color: Optional[tuple[float, float, float]] = None
        self._below_color: Optional[tuple[float, float, float]] = None
        self._renderer = None
        self._swatch_observer_tag: Optional[int] = None
        self._above_points, self._above_polydata, self.above_swatch_actor = _create_swatch_actor()
        self._below_points, self._below_polydata, self.below_swatch_actor = _create_swatch_actor()
        self.above_text_actor = _create_swatch_text_actor('above')
        self.below_text_actor = _create_swatch_text_actor('below')

        #self.color_function.SetNanColor(0., 0., 0.)
        #self.color_function.SetColorSpaceToLab()
        #self.color_function.SetColorSpaceToRGB()
        #self.scalar_bar.SetDragable(True)
        #self.scalar_bar.SetPickable(True)

        # blue - low
        # red - high
        drange = [10., 20.]
        self.color_function.SetColorSpaceToHSV()
        self.color_function.HSVWrapOff()
        self.color_function.SetRange(*drange)
        self.color_function.AddRGBPoint(drange[0], 0.0, 0.0, 1.0)
        self.color_function.AddRGBPoint(drange[1], 1.0, 0.0, 0.0)

        self.scalar_bar.SetTitle('Title1')

        self.scalar_bar.SetLookupTable(self.color_function)
        #self.scalar_bar.SetNanColor(0., 0., 0.) # RGB color - black
        #self.scalar_bar.SetNanColor(1., 1., 1., 0.) # RGBA color - white

        # old
        #self.scalar_bar.SetHeight(0.9)
        #self.scalar_bar.SetWidth(0.20)  # the width is set first
        #self.scalar_bar.SetPosition(0.77, 0.1)

        # put the scalar bar at the right side
        self.scalar_bar.SetOrientationToVertical()
        self._set_geometry()
        if self.compact_mode:
            self._fit_to_viewport()
        self.update_range_swatches()

        prop_title = vtkTextProperty()
        prop_title.SetFontFamilyToArial()
        #prop_title.ItalicOff()
        prop_title.BoldOn()
        prop_title.ShadowOn()

        prop_label = vtkTextProperty()
        prop_label.BoldOff()
        prop_label.ShadowOn()

        #self.scalar_bar.SetTitleTextProperty(prop_title)
        #self.scalar_bar.SetLabelTextProperty(prop_label)
        self.scalar_bar.SetLabelFormat('%i')

        # allows 0-1 to be nice number when ranging values (gotta pick something)
        self.scalar_bar.SetNumberOfLabels(11)
        self.scalar_bar.SetMaximumNumberOfColors(11)

        #self.scalar_bar.VisibilityOff()  # first load -> scalar bar off
        #self.scalar_bar.ShadowOn()
        #self.scalar_bar.RepositionableOn()
        self.scalar_bar.VisibilityOff()

    def update_color_function(self,
                              min_value, max_value,
                              ncolors: int,
                              colormap: str='jet',
                              colormap_space: str='',
                              is_low_to_high: bool=True,
                              is_discrete: bool=False):
        """updates the color_function (is_discrete: ncolors bands)"""
        # jet - HSV :)
        # jet with RGB is red to blue (not a bad colormap, but not jet)

        # viridis and plasma look good as HSV
        # (not sure on the exact difference, but it probably should be
        #  RGB based on the others)
        #
        # viridis - RGB
        # plasma  - RGB
        # magma   - not HSV, RGB
        # inferno - not HSV, RGB
        ncolors = NCOLORS_DEFAULT if ncolors is None else ncolors
        colormap_space, colormap = get_colormap_space(colormap_space, colormap)

        update_color_function = (
            colormap_space != self.colormap_space or
            is_low_to_high != self.is_low_to_high or
            min_value != self.min_value or
            max_value != self.max_value or
            ncolors != self.color_function_ncolors or
            is_discrete != self.is_discrete or
            colormap != self.colormap # this iss last, so it's faster
        )
        if not update_color_function:
            return

        self.colormap = colormap
        self.colormap_space = colormap_space
        self.is_low_to_high = is_low_to_high
        self.color_function_ncolors = ncolors
        self.is_discrete = is_discrete
        fill_color_function(self.color_function, min_value, max_value, ncolors,
                            colormap, colormap_space, is_low_to_high,
                            is_discrete=is_discrete)

    def update_position(self, is_horizontal: bool=True) -> None:
        """updates if the scalar bar is horizontal/vertical"""
        update_position = is_horizontal is not self.is_horizontal
        if not update_position: # pragma: no cover
            return
        if is_horizontal:
            # put the scalar bar at the top
            self.scalar_bar.SetOrientationToHorizontal()
        else:
            # put the scalar bar at the right side
            self.scalar_bar.SetOrientationToVertical()

        self.is_horizontal = is_horizontal
        self.settings.is_horizontal_scalar_bar = is_horizontal
        self._set_geometry()
        if self.compact_mode:
            self._fit_to_viewport()
        self.update_range_swatches()

    def set_compact_mode(self, compact: bool) -> None:
        """
        Enables/disables viewport-aware compact layout (used in split-view
        panes so long titles and large numbers aren't cut off at the right edge).
        """
        compact = bool(compact)
        if compact == self.compact_mode:
            return
        self.compact_mode = compact
        self._last_fit_state = None
        if not compact:
            self.scalar_bar.SetTextPositionToSucceedScalarBar()
            self.set_text_size(self.text_size)
            self._set_geometry()
            self.update_range_swatches()
        else:
            self._fit_to_viewport(self._renderer)

    def _estimate_max_label_chars(self) -> int:
        """Estimates the character width of the longest formatted tick label."""
        fmt = self.data_format or '%g'
        max_len = 6
        for val in (self.min_value, self.max_value):
            if val is None:
                continue
            try:
                text = fmt % val
            except (TypeError, ValueError):
                text = str(val)
            max_len = max(max_len, len(text.strip()))
        return max_len

    def _fit_to_viewport(self, renderer=None) -> None:
        """
        Adjusts legend width, text position, and font size for narrow/short
        split-view panes so large numbers and titles don't clip off the edge.
        """
        if not self.compact_mode:
            return
        if renderer is None:
            renderer = self._renderer
        if renderer is None:
            return
        vp_w, vp_h = renderer.GetSize()
        if vp_w <= 0 or vp_h <= 0:
            return

        title_text = (self.scalar_bar.GetTitle() or '').strip()
        label_chars = self._estimate_max_label_chars()
        state = (
            vp_w, vp_h, self.is_horizontal, self.text_size,
            self.nlabels, self.settings.legend_length,
            self._above_color is not None, self._below_color is not None,
            len(title_text), label_chars,
        )
        if state == self._last_fit_state:
            return
        self._last_fit_state = state

        length = self.settings.legend_length
        swatch_span = self.settings.legend_swatch_size + self.settings.legend_swatch_gap
        has_above = self._above_color is not None
        has_below = self._below_color is not None

        if self.is_horizontal:
            self.scalar_bar.SetTextPositionToSucceedScalarBar()
            width = min(0.94, max(length, 0.80))
            height = min(0.22, max(0.15, 65.0 / vp_h))
            x = (1.0 - width) / 2.0
            y = 1.0 - 0.02 - height
            d_left = swatch_span * width if has_below else 0.0
            d_right = swatch_span * width if has_above else 0.0
            x += d_left
            width = max(0.1, width - d_left - d_right)
            self.scalar_bar.SetHeight(height)
            self.scalar_bar.SetWidth(width)
            self.scalar_bar.SetPosition(x, y)

            if self.text_size is not None:
                # Fit labels side-by-side without overlapping
                nlab = max(int(self.nlabels or 5), 2)
                avail_per_label = (width * vp_w) / nlab
                max_label_px = int(avail_per_label / max(label_chars * 0.65, 1.0))
                scale = min(1.0, vp_w / 600.0, vp_h / 350.0)
                label_px = max(8, min(self.text_size, max(8, int(round(self.text_size * scale))), max_label_px))
                title_px = max(9, int(round(label_px * TITLE_TO_LABEL_SIZE)))
                self.scalar_bar.GetLabelTextProperty().SetFontSize(label_px)
                self.scalar_bar.GetTitleTextProperty().SetFontSize(title_px)
                self.scalar_bar.GetAnnotationTextProperty().SetFontSize(label_px)
        else:
            # Put tick labels to the LEFT of the bar so large numbers extend
            # inward into the viewport instead of clipping off the right edge.
            self.scalar_bar.SetTextPositionToPrecedeScalarBar()
            base_label_px = self.text_size if self.text_size is not None else 12
            # Estimate pixel width needed for bar + tick labels (and title)
            bar_ratio = max(0.1, min(0.6, float(self.settings.legend_bar_ratio)))
            label_w_px = label_chars * base_label_px * 0.65 + 16.0
            needed_w_px = label_w_px / max(1.0 - bar_ratio, 0.35)
            title_w_px = max(len(title_text), 1) * base_label_px * TITLE_TO_LABEL_SIZE * 0.62 + 12.0
            target_w_px = max(120.0, needed_w_px, min(title_w_px, 0.42 * vp_w))
            width = min(0.42, max(0.20, target_w_px / vp_w))
            height = length
            x = 1.0 - 0.02 - width
            y = (1.0 - height) / 2.0
            if has_below:
                d_bottom = swatch_span * length
                y += d_bottom
                height = max(0.05, height - d_bottom)
            self.scalar_bar.SetHeight(height)
            self.scalar_bar.SetWidth(width)
            self.scalar_bar.SetPosition(x, y)

            if self.text_size is not None:
                box_w_px = width * vp_w
                box_h_px = height * vp_h
                # Fit labels horizontally (in space beside bar) and vertically
                avail_label_w = box_w_px * max(1.0 - bar_ratio, 0.35) - 10.0
                max_by_w = int(avail_label_w / max(label_chars * 0.65, 1.0))
                nlab = max(int(self.nlabels or 5), 2)
                max_by_h = int((box_h_px * 0.78) / (nlab * 1.35))
                label_px = max(8, min(self.text_size, max(8, max_by_w), max(8, max_by_h)))

                max_title_px = int((box_w_px - 6.0) / max(len(title_text) * 0.62, 1.0)) if title_text else self.text_size
                title_px = max(8, min(int(round(label_px * TITLE_TO_LABEL_SIZE)), max(8, max_title_px)))
                self.scalar_bar.GetLabelTextProperty().SetFontSize(label_px)
                self.scalar_bar.GetTitleTextProperty().SetFontSize(title_px)
                self.scalar_bar.GetAnnotationTextProperty().SetFontSize(label_px)

        self.scalar_bar.Modified()

    def _set_geometry(self) -> None:
        """
        Sizes/places the legend from the orientation and settings.legend_length

        Notes
        -----
        The length is the fraction of the window the legend spans (height
        when vertical, width when horizontal); it's centered on that side.
        The width is set first; VTK adjusts the position after it.
        When custom above/below range swatches are active, space is reserved
        so the swatches stay inside the legend's window span.
        """
        length = self.settings.legend_length
        swatch_span = self.settings.legend_swatch_size + self.settings.legend_swatch_gap
        has_above = self._above_color is not None
        has_below = self._below_color is not None
        if self.is_horizontal:
            width = length
            height = 0.15
            x = (1 - width) / 2.
            y = 1 - 0.02 - height
            d_left = swatch_span * length if has_below else 0.0
            d_right = swatch_span * length if has_above else 0.0
            x += d_left
            width = max(0.1, width - d_left - d_right)
        else:
            width = 0.2
            height = length
            x = 1 - 0.01 - width
            y = (1 - height) / 2.
            if has_below:
                d_bottom = swatch_span * length
                y += d_bottom
                height = max(0.05, height - d_bottom)
        self._last_fit_state = None
        self.scalar_bar.SetHeight(height)
        self.scalar_bar.SetWidth(width)
        self.scalar_bar.SetPosition(x, y)
        self.scalar_bar.Modified()

    def set_style(self) -> None:
        """
        Applies the Preferences legend style: text color/shadow, length,
        bar thickness, and background

        Notes
        -----
        The title uses a unicode font file, so bold/italic don't apply, but
        the color and shadow do.  The background is drawn behind the whole
        legend (title, bar and labels) with BACKGROUND_OPACITY.

        With settings.legend_text_color_auto, the text is black on a light
        background and white on a dark one (see ``get_contrast_text_color``);
        a shadow is only drawn on a dark background (it smears black text).
        Call it again when the background changes.
        """
        settings = self.settings
        scalar_bar = self.scalar_bar
        text_color = settings.legend_text_color
        text_shadow = bool(settings.legend_text_shadow)
        if settings.legend_text_color_auto:
            if settings.use_legend_background:
                backgrounds = [settings.legend_background_color]
            elif settings.use_gradient_background:
                backgrounds = [settings.background_color, settings.background_color2]
            else:
                backgrounds = [settings.background_color]
            text_color = get_contrast_text_color(backgrounds)
            text_shadow = text_shadow and text_color == (1., 1., 1.)
        for prop in (scalar_bar.GetTitleTextProperty(),
                     scalar_bar.GetLabelTextProperty(),
                     scalar_bar.GetAnnotationTextProperty()):
            prop.SetColor(*text_color)
            prop.SetShadow(text_shadow)
        scalar_bar.SetBarRatio(settings.legend_bar_ratio)
        scalar_bar.SetDrawBackground(bool(settings.use_legend_background))
        background = scalar_bar.GetBackgroundProperty()
        background.SetColor(*settings.legend_background_color)
        background.SetOpacity(BACKGROUND_OPACITY)
        self._set_geometry()
        if self.compact_mode:
            self._fit_to_viewport()
        self.update_range_swatches()

    def update_title(self, title: str) -> None:
        """Updates the title.  Pads the text so text isn't huge."""
        nchars = len(title)
        if nchars > 10:
            padding = ''
        else:
            nspaces = (10 - nchars) // 2 + nchars % 2
            padding = nspaces * ' '
        self.scalar_bar.SetTitle('%s%s%s' % (padding, title, padding))

    def update_data_format(self,
                           min_value: float, max_value: float,
                           data_format: str,
                           nlabels=None, ncolors=None,
                           is_discrete: bool=False) -> None:
        """updates the data format and number of values/colors"""
        data_format_display, nvalues, ncolors = get_nlabels_ncolors(
            min_value, max_value, data_format, nlabels, ncolors, is_discrete)
        # the legend bar matches the model: bands when discrete, else smooth
        ncolors_bar = ncolors if is_discrete else NCOLORS_CONTINUOUS

        update_data_format = (
            min_value != self.min_value or
            max_value != self.max_value or
            data_format != self.data_format or
            nvalues != self.nlabels or
            ncolors_bar != self.ncolors
        )
        if not update_data_format:
            return

        self.scalar_bar.SetLabelFormat(data_format_display)
        self.scalar_bar.SetNumberOfLabels(nvalues)
        self.scalar_bar.SetMaximumNumberOfColors(ncolors_bar)
        self.data_format = data_format
        self.nlabels = nvalues
        self.ncolors = ncolors_bar

    def set_text_size(self, text_size: Optional[int], magnify: int=1) -> None:
        """
        Sets the legend label font size (the title is 25% bigger)

        Parameters
        ----------
        text_size : int or None
            the label font size in pixels; None/0: VTK fits the text to the
            bar (the old behavior; the text can get very big or very small)
        magnify : int; default=1
            screenshot magnification (the font is in screen pixels, so it's
            scaled with the image)

        Notes
        -----
        vtkScalarBarActor normally sizes its text to fill the bar, so the
        size depends on the title length, the window size, and the bar
        orientation.  UnconstrainedFontSize uses the text property's size.

        TODO: a fixed-size title wider than the space right of the bar runs
              off the window (long titles in small images); it could shrink
              to fit the render window width.
        """
        text_size = None if not text_size else int(text_size)
        self.text_size = text_size
        self._last_fit_state = None
        scalar_bar = self.scalar_bar
        if text_size is None:
            scalar_bar.UnconstrainedFontSizeOff()
        else:
            scalar_bar.UnconstrainedFontSizeOn()
            label_size = text_size * magnify
            title_size = int(round(text_size * TITLE_TO_LABEL_SIZE)) * magnify
            scalar_bar.GetLabelTextProperty().SetFontSize(label_size)
            scalar_bar.GetTitleTextProperty().SetFontSize(title_size)
            scalar_bar.GetAnnotationTextProperty().SetFontSize(label_size)
        if self.compact_mode and magnify == 1:
            self._fit_to_viewport()
        scalar_bar.Modified()

    def update(self, title: str,
               min_value: float,
               max_value: float,
               data_format: str,
               nlabels=None,
               labelsize=None,
               ncolors=None,
               colormap: str='jet',
               colormap_space: str='',  # hsv, rgb
               is_low_to_high: bool=True,
               is_horizontal: bool=True,
               is_shown: bool=True,
               labels: dict[int, str] | None=None):
        """
        updates the scalar bar

        labels : dict[int, str]; default=None
            string (categorical) result: each code is annotated with its
            label and the numeric tick labels are hidden
        """
        #self.set_visibility(is_shown)
        settings: Settings = self.settings

        nlabels = None if nlabels == -1 else nlabels
        labelsize = None if labelsize == -1 else labelsize
        ncolors = None if ncolors == -1 else ncolors
        colormap = settings.colormap if colormap == '' else colormap
        is_discrete = settings.is_discrete_colors

        if self.color_function.GetIndexedLookup():
            # the last result was categorical (update_labels replaced the
            # colormap points), so the color function must be refilled
            self.color_function.IndexedLookupOff()
            self.color_function_ncolors = -1

        # the model and the legend bar get the same number of bands
        unused_format, unused_nvalues, ncolors_model = get_nlabels_ncolors(
            min_value, max_value, '%g' if data_format is None else data_format,
            nlabels, ncolors, is_discrete)
        self.update_color_function(min_value, max_value, ncolors_model,
                                   colormap=colormap, colormap_space=colormap_space,
                                   is_low_to_high=is_low_to_high, is_discrete=is_discrete)
        # the result's Label Size, else the Preferences legend text size
        self.set_text_size(labelsize if labelsize else settings.legend_text_size)

        self.update_position(is_horizontal=is_horizontal)

        #if 0:
            #self.color_function.SetRange(min_value, max_value)
            #self.color_function.Update()

            #scalar_range = self.grid.GetScalarRange()
            #print('scalar_range', scalar_range)
            #self.grid_mapper.SetScalarRange(scalar_range)
            #self.grid_mapper.SetScalarRange(min_value, max_value)
            #self.grid_mapper.SetScalarRange(max_value, min_value)
            #self.grid_mapper.Update()

        #self.scalar_bar.SetLookupTable(self.color_function)
        self.update_title(title)
        if data_format is not None:
            # None is RealGridPointForces
            self.update_data_format(min_value, max_value, data_format,
                                    nlabels=nlabels, ncolors=ncolors,
                                    is_discrete=is_discrete)

        self.update_labels(labels, min_value, max_value)
        # a categorical legend has no range, so no above/below swatches
        is_numeric = not self.color_function.GetIndexedLookup()
        self.set_out_of_range_colors(
            settings.above_range_color if settings.use_above_range_color and is_numeric else None,
            settings.below_range_color if settings.use_below_range_color and is_numeric else None)
        self.min_value = min_value
        self.max_value = max_value
        self.update_lookup_table()

        self.set_visibility(is_shown)
        if self.compact_mode:
            self._last_fit_state = None
            self._fit_to_viewport()
        self.scalar_bar.Modified()

    def set_nan_color(self, color: tuple[float, float, float], opacity: float=1.0) -> None:
        """
        Sets the color of values without a value (NaN) on the fringe

        Notes
        -----
        With opacity < 1, the color function isn't opaque, so VTK draws the
        model in its translucent pass (the NaN cells blend / disappear).
        """
        self.color_function.SetNanColor(*color)
        self.color_function.SetNanOpacity(opacity)
        self.update_lookup_table()

    @property
    def model_lookup_table(self) -> vtkColorTransferFunction | vtkLookupTable:
        """
        The lookup table of the model's fringe: the legend's color function,
        or a vtkLookupTable sampled from it when the NaN opacity is < 1 and
        the fringe has a NaN

        Notes
        -----
        VTK ignores a vtkColorTransferFunction's NaN opacity when it colors
        surfaces; a vtkLookupTable's NaN color alpha works (and makes VTK draw
        the model in its translucent pass).  VTK (checked on 9.6) draws the
        whole actor translucent whenever the table's NaN alpha is < 1, even
        if no value is NaN, so the table is only used when there is a NaN.
        """
        if self.settings.nan_opacity < 1.0 and self.has_nan:
            return self.lookup_table
        return self.color_function

    def apply_to_mapper(self, mapper: vtkMapper,
                        scalars: Optional[vtkDataArray]=None) -> None:
        """
        Points the model's mapper at ``model_lookup_table``

        Parameters
        ----------
        mapper : vtkMapper
            the model's mapper
        scalars : vtkDataArray; default=None -> the mapper input's active
            point scalars, else its active cell scalars
            the fringe being shown (checked for NaN)

        Notes
        -----
        The mapper would reset a vtkLookupTable's range to its own scalar
        range, so the table's range is used instead (a vtkColorTransferFunction
        ignores the range, so it's not affected).
        """
        if scalars is None:
            scalars = _active_scalars(mapper)
        self.has_nan = _has_nan(scalars)
        mapper.SetLookupTable(self.model_lookup_table)
        mapper.UseLookupTableScalarRangeOn()
        # Interpolating the values (not the colors) across a face keeps the
        # band edges of a discrete fringe sharp; interpolating colors blends
        # neighboring bands inside every face (nodal results).  Integer
        # results always interpolate values (set_grid_mapper).
        is_float = (scalars is not None and
                    scalars.GetDataType() in (VTK_FLOAT, VTK_DOUBLE))
        mapper.SetInterpolateScalarsBeforeMapping(
            bool(self.settings.is_discrete_colors) or not is_float)

    def update_lookup_table(self) -> None:
        """resamples ``lookup_table`` from the color function"""
        if self.color_function.GetIndexedLookup():
            indexed_color_function_to_lookup_table(
                self.color_function, self.lookup_table,
                nan_color=self.settings.nan_color, nan_opacity=self.settings.nan_opacity)
            return
        min_value = getattr(self, 'min_value', None)
        max_value = getattr(self, 'max_value', None)
        if min_value is None or max_value is None:
            min_value, max_value = 0.0, 1.0
        color_function_to_lookup_table(
            self.color_function, min_value, max_value, self.lookup_table,
            nan_color=self.settings.nan_color, nan_opacity=self.settings.nan_opacity)

    @property
    def draw_above_range_swatch(self) -> bool:
        """True when the custom above-max legend swatch is enabled"""
        return self._above_color is not None

    @property
    def draw_below_range_swatch(self) -> bool:
        """True when the custom below-min legend swatch is enabled"""
        return self._below_color is not None

    def add_to_renderer(self, renderer) -> None:
        """Adds the custom above/below swatch actors and StartEvent observer"""
        if renderer is None or renderer is self._renderer:
            return
        self._renderer = renderer
        add_prop = getattr(renderer, 'AddViewProp', None) or getattr(renderer, 'AddActor', None)
        if add_prop is not None:
            for actor in (self.above_swatch_actor, self.below_swatch_actor,
                          self.above_text_actor, self.below_text_actor):
                add_prop(actor)
        self._swatch_observer_tag = renderer.AddObserver(
            'StartEvent',
            lambda unused_obj, unused_event: self._on_start_render(renderer))

    def _on_start_render(self, renderer) -> None:
        """Runs before each render to fit compact legends and update swatches."""
        if self.compact_mode:
            self._fit_to_viewport(renderer)
        self.update_range_swatches(renderer, in_render=True)

    def _hide_range_swatches(self) -> None:
        """Hides all custom above/below range swatch actors"""
        for actor in (self.above_swatch_actor, self.below_swatch_actor,
                      self.above_text_actor, self.below_text_actor):
            if actor.GetVisibility():
                actor.VisibilityOff()
                actor.Modified()
        if self.scalar_bar.GetVerticalTitleSeparation() != 0:
            self.scalar_bar.SetVerticalTitleSeparation(0)

    def update_range_swatches(self, renderer=None, in_render: bool=False) -> None:
        """
        Positions and styles the custom above/below range swatches next to
        the color bar using ``settings.legend_swatch_size`` and
        ``settings.legend_swatch_gap``.
        """
        if renderer is None:
            renderer = self._renderer
        if (renderer is None or not self.is_shown or
                not self.scalar_bar.GetVisibility() or
                self.color_function.GetIndexedLookup() or
                (self._above_color is None and self._below_color is None)):
            self._hide_range_swatches()
            return

        vp_w, vp_h = renderer.GetSize()
        if vp_w <= 0 or vp_h <= 0:
            self._hide_range_swatches()
            return

        swatch_frac = self.settings.legend_swatch_size
        gap_frac = self.settings.legend_swatch_gap
        text_pad = max(4.0, float(self.scalar_bar.GetTextPad()))

        if not self.is_horizontal:
            if self._above_color is not None:
                # reserve space between the title and the top of the color bar
                sep = max(1, int(round((swatch_frac + gap_frac) *
                                       self.settings.legend_length * vp_h * 0.82)) + int(text_pad))
            else:
                sep = 0
            if self.scalar_bar.GetVerticalTitleSeparation() != sep:
                self.scalar_bar.SetVerticalTitleSeparation(sep)
        else:
            if self.scalar_bar.GetVerticalTitleSeparation() != 0:
                self.scalar_bar.SetVerticalTitleSeparation(0)

        if in_render:
            # RebuildLayout runs inside RenderOpaqueGeometry (actual drawing is
            # in RenderOverlay), so calling it during StartEvent (when the GL
            # context is active) ensures GetScalarBarRect reflects any layout
            # change on the very first render.
            self.scalar_bar.RenderOpaqueGeometry(renderer)
        rect = [0, 0, 0, 0]
        self.scalar_bar.GetScalarBarRect(rect, renderer)
        bar_x, bar_y, bar_w, bar_h = rect
        if bar_w <= 0 or bar_h <= 0:
            self._hide_range_swatches()
            return

        label_prop = self.scalar_bar.GetLabelTextProperty()

        if not self.is_horizontal:
            swatch_px = max(2.0, swatch_frac * bar_h)
            gap_px = max(0.0, gap_frac * bar_h)
            if self._above_color is not None:
                y0 = bar_y + bar_h + gap_px
                y1 = y0 + swatch_px
                _set_quad_rect(self._above_points, self._above_polydata,
                               bar_x, y0, bar_x + bar_w, y1)
                self.above_swatch_actor.GetProperty().SetColor(*self._above_color)
                self.above_swatch_actor.VisibilityOn()
                self.above_swatch_actor.Modified()
                _style_swatch_text(self.above_text_actor, label_prop,
                                   bar_x + bar_w + text_pad, 0.5 * (y0 + y1),
                                   is_horizontal=False)
            else:
                self.above_swatch_actor.VisibilityOff()
                self.above_text_actor.VisibilityOff()

            if self._below_color is not None:
                y1 = bar_y - gap_px
                y0 = y1 - swatch_px
                _set_quad_rect(self._below_points, self._below_polydata,
                               bar_x, y0, bar_x + bar_w, y1)
                self.below_swatch_actor.GetProperty().SetColor(*self._below_color)
                self.below_swatch_actor.VisibilityOn()
                self.below_swatch_actor.Modified()
                _style_swatch_text(self.below_text_actor, label_prop,
                                   bar_x + bar_w + text_pad, 0.5 * (y0 + y1),
                                   is_horizontal=False)
            else:
                self.below_swatch_actor.VisibilityOff()
                self.below_text_actor.VisibilityOff()
        else:
            swatch_px = max(2.0, swatch_frac * bar_w)
            gap_px = max(0.0, gap_frac * bar_w)
            if self._above_color is not None:
                x0 = bar_x + bar_w + gap_px
                x1 = x0 + swatch_px
                _set_quad_rect(self._above_points, self._above_polydata,
                               x0, bar_y, x1, bar_y + bar_h)
                self.above_swatch_actor.GetProperty().SetColor(*self._above_color)
                self.above_swatch_actor.VisibilityOn()
                self.above_swatch_actor.Modified()
                _style_swatch_text(self.above_text_actor, label_prop,
                                   0.5 * (x0 + x1), bar_y - text_pad,
                                   is_horizontal=True)
            else:
                self.above_swatch_actor.VisibilityOff()
                self.above_text_actor.VisibilityOff()

            if self._below_color is not None:
                x1 = bar_x - gap_px
                x0 = x1 - swatch_px
                _set_quad_rect(self._below_points, self._below_polydata,
                               x0, bar_y, x1, bar_y + bar_h)
                self.below_swatch_actor.GetProperty().SetColor(*self._below_color)
                self.below_swatch_actor.VisibilityOn()
                self.below_swatch_actor.Modified()
                _style_swatch_text(self.below_text_actor, label_prop,
                                   0.5 * (x0 + x1), bar_y - text_pad,
                                   is_horizontal=True)
            else:
                self.below_swatch_actor.VisibilityOff()
                self.below_text_actor.VisibilityOff()

    def set_out_of_range_colors(self,
                                above_color: tuple[float, float, float] | None,
                                below_color: tuple[float, float, float] | None) -> None:
        """
        Colors values above/below the legend range and adds legend swatches.

        Parameters
        ----------
        above_color / below_color : (r, g, b) floats in [0, 1] or None
            None turns that side off (values clamp to the end color)

        Notes
        -----
        The lookup table is a vtkColorTransferFunction spanning
        min_value..max_value, so ``SetUseAboveRangeColor`` colors anything
        past max_value; VTK clamps to the end color otherwise.  The swatches
        are drawn by custom 2D actors (VTK's built-in swatches are huge
        squares with fixed padding) so their size and gap are tunable via
        ``settings.legend_swatch_size`` and ``settings.legend_swatch_gap``.
        """
        color_function = self.color_function
        scalar_bar = self.scalar_bar
        had_swatches = (self._above_color is not None, self._below_color is not None)
        self._above_color = tuple(float(v) for v in above_color) if above_color is not None else None
        self._below_color = tuple(float(v) for v in below_color) if below_color is not None else None
        has_swatches = (self._above_color is not None, self._below_color is not None)

        # Keep VTK's built-in swatches off; our custom actors draw them
        scalar_bar.SetDrawAboveRangeSwatch(False)
        scalar_bar.SetDrawBelowRangeSwatch(False)

        sides = (
            (self._above_color, color_function.SetUseAboveRangeColor, color_function.SetAboveRangeColor),
            (self._below_color, color_function.SetUseBelowRangeColor, color_function.SetBelowRangeColor),
        )
        for color, set_use, set_color in sides:
            is_used = color is not None
            set_use(is_used)
            if is_used:
                set_color(*color)
        color_function.Modified()
        self.update_lookup_table()
        if has_swatches != had_swatches:
            self._set_geometry()
        if self.compact_mode:
            self._fit_to_viewport()
        self.update_range_swatches()
        scalar_bar.Modified()

    def update_labels(self, labels: dict[int, str] | None,
                      min_value: float, max_value: float) -> None:
        """
        Shows string labels instead of numbers (None = numeric legend).

        A string (categorical) result gets one color swatch per label, with
        the label next to it; the colors are spread evenly over the colormap.
        Only codes inside [min_value, max_value] are shown, so a user range
        on the legend also limits the labels.

        Notes
        -----
        Called after ``update_position`` (the swatch order depends on the
        orientation).  The codes don't have to be consecutive (e.g., 1, 4, 7), so the color
        function uses VTK's IndexedLookup: the i-th annotated value gets the
        i-th point's color, and any other value (e.g., a masked one) gets
        the NaN color.  Number of Colors/Labels and Discrete Colors don't
        apply.  ``update`` turns IndexedLookup back off for a numeric result.
        """
        color_function = self.color_function
        color_function.ResetAnnotations()
        if not labels:
            self.scalar_bar.SetDrawTickLabels(True)
            return
        lo, hi = sorted([min_value, max_value])
        codes = [code for code in sorted(labels) if lo <= code <= hi]
        colors = sample_colormap(len(codes), self.colormap, self.colormap_space,
                                 self.is_low_to_high)
        if not self.is_horizontal:
            # VTK draws the swatches top down; put the low codes at the bottom
            # like a numeric legend (horizontal: low on the left)
            codes = codes[::-1]
            colors = colors[::-1]
        color_function.RemoveAllPoints()
        color_function.SetColorSpaceToRGB()
        for i, (code, color) in enumerate(zip(codes, colors)):
            color_function.AddRGBPoint(float(i), *color)
            color_function.SetAnnotation(vtkVariant(int(code)), labels[code])
        color_function.IndexedLookupOn()
        color_function.Modified()
        # the colormap points were replaced; refill them for the next result
        self.color_function_ncolors = -1
        self.scalar_bar.SetDrawAnnotations(True)
        self.scalar_bar.SetDrawTickLabels(False)

#def _is_int_result(data_format):
    #if 'i' in data_format:
        #return True
    #return False

def fill_color_function(color_function: vtkColorTransferFunction,
                        min_value: float, max_value: float,
                        ncolors: int,
                        colormap: str='jet',
                        colormap_space: str='',
                        is_low_to_high: bool=True,
                        is_discrete: bool=False) -> vtkColorTransferFunction:
    """
    Fills a vtkColorTransferFunction with a colormap over min..max

    Used by the legend (``ScalarBar``) and ``set_alt_grid_cell_scalars``.

    Parameters
    ----------
    ncolors : int
        the number of colormap points (not used for jet)
    colormap : str
        a key of ``colormap_dict`` or 'jet'
    colormap_space : str; default=''
        'rgb', 'hsv' or '' (from the colormap)
    is_low_to_high : bool; default=True
        the pyNastran convention: the first colormap color goes on max_value
    is_discrete : bool; default=False
        ncolors constant-color bands (see ``discretize_color_function``)
        instead of a smooth blend
    """
    _fill_continuous_color_function(color_function, min_value, max_value, ncolors,
                                    colormap, colormap_space, is_low_to_high)
    if is_discrete:
        discretize_color_function(color_function, min_value, max_value, ncolors)
    return color_function


def _fill_continuous_color_function(color_function: vtkColorTransferFunction,
                                    min_value: float, max_value: float,
                                    ncolors: int, colormap: str,
                                    colormap_space: str,
                                    is_low_to_high: bool) -> vtkColorTransferFunction:
    """the smooth colormap of ``fill_color_function``"""
    colormap_space, colormap = get_colormap_space(colormap_space, colormap)
    color_function.RemoveAllPoints()

    if colormap_space == 'rgb':
        color_function.SetColorSpaceToRGB()
    elif colormap_space == 'hsv':
        color_function.SetColorSpaceToHSV()
    else:  # pragma: no cover
        raise NotImplementedError(colormap_space)

    if colormap == 'jet':
        if is_low_to_high:
            color_function.AddRGBPoint(min_value, 0.0, 0.0, 1.0)  # blue
            color_function.AddRGBPoint(max_value, 1.0, 0.0, 0.0)  # red
        else:
            color_function.AddRGBPoint(min_value, 1.0, 0.0, 0.0)  # red
            color_function.AddRGBPoint(max_value, 0.0, 0.0, 1.0)  # blue
        return color_function

    nvalues = ncolors
    if isinstance(colormap, str):
        colormap_array = colormap_dict[colormap]
        ntotal = len(colormap_array)

        i = np.round(np.linspace(0., ntotal-1, num=nvalues)).astype('int32')
        colormap_array2 = colormap_array[i, :]
    else:  # pragma: no cover
        raise TypeError(f'colormap={colormap!r} must be a string')

    vals = np.linspace(min_value, max_value, num=nvalues)
    if is_low_to_high:
        vals = vals[::-1]

    assert len(vals) == len(colormap_array2)
    for val, (red, green, blue) in zip(vals, colormap_array2):
        color_function.AddRGBPoint(val, red, green, blue)
    return color_function


def discretize_color_function(color_function: vtkColorTransferFunction,
                              min_value: float, max_value: float,
                              ncolors: int) -> vtkColorTransferFunction:
    """
    Turns a smooth color function into ncolors equal-width constant bands

    The band colors are the smooth colors at k/(ncolors-1) of the range, so
    the first/last bands get the end colors of the colormap.

    Notes
    -----
    A band is two points with the same color (its start and just before its
    end), so the function steps between bands in any color space.  The step
    is 1e-6 of the range wide.  The above/below range and NaN colors aren't
    points, so they're kept.
    """
    if ncolors < 2 or not max_value > min_value:
        return color_function
    drange = max_value - min_value
    colors = [color_function.GetColor(min_value + drange * k / (ncolors - 1))
              for k in range(ncolors)]
    edges = np.linspace(min_value, max_value, num=ncolors + 1)
    eps = drange * 1e-6
    color_function.RemoveAllPoints()
    color_function.SetColorSpaceToRGB()
    for k, (red, green, blue) in enumerate(colors):
        color_function.AddRGBPoint(edges[k], red, green, blue)
        end = edges[k + 1] if k == ncolors - 1 else edges[k + 1] - eps
        color_function.AddRGBPoint(end, red, green, blue)
    return color_function


def get_contrast_text_color(backgrounds: list[tuple[float, float, float]],
                            ) -> tuple[float, float, float]:
    """
    Black text on a light background, white on a dark one

    Parameters
    ----------
    backgrounds : list[(r, g, b)] floats in [0, 1]
        the background color(s); a gradient's two colors are averaged

    Notes
    -----
    Uses the Rec. 601 luma (0.299 R + 0.587 G + 0.114 B) with a 0.5 cutoff.
    """
    luminance = float(np.mean([0.299 * red + 0.587 * green + 0.114 * blue
                               for red, green, blue in backgrounds]))
    return (0., 0., 0.) if luminance > 0.5 else (1., 1., 1.)


def get_nlabels_ncolors(min_value: float, max_value: float,
                        data_format: str,
                        nlabels: Optional[int], ncolors: Optional[int],
                        is_discrete: bool=False) -> tuple[str, int, int]:
    """
    Gets the legend's label format, number of labels, and number of colors

    Returns
    -------
    data_format_display : str
        the label format ('%i' -> '%.0f')
    nvalues : int
        the number of labels (1-100)
    ncolors : int
        the number of colors/bands (1-100)

    Notes
    -----
    A discrete float fringe defaults to nlabels-1 bands, so the labels sit
    on the band edges.  An integer ('%i') result keeps one band per label
    (one label per integer, up to 30).  A constant result (min=max) gets
    one label.
    """
    data_format_display = data_format
    if nlabels is None:
        nvalues = NCOLORS_DEFAULT
        if data_format == '%i':
            data_format_display = '%.0f'
            # one label per integer, so none repeat (a padded count, e.g.
            # 7 labels for 1-3, printed '3 3 2 2 2 1 1')
            nvalues = int(max_value - min_value) + 1
            if nvalues > 30:
                nvalues = 11
        if not max_value > min_value:
            # a constant result: one label, not nvalues copies of it
            nvalues = 1
    else:
        if data_format == '%i':
            data_format_display = '%.0f'
        nvalues = nlabels

    if ncolors is None:
        ncolors = nvalues
        if is_discrete and data_format != '%i':
            ncolors = nvalues - 1

    # the code explodes if these are too big
    nvalues = min(nvalues, 100)
    ncolors = min(ncolors, 100)
    if ncolors < 2 and (max_value - min_value) > 0:
        ncolors = 2
    # a constant discrete result has nlabels-1 = 0 bands
    ncolors = max(ncolors, 1)
    assert data_format_display is not None, f'data_format is invalid = {data_format_display!r}'
    return data_format_display, nvalues, ncolors


def sample_colormap(ncolors: int, colormap: str, colormap_space: str='',
                    is_low_to_high: bool=True) -> list[tuple[float, float, float]]:
    """
    ncolors colors spread evenly over a colormap (low value first)

    Used for the categorical (string label) legend.
    """
    if ncolors == 0:
        return []
    temp = vtkColorTransferFunction()
    # like the legend's color function; jet would wrap through magenta
    temp.HSVWrapOff()
    if ncolors == 1:
        # the middle of the colormap
        _fill_continuous_color_function(temp, 0., 2., 3, colormap, colormap_space, is_low_to_high)
        return [temp.GetColor(1.)]
    _fill_continuous_color_function(temp, 0., float(ncolors - 1), ncolors,
                                    colormap, colormap_space, is_low_to_high)
    return [temp.GetColor(float(i)) for i in range(ncolors)]


def indexed_color_function_to_lookup_table(color_function: vtkColorTransferFunction,
                                           lookup_table: vtkLookupTable,
                                           nan_color: tuple[float, float, float]=(1., 1., 1.),
                                           nan_opacity: float=1.0) -> vtkLookupTable:
    """
    Copies a categorical (IndexedLookup) color function into a vtkLookupTable
    (one table value per annotation, plus a translucent NaN color)
    """
    nannotations = color_function.GetNumberOfAnnotatedValues()
    lookup_table.SetNumberOfTableValues(max(nannotations, 1))
    lookup_table.ResetAnnotations()
    rgba = [0., 0., 0., 0.]
    for i in range(nannotations):
        color_function.GetIndexedColor(i, rgba)
        lookup_table.SetTableValue(i, *rgba[:3], 1.0)
        lookup_table.SetAnnotation(color_function.GetAnnotatedValue(i),
                                   color_function.GetAnnotation(i))
    lookup_table.SetUseAboveRangeColor(False)
    lookup_table.SetUseBelowRangeColor(False)
    lookup_table.SetNanColor(*nan_color, nan_opacity)
    lookup_table.IndexedLookupOn()
    lookup_table.Modified()
    return lookup_table


def color_function_to_lookup_table(color_function: vtkColorTransferFunction,
                                   min_value: float, max_value: float,
                                   lookup_table: Optional[vtkLookupTable]=None,
                                   nan_color: tuple[float, float, float]=(1., 1., 1.),
                                   nan_opacity: float=1.0,
                                   nvalues: int=256) -> vtkLookupTable:
    """
    Samples a vtkColorTransferFunction into a vtkLookupTable over min..max
    (with its above/below range colors and a translucent NaN color).

    Notes
    -----
    A vtkColorTransferFunction's NaN opacity is ignored when VTK colors
    surfaces; a vtkLookupTable's NaN alpha isn't.
    """
    if lookup_table is None:
        lookup_table = vtkLookupTable()
    lookup_table.IndexedLookupOff()
    lookup_table.ResetAnnotations()
    if not max_value > min_value:
        max_value = min_value + 1.0
    lookup_table.SetNumberOfTableValues(nvalues)
    lookup_table.SetTableRange(min_value, max_value)
    values = np.linspace(min_value, max_value, num=nvalues)
    for i, value in enumerate(values):
        red, green, blue = color_function.GetColor(value)
        lookup_table.SetTableValue(i, red, green, blue, 1.0)
    lookup_table.SetUseAboveRangeColor(color_function.GetUseAboveRangeColor())
    lookup_table.SetAboveRangeColor(*color_function.GetAboveRangeColor(), 1.0)
    lookup_table.SetUseBelowRangeColor(color_function.GetUseBelowRangeColor())
    lookup_table.SetBelowRangeColor(*color_function.GetBelowRangeColor(), 1.0)
    lookup_table.SetNanColor(*nan_color, nan_opacity)
    lookup_table.Modified()
    return lookup_table


def _active_scalars(mapper: vtkMapper) -> Optional[vtkDataArray]:
    """the active point scalars of the mapper's input, else its active cell scalars"""
    dataset = mapper.GetInput()
    if dataset is None:
        return None
    scalars = dataset.GetPointData().GetScalars()
    if scalars is None:
        scalars = dataset.GetCellData().GetScalars()
    return scalars


def _has_nan(scalars: Optional[vtkDataArray]) -> bool:
    """does a vtk array have a NaN (integer arrays can't)"""
    if scalars is None or scalars.GetDataType() not in (VTK_FLOAT, VTK_DOUBLE):
        return False
    return bool(np.isnan(vtk_to_numpy(scalars)).any())


def get_colormap_space(colormap_space: str,
                       colormap: str) -> tuple[str, str]:
    if colormap_space == '':
        if colormap in ['jet', 'jet2', 'blend', '', None] or colormap in HSV_MAPS:
            colormap_space = 'hsv'
            colormap = 'jet'
        elif colormap in RGB_MAPS:
            colormap_space = 'rgb'
        else:  # pragma: no cover
            raise NotImplementedError(colormap)
    return colormap_space, colormap


def _create_swatch_actor() -> tuple[vtkPoints, vtkPolyData, vtkActor2D]:
    """Creates a 1-quad 2D actor in Display coordinates for an out-of-range swatch"""
    points = vtkPoints()
    points.SetNumberOfPoints(4)
    quad = vtkQuad()
    for i in range(4):
        quad.GetPointIds().SetId(i, i)
    polys = vtkCellArray()
    polys.InsertNextCell(quad)
    polydata = vtkPolyData()
    polydata.SetPoints(points)
    polydata.SetPolys(polys)
    mapper = vtkPolyDataMapper2D()
    mapper.SetInputData(polydata)
    actor = vtkActor2D()
    actor.SetMapper(mapper)
    actor.PickableOff()
    actor.VisibilityOff()
    return points, polydata, actor


def _create_swatch_text_actor(label: str) -> vtkTextActor:
    """Creates a 2D text actor in Display coordinates for an out-of-range swatch"""
    actor = vtkTextActor()
    actor.SetInput(label)
    actor.PickableOff()
    actor.VisibilityOff()
    return actor


def _set_quad_rect(points: vtkPoints, polydata: vtkPolyData,
                   x0: float, y0: float, x1: float, y1: float) -> None:
    """Updates a 4-point quad to the display-pixel rectangle [x0, x1] x [y0, y1]"""
    points.SetPoint(0, x0, y0, 0.0)
    points.SetPoint(1, x1, y0, 0.0)
    points.SetPoint(2, x1, y1, 0.0)
    points.SetPoint(3, x0, y1, 0.0)
    points.Modified()
    polydata.Modified()


def _style_swatch_text(text_actor: vtkTextActor, label_prop: vtkTextProperty,
                       x: float, y: float, is_horizontal: bool) -> None:
    """Matches a swatch label's font/color/shadow to the legend and places it"""
    prop = text_actor.GetTextProperty()
    prop.ShallowCopy(label_prop)
    if is_horizontal:
        prop.SetJustificationToCentered()
        prop.SetVerticalJustificationToTop()
    else:
        prop.SetJustificationToLeft()
        prop.SetVerticalJustificationToCentered()
    text_actor.SetPosition(x, y)
    text_actor.VisibilityOn()
    text_actor.Modified()
