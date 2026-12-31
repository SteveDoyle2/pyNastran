# coding: utf-8
from __future__ import annotations
import os
#import traceback
from typing import Optional, TYPE_CHECKING

import numpy as np

#from vtk import (
    #vtkTransform,
    #vtkPostScriptWriter, vtkBMPWriter, vtkJPEGWriter, vtkTIFFWriter, vtkPNGWriter,
    #vtkRenderLargeImage,
    #vtkAxesActor,
    #vtkOrientationMarkerWidget,
    #vtkXMLUnstructuredGridWriter,
#)
from vtkmodules.vtkCommonTransforms import vtkTransform
from vtkmodules.vtkIOImage import vtkPostScriptWriter, vtkBMPWriter, vtkJPEGWriter, vtkTIFFWriter, vtkPNGWriter
from vtkmodules.vtkFiltersHybrid import vtkRenderLargeImage
from vtkmodules.vtkRenderingCore import vtkActor2D, vtkWindowToImageFilter
from vtkmodules.vtkRenderingAnnotation import vtkAxesActor
from vtkmodules.vtkInteractionWidgets import vtkOrientationMarkerWidget

from pyNastran.gui.vtk_common_core import VTK_FONT_FILE
from pyNastran.gui.vtk_rendering_core import (
    vtkDataSetMapper, vtkPolyDataMapper,
    vtkCamera, vtkTextActor, vtkProp, vtkTextProperty, vtkActor, vtkRenderer)

from pyNastran.gui.vtk_interface import vtkUnstructuredGrid
from pyNastran.utils.numpy_utils import integer_types
from pyNastran.utils.locale import func_str
from pyNastran.gui import font_file
from pyNastran.gui.utils.paths import remove_invalid_filename_characters
from pyNastran.gui.gui_objects.coord_properties import CoordProperties
from pyNastran.gui.utils.qt.dialogs import save_file_dialog
from pyNastran.gui.utils.vtk.vtk_utils import update_axis_text_size
from pyNastran.gui.gui_objects.alt_geometry_storage import AltGeometry
from pyNastran.gui.headless_cases import export_cases_csv, find_cases
if TYPE_CHECKING:  # pragma: no cover
    from cpylog import SimpleLogger
    from pyNastran.gui.gui import MainWindow
    from pyNastran.gui.gui_objects.settings import Settings


class ToolActions:
    def __init__(self, gui: MainWindow):
        self.gui = gui
        self.itext = 0

    #---------------------------------------------------------------------------
    def get_icases(self, icases: int | list[int] | None=None) -> list[int]:
        gui = self.gui
        if icases is None:
            icases = gui.result_cases.keys()
        elif isinstance(icases, integer_types):
            icases = [icases]
        return icases

    def export_case_data(self, icases: int | str | list[int | str] | None=None,
                         csv_filename: Optional[str]=None,
                         transform: Optional[int | str]=None,
                         methods: Optional[list[str]]=None,
                         layers: Optional[list[int]]=None,
                         derivation: Optional[str]=None,
                         nodal_combine: Optional[str]=None,
                         include_components: bool=True) -> list[str]:
        """
        Exports result cases to CSV (scripting version of right click -> Export Case)

        Parameters
        ----------
        icases : int, str, list[int or str]; default=None -> all cases
            the cases (see ``headless_cases.find_cases``); e.g.,
            'Displacement' is every displacement case
        csv_filename : str; default=None
            str  : write all the cases to one CSV (one column per case)
            None : write one '<icase>_<title>.csv' per case
        transform, methods, layers, derivation, nodal_combine : default=None
            the sidebar options for every case (see
            ``headless_cases.result_options``); e.g., transform=1,
            methods=['Tx', 'Ty'], derivation='Value'.
            If all are None, the shown fringe case uses its current
            sidebar settings and the other cases use their defaults.
        include_components : bool; default=True
            write the selected components of vector results too

        Returns
        -------
        csv_filenames : list[str]
            the written files
        """
        gui = self.gui
        icases_text = icases
        if icases is None:
            icases = list(gui.result_cases)
        icases2 = find_cases(gui, [icases] if isinstance(icases, integer_types) else icases)
        options = {'transform': transform, 'methods': methods, 'layers': layers,
                   'derivation': derivation, 'nodal_combine': nodal_combine,
                   'include_components': include_components}

        csv_filenames = []
        if csv_filename is not None:
            export_cases_csv(gui, csv_filename, icases2, **options)
            csv_filenames.append(csv_filename)
        else:
            for icase in icases2:
                obj, (i, resname) = gui.result_cases[icase]
                if obj.get_location(i, resname) not in {'node', 'centroid'}:
                    continue  # normals, grid point forces
                title = str(obj.get_legend_title(i, resname)).replace('\n', '_')
                csv_filenamei = f'{icase}_{remove_invalid_filename_characters(title)}.csv'
                export_cases_csv(gui, csv_filenamei, [icase], **options)
                csv_filenames.append(csv_filenamei)

        kwargs = ''.join(f', {key}={value!r}' for key, value in options.items()
                         if value is not None and key != 'include_components')
        if not include_components:
            kwargs += ', include_components=False'
        gui.log_command(f'self.export_case_data(icases={icases_text!r}, '
                        f'csv_filename={csv_filename!r}{kwargs})')
        return csv_filenames

    def on_export_case_csv(self, icase: int) -> str:
        """
        Right click -> Export Case: writes a case to a CSV picked in a dialog

        The shown fringe case uses the current sidebar settings
        (coordinate system, components, derivation, ...); other cases use
        their defaults.
        """
        gui = self.gui
        obj, (i, resname) = gui.result_cases[icase]
        title = str(obj.get_legend_title(i, resname)).replace('\n', '_')
        default_filename = os.path.join(
            gui.last_dir, f'{icase}_{remove_invalid_filename_characters(title)}.csv')
        csv_filename, unused_flt = save_file_dialog(
            gui, 'Export Case to CSV', default_filename,
            'Comma Separated Values (*.csv);;All files (*)')
        if not csv_filename:
            return ''
        gui.load_actions._set_last_dir(csv_filename)
        try:
            self.export_case_data(icase, csv_filename=csv_filename)
        except ValueError as error:
            # an unsupported case (e.g., normals); tell the user, don't crash the GUI
            gui.log_error(str(error))
            return ''
        return csv_filename

    #---------------------------------------------------------------------------
    def create_corner_axis(self) -> None:
        """creates the axes that sits in the corner"""
        if not self.gui.run_vtk:
            return
        axes = vtkAxesActor()
        corner_axis = vtkOrientationMarkerWidget()
        corner_axis.SetOrientationMarker(axes)
        corner_axis.SetInteractor(self.vtk_interactor)
        corner_axis.SetEnabled(1)
        corner_axis.InteractiveOff()
        self.gui.corner_axis = corner_axis

    def create_coordinate_system(self, coord_id: int, dim_max: float, label: str='',
                                 origin=None, matrix_3x3=None,
                                 coord_type: str='xyz') -> None:
        """
        Creates a coordinate system

        Parameters
        ----------
        coord_id : int
            the coordinate system id
        dim_max : float
            the max model dimension; 10% of the max will be used for the coord length
        label : str
            the coord id or other unique label (default is empty to indicate the global frame)
        origin : (3, ) ndarray/list/tuple
            the origin
        matrix_3x3 : (3, 3) ndarray
            a standard Nastran-style coordinate system
        coord_type : str
            a string of 'xyz', 'Rtz', 'Rtp' (xyz, cylindrical, spherical)
            that changes the axis names

        .. todo::  Can only set one coordinate system

        .. seealso::
            http://en.wikipedia.org/wiki/Homogeneous_coordinates
            http://www3.cs.stonybrook.edu/~qin/courses/graphics/camera-coordinate-system.pdf
            http://www.vtk.org/doc/nightly/html/classvtkTransform.html#ad58b847446d791391e32441b98eff151

        """
        gui: MainWindow = self.gui
        settings: Settings = gui.settings
        settings.dim_max = dim_max
        coord_scale = settings.coord_scale * dim_max
        coord_text_scale = settings.coord_text_scale
        linewidth = settings.coord_linewidth

        create_actor = True
        if coord_id in gui.axes:
            axes = gui.axes[coord_id]
            create_actor = False
        else:
            axes = vtkAxesActor()
            axes.DragableOff()
            axes.PickableOff()
            axes.UseBoundsOff()

        transform = make_vtk_transform(origin, matrix_3x3)
        _set_base_axes(axes, transform, coord_type, label,
                       coord_scale, coord_text_scale, linewidth)

        gui.transform[coord_id] = transform
        gui.axes[coord_id] = axes

        is_visible = False
        if label == '':
            label = 'Global XYZ'
            is_visible = True
        else:
            label = f'Coord {label}'
        gui.geometry_properties[label] = CoordProperties(
            label, coord_type, is_visible, coord_scale)
        gui.geometry_actors[label] = axes
        if create_actor:
            self.rend.AddActor(axes)

    #---------------------------------------------------------------------------
    def create_text(self, position: np.ndarray,
                    label: str,
                    text_size: int=18):
        """creates the lower left text actors"""
        text_actor = vtkTextActor()

        text_actor.SetInput(label)
        text_prop = text_actor.GetTextProperty()
        set_vtk_property_to_unicode(text_prop, font_file)
        #text_prop.SetFontFamilyToArial()
        text_prop.SetFontSize(int(text_size))
        text_prop.SetColor(self.settings.corner_text_color)
        text_actor.SetDisplayPosition(*position)

        text_actor.VisibilityOff()

        # assign actor to the renderer
        self.rend.AddActor(text_actor)
        self.gui.corner_text_actors[self.itext] = text_actor
        self.itext += 1

    def update_corner_text_actors(self, location: str,
                                  subcase_id: int,
                                  imin: int, min_value: float,
                                  imax: int, max_value: float,
                                  subtitle: str='case=NA',
                                  label: str='NA') -> None:
        """
        Updates the corner text actors in the lower left

        Max:  1242.3
        Min:  0.
        Subcase: 1 Subtitle:
        Label: SUBCASE 1; Static

        """
        gui = self.gui
        min_msg, max_msg = self._get_corner_min_max_text(
            imin, min_value,
            imax, max_value, location)

        texts = [
            max_msg,
            min_msg,
            'Subcase: %s Subtitle: %s' % (subcase_id, subtitle),
        ]
        if label:
            texts.append('Label: %s' % label)

        ntext = len(texts)
        text_actors = gui.corner_text_actors
        for itext, text in enumerate(texts):
            text_actors[itext].SetInput(text)

        # the label follows the other lines, so it stays off when the corner
        # text is off (e.g., while animating)
        is_text_visible = bool(text_actors[0].GetVisibility())
        text_actors[3].SetVisibility(ntext == 4 and is_text_visible)

    def _get_corner_min_max_text(self,
                                 imin: int, min_value: float,
                                 imax: int, max_value: float,
                                 location: str) -> tuple[str, str]:
        if location == 'normal':
            min_msgi = str(min_value)
            max_msgi = str(max_value)
            return min_msgi, max_msgi

        gui = self.gui
        if location == 'node':
            nodes: np.ndarray = gui.node_ids
            min_msgi = f'Node: %d' % nodes[imin]
            max_msgi = f'Node: %d' % nodes[imax]
        elif location == 'centroid':
            elements: np.ndarray = gui.element_ids
            min_msgi = f'Element: %d' % elements[imin]
            max_msgi = f'Element: %d' % elements[imax]
        else:  # pragma: no cover
            raise NotImplementedError(location)


        if isinstance(max_value, integer_types):
            max_msg = 'Max:  %d' % max_value
            min_msg = 'Min:  %d' % min_value
        elif isinstance(max_value, str):
            max_msg = 'Max:  %s' % str(max_value)
            min_msg = 'Min:  %s' % str(min_value)
        elif (isinstance(max_value, float) or
              hasattr(max_value, 'dtype') and max_value.dtype.name in ['float32', 'float64']):
            max_msg = 'Max:  %s' % func_str(max_value)
            min_msg = 'Min:  %s' % func_str(min_value)

        elif hasattr(max_value, 'dtype') and max_value.dtype.name in ['complex64', 'complex128']:
            raise RuntimeError(f'{max_value.dtype.name} should be a magnitude')
            #max_msg = 'Max:  %g, %gj' % (max_value.real, max_value.imag)
            #min_msg = 'Min:  %g, %gj' % (min_value.real, min_value.imag)
        else:
            max_msg = 'Max:  %g' % max_value
            min_msg = 'Min:  %g' % min_value

        max_out = max_msg + '; %s' % max_msgi
        min_out = min_msg + '; %s' % min_msgi
        return min_out, max_out

    def turn_corner_text_off(self) -> None:
        """turns all the text actors off"""
        for text in self.gui.corner_text_actors.values():
            text.VisibilityOff()

    def turn_corner_text_on(self) -> None:
        """turns all the text actors on"""
        for text in self.gui.corner_text_actors.values():
            text.VisibilityOn()

    #---------------------------------------------------------------------------
    def on_take_screenshot(self, fname: Optional[str]=None,
                           magnify: Optional[int]=None,
                           show_msg: bool=True,
                           jpeg_quality: Optional[int]=None) -> None:
        """
        Take a screenshot of a current view and save as a file

        Parameters
        ----------
        fname : str; default=None
            None : pop open a window
            str : bypass the popup window
        magnify : int; default=None
            None : use self.settings.magnify
            int : resolution increase factor
        show_msg : bool; default=True
            log the command
        jpeg_quality : int; default=None -> vtkJPEGWriter's default (95)
            the JPEG quality in [0, 100] (only used for .jpg/.jpeg)

        """
        if jpeg_quality is not None and not 0 <= jpeg_quality <= 100:
            raise ValueError(f'jpeg_quality={jpeg_quality} is not in [0, 100]')
        fname, flt = self._get_screenshot_filename(fname)

        if not fname:
            return
        render_large = vtkRenderLargeImage()
        render_large.SetInput(self.rend)

        out = self._screenshot_setup(magnify, render_large)
        line_widths0, point_sizes0, coord_scale0, coord_text_scale0, line_width0, axes_actor, magnify = out

        nam, ext = os.path.splitext(fname)
        ext = ext.lower()
        for nam, exts, obj in (('PostScript', ['.ps'], vtkPostScriptWriter),
                               ("BMP", ['.bmp'], vtkBMPWriter),
                               ('JPG', ['.jpg', '.jpeg'], vtkJPEGWriter),
                               ("TIFF", ['.tif', '.tiff'], vtkTIFFWriter)):
            if flt == nam:
                fname = fname if ext in exts else fname + exts[0]
                writer = obj()
                break
        else:
            fname = fname if ext == '.png' else fname + '.png'
            writer = vtkPNGWriter()

        if jpeg_quality is not None and isinstance(writer, vtkJPEGWriter):
            writer.SetQuality(jpeg_quality)
        writer.SetFileName(fname)

        render_window = self.rend.GetRenderWindow()
        if magnify == 1 and render_window is not None:
            # At magnify=1, capture the rendered buffer directly via
            # vtkWindowToImageFilter instead of vtkRenderLargeImage (whose
            # Rescale2DActors/Restore2DActors can swap/corrupt 2D actor
            # positions and coordinate systems).
            render_window.Render()
            w2i = vtkWindowToImageFilter()
            w2i.SetInput(render_window)
            w2i.SetViewport(*self.rend.GetViewport())
            w2i.SetInputBufferTypeToRGB()
            w2i.ReadFrontBufferOff()
            w2i.Update()
            writer.SetInputConnection(w2i.GetOutputPort())
            writer.Write()
        else:
            writer.SetInputConnection(render_large.GetOutputPort())
            # Save the active camera and 2D actor coordinates before
            # vtkRenderLargeImage tiles the viewport (prevents camera drift and
            # Restore2DActors position/coordinate-system corruption across
            # magnified screenshots and multi-frame GIFs) and pause split-view
            # camera sync while tiling.
            cam = self.rend.GetActiveCamera()
            camera0 = vtkCamera()
            camera0.DeepCopy(cam)
            saved_2d: list[tuple[vtkActor2D, int, tuple[float, ...], int, tuple[float, ...]]] = []
            view_props = self.rend.GetViewProps()
            for i in range(view_props.GetNumberOfItems()):
                prop = view_props.GetItemAsObject(i)
                if isinstance(prop, vtkActor2D):
                    pc = prop.GetPositionCoordinate()
                    p2c = prop.GetPosition2Coordinate()
                    saved_2d.append((
                        prop,
                        pc.GetCoordinateSystem(), pc.GetValue(),
                        p2c.GetCoordinateSystem(), p2c.GetValue(),
                    ))
            mgr = getattr(self.gui, 'split_view_manager', None)
            prev_syncing = getattr(mgr, '_syncing_camera', False) if mgr is not None else False
            if mgr is not None:
                mgr._syncing_camera = True
            try:
                writer.Write()
            finally:
                cam.DeepCopy(camera0)
                for prop, cs1, val1, cs2, val2 in saved_2d:
                    pc = prop.GetPositionCoordinate()
                    pc.SetCoordinateSystem(cs1)
                    pc.SetValue(*val1)
                    p2c = prop.GetPosition2Coordinate()
                    p2c.SetCoordinateSystem(cs2)
                    p2c.SetValue(*val2)
                    prop.Modified()
                if mgr is not None:
                    mgr._syncing_camera = prev_syncing

        #self.log_info("Saved screenshot: " + fname)
        if show_msg:
            self.gui.log_command(f'self.on_take_screenshot({fname!r}, magnify={magnify})')
        self._screenshot_teardown(line_widths0, point_sizes0,
                                  coord_scale0, coord_text_scale0, line_width0, axes_actor)

    def _get_screenshot_filename(self, fname: Optional[str]) -> tuple[str, str]:
        """helper method for ``on_take_screenshot``"""
        if fname not in {None, False}:
            return fname, _screenshot_writer_name(fname, '')

        #filt = ''
        #default_png_filename = ''

        title = ''
        gui = self.gui
        if gui.title is not None:
            title = self.gui.title

        #dirname_file = os.path.splitext(self.gui.infile_name)[0]
        #default_vtk_filename = f'{dirname_file}.vtu'
        base = ''
        if gui.out_filename is None:
            if self.gui.infile_name is not None:
                base, ext = os.path.splitext(os.path.basename(gui.infile_name))
                #default_png_filename = gui.infile_name
        else:
            base, ext = os.path.splitext(os.path.basename(gui.out_filename))

        default_png_filename = ''
        if base:
            if title:
                default_png_filename = f'{title}_{base}.png'
            else:
                default_png_filename = f'{base}.png'

        file_types = (
            'PNG Image *.png (*.png);; '
            'JPEG Image *.jpg *.jpeg (*.jpg, *.jpeg);; '
            'TIFF Image *.tif *.tiff (*.tif, *.tiff);; '
            'BMP Image *.bmp (*.bmp);; '
            'PostScript Document *.ps (*.ps)')

        title = 'Choose a filename and type'
        fname, flt = save_file_dialog(
            gui, title,
            default_png_filename, file_types)
        #fname, flt = getsavefilename(parent=gui, caption=title, basedir='',
                                     #filters=file_types, selectedfilter=filt,
                                     #options=None)
        if fname in {None, ''}:
            return '', ''
        self.gui.load_actions._set_last_dir(fname)
        #print("fname=%r" % fname)
        #print("flt=%r" % flt)
        return fname, _screenshot_writer_name(fname, flt)

    def _screenshot_setup(self, magnify: Optional[int],
                          render_large: vtkRenderLargeImage) -> tuple[
            dict[str, int], dict[str, int],
            dict[str, float], dict[str, float],
            dict[str, int],
            vtkAxesActor, int]:
        """helper method for ``on_take_screenshot``"""
        settings: Settings = self.settings
        if magnify is None:
            magnify_min = 1
            magnify = settings.magnify if settings.magnify > magnify_min else magnify_min

        if not isinstance(magnify, integer_types):
            msg = 'magnify=%r type=%s' % (magnify, type(magnify))
            raise TypeError(msg)
        self.settings.update_corner_text_size(magnify=magnify)
        # the legend's fixed font is in pixels, so it's scaled with the image
        scalar_bar = self.gui.scalar_bar
        scalar_bar.set_text_size(scalar_bar.text_size, magnify=magnify)

        coord_scale0 = settings.coord_scale
        coord_text_scale0 = settings.coord_text_scale
        linewidth0 = settings.coord_linewidth
        settings.scale_coord(magnify, render=False)
        self.gui.screen_scale_magnify = float(magnify)
        settings.update_coord_text_scale(coord_text_scale0*magnify, render=False)
        #settings.scale_coord_text(magnify, render=False)
        #settings.update_coord_scale(
            #coord_scale=coord_scale0*magnify,
            #coord_text_scale=coord_text_scale0*magnify,
            #linewidth=linewidth0*magnify,
            #render=False)
        render_large.SetMagnification(magnify)

        # multiply linewidth by magnify
        line_widths0 = {}
        point_sizes0 = {}
        for key, geom_actor in self.gui.geometry_actors.items():
            if isinstance(geom_actor, vtkActor):
                prop = geom_actor.GetProperty()
                line_width0 = prop.GetLineWidth()
                point_size0 = prop.GetPointSize()
                line_widths0[key] = line_width0
                point_sizes0[key] = point_size0
                line_width = line_width0 * magnify
                point_size = point_size0 * magnify
                prop.SetLineWidth(line_width)
                prop.SetPointSize(point_size)
                prop.Modified()
            elif isinstance(geom_actor, vtkAxesActor):
                pass
            else:
                raise NotImplementedError(geom_actor)

        # hide corner axis
        axes_actor = self.gui.corner_axis.GetOrientationMarker()
        axes_actor.SetVisibility(False)
        out = (
            line_widths0, point_sizes0, coord_scale0, coord_text_scale0,
            linewidth0, axes_actor, magnify,
        )
        return out

    def _screenshot_teardown(self, line_widths0: dict[str, int],
                             point_sizes0: dict[str, int],
                             coord_scale0: dict[str, float],
                             coord_text_scale0: float,
                             linewidth0: int,
                             axes_actor: vtkAxesActor) -> None:
        """helper method for ``on_take_screenshot``"""
        self.settings.update_corner_text_size(magnify=1.0)
        scalar_bar = self.gui.scalar_bar
        scalar_bar.set_text_size(scalar_bar.text_size)
        # show corner axes
        axes_actor.SetVisibility(True)

        # set linewidth back
        for key, geom_actor in self.gui.geometry_actors.items():
            if isinstance(geom_actor, vtkActor):
                prop = geom_actor.GetProperty()
                prop.SetLineWidth(line_widths0[key])
                prop.SetPointSize(point_sizes0[key])
                prop.Modified()
            elif isinstance(geom_actor, vtkAxesActor):
                pass
            else:
                raise NotImplementedError(geom_actor)
        self.settings.scale_coord(magnify=1.0, render=False)
        self.gui.screen_scale_magnify = 1.0
        self.settings.update_coord_text_scale(coord_text_scale0, render=True)
        #self.settings.scale_coord_text(magnify=1.0, render=True)
        #self.settings.update_coord_scale(coord_scale=coord_scale0,
                                         #coord_text_scale=coord_text_scale0,
                                         #linewidth=linewidth0,
                                         #render=True)

    #---------------------------------------------------------------------------
    def on_save_vtk(self, vtk_filename: Optional[str]=None) -> bool:
        """
        The result of "Export VTK..."
        """
        is_failed = True
        gui = self.gui
        grid = gui.grid
        if grid is None or gui.infile_name is None:
            gui.log_error('Export VTK: no model is loaded')
            return is_failed

        if vtk_filename in {None, False}:
            title = 'Select the VTK file name for export'
            wildcard_delimited = 'VTK (*.vtu);;Legacy VTK (*.vtk)'
            dirname_file = os.path.splitext(self.gui.infile_name)[0]
            default_vtk_filename = f'{dirname_file}.vtu'
            vtk_filename, wildcard = save_file_dialog(
                gui, title,
                default_vtk_filename, wildcard_delimited)
            if not vtk_filename:
                return is_failed
            self.gui.load_actions._set_last_dir(vtk_filename)

        if not str(vtk_filename).lower().endswith(('.vtu', '.vtk')):
            vtk_filename = f'{vtk_filename}.vtu'

        from pyNastran.gui.utils.vtk.vtk_export import get_results_ugrid, write_vtk_ugrid
        vtk_ugrid = get_results_ugrid(gui)
        write_vtk_ugrid(vtk_ugrid, vtk_filename, compression_level=5)
        gui.log_command(f'self.on_save_vtk({str(vtk_filename)!r})')
        is_failed = False
        return is_failed

    def on_export_recipe(self, json_filename: Optional[str]=None) -> bool:
        """
        The result of "Export Headless Recipe..."
        """
        is_failed = True
        gui = self.gui
        if gui.grid is None or gui.infile_name is None:
            gui.log_error('Export Headless Recipe: no model is loaded')
            return is_failed

        if json_filename in {None, False}:
            title = 'Select the headless recipe JSON file name'
            wildcard_delimited = 'Headless Recipe (*.json)'
            dirname_file = os.path.splitext(self.gui.infile_name)[0]
            default_filename = f'{dirname_file}_recipe.json'
            json_filename, unused_wildcard = save_file_dialog(
                gui, title,
                default_filename, wildcard_delimited)
            if not json_filename:
                return is_failed
            self.gui.load_actions._set_last_dir(json_filename)

        if not str(json_filename).lower().endswith('.json'):
            json_filename = f'{json_filename}.json'

        from pyNastran.gui.headless_recipe import export_recipe
        stem = os.path.splitext(os.path.basename(str(json_filename)))[0]
        export_recipe(gui, json_filename, output=f'{stem}.png')
        gui.log_command(f'self.on_export_recipe({str(json_filename)!r})')
        is_failed = False
        return is_failed

    def on_export_3d(self, out_filename: Optional[str]=None) -> str:
        """
        Exports the visible, deformed, clipped 3D view to .html, .glb,
        .gltf, .vtp, or .vtu.
        """
        gui = self.gui
        if gui.grid is None:
            gui.log_error('Export 3D: no model is loaded')
            return ''

        wildcard_delimited = (
            'Interactive 3D HTML (*.html);;'
            'Binary glTF (*.glb);;'
            'glTF (*.gltf);;'
            'VTK PolyData (*.vtp);;'
            'VTK UnstructuredGrid (*.vtu)'
        )
        selected_filter = ''
        if out_filename in {None, False}:
            title = 'Export 3D View'
            if gui.infile_name is not None:
                dirname_file = os.path.splitext(str(gui.infile_name))[0]
                default_filename = f'{dirname_file}.html'
            else:
                default_filename = os.path.join(gui.last_dir, 'model.html')
            out_filename, selected_filter = save_file_dialog(
                gui, title, default_filename, wildcard_delimited)
            if not out_filename:
                return ''
            gui.load_actions._set_last_dir(out_filename)

        out_str = str(out_filename)
        if not os.path.splitext(out_str)[1]:
            ext_map = (
                ('*.glb', '.glb'),
                ('*.gltf', '.gltf'),
                ('*.vtp', '.vtp'),
                ('*.vtu', '.vtu'),
                ('*.html', '.html'),
            )
            ext = '.html'
            for pattern, candidate in ext_map:
                if pattern in selected_filter:
                    ext = candidate
                    break
            out_str = f'{out_str}{ext}'

        from pyNastran.gui.utils.vtk.export_3d import export_3d
        written = export_3d(gui, out_str)
        gui.log_command(f'self.on_export_3d({written!r})')
        return written

    def on_save_pynas(self, pynas_filename: Optional[str]=None,
                      save_as: bool=False) -> str:
        """
        Saves the current GUI state to a ``.pynas`` HDF5 (PyTables) file.

        Parameters
        ----------
        pynas_filename : str; default=None
            Destination path.  When None/False:
            - if ``save_as`` is False and ``gui.pynas_filename`` is already set,
              overwrites ``gui.pynas_filename`` without prompting;
            - otherwise opens a Save File dialog for ``*.pynas``.
        save_as : bool; default=False
            Always prompt for a filename when ``pynas_filename`` is None/False.

        Returns
        -------
        written : str
            The path written, or ``''`` if cancelled / failed.
        """
        gui = self.gui
        if gui.grid is None:
            gui.log_error('Save .pynas: no model is loaded')
            return ''

        if pynas_filename in {None, False}:
            if not save_as and getattr(gui, 'pynas_filename', None):
                pynas_filename = gui.pynas_filename
            else:
                title = 'Save pyNastranGUI Session As' if save_as else 'Save pyNastranGUI Session'
                wildcard = 'pyNastranGUI Session (*.pynas)'
                if getattr(gui, 'pynas_filename', None):
                    default_filename = str(gui.pynas_filename)
                elif gui.infile_name is not None:
                    dirname_file = os.path.splitext(str(gui.infile_name))[0]
                    default_filename = f'{dirname_file}.pynas'
                else:
                    default_filename = os.path.join(gui.last_dir, 'session.pynas')
                pynas_filename, unused_wildcard = save_file_dialog(
                    gui, title, default_filename, wildcard)
                if not pynas_filename:
                    return ''
                gui.load_actions._set_last_dir(pynas_filename)

        out_str = str(pynas_filename)
        if not out_str.lower().endswith('.pynas'):
            out_str = f'{out_str}.pynas'

        from pyNastran.gui.gui_objects.pynas_io import write_pynas
        write_pynas(gui, out_str)
        gui.pynas_filename = out_str
        if hasattr(gui, 'load_actions'):
            gui.load_actions._add_recent_file(out_str, 'pynas')
        gui.log_info(f'Saved session to {out_str!r}')
        gui.log_command(f'self.on_save_pynas({out_str!r})')
        return out_str

    def on_load_pynas(self, pynas_filename: Optional[str]=None,
                      plot: bool=True) -> str:
        """
        Loads a saved ``.pynas`` HDF5 (PyTables) session file into the GUI.

        Parameters
        ----------
        pynas_filename : str; default=None -> popup file dialog
            Path to the ``.pynas`` file.
        plot : bool; default=True
            Activate saved result case and render.

        Returns
        -------
        loaded : str
            The path loaded, or ``''`` if cancelled / failed.
        """
        gui = self.gui
        if pynas_filename in {None, False}:
            from qtpy.compat import getopenfilename
            title = 'Open pyNastranGUI Session'
            wildcard = 'pyNastranGUI Session (*.pynas)'
            pynas_filename, unused_wildcard = getopenfilename(
                parent=gui, caption=title, basedir=gui.last_dir, filters=wildcard)
            if not pynas_filename:
                return ''
            gui.load_actions._set_last_dir(pynas_filename)

        in_str = str(pynas_filename)
        if not os.path.exists(in_str):
            gui.log_error(f'Open .pynas: file {in_str!r} does not exist')
            return ''

        from pyNastran.gui.gui_objects.pynas_io import load_pynas
        load_pynas(gui, in_str, plot=plot)
        if hasattr(gui, 'menu_tools'):
            gui.update_tools_menu()
        if hasattr(gui, 'window_title'):
            gui.window_title = f'{gui.format or "pynas"} - {in_str}'
        if hasattr(gui, 'update_menu_bar'):
            gui.update_menu_bar()
        if hasattr(gui, 'load_actions'):
            gui.load_actions._add_recent_file(in_str, 'pynas')
        gui.log_info(f'Loaded session from {in_str!r}')
        gui.log_command(f'self.on_load_pynas({in_str!r})')
        return in_str

    #---------------------------------------------------------------------------
    def add_alt_geometry(self, grid: vtkUnstructuredGrid,
                         name: str,
                         color: Optional[list[float]]=None,
                         line_width: Optional[int]=None,
                         opacity: Optional[float]=None,
                         representation: Optional[str]=None) -> None:
        """NOTE: color, line_width, opacity are ignored if name already exists"""
        gui = self.gui
        has_geometry_actor = name in gui.geometry_actors

        is_pickable = gui.geometry_properties[name].is_pickable
        quad_mapper = vtkDataSetMapper()

        if has_geometry_actor:
            alt_geometry_actor = gui.geometry_actors[name]
            alt_geometry_actor.GetMapper().SetInputData(grid)
        else:
            quad_mapper.SetInputData(grid)
            alt_geometry_actor = vtkActor()
            if not is_pickable:
                alt_geometry_actor.PickableOff()
                alt_geometry_actor.DragableOff()

            alt_geometry_actor.SetMapper(quad_mapper)
            gui.geometry_actors[name] = alt_geometry_actor

        #geometryActor.AddPosition(2, 0, 2)
        if name in gui.geometry_properties:
            geom = gui.geometry_properties[name]
        else:
            geom = AltGeometry(self, name, color=color, line_width=line_width,
                               opacity=opacity, representation=representation)
            gui.geometry_properties[name] = geom

        color_float: tuple[float, float, float] = geom.color_float
        opacity = geom.opacity
        point_size = geom.point_size
        representation = geom.representation
        line_width = geom.line_width
        #print('color_2014[%s] = %s' % (name, str(color_float)))
        assert isinstance(color_float[0], float), color_float
        assert color_float[0] <= 1.0, color_float

        prop = alt_geometry_actor.GetProperty()
        #prop.SetInterpolationToFlat()    # 0
        #prop.SetInterpolationToGouraud() # 1
        #prop.SetInterpolationToPhong()   # 2
        prop.SetDiffuseColor(color_float)
        prop.SetOpacity(opacity)
        #prop.Update()

        #print('prop.GetInterpolation()', prop.GetInterpolation()) # 1

        if representation == 'point':
            prop.SetRepresentationToPoints()
            prop.RenderPointsAsSpheresOn()
            prop.SetLighting(False)
            #prop.SetInterpolationToFlat()
            prop.SetPointSize(point_size)
        elif representation in ['surface', 'toggle']:
            prop.SetRepresentationToSurface()
            prop.SetLineWidth(line_width)
        elif representation == 'wire':
            prop.SetRepresentationToWireframe()
            prop.SetLineWidth(line_width)

        if not has_geometry_actor:
            self.rend.AddActor(alt_geometry_actor)
        vtkPolyDataMapper().SetResolveCoincidentTopologyToPolygonOffset()

        if geom.is_visible:
            alt_geometry_actor.VisibilityOn()
        else:
            alt_geometry_actor.VisibilityOff()

        #print('current_actors = ', self.geometry_actors.keys())
        alt_geometry_actor.Modified()

    #---------------------------------------------------------------------------
    def GetCamera(self) -> vtkCamera:
        return self.rend.GetActiveCamera()

    @property
    def settings(self) -> Settings:
        return self.gui.settings

    @property
    def rend(self) -> vtkRenderer:
        return self.gui.rend

    @property
    def vtk_interactor(self):
        return self.gui.vtk_interactor


def set_vtk_property_to_unicode(prop: vtkProp | vtkTextProperty, font_filei: str) -> None:
    prop.SetFontFile(font_filei)
    prop.SetFontFamily(VTK_FONT_FILE)

def make_vtk_transform(origin: Optional[np.ndarray],
                       matrix_3x3: Optional[np.ndarray]) -> vtkTransform:
    """makes a vtkTransform"""
    transform = vtkTransform()
    if origin is None and matrix_3x3 is None:
        pass
    elif origin is not None and matrix_3x3 is None:
        #print('origin%s = %s' % (label, str(origin)))
        transform.Translate(*origin)
    elif matrix_3x3 is not None:  # origin can be None
        xform = xform3_to_xform4(matrix_3x3, origin)
        transform.SetMatrix(xform.ravel())
    else:
        raise RuntimeError('unexpected coordinate system')
    return transform

def xform3_to_xform4(matrix_3x3: np.ndarray,
                     origin: Optional[np.ndarray]) -> np.ndarray:
    """
    creates a 4x4 transform
            [[xform_3x3] [origin]]
    xform = [[0        ]    1    ]

    Parameters
    ----------
    origin : (3, ) float ndarray/list/tuple
        the origin
    matrix_3x3 : (3, 3) float ndarray
        a standard Nastran-style coordinate system

    https://www.brainvoyager.com/bv/doc/UsersGuide/CoordsAndTransforms/SpatialTransformationMatrices.html
    """
    xform = np.eye(4, dtype='float32')
    xform[:3, :3] = matrix_3x3
    if origin is not None:
        xform[:3, 3] = origin
    return xform

def _set_base_axes(axes: vtkAxesActor,
                   transform: vtkTransform,
                   coord_type: str, label: str,
                   coord_scale: float,
                   coord_text_scale: float,
                   linewidth: int) -> None:
    """sets the names of the axes"""
    #axes.GetLength() # pi
    #axes.GetNormalizedShaftLength() # (0.8, 0.8, 0.8)
    #axes.GetNormalizedTipLength() # (0.2, 0.2, 0.2)
    #axes.GetOrigin() # (0., 0., 0.)
    #axes.GetScale() # (1., 1., 1.)
    #axes.GetShaftType() # 1
    #axes.GetTotalLength() # (1., 1., 1.)

    yactor = axes.GetYAxisCaptionActor2D()
    zactor = axes.GetZAxisCaptionActor2D()

    axes.SetUserTransform(transform)
    axes.SetTotalLength(coord_scale, coord_scale, coord_scale)
    if coord_type == 'xyz':
        if label:
            xlabel = 'x%s' % label
            ylabel = 'y%s' % label
            zlabel = 'z%s' % label
            axes.SetXAxisLabelText(xlabel)
            axes.SetYAxisLabelText(ylabel)
            axes.SetZAxisLabelText(zlabel)
        #else:
            #xlabel = 'x'
            #ylabel = 'y'
            #zlabel = 'z'
    else:
        if coord_type == 'Rtz':  # cylindrical
            y = 'θ'
            x = 'R'
            z = 'z'
            if font_file:
                yprop = yactor.GetCaptionTextProperty()
                set_vtk_property_to_unicode(yprop, font_file)
            else:
                y = 't'

        elif coord_type == 'Rtp':  # spherical
            x = 'R'
            y = 'θ'
            z = 'Φ'
            if font_file:
                yprop = yactor.GetCaptionTextProperty()
                zprop = zactor.GetCaptionTextProperty()
                set_vtk_property_to_unicode(yprop, font_file)
                set_vtk_property_to_unicode(zprop, font_file)
            else:
                y = 't'
                z = 'p'
        else:  # pragma: no cover
            raise RuntimeError('invalid axis type; coord_type=%r' % coord_type)

        xlabel = '%s%s' % (x, label)
        ylabel = '%s%s' % (y, label)
        zlabel = '%s%s' % (z, label)
        axes.SetXAxisLabelText(xlabel)
        axes.SetYAxisLabelText(ylabel)
        axes.SetZAxisLabelText(zlabel)

    update_axis_text_size(axes, coord_text_scale)

    xaxis = axes.GetXAxisShaftProperty()
    yaxis = axes.GetYAxisShaftProperty()
    zaxis = axes.GetZAxisShaftProperty()
    #lw = xaxis.GetLineWidth()  #  1.0
    xaxis.SetLineWidth(linewidth)
    yaxis.SetLineWidth(linewidth)
    zaxis.SetLineWidth(linewidth)


def _screenshot_writer_name(fname: str, dialog_filter: str) -> str:
    """
    The image writer name ('PNG', 'JPG', 'TIFF', 'BMP', 'PostScript') that
    ``on_take_screenshot`` matches: from the file extension, else from the
    save dialog's filter (e.g., 'JPEG Image *.jpg *.jpeg (*.jpg, *.jpeg)').

    Notes
    -----
    The extension used to be compared without its leading dot and the
    dialog filter text against 'JPG', so every screenshot was a PNG
    (model.jpg was written as model.jpg.png).
    """
    ext = os.path.splitext(fname)[1].lower()
    by_ext = {'.png': 'PNG', '.jpg': 'JPG', '.jpeg': 'JPG', '.tif': 'TIFF', '.tiff': 'TIFF',
              '.bmp': 'BMP', '.ps': 'PostScript'}
    if ext in by_ext:
        return by_ext[ext]
    for word, name in (('JPEG', 'JPG'), ('TIFF', 'TIFF'), ('BMP', 'BMP'),
                       ('PostScript', 'PostScript')):
        if word in dialog_filter:
            return name
    return 'PNG'
