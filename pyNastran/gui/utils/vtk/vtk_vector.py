# coding: utf-8
from __future__ import annotations
from typing import Optional

from vtkmodules.vtkCommonCore import vtkPoints, vtkScalarsToColors
from vtkmodules.vtkCommonTransforms import vtkTransform
from vtkmodules.vtkRenderingCore import vtkActor
from vtkmodules.vtkRenderingLOD import vtkLODActor
from vtkmodules.vtkFiltersSources import vtkArrowSource, vtkLineSource
from vtkmodules.vtkFiltersCore import vtkAppendPolyData, vtkGlyph3D
from vtkmodules.vtkFiltersGeneral import vtkTransformFilter

from pyNastran.gui.vtk_rendering_core import vtkPolyDataMapper
from pyNastran.gui.vtk_interface import vtkUnstructuredGrid, vtkPolyData
from pyNastran.gui.gui_objects.vector_glyphs import VectorGlyphs
from pyNastran.gui.utils.vtk.base_utils import numpy_to_vtk
from pyNastran.gui.utils.vtk.vtk_utils import numpy_to_vtk_points


def build_glyph(grid: vtkUnstructuredGrid) -> tuple[vtkArrowSource, vtkGlyph3D,
                                                    vtkPolyDataMapper, vtkLODActor]:
    """builds the glyph actor"""
    glyphs = vtkGlyph3D()
    #if filter_small_forces:
        #glyphs.SetRange(0.5, 1.)

    glyphs.SetVectorModeToUseVector()
    #apply_color_to_glyph = False
    #if apply_color_to_glyph:
    #glyphs.SetScaleModeToScaleByScalar()
    glyphs.SetScaleModeToScaleByVector()
    glyphs.SetColorModeToColorByScale()
    #glyphs.SetColorModeToColorByScalar()  # super tiny
    #glyphs.SetColorModeToColorByVector()  # super tiny

    glyphs.ScalingOn()
    glyphs.ClampingOn()
    #glyphs.Update()

    glyph_source = vtkArrowSource()
    #glyph_source.InvertOn()  # flip this arrow direction
    glyphs.SetInputData(grid)


    glyphs.SetSourceConnection(glyph_source.GetOutputPort())
    #glyphs.SetScaleModeToDataScalingOff()
    #glyphs.SetScaleFactor(10.0)  # bwb
    #glyphs.SetScaleFactor(1.0)  # solid-bending
    glyph_mapper = vtkPolyDataMapper()
    glyph_mapper.SetInputConnection(glyphs.GetOutputPort())
    glyph_mapper.ScalarVisibilityOff()

    arrow_actor = vtkLODActor()
    arrow_actor.SetMapper(glyph_mapper)

    prop = arrow_actor.GetProperty()
    prop.SetColor(1., 0., 0.)
    #self.grid.GetPointData().SetActiveVectors(None)
    arrow_actor.SetVisibility(False)
    return glyph_source, glyphs, glyph_mapper, arrow_actor


def make_glyph_source(style: str) -> vtkPolyData:
    """
    Makes a unit-length glyph shape along +x

    Parameters
    ----------
    style : str
        'arrow' : x=0 (tail) to 1 (head)
        'double_arrow' : heads at x=-0.5 and 0.5
        'line' : x=-0.5 to 0.5

    Returns
    -------
    source : vtkPolyData
        the shape (a data object, so the glyph filter keeps it alive)
    """
    if style == 'arrow':
        arrow = vtkArrowSource()
        arrow.Update()
        return arrow.GetOutput()
    if style == 'line':
        line = vtkLineSource()
        line.SetPoint1(-0.5, 0., 0.)
        line.SetPoint2(0.5, 0., 0.)
        line.Update()
        return line.GetOutput()
    if style != 'double_arrow':
        raise ValueError(f'style={style!r}; expected arrow, double_arrow, or line')

    # two half-length arrows, tail to tail at the origin; only x is scaled,
    # so the heads are as wide as a single arrow's
    append = vtkAppendPolyData()
    for angle in (0., 180.):
        arrow = vtkArrowSource()
        transform = vtkTransform()
        transform.RotateZ(angle)
        transform.Scale(0.5, 1., 1.)
        transform_filter = vtkTransformFilter()
        transform_filter.SetInputConnection(arrow.GetOutputPort())
        transform_filter.SetTransform(transform)
        transform_filter.Update()
        append.AddInputData(transform_filter.GetOutput())
    append.Update()
    return append.GetOutput()


def build_vector_glyph_actor(glyphs: VectorGlyphs,
                             lookup_table: Optional[vtkScalarsToColors]=None,
                             color: tuple[float, float, float]=(1., 1., 0.),
                             line_width: float=2.0) -> Optional[vtkActor]:
    """
    Builds an actor that draws a glyph at each point

    Parameters
    ----------
    glyphs : VectorGlyphs
        the points, vectors (their length is the glyph length), values, and
        style
    lookup_table : vtkScalarsToColors; default=None
        colors the glyphs by ``glyphs.values`` over the lookup table range
        (e.g., the legend's color function); None or no values -> ``color``
    color : (r, g, b) float; default=yellow
        the color of uncolored glyphs (visible on red/blue faces)
    line_width : float; default=2.0
        the 'line' style width (pixels)

    Returns
    -------
    actor : vtkActor or None
        None -> no drawable glyphs (NaN/zero-length vectors are dropped);
        the caller adds it to the renderer

    Notes
    -----
    The source shape is passed as data (``SetSourceData``), not a
    connection; a temporary vtkArrowSource connection is garbage collected
    and then segfaults.
    """
    glyphs = glyphs.finite()
    if len(glyphs.xyz) == 0:
        return None
    poly = vtkPolyData()
    points = vtkPoints()
    numpy_to_vtk_points(glyphs.xyz, points=points, dtype='<f', deep=1)
    poly.SetPoints(points)
    point_data = poly.GetPointData()
    point_data.SetVectors(numpy_to_vtk(glyphs.vectors, deep=1))
    is_colored = lookup_table is not None and glyphs.values is not None
    if is_colored:
        point_data.SetScalars(numpy_to_vtk(glyphs.values.astype('float32'), deep=1))

    glyph_filter = vtkGlyph3D()
    glyph_filter.SetInputData(poly)
    glyph_filter.SetSourceData(make_glyph_source(glyphs.style))
    glyph_filter.SetVectorModeToUseVector()
    glyph_filter.SetScaleModeToScaleByVector()
    glyph_filter.SetScaleFactor(1.0)
    glyph_filter.OrientOn()
    if is_colored:
        glyph_filter.SetColorModeToColorByScalar()

    mapper = vtkPolyDataMapper()
    mapper.SetInputConnection(glyph_filter.GetOutputPort())
    if is_colored:
        mapper.SetLookupTable(lookup_table)
        mapper.UseLookupTableScalarRangeOn()
    else:
        mapper.ScalarVisibilityOff()

    actor = vtkActor()
    actor.SetMapper(mapper)
    prop = actor.GetProperty()
    if not is_colored:
        prop.SetColor(*color)
    if glyphs.style == 'line':
        prop.SetLineWidth(line_width)
    return actor
