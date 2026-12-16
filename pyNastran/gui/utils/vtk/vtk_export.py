"""
Exports the GUI geometry/results to *.vtu/*.vtk for any GUI format

defines:
 - get_results_ugrid(gui)
 - save_gui_results(gui, vtk_ugrid)
 - write_vtk_ugrid(vtk_ugrid, vtk_filename, compression_level=5)

Notes
-----
This module doesn't import the BDF/OP2 readers, so formats other than
Nastran can export without loading them.
"""
from __future__ import annotations
from typing import Any

import numpy as np

from vtkmodules.vtkCommonDataModel import vtkPointData, vtkCellData
from vtkmodules.vtkIOXML import vtkXMLUnstructuredGridWriter
from vtkmodules.vtkIOLegacy import vtkUnstructuredGridWriter

from cpylog import SimpleLogger

from pyNastran.utils import PathLike
from pyNastran.gui.vtk_interface import vtkUnstructuredGrid
from pyNastran.gui.utils.vtk.base_utils import numpy_to_vtk
from pyNastran.gui.gui_objects.gui_result import GuiResult, GridPointForceResult, NormalResult, check_title
from pyNastran.gui.gui_objects.displacements import VectorTable
from pyNastran.gui.gui_objects.displacement_results import DisplacementResults2
from pyNastran.gui.gui_objects.force_results import ForceResults2
from pyNastran.converters.nastran.gui.result_objects.simple_table_results import SimpleTableResults
from pyNastran.converters.nastran.gui.result_objects.layered_table_results import LayeredTableResults
from pyNastran.converters.nastran.gui.result_objects.solid_stress_results import SolidStrainStressResults2
from pyNastran.converters.nastran.gui.result_objects.composite_stress_results import CompositeStrainStressResults2
from pyNastran.converters.nastran.gui.result_objects.plate_stress_results import PlateStrainStressResults2


def save_gui_results(gui,
                         vtk_ugrid: vtkUnstructuredGrid) -> int:
    """
    Adds the GUI result cases to the point/cell data of a vtkUnstructuredGrid

    Works for any GUI format; the dispatch is on the result object type.

    Parameters
    ----------
    gui : MainWindow / FakeGUIMethods
        a GUI with the geometry and results loaded
    vtk_ugrid : vtkUnstructuredGrid
        the grid to add the results to (e.g., a shallow copy of gui.grid)

    Returns
    -------
    narrays : int
        the number of vtk arrays that were added

    Notes
    -----
    - Complex results are written as 2 arrays: '<title>_real' and
      '<title>_imag'.
    - GridPointForceResult is skipped; it's an interactive (cutting
      plane) result with no per-node data.
    - Arrays are deep copied because most fringes are temporary numpy
      arrays; a shallow (deep=0) vtk array would point to freed memory
      by the time the writer runs.
    """
    log = gui.log

    point_data = vtk_ugrid.GetPointData()
    cell_data = vtk_ugrid.GetCellData()
    narrays0 = point_data.GetNumberOfArrays() + cell_data.GetNumberOfArrays()

    used_titles: set[str] = set()
    for key, case_data in gui.result_cases.items():
        icase = key
        case, index_name = case_data
        if isinstance(case, GridPointForceResult):
            log.debug(f'skipping GridPointForceResult icase={icase}; it is interactive')
            continue

        if isinstance(case, NormalResult):
            if case.normals is None:
                continue
            titlei = f'icase={icase}; {case.title}'
            _add_result('centroid', titlei, case.normals, used_titles,
                        point_data, cell_data)
            continue

        if isinstance(case, VectorTable):
            # ForceTableResults, DisplacementResults, ElementalTableResults
            _save_vector_table_results(icase, case, index_name, used_titles,
                                       point_data, cell_data, log)
            continue

        if isinstance(case, SimpleTableResults):
            _save_simple_table_results(icase, case, key, index_name, used_titles,
                                       point_data, cell_data)
            continue

        if isinstance(case, LayeredTableResults):
            if len(case.form_names) == 0:
                continue
            _save_layered_table_results(icase, case, key, index_name, used_titles,
                                        point_data, cell_data)
            continue

        if isinstance(case, (DisplacementResults2, ForceResults2)):
            vector, *unused_junk = case.get_vector_data_dense(*index_name)
            titlei = f'icase={icase}; ' + case.get_annotation(*index_name).replace(' = ', '=')
            _add_result(case.location, titlei, vector, used_titles,
                        point_data, cell_data)
        elif isinstance(case, (CompositeStrainStressResults2, PlateStrainStressResults2,
                               SolidStrainStressResults2)):
            fringe = case.get_fringe_result(*index_name)
            titlei = f'icase={icase}; ' + case.get_annotation(*index_name).replace(' = ', '=')
            location = case.get_location(*index_name)
            _add_result(location, titlei, fringe, used_titles,
                        point_data, cell_data)
        elif isinstance(case, GuiResult):
            # includes FaceResult and GuiResultIDs
            if case.scalar is None:
                continue
            titlei = f'icase={icase}; {case.title}'
            if case.subcase_id > 0:
                titlei = f'icase={icase}; {case.title}_subcase={case.subcase_id:d}'
            _add_result(case.location, titlei, case.scalar, used_titles,
                        point_data, cell_data)
        else:
            # other formats (e.g., Cart3dGeometry); use the generic sidebar API
            _save_generic_result(icase, case, index_name, used_titles,
                                 vtk_ugrid, point_data, cell_data, log)
    narrays =point_data.GetNumberOfArrays() + cell_data.GetNumberOfArrays() - narrays0
    return narrays


def _add_result(location: str, title: str, res: np.ndarray,
                used_titles: set[str],
                point_data: vtkPointData, cell_data: vtkCellData) -> None:
    """
    Adds a real or complex result to the point/cell data

    Parameters
    ----------
    location : str
        'node' or 'centroid'
    title : str
        the array name; made unique with check_title
    res : (n,) or (n, m) np.ndarray
        the real/complex result
    used_titles : set[str]
        the names that have already been used (updated in place)

    Notes
    -----
    Complex results are split into '<title>_real' and '<title>_imag'
    because vtk arrays must be real.
    """
    res = np.asarray(res)
    if np.iscomplexobj(res):
        pairs = [(f'{title}_real', res.real), (f'{title}_imag', res.imag)]
    else:
        pairs = [(title, res)]

    for titlei, resi in pairs:
        titlei = check_title(titlei, used_titles)
        vtk_array = numpy_to_vtk(np.ascontiguousarray(resi), deep=1, array_type=None)
        vtk_array.SetName(titlei)
        add_vtk_array(location, point_data, cell_data, vtk_array)


def _save_generic_result(icase: int,
                         case,
                         index_name: tuple[int, Any],
                         used_titles: set[str],
                         vtk_ugrid: vtkUnstructuredGrid,
                         point_data: vtkPointData, cell_data: vtkCellData,
                         log: SimpleLogger) -> None:
    """
    Adds a result using the GuiResultCommon API that the sidebar uses

    This is the fallback for result classes without a dedicated writer
    (e.g., Cart3dGeometry).  The vector is used if it exists, otherwise
    the fringe.

    Notes
    -----
    Results whose length doesn't match the number of points/cells (e.g.,
    a result on an alternate geometry) are skipped with a warning.
    """
    i, name = index_name
    fringe, vector = case.get_fringe_vector_result(i, name)
    res = vector if vector is not None else fringe
    if res is None:
        return
    location = case.get_location(i, name)
    if location == 'node':
        nexpected = vtk_ugrid.GetNumberOfPoints()
    elif location == 'centroid':
        nexpected = vtk_ugrid.GetNumberOfCells()
    else:
        log.warning(f'skipping icase={icase} {type(case).__name__}; location={location!r}')
        return
    res = np.asarray(res)
    if res.shape[0] != nexpected:
        log.warning(f'skipping icase={icase} {type(case).__name__}; '
                    f'nresults={res.shape[0]} != n{location}={nexpected}')
        return

    annotation = str(case.get_annotation(i, name)).replace(' = ', '=')
    titlei = f'icase={icase}; {annotation}'
    if getattr(case, 'subcase_id', 0) > 0:
        titlei += f'_subcase={case.subcase_id:d}'
    _add_result(location, titlei, res, used_titles,
                point_data, cell_data)


def _save_vector_table_results(icase: int,
                               case: VectorTable,
                               index_name: tuple[int, str],
                               used_titles: set[str],
                               point_data: vtkPointData, cell_data: vtkCellData,
                               log: SimpleLogger) -> None:
    """
    Adds a (legacy) VectorTable result for all times

    Handles ForceTableResults, DisplacementResults and ElementalTableResults.
    Only the itime=0 case is used because the dxyz array holds every time.
    """
    if index_name[0] != 0:
        return
    dxyz = case.dxyz
    if dxyz.ndim == 2:
        titlei = f'icase={icase}; {case.titles[0]}_subcase={case.subcase_id}'
        _add_result(case.location, titlei, dxyz, used_titles,
                    point_data, cell_data)
    elif dxyz.ndim == 3:
        for itime, header in enumerate(case.headers):
            #'Displacement T_XYZ: Static'
            #'Eigenvectors T_XYZ: mode = 1; freq = 9.31323e-10 Hz'
            header2 = header.replace(' = ', '=')
            titlei = f'icase={icase}; {header2}_subcase={case.subcase_id}'
            _add_result(case.location, titlei, dxyz[itime, :, :], used_titles,
                        point_data, cell_data)
    else:
        log.warning(f'cannot add {str(case)!r}; dxyz.shape={dxyz.shape}')


def _save_simple_table_results(icase: int,
                               case: SimpleTableResults,
                               key: int,
                               index_name: tuple[int, tuple[int, int, str]],
                               used_titles: set[str],
                               point_data: vtkPointData, cell_data: vtkCellData) -> None:
    """adds a SimpleTableResults/PlateForceTableResults result"""
    # (1, (0, 0, 'Static'))
    name = index_name[1]
    (unused_itime, imethod, header) = name
    header2 = header.replace(' = ', '=')
    method = case.methods[imethod]
    titlei = f'icase={icase}; {case.uname}: {method}_{header2}_subcase={case.subcase_id}'
    fringe, vector = case.get_fringe_vector_result(key, name)
    res = vector if vector is not None else fringe
    _add_result(case.location, titlei, res, used_titles,
                point_data, cell_data)


def _save_layered_table_results(icase: int,
                                case: LayeredTableResults,
                                key: int,
                                index_name: tuple[int, tuple[int, int, int, str]],
                                used_titles: set[str],
                                point_data: vtkPointData, cell_data: vtkCellData) -> None:
    """adds a LayeredTableResults result"""
    assert case.location == 'centroid', case
    #(1, (0, 0, 'Static')) = index_name
    name = index_name[1]
    (itime, ilayer, imethod, unused_header) = name
    try:
        form_name = case.form_names[itime, ilayer, imethod]
    except TypeError:
        msg = (f'itime={itime!r} ilayer={ilayer!r} imethod={imethod}\n'
               f'case.form_names={case.form_names}')
        raise TypeError(msg)

    titlei = f'icase={icase}; {form_name}_subcase={case.subcase_id}'
    fringe, vector = case.get_fringe_vector_result(key, name)
    res = vector if vector is not None else fringe
    _add_result(case.location, titlei, res, used_titles,
                point_data, cell_data)


def get_results_ugrid(gui) -> vtkUnstructuredGrid:
    """
    Gets a copy of the GUI grid with all the result cases added

    The GUI grid is shallow copied and its existing point/cell arrays
    (e.g., the currently displayed fringe) are dropped, so exporting
    doesn't modify the GUI and repeated exports don't duplicate arrays.
    """
    vtk_ugrid = vtkUnstructuredGrid()
    vtk_ugrid.ShallowCopy(gui.grid)
    vtk_ugrid.GetPointData().Initialize()
    vtk_ugrid.GetCellData().Initialize()
    save_gui_results(gui, vtk_ugrid)
    return vtk_ugrid


def write_vtk_ugrid(vtk_ugrid: vtkUnstructuredGrid,
                    vtk_filename: PathLike,
                    compression_level: int=5) -> None:
    """
    Writes a vtkUnstructuredGrid to a *.vtu (xml) or *.vtk (legacy binary) file

    Parameters
    ----------
    vtk_ugrid : vtkUnstructuredGrid
        the grid with results
    vtk_filename : PathLike
        the *.vtu or *.vtk file
    compression_level : int; default=5
        LZMA compression level (0-9); applies only to vtu
    """
    filename = str(vtk_filename)
    filename_lower = filename.lower()
    if filename_lower.endswith('.vtk'):
        writer = vtkUnstructuredGridWriter()
        writer.SetFileName(filename)
        writer.SetFileTypeToBinary()
    elif filename_lower.endswith('.vtu'):
        writer = vtkXMLUnstructuredGridWriter()
        writer.SetFileName(filename)
        writer.SetCompressorTypeToLZMA()
        writer.SetCompressionLevel(compression_level)
    else:  # pragma: no cover
        raise ValueError(f'expected vtu/vtk file; filename={filename!r}')
    writer.SetInputData(vtk_ugrid)
    out = writer.Write()
    assert out == 1, out


def add_vtk_array(location: str,
                  point_data: vtkPointData,
                  cell_data: vtkCellData,
                  vtk_array) -> None:
    """adds a vtk array to the point ('node') or cell ('centroid') data"""
    if location == 'node':
        point_data.AddArray(vtk_array)
    else:
        assert location == 'centroid'
        cell_data.AddArray(vtk_array)
    return
