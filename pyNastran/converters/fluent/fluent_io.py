"""Defines the GUI IO file for Fluent."""
from __future__ import annotations
import os
from typing import Any, TYPE_CHECKING, cast
import numpy as np

import vtkmodules
from pyNastran.gui.vtk_interface import vtkTriangle, vtkQuad

from pyNastran.utils.convert import convert_pressure, convert_length
from pyNastran.converters.fluent.fluent import read_fluent, Fluent, compute_cp_force_moment_coefficients
from pyNastran.gui.gui_objects.gui_result import GuiResult, NormalResult
from pyNastran.gui.utils.vtk.vtk_utils import (
    create_vtk_cells_of_constant_element_types, numpy_to_vtk_points)
from pyNastran.gui.utils.vtk.vectorized_geometry import (
    create_offset_arrays, build_vtk_geometry)
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow
    from pyNastran.gui.vtk_interface import vtkUnstructuredGrid
    from pyNastran.gui.gui_objects.settings import (
        OtherSettings)


class FluentIO:
    def __init__(self, gui: MainWindow):
        self.gui = gui
        self.model: Fluent | None = None
        # (cf_total, cm_total, region_dict) from the last Cp integration
        self.force_moment_coefficients = None

    def write_h5(self, h5_group) -> None:
        """Writes the loaded Fluent model to an HDF5 group."""
        if self.model is not None:
            self.model.write_h5(h5_group)

    def load_h5(self, h5_group) -> None:
        """Loads a Fluent model from an HDF5 group."""
        self.model = Fluent(auto_read_write_h5=False, log=self.gui.log, debug=False)
        self.model.load_h5(h5_group)

    def get_fluent_wildcard_geometry_results_functions(self):
        data = ('Fluent',
                'Fluent Field (*.cel)', self.load_fluent_geometry,
                None, None)
        return data

    def load_fluent_geometry(self, fld_filename: str,
                             name: str='main',
                             plot: bool=True):
        gui = self.gui
        model_name = name
        skip_reading = gui._remove_old_geometry(fld_filename)
        if skip_reading:
            return

        log = gui.log
        other_settings: OtherSettings = gui.settings.other_settings
        self.force_moment_coefficients = None
        # ------------------------------------------------------

        if isinstance(fld_filename, Fluent):
            model = fld_filename
        else:
            model = gui.run_in_background(
                read_fluent,
                fld_filename,  # auto_read_write_h5=False,
                log=log, debug=False,
                message=f'Loading {os.path.basename(str(fld_filename))}...',
            )
        model = cast(Fluent, model)
        self.model = model
        assert len(model.result_element_id) > 0, str(model)
        #self.model_type = model.model_type

        node_id = model.node_id
        nodes = model.xyz
        assert len(node_id) == len(np.unique(node_id))

        # Load every region; Regions (Include)/(Remove) are applied as a
        # visibility mask after loading (cfd_regions_obj), so they can be
        # changed live without reloading.
        regions_to_remove = []
        regions_to_include = []

        assert len(model.result_element_id) > 0
        if 1:  # hack fix
            titles = model.titles
            result_element_id, tris, quads, region, results = model.get_filtered_data(
                regions_to_remove, regions_to_include, return_model=False)
        else:  # pragma: no cover
            model2 = model.get_filtered_data(
                regions_to_remove, regions_to_include, return_model=True)
            str(model2)

            result_element_id = model2.result_element_id
            assert len(result_element_id) > 0, result_element_id
            assert len(result_element_id) == len(np.unique(result_element_id))
            tris = model2.tris
            quads = model2.quads
            region = model2.region

            # support multiple results
            titles = model2.titles
            if 0:  # pragma: no cover
                results = model2.results
            else:
                iquad = np.searchsorted(model2.result_element_id, quads[:, 0])
                itri = np.searchsorted(model2.result_element_id, tris[:, 0])
                quad_results = model2.results[iquad, :]
                tri_results = model2.results[itri, :]
                results = np.vstack([quad_results, tri_results])
        assert len(titles)-1 == results.shape[1], (len(titles), results.shape)

        out = model.get_area_centroid_normal(tris, quads)
        (tri_area, quad_area,
         tri_centroid, quad_centroid,
         tri_normal, quad_normal) = out
        normal = np.vstack([quad_normal, tri_normal])
        centroid = np.vstack([quad_centroid, tri_centroid])
        area = np.hstack([quad_area, tri_area])

        nnodes_array = np.hstack([quad_area*0+4, tri_area*0+3])
        del quad_centroid, tri_centroid, quad_area, tri_area

        used_node_id = np.unique(np.hstack([
            tris[:, 2:].ravel(),
            quads[:, 2:].ravel(),
        ]))
        if len(used_node_id) != len(node_id):
            # filter unused nodes
            inode_used = np.searchsorted(node_id, used_node_id)
            node_id = node_id[inode_used]
            nodes = nodes[inode_used, :]

        # titles includes the element id column; results does not:
        #   titles      = ['ShellID', 'Pressure', 'Pressure Coefficient', ...]
        #   titles_list = [           'Pressure', 'Pressure Coefficient', ...]
        #   results     = [            Pressure,   Pressure Coefficient,  ...]
        # so titles_list.index(name) is the results column.
        # titles may be a numpy array (from read_daten), so make a list for .index()
        titles_list = list(titles[1:])
        assert len(titles_list) == results.shape[1], (titles_list, results.shape)
        nelement = len(result_element_id)
        assert len(result_element_id) == len(region), f'neids={len(result_element_id)} nregion={len(region)}'

        assert nodes is not None
        nodes = gui.scale_length(nodes)
        units_pressure_in = other_settings.units_model_in[-1]
        units_pressure_out = other_settings.units_pressure

        # the header doesn't say if 'Pressure' is a pressure or a Cp
        is_pressure_cp = (other_settings.fluent_pressure_type == 'cp')
        if is_pressure_cp and 'Pressure' in titles_list:
            log.info('fluent_pressure_type=cp; "Pressure" is a pressure '
                     'coefficient (no unit conversion)')
        if (not is_pressure_cp and units_pressure_in not in {'', 'unitless'}
                and 'Pressure' in titles_list):
            ipressure = titles_list.index('Pressure')
            results[:, ipressure] = convert_pressure(
                results[:, ipressure],
                units_pressure_in, units_pressure_out)

        cp_name = ''
        if 'Pressure Coefficient' in titles_list:
            cp_name = 'Pressure Coefficient'
        elif is_pressure_cp and 'Pressure' in titles_list:
            cp_name = 'Pressure'
        if cp_name:
            icp = titles_list.index(cp_name)
            cp = results[:, icp]
            self.force_moment_coefficients = compute_cp_force_moment_coefficients(
                cp, area, centroid, normal, region,
                sref=other_settings.sref,
                cref=other_settings.cref,
                bref=other_settings.bref,
                xyz_ref=other_settings.xyz_ref,
                units_length_in=other_settings.units_model_in[0],
                units_length_out=other_settings.units_length,
                log_info=gui.log_info)

        _set_cfd_regions(gui, region, area, centroid, normal,
                         results, titles_list, model_name,
                         is_pressure_cp=is_pressure_cp)

        nnodes = len(nodes)
        gui.nnodes = nnodes
        gui.nelements = nelement

        gui.log.info(f'nnodes={gui.nnodes:d} nelements={gui.nelements:d}')
        ugrid = gui.grid
        ugrid.Allocate(gui.nelements, 1000)

        points = numpy_to_vtk_points(nodes)
        ugrid.SetPoints(points)
        log.info('created vtk points')

        xmax, ymax, zmax = nodes.max(axis=0)
        xmin, ymin, zmin = nodes.min(axis=0)
        gui.log_info("xmin=%s xmax=%s dx=%s" % (xmin, xmax, xmax-xmin))
        gui.log_info("ymin=%s ymax=%s dy=%s" % (ymin, ymax, ymax-ymin))
        gui.log_info("zmin=%s zmax=%s dz=%s" % (zmin, zmax, zmax-zmin))
        dim_max = max(xmax-xmin, ymax-ymin, zmax-zmin)

        _create_elements(ugrid, node_id, tris, quads)
        log.info('created vtk elements')

        gui.nid_map = {}
        gui.create_global_axes(dim_max)

        ugrid.Modified()

        # loadSTLResults - regions/loads
        gui.scalar_bar_actor.VisibilityOff()
        gui.scalar_bar_actor.Modified()

        cases = {}
        gui.isubcase_name_map = {}
        idi = 1

        gui.isubcase_name_map[idi] = ('Fluent', '')
        form, cases = _fill_fluent_case(
            cases, idi, node_id, result_element_id,
            region, results, titles, normal,
            nnodes_array, model.result_labels)

        gui.node_ids = node_id
        gui.element_ids = result_element_id
        #log.debug(f'running _finish_results_io2')
        gui._finish_results_io2(model_name, form, cases)
        if gui.cfd_regions_obj is not None:
            gui.cfd_regions_obj.apply_settings()
        #log.info(f'finished')


def _set_cfd_regions(gui: MainWindow,
                     region: np.ndarray,
                     area: np.ndarray,
                     centroid: np.ndarray,
                     normal: np.ndarray,
                     results: np.ndarray,
                     titles_list: list[str],
                     model_name: str,
                     is_pressure_cp: bool=False) -> None:
    """
    Stores the per-element data for the CFD Regions menu
    (live show/hide and multi-region load summation)

    area/centroid are in the model units, so they're scaled to the GUI
    length units (the same as the nodes).  Pressure has already been
    converted to units_pressure, unless is_pressure_cp (fluent_pressure_type='cp'),
    where 'Pressure' is a pressure coefficient.
    """
    length_factor = float(gui.scale_length(np.ones(1))[0])
    pressures = {}
    pressure_kinds = {
        'Pressure': 'cp' if is_pressure_cp else 'pressure',
        'Pressure Coefficient': 'cp',
    }
    for name in ('Pressure', 'Pressure Coefficient'):
        if name in titles_list:
            pressures[name] = results[:, titles_list.index(name)]
    if gui.cfd_regions_obj is None:
        # the CFD Regions plugin isn't loaded
        return
    gui.cfd_regions_obj.set_model(
        region, area * length_factor**2, gui.scale_length(centroid), normal,
        pressures, model_name=model_name,
        pressure_kinds={name: pressure_kinds[name] for name in pressures})


def _create_elements(ugrid: vtkUnstructuredGrid,
                     node_id: np.ndarray,
                     tris: np.ndarray,
                     quads: np.ndarray) -> None:
    cell_type_list = []
    cell_offset_list = []

    nquad = len(quads)
    ntri = len(tris)
    cell_offset0 = 0
    n_nodes_list = []

    assert tris.shape[1] == 5, tris.shape
    assert quads.shape[1] == 6, quads.shape
    tri_nodes = tris[:, 2:]
    quad_nodes = quads[:, 2:]
    assert tri_nodes.shape[1] == 3, tri_nodes.shape
    assert quad_nodes.shape[1] == 4, quad_nodes.shape
    assert node_id.min() >= 1, node_id.min()
    all_nodes = np.unique(np.hstack([tri_nodes.ravel(), quad_nodes.ravel()]))
    assert all_nodes.min() >= 1, all_nodes.min()
    missing_nodes = np.setdiff1d(all_nodes, node_id)
    assert len(missing_nodes) == 0, missing_nodes

    elements_list = []
    etypes = []
    if nquad:
        #elem.GetCellType() = 9  # vtkQuad
        iquad_nodes = np.searchsorted(node_id, quad_nodes)
        elements_list.append(iquad_nodes)
        etypes.append('quad4')
        cell_type = 9
        dnode = 4
        cell_offset0, n_nodesi, cell_typei, cell_offseti = create_offset_arrays(
            node_id, quad_nodes,
            nquad, cell_type, cell_offset0, dnode)
        n_nodes_list.append(n_nodesi.ravel())
        cell_type_list.append(cell_typei)
        cell_offset_list.append(cell_offseti)

    if ntri:
        itri_nodes = np.searchsorted(node_id, tri_nodes)
        etypes.append('tri3')
        elements_list.append(itri_nodes)
        #elem.GetCellType() = 5  # vtkTriangle
        cell_type = 5
        dnode = 3
        cell_offset0, n_nodesi, cell_typei, cell_offseti = create_offset_arrays(
            node_id, tri_nodes,
            ntri, cell_type, cell_offset0, dnode)
        n_nodes_list.append(n_nodesi.ravel())
        cell_type_list.append(cell_typei)
        cell_offset_list.append(cell_offseti)

    create_vtk_cells_of_constant_element_types(ugrid, elements_list, etypes)
    return


def _fill_fluent_case(cases: dict[int, Any],
                      idi: int,
                      node_id: np.ndarray,
                      element_id: np.ndarray,
                      region: np.ndarray,
                      results: np.ndarray,
                      titles: list[str],
                      normal: np.ndarray,
                      nnodes_array: np.ndarray,
                      result_labels: dict[str, dict[int, str]] | None=None,
                      ) -> tuple[list[tuple[str, int, list]], dict[int, Any]]:
    """
    adds the sidebar results

    result_labels : {title: {code: label}}; default=None
        string columns (Fluent.result_labels): shown with their labels
    """
    result_labels = result_labels or {}
    # reorg the ids
    #element_ids = np.unique(np.hstack([tris[:, 0], quads[:, 0]]))
    #colormap = ''
    icase = 0
    itime = 0
    colormap = ''

    nid_res = GuiResult(idi, header='NodeID', title='NodeID',
                        location='node', scalar=node_id)
    eid_res = GuiResult(idi, header='ElementID', title='ElementID',
                        location='centroid', scalar=element_id)
    region_res = GuiResult(idi, header='Region', title='Region',
                           location='centroid', scalar=region)

    nxyz_res = NormalResult(0, 'Normals', 'Normals',
                            nlabels=2, labelsize=5, ncolors=2,
                            #colormap=colormap,
                            data_format='%.1f',
                            uname='NormalResult')
    nx_res = GuiResult(idi, 'normal_x', 'NormalX', 'centroid', normal[:, 0],
                       data_format='%.3f', colormap=colormap, uname='NormalX')
    ny_res = GuiResult(idi, 'normal_y', 'NormalY', 'centroid', normal[:, 1],
                       data_format='%.3f', colormap=colormap, uname='NormalY')
    nz_res = GuiResult(idi, 'normal_z', 'NormalZ', 'centroid', normal[:, 2],
                       data_format='%.3f', colormap=colormap, uname='NormalZ')

    nnodes_res = GuiResult(idi, 'nnodes', 'Nnodes', 'centroid', nnodes_array,
                           data_format='%.0f', colormap=colormap, uname='Nnodes')

    assert len(element_id) == len(region), f'neids={len(element_id)} nregion={len(region)}'
    cases[icase] = (nid_res, (itime, 'NodeID'))
    cases[icase + 1] = (eid_res, (itime, 'ElementID'))
    cases[icase + 2] = (region_res, (itime, 'Region'))

    cases[icase + 3] = (nxyz_res, (itime, 'Normal'))
    cases[icase + 4] = (nx_res, (itime, 'NormalX'))
    cases[icase + 5] = (ny_res, (itime, 'NormalY'))
    cases[icase + 6] = (nz_res, (itime, 'NormalZ'))
    cases[icase + 7] = (nnodes_res, (itime, 'Nnodes'))

    form = [
        ('NodeID', icase, []),
        ('ElementID', icase + 1, []),
        ('Region', icase + 2, []),

        ('Normal', icase + 3, []),
        ('NormalX', icase + 4, []),
        ('NormalY', icase + 5, []),
        ('NormalZ', icase + 6, []),
        ('Nnodes', icase + 7, []),
    ]
    icase += 8

    for i, title in enumerate(titles[1:]):
        result = results[:, i]
        assert len(element_id) == len(result)
        # results are stored as floats; show whole-number columns (ids, flags) as ints
        if len(result) and np.all(np.isfinite(result)) and np.all(result == np.round(result)) and np.abs(result).max() < 2**31:
            result = result.astype('int32')
        labels = result_labels.get(str(title))   # string column: int codes + labels
        if labels is not None and result.dtype.kind != 'i':
            labels = None   # codes must be whole numbers
        pressure_res = GuiResult(idi, header=title, title=title,
                                 location='centroid', scalar=result, labels=labels)
        cases[icase] = (pressure_res, (itime, title))
        formi = (title, icase, [])
        form.append(formi)
        icase += 1
    return form, cases
