"""Defines the GUI IO file for Cart3d."""
import os
import collections

import numpy as np

from pyNastran.utils.numpy_utils import integer_types
from pyNastran.gui.qt_files.colors import (
    RED_FLOAT, BLUE_FLOAT, GREEN_FLOAT, PINK_FLOAT, YELLOW_FLOAT)
from pyNastran.gui.gui_objects.gui_result import GuiResult
from pyNastran.gui.gui_objects.pynas_model_h5 import write_gui_io_h5, load_gui_io_h5
from pyNastran.gui.utils.vtk.vtk_utils import (
    create_vtk_cells_of_constant_element_type, numpy_to_vtk_points)
from pyNastran.converters.cart3d.cart3d import (
    read_cart3d, Cart3D, get_area_centroid_normals)
from pyNastran.converters.fluent.fluent import compute_cp_force_moment_coefficients
from pyNastran.converters.cart3d.cart3d_result import Cart3dGeometry

from pyNastran.converters.cart3d.input_c3d_reader import read_input_c3d
from pyNastran.converters.cart3d.input_cntl_reader import read_input_cntl


class Cart3dIO:
    """Defines the GUI class for Cart3d."""
    def __init__(self, gui):
        self.gui = gui
        self.data_map = None
        self.model = Cart3D()
        # (cf_total, cm_total, region_dict) from the last Cp integration
        self.force_moment_coefficients = None

    def write_h5(self, h5_group) -> None:
        """Writes the loaded Cart3D model to an HDF5 group."""
        write_gui_io_h5(self, h5_group, ('model', 'data_map', 'force_moment_coefficients'))

    def load_h5(self, h5_group) -> None:
        """Loads a Cart3D model from an HDF5 group."""
        load_gui_io_h5(self, h5_group, ('model', 'data_map', 'force_moment_coefficients'))

    def get_cart3d_wildcard_geometry_results_functions(self):
        """
        gets the Cart3d wildcard loader used in the file load menu
        """
        data = ('Cart3d',
                'Cart3d (*.tri; *.triq)', self.load_cart3d_geometry,
                'Cart3d (*.triq)', self.load_cart3d_results)
        return data

    def _remove_old_cart3d_geometry(self, filename, model_name):
        #return
        #if model_name != 'main':
            #return
        #return self._remove_old_geometry(filename)
        gui = self.gui
        gui.eid_map = {}
        gui.nid_map = {}
        if filename is None:
            self.gui.scalar_bar_actor.VisibilityOff()
            skip_reading = True
        else:
            gui.turn_corner_text_off()
            gui.grid.Reset()

            gui.result_cases = {}
            gui.ncases = 0
            try:
                del gui.case_keys
                del gui.icase
                del gui.isubcase_name_map
            except Exception:
                # print("cant delete geo")
                pass

            #print(dir(self))
            skip_reading = False
        #self.scalar_bar_actor.VisibilityOff()
        gui.scalar_bar_actor.Modified()
        return skip_reading

    def load_cart3d_geometry(self, cart3d_filename: str,
                             name: str='main', plot=True):
        """
        The entry point for Cart3d geometry loading.

        Parameters
        ----------
        cart3d_filename : str
            the cart3d filename to load
        name : str
            the name of the "main" actor for the GUI
        plot : bool; default=True
            should the model be generated or should we wait until
            after the results are loaded
        """
        model_name = name
        skip_reading = self._remove_old_cart3d_geometry(cart3d_filename, model_name)
        if skip_reading:
            return

        gui = self.gui
        gui.eid_maps[name] = {}
        gui.nid_maps[name] = {}
        model = gui.run_in_background(
            read_cart3d, cart3d_filename, log=gui.log, debug=False,
            message=f'Loading {os.path.basename(str(cart3d_filename))}...',
        )
        self.model = model
        gui.model_type = 'cart3d'
        nodes = model.nodes
        elements = model.elements
        regions = model.regions
        loads = model.loads

        gui.nnodes = model.npoints
        gui.nelements = model.nelements

        grid = gui.grid
        grid.Allocate(gui.nelements, 1000)

        #if 0:
            #fraction = 1. / self.nnodes  # so you can color the nodes by ID
            #for nid, node in sorted(nodes.items()):
                #self.grid_result.InsertNextValue(nid * fraction)

        assert nodes is not None
        #nnodes = nodes.shape[0]

        nodes = gui.scale_length(nodes)
        mmax = nodes.max(axis=0)
        mmin = nodes.min(axis=0)
        dim_max = (mmax - mmin).max()
        xmax, ymax, zmax = mmax
        xmin, ymin, zmin = mmin
        gui.log_info("xmin=%s xmax=%s dx=%s" % (xmin, xmax, xmax-xmin))
        gui.log_info("ymin=%s ymax=%s dy=%s" % (ymin, ymax, ymax-ymin))
        gui.log_info("zmin=%s zmax=%s dz=%s" % (zmin, zmax, zmax-zmin))
        gui.create_global_axes(dim_max)
        points = numpy_to_vtk_points(nodes)

        #assert elements.min() == 0, elements.min()

        etype = 5 # vtkTriangle().GetCellType()
        create_vtk_cells_of_constant_element_type(grid, elements, etype)

        grid.SetPoints(points)
        grid.Modified()
        self._create_cart3d_free_edges(model, nodes, elements)


        gui.scalar_bar_actor.VisibilityOn()
        gui.scalar_bar_actor.Modified()

        assert loads is not None
        # must come before _fill_cart3d_results, which nan's out rho=0 nodes in-place
        self.force_moment_coefficients = None
        if 'Cp' in loads:
            self.force_moment_coefficients = _cart3d_cp_force_moment(
                gui, model, loads['Cp'])

        if model_name == 'main':
            _set_cfd_regions(gui, nodes, elements, regions, loads)

        if 'Mach' in loads:
            avg_mach = np.mean(loads['Mach'])
            note = ':  avg(Mach)=%g' % avg_mach
        else:
            note = ''
        gui.isubcase_name_map = {1: ['Cart3d%s' % note, '']}
        cases = {}
        ID = 1

        icase = gui.get_new_icase()
        form, cases, icase, node_ids, element_ids, data_map_dict = _fill_cart3d_geometry_objects(
            cases, ID, nodes, elements, regions, model, model_name, icase=icase)
        if model_name != 'main':
            #print('icase1a =', len(self.gui.result_cases))
            #print('icase1b =', len(cases))
            gui.update_result_cases(cases)
            gui.result_cases.update(cases)
            form = gui.get_form() + form

        self.data_map = data_map_dict

        mach, unused_alpha, unused_beta = self._create_box(
            cart3d_filename, ID, form, cases, icase, regions, model_name)
        #mach = None
        _fill_cart3d_results(cases, form, icase, ID, loads, model, mach)

        gui.node_ids = node_ids
        gui.element_ids = element_ids
        build_map_centroidal_result(model)
        gui._finish_results_io2(model_name, form, cases)
        if model_name == 'main' and gui.cfd_regions_obj is not None:
            gui.cfd_regions_obj.apply_settings()

    def _create_box(self, cart3d_filename, ID, form, cases,
                    icase: int, regions, model_name):
        """creates the bounding box for boundary conditions"""
        gui = self.gui
        log = gui.log
        dirname = os.path.dirname(os.path.abspath(cart3d_filename))
        input_c3d_filename = os.path.join(dirname, 'input.c3d')
        input_cntl_filename = os.path.join(dirname, 'input.cntl')
        mach = None
        alpha = None
        beta = None
        unused_gamma = None

        bcs = None
        if os.path.exists(input_cntl_filename):
            cntl = read_input_cntl(input_cntl_filename,
                                   log=log, debug=gui.debug)
            mach, alpha, beta, unused_gamma = cntl.get_flow_conditions()
            (unused_bc_xmin, unused_bc_xmax,
             unused_bc_ymin, unused_bc_ymax,
             unused_bc_xmin, unused_bc_xmax, surfbcs) = cntl.get_boundary_conditions()
            #stack = False

            if surfbcs:
                bc_form = [
                    ('Rho', icase, []),
                    ('xVelocity', icase + 1, []),
                    ('yVelocity', icase + 2, []),
                    ('zVelocity', icase + 3, []),
                    ('Mach', icase + 4, []),
                    ('Pressure', icase + 5, []),
                ]
                icase += 5
                nelements = gui.nelements
                rho = np.full(nelements, np.nan, dtype='float32')
                xvel = np.full(nelements, np.nan, dtype='float32')
                yvel = np.full(nelements, np.nan, dtype='float32')
                zvel = np.full(nelements, np.nan, dtype='float32')
                #vel = np.full(nelements, np.nan, dtype='float32')
                pressure = np.full(nelements, np.nan, dtype='float32')

                uregions = set(np.unique(regions))
                surf_bc_regions = set(surfbcs.keys())
                invalid_regions = surf_bc_regions - uregions
                if len(invalid_regions) != 0:
                    assert len(invalid_regions) == 0, invalid_regions

                for bc_id, bc_values in sorted(surfbcs.items()):
                    rhoi, xveli, yveli, zveli, pressi = bc_values
                    i = np.where(regions == bc_id)[0]
                    rho[i] = rhoi
                    xvel[i] = xveli
                    yvel[i] = yveli
                    zvel[i] = zveli
                    pressure[i] = pressi

                inan = np.where(rho == 0.0)
                rho[inan] = np.nan
                xvel[inan] = np.nan
                yvel[inan] = np.nan
                zvel[inan] = np.nan
                #vel[inan] = np.nan
                pressure[inan] = np.nan

                mach = np.sqrt(xvel ** 2 + yvel ** 2 + zvel ** 2)

                rho_res = GuiResult(ID, header='Rho', title='Rho',
                                    location='centroid', scalar=rho)
                xvel_res = GuiResult(ID, header='xVelocity', title='xVelocity',
                                     location='centroid', scalar=xvel)
                yvel_res = GuiResult(ID, header='yVelocity', title='yVelocity',
                                     location='centroid', scalar=yvel)
                zvel_res = GuiResult(ID, header='zVelocity', title='zVelocity',
                                     location='centroid', scalar=zvel)
                mach_res = GuiResult(ID, header='Mach', title='Mach',
                                     location='centroid', scalar=mach)
                pressure_res = GuiResult(ID, header='Pressure', title='Pressure',
                                         location='centroid', scalar=pressure)

                cases[icase] = (rho_res, (ID, 'Rho'))
                cases[icase + 1] = (xvel_res, (ID, 'xVelocity'))
                cases[icase + 2] = (yvel_res, (ID, 'yVelocity'))
                cases[icase + 3] = (zvel_res, (ID, 'zVelocity'))
                cases[icase + 4] = (mach_res, (ID, 'Mach'))
                cases[icase + 5] = (pressure_res, (ID, 'Pressure'))
                form.append((get_name('Boundary Conditions', model_name), None, bc_form))
        else:
            log.warning('input_cntl_filename doesnt exist = %s' % input_cntl_filename)


        if os.path.exists(input_c3d_filename):
            # put in one group

            # Planes
            # ----------
            # xmin, xmax
            # ymin, ymax
            # zmin, zmax
            nodes, elements = read_input_c3d(input_c3d_filename, stack=True,
                                             log=log, debug=gui.debug)

            #print('name=%r model_name=%r' % (self.gui.name, model_name))
            box_name = get_name('box', gui.name)
            gui.set_quad_grid(box_name, nodes, elements,
                              color=RED_FLOAT, line_width=1, opacity=1.)

            #-------------------------------------------------------------------
            # put in multiple groups
            nodes, elements = read_input_c3d(input_c3d_filename, stack=False,
                                             log=log, debug=gui.debug)

            inflow_nodes = []
            inflow_elements = []

            symmetry_nodes = []
            symmetry_elements = []

            outflow_nodes = []
            outflow_elements = []

            farfield_nodes = []
            farfield_elements = []

            ifarfield = 0
            isymmetry = 0
            iinflow = 0
            ioutflow = 0

            nfarfield_nodes = 0
            nsymmetry_nodes = 0
            ninflow_nodes = 0
            noutflow_nodes = 0
            if bcs is None:
                bcs = [None] * len(nodes)
            for bcsi, nodesi, elementsi in zip(bcs, nodes, elements):
                # 0 = FAR FIELD
                # 1 = SYMMETRY
                # 2 = INFLOW  (specify all)
                # 3 = OUTFLOW (simple extrap)
                log.info('bcsi = %s' % bcsi)
                nnodes = nodesi.shape[0]
                bc = bcsi
                if bc is None:  # fake case
                    continue
                elif isinstance(bc, integer_types):
                    if bc == 0:
                        farfield_nodes.append(nodesi)
                        farfield_elements.append(elementsi + nfarfield_nodes)
                        nfarfield_nodes += nnodes
                        ifarfield += 1
                    elif bc == 1:
                        symmetry_nodes.append(nodesi)
                        symmetry_elements.append(elementsi + nsymmetry_nodes)
                        nsymmetry_nodes += nnodes
                        isymmetry += 1
                    elif bc == 2:
                        inflow_nodes.append(nodesi)
                        inflow_elements.append(elementsi + ninflow_nodes)
                        ninflow_nodes += nnodes
                        iinflow += 1
                    elif bc == 3:
                        outflow_nodes.append(nodesi)
                        outflow_elements.append(elementsi + noutflow_nodes)
                        noutflow_nodes += nnodes
                        ioutflow += 1
                    else:
                        msg = 'bc=%s' % str(bc)
                        raise NotImplementedError(msg)
                elif isinstance(bc, dict): # ???
                    if len(bc) == 0:
                        continue
                    # bc = {
                    #    2: [2.0, 3.0, 0.0, 0.0, 5.0],
                    #    3: [1.0, 1.5, 0.0, 0.0, 0.714285]
                    # }
                    continue
                    #msg = 'bc=%s' % str(bc)
                    #raise NotImplementedError(msg)
                else:
                    msg = 'bc=%s' % str(bc)
                    raise NotImplementedError(msg)

            if ifarfield:
                nodes = np.vstack(farfield_nodes)
                elements = np.vstack(farfield_elements)
                name = get_name('farfield', self.gui.name)
                gui.set_quad_grid(name, nodes, elements, color=BLUE_FLOAT,
                                  line_width=1, opacity=1.)

            if isymmetry:
                nodes = np.vstack(symmetry_nodes)
                elements = np.vstack(symmetry_elements)
                name = get_name('symmetry', self.gui.name)
                gui.set_quad_grid(name, nodes, elements, color=GREEN_FLOAT,
                                  line_width=1, opacity=1.)

            if iinflow:
                nodes = np.vstack(inflow_nodes)
                elements = np.vstack(inflow_elements)
                name = get_name('inflow', self.gui.name)
                gui.set_quad_grid(name, nodes, elements, color=RED_FLOAT,
                                  line_width=1, opacity=1.)

            if ioutflow:
                nodes = np.vstack(outflow_nodes)
                elements = np.vstack(outflow_elements)
                name = get_name('outflow', self.gui.name)
                gui.set_quad_grid(name, nodes, elements, color=YELLOW_FLOAT,
                                  line_width=1, opacity=1.)

            #i = 0
            #for nodesi, elementsi in zip(nodes, elements):
                #self.set_quad_grid('box_%i' % i, nodesi, elementsi, color,
                                   #line_width=1, opacity=1.)
                #i += 1
        else:
            log.warning('input_c3d_filename doesnt exist = %s' % input_c3d_filename)
        return mach, alpha, beta

    def _create_cart3d_free_edges(self, model: Cart3D, nodes, elements):
        """creates the free edges to help identify unclosed models"""
        free_edges_array = model.get_free_edges(elements)
        nfree_edges = len(free_edges_array)

        gui = self.gui
        name = get_name('free_edges', gui.name)
        if nfree_edges:
            npoints = 2 * nfree_edges
            if name not in gui.alt_grids:
                gui.create_alternate_vtk_grid(
                    name, color=PINK_FLOAT, line_width=3, opacity=1.0,
                    representation='surface')

            alt_grid = gui.alt_grids[name]
            etype = 3  # vtkLine().GetCellType()
            elements2 = np.arange(0, npoints, dtype='int32').reshape(nfree_edges, 2)
            create_vtk_cells_of_constant_element_type(alt_grid, elements2, etype)

            #alt_grid.Allocate(nfree_edges, 1000)
            free_edge_nodes = nodes[free_edges_array.ravel(), :]
            points = numpy_to_vtk_points(free_edge_nodes)
            alt_grid.SetPoints(points)

        else:
            # TODO: clear free edges
            pass

        if name in gui.alt_grids:
            gui._add_alt_actors(gui.alt_grids)
            gui.geometry_actors[name].Modified()
            if hasattr(gui.geometry_actors[name], 'Update'):
                gui.geometry_actors[name].Update()

    def clear_cart3d(self):
        pass

    def load_cart3d_results(self, cart3d_filename):
        """Loads the Cart3d results into the GUI"""
        self.load_cart3d_geometry(cart3d_filename)

def _fill_cart3d_geometry_objects(cases, unused_id, nodes, elements, regions, model,
                                  model_name, icase=0):
    """Creates the results form for Cart3d Geometry"""
    nelements = elements.shape[0]
    nnodes = nodes.shape[0]

    eids = np.arange(1, nelements + 1)
    nids = np.arange(1, nnodes + 1)
    area = model.get_area()
    cnormals = model.get_normals()
    cnnodes = cnormals.shape[0]
    assert cnnodes == nelements, len(cnnodes)

    inv_counter = _node_inverse_counter(model, nnodes)
    def data_map_func(data):
        res = np.zeros(nnodes, dtype='float32')
        for elem, datai in zip(model.elements, data):
            res[elem] += datai
        #print(res)

        #res = np.zeros(nnodes, dtype='float32')
        #res[model.elements] = data
        #print(res)
        #print('----')
        #print(inv_counter)
        ## neids * ??? = (3,nnodes)
        ##(3,) * ??? = (5,)
        ## eids * map -> node_ids
        ##results = np.zeros(nnodes, dtype='float32')
        #print(model.elements)
        #node_results = data[model.elements.ravel()]
        #assert node_results.shape == model.elements.shape
        #node_results_sum = node_results.sum(axis=1)
        #assert node_results_sum.shape == nnodes
        #return node_results_sum * inv_counter
        return res * inv_counter

    data_map_dict = {('centroid', 'Node') : data_map_func}

    #print('nnodes =', nnodes)
    #print('nelements =', nelements)
    #print('regions.shape =', regions.shape)
    subcase_id = 0
    labels = ['NodeID', 'ElementID', 'Region', 'Area',
              'Normal X', 'Normal Y', 'Normal Z']
    cart3d_geo = Cart3dGeometry(subcase_id, labels,
                                nids, eids, regions, area, cnormals,
                                uname='Cart3dGeometry')

    #normal_z = cnormals[:, 2]
    #node_normal = data_map_func(normal_z)
    #result_name = 'Normal Z-nodal'
    #node_res = GuiResult(subcase_id, header=result_name, title=result_name,
                         #location='node', scalar=node_normal)

    cases = {}
    cases[icase + 0] = (cart3d_geo, (0, 'NodeID'))
    cases[icase + 1] = (cart3d_geo, (0, 'ElementID'))
    cases[icase + 2] = (cart3d_geo, (0, 'Region'))
    cases[icase + 3] = (cart3d_geo, (0, 'Area'))
    cases[icase + 4] = (cart3d_geo, (0, 'NormalX'))
    cases[icase + 5] = (cart3d_geo, (0, 'NormalY'))
    cases[icase + 6] = (cart3d_geo, (0, 'NormalZ'))
    #cases[icase + 7] = (node_res, (0, 'NormalZ-nodal'))

    geometry_form = [
        ('NodeID', icase + 0, []),
        ('ElementID', icase + 1, []),
        ('Region', icase + 2, []),
        ('Area', icase + 3, []),
        ('Normal X', icase + 4, []),
        ('Normal Y', icase + 5, []),
        ('Normal Z', icase + 6, []),
        #('Normal Z-nodal', icase + 7, []),
    ]
    form = [
        (get_name('Geometry', model_name), None, geometry_form),
    ]
    icase += len(geometry_form)
    return form, cases, icase, nids, eids, data_map_dict
    #cnormals = model.get_normals(nodes, elements)
    #nnormals = model.get_normals_at_nodes(nodes, elements, cnormals)


def _cart3d_cp_force_moment(gui, model: Cart3D, cp_nodal: np.ndarray):
    """
    Integrates the nodal Cp over the triangles.

    The element Cp is the average of the 3 nodal values (exact for a
    linear Cp over the triangle).  The geometry is taken in the model
    units; compute_cp_force_moment_coefficients handles the unit transform
    to sref/cref/bref/xyz_ref.
    """
    other_settings = gui.settings.other_settings
    area, centroid, normal = get_area_centroid_normals(model.nodes, model.elements)
    cp = np.asarray(cp_nodal)[model.elements].mean(axis=1)
    out = compute_cp_force_moment_coefficients(
        cp, area, centroid, normal, model.regions,
        sref=other_settings.sref,
        cref=other_settings.cref,
        bref=other_settings.bref,
        xyz_ref=other_settings.xyz_ref,
        units_length_in=other_settings.units_model_in[0],
        units_length_out=other_settings.units_length,
        log_info=gui.log_info)
    return out


def _set_cfd_regions(gui, nodes: np.ndarray, elements: np.ndarray,
                     regions: np.ndarray, loads: dict[str, np.ndarray]) -> None:
    """
    Stores the per-element data for the CFD Regions menu
    (live show/hide and multi-region load summation)

    Parameters
    ----------
    nodes : (nnodes, 3) float ndarray
        the nodes in the GUI length units (already scaled)
    elements : (nelements, 3) int ndarray
        0-based node indices
    regions : (nelements,) int ndarray
        the region of every element
    loads : dict[str, (nnodes,) float ndarray]
        the nodal results; Cp/Pressure are averaged to the centroid

    Notes
    -----
    Must be called before _fill_cart3d_results, which nan's out the
    rho=0 nodes in-place.  Cart3D triangles are normally ordered so the
    normals point out of the body; f = +p*A*n is then the force on the
    fluid, so use Scale=-q in the menu for the force on the body.
    """
    area, centroid, normal = get_area_centroid_normals(nodes, elements)
    pressures = {}
    for name in ('Cp', 'Pressure'):
        if name in loads:
            pressures[name] = np.asarray(loads[name])[elements].mean(axis=1)
    # Cart3D Pressure is p/(rho_inf*a_inf^2), so it's scaled by a
    # reference pressure (rho_inf*a_inf^2 = gamma*p_inf)
    pressure_kinds = {'Cp': 'cp', 'Pressure': 'nondimensional'}
    if gui.cfd_regions_obj is None:
        # the CFD Regions plugin isn't loaded
        return
    gui.cfd_regions_obj.set_model(
        regions, area, centroid, normal, pressures, model_name='main',
        pressure_kinds={name: pressure_kinds[name] for name in pressures})


def _node_inverse_counter(model, nnodes):
    node_ids = model.elements.ravel()
    #max_nid = node_ids.max()
    node_count = collections.Counter(node_ids)
    #Counter({0: 7, 1: 4, 3: 2, 2: 1, 4: 1})

    # we're going to multiply by 1/node_count
    # if we have no nodes, then we have no results, so we have a sum of 0
    # so we make it 1 to prevent division by 0
    counter = np.ones(nnodes)
    for nid, count in node_count.items():
        counter[nid] = count
    inv_counter = 1. / counter
    return inv_counter

def _fill_cart3d_results(cases, form, icase, ID, loads, unused_model, unused_mach):
    """Creates the results form for Cart3d Results"""
    results_form = []
    unused_cases_new = []
    result_names = ['Cp', 'Mach', 'U', 'V', 'W', 'E', 'rho',
                    'rhoU', 'rhoV', 'rhoW', 'rhoE', 'a', 'T', 'q', 'Pressure']

    inan = None
    if 'rho' in loads:
        rho = loads['rho']
        inan = np.where(rho == 0.)
    for result_name in result_names:
        #print('result_name = %r' % result_name)
        if result_name in loads:
            nodal_data = loads[result_name]
            if inan is not None:
                nodal_data[inan] = np.nan
            rho_res = GuiResult(ID, header=result_name, title=result_name,
                                location='node', scalar=nodal_data)
            cases[icase] = (rho_res, (0, result_name))
            results_form.append((result_name, icase, []))
            icase += 1

    if len(results_form):
        form.append(('Results', None, results_form))
    return form, cases, icase

def build_map_centroidal_result(model):
    """
    Sets up map_centroidal_result.  Used for:
     - cutting plane
     - nodal Cp
    """
    if hasattr(model, 'map_centroidal_result'):
        return
    #mapped_node_ids = []
    nnodes = model.nnodes

    elem_ravel = model.elements.flatten()
    unused_node_count_ids, node_count = np.unique(elem_ravel, return_counts=True)
    #print('node_count_ids =', node_count_ids)
    #print('node_count =', node_count)

    # tehre are some nodes that are used 118 times...
    # this can be at a converging tip
    #ibig = np.where(node_count > 7)
    #print(node_count_ids[ibig])
    #print(node_count[ibig])

    #print(str(node_count.tolist()).replace('L', ''))

    # calculate inv_node_count
    inv_node_count = 1. / node_count

    # build the centroidal mapper
    def map_centroidal_result(centroidal_data):
        """maps centroidal data onto nodal data"""
        nodal_data = np.zeros(nnodes, dtype=centroidal_data.dtype)
        for datai, node_ids in zip(centroidal_data, model.elements):
            for nid in node_ids:
                nodal_data[nid] += datai
        return nodal_data * inv_node_count
    model.map_centroidal_result = map_centroidal_result

def get_name(base, gui_name):
    return base if gui_name == 'main' else '%s - %s' % (base, gui_name)
