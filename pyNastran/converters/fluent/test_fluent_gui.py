import os
import unittest
from pathlib import Path
import numpy as np
from cpylog import get_logger

import pyNastran
from pyNastran.gui.testing_methods import FakeGUIMethods
#from pyNastran.bdf.bdf import BDF
from pyNastran.converters.fluent.fluent import Fluent
from pyNastran.converters.aero_common import (
    get_visible_region_index, sum_region_forces_moments, rotate_forces_moments)
from pyNastran.converters.fluent.fluent_io import FluentIO
from pyNastran.converters.fluent.nastran_to_fluent import nastran_to_fluent
from pyNastran.converters.fluent.ugrid_to_fluent import ugrid_to_fluent_filename
from pyNastran.gui.gui_objects.gui_result import GuiResult
from pyNastran.gui.qt_files.mark_actions import label_values

# quiet on CI; show warnings when running locally
LOG_LEVEL = 'error' if pyNastran.IS_CI else 'warning'


PKG_PATH = Path(pyNastran.__path__[0])
MODEL_PATH = PKG_PATH /  '..' / 'models'
BWB_PATH = MODEL_PATH / 'bwb'
TEST_PATH = PKG_PATH / 'converters' / 'fluent'
UGRID_PATH = PKG_PATH / 'converters' / 'aflr' / 'ugrid' / 'models'


class FluentGui(FakeGUIMethods):
    def __init__(self):
        FakeGUIMethods.__init__(self)
        self.model = FluentIO(self)
        self.build_fmts(['fluent'], stop_on_failure=True)


class TestFluentGui(unittest.TestCase):

    def test_fluent_geometry_01(self):
        """tests the bwb model"""
        log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        #geometry_filename = MODEL_PATH / 'threePlugs.a.tri'

        nastran_filename = BWB_PATH / 'bwb_saero.bdf'
        #vrt_filename2 = BWB_PATH / 'bwb_saero2.vrt'
        vrt_filename = BWB_PATH / 'bwb_saero.vrt'
        #cel_filename = BWB_PATH / 'bwb_saero.cel'
        #daten_filename = BWB_PATH / 'bwb_saero.daten'
        tecplot_filename = BWB_PATH / 'bwb_saero.plt'
        nastran_to_fluent(nastran_filename, vrt_filename, log=log)

        log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        test = FluentGui()
        test.log = log
        test.on_load_geometry(
            vrt_filename, geometry_format='fluent',
            stop_on_failure=True)

    def test_fluent_gui_ugrid3d_gui_box(self):
        """simple UGRID3D box model"""
        ugrid_filename = UGRID_PATH / 'box.b8.ugrid'
        fluent_filename = UGRID_PATH / 'box.vrt'
        h5_filename = UGRID_PATH / 'box.h5'
        if h5_filename.exists():
            os.remove(h5_filename)
        fluent_model = ugrid_to_fluent_filename(ugrid_filename, fluent_filename)

        log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        test = FluentGui()
        test.log = log
        test.on_load_geometry(
            fluent_filename, geometry_format='fluent', stop_on_failure=True)

    def test_fluent_gui_flat_plate_h5(self):
        """
        Flat plate h5 with extra result columns, loaded like ``pyNastranGUI -f fluent plate.h5``:

        - a 3x2 quad plate (6 elements) with results Cp (float), Float1 (float),
          Int1 (whole numbers, e.g. a per-element id/flag) and String1 (a string
          column: integer codes + Fluent.result_labels)
        - every column is a GUI result, in file order, after the standard ones
        - Cp/Float1 round trip exactly as floats ('%.2f'); Int1 is shown as an
          int result ('%i') with the same values and no labels
        - String1: the labels survive the h5 round trip; the legend annotates
          each code with its label and hides the numeric ticks; switching back
          to a numeric result removes the annotations; the probe shows the label
        - a column with labels must use whole-number codes, and every code
          needs a label (GuiResult raises otherwise)
        """
        log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        nx, ny = 3, 2
        x, y = np.meshgrid(np.linspace(0., 1., nx + 1), np.linspace(-0.5, 0.5, ny + 1),
                           indexing='ij')
        model = Fluent(log=log)
        model.node_id = np.arange(1, x.size + 1)
        model.xyz = np.column_stack([x.ravel(), y.ravel(), np.zeros(x.size)])
        nid = model.node_id.reshape(nx + 1, ny + 1)
        quads = []
        for i in range(nx):
            for j in range(ny):
                quads.append([nid[i, j], nid[i + 1, j], nid[i + 1, j + 1], nid[i, j + 1]])
        nquad = len(quads)
        eids = np.arange(1, nquad + 1)
        model.quads = np.column_stack([eids, np.ones(nquad, dtype='int32'), quads])
        model.tris = np.zeros((0, 5), dtype='int32')
        model.element_ids = eids
        model.result_element_id = eids
        model.titles = ['ElementID', 'Cp', 'Float1', 'Int1', 'String1']
        cp = np.linspace(0.05, 0.3, nquad)
        float1 = np.linspace(-5.0, 5.0, nquad)
        int1 = np.array([4, 4, 4, 23, 23, 20])
        string1 = np.array([1, 1, 2, 2, 3, 1])
        labels = {1: 'alpha', 2: 'beta', 3: 'gamma'}
        model.results = np.column_stack([cp, float1, int1, string1])
        model.result_labels = {'String1': labels}

        h5_filename = TEST_PATH / 'tmp_flat_plate.h5'
        model.write_h5(h5_filename)
        test = FluentGui()
        test.log = log
        test.on_load_geometry(h5_filename, geometry_format='fluent', stop_on_failure=True)

        cases = {name: obj for obj, (_itime, name) in test.result_cases.values()}
        names = [name for _obj, (_itime, name) in test.result_cases.values()]
        self.assertEqual(names[-4:], ['Cp', 'Float1', 'Int1', 'String1'])
        np.testing.assert_array_equal(cases['Cp'].scalar, cp)
        np.testing.assert_array_equal(cases['Float1'].scalar, float1)
        self.assertEqual(cases['Cp'].data_format, '%.2f')
        self.assertEqual(cases['Int1'].scalar.dtype.kind, 'i')
        self.assertEqual(cases['Int1'].data_format, '%i')
        np.testing.assert_array_equal(cases['Int1'].scalar, int1)
        self.assertIsNone(cases['Int1'].get_labels(0, 'Int1'))

        string_res = cases['String1']
        self.assertEqual(string_res.get_labels(0, 'String1'), labels)
        np.testing.assert_array_equal(string_res.scalar, string1)

        test.setup_fake_text_actors()
        icase = {name: icase for icase, (_obj, (_i, name)) in test.result_cases.items()}
        lut = test.scalar_bar.color_function
        test._set_case('dummy', icase['String1'], explicit=False, cycle=False,
                       skip_click_check=False, min_value=None, max_value=None,
                       is_legend_shown=None, show_msg=False)
        annotations = {lut.GetAnnotatedValue(j).ToInt(): lut.GetAnnotation(j)
                       for j in range(lut.GetNumberOfAnnotatedValues())}
        self.assertEqual(annotations, labels)
        self.assertFalse(test.scalar_bar.scalar_bar.GetDrawTickLabels())
        self.assertEqual(label_values(string_res, 0, 'String1', string1[4]), 'gamma')
        self.assertEqual(list(label_values(string_res, 0, 'String1', string1[:3])),
                         ['alpha', 'alpha', 'beta'])
        self.assertEqual(label_values(cases['Int1'], 0, 'Int1', 23), 23)

        test._set_case('dummy', icase['Cp'], explicit=False, cycle=False,
                       skip_click_check=False, min_value=None, max_value=None,
                       is_legend_shown=None, show_msg=False)
        self.assertEqual(lut.GetNumberOfAnnotatedValues(), 0)
        self.assertTrue(test.scalar_bar.scalar_bar.GetDrawTickLabels())

        with self.assertRaises(AssertionError):   # float codes
            GuiResult(0, 'bad', 'bad', 'centroid', np.array([1.5, 2.0]), labels=labels)
        with self.assertRaises(AssertionError):   # code 4 has no label
            GuiResult(0, 'bad', 'bad', 'centroid', np.array([1, 4]), labels=labels)
        os.remove(h5_filename)

    def test_fluent_gui_missing_nodes(self):
        model = Fluent()
        model.node_id = np.array([1, 2, 3, 4])
        model.xyz = np.array([
            [0., 0., 0.],
            [1., 0., 0.],
            [1., 1., 0.],
            [0., 1., 0.],
        ])
        model.tris = np.array([
            [1, 10, 1, 2, 3],
        ])
        model.quads = np.array([
            [2, 12, 1, 2, 3, 4],
        ])
        model.result_element_id = np.array([1, 2])
        model.element_ids = np.array([1, 2])
        model.titles = ['ShellID', 'Pi']
        model.results = np.ones((len(model.result_element_id), 1)) * 3.14

        log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        test = FluentGui()
        test.log = log
        test.model.load_fluent_geometry(model)

    def test_fluent_gui_cp_force_moment_unitless(self):
        """
        Cp integration with the old defaults (sref=cref=bref=1, xyz_ref=0)
        and no unit transform

        1x1 quad at z=0 (+z normal); Cp=1 -> CFz=1
        centroid=(0.5, 0.5, 0) -> CM = r x F = (0.5, -0.5, 0)
        """
        model = _two_element_cp_model()
        test = FluentGui()
        test.log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        test.model.load_fluent_geometry(model)

        cf, cm, region_dict = test.model.force_moment_coefficients
        # quad: A=1,   n=+z, Cp=1.0,  centroid=(0.5, 0.5, 0)
        # tri:  A=0.5, n=+z, Cp=-0.5, centroid=(4/3, 1/3, 0)
        cf_quad = np.array([0., 0., 1.0])
        cf_tri = np.array([0., 0., -0.25])
        cm_quad = np.cross([0.5, 0.5, 0.], cf_quad)
        cm_tri = np.cross([4/3, 1/3, 0.], cf_tri)
        assert np.allclose(cf, cf_quad + cf_tri), cf
        assert np.allclose(cm, cm_quad + cm_tri), cm
        assert np.allclose(region_dict[10][0], cf_quad)
        assert np.allclose(region_dict[10][1], cm_quad)
        assert np.allclose(region_dict[20][0], cf_tri)
        assert np.allclose(region_dict[20][1], cm_tri)

    def test_fluent_gui_cp_force_moment_units(self):
        """
        Model is in meters; sref/cref/bref/xyz_ref are in inches.

        Checks:
         - area is converted m^2 -> in^2 before dividing by sref (in^2)
         - centroid is converted m -> in before subtracting xyz_ref (in)
         - lref = [bref, cref, bref] for [roll, pitch, yaw]
         - the Pa->psi pressure conversion hits 'Pressure', not the Cp column
        """
        model = _two_element_cp_model()
        test = FluentGui()
        test.log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        other_settings = test.settings.other_settings
        other_settings.units_model_in = ('m', 'N', 's', 'Pa')
        other_settings.units_length = 'in'
        other_settings.units_pressure = 'psi'
        other_settings.sref = 1.0         # in^2
        other_settings.cref = 2.0         # in
        other_settings.bref = 4.0         # in
        other_settings.xyz_ref = np.array([10., 20., 0.])  # in
        test.model.load_fluent_geometry(model)

        m_to_in = 1. / 0.0254
        sref = 1.0

        lref = np.array([4.0, 2.0, 4.0])
        xyz_ref = np.array([10., 20., 0.])
        # quad: A=1 m^2,   Cp=1.0,  centroid=(0.5, 0.5, 0) m
        # tri:  A=0.5 m^2, Cp=-0.5, centroid=(4/3, 1/3, 0) m
        cf_quad = np.array([0., 0., 1.0 * 1.0 * m_to_in**2 / sref])
        cf_tri = np.array([0., 0., -0.5 * 0.5 * m_to_in**2 / sref])
        r_quad = np.array([0.5, 0.5, 0.]) * m_to_in - xyz_ref
        r_tri = np.array([4/3, 1/3, 0.]) * m_to_in - xyz_ref
        cm_quad = np.cross(r_quad, cf_quad) / lref
        cm_tri = np.cross(r_tri, cf_tri) / lref

        cf, cm, region_dict = test.model.force_moment_coefficients
        assert np.allclose(cf[2], 1550.0031 * 0.75), cf  # 1 m^2 = 1550.0031 in^2
        assert np.allclose(cf, cf_quad + cf_tri), cf
        assert np.allclose(cm, cm_quad + cm_tri), cm
        assert np.allclose(region_dict[10][0], cf_quad)
        assert np.allclose(region_dict[10][1], cm_quad)
        assert np.allclose(region_dict[20][0], cf_tri)
        assert np.allclose(region_dict[20][1], cm_tri)

        # the GUI results: Pressure converted to psi; Cp untouched
        cases = test.result_cases
        titles = {case[1][1]: case[0] for case in cases.values()}
        pressure = titles['Pressure'].scalar
        cp = titles['Pressure Coefficient'].scalar
        assert np.allclose(pressure, np.array([101325., 50000.]) / 6894.757), pressure
        assert np.allclose(cp, [1.0, -0.5]), cp

    def test_fluent_cp_force_moment_function(self):
        """same as the GUI case, but calls the function directly; m -> ft"""
        from pyNastran.converters.fluent.fluent import compute_cp_force_moment_coefficients
        cp = np.array([2.0])
        area = np.array([0.3048**2])          # 1 ft^2 in m^2
        centroid = np.array([[0.3048, 0., 0.]])  # x=1 ft
        normal = np.array([[0., 0., 1.]])
        region = np.array([1])
        cf, cm, region_dict = compute_cp_force_moment_coefficients(
            cp, area, centroid, normal, region,
            sref=0.5, cref=0.25, bref=1.0, xyz_ref=[0.5, 0., 0.],
            units_length_in='m', units_length_out='ft')
        # CFz = Cp*A/sref = 2*1/0.5 = 4
        # CMy = -(x-xref)*CFz/cref = -(0.5)*4/0.25 = -8
        assert np.allclose(cf, [0., 0., 4.]), cf
        assert np.allclose(cm, [0., -8., 0.]), cm

    def test_fluent_gui_cfd_regions(self):
        """
        Live region show/hide and multi-region load summation (CFD Regions menu)

        Tests:
         - Preferences Regions (Include)/(Remove) are applied as a mask after
           loading (the full mesh is loaded, so no reload/restart is needed)
         - set_visible_regions / set_include_remove change the visible regions
         - sum_loads sums the shown regions: F = sum(p*A*n),
           M = sum((c - xyz_sum) x f) in the global frame, for Pressure and
           for Cp*scale; single and multiple regions; region_ids override
         - the summation point actor is created and can be hidden
         - model in m, GUI in in: area (m^2 -> in^2), centroid (m -> in),
           and pressure (Pa -> psi) are all in the GUI units
         - fluent_pressure_type='cp' (only a 'Pressure' column holding Cp):
           no Pa -> psi conversion, the kind is cp, Cp force/moment
           coefficients come from 'Pressure', and q=1 Pa gives lbf
        Tolerance: np.allclose defaults (rtol=1e-5, atol=1e-8)
        """
        model = _two_element_cp_model()
        test = FluentGui()
        test.log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        test.settings.other_settings.cart3d_fluent_include = (20,)
        test.model.load_fluent_geometry(model)
        cfd = test.cfd_regions_obj

        # all regions are loaded; only the include list is shown
        assert np.array_equal(cfd.region_ids, [10, 20]), cfd.region_ids
        assert np.array_equal(cfd.visible_regions, [20]), cfd.visible_regions
        cfd.set_visible_regions([10, 20])
        assert np.array_equal(cfd.visible_regions, [10, 20]), cfd.visible_regions
        cfd.set_include_remove(regions_to_remove=[20])
        assert np.array_equal(cfd.visible_regions, [10]), cfd.visible_regions
        data = cfd.get_window_data()
        assert data['pressure_names'] == ['Pressure', 'Pressure Coefficient'], data['pressure_names']

        # quad (10): A=1,   c=(0.5, 0.5, 0), p=101325, Cp=1.0,  n=+z
        # tri  (20): A=0.5, c=(4/3, 1/3, 0), p=50000,  Cp=-0.5, n=+z
        xyz_sum = np.array([1., 1., 0.])
        f_quad = np.array([0., 0., 101325.])
        f_tri = np.array([0., 0., 25000.])
        m_quad = np.cross(np.array([0.5, 0.5, 0.]) - xyz_sum, f_quad)
        m_tri = np.cross(np.array([4/3, 1/3, 0.]) - xyz_sum, f_tri)

        cfd.set_visible_regions([10, 20])
        force, moment = cfd.sum_loads(xyz_sum, pressure_name='Pressure')
        assert np.allclose(force, f_quad + f_tri), force
        assert np.allclose(moment, m_quad + m_tri), moment
        assert np.allclose(moment, [-0.5*101325 - 2/3*25000,
                                    0.5*101325 - 1/3*25000, 0.]), moment
        cfd.set_visible_regions([20])
        force, moment = cfd.sum_loads(xyz_sum, pressure_name='Pressure')
        assert np.allclose(force, f_tri), force
        assert np.allclose(moment, m_tri), moment
        # explicit regions (scripting) ignore what's shown
        force, moment = cfd.sum_loads(xyz_sum, pressure_name='Pressure', region_ids=[10])
        assert np.allclose(force, f_quad), force
        cfd.set_visible_regions([10, 20])

        # Cp * q
        force, moment = cfd.sum_loads(xyz_sum, pressure_name='Pressure Coefficient',
                                      scale=2.0)
        assert np.allclose(force, [0., 0., 2.0 * (1.0 - 0.25)]), force
        assert np.allclose(cfd.force_rotated, force), cfd.force_rotated  # 0 deg

        # rotate the summed loads 45 deg about x: y' = (0, c, s), z' = (0, -s, c)
        c = s = np.sqrt(0.5)
        force_rotated, moment_rotated = cfd.rotate_loads('x', 45.)
        assert np.allclose(force_rotated, [0., 1.5 * s, 1.5 * c]), force_rotated
        assert np.allclose(cfd.rotation_matrix @ force_rotated, force), "R @ F' != F"
        assert np.allclose(cfd.rotation_matrix @ moment_rotated, moment), "R @ M' != M"
        assert np.allclose(cfd.force, force), cfd.force  # the global loads don't change
        # the axes are drawn at the summation point with x', y', z' as columns
        axes = test.axes['cfd_summation_axes']
        assert axes.GetVisibility()
        matrix = axes.GetUserTransform().GetMatrix()
        xform = np.array([[matrix.GetElement(i, j) for j in range(4)] for i in range(4)])
        assert np.allclose(xform[:3, :3], [[1., 0., 0.], [0., c, -s], [0., s, c]]), xform
        assert np.allclose(xform[:3, 3], xyz_sum), xform
        # a new sum keeps the rotation
        cfd.sum_loads(xyz_sum, pressure_name='Pressure Coefficient', scale=2.0)
        assert np.allclose(cfd.force_rotated, force_rotated), cfd.force_rotated
        cfd.sum_loads(xyz_sum, pressure_name='Pressure Coefficient', scale=2.0,
                      rotation_axis='z', rotation_angle=0.)
        assert np.allclose(cfd.force_rotated, force), cfd.force_rotated

        # summation point
        assert 'cfd_summation_point' in test.geometry_actors
        assert test.geometry_actors['cfd_summation_point'].GetVisibility()
        cfd.hide_summation_point()
        assert not test.geometry_actors['cfd_summation_point'].GetVisibility()
        assert not test.axes['cfd_summation_axes'].GetVisibility()
        assert 'Fx=0 Fy=0 Fz=1.5' in cfd.get_load_summary(), cfd.get_load_summary()

        with self.assertRaises(KeyError):
            cfd.sum_loads(xyz_sum, pressure_name='Cp')

        # loading a non-CFD model clears it
        cfd.clear()
        assert not cfd.is_active

        # units: model in m, GUI in in/psi
        test = FluentGui()
        test.log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        other_settings = test.settings.other_settings
        other_settings.units_model_in = ('m', 'N', 's', 'Pa')
        other_settings.units_length = 'in'
        other_settings.units_pressure = 'psi'
        test.model.load_fluent_geometry(_two_element_cp_model())
        cfd = test.cfd_regions_obj
        m_to_in = 1. / 0.0254
        pa_to_psi = 1. / 6894.757
        xyz_sum_in = xyz_sum * m_to_in
        force, moment = cfd.sum_loads(xyz_sum_in, pressure_name='Pressure')
        force_expected = (f_quad + f_tri) * pa_to_psi * m_to_in**2  # lbf
        moment_expected = (m_quad + m_tri) * pa_to_psi * m_to_in**3  # in-lbf
        assert np.allclose(force, force_expected), (force, force_expected)
        assert np.allclose(moment, moment_expected), (moment, moment_expected)
        assert cfd.pressure_kinds == {'Pressure': 'pressure',
                                      'Pressure Coefficient': 'cp'}, cfd.pressure_kinds

        # 'Pressure' is actually Cp
        other_settings.fluent_pressure_type = 'cp'
        model = _two_element_cp_model()
        model.titles = ['ShellID', 'Pressure']
        model.results = model.results[:, [1]]  # the Cp column
        test.model.load_fluent_geometry(model)
        cfd = test.cfd_regions_obj
        assert np.allclose(cfd.pressures['Pressure'], [1.0, -0.5]), cfd.pressures
        assert cfd.pressure_kinds == {'Pressure': 'cp'}, cfd.pressure_kinds
        assert test.model.force_moment_coefficients is not None
        force, moment = cfd.sum_loads(xyz_sum_in, pressure_name='Pressure',
                                      scale=1.0, scale_units='Pa')
        # sum(Cp*A) = 1.0*1.0 - 0.5*0.5 = 0.75 m^2
        force_expected = [0., 0., 0.75 * m_to_in**2 * pa_to_psi]  # lbf
        assert np.allclose(force, force_expected), (force, force_expected)

    def test_sum_region_forces_moments(self):
        """
        aero_common helpers (shared by Fluent/Cart3D) on a 3-element case

        Tests:
         - get_visible_region_index: include, remove, include-remove, neither
         - sum_region_forces_moments: unsummed regions and NaN pressures are
           skipped; scale; force and moment in the global frame; empty set
         - rotate_forces_moments: 45 deg about x, 90 deg about z, the inverse
           (R @ F' = F), and a bad axis
        Tolerance: np.allclose defaults (rtol=1e-5, atol=1e-8)
        """
        region = np.array([1, 2, 3])
        assert np.array_equal(get_visible_region_index(region), [0, 1, 2])
        assert np.array_equal(get_visible_region_index(region, [1, 3]), [0, 2])
        assert np.array_equal(get_visible_region_index(region, (), [2]), [0, 2])
        assert np.array_equal(get_visible_region_index(region, [1, 2], [2]), [0])

        pressure = np.array([2.0, 3.0, np.nan])
        area = np.array([1.0, 2.0, 1.0])
        centroid = np.array([[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]])
        normal = np.array([[0., 0., 1.], [1., 0., 0.], [0., 1., 0.]])
        xyz = np.array([0., 0., 0.])
        force, moment, nelements = sum_region_forces_moments(
            pressure, area, centroid, normal, region, [1, 2, 3], xyz, scale=0.5)
        f1 = np.array([0., 0., 1.0])  # 0.5*2*1
        f2 = np.array([3.0, 0., 0.])  # 0.5*3*2
        assert nelements == 2, nelements  # region 3 is NaN
        assert np.allclose(force, f1 + f2), force
        assert np.allclose(moment, np.cross(centroid[0], f1) + np.cross(centroid[1], f2)), moment
        assert np.allclose(moment, [0., -1., -3.]), moment

        force, moment, nelements = sum_region_forces_moments(
            pressure, area, centroid, normal, region, [4], xyz)
        assert nelements == 0
        assert np.allclose(force, 0.) and np.allclose(moment, 0.)

        # 45 deg about x: y' = (0, c, s), z' = (0, -s, c); F' = (x'.F, y'.F, z'.F)
        c = s = np.sqrt(0.5)
        force = np.array([1., 2., 3.])
        moment = np.array([0., 10., 0.])
        force2, moment2, rotation = rotate_forces_moments(force, moment, 'x', 45.)
        assert np.allclose(force2, [1., 2*c + 3*s, -2*s + 3*c]), force2
        assert np.allclose(moment2, [0., 10*c, -10*s]), moment2
        assert np.allclose(rotation @ force2, force)
        assert np.allclose(rotation.T @ rotation, np.eye(3))

        # 90 deg about z: x' = +Y, so a +Y force is +x'
        force2, moment2, rotation = rotate_forces_moments([0., 1., 0.], [0., 0., 0.], 'z', 90.)
        assert np.allclose(force2, [1., 0., 0.]), force2
        with self.assertRaises(ValueError):
            rotate_forces_moments(force, moment, 'w', 45.)


def _two_element_cp_model() -> Fluent:
    """
    Flat plate at z=0 with a +z normal

    quad (region 10): (0,0)-(1,0)-(1,1)-(0,1); area=1.0
    tri  (region 20): (1,0)-(2,0)-(1,1);       area=0.5
    """
    model = Fluent()
    model.node_id = np.array([1, 2, 3, 4, 5])
    model.xyz = np.array([
        [0., 0., 0.],
        [1., 0., 0.],
        [1., 1., 0.],
        [0., 1., 0.],
        [2., 0., 0.],
    ])
    # [eid, region, n1, n2, ...]
    model.quads = np.array([
        [1, 10, 1, 2, 3, 4],
    ])
    model.tris = np.array([
        [2, 20, 2, 5, 3],
    ])
    model.result_element_id = np.array([1, 2])
    model.element_ids = np.array([1, 2])
    # Cp is intentionally not the last column
    model.titles = ['ShellID', 'Pressure', 'Pressure Coefficient', 'Pi']
    model.results = np.array([
        [101325., 1.0, 3.14],
        [50000., -0.5, 3.14],
    ])
    return model


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
