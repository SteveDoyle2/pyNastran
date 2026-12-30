"""
Tests for VTK split-mesh boundary splitting and GUI result averaging domains.
"""
from __future__ import annotations
import unittest
import numpy as np

from vtkmodules.vtkCommonCore import vtkPoints, vtkUnsignedCharArray
from vtkmodules.vtkCommonDataModel import vtkCellArray, vtkUnstructuredGrid, VTK_QUAD
from vtkmodules.util.numpy_support import numpy_to_vtk, vtk_to_numpy

from pyNastran.gui.utils.vtk.base_utils import numpy_to_vtk_idtype
from pyNastran.gui.utils.vtk.split_mesh import (
    split_ugrid_by_domain,
    map_domain_values_to_split_points,
    update_split_mesh_points,
)
from pyNastran.op2.tools.result_transforms import ResultGeometry
from pyNastran.op2.tools.test_averaging_domains import (
    _make_three_quad_bdf,
    _make_plate_stress_case,
    _make_solid_stress_case,
    _make_composite_stress_case,
)
from pyNastran.converters.nastran.gui.result_objects.energy_results import (
    CentroidalNodalGuiResult)
from pyNastran.converters.nastran.gui.result_objects.plate_stress_results import (
    PlateStrainStressResults2, plate_cases_to_iresult)
from pyNastran.converters.nastran.gui.result_objects.solid_stress_results import (
    SolidStrainStressResults2, solid_cases_to_iresult)
from pyNastran.converters.nastran.gui.result_objects.composite_stress_results import (
    CompositeStrainStressResults2)


def _make_three_quad_ugrid() -> tuple[vtkUnstructuredGrid, np.ndarray, np.ndarray]:
    """Builds the 3-quad VTK unstructured grid matching _make_three_quad_bdf."""
    xyz = np.array([
        [0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [3.0, 0.0, 0.0],
        [0.0, 1.0, 0.0], [1.0, 1.0, 0.0], [2.0, 1.0, 0.0], [3.0, 1.0, 0.0],
    ], dtype='float64')
    nids = np.arange(1, 9, dtype='int64')
    eids = np.array([1, 2, 3], dtype='int64')

    ugrid = vtkUnstructuredGrid()
    pts = vtkPoints()
    pts.SetData(numpy_to_vtk(xyz, deep=1))
    ugrid.SetPoints(pts)

    offsets = np.array([0, 4, 8, 12], dtype='int64')
    # 0-based point indices for E1=[1,2,6,5], E2=[2,3,7,6], E3=[3,4,8,7]
    conn = np.array([0, 1, 5, 4,  1, 2, 6, 5,  2, 3, 7, 6], dtype='int64')
    cells = vtkCellArray()
    cells.SetData(numpy_to_vtk_idtype(offsets), numpy_to_vtk_idtype(conn))
    types = vtkUnsignedCharArray()
    types.DeepCopy(numpy_to_vtk(np.full(3, VTK_QUAD, dtype=np.uint8), deep=1))
    ugrid.SetCells(types, cells)
    return ugrid, nids, eids


class TestSplitMesh(unittest.TestCase):
    def test_split_ugrid_by_material_and_property(self):
        ugrid, nids, eids = _make_three_quad_ugrid()
        model = _make_three_quad_bdf()
        geom = ResultGeometry.from_bdf(model)

        # By Material: MID = [1, 1, 2] -> only boundary nodes 3 & 7 (idx 2 & 6) duplicate!
        mat_domain = geom.get_element_domain_id(eids, 'By Material')
        sm_mat = split_ugrid_by_domain(ugrid, mat_domain, domain_name='By Material')
        self.assertEqual(sm_mat.ugrid.GetNumberOfCells(), 3)
        self.assertEqual(sm_mat.ugrid.GetNumberOfPoints(), 8 + 2)

        # By Property: PID = [10, 20, 30] -> 4 boundary nodes (2, 6, 3, 7) duplicate!
        pid_domain = geom.get_element_domain_id(eids, 'By Property')
        sm_pid = split_ugrid_by_domain(ugrid, pid_domain, domain_name='By Property')
        self.assertEqual(sm_pid.ugrid.GetNumberOfCells(), 3)
        self.assertEqual(sm_pid.ugrid.GetNumberOfPoints(), 8 + 4)

        # Map plate stress onto By Material split mesh and check cell corner scalars
        case = _make_plate_stress_case({1: 100.0, 2: 200.0, 3: 500.0})
        iresult_map, is_fiber, _, _ = plate_cases_to_iresult([case], is_stress=True)
        res = PlateStrainStressResults2(
            1, model, nids, eids, [case], iresult_map, 'Plate Stress',
            is_fiber, geometry=geom)
        res.set_sidebar_args(0, (0, 1, ''), min_max_method='Mean',
                             nodal_combine='Mean', averaging_domain='By Material')
        self.assertEqual(res.get_averaging_domain(0, (0, 1, '')), 'By Material')
        rnids, rdids, rvals = res.get_domain_fringe_result(0, (0, 1, ''))
        split_vals = map_domain_values_to_split_points(sm_mat, nids, rnids, rdids, rvals)
        self.assertEqual(len(split_vals), 10)

        # Check each cell's corner values directly from the split vtkUnstructuredGrid!
        cells_out = sm_mat.ugrid.GetCells()
        out_offsets = vtk_to_numpy(cells_out.GetOffsetsArray())
        out_conn = vtk_to_numpy(cells_out.GetConnectivityArray())
        c0_vals = split_vals[out_conn[out_offsets[0]:out_offsets[1]]]
        c1_vals = split_vals[out_conn[out_offsets[1]:out_offsets[2]]]
        c2_vals = split_vals[out_conn[out_offsets[2]:out_offsets[3]]]
        # E1 (MID=1): nodes [1, 2, 6, 5] -> [100, 150, 150, 100]
        np.testing.assert_allclose(c0_vals, [100.0, 150.0, 150.0, 100.0])
        # E2 (MID=1): nodes [2, 3, 7, 6] -> [150, 200, 200, 150] (NOT averaged with E3!)
        np.testing.assert_allclose(c1_vals, [150.0, 200.0, 200.0, 150.0])
        # E3 (MID=2): nodes [3, 4, 8, 7] -> [500, 500, 500, 500]
        np.testing.assert_allclose(c2_vals, [500.0, 500.0, 500.0, 500.0])

    def test_update_split_mesh_points(self):
        ugrid, _, eids = _make_three_quad_ugrid()
        sm = split_ugrid_by_domain(ugrid, np.array([10, 20, 30]), domain_name='By Property')
        xyz_orig = vtk_to_numpy(ugrid.GetPoints().GetData()).copy()
        xyz_disp = xyz_orig + np.array([0.0, 0.0, 2.5])
        update_split_mesh_points(sm, xyz_disp)
        split_xyz = vtk_to_numpy(sm.ugrid.GetPoints().GetData())
        np.testing.assert_allclose(split_xyz[:, 2], 2.5)

    def test_ese_gui_result_averaging_domains(self):
        ugrid, nids, eids = _make_three_quad_ugrid()
        model = _make_three_quad_bdf()
        geom = ResultGeometry.from_bdf(model)
        ese = np.array([10.0, 30.0, 90.0], dtype='float32')
        res = CentroidalNodalGuiResult(
            1, header='Strain Energy: Static', title='Strain Energy',
            scalar=ese, element_id=eids, node_id=nids, geometry=geom)
        self.assertEqual(res.get_location(1, 'Strain Energy'), 'centroid')
        self.assertEqual(res.get_averaging_domain(1, 'Strain Energy'), 'All')

        # Switch to nodal Mean + By Property
        res.set_sidebar_args(1, 'Strain Energy', nodal_combine='Mean',
                             averaging_domain='By Property')
        self.assertEqual(res.get_location(1, 'Strain Energy'), 'node')
        self.assertEqual(res.get_averaging_domain(1, 'Strain Energy'), 'By Property')
        self.assertIn('By Property', res.get_annotation(1, 'Strain Energy'))
        rnids, rdids, rvals = res.get_domain_fringe_result(1, 'Strain Energy')
        pmap = {(int(n), int(d)): float(v) for n, d, v in zip(rnids, rdids, rvals)}
        self.assertAlmostEqual(pmap[(2, 10)], 10.0)
        self.assertAlmostEqual(pmap[(2, 20)], 30.0)
        self.assertAlmostEqual(pmap[(3, 20)], 30.0)
        self.assertAlmostEqual(pmap[(3, 30)], 90.0)

    def test_solid_and_composite_gui_results_averaging_domain(self):
        # Solid
        smodel, scase = _make_solid_stress_case()
        sgeom = ResultGeometry.from_bdf(smodel)
        sdict, _, _ = solid_cases_to_iresult([scase], is_stress=True)
        sres = SolidStrainStressResults2(
            1, smodel, sgeom.node_id, sgeom.element_id, [scase], sdict,
            'Solid Stress', geometry=sgeom)
        sres.set_sidebar_args(0, (0, 0, ''), methods_keys=[1],
                              nodal_combine='Mean', averaging_domain='By Property')
        self.assertEqual(sres.get_averaging_domain(0, (0, 0, '')), 'By Property')
        rnids, rdids, rvals = sres.get_domain_fringe_result(0, (0, 0, ''))
        pmap = {(int(n), int(d)): float(v) for n, d, v in zip(rnids, rdids, rvals)}
        self.assertAlmostEqual(pmap[(2, 10)], 100.0)
        self.assertAlmostEqual(pmap[(2, 20)], 300.0)

        # Composite
        cmodel = _make_three_quad_bdf()
        cgeom = ResultGeometry.from_bdf(cmodel)
        ccase = _make_composite_stress_case({1: 50.0, 2: 150.0, 3: 450.0})
        cres = CompositeStrainStressResults2(
            1, cmodel, cgeom.element_id, ccase, {0: 'o11'}, 'Composite Stress',
            geometry=cgeom)
        cres.set_sidebar_args(0, (0, 0, ''), min_max_method='Mean',
                              nodal_combine='Mean', averaging_domain='By Material')
        self.assertEqual(cres.get_location(0, (0, 0, '')), 'node')
        self.assertEqual(cres.get_averaging_domain(0, (0, 0, '')), 'By Material')
        rnids, rdids, rvals = cres.get_domain_fringe_result(0, (0, 0, ''))
        mmap = {(int(n), int(d)): float(v) for n, d, v in zip(rnids, rdids, rvals)}
        self.assertAlmostEqual(mmap[(2, 1)], 100.0)
        self.assertAlmostEqual(mmap[(3, 1)], 150.0)
        self.assertAlmostEqual(mmap[(3, 2)], 450.0)

    def test_headless_gui_split_mesh_cycle(self):
        import os
        import pyNastran
        from pyNastran.gui.headless import create_headless_gui, save_views
        from pyNastran.gui.headless_cases import find_case, result_options
        from pyNastran.gui.headless_recipe import export_recipe
        import tempfile

        model_dir = os.path.join(pyNastran.__path__[0], '..', 'models', 'sol_101_elements')
        bdf_path = os.path.join(model_dir, 'static_solid_shell_bar.bdf')
        op2_path = os.path.join(model_dir, 'static_solid_shell_bar.op2')
        if not (os.path.exists(bdf_path) and os.path.exists(op2_path)):
            self.skipTest('static_solid_shell_bar model not available')

        gui = create_headless_gui(200, 150, default_settings=True)
        try:
            gui.on_load_geometry(bdf_path, geometry_format='nastran', plot=False)
            gui.on_load_results(op2_path)
            icase = find_case(gui, 'Stress / Plate; von Mises')
            npts_unsplit = gui.grid.GetNumberOfPoints()

            # save_views with result_options={'nodal_combine': 'Mean', 'averaging_domain': 'By Property'}
            with tempfile.TemporaryDirectory() as tmpdir:
                out_png = os.path.join(tmpdir, 'split_pid.png')
                save_views(
                    gui, out_png, views=['iso'], icase=icase,
                    result_options={'nodal_combine': 'Mean', 'averaging_domain': 'By Property'},
                )
                self.assertTrue(os.path.exists(out_png))
                self.assertIsNotNone(getattr(gui, '_active_split_mesh', None))
                split_input = gui.grid_mapper.GetInput()
                self.assertGreater(split_input.GetNumberOfPoints(), npts_unsplit)
                self.assertEqual(split_input.GetNumberOfCells(), gui.grid.GetNumberOfCells())

            # Set via _set_case so sidebar options stay active, then verify export_recipe
            opts_pid = result_options(gui, icase, nodal_combine='Mean',
                                      averaging_domain='By Property')
            gui._set_case(None, icase, explicit=True, skip_click_check=True,
                          sidebar_kwargs=opts_pid)
            recipe = export_recipe(gui)
            shot_opts = recipe['shots'][0].get('result_options', {})
            self.assertEqual(shot_opts.get('nodal_combine'), 'Mean')
            self.assertEqual(shot_opts.get('averaging_domain'), 'By Property')

            # Switch back to All -> restores unsplit self.grid
            opts_all = result_options(gui, icase, nodal_combine='Mean',
                                      averaging_domain='All')
            gui._set_case(None, icase, explicit=True, skip_click_check=True,
                          sidebar_kwargs=opts_all)
            self.assertIsNone(getattr(gui, '_active_split_mesh', None))
            self.assertIs(gui.grid_mapper.GetInput(), gui.grid)
        finally:
            gui.close()


if __name__ == '__main__':
    unittest.main()
