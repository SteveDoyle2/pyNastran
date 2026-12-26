"""
Unit and headless GUI tests for general VTK 2D shell -> 3D solid extrusion
(``pyNastran.gui.utils.vtk.shell_thickness``) across ``nastran`` and
``nastranv`` formats.
"""
from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

import numpy as np
from vtkmodules.vtkCommonCore import vtkPoints
from vtkmodules.vtkCommonDataModel import (
    vtkCellArray, vtkUnstructuredGrid,
    VTK_HEXAHEDRON, VTK_LINE, VTK_QUAD, VTK_TRIANGLE, VTK_WEDGE,
)
from vtkmodules.util.numpy_support import numpy_to_vtk, vtk_to_numpy

from cpylog import SimpleLogger
from pyNastran.bdf.bdf import BDF
from pyNastran.gui.headless import create_headless_gui
from pyNastran.gui.utils.vtk.base_utils import numpy_to_vtk_idtype
from pyNastran.gui.utils.vtk.shell_thickness import (
    ShellThicknessData, extrude_shells_to_3d,
    register_shell_thickness, set_shell_thickness,
)


def _make_mixed_ugrid() -> vtkUnstructuredGrid:
    """1 quad (cell 0), 1 line (cell 1), 1 triangle (cell 2) in the z=0 plane."""
    xyz = np.array([
        [0.0, 0.0, 0.0],  # 0
        [1.0, 0.0, 0.0],  # 1
        [1.0, 1.0, 0.0],  # 2
        [0.0, 1.0, 0.0],  # 3
        [2.0, 0.0, 0.0],  # 4
    ], dtype=np.float64)
    offsets = np.array([0, 4, 6, 9], dtype=np.int64)
    conn = np.array([0, 1, 2, 3, 1, 4, 1, 4, 2], dtype=np.int64)
    cell_types = np.array([VTK_QUAD, VTK_LINE, VTK_TRIANGLE], dtype=np.uint8)

    pts = vtkPoints()
    pts.SetData(numpy_to_vtk(xyz, deep=1))
    cells = vtkCellArray()
    cells.SetData(numpy_to_vtk_idtype(offsets), numpy_to_vtk_idtype(conn))

    ugrid = vtkUnstructuredGrid()
    ugrid.SetPoints(pts)
    ugrid.SetCells(numpy_to_vtk(cell_types, deep=1), cells)

    cd_arr = numpy_to_vtk(np.array([10.0, 20.0, 30.0]), deep=1)
    cd_arr.SetName('cell_val')
    ugrid.GetCellData().SetScalars(cd_arr)

    pd_arr = numpy_to_vtk(np.array([1.0, 2.0, 3.0, 4.0, 5.0]), deep=1)
    pd_arr.SetName('node_val')
    ugrid.GetPointData().SetScalars(pd_arr)
    return ugrid


def _write_shell_and_caero_bdf(bdf_path: Path) -> Path:
    """Write a small BDF with CQUAD4 (with ZOFFS), CTRIA3, and CAERO1."""
    model = BDF(log=SimpleLogger('error'))
    model.add_grid(1, [0.0, 0.0, 0.0])
    model.add_grid(2, [1.0, 0.0, 0.0])
    model.add_grid(3, [1.0, 1.0, 0.0])
    model.add_grid(4, [0.0, 1.0, 0.0])
    model.add_grid(5, [2.0, 0.5, 0.0])
    model.add_mat1(1, 1e7, None, 0.3, rho=0.1)
    model.add_pshell(10, mid1=1, t=0.2)
    model.add_pshell(20, mid1=1, t=0.4)
    model.add_cquad4(101, 10, [1, 2, 3, 4], zoffset=0.05)
    model.add_ctria3(102, 20, [2, 5, 3], zoffset=-0.1)
    model.add_caero1(1001, 1, 1, [0.0, 0.0, 0.0], 1.0, [0.0, 1.0, 0.0], 1.0,
                     cp=0, nspan=2, nchord=2)
    model.add_paero1(1)
    model.add_aero(1.0, 1.0, 1.0, acsid=0)
    model.write_bdf(str(bdf_path))
    return bdf_path


class TestShellThicknessVTK(unittest.TestCase):
    def test_extrude_mixed_quad_line_tri_with_offset_and_data(self) -> None:
        ugrid = _make_mixed_ugrid()
        data = ShellThicknessData(
            thickness=np.array([0.2, 0.4]),
            offset=np.array([0.05, -0.1]),
            cell_indices=np.array([0, 2]),
        )
        out = extrude_shells_to_3d(ugrid, data, scale=2.0, use_offset=True)

        self.assertEqual(out.GetNumberOfCells(), 3)
        ctypes = vtk_to_numpy(out.GetCellTypesArray())
        self.assertEqual(int(ctypes[0]), VTK_HEXAHEDRON)
        self.assertEqual(int(ctypes[1]), VTK_LINE)
        self.assertEqual(int(ctypes[2]), VTK_WEDGE)

        # Cell data preserved 1:1
        cd = vtk_to_numpy(out.GetCellData().GetScalars())
        np.testing.assert_allclose(cd, [10.0, 20.0, 30.0])

        # Hex z-range: zoff=0.05, scale*t=0.4 -> [-0.15, +0.25]
        hex_cell = out.GetCell(0)
        hex_pts = np.array([out.GetPoint(hex_cell.GetPointId(i)) for i in range(8)])
        self.assertAlmostEqual(hex_pts[:, 2].min(), -0.15, places=12)
        self.assertAlmostEqual(hex_pts[:, 2].max(), 0.25, places=12)

        # Wedge z-range: zoff=-0.1, scale*t=0.8 -> [-0.5, +0.3]
        wedge_cell = out.GetCell(2)
        wedge_pts = np.array([out.GetPoint(wedge_cell.GetPointId(i)) for i in range(6)])
        self.assertAlmostEqual(wedge_pts[:, 2].min(), -0.5, places=12)
        self.assertAlmostEqual(wedge_pts[:, 2].max(), 0.3, places=12)
        # Positive-volume VTK_WEDGE orientation check: face 0 (0,1,2) normal points +z
        v01 = wedge_pts[1] - wedge_pts[0]
        v02 = wedge_pts[2] - wedge_pts[0]
        self.assertGreater(np.cross(v01, v02)[2], 0.0)

        # Point data mapped onto extruded vertices
        pd = vtk_to_numpy(out.GetPointData().GetScalars())
        self.assertEqual(pd.shape[0], out.GetNumberOfPoints())
        # Bottom and top corners of hex share source point scalars [1, 2, 3, 4]
        hex_node_vals = [pd[hex_cell.GetPointId(i)] for i in range(8)]
        np.testing.assert_allclose(hex_node_vals, [1.0, 2.0, 3.0, 4.0, 1.0, 2.0, 3.0, 4.0])

    def test_tapered_airfoil_corners_no_offset(self) -> None:
        ugrid = _make_mixed_ugrid()
        # Sharp LE (corners 0, 3 have t=0) and finite TE (corners 1, 2 have t=0.1)
        data = ShellThicknessData(
            thickness=np.array([[0.0, 0.1, 0.1, 0.0]]),
            offset=None,
            cell_indices=np.array([0]),
        )
        out = extrude_shells_to_3d(ugrid, data, scale=3.0)
        hex_cell = out.GetCell(0)
        pts = np.array([out.GetPoint(hex_cell.GetPointId(i)) for i in range(8)])
        # Corner 0 & 3 at z=0, corner 1 & 2 at ±0.15
        self.assertAlmostEqual(pts[0, 2], 0.0, places=12)
        self.assertAlmostEqual(pts[4, 2], 0.0, places=12)
        self.assertAlmostEqual(pts[1, 2], -0.15, places=12)
        self.assertAlmostEqual(pts[5, 2], 0.15, places=12)


class TestShellThicknessGui(unittest.TestCase):
    def _verify_format(self, fmt: str) -> None:
        with tempfile.TemporaryDirectory() as dirname:
            bdf_path = _write_shell_and_caero_bdf(Path(dirname) / 'shells.bdf')
            gui = create_headless_gui()
            try:
                gui.on_load_geometry(str(bdf_path), geometry_format=fmt)

                # Lazy registration: flag is set, provider not yet evaluated, 3D grid not built
                main_prop = gui.geometry_properties['main']
                self.assertTrue(main_prop.has_shell_thickness)
                self.assertFalse(main_prop.show_shell_thickness)
                self.assertTrue(callable(gui.shell_thickness_data['main']))
                self.assertNotIn('main', gui.shell_thickness_grids)

                # Toggle 3D shells on via EditGeometryProperties pipeline
                main_prop_copy = gui.geometry_properties['main']
                from copy import deepcopy
                override = deepcopy(main_prop_copy)
                override.show_shell_thickness = True
                override.shell_scale = 2.0
                gui.on_update_geometry_properties_override_dialog({'main': override})

                self.assertTrue(gui.geometry_properties['main'].show_shell_thickness)
                self.assertAlmostEqual(gui.geometry_properties['main'].shell_scale, 2.0)
                self.assertIn('main', gui.shell_thickness_grids)
                grid_3d = gui.shell_thickness_grids['main']
                ctypes = set(vtk_to_numpy(grid_3d.GetCellTypesArray()).tolist())
                self.assertIn(VTK_HEXAHEDRON, ctypes)
                self.assertIn(VTK_WEDGE, ctypes)

                # Toggle off restores original 2D grid
                override_off = deepcopy(gui.geometry_properties['main'])
                override_off.show_shell_thickness = False
                gui.on_update_geometry_properties_override_dialog({'main': override_off})
                self.assertFalse(gui.geometry_properties['main'].show_shell_thickness)
                self.assertNotIn('main', gui.shell_thickness_grids)
                self.assertIs(gui.geometry_actors['main'].GetMapper().GetInput(), gui.grid)

                # Also verify caero_boxes registration with offset=None + cell scalars
                if 'caero_boxes' in gui.alt_grids:
                    nc = gui.alt_grids['caero_boxes'].GetNumberOfCells()
                    register_shell_thickness(
                        gui, 'caero_boxes',
                        thickness=np.full((nc, 4), 0.1),
                        offset=None,
                    )
                    self.assertTrue(gui.geometry_properties['caero_boxes'].has_shell_thickness)
                    u3d = set_shell_thickness(gui, 'caero_boxes', show=True, scale=5.0, render=False)
                    self.assertIsNotNone(u3d)
                    self.assertTrue(np.all(vtk_to_numpy(u3d.GetCellTypesArray()) == VTK_HEXAHEDRON))
                    vals = np.arange(nc, dtype=float)
                    gui.set_alt_grid_cell_scalars('caero_boxes', vals)
                    cd3d = vtk_to_numpy(u3d.GetCellData().GetScalars())
                    np.testing.assert_allclose(cd3d, vals)
            finally:
                gui.close()

    def test_nastran_format(self) -> None:
        self._verify_format('nastran')

    def test_nastranv_format(self) -> None:
        self._verify_format('nastranv')


if __name__ == '__main__':
    unittest.main()
