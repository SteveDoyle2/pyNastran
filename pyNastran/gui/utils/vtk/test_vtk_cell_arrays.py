"""Unit tests for modern VTK 9+ cell-array builders and modular vtkmodules imports."""
import subprocess
import sys
import unittest

import numpy as np

from pyNastran.gui.vtk_interface import vtkUnstructuredGrid
from pyNastran.gui.vtk_util import vtk_to_numpy
from pyNastran.gui.utils.vtk.base_utils import (
    create_vtk_cell_array, get_cell_types_array,
)
from pyNastran.gui.utils.vtk.vtk_utils import (
    numpy_to_vtk_points,
    create_vtk_cells_of_constant_element_type,
    create_vtk_cells_of_constant_element_types,
    create_unstructured_point_grid,
)
from pyNastran.gui.utils.vtk.vectorized_geometry import (
    build_vtk_geometry,
    build_vtk_geometry_from_connectivity,
    create_offset_arrays,
)


def _cell_point_ids(grid: vtkUnstructuredGrid, icell: int) -> list[int]:
    cell = grid.GetCell(icell)
    return [cell.GetPointId(i) for i in range(cell.GetNumberOfPoints())]


class TestVtkCellArrays(unittest.TestCase):
    """Tests for 32-bit/64-bit vtkCellArray.SetData builders and modular imports."""

    def test_create_vtk_cell_array_32bit_and_empty(self):
        offsets = np.array([0, 3, 7], dtype=np.int64)
        conn = np.array([0, 1, 2, 0, 2, 3, 4], dtype=np.int64)
        cells = create_vtk_cell_array(offsets, conn)
        self.assertEqual(cells.GetNumberOfCells(), 2)
        self.assertFalse(cells.IsStorage64Bit())
        np.testing.assert_array_equal(vtk_to_numpy(cells.GetOffsetsArray()), offsets)
        np.testing.assert_array_equal(vtk_to_numpy(cells.GetConnectivityArray()), conn)

        # Empty cell array
        empty = create_vtk_cell_array(np.array([0], dtype=np.int32),
                                      np.array([], dtype=np.int32))
        self.assertEqual(empty.GetNumberOfCells(), 0)
        self.assertFalse(empty.IsStorage64Bit())

    def test_create_vtk_cell_array_64bit_fallback(self):
        big_id = np.iinfo(np.int32).max + 10
        offsets = np.array([0, 2], dtype=np.int64)
        conn = np.array([0, big_id], dtype=np.int64)
        cells = create_vtk_cell_array(offsets, conn)
        self.assertEqual(cells.GetNumberOfCells(), 1)
        self.assertTrue(cells.IsStorage64Bit())
        np.testing.assert_array_equal(vtk_to_numpy(cells.GetConnectivityArray()), conn)

    def test_constant_element_type_single_and_mixed(self):
        xyz = np.array([
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [2.0, 0.0, 0.0],
        ], dtype='float32')
        points = numpy_to_vtk_points(xyz)

        # Single type (tri3)
        grid = vtkUnstructuredGrid()
        grid.SetPoints(points)
        tris = np.array([[0, 1, 2], [0, 2, 3]], dtype='int32')
        create_vtk_cells_of_constant_element_type(grid, tris, 'tri3')
        self.assertEqual(grid.GetNumberOfCells(), 2)
        self.assertFalse(grid.GetCells().IsStorage64Bit())
        self.assertEqual(_cell_point_ids(grid, 0), [0, 1, 2])
        self.assertEqual(_cell_point_ids(grid, 1), [0, 2, 3])
        np.testing.assert_array_equal(vtk_to_numpy(get_cell_types_array(grid)), [5, 5])

        # Mixed types (quad4 + tri3 + line)
        grid2 = vtkUnstructuredGrid()
        grid2.SetPoints(points)
        quads = np.array([[0, 1, 2, 3]], dtype='int32')
        tri1 = np.array([[1, 4, 2]], dtype='int32')
        lines = np.array([[0, 4]], dtype='int32')
        create_vtk_cells_of_constant_element_types(
            grid2, [quads, tri1, lines], ['quad4', 'tri3', 'line'])
        self.assertEqual(grid2.GetNumberOfCells(), 3)
        self.assertFalse(grid2.GetCells().IsStorage64Bit())
        self.assertEqual(_cell_point_ids(grid2, 0), [0, 1, 2, 3])
        self.assertEqual(_cell_point_ids(grid2, 1), [1, 4, 2])
        self.assertEqual(_cell_point_ids(grid2, 2), [0, 4])
        np.testing.assert_array_equal(vtk_to_numpy(get_cell_types_array(grid2)), [9, 5, 3])

        # Point grid helper
        pgrid = create_unstructured_point_grid(points, len(xyz))
        self.assertEqual(pgrid.GetNumberOfCells(), len(xyz))
        self.assertFalse(pgrid.GetCells().IsStorage64Bit())

    def test_vectorized_geometry_legacy_and_modern(self):
        xyz = np.array([
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
        ], dtype='float32')
        points = numpy_to_vtk_points(xyz)
        tris = np.array([[0, 1, 2], [0, 2, 3]], dtype='int32')

        # Backwards-compatible build_vtk_geometry
        _, n_nodes, cell_type, cell_offset = create_offset_arrays(
            np.array([]), tris, 2, 5, 0, 3)
        ugrid_legacy = vtkUnstructuredGrid()
        ugrid_legacy.SetPoints(points)
        build_vtk_geometry(2, ugrid_legacy, n_nodes.ravel(), cell_type, cell_offset)
        self.assertEqual(ugrid_legacy.GetNumberOfCells(), 2)
        self.assertFalse(ugrid_legacy.GetCells().IsStorage64Bit())
        self.assertEqual(_cell_point_ids(ugrid_legacy, 0), [0, 1, 2])
        self.assertEqual(_cell_point_ids(ugrid_legacy, 1), [0, 2, 3])

        # Modern build_vtk_geometry_from_connectivity
        ugrid_modern = vtkUnstructuredGrid()
        ugrid_modern.SetPoints(points)
        build_vtk_geometry_from_connectivity(
            ugrid_modern,
            np.array([0, 3, 6], dtype='int32'),
            tris.ravel(),
            np.array([5, 5], dtype='uint8'),
        )
        self.assertEqual(ugrid_modern.GetNumberOfCells(), 2)
        self.assertFalse(ugrid_modern.GetCells().IsStorage64Bit())
        self.assertEqual(_cell_point_ids(ugrid_modern, 0), [0, 1, 2])
        self.assertEqual(_cell_point_ids(ugrid_modern, 1), [0, 2, 3])

    def test_modular_vtkmodules_imports_do_not_load_full_vtk(self):
        code = (
            "import sys\n"
            "import pyNastran.gui.vtk_common_core\n"
            "import pyNastran.gui.vtk_interface\n"
            "import pyNastran.gui.vtk_rendering_core\n"
            "import pyNastran.gui.vtk_util\n"
            "import pyNastran.gui.utils.vtk.base_utils\n"
            "import pyNastran.gui.utils.vtk.vtk_utils\n"
            "import pyNastran.gui.utils.vtk.vectorized_geometry\n"
            "import pyNastran.gui.test.mock_vtk\n"
            "assert 'vtk' not in sys.modules, 'top-level vtk was imported!'\n"
            "assert 'vtkmodules.all' not in sys.modules, 'vtkmodules.all was imported!'\n"
        )
        result = subprocess.run(
            [sys.executable, '-c', code],
            capture_output=True, text=True, check=False,
        )
        self.assertEqual(result.returncode, 0, msg=result.stderr)

    def test_float_dtype_preserved_for_shell_thickness_and_split_mesh(self):
        from pyNastran.gui.vtk_common_core import vtkPoints
        from pyNastran.gui.vtk_util import numpy_to_vtk
        from pyNastran.gui.utils.vtk.split_mesh import split_ugrid_by_domain, update_split_mesh_points
        from pyNastran.gui.utils.vtk.shell_thickness import ShellThicknessData, extrude_shells_to_3d

        xyz_base = np.array([
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
        ], dtype=np.float64)

        for expected_dtype in (np.float32, np.float64):
            pts = vtkPoints()
            pts.SetData(numpy_to_vtk(xyz_base.astype(expected_dtype), deep=1))
            grid = vtkUnstructuredGrid()
            grid.SetPoints(pts)
            create_vtk_cells_of_constant_element_type(
                grid, np.array([[0, 1, 2, 3]], dtype='int32'), 'quad4')

            # Split mesh follows source grid dtype on build and update
            sm = split_ugrid_by_domain(grid, np.array([1], dtype='int64'), 'Property')
            self.assertEqual(vtk_to_numpy(sm.ugrid.GetPoints().GetData()).dtype, expected_dtype)
            update_split_mesh_points(sm, xyz_base + 1.0)
            self.assertEqual(vtk_to_numpy(sm.ugrid.GetPoints().GetData()).dtype, expected_dtype)

            # Extruded shell thickness follows source grid point dtype and uses 32-bit cells
            data = ShellThicknessData(
                thickness=np.array([0.2], dtype=np.float64),
                offset=None,
                cell_indices=np.array([0], dtype=np.int64),
            )
            out = extrude_shells_to_3d(grid, data, scale=1.0)
            self.assertEqual(vtk_to_numpy(out.GetPoints().GetData()).dtype, expected_dtype)
            self.assertFalse(out.GetCells().IsStorage64Bit())


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
