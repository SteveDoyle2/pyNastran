"""Tests standalone 3D export (.html, .glb, .gltf, .vtp, .vtu)."""
from __future__ import annotations

import base64
import json
import os
import re
import struct
import tempfile
import unittest

import numpy as np
from vtkmodules.vtkIOXML import (
    vtkXMLPolyDataReader,
    vtkXMLUnstructuredGridReader,
)

import pyNastran
from pyNastran.bdf.bdf import BDF
from pyNastran.gui.headless import create_headless_gui, load_model
from pyNastran.gui.headless_cases import add_fringe_case, find_case
from pyNastran.gui.utils.vtk.export_3d import export_3d, extract_visible_surface

PKG_PATH = pyNastran.__path__[0]
SOLID_BENDING_DIR = os.path.join(PKG_PATH, '..', 'models', 'solid_bending')
SOLID_BENDING_BDF = os.path.join(SOLID_BENDING_DIR, 'solid_bending.bdf')
SOLID_BENDING_OP2 = os.path.join(SOLID_BENDING_DIR, 'solid_bending.op2')


def _parse_glb(path: str) -> tuple[dict, bytes]:
    """Parses a binary glTF 2.0 (.glb) file and returns (json_dict, bin_bytes)."""
    with open(path, 'rb') as f:
        data = f.read()
    assert len(data) >= 20, f'GLB too short: {len(data)}'
    magic, version, total_len = struct.unpack_from('<4sII', data, 0)
    assert magic == b'glTF', f'Bad GLB magic: {magic!r}'
    assert version == 2, f'Unexpected GLB version: {version}'
    assert total_len == len(data), f'GLB header length {total_len} != file size {len(data)}'

    offset = 12
    json_len, json_type = struct.unpack_from('<I4s', data, offset)
    assert json_type == b'JSON', f'Expected JSON chunk, got {json_type!r}'
    offset += 8
    gltf = json.loads(data[offset:offset + json_len].decode('utf-8'))
    offset += json_len

    bin_bytes = b''
    if offset < len(data):
        bin_len, bin_type = struct.unpack_from('<I4s', data, offset)
        assert bin_type == b'BIN\x00', f'Expected BIN chunk, got {bin_type!r}'
        offset += 8
        bin_bytes = data[offset:offset + bin_len]
        offset += bin_len
    assert offset == len(data)
    return gltf, bin_bytes


def _extract_html_payload(html_text: str) -> dict:
    """Extracts the embedded JSON DATA payload from an exported .html file."""
    match = re.search(r'const DATA = (\{.*?\});\n', html_text, flags=re.DOTALL)
    assert match is not None, 'Could not locate embedded DATA payload in HTML'
    return json.loads(match.group(1))


class TestExport3D(unittest.TestCase):
    """Tests extract_visible_surface, export_3d, and on_export_3d."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.gui = create_headless_gui(width=400, height=300, default_settings=True)
        load_model(cls.gui, SOLID_BENDING_BDF, output_filename=SOLID_BENDING_OP2)
        cls.icase_disp = find_case(cls.gui, 'Displacement T_XYZ')
        cls.icase_eid = find_case(cls.gui, 'ElementID')
        # Add a clean float centroidal case for thresholding tests
        ncells = cls.gui.grid.GetNumberOfCells()
        cls.icase_cell_float = add_fringe_case(
            cls.gui, 'CellMetric',
            np.linspace(0.0, 100.0, ncells, dtype='float32'),
            location='centroid', data_format='%.1f')

    def setUp(self) -> None:
        self.gui.grid_mapper.ScalarVisibilityOn()
        self.gui.clipping_obj.clear_clipping(render=False, show_log=False)
        self.gui.settings.set_fringe_threshold(None, None, render=False, quiet=True)
        self.gui.settings.set_nan_color((1.0, 1.0, 1.0), 1.0, render=False, quiet=True)

    def test_html_geometry_only_nodal_and_centroidal(self) -> None:
        """HTML export works for geometry-only, nodal fringe, and centroidal fringe with zero external CDNs."""
        gui = self.gui
        with tempfile.TemporaryDirectory() as tmpdir:
            # 1. Geometry-only (no fringe)
            gui.clear_legend()
            gui.icase_fringe = None
            gui.grid_mapper.ScalarVisibilityOff()
            html_geom = os.path.join(tmpdir, 'geom.html')
            out = export_3d(gui, html_geom, title='Geometry Only')
            self.assertEqual(out, html_geom)
            text_geom = open(html_geom, encoding='utf-8').read()
            self.assertIn('<canvas id="canvas">', text_geom)
            self.assertIn('gl.createShader', text_geom)
            self.assertNotIn('http://', text_geom)
            self.assertNotIn('https://', text_geom)
            self.assertNotIn('<div id="legend"', text_geom)
            payload_geom = _extract_html_payload(text_geom)
            self.assertGreater(payload_geom['nIdx'], 0)
            self.assertGreater(payload_geom['nEdgeVerts'], 0)
            gui.grid_mapper.ScalarVisibilityOn()

            # 2. Nodal fringe (Displacement)
            gui.cycle_results_explicit(self.icase_disp, explicit=True, show_msg=False)
            html_nodal = os.path.join(tmpdir, 'nodal.html')
            export_3d(gui, html_nodal)
            text_nodal = open(html_nodal, encoding='utf-8').read()
            self.assertIn('<div id="legend"', text_nodal)
            self.assertIn('legend-ticks', text_nodal)
            self.assertNotIn('http://', text_nodal)
            self.assertNotIn('https://', text_nodal)
            surf_nodal = extract_visible_surface(gui)
            self.assertGreater(surf_nodal.n_triangles, 0)
            # Indexed nodal vertices: fewer vertices than 3 * n_triangles
            self.assertLess(len(surf_nodal.positions), len(surf_nodal.indices))

            # 3. Centroidal fringe (ElementID / CellMetric)
            gui.cycle_results_explicit(self.icase_cell_float, explicit=True, show_msg=False)
            html_cell = os.path.join(tmpdir, 'cell.html')
            export_3d(gui, html_cell)
            text_cell = open(html_cell, encoding='utf-8').read()
            self.assertIn('CellMetric', text_cell)
            self.assertIn('100.0', text_cell)
            self.assertIn('0.0', text_cell)
            surf_cell = extract_visible_surface(gui)
            # Cell-centered scalars expand vertices per triangle (3 * n_triangles)
            self.assertEqual(len(surf_cell.positions), 3 * surf_cell.n_triangles)

    def test_gpu_clip_and_nan_threshold_reduce_triangles(self) -> None:
        """GPU-clipped mesh and NaN-thresholded (nan_opacity=0) mesh drop hidden triangles."""
        gui = self.gui
        gui.cycle_results_explicit(self.icase_cell_float, explicit=True, show_msg=False)
        surf_full = extract_visible_surface(gui)
        n_full = surf_full.n_triangles
        self.assertGreater(n_full, 10)

        # GPU clip (1 plane <= MAX_GPU_PLANES -> GPU clipping path)
        # Clip along the long Z axis of the solid block so the kept slice has
        # strictly fewer surface triangles than the full solid skin.
        bounds = gui.grid.GetBounds()
        z_cut = bounds[4] + 0.85 * (bounds[5] - bounds[4])
        gui.clipping_obj.set_clip_planes([f'z>{z_cut:.6g}'], mode='cut',
                                         render=False, show_log=False)
        self.assertTrue(gui.clipping_obj.is_clipped)
        self.assertFalse(gui.clipping_obj.is_cpu_cut)
        surf_clipped = extract_visible_surface(gui)
        self.assertGreater(surf_clipped.n_triangles, 0)
        self.assertLess(surf_clipped.n_triangles, n_full)
        self.assertGreaterEqual(float(surf_clipped.positions[:, 2].min()), z_cut - 1e-4)

        with tempfile.TemporaryDirectory() as tmpdir:
            html_clip = os.path.join(tmpdir, 'clipped.html')
            export_3d(gui, html_clip)
            payload_clip = _extract_html_payload(open(html_clip, encoding='utf-8').read())
            self.assertEqual(payload_clip['nIdx'], 3 * surf_clipped.n_triangles)

        # Clear clip and test NaN-thresholded cells with nan_opacity=0.0
        gui.clipping_obj.clear_clipping(render=False, show_log=False)
        gui.settings.set_nan_color((1.0, 1.0, 1.0), 0.0, render=False, quiet=True)
        gui.settings.set_fringe_threshold(threshold_min=60.0, render=False, quiet=True)
        surf_thresh = extract_visible_surface(gui)
        self.assertGreater(surf_thresh.n_triangles, 0)
        self.assertLess(surf_thresh.n_triangles, n_full)
        # All remaining vertices must have alpha > 0
        self.assertTrue(np.all(surf_thresh.colors[:, 3] > 0))

    def test_glb_and_gltf_export(self) -> None:
        """Binary .glb and embedded .gltf conform to glTF 2.0 with valid accessors and buffers."""
        gui = self.gui
        gui.cycle_results_explicit(self.icase_disp, explicit=True, show_msg=False)
        with tempfile.TemporaryDirectory() as tmpdir:
            glb_path = os.path.join(tmpdir, 'model.glb')
            export_3d(gui, glb_path, title='SolidBending')
            gltf, bin_bytes = _parse_glb(glb_path)

            self.assertEqual(gltf['asset']['version'], '2.0')
            self.assertEqual(len(gltf['buffers']), 1)
            self.assertEqual(gltf['buffers'][0]['byteLength'], len(bin_bytes))

            prim = gltf['meshes'][0]['primitives'][0]
            attrs = prim['attributes']
            self.assertIn('POSITION', attrs)
            self.assertIn('NORMAL', attrs)
            self.assertIn('COLOR_0', attrs)
            self.assertIn('indices', prim)

            pos_acc = gltf['accessors'][attrs['POSITION']]
            nrm_acc = gltf['accessors'][attrs['NORMAL']]
            col_acc = gltf['accessors'][attrs['COLOR_0']]
            idx_acc = gltf['accessors'][prim['indices']]

            self.assertEqual(pos_acc['type'], 'VEC3')
            self.assertEqual(pos_acc['componentType'], 5126)
            self.assertIn('min', pos_acc)
            self.assertIn('max', pos_acc)
            self.assertEqual(nrm_acc['count'], pos_acc['count'])
            self.assertEqual(col_acc['type'], 'VEC4')
            self.assertEqual(col_acc['componentType'], 5121)
            self.assertTrue(col_acc['normalized'])
            self.assertEqual(col_acc['count'], pos_acc['count'])
            self.assertGreater(idx_acc['count'], 0)
            self.assertEqual(idx_acc['count'] % 3, 0)

            mat = gltf['materials'][0]
            self.assertTrue(mat['doubleSided'])
            self.assertEqual(mat['alphaMode'], 'OPAQUE')

            # Embedded .gltf
            gltf_path = os.path.join(tmpdir, 'model.gltf')
            export_3d(gui, gltf_path)
            gltf_doc = json.load(open(gltf_path, encoding='utf-8'))
            self.assertEqual(gltf_doc['asset']['version'], '2.0')
            uri = gltf_doc['buffers'][0]['uri']
            self.assertTrue(uri.startswith('data:application/octet-stream;base64,'))
            decoded = base64.b64decode(uri.split(',', 1)[1])
            self.assertEqual(len(decoded), gltf_doc['buffers'][0]['byteLength'])

    def test_vtp_and_vtu_export_roundtrip(self) -> None:
        """Exported .vtp and .vtu read back cleanly with VTK readers and preserve scalars."""
        gui = self.gui
        gui.cycle_results_explicit(self.icase_disp, explicit=True, show_msg=False)
        with tempfile.TemporaryDirectory() as tmpdir:
            vtp_path = os.path.join(tmpdir, 'surface.vtp')
            vtu_path = os.path.join(tmpdir, 'volume.vtu')
            export_3d(gui, vtp_path)
            export_3d(gui, vtu_path)

            r_poly = vtkXMLPolyDataReader()
            r_poly.SetFileName(vtp_path)
            r_poly.Update()
            poly = r_poly.GetOutput()
            self.assertGreater(poly.GetNumberOfPoints(), 0)
            self.assertGreater(poly.GetNumberOfPolys(), 0)
            self.assertIsNotNone(poly.GetPointData().GetScalars())

            r_ugrid = vtkXMLUnstructuredGridReader()
            r_ugrid.SetFileName(vtu_path)
            r_ugrid.Update()
            ugrid = r_ugrid.GetOutput()
            self.assertGreater(ugrid.GetNumberOfPoints(), 0)
            self.assertGreater(ugrid.GetNumberOfCells(), 0)
            self.assertIsNotNone(ugrid.GetPointData().GetScalars())

    def test_gui_on_export_3d_and_bad_extension(self) -> None:
        """gui.on_export_3d exports cleanly and unsupported extensions raise ValueError."""
        gui = self.gui
        with tempfile.TemporaryDirectory() as tmpdir:
            out_path = os.path.join(tmpdir, 'via_gui.glb')
            written = gui.on_export_3d(out_path)
            self.assertEqual(written, out_path)
            self.assertTrue(os.path.exists(out_path))

            bad_path = os.path.join(tmpdir, 'model.obj')
            with self.assertRaises(ValueError):
                export_3d(gui, bad_path)

    def test_1d_elements_preserved(self) -> None:
        """1D elements (CROD/CBAR) are preserved alongside 2D shell surfaces."""
        model = BDF(debug=None)
        model.add_grid(1, [0.0, 0.0, 0.0])
        model.add_grid(2, [1.0, 0.0, 0.0])
        model.add_grid(3, [1.0, 1.0, 0.0])
        model.add_grid(4, [0.0, 1.0, 0.0])
        model.add_grid(5, [0.0, 0.0, 1.0])
        model.add_mat1(1, 1e7, None, 0.3)
        model.add_pshell(1, mid1=1, t=0.1)
        model.add_prod(2, mid=1, A=0.5)
        model.add_cquad4(1, 1, [1, 2, 3, 4])
        model.add_crod(2, 2, [1, 5])

        gui1d = create_headless_gui(width=300, height=200, default_settings=True)
        load_model(gui1d, model)
        surf = extract_visible_surface(gui1d)
        self.assertEqual(surf.n_triangles, 2)
        self.assertEqual(surf.n_lines, 1)

        with tempfile.TemporaryDirectory() as tmpdir:
            glb_path = os.path.join(tmpdir, 'mixed.glb')
            export_3d(gui1d, glb_path)
            gltf, _ = _parse_glb(glb_path)
            modes = [p['mode'] for p in gltf['meshes'][0]['primitives']]
            self.assertEqual(modes, [4, 1])  # TRIANGLES + LINES


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
