"""tests the single-actor (decluttered) node/element id labels of the Mark menu"""
from __future__ import annotations
import os
import time
import unittest

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkRenderingLabel import vtkLabelPlacementMapper, vtkPointSetToLabelHierarchy

import pyNastran
from pyNastran.bdf.bdf import BDF
from pyNastran.gui.headless import create_headless_gui, load_model
from pyNastran.gui.headless_cases import find_case
from pyNastran.gui.menus.highlight.highlight import create_mark_actors
from pyNastran.gui.menus.highlight.vtk_utils import (
    create_highlighted_actors, create_label_hierarchy_actor,
    get_label_priority, get_label_priority_mode)
from pyNastran.gui.utils.vtk.vtk_utils import (
    numpy_to_vtk, numpy_to_vtk_points, create_unstructured_point_grid)

PKG_PATH = pyNastran.__path__[0]
MODEL_PATH = os.path.join(PKG_PATH, '..', 'models')


def _plate_model(nx: int, ny: int) -> BDF:
    """an nx x ny CQUAD4 plate in the xy plane; nids/eids start at 101"""
    model = BDF(debug=None)
    nid = 101
    for j in range(ny + 1):
        for i in range(nx + 1):
            model.add_grid(nid, [float(i), float(j), 0.])
            nid += 1
    eid = 101
    for j in range(ny):
        for i in range(nx):
            n1 = 101 + j * (nx + 1) + i
            model.add_cquad4(eid, 1, [n1, n1 + 1, n1 + nx + 2, n1 + nx + 1])
            eid += 1
    model.add_pshell(1, mid1=1, t=0.1)
    model.add_mat1(1, 1e7, None, 0.3)
    return model


def _label_values(label_actor) -> np.ndarray:
    """
    gets the (int) label values that the hierarchy was built from

    Notes
    -----
    The hierarchy converts the numeric label array into a vtkStringArray
    (``GetLabels``), so ``GetPointData().GetArray(name)`` returns None.
    """
    mapper = label_actor.GetMapper()
    assert isinstance(mapper, vtkLabelPlacementMapper), type(mapper)
    hierarchy = mapper.GetInputAlgorithm()
    assert isinstance(hierarchy, vtkPointSetToLabelHierarchy), type(hierarchy)
    hierarchy.Update()
    labels = hierarchy.GetOutput().GetLabels()
    return np.array([int(labels.GetValue(i)) for i in range(labels.GetNumberOfValues())])


class TestHighlightLabels(unittest.TestCase):
    def test_mark_labels_one_actor(self):
        """
        Mark menu: the node/element id labels are one decluttered actor each

        Tests (exact):
        - one vtkActor2D for the nodes and one for the elements
        - the labels are the node/element ids (not 0-based vtk indices)
        - the label anchors are the node locations / element centroids
        - the actors render offscreen without errors
        """
        gui = create_headless_gui(400, 300, default_settings=True)
        load_model(gui, _plate_model(4, 3))
        all_nodes = gui.node_ids
        all_elements = gui.element_ids
        nodes = all_nodes[::2]
        elements = all_elements[1::3]

        actors = create_highlighted_actors(
            gui, gui.grid,
            all_nodes=all_nodes, nodes=nodes, set_node_scalars=True,
            all_elements=all_elements, elements=elements, set_element_scalars=True,
            add_actors=False)
        label_actors = create_mark_actors(
            gui.rend, True, True, len(nodes), len(elements), actors, label_size=12)
        self.assertEqual(len(label_actors), 2)
        node_labels, element_labels = label_actors
        assert np.array_equal(_label_values(node_labels), nodes)
        assert np.array_equal(_label_values(element_labels), elements)

        # anchors: nodes at the grid points; elements at the quad centroids
        xyz_nodes = vtk_to_numpy(
            node_labels.GetMapper().GetInputAlgorithm().GetOutput().GetPoints().GetData())
        inodes = np.searchsorted(all_nodes, nodes)
        assert np.allclose(xyz_nodes, gui.xyz_cid0[inodes, :])
        xyz_elements = vtk_to_numpy(
            element_labels.GetMapper().GetInputAlgorithm().GetOutput().GetPoints().GetData())
        ieid = elements - 101
        xc = ieid % 4 + 0.5
        yc = ieid // 4 + 0.5
        assert np.allclose(xyz_elements[:, 0], xc)
        assert np.allclose(xyz_elements[:, 1], yc)

        for actor in actors + label_actors:
            gui.rend.AddActor(actor)
        gui.Render()

    def test_label_priority(self):
        """
        the overlapping id labels are prioritized by the active fringe result

        Tests (exact):
        - the mode per result type: von Mises/Max Principal/Max Shear -> max,
          Min Principal/margins -> min, signed results -> abs, ids -> None
        - von Mises: priority = value; Normal XX: |value|;
          Min Principal: -value; NodeID: None
        - node labels on a centroidal result: None
        - the Mark menu label actor gets the 'label_priority' array
        """
        modes = {
            'von Mises Stress': 'max', 'Solid von Mises': 'max',
            'Max Principal': 'max', 'MaxPrincipal Strain': 'max',
            'Max Shear': 'max', 'Txyz Magnitude': 'max', 'Strain Energy': 'max',
            'Min Principal': 'min', 'MS_axial': 'min',
            'Abs Principal': 'abs', 'Normal XX': 'abs', 'Fx': 'abs', 'Tx': 'abs',
            'NodeID': None, 'ElementID': None, 'PropertyID': None,
        }
        for title, expected in modes.items():
            self.assertEqual(get_label_priority_mode(title), expected, msg=title)

        model_base = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar')
        gui = create_headless_gui(300, 200, default_settings=True)
        load_model(gui, model_base + '.bdf', model_base + '.op2')
        eids = gui.element_ids[:20]
        nids = gui.node_ids[:10]

        def _fringe(icase: int) -> np.ndarray:
            obj, (itime, res_name) = gui.result_cases[gui.case_keys[icase]]
            fringe = obj.get_fringe_vector_result(itime, res_name)[0]
            ieids = np.searchsorted(gui.element_ids, eids)
            return np.asarray(fringe, dtype='float64')[ieids]

        gui.cycle_results_explicit(0, explicit=True, show_msg=False)  # NodeID
        self.assertIsNone(get_label_priority(gui, nids, 'node'))

        cases = {
            'Solid Stress; von Mises': lambda values: values,
            'Solid Stress; Normal XX': np.abs,
            'Solid Stress; Min Principal': lambda values: -values,
        }
        for case_name, func in cases.items():
            icase = find_case(gui, case_name)
            gui.cycle_results_explicit(icase, explicit=True, show_msg=False)
            priority = get_label_priority(gui, eids, 'centroid')
            expected = func(_fringe(icase))
            inan = ~np.isfinite(expected)  # non-solids are masked
            assert np.array_equal(priority[~inan], expected[~inan]), case_name
            if inan.any():
                assert (priority[inan] < priority[~inan].min()).all(), case_name
            # node labels on a centroidal result
            self.assertIsNone(get_label_priority(gui, nids, 'node'))

        # the Mark menu path (still on Solid Stress Min Principal)
        actors = create_highlighted_actors(
            gui, gui.grid, all_elements=gui.element_ids, elements=eids,
            set_element_scalars=True, add_actors=False)
        label_actors = create_mark_actors(
            gui.rend, False, True, 0, len(eids), actors, label_size=12, gui=gui)
        hierarchy = label_actors[0].GetMapper().GetInputAlgorithm()
        self.assertEqual(hierarchy.GetPriorityArrayName(), 'label_priority')
        gui.rend.AddActor(label_actors[0])
        gui.Render()

    def test_label_hierarchy_many_points(self):
        """
        100k labels stay one actor and render in reasonable time

        Tests:
        - one actor holds all 100k labels (exact count)
        - first render (octree build + placement) < 10 s and a camera
          change re-render < 2 s; loose bounds for slow CI machines
          (~0.6 s / ~0.1 s on a laptop)
        """
        gui = create_headless_gui(400, 300, default_settings=True)
        npoints = 100_000
        rng = np.random.default_rng(0)
        xyz = rng.random((npoints, 3))
        ids = np.arange(1, npoints + 1, dtype='int64')
        ugrid = create_unstructured_point_grid(numpy_to_vtk_points(xyz), npoints)
        ugrid.GetPointData().SetScalars(numpy_to_vtk(ids))

        label_actor = create_label_hierarchy_actor(ugrid, label_size=10)
        assert np.array_equal(_label_values(label_actor), ids)
        gui.rend.AddActor(label_actor)
        gui.rend.ResetCamera()

        t0 = time.perf_counter()
        gui.Render()
        t1 = time.perf_counter()
        gui.rend.GetActiveCamera().Azimuth(30.)
        gui.Render()
        t2 = time.perf_counter()
        self.assertLess(t1 - t0, 10.)
        self.assertLess(t2 - t1, 2.)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
