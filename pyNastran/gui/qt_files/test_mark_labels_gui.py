"""tests merging many mark/probe labels into one decluttered label actor"""
from __future__ import annotations
import unittest

import numpy as np
from vtkmodules.vtkRenderingCore import vtkBillboardTextActor3D

from pyNastran.gui.headless import create_headless_gui, load_model
from pyNastran.gui.menus.highlight.test_highlight_labels_gui import _plate_model
from pyNastran.gui.qt_files import mark_actions as mark_actions_module
from pyNastran.gui.qt_files.mark_actions import MergedLabelActor


def _merged_labels(actor: MergedLabelActor) -> list[str]:
    """gets the labels that the mapper draws"""
    if actor.batched_mapper is not None:
        points = actor.batched_mapper.GetInput()
        labels = points.GetPointData().GetAbstractArray('labels')
    else:
        actor.hierarchy.Update()
        labels = actor.hierarchy.GetOutput().GetLabels()
    return [labels.GetValue(i) for i in range(labels.GetNumberOfValues())]


class TestMarkLabels(unittest.TestCase):
    def test_mark_labels_merge_over_cap(self):
        """
        mark_elements/mark_nodes/add_labels merge into one MergedLabelActor
        when a case has more than max_individual_labels individual labels

        Runs the batched mapper (VTK >= 9.7) first, then the label hierarchy
        fallback (forced by hiding the batched mapper).

        Tests (exact):
        - the merged actor uses the batched mapper when available, else the
          hierarchy
        - <= cap: individual vtkBillboardTextActor3D
        - > cap: one MergedLabelActor holding every label, in order
          (old merged, old individual, new); the old actors leave the renderer
        - after a merge, new labels are individual until the cap is passed again
        - a single bulk call over the cap goes straight to one merged actor
        - label positions are the element centroids / node xyz (atol=1e-6)
        - annotation size/color settings, hide/show, and clear work on the
          merged actor; renders offscreen without errors
        """
        batched = mark_actions_module.vtkOpenGLBatchedLabeledDataMapper
        use_batcheds = [True, False] if batched is not None else [False]
        for use_batched in use_batcheds:
            mark_actions_module.vtkOpenGLBatchedLabeledDataMapper = (
                batched if use_batched else None)
            try:
                self._check_merge_over_cap(use_batched)
            finally:
                mark_actions_module.vtkOpenGLBatchedLabeledDataMapper = batched

    def _check_merge_over_cap(self, use_batched: bool) -> None:
        """see test_mark_labels_merge_over_cap"""
        gui = create_headless_gui(400, 300, default_settings=True)
        load_model(gui, _plate_model(10, 10))
        mark_actions = gui.mark_actions
        mark_actions.max_individual_labels = 5
        icase = gui.icase
        slot = gui.label_actors[icase]
        eids = gui.element_ids

        # under the cap
        gui.mark_elements(eids[:5])
        self.assertEqual(len(slot), 5)
        assert all(isinstance(actor, vtkBillboardTextActor3D) for actor in slot)
        old_actors = list(slot)

        # over the cap -> one merged actor
        gui.mark_elements(eids[5:7])
        self.assertEqual(len(slot), 1)
        merged = slot[0]
        assert isinstance(merged, MergedLabelActor), type(merged)
        self.assertEqual(merged.batched_mapper is not None, use_batched)
        self.assertEqual(merged.hierarchy is None, use_batched)
        self.assertEqual(_merged_labels(merged), [str(eid) for eid in eids[:7]])
        for actor in old_actors:
            assert not gui.rend.HasViewProp(actor)
        assert gui.rend.HasViewProp(merged)
        centroids = np.array([gui.cell_centroid(i) for i in range(7)])
        assert np.allclose(merged.xyz, centroids, atol=1e-6)

        # individual again until the cap is passed again
        mark_actions.add_labels(slot, ['a', 'b'], np.zeros((2, 3)))
        self.assertEqual(len(slot), 3)
        mark_actions.add_labels(slot, ['c', 'd', 'e', 'f'], np.ones((4, 3)))
        self.assertEqual(len(slot), 1)
        merged2 = slot[0]
        assert isinstance(merged2, MergedLabelActor)
        expected = [str(eid) for eid in eids[:7]] + ['a', 'b', 'c', 'd', 'e', 'f']
        self.assertEqual(_merged_labels(merged2), expected)
        assert not gui.rend.HasViewProp(merged)

        # settings, visibility, render
        gui.settings.set_annotation_size(20)
        self.assertEqual(merged2.GetTextProperty().GetFontSize(), 20)
        gui.settings.set_annotation_color((0., 1., 0.))
        assert np.allclose(merged2.GetTextProperty().GetColor(), (0., 1., 0.))
        gui.hide_labels(show_msg=False)
        self.assertEqual(merged2.GetVisibility(), 0)
        gui.show_labels(show_msg=False)
        self.assertEqual(merged2.GetVisibility(), 1)
        gui.Render()
        gui.clear_labels()
        self.assertEqual(len(gui.label_actors[icase]), 0)
        assert not gui.rend.HasViewProp(merged2)

        # one bulk call over the cap: no individual actors are made
        nids = gui.node_ids[:20]
        gui.mark_nodes(nids, icase, 'n')
        slot = gui.label_actors[icase]
        self.assertEqual(len(slot), 1)
        assert isinstance(slot[0], MergedLabelActor)
        self.assertEqual(_merged_labels(slot[0]), ['n'] * 20)
        assert np.allclose(slot[0].xyz, gui.xyz_cid0[:20], atol=1e-6)
        gui.Render()


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
