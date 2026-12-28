"""
tests the vector glyphs (arrow/double_arrow/line) and the
``gui.vector_glyph_providers`` Vector checkbox hook
"""
import os
import unittest
from typing import Any, Optional

import numpy as np

import pyNastran
from pyNastran.gui.gui_objects.vector_glyphs import (
    VectorGlyphs, get_vector_glyph_provider)
from pyNastran.gui.headless import create_headless_gui
from pyNastran.gui.utils.vtk.vtk_vector import build_vector_glyph_actor, make_glyph_source

PKG_PATH = pyNastran.__path__[0]
PLATE_PATH = os.path.join(PKG_PATH, '..', 'models', 'plate')


class CentroidXProvider:
    """draws a +x double arrow at every cell center of one result case"""
    def __init__(self, icase_obj: Any, xyz: np.ndarray):
        self.icase_obj = icase_obj
        self.xyz = xyz

    def has_vector_glyphs(self, obj: Any, i: int, res_name: Any) -> bool:
        return obj is self.icase_obj

    def get_vector_glyphs(self, obj: Any, i: int, res_name: Any,
                          length: float) -> Optional[VectorGlyphs]:
        vectors = np.zeros(self.xyz.shape)
        vectors[:, 0] = length
        return VectorGlyphs(self.xyz, vectors, style='double_arrow')


class TestVectorGlyphs(unittest.TestCase):
    def test_glyph_sources_and_actor(self) -> None:
        """
        Tests make_glyph_source and build_vector_glyph_actor (exact bounds,
        float32 tolerance 1e-6)

        - unit sources along +x: arrow x=[0, 1]; double_arrow and line
          x=[-0.5, 0.5]; double_arrow = 2 arrows (2x the points)
        - VectorGlyphs.finite drops NaN and zero-length vectors
        - a double arrow of length 2 along +y centered at (1, 2, 3) spans
          y=[1, 3]; a lookup table without values is ignored
        - bad style / shapes raise
        """
        arrow = make_glyph_source('arrow')
        double = make_glyph_source('double_arrow')
        line = make_glyph_source('line')
        assert np.allclose(arrow.GetBounds()[:2], (0., 1.))
        assert np.allclose(double.GetBounds()[:2], (-0.5, 0.5))
        assert np.allclose(line.GetBounds()[:2], (-0.5, 0.5))
        assert double.GetNumberOfPoints() == 2 * arrow.GetNumberOfPoints()
        with self.assertRaises(ValueError):
            make_glyph_source('cone')

        xyz = np.array([[1., 2., 3.], [0., 0., 0.], [5., 5., 5.]])
        vectors = np.array([[0., 2., 0.], [0., 0., 0.], [np.nan, 0., 0.]])
        glyphs = VectorGlyphs(xyz, vectors, values=np.array([1., 2., 3.]), style='double_arrow')
        assert len(glyphs.finite().xyz) == 1

        actor = build_vector_glyph_actor(glyphs)
        mapper = actor.GetMapper()
        mapper.Update()
        assert mapper.GetInput().GetNumberOfPoints() == double.GetNumberOfPoints()
        xmin, xmax, ymin, ymax, zmin, zmax = actor.GetBounds()
        assert np.allclose((ymin, ymax), (1., 3.), atol=1e-6), (ymin, ymax)
        assert xmin < 1. < xmax and zmin < 3. < zmax

        assert build_vector_glyph_actor(VectorGlyphs(xyz[1:], vectors[1:])) is None
        with self.assertRaises(AssertionError):
            VectorGlyphs(xyz, vectors, style='cone')
        with self.assertRaises(AssertionError):
            VectorGlyphs(xyz, vectors[:2])

    def test_vector_glyph_provider_gui(self) -> None:
        """
        Tests gui.vector_glyph_providers on the plate model (exact)

        - get_vector_glyph_provider: the first supporting provider
        - get_output_checks enables (unchecked) the Vector checkbox only
          for the supported case; has_output_checks is unchanged
        - checking Vector draws the provider glyphs (25 CQUAD4 centers);
          changing cases removes them
        """
        gui = create_headless_gui(400, 300, default_settings=True)
        gui.on_load_geometry(os.path.join(PLATE_PATH, 'plate.bdf'), geometry_format='nastran')
        gui.on_load_results(os.path.join(PLATE_PATH, 'plate.op2'))

        icase, icase_other = 0, 1
        obj, (i, res_name) = gui.result_cases[icase]
        obj_other, (i_other, res_name_other) = gui.result_cases[icase_other]
        assert obj is not obj_other
        assert obj.has_output_checks(i, res_name)[4] is False

        xyz = np.zeros((gui.nelements, 3))
        xyz[:, 0] = np.arange(gui.nelements)
        provider = CentroidXProvider(obj, xyz)
        assert get_vector_glyph_provider([provider], obj, i, res_name) is provider
        assert get_vector_glyph_provider([provider], obj_other, i, res_name) is None
        gui.vector_glyph_providers.append(provider)

        checks = gui.get_output_checks(obj, i, res_name)
        assert checks[4:] == (True, False), checks
        assert gui.get_output_checks(obj_other, i_other, res_name_other) == \
            obj_other.has_output_checks(i_other, res_name_other)

        gui._set_case(None, icase, skip_click_check=True)
        assert gui.vector_glyph_actor is None  # Vector is off by default
        gui._set_case(None, icase, skip_click_check=True,
                      sidebar_kwargs={'is_checked_fringe': True, 'is_checked_vector': True})
        actor = gui.vector_glyph_actor
        assert actor is not None
        mapper = actor.GetMapper()
        mapper.Update()
        npoint_source = make_glyph_source('double_arrow').GetNumberOfPoints()
        assert mapper.GetInput().GetNumberOfPoints() == gui.nelements * npoint_source
        gui._set_case(None, icase_other, skip_click_check=True)
        assert gui.vector_glyph_actor is None


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
