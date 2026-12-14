"""tests pyNastran.op2.tools.result_transforms.ResultGeometry with the vectorized BDF"""
import os
import tempfile
import unittest

import numpy as np

from pyNastran.bdf.bdf import BDF
from pyNastran.op2.tools.result_transforms import (
    ResultGeometry, get_coord_axes, get_plate_material_axes, get_solid_material_axes)
from pyNastran.dev.bdf_vectorized3.bdf import read_bdf as read_bdf_vectorized


def _build_model() -> BDF:
    """
    A small model that exercises every ResultGeometry field:
     - CORD2C cid=1 (rid=0) and CORD2S cid=2 (rid=1, a rid chain)
     - CQUAD4/CTRIA3 with THETA, MCID=1, and blank THETA
     - CQUAD8 with blank midside nodes
     - PCOMP LAM=SYM and PCOMPG with nonzero ply angles
     - CHEXA with PSOLID CORDM=1, CTETRA10 with blank midsides (CORDM=0)
     - a CBAR (no material frame)
     - element ids given out of order
    """
    model = BDF(debug=None)
    model.add_cord2c(1, [1., 2., 3.], [1., 2., 4.], [2., 2.5, 3.])
    model.add_cord2s(2, [0.5, 10., 0.], [0.5, 10., 1.], [1.5, 10., 0.], rid=1)
    xyz = {
        1: [0., 0., 0.], 2: [1., 0., 0.], 3: [1., 1., 0.], 4: [0., 1., 0.],
        5: [2., 0., 0.], 6: [2., 1.2, 0.1],
        11: [0., 0., 1.], 12: [1., 0., 1.], 13: [1., 1., 1.], 14: [0., 1., 1.],
        21: [3., 0., 0.], 22: [4., 0., 0.], 23: [3., 1., 0.], 24: [3., 0., 1.],
        25: [3.5, 0., 0.],
        31: [5., 0., 0.], 32: [6., 0., 0.], 33: [6., 1., 0.], 34: [5., 1., 0.],
        35: [5.5, 0., 0.], 36: [6., 0.5, 0.],
    }
    for nid, xyzi in xyz.items():
        model.add_grid(nid, xyzi)

    model.add_mat1(1, 3.0e7, None, 0.3)
    model.add_mat8(2, 2.0e7, 1.0e6, 0.3, 5.e5)
    model.add_pshell(10, mid1=1, t=0.1, mid2=1)
    model.add_pcomp(11, [2, 2, 2], [0.1, 0.1, 0.2], thetas=[0., 45., 90.], lam='SYM')
    model.add_pcompg(12, [101, 205, 302], [2, 2, 2], [0.1, 0.2, 0.1],
                     thetas=[15., -30., 60.])
    model.add_psolid(20, 1, cordm=1)
    model.add_psolid(21, 1)
    model.add_pbarl(30, 1, 'ROD', [0.1])

    model.add_cquad4(103, 10, [1, 2, 3, 4], theta_mcid=30.)
    model.add_cquad4(101, 11, [1, 2, 3, 4], theta_mcid=1)
    model.add_ctria3(102, 12, [2, 5, 6], theta_mcid=-20.)
    model.add_ctria3(104, 10, [2, 5, 6])
    model.add_cquad8(105, 10, [31, 32, 33, 34, 35, 36, None, None], theta_mcid=10.)
    model.add_chexa(201, 20, [1, 2, 3, 4, 11, 12, 13, 14])
    model.add_ctetra(200, 21, [21, 22, 23, 24, 25, None, None, None, None, None])
    model.add_cbar(300, 30, [1, 2], [0., 0., 1.], None)
    model.cross_reference()
    return model


class TestVectorResultGeometry(unittest.TestCase):
    def test_result_geometry_vectorized(self) -> None:
        """
        ResultGeometry.from_bdf: vectorized BDF vs standard BDF.

        Tests (exact unless noted):
         - element ids (shells/solids/bars), corner nodes, all nodes
           (blank midside nodes are 0 in both)
         - element centroids (atol=1e-12)
         - element types ('' for missing elements)
         - THETA/MCID, CORDM, and property ids for shells/solids
         - PCOMP LAM=SYM mirrored ply angles and PCOMPG global ply ids
         - coords (incl. a rid chain): ids, types, and local axes at
           random points (atol=1e-12)
         - plate material axes and solid CORDM axes (atol=1e-12)
        """
        bdf_model = _build_model()
        with tempfile.TemporaryDirectory() as dirname:
            bdf_filename = os.path.join(dirname, 'tmp_result_geometry.bdf')
            bdf_model.write_bdf(bdf_filename)
            vmodel = read_bdf_vectorized(bdf_filename, debug=None)

        geometry = ResultGeometry.from_bdf(bdf_model)
        vgeometry = ResultGeometry.from_bdf(vmodel)

        assert np.array_equal(geometry.node_id, vgeometry.node_id)
        assert np.allclose(geometry.xyz_cid0, vgeometry.xyz_cid0, atol=1e-12)
        assert np.array_equal(geometry.element_id, vgeometry.element_id), (
            geometry.element_id, vgeometry.element_id)
        eids = geometry.element_id

        # nodes: the vectorized solids are padded to the max node count, so
        # compare the leading nodes and require the padding to be blank
        for eid in eids.tolist():
            i = geometry.element_index(np.array([eid]))[0]
            vi = vgeometry.element_index(np.array([eid]))[0]
            nids = geometry.element_node_id[
                geometry.element_node_offset[i]:geometry.element_node_offset[i + 1]]
            vnids = vgeometry.element_node_id[
                vgeometry.element_node_offset[vi]:vgeometry.element_node_offset[vi + 1]]
            n = len(nids)
            assert np.array_equal(nids, vnids[:n]), (eid, nids, vnids)
            assert np.all(vnids[n:] == 0), (eid, vnids)

        ncorner = np.full(len(eids), 2)
        assert np.array_equal(geometry.element_nodes(eids, ncorner),
                              vgeometry.element_nodes(eids, ncorner))
        assert np.allclose(geometry.element_centroid(eids),
                           vgeometry.element_centroid(eids), atol=1e-12)

        etypes = geometry.get_element_type(eids)
        assert np.array_equal(etypes, vgeometry.get_element_type(eids)), etypes
        # eids: 101-105 shells, 200/201 solids, 300 bar
        assert etypes.tolist() == ['CQUAD4', 'CTRIA3', 'CQUAD4', 'CTRIA3', 'CQUAD8',
                                   'CTETRA', 'CHEXA', 'CBAR'], etypes
        # missing elements are ''
        assert vgeometry.get_element_type(np.array([999, 101])).tolist() == ['', 'CQUAD4']

        for name in ['element_cordm', 'element_mcid', 'element_pid']:
            assert np.array_equal(getattr(geometry, name), getattr(vgeometry, name)), name
        assert np.allclose(geometry.element_theta, vgeometry.element_theta, atol=0.)
        assert geometry.property_ply_theta == vgeometry.property_ply_theta, (
            geometry.property_ply_theta, vgeometry.property_ply_theta)
        assert geometry.property_ply_theta[11] == {
            1: 0., 2: 45., 3: 90., 4: 90., 5: 45., 6: 0.}

        # coords
        assert geometry.coord_ids == vgeometry.coord_ids == [0, 1, 2]
        rng = np.random.default_rng(42)
        xyz = rng.uniform(-5., 5., size=(20, 3))
        for cid in geometry.coord_ids:
            coord = geometry.coords[cid]
            vcoord = vgeometry.coords[cid]
            assert coord.type[-1] == vcoord.type[-1], (cid, coord.type, vcoord.type)
            assert np.allclose(get_coord_axes(coord, xyz),
                               get_coord_axes(vcoord, xyz), atol=1e-12), cid

        # material frames
        shell_eids = np.array([101, 102, 103, 104, 105])
        shell_ncorner = np.array([4, 3, 4, 3, 4])
        axes, centroid = get_plate_material_axes(geometry, shell_eids, shell_ncorner)
        vaxes, vcentroid = get_plate_material_axes(vgeometry, shell_eids, shell_ncorner)
        assert np.allclose(axes, vaxes, atol=1e-12)
        assert np.allclose(centroid, vcentroid, atol=1e-12)

        solid_eids = np.array([200, 201])
        row_xyz = geometry.element_centroid(solid_eids)
        axes, is_valid = get_solid_material_axes(geometry, solid_eids, row_xyz)
        vaxes, vis_valid = get_solid_material_axes(vgeometry, solid_eids, row_xyz)
        assert np.array_equal(is_valid, vis_valid)
        assert np.allclose(axes, vaxes, atol=1e-12)
        # CORDM=1 is the cylindrical frame, not basic
        assert not np.allclose(axes[1], np.eye(3))


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
