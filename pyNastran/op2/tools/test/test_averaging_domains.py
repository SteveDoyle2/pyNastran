"""
Tests for Patran-style nodal averaging domains (All, By Property, By Material,
By Element Type, None) on ResultGeometry, Plate/Solid/Composite stress/strain,
and Element Strain Energy (ElementScalarData / ElementEnergyData).
"""
from __future__ import annotations
import unittest
import numpy as np

from pyNastran.bdf.bdf import BDF
from pyNastran.op2.tables.oes_stressStrain.real.oes_plates import RealPlateStressArray
from pyNastran.op2.tables.oes_stressStrain.real.oes_solids import RealSolidStressArray
from pyNastran.op2.tables.oes_stressStrain.real.oes_composite_plates import (
    RealCompositePlateStressArray)
from pyNastran.op2.tools.result_transforms import (
    ResultGeometry,
    AVERAGING_DOMAIN_ALL,
    AVERAGING_DOMAIN_PROPERTY,
    AVERAGING_DOMAIN_MATERIAL,
    AVERAGING_DOMAIN_ELEMENT_TYPE,
    AVERAGING_DOMAIN_NONE,
    normalize_averaging_domain,
)
from pyNastran.op2.tools.results.nodal_averaging import (
    combine_at_node_domains,
    PlateStressStrainData,
    SolidStressStrainData,
    CompositeStressStrainData,
    ElementScalarData,
    ElementEnergyData,
)


def _make_three_quad_bdf() -> BDF:
    """
    3 CQUAD4 elements in a row along X:
      E1 (PID=10, MID=1): nodes [1, 2, 6, 5]
      E2 (PID=20, MID=1): nodes [2, 3, 7, 6]  (same MID as E1, different PID)
      E3 (PID=30, MID=2): nodes [3, 4, 8, 7]  (different PID and different MID)
    Shared boundary nodes:
      (2, 6) between E1 and E2 (PID boundary, NOT MID boundary)
      (3, 7) between E2 and E3 (both PID and MID boundary)
    """
    model = BDF(debug=False)
    for nid, (x, y) in enumerate([
        (0.0, 0.0), (1.0, 0.0), (2.0, 0.0), (3.0, 0.0),
        (0.0, 1.0), (1.0, 1.0), (2.0, 1.0), (3.0, 1.0),
    ], start=1):
        model.add_grid(nid, [x, y, 0.0])
    model.add_mat1(1, 1.0e7, None, 0.3)
    model.add_mat1(2, 3.0e7, None, 0.3)
    model.add_pshell(10, mid1=1, t=0.1)
    model.add_pshell(20, mid1=1, t=0.2)
    model.add_pshell(30, mid1=2, t=0.2)
    model.add_cquad4(1, 10, [1, 2, 6, 5])
    model.add_cquad4(2, 20, [2, 3, 7, 6])
    model.add_cquad4(3, 30, [3, 4, 8, 7])
    model.cross_reference()
    return model


def _make_plate_stress_case(values_by_eid: dict[int, float]) -> RealPlateStressArray:
    """Builds a synthetic centroidal RealPlateStressArray for CQUAD4 elements."""
    eids = sorted(values_by_eid)
    nrows = len(eids) * 2  # bottom + top per element
    data_code = {
        'table_name': 'OES1X',
        'analysis_code': 1,
        'table_code': 5,
        'device_code': 1,
        'sort_code': 0,
        'format_code': 1,
        's_code': 0,  # stress, fiber distance, von Mises
        'stress_bits': [0, 0, 0, 0, 1],
        'num_wide': 17,
        'element_type': 33,  # CQUAD4
        'element_name': 'CQUAD4',
        'data_names': ['lsdvmn'],
        'name': 'lsdvmn',
        'subtitle': '',
        'label': '',
        'isubcase': 1,
        'nonlinear_factor': None,
        'sort_bits': [0, 0, 0],
        'sort_method': 1,
        'tCode': 5,
    }
    case = RealPlateStressArray(data_code, is_sort1=True, isubcase=1, dt=None)
    case.ntimes = 1
    case.nelements = len(eids)
    case.ntotal = nrows
    case._times = np.array([0.0])
    elem_node = np.zeros((nrows, 2), dtype='int32')
    data = np.zeros((1, nrows, 8), dtype='float32')
    for i, eid in enumerate(eids):
        v = values_by_eid[eid]
        elem_node[2 * i, :] = [eid, 0]
        elem_node[2 * i + 1, :] = [eid, 0]
        # [fiber_distance, oxx, oyy, txy, angle, omax, omin, ovm]
        data[0, 2 * i, :] = [-0.05, v, 0.0, 0.0, 0.0, v, 0.0, v]
        data[0, 2 * i + 1, :] = [0.05, v, 0.0, 0.0, 0.0, v, 0.0, v]
    case.element_node = elem_node
    case.data = data
    return case


def _make_solid_stress_case() -> tuple[BDF, RealSolidStressArray]:
    """Two CHEXA elements sharing face nodes [2, 3, 7, 6], different PIDs & MIDs."""
    model = BDF(debug=False)
    coords = [
        (0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0),
        (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1),
        (2, 0, 0), (2, 1, 0), (2, 0, 1), (2, 1, 1),
    ]
    for nid, xyz in enumerate(coords, start=1):
        model.add_grid(nid, list(xyz))
    model.add_mat1(1, 1.0e7, None, 0.3)
    model.add_mat1(2, 2.0e7, None, 0.3)
    model.add_psolid(10, 1)
    model.add_psolid(20, 2)
    n1 = [1, 2, 3, 4, 5, 6, 7, 8]
    n2 = [2, 9, 10, 3, 6, 11, 12, 7]
    model.add_chexa(1, 10, n1)
    model.add_chexa(2, 20, n2)
    model.cross_reference()

    data_code = {
        'table_name': 'OES1X',
        'analysis_code': 1,
        'table_code': 5,
        'device_code': 1,
        'sort_code': 0,
        'format_code': 1,
        's_code': 0,
        'stress_bits': [0, 0, 0, 0, 1],
        'num_wide': 21,
        'element_type': 67,  # CHEXA
        'element_name': 'CHEXA',
        'data_names': ['lsdvmn'],
        'name': 'lsdvmn',
        'subtitle': '',
        'label': '',
        'isubcase': 1,
        'nonlinear_factor': None,
        'sort_bits': [0, 0, 0],
        'sort_method': 1,
        'tCode': 5,
    }
    case = RealSolidStressArray(data_code, is_sort1=True, isubcase=1, dt=None)
    case.ntimes = 1
    case.nelements = 2
    case.ntotal = 18  # 2 * (1 centroid + 8 corners)
    case._times = np.array([0.0])
    elem_node = np.zeros((18, 2), dtype='int32')
    elem_cid = np.zeros((2, 2), dtype='int32')
    elem_cid[:, 0] = [1, 2]
    data = np.zeros((1, 18, 10), dtype='float32')
    for idx, (eid, nodes, val) in enumerate([(1, n1, 100.0), (2, n2, 300.0)]):
        r0 = idx * 9
        elem_node[r0, :] = [eid, 0]
        data[0, r0, :] = [val, 0, 0, 0, 0, 0, val, 0, 0, val]
        for j, nid in enumerate(nodes):
            elem_node[r0 + 1 + j, :] = [eid, nid]
            data[0, r0 + 1 + j, :] = [val, 0, 0, 0, 0, 0, val, 0, 0, val]
    case.element_node = elem_node
    case.element_cid = elem_cid
    case.data = data
    return model, case


def _make_composite_stress_case(values_by_eid: dict[int, float]) -> RealCompositePlateStressArray:
    eids = sorted(values_by_eid)
    data_code = {
        'table_name': 'OES1C',
        'analysis_code': 1,
        'table_code': 5,
        'device_code': 1,
        'sort_code': 0,
        'format_code': 1,
        's_code': 0,
        'stress_bits': [0, 0, 0, 0, 1],
        'num_wide': 11,
        'element_type': 95,  # CQUAD4 composite
        'element_name': 'CQUAD4',
        'data_names': ['lsdvmn'],
        'name': 'lsdvmn',
        'subtitle': '',
        'label': '',
        'isubcase': 1,
        'nonlinear_factor': None,
        'sort_bits': [0, 0, 0],
        'sort_method': 1,
        'tCode': 5,
    }
    case = RealCompositePlateStressArray(data_code, is_sort1=True, isubcase=1, dt=None)
    case.ntimes = 1
    case.nelements = len(eids)
    case.ntotal = len(eids)
    case._times = np.array([0.0])
    elem_layer = np.zeros((len(eids), 2), dtype='int32')
    data = np.zeros((1, len(eids), 9), dtype='float32')
    for i, eid in enumerate(eids):
        v = values_by_eid[eid]
        elem_layer[i, :] = [eid, 1]
        data[0, i, :] = [v, 0, 0, 0, 0, 0, v, 0, v]
    case.element_layer = elem_layer
    case.data = data
    return case


class TestAveragingDomains(unittest.TestCase):
    def test_normalize_domain(self):
        self.assertEqual(normalize_averaging_domain('all'), AVERAGING_DOMAIN_ALL)
        self.assertEqual(normalize_averaging_domain('All Entities'), AVERAGING_DOMAIN_ALL)
        self.assertEqual(normalize_averaging_domain('property'), AVERAGING_DOMAIN_PROPERTY)
        self.assertEqual(normalize_averaging_domain('By Material'), AVERAGING_DOMAIN_MATERIAL)
        self.assertEqual(normalize_averaging_domain('etype'), AVERAGING_DOMAIN_ELEMENT_TYPE)
        self.assertEqual(normalize_averaging_domain('unaveraged'), AVERAGING_DOMAIN_NONE)
        with self.assertRaises(ValueError):
            normalize_averaging_domain('bogus')

    def test_result_geometry_mid_and_domains(self):
        model = _make_three_quad_bdf()
        geom = ResultGeometry.from_bdf(model)
        eids = np.array([1, 2, 3])
        np.testing.assert_array_equal(geom.get_element_domain_id(eids, 'All'), [0, 0, 0])
        np.testing.assert_array_equal(geom.get_element_domain_id(eids, 'By Property'), [10, 20, 30])
        np.testing.assert_array_equal(geom.get_element_domain_id(eids, 'By Material'), [1, 1, 2])
        np.testing.assert_array_equal(geom.get_element_domain_id(eids, 'None'), [1, 2, 3])
        # all three are CQUAD4 -> same element type index
        etypes = geom.get_element_domain_id(eids, 'By Element Type')
        self.assertEqual(len(np.unique(etypes)), 1)

    def test_combine_at_node_domains(self):
        nids = np.array([2, 2, 2, 3, 3])
        dids = np.array([10, 10, 20, 10, 20])
        vals = np.array([10.0, 20.0, 100.0, 30.0, 90.0])
        unids, udids, out = combine_at_node_domains(nids, dids, vals, 'Mean')
        np.testing.assert_array_equal(unids, [2, 2, 3, 3])
        np.testing.assert_array_equal(udids, [10, 20, 10, 20])
        np.testing.assert_allclose(out, [15.0, 100.0, 30.0, 90.0])

    def test_plate_averaging_domains(self):
        model = _make_three_quad_bdf()
        geom = ResultGeometry.from_bdf(model)
        case = _make_plate_stress_case({1: 100.0, 2: 200.0, 3: 500.0})
        plates = PlateStressStrainData([case], geometry=geom)

        # All: node 2 = mean(100, 200) = 150, node 3 = mean(200, 500) = 350
        nids, vals = plates.get_result('xx', location='node', nodal_combine='Mean',
                                       averaging_domain='All')
        vmap = dict(zip(nids.tolist(), vals.tolist()))
        self.assertAlmostEqual(vmap[2], 150.0)
        self.assertAlmostEqual(vmap[3], 350.0)

        # By Material: E1 & E2 share MID=1 -> node 2 still averaged (150);
        # E2 (MID=1) & E3 (MID=2) -> node 3 split into (3, 1)=200 and (3, 2)=500!
        nd_mat, vals_mat = plates.get_result('xx', location='node', nodal_combine='Mean',
                                             averaging_domain='By Material')
        mmap = {(int(n), int(d)): float(v) for (n, d), v in zip(nd_mat, vals_mat)}
        self.assertAlmostEqual(mmap[(2, 1)], 150.0)
        self.assertAlmostEqual(mmap[(3, 1)], 200.0)
        self.assertAlmostEqual(mmap[(3, 2)], 500.0)

        # By Property: node 2 split into (2, 10)=100 and (2, 20)=200;
        # node 3 split into (3, 20)=200 and (3, 30)=500!
        nd_pid, vals_pid = plates.get_result('xx', location='node', nodal_combine='Mean',
                                             averaging_domain='By Property')
        pmap = {(int(n), int(d)): float(v) for (n, d), v in zip(nd_pid, vals_pid)}
        self.assertAlmostEqual(pmap[(2, 10)], 100.0)
        self.assertAlmostEqual(pmap[(2, 20)], 200.0)
        self.assertAlmostEqual(pmap[(3, 20)], 200.0)
        self.assertAlmostEqual(pmap[(3, 30)], 500.0)

        # None: unaveraged per element
        nd_none, vals_none = plates.get_result('xx', location='node', nodal_combine='Mean',
                                               averaging_domain='None')
        self.assertEqual(len(vals_none), 12)  # 3 quads * 4 corners

    def test_solid_averaging_domains(self):
        model, case = _make_solid_stress_case()
        geom = ResultGeometry.from_bdf(model)
        solids = SolidStressStrainData([case], geometry=geom)

        # All: shared face node 2 = mean(100, 300) = 200
        nids, vals = solids.get_result('xx', location='node', nodal_combine='Mean',
                                       averaging_domain='All')
        vmap = dict(zip(nids.tolist(), vals.tolist()))
        self.assertAlmostEqual(vmap[2], 200.0)

        # By Property: shared node 2 -> (2, 10)=100 and (2, 20)=300
        nd_pid, vals_pid = solids.get_result('xx', location='node', nodal_combine='Mean',
                                             averaging_domain='By Property')
        pmap = {(int(n), int(d)): float(v) for (n, d), v in zip(nd_pid, vals_pid)}
        self.assertAlmostEqual(pmap[(2, 10)], 100.0)
        self.assertAlmostEqual(pmap[(2, 20)], 300.0)

    def test_composite_averaging_domains(self):
        model = _make_three_quad_bdf()
        geom = ResultGeometry.from_bdf(model)
        case = _make_composite_stress_case({1: 50.0, 2: 150.0, 3: 450.0})
        comp = CompositeStressStrainData([case], geometry=geom)

        nd_mat, vals_mat = comp.get_result('11', location='node', nodal_combine='Mean',
                                           averaging_domain='By Material')
        mmap = {(int(n), int(d)): float(v) for (n, d), v in zip(nd_mat, vals_mat)}
        self.assertAlmostEqual(mmap[(2, 1)], 100.0)
        self.assertAlmostEqual(mmap[(3, 1)], 150.0)
        self.assertAlmostEqual(mmap[(3, 2)], 450.0)

    def test_element_energy_data(self):
        model = _make_three_quad_bdf()
        geom = ResultGeometry.from_bdf(model)
        eids = np.array([1, 2, 3])
        # [energy, percent, density]
        cdata = np.zeros((1, 3, 3), dtype='float64')
        cdata[0, :, 0] = [10.0, 30.0, 90.0]
        cdata[0, :, 1] = [10.0 / 130.0, 30.0 / 130.0, 90.0 / 130.0]
        cdata[0, :, 2] = [1.0, 3.0, 9.0]
        ese = ElementEnergyData(eids, cdata, geometry=geom)

        # Centroid
        ceids, cvals = ese.get_result('energy')
        np.testing.assert_allclose(cvals, [10.0, 30.0, 90.0])

        # Nodal All: node 2 = mean(10, 30) = 20, node 3 = mean(30, 90) = 60
        nids, nvals = ese.get_result('energy', location='node', nodal_combine='Mean')
        nmap = dict(zip(nids.tolist(), nvals.tolist()))
        self.assertAlmostEqual(nmap[2], 20.0)
        self.assertAlmostEqual(nmap[3], 60.0)

        # Nodal By Material: node 2 averaged (20), node 3 split into 30 and 90
        nd_mat, mvals = ese.get_result('energy', location='node', nodal_combine='Mean',
                                       averaging_domain='By Material')
        mmap = {(int(n), int(d)): float(v) for (n, d), v in zip(nd_mat, mvals)}
        self.assertAlmostEqual(mmap[(2, 1)], 20.0)
        self.assertAlmostEqual(mmap[(3, 1)], 30.0)
        self.assertAlmostEqual(mmap[(3, 2)], 90.0)

        # Nodal By Property on density
        nd_pid, pvals = ese.get_result('density', location='node', nodal_combine='Mean',
                                       averaging_domain='By Property')
        pmap = {(int(n), int(d)): float(v) for (n, d), v in zip(nd_pid, pvals)}
        self.assertAlmostEqual(pmap[(2, 10)], 1.0)
        self.assertAlmostEqual(pmap[(2, 20)], 3.0)
        self.assertAlmostEqual(pmap[(3, 20)], 3.0)
        self.assertAlmostEqual(pmap[(3, 30)], 9.0)


if __name__ == '__main__':
    unittest.main()
