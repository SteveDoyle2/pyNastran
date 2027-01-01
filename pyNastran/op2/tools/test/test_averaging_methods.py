"""
Tests for Derive/Average vs Average/Derive nodal averaging methods on
Plate, Solid, and Composite stress/strain results, plus pure OP2 vs *Gui separation.
"""
from __future__ import annotations
import unittest
import numpy as np

from pyNastran.bdf.bdf import BDF
from pyNastran.op2.tables.oes_stressStrain.real.oes_plates import (
    RealPlateStressArray, RealPlateStrainArray)
from pyNastran.op2.tables.oes_stressStrain.real.oes_solids import (
    RealSolidStressArray, RealSolidStrainArray)
from pyNastran.op2.tables.oes_stressStrain.real.oes_composite_plates import (
    RealCompositePlateStressArray, RealCompositePlateStrainArray)
from pyNastran.op2.stress_reduction import (
    von_mises_2d, von_mises_3d, max_shear, principal_2d, principal_components_3d)
from pyNastran.op2.tools.result_transforms import (
    ResultGeometry,
    AVERAGING_METHOD_DERIVE_AVERAGE,
    AVERAGING_METHOD_AVERAGE_DERIVE,
    AVERAGING_METHODS,
    normalize_averaging_method,
)
from pyNastran.op2.tools.results.nodal_averaging import (
    PlateStressStrainData,
    SolidStressStrainData,
    CompositeStressStrainData,
)
from pyNastran.op2.tools.results.plate_stress_results import (
    PlateStrainStressResults as Op2PlateResults, plate_cases_to_iresult)
from pyNastran.op2.tools.results.solid_stress_results import (
    SolidStrainStressResults as Op2SolidResults, solid_cases_to_iresult)
from pyNastran.op2.tools.results.composite_stress_results import (
    CompositeStrainStressResults as Op2CompositeResults)
from pyNastran.converters.nastran.gui.result_objects.plate_stress_results import (
    PlateStrainStressResultsGui)
from pyNastran.converters.nastran.gui.result_objects.solid_stress_results import (
    SolidStrainStressResultsGui)
from pyNastran.converters.nastran.gui.result_objects.composite_stress_results import (
    CompositeStrainStressResultsGui)


def _make_two_quad_bdf() -> BDF:
    """
    2 CQUAD4 elements sharing nodes [2, 5]:
      E1 (PID=10): nodes [1, 2, 5, 4]
      E2 (PID=20): nodes [2, 3, 6, 5]
    """
    model = BDF(debug=False)
    for nid, (x, y) in enumerate([
        (0.0, 0.0), (1.0, 0.0), (2.0, 0.0),
        (0.0, 1.0), (1.0, 1.0), (2.0, 1.0),
    ], start=1):
        model.add_grid(nid, [x, y, 0.0])
    model.add_mat1(1, 1.0e7, None, 0.3)
    model.add_pshell(10, mid1=1, t=0.1)
    model.add_pshell(20, mid1=1, t=0.2)
    model.add_cquad4(1, 10, [1, 2, 5, 4])
    model.add_cquad4(2, 20, [2, 3, 6, 5])
    model.cross_reference()
    return model


def _make_plate_case(tensors_by_eid: dict[int, tuple[float, float, float]],
                     is_stress: bool=True):
    """Builds a synthetic centroidal RealPlateStressArray or RealPlateStrainArray."""
    eids = sorted(tensors_by_eid)
    nrows = len(eids) * 2
    s_code = 0 if is_stress else 1  # fiber distance, von Mises
    data_code = {
        'table_name': 'OES1X' if is_stress else 'OSTR1X',
        'analysis_code': 1,
        'table_code': 5 if is_stress else 7,
        'device_code': 1,
        'sort_code': 0,
        'format_code': 1,
        's_code': s_code,
        'stress_bits': [0, 0, 0, 0, 1] if is_stress else [0, 1, 1, 1, 1],
        'num_wide': 17,
        'element_type': 33,
        'element_name': 'CQUAD4',
        'data_names': ['lsdvmn'],
        'name': 'lsdvmn',
        'subtitle': '',
        'label': '',
        'isubcase': 1,
        'nonlinear_factor': None,
        'sort_bits': [0, 0, 0],
        'sort_method': 1,
        'tCode': 5 if is_stress else 7,
    }
    cls = RealPlateStressArray if is_stress else RealPlateStrainArray
    case = cls(data_code, is_sort1=True, isubcase=1, dt=None)
    case.ntimes = 1
    case.nelements = len(eids)
    case.ntotal = nrows
    case._times = np.array([0.0])
    elem_node = np.zeros((nrows, 2), dtype='int32')
    data = np.zeros((1, nrows, 8), dtype='float32')
    for i, eid in enumerate(eids):
        xx, yy, xy = tensors_by_eid[eid]
        omax, omin = principal_2d(np.array([xx]), np.array([yy]), np.array([xy]), is_stress)
        ovm = von_mises_2d(np.array([xx]), np.array([yy]), np.array([xy]), is_stress)
        shear2 = 2.0 * xy if is_stress else xy
        angle = np.degrees(0.5 * np.arctan2(shear2, xx - yy))
        for ilayer, z in enumerate((-0.05, 0.05)):
            elem_node[2 * i + ilayer, :] = [eid, 0]
            data[0, 2 * i + ilayer, :] = [z, xx, yy, xy, angle, omax[0], omin[0], ovm[0]]
    case.element_node = elem_node
    case.data = data
    return case


def _make_two_hexa_case(tensors_by_eid: dict[int, tuple[float, ...]],
                        is_stress: bool=True):
    """Two CHEXA elements sharing face nodes [2, 3, 7, 6]."""
    model = BDF(debug=False)
    coords = [
        (0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0),
        (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1),
        (2, 0, 0), (2, 1, 0), (2, 0, 1), (2, 1, 1),
    ]
    for nid, xyz in enumerate(coords, start=1):
        model.add_grid(nid, list(xyz))
    model.add_mat1(1, 1.0e7, None, 0.3)
    model.add_psolid(10, 1)
    model.add_psolid(20, 1)
    e1_nodes = [1, 2, 3, 4, 5, 6, 7, 8]
    e2_nodes = [2, 9, 10, 3, 6, 11, 12, 7]
    model.add_chexa(1, 10, e1_nodes)
    model.add_chexa(2, 20, e2_nodes)
    model.cross_reference()

    data_code = {
        'table_name': 'OES1X' if is_stress else 'OSTR1X',
        'analysis_code': 1,
        'table_code': 5 if is_stress else 7,
        'device_code': 1,
        'sort_code': 0,
        'format_code': 1,
        's_code': 0 if is_stress else 1,
        'stress_bits': [0, 0, 0, 0, 1] if is_stress else [0, 1, 1, 1, 1],
        'num_wide': 21,
        'element_type': 67,
        'element_name': 'CHEXA',
        'data_names': ['lsdvmn'],
        'name': 'lsdvmn',
        'subtitle': '',
        'label': '',
        'isubcase': 1,
        'nonlinear_factor': None,
        'sort_bits': [0, 0, 0],
        'sort_method': 1,
        'tCode': 5 if is_stress else 7,
    }
    cls = RealSolidStressArray if is_stress else RealSolidStrainArray
    case = cls(data_code, is_sort1=True, isubcase=1, dt=None)
    case.ntimes = 1
    case.nelements = 2
    nrows = 2 * 9
    case.ntotal = nrows
    case._times = np.array([0.0])
    elem_node = np.zeros((nrows, 2), dtype='int32')
    data = np.zeros((1, nrows, 10), dtype='float32')
    for ie, (eid, nodes) in enumerate([(1, e1_nodes), (2, e2_nodes)]):
        xx, yy, zz, xy, yz, xz = tensors_by_eid[eid]
        omax, omid, omin = principal_components_3d(
            1, 1, np.array([xx]), np.array([yy]), np.array([zz]),
            np.array([xy]), np.array([yz]), np.array([xz]), is_stress)
        ovm = von_mises_3d(
            np.array([xx]), np.array([yy]), np.array([zz]),
            np.array([xy]), np.array([yz]), np.array([xz]), is_stress)
        row_vals = [xx, yy, zz, xy, yz, xz, omax[0], omid[0], omin[0], ovm[0]]
        row_nodes = [0] + nodes
        for j, nid in enumerate(row_nodes):
            elem_node[ie * 9 + j, :] = [eid, nid]
            data[0, ie * 9 + j, :] = row_vals
    case.element_node = elem_node
    case.data = data
    return model, case


def _make_composite_case(tensors_by_eid_ply: dict[tuple[int, int], tuple[float, float, float]],
                         is_stress: bool=True):
    """Builds a synthetic RealCompositePlateStressArray or RealCompositePlateStrainArray."""
    keys = sorted(tensors_by_eid_ply)
    nrows = len(keys)
    data_code = {
        'table_name': 'OES1X' if is_stress else 'OSTR1X',
        'analysis_code': 1,
        'table_code': 5 if is_stress else 7,
        'device_code': 1,
        'sort_code': 0,
        'format_code': 1,
        's_code': 0 if is_stress else 1,
        'stress_bits': [0, 0, 0, 0, 1] if is_stress else [0, 1, 1, 1, 1],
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
        'tCode': 5 if is_stress else 7,
    }
    cls = RealCompositePlateStressArray if is_stress else RealCompositePlateStrainArray
    case = cls(data_code, is_sort1=True, isubcase=1, dt=None)
    case.ntimes = 1
    case.nelements = len({eid for eid, _ in keys})
    case.ntotal = nrows
    case._times = np.array([0.0])
    elem_layer = np.zeros((nrows, 2), dtype='int32')
    data = np.zeros((1, nrows, 9), dtype='float32')
    for i, (eid, ply) in enumerate(keys):
        s11, s22, s12 = tensors_by_eid_ply[(eid, ply)]
        omax, omin = principal_2d(np.array([s11]), np.array([s22]), np.array([s12]), is_stress)
        ovm = von_mises_2d(np.array([s11]), np.array([s22]), np.array([s12]), is_stress)
        shear2 = 2.0 * s12 if is_stress else s12
        angle = np.degrees(0.5 * np.arctan2(shear2, s11 - s22))
        elem_layer[i, :] = [eid, ply]
        data[0, i, :] = [s11, s22, s12, 0.0, 0.0, angle, omax[0], omin[0], ovm[0]]
    case.element_layer = elem_layer
    case.data = data
    return case


class TestAveragingMethods(unittest.TestCase):
    def test_normalize_averaging_method(self):
        self.assertEqual(normalize_averaging_method('Derive/Average'), AVERAGING_METHOD_DERIVE_AVERAGE)
        self.assertEqual(normalize_averaging_method('derive/avg'), AVERAGING_METHOD_DERIVE_AVERAGE)
        self.assertEqual(normalize_averaging_method('Average/Derive'), AVERAGING_METHOD_AVERAGE_DERIVE)
        self.assertEqual(normalize_averaging_method('avg_derive'), AVERAGING_METHOD_AVERAGE_DERIVE)
        with self.assertRaises(ValueError):
            normalize_averaging_method('invalid')

    def test_plate_stress_and_strain_average_derive(self):
        model = _make_two_quad_bdf()
        geom = ResultGeometry.from_bdf(model)
        # E1: (100, 0, 0), E2: (0, 0, 20) -> avg at shared nodes 2, 5 is (50, 0, 10)
        for is_stress in (True, False):
            case = _make_plate_case({1: (100.0, 0.0, 0.0), 2: (0.0, 0.0, 20.0)}, is_stress=is_stress)
            plates = PlateStressStrainData([case], geometry=geom)

            # Expected averaged tensor at shared node 2: (50, 0, 10)
            xx_a, yy_a, xy_a = np.array([50.0]), np.array([0.0]), np.array([10.0])
            exp_maxp, exp_minp = principal_2d(xx_a, yy_a, xy_a, is_stress)
            exp_vm = von_mises_2d(xx_a, yy_a, xy_a, is_stress)
            exp_shear = max_shear(exp_maxp, exp_minp, is_stress)
            exp_angle = np.degrees(0.5 * np.arctan2(2.0 * 10.0 if is_stress else 10.0, 50.0))

            checks = [
                ('theta', exp_angle),
                ('max_principal', exp_maxp[0]),
                ('min_principal', exp_minp[0]),
                ('max_shear', exp_shear[0]),
                ('von_mises', exp_vm[0]),
            ]
            for res_name, exp_ad in checks:
                nids_da, vals_da = plates.get_result(
                    res_name, location='node', layer='bottom',
                    derivation='Mean', nodal_combine='Mean')  # default is Derive/Average
                nids_ad, vals_ad = plates.get_result(
                    res_name, location='node', layer='bottom',
                    derivation='Mean', nodal_combine='Mean',
                    averaging_method='Average/Derive')
                np.testing.assert_array_equal(nids_da, nids_ad)
                i2 = int(np.where(nids_ad == 2)[0][0])
                i1 = int(np.where(nids_ad == 1)[0][0])
                # Unshared node 1 must match between Derive/Average and Average/Derive
                self.assertAlmostEqual(float(vals_ad[i1]), float(vals_da[i1]), places=4)
                # Shared node 2 must match analytical Average/Derive and differ from Derive/Average
                self.assertAlmostEqual(float(vals_ad[i2]), float(exp_ad), places=4)
                self.assertNotAlmostEqual(float(vals_ad[i2]), float(vals_da[i2]), places=2)

            # With averaging_domain='By Property', E1 (PID=10) and E2 (PID=20) do NOT average
            ids_dom, vals_dom = plates.get_result(
                'von_mises', location='node', layer='bottom',
                derivation='Mean', nodal_combine='Mean',
                averaging_domain='By Property', averaging_method='Average/Derive')
            # Node 2 appears twice: once for PID=10 (E1) and once for PID=20 (E2)
            node2_rows = vals_dom[ids_dom[:, 0] == 2]
            self.assertEqual(len(node2_rows), 2)
            exp_e1_vm = float(von_mises_2d(np.array([100.0]), np.array([0.0]), np.array([0.0]), is_stress)[0])
            exp_e2_vm = float(von_mises_2d(np.array([0.0]), np.array([0.0]), np.array([20.0]), is_stress)[0])
            np.testing.assert_allclose(sorted(node2_rows), sorted([exp_e1_vm, exp_e2_vm]), rtol=1e-5)

    def test_solid_stress_and_strain_average_derive(self):
        # E1: (100, 0, 0, 0, 0, 0), E2: (0, 100, 0, 0, 0, 0) -> avg at shared face nodes is (50, 50, 0, 0, 0, 0)
        for is_stress in (True, False):
            model, case = _make_two_hexa_case(
                {1: (100.0, 0.0, 0.0, 0.0, 0.0, 0.0),
                 2: (0.0, 100.0, 0.0, 0.0, 0.0, 0.0)},
                is_stress=is_stress)
            geom = ResultGeometry.from_bdf(model)
            solids = SolidStressStrainData([case], geometry=geom)

            exp_omax, exp_omid, exp_omin = principal_components_3d(
                1, 1, np.array([50.0]), np.array([50.0]), np.array([0.0]),
                np.array([0.0]), np.array([0.0]), np.array([0.0]), is_stress)
            exp_vm = von_mises_3d(
                np.array([50.0]), np.array([50.0]), np.array([0.0]),
                np.array([0.0]), np.array([0.0]), np.array([0.0]), is_stress)
            exp_shear = max_shear(exp_omax, exp_omin, is_stress)

            checks = [
                ('max_principal', exp_omax[0]),
                ('mid_principal', exp_omid[0]),
                ('min_principal', exp_omin[0]),
                ('max_shear', exp_shear[0]),
                ('von_mises', exp_vm[0]),
            ]
            for res_name, exp_ad in checks:
                nids_da, vals_da = solids.get_result(
                    res_name, location='node', nodal_combine='Mean')
                nids_ad, vals_ad = solids.get_result(
                    res_name, location='node', nodal_combine='Mean',
                    averaging_method='Average/Derive')
                np.testing.assert_array_equal(nids_da, nids_ad)
                i2 = int(np.where(nids_ad == 2)[0][0])  # shared face node
                i1 = int(np.where(nids_ad == 1)[0][0])  # E1-only node
                self.assertAlmostEqual(float(vals_ad[i1]), float(vals_da[i1]), places=4)
                self.assertAlmostEqual(float(vals_ad[i2]), float(exp_ad), places=4)

            # Specifically verify von_mises differs at shared node 2: DA=100 (or strain equiv), AD=50 (or strain equiv)
            _, vm_da = solids.get_result('von_mises', location='node', nodal_combine='Mean')
            nids, vm_ad = solids.get_result('von_mises', location='node', nodal_combine='Mean',
                                            averaging_method='Average/Derive')
            i2 = int(np.where(nids == 2)[0][0])
            self.assertAlmostEqual(float(vm_ad[i2]) * 2.0, float(vm_da[i2]), places=4)

    def test_composite_stress_and_strain_average_derive(self):
        model = _make_two_quad_bdf()
        geom = ResultGeometry.from_bdf(model)
        for is_stress in (True, False):
            case = _make_composite_case({
                (1, 1): (100.0, 0.0, 0.0),
                (2, 1): (0.0, 0.0, 20.0),
            }, is_stress=is_stress)
            comp = CompositeStressStrainData([case], geometry=geom)

            xx_a, yy_a, xy_a = np.array([50.0]), np.array([0.0]), np.array([10.0])
            exp_maxp, exp_minp = principal_2d(xx_a, yy_a, xy_a, is_stress)
            exp_vm = von_mises_2d(xx_a, yy_a, xy_a, is_stress)
            exp_shear = max_shear(exp_maxp, exp_minp, is_stress)
            exp_angle = np.degrees(0.5 * np.arctan2(2.0 * 10.0 if is_stress else 10.0, 50.0))

            for res_name, exp_ad in [
                ('theta', exp_angle),
                ('max_principal', exp_maxp[0]),
                ('min_principal', exp_minp[0]),
                ('max_shear', exp_shear[0]),
                ('von_mises', exp_vm[0]),
            ]:
                nids_da, vals_da = comp.get_result(
                    res_name, ply=(1,), derivation='Mean',
                    location='node', nodal_combine='Mean')
                nids_ad, vals_ad = comp.get_result(
                    res_name, ply=(1,), derivation='Mean',
                    location='node', nodal_combine='Mean',
                    averaging_method='Average/Derive')
                i2 = int(np.where(nids_ad == 2)[0][0])
                self.assertAlmostEqual(float(vals_ad[i2]), float(exp_ad), places=4)
                self.assertNotAlmostEqual(float(vals_ad[i2]), float(vals_da[i2]), places=2)

    def test_de_gui_ification_and_gui_wrappers(self):
        """Pure OP2 result classes have no GUI sidebar methods; *Gui wrappers expose them."""
        model = _make_two_quad_bdf()
        geom = ResultGeometry.from_bdf(model)
        nids = geom.node_id
        eids = geom.element_id

        case = _make_plate_case({1: (100.0, 0.0, 0.0), 2: (0.0, 100.0, 0.0)}, is_stress=True)
        iresult_map, is_fiber, _, _ = plate_cases_to_iresult([case], is_stress=True)
        op2_plate = Op2PlateResults(
            1, model, nids, eids, [case], iresult_map, is_fiber, geometry=geom)

        # Pure OP2 object must NOT have GUI sidebar/legend bloat
        for gui_attr in (
            'has_methods_table', 'has_coord_transform', 'has_derivation_transform',
            'has_nodal_combine_transform', 'has_output_checks', 'set_sidebar_args',
            'get_legend_tuple', 'get_legend_title', 'get_annotation',
        ):
            self.assertFalse(hasattr(op2_plate, gui_attr), f'OP2 object should not have {gui_attr}')

        # Pure OP2 set_corner supports averaging_method='Average/Derive'
        op2_plate.set_corner(top_bottom_both='Bottom', min_max_method='Mean',
                             nodal_combine_method='Mean', averaging_method='Average/Derive')
        fringe_ad = op2_plate.get_fringe_result(0, (0, 7, ''))
        i2 = int(np.where(nids == 2)[0][0])
        self.assertAlmostEqual(float(fringe_ad[i2]), 50.0, places=4)

        # GUI wrapper via from_result exposes Averaging Method only for derived results
        gui_plate = PlateStrainStressResultsGui.from_result(op2_plate, title='Plate Stress')
        self.assertEqual(gui_plate.has_averaging_method(0, (0, 1, '')), (False, []))  # XX
        self.assertEqual(gui_plate.has_averaging_method(0, (0, 4, '')), (True, list(AVERAGING_METHODS)))  # Theta
        self.assertEqual(gui_plate.has_averaging_method(0, (0, 5, '')), (True, list(AVERAGING_METHODS)))  # MaxP
        self.assertEqual(gui_plate.has_averaging_method(0, (0, 6, '')), (True, list(AVERAGING_METHODS)))  # MinP
        self.assertEqual(gui_plate.has_averaging_method(0, (0, 7, '')), (True, list(AVERAGING_METHODS)))  # von Mises
        self.assertEqual(gui_plate.has_averaging_method(0, (0, 'max_shear', '')), (True, list(AVERAGING_METHODS)))

        # Default is Derive/Average when set_sidebar_args doesn't pass averaging_method
        gui_plate.set_sidebar_args(0, (0, 7, ''), min_max_method='Mean', nodal_combine='Mean')
        self.assertEqual(gui_plate.get_averaging_method(0, (0, 7, '')), AVERAGING_METHOD_DERIVE_AVERAGE)
        self.assertAlmostEqual(float(gui_plate.get_fringe_result(0, (0, 7, ''))[i2]), 100.0, places=4)

        # Switch to Average/Derive via sidebar args
        gui_plate.set_sidebar_args(0, (0, 7, ''), min_max_method='Mean',
                                   nodal_combine='Mean', averaging_method='Average/Derive')
        self.assertEqual(gui_plate.get_averaging_method(0, (0, 7, '')), AVERAGING_METHOD_AVERAGE_DERIVE)
        self.assertIn('Average/Derive', gui_plate.get_annotation(0, (0, 7, 'Static')))
        self.assertAlmostEqual(float(gui_plate.get_fringe_result(0, (0, 7, ''))[i2]), 50.0, places=4)

        # Solid GUI wrapper check
        smodel, scase = _make_two_hexa_case(
            {1: (100.0, 0.0, 0.0, 0.0, 0.0, 0.0),
             2: (0.0, 100.0, 0.0, 0.0, 0.0, 0.0)}, is_stress=True)
        sgeom = ResultGeometry.from_bdf(smodel)
        smap, _, _ = solid_cases_to_iresult([scase], is_stress=True)
        op2_solid = Op2SolidResults(
            1, smodel, sgeom.node_id, sgeom.element_id, [scase], smap, geometry=sgeom)
        self.assertFalse(hasattr(op2_solid, 'has_methods_table'))
        gui_solid = SolidStrainStressResultsGui.from_result(op2_solid, title='Solid Stress')
        self.assertEqual(gui_solid.has_averaging_method(0, (0, 0, '')), (False, []))  # XX
        self.assertEqual(gui_solid.has_averaging_method(0, (0, 9, '')), (True, list(AVERAGING_METHODS)))
        gui_solid.set_sidebar_args(0, (0, 9, ''), methods_keys=[1],
                                   nodal_combine='Mean', averaging_method='Average/Derive')
        si2 = int(np.where(sgeom.node_id == 2)[0][0])
        self.assertAlmostEqual(float(gui_solid.get_fringe_result(0, (0, 9, ''))[si2]), 50.0, places=4)

        # Composite GUI wrapper check
        ccase = _make_composite_case({(1, 1): (100.0, 0.0, 0.0), (2, 1): (0.0, 100.0, 0.0)}, is_stress=True)
        cmap = {i: name for i, name in enumerate(ccase.get_headers())}
        op2_comp = Op2CompositeResults(1, model, eids, ccase, cmap, geometry=geom)
        self.assertFalse(hasattr(op2_comp, 'has_methods_table'))
        gui_comp = CompositeStrainStressResultsGui.from_result(op2_comp, title='Composite Stress')
        self.assertEqual(gui_comp.has_averaging_method(0, (0, 0, '')), (False, []))  # 11
        self.assertEqual(gui_comp.has_averaging_method(0, (0, 8, '')), (True, list(AVERAGING_METHODS)))
        gui_comp.set_sidebar_args(0, (0, 8, ''), min_max_method='Mean',
                                  nodal_combine='Mean', averaging_method='Average/Derive')
        self.assertAlmostEqual(float(gui_comp.get_fringe_result(0, (0, 8, ''))[i2]), 50.0, places=4)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
