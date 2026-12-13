"""tests for pyNastran.op2.tools.nodal_averaging (GH issues 770/781)"""
import unittest
import warnings
from collections import defaultdict
from pathlib import Path

import numpy as np

import pyNastran
from pyNastran.bdf.bdf import read_bdf
from pyNastran.op2.op2 import read_op2
from pyNastran.op2.tools.nodal_averaging import (
    PlateStressStrainData, SolidStressStrainData, CompositeStressStrainData, get_composite_cases,
    combine_at_nodes, derive_layers, DERIVATION_METHODS, NODAL_COMBINE_METHODS)
from pyNastran.utils.mathematics import get_abs_max

PKG_PATH = Path(pyNastran.__path__[0])
MODEL_PATH = PKG_PATH / '..' / 'models'


def _brute_force_combine(nids: np.ndarray, values: np.ndarray,
                         method: str) -> tuple[np.ndarray, np.ndarray]:
    """reference dict-of-lists nodal combine"""
    funcs = {
        'Absolute Max': lambda x: get_abs_max(np.nanmin(x), np.nanmax(x), dtype='float64'),
        'Mean': np.nanmean,
        'Max': np.nanmax,
        'Min': np.nanmin,
        'Difference': lambda x: np.nanmax(x) - np.nanmin(x),
        'Std. Dev.': np.nanstd,
    }
    data = defaultdict(list)
    for nid, value in zip(nids, values):
        data[nid].append(value)
    unids = np.array(sorted(data))
    out = np.array([funcs[method](np.array(data[nid], dtype='float64')) for nid in unids])
    return unids, out


class TestReductions(unittest.TestCase):
    def test_combine_at_nodes(self):
        """
        combine_at_nodes vs a brute force loop for every method

        Tests:
         - 1D values with NaNs (incl. an all-NaN node -> NaN)
         - 2D values (each column combined independently)
        Tolerance: rtol=1e-12 (float64 data)
        """
        rng = np.random.default_rng(42)
        nids = rng.integers(1, 30, size=200)
        values = rng.normal(size=200)
        values[::7] = np.nan
        nids = np.hstack([nids, [99, 99]])
        values = np.hstack([values, [np.nan, np.nan]])
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            for method in NODAL_COMBINE_METHODS:
                unids, out = combine_at_nodes(nids, values, method)
                unids_expected, expected = _brute_force_combine(nids, values, method)
                assert np.array_equal(unids, unids_expected), method
                assert np.isnan(out[-1]), (method, out[-1])
                assert np.allclose(out, expected, rtol=1e-12, equal_nan=True), method

                values_2d = np.column_stack([values, 2 * values])
                unids2, out2 = combine_at_nodes(nids, values_2d, method)
                assert out2.shape == (len(unids2), 2)
                assert np.allclose(out2[:, 0], out, equal_nan=True), method
                assert np.allclose(out2[:, 1], 2 * out, equal_nan=True), method

        with self.assertRaises(ValueError):
            combine_at_nodes(nids, values, 'cat')

    def test_derive_layers(self):
        """
        derive_layers for 1 and 2 layers

        Tests:
         - single layer: Std. Dev./Difference -> 0; others -> the layer
         - Absolute Max keeps the sign; method names are case insensitive
        Tolerance: exact
        """
        data = np.array([[1., -3.], [2., 1.], [-4., 4.]])
        assert np.array_equal(derive_layers(data, 'absolute max', axis=1), [-3., 2., 4.])
        assert np.array_equal(derive_layers(data, 'Difference', axis=1), [4., 1., 8.])
        for method in DERIVATION_METHODS:
            one_layer = derive_layers(data[:, :1], method, axis=1)
            expected = np.zeros(3) if method in {'Std. Dev.', 'Difference'} else data[:, 0]
            assert np.array_equal(one_layer, expected), method
        with self.assertRaises(ValueError):
            derive_layers(data, 'cat', axis=1)


class TestPlateSolid(unittest.TestCase):
    def test_plate_wingbox(self):
        """
        PlateStressStrainData on the CQUAD4/CTRIA3 wingbox model

        Tests:
         - derivation=None returns the raw bottom/top values; layer selection
         - centroid 'Max' derivation == max of the raw layers
         - nodal 'Mean' == brute force average of the derived corner values
         - element subset -> only the nodes on those elements
         - strain is loaded as strain (not stress)
         - name aliases and invalid input errors
        Tolerance: rtol=1e-5 (float32 data)
        """
        dirname = MODEL_PATH / 'wingbox'
        bdf_model = read_bdf(dirname / 'wingbox_stitched_together-000.bdf', debug=None)
        op2_model = read_op2(dirname / 'wingbox_stitched_together-000.op2', debug=None)

        plates = PlateStressStrainData.from_op2(op2_model, 1, is_stress=True, bdf_model=bdf_model)
        assert plates.layer_names == ('bottom', 'top'), plates.layer_names
        assert 'von_mises' in plates.result_names

        eids, both = plates.get_result('von_mises', derivation=None)
        assert both.shape == (len(eids), 2), both.shape
        eids_top, top = plates.get_result('von mises', layer='top')
        assert np.array_equal(eids, eids_top)
        assert np.array_equal(top, both[:, 1])
        unused_eids, maxi = plates.get_result('ovm', derivation='max')
        assert np.allclose(maxi, both.max(axis=1))

        # nodal averaging of the derived values
        nids, nodal = plates.get_result('xx', location='node', derivation='Absolute Max',
                                        nodal_combine='Mean')
        unused_ids, corner = plates.get_result('xx', location='node', derivation=None)
        assert len(nids) == len(plates.node_id)
        corner_values = get_abs_max(plates.node_data[0, :, :, 1].min(axis=1),
                                    plates.node_data[0, :, :, 1].max(axis=1))
        unids, expected = _brute_force_combine(plates.element_node[:, 1], corner_values, 'Mean')
        assert np.array_equal(nids, unids)
        assert np.allclose(nodal, expected, rtol=1e-5), np.abs(nodal - expected).max()
        assert corner.shape == (len(nids), 2)

        # element subset
        eid_subset = eids[:10]
        sub_eids, sub_values = plates.get_result('von_mises', element_id=eid_subset)
        assert np.array_equal(sub_eids, eid_subset)
        sub_nids, unused_sub_nodal = plates.get_result(
            'von_mises', location='node', element_id=eid_subset)
        imask = np.isin(plates.element_node[:, 0], eid_subset)
        assert np.array_equal(sub_nids, np.unique(plates.element_node[imask, 1]))

        # subset at load time
        plates_sub = PlateStressStrainData.from_op2(
            op2_model, 1, is_stress=True, bdf_model=bdf_model, element_id=eid_subset)
        eids2, values2 = plates_sub.get_result('von_mises')
        assert np.array_equal(eids2, eid_subset)
        assert np.array_equal(values2, sub_values)

        strains = PlateStressStrainData.from_op2(op2_model, 1, is_stress=False, bdf_model=bdf_model)
        assert strains.is_stress is False
        unused_eids, strain_xx = strains.get_result('xx')
        unused_eids, stress_xx = plates.get_result('xx')
        assert not np.allclose(strain_xx, stress_xx)

        with self.assertRaises(ValueError):
            plates.get_result('cat')
        with self.assertRaises(ValueError):
            plates.get_result('xx', layer='middle')
        with self.assertRaises(ValueError):
            plates.get_result('xx', location='cat')
        with self.assertRaises(RuntimeError):
            PlateStressStrainData.from_op2(op2_model, 42)

    def test_plate_ctria3_centroidal(self):
        """
        Centroidal-only CTRIA3 output is spoofed as corner data

        Tests:
         - each CTRIA3 corner value == the CTRIA3 centroidal value
         - each CTRIA3 has 3 corner rows in element_node
         - without connectivity, centroid results still work
        Tolerance: exact
        """
        dirname = MODEL_PATH / 'elements'
        bdf_model = read_bdf(dirname / 'static_elements.bdf', debug=None)
        op2_model = read_op2(dirname / 'static_elements.op2', debug=None)
        tri_eids = np.unique(op2_model.op2_results.stress.ctria3_stress[1].element_node[:, 0])

        plates = PlateStressStrainData.from_op2(op2_model, 1, bdf_model=bdf_model)
        eids, both = plates.get_result('xx', derivation=None)
        unused_ids, corner = plates.get_result('xx', location='node', derivation=None,
                                               element_id=tri_eids)
        for eid in tri_eids:
            irow = np.where(plates.element_node[:, 0] == eid)[0]
            assert len(irow) == 3, (eid, irow)
            ieid = np.where(eids == eid)[0][0]
            assert np.array_equal(plates.node_data[0, irow, :, 1],
                                  np.tile(both[ieid], (3, 1)))
        assert corner.shape[1] == 2

        plates_no_geom = PlateStressStrainData.from_op2(op2_model, 1)
        eids2, both2 = plates_no_geom.get_result('xx', derivation=None)
        assert np.array_equal(eids, eids2)
        assert np.array_equal(both, both2)

    def test_plate_strain_curvature(self):
        """
        STRAIN(STRCUR) plate output (nastranAero; CQUAD4 w/o BILIN)

        Tests:
         - column 0 is 'fiber_curvature' (0.0 for the membrane row, -1.0
           for the curvature row); 'fiber_distance' is rejected
         - the fiber distance model rejects 'fiber_curvature'
         - the layers are 'membrane'/'curvature' and can't be derived
           together; derivation=None returns both
        Tolerance: exact
        """
        op2_model = read_op2(MODEL_PATH / 'aero' / 'nastranAero' / 'nastran' / 'nastranAero.op2',
                             debug=None)
        plates = PlateStressStrainData.from_op2(op2_model, 1, is_stress=False)
        assert plates.is_fiber_distance is False
        assert plates.layer_names == ('membrane', 'curvature'), plates.layer_names
        assert 'fiber_curvature' in plates.result_names
        assert 'fiber_distance' not in plates.result_names

        eids, fiber = plates.get_result('fiber_curvature', derivation=None)
        assert np.array_equal(np.unique(fiber[:, 0]), [0.])
        assert np.array_equal(np.unique(fiber[:, 1]), [-1.])

        eids, both = plates.get_result('exx', derivation=None)
        unused_eids, membrane = plates.get_result('exx', layer='membrane')
        unused_eids, curvature = plates.get_result('exx', layer='curvature')
        assert np.array_equal(membrane, both[:, 0])
        assert np.array_equal(curvature, both[:, 1])

        with self.assertRaises(ValueError):
            plates.get_result('fiber_distance')
        with self.assertRaises(ValueError):
            plates.get_result('exx')  # layer='both' + derivation
        with self.assertRaises(ValueError):
            plates.get_result('exx', layer='top')

        op2_fiber = read_op2(MODEL_PATH / 'wingbox' / 'wingbox_stitched_together-000.op2', debug=None)
        plates_fiber = PlateStressStrainData.from_op2(op2_fiber, 1, is_stress=False)
        assert plates_fiber.is_fiber_distance is True
        with self.assertRaises(ValueError):
            plates_fiber.get_result('fiber_curvature')

    def test_plate_curvature_to_fiber(self):
        """
        STRAIN(STRCUR) -> STRAIN(FIBER) vs NX 2412 (models/plate_strcur)

        The FIBER and STRCUR decks are identical except for the strain
        request (see make_strcur_decks.py).  The model has CQUAD4 (BILIN) and
        CTRIA3, PSHELLs with default and explicit Z1/Z2, ZOFFS, and corner
        thicknesses.  Subcase 1 is von Mises; subcase 2 is MAXS.

        Tests:
         - fiber distances (centroid + corner): exact (atol=1e-7)
         - exx/eyy/exy/emax/emin/von Mises or max shear: rtol=1e-6 of the max
         - angle: 1e-4 degrees
         - nodal averaging of the converted data == nodal averaging of NX
         - stress / fiber output / missing inputs are rejected
        """
        dirname = MODEL_PATH / 'plate_strcur'
        bdf_model = read_bdf(dirname / 'plate_strcur.bdf', debug=None)
        op2_fiber = read_op2(dirname / 'plate_fiber.op2', debug=None)
        op2_strcur = read_op2(dirname / 'plate_strcur.op2', debug=None)
        for subcase_id in [1, 2]:
            nx_fiber = PlateStressStrainData.from_op2(
                op2_fiber, subcase_id, is_stress=False, bdf_model=bdf_model)
            strcur = PlateStressStrainData.from_op2(
                op2_strcur, subcase_id, is_stress=False, bdf_model=bdf_model)
            assert nx_fiber.is_fiber_distance and not strcur.is_fiber_distance
            fiber = strcur.curvature_to_fiber(bdf_model)
            assert fiber.is_fiber_distance
            assert fiber.layer_names == ('bottom', 'top')
            assert strcur.is_fiber_distance is False  # not modified
            assert np.array_equal(fiber.element_node, nx_fiber.element_node)

            for actual, expected in [(fiber.centroid_data, nx_fiber.centroid_data),
                                     (fiber.node_data, nx_fiber.node_data)]:
                assert np.allclose(actual[..., 0], expected[..., 0], atol=1e-7, rtol=0.)
                for icol in [1, 2, 3, 5, 6, 7]:
                    atol = 1e-6 * np.abs(expected[..., icol]).max()
                    assert np.allclose(actual[..., icol], expected[..., icol], atol=atol, rtol=0.), icol
                assert np.allclose(actual[..., 4], expected[..., 4], atol=1e-4, rtol=0.)

            last = 'von_mises' if strcur.is_von_mises else 'max_shear'
            nids, actual = fiber.get_result(last, location='node', derivation='Max')
            nids_expected, expected = nx_fiber.get_result(last, location='node', derivation='Max')
            assert np.array_equal(nids, nids_expected)
            assert np.allclose(actual, expected, atol=1e-6 * np.abs(expected).max(), rtol=0.)

        with self.assertRaises(ValueError):
            strcur.curvature_to_fiber()
        with self.assertRaises(AssertionError):
            nx_fiber.curvature_to_fiber(bdf_model)
        stress = PlateStressStrainData.from_op2(op2_fiber, 1, is_stress=True, bdf_model=bdf_model)
        with self.assertRaises(AssertionError):
            stress.curvature_to_fiber(bdf_model)

    def test_solid_bending(self):
        """
        SolidStressStrainData on the CTETRA solid_bending model

        Tests:
         - centroid von Mises == the stored OP2 column
         - nodal combine for every method == brute force combine
         - element subset
        Tolerance: rtol=1e-5 (float32 data)
        """
        dirname = MODEL_PATH / 'solid_bending'
        op2_model = read_op2(dirname / 'solid_bending.op2', debug=None)
        solids = SolidStressStrainData.from_op2(op2_model, 1, is_stress=True)
        case = op2_model.op2_results.stress.ctetra_stress[1]

        eids, ovm = solids.get_result('von_mises')
        assert np.array_equal(eids, case.element_node[::5, 0])
        assert np.array_equal(ovm, case.data[0, ::5, 9])

        unused_eids, ovm_derived = solids.get_result('von_mises')
        for method in NODAL_COMBINE_METHODS:
            nids, nodal = solids.get_result('xx', location='node', nodal_combine=method)
            unids, expected = _brute_force_combine(
                solids.element_node[:, 1], solids.node_data[0, :, 0], method)
            assert np.array_equal(nids, unids)
            assert np.allclose(nodal, expected, rtol=1e-5, atol=1e-6 * np.abs(expected).max()), method

        sub_eids, unused_values = solids.get_result('max_shear', element_id=eids[:3])
        assert np.array_equal(sub_eids, eids[:3])


class TestComposite(unittest.TestCase):
    def test_composite_plies(self):
        """
        CompositeStressStrainData on static_elements (PCOMP CQUAD4s)

        Tests:
         - elements with different ply counts (4, 5, 4) are NaN-padded
         - an out-of-order ply (written 1, 2, 4, 3) goes to the right column
         - derivation=None -> (nelement, nply) table
         - the derivation ignores missing plies; an element with none of
           the selected plies is NaN
         - single ply: Std. Dev./Difference -> 0
         - unknown ply ids raise a ValueError
         - von Mises is computed from 11/22/12 (stored column is max shear)
         - element subset; strain vs stress
        Tolerance: exact (rtol=1e-5 for computed von Mises)
        """
        op2_model = read_op2(MODEL_PATH / 'elements' / 'static_elements.op2', debug=None)
        # CTRIA3, CQUAD4, CTRIAR, CQUADR composites are stacked (unsorted element ids)
        cases = get_composite_cases(op2_model, 1, is_stress=False)
        assert len(cases) >= 2, cases
        element_layer = np.vstack([case.element_layer for case in cases])
        case_data = np.hstack([case.data for case in cases])
        comp = CompositeStressStrainData.from_op2(op2_model, 1, is_stress=False)
        assert comp.is_stress is False
        assert np.array_equal(comp.ply_id, [1, 2, 3, 4, 5]), comp.ply_id

        eids, table = comp.get_result('e11', derivation=None)
        assert table.shape == (len(eids), 5), table.shape
        # every (eid, ply) in the OP2 is in the table
        for (eid, ply), value in zip(element_layer, case_data[0, :, 0]):
            ieid = np.searchsorted(eids, eid)
            assert table[ieid, ply - 1] == value, (eid, ply)
        nplies = np.isfinite(table).sum(axis=1)
        ncase_plies = {eid: (element_layer[:, 0] == eid).sum() for eid in eids}
        assert len(set(ncase_plies.values())) > 1, ncase_plies
        assert nplies.tolist() == [ncase_plies[eid] for eid in eids]

        # missing plies are ignored by the derivation
        unused_eids, maxi = comp.get_result('e11', derivation='Max')
        assert np.array_equal(maxi, np.nanmax(table, axis=1))
        unused_eids, ply5 = comp.get_result('e11', ply=5)
        assert np.array_equal(np.isnan(ply5), np.isnan(table[:, 4]))
        unused_eids, std = comp.get_result('e11', ply=(5,), derivation='Std. Dev.')
        assert np.array_equal(std[np.isfinite(table[:, 4])], np.zeros(np.isfinite(table[:, 4]).sum()))
        unused_eids, sub = comp.get_result('e11', ply=(1, 3), derivation=None)
        assert np.array_equal(sub, table[:, [0, 2]], equal_nan=True)

        with self.assertRaises(ValueError):
            comp.get_result('e11', ply=(1, 1000))
        with self.assertRaises(ValueError):
            comp.get_result('e11', ply='top')

        # von Mises
        unused_eids, vm = comp.get_result('von_mises', derivation=None)
        assert np.array_equal(np.isnan(vm), np.isnan(table))
        unused_eids, all_vm = comp.get_result('von_mises', derivation='Max')
        assert np.allclose(all_vm, np.nanmax(vm, axis=1), rtol=1e-5)

        sub_eids, unused_values = comp.get_result('e11', element_id=eids[:2])
        assert np.array_equal(sub_eids, eids[:2])

        stress = CompositeStressStrainData.from_op2(op2_model, 1, is_stress=True)
        assert stress.is_stress is True
        with self.assertRaises(RuntimeError):
            CompositeStressStrainData.from_op2(op2_model, 42)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
