"""tests pyNastran.op2.tools.nodal_averaging with the vectorized BDF"""
import unittest
from pathlib import Path

import numpy as np

import pyNastran
from pyNastran.bdf.bdf import read_bdf
from pyNastran.op2.op2 import read_op2
from pyNastran.op2.tools.nodal_averaging import PlateStressStrainData, get_eid_to_nid_map
from pyNastran.dev.bdf_vectorized3.bdf import read_bdf as read_bdf_vectorized

PKG_PATH = Path(pyNastran.__path__[0])
MODEL_PATH = PKG_PATH / '..' / 'models'


class TestVectorNodalAveraging(unittest.TestCase):
    def test_plate_vectorized_bdf(self):
        """
        PlateStressStrainData with the vectorized BDF connectivity

        Tests:
         - the vectorized and standard BDF eid_to_nid_map corner nodes match
           (blank midside nodes are 0 vs None, but aren't used)
         - CTRIA3 (centroidal-only) + CQUAD4 von Mises at the centroid and
           the nodes are identical for both BDF types
        Tolerance: exact
        """
        dirname = MODEL_PATH / 'elements'
        bdf_model = read_bdf(dirname / 'static_elements.bdf', debug=None)
        bdf_vectorized = read_bdf_vectorized(dirname / 'static_elements.bdf', debug=None)
        op2_model = read_op2(dirname / 'static_elements.op2', debug=None)

        eid_to_nid_map = get_eid_to_nid_map(bdf_model)
        eid_to_nid_map_vectorized = get_eid_to_nid_map(bdf_vectorized)
        for eid, nids in eid_to_nid_map_vectorized.items():
            nids_expected = eid_to_nid_map[eid]
            nids2 = [nid if nid != 0 else None for nid in nids]
            assert nids2 == list(nids_expected), (eid, nids, nids_expected)

        plates = PlateStressStrainData.from_op2(op2_model, 1, bdf_model=bdf_model)
        plates_vectorized = PlateStressStrainData.from_op2(op2_model, 1, bdf_model=bdf_vectorized)
        for location in ['centroid', 'node']:
            ids, values = plates.get_result('von_mises', location=location)
            ids2, values2 = plates_vectorized.get_result('von_mises', location=location)
            assert np.array_equal(ids, ids2), location
            assert np.array_equal(values, values2, equal_nan=True), location


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
