"""Unit tests for ``pyNastran.converters.nastran.gui.beams3d``."""
import unittest
import numpy as np

from pyNastran.bdf.bdf import BDF
from pyNastran.converters.nastran.gui.beams3d import (
    get_bar_nids,
    get_beam_sections_map,
    create_3d_beams,
    update_3d_beams,
    get_bar_type,
)


def _build_beam_model() -> BDF:
    """Builds a cross-referenced BDF with CBAR/PBARL, CBEAM/PBEAML, CBEND/PBEND, PBAR, PBEAM."""
    model = BDF(debug=False)
    model.add_grid(1, [0., 0., 0.])
    model.add_grid(2, [2., 0., 0.])
    model.add_grid(3, [2., 2., 0.])
    model.add_grid(4, [0., 2., 0.])
    model.add_grid(5, [1., 1., 0.])

    model.add_mat1(1, 1e7, None, 0.3)
    model.add_pbarl(1, 1, 'BAR', [0.2, 0.4])
    model.add_pbeaml(2, 1, 'I', [0., 1.], [[0.5, 0.3, 0.3, 0.05, 0.05, 0.05],
                                           [0.5, 0.3, 0.3, 0.05, 0.05, 0.05]])
    model.add_pbar(3, 1, A=1.0, i1=0.1, i2=0.1, j=0.1)
    model.add_pbeam(4, 1, [0.], ['YES'], [1.0], [0.1], [0.1], [0.], [0.1])
    # Pipe PBEND (FSI=1, RM=0.2, T=0.05, RB=1.0) and non-pipe PBEND (A=1.0, RB=1.0)
    model.add_card(['PBEND', 5, 1, 1, 0.2, 0.05, None, 1.0], 'PBEND', is_list=True)
    model.add_card(['PBEND', 6, 1, 1.0, 0.1, 0.1, 0.1, 1.0], 'PBEND', is_list=True)
    model.add_pbarl(7, 1, 'BOX1', [0.4, 0.4, 0.05, 0.05, 0.05, 0.05])
    model.add_prod(8, 1, 1.0)
    model.add_pbcomp(9, 1, area=1.0, y=[0.], z=[0.], c=[0.], mids=[1])

    # CBAR with PBARL (with pin flags pa, pb)
    model.add_cbar(1, 1, [1, 2], [0., 1., 0.], None, pa=4, pb=5)
    # CBEAM with PBEAML
    model.add_cbeam(2, 2, [2, 3], [0., 0., 1.], None)
    # CBAR with PBAR (skipped by get_beam_sections_map)
    model.add_cbar(3, 3, [3, 4], [0., 0., 1.], None)
    # CBEAM with PBEAM (skipped)
    model.add_cbeam(4, 4, [4, 1], [0., 0., 1.], None)
    # CBEND with pipe PBEND (included) and non-pipe PBEND (skipped)
    model.add_cbend(5, 5, [1, 3], None, [1., 0., 0.], geom=1)
    model.add_cbend(6, 6, [1, 3], None, [1., 0., 0.], geom=1)
    # CBAR with unsupported section BOX1 (logged & skipped)
    model.add_cbar(7, 7, [1, 2], [0., 1., 0.], None)
    # CBAR with invalid OFFT string -> rotate_v_wa_wb returns wb=None (bad transform)
    cbar_bad = model.add_cbar(8, 1, [1, 2], [0., 1., 0.], None)
    cbar_bad.offt = 'XXX'
    # CBAR with integer OFFT (logged & skipped)
    cbar_int = model.add_cbar(9, 1, [1, 2], [0., 1., 0.], None)
    cbar_int.offt = 1
    # CBAR with missing property (logged & skipped)
    model.add_cbar(10, 999, [1, 2], [0., 1., 0.], None)

    model.safe_cross_reference()
    return model


class TestBeams3D(unittest.TestCase):
    """Tests 3D beam VTK generation and helper functions in beams3d.py."""

    def test_get_bar_nids_and_bar_type(self):
        model = _build_beam_model()
        nids, release_map = get_bar_nids(model, [1, 2, 5])
        self.assertEqual(nids, [1, 2, 3])
        self.assertEqual(release_map[1], [(1, 4)])
        self.assertEqual(release_map[2], [(1, 5)])

        self.assertEqual(get_bar_type('PROD', model.properties[8]), 'rod')
        self.assertEqual(get_bar_type('PBAR', model.properties[3]), 'bar')
        self.assertEqual(get_bar_type('PBEAM', model.properties[4]), 'bar')
        self.assertEqual(get_bar_type('PBARL', model.properties[1]), 'BAR')
        self.assertEqual(get_bar_type('PBEAML', model.properties[2]), 'I')
        self.assertEqual(get_bar_type('PBCOMP', model.properties[9]), 'pbcomp')
        self.assertEqual(get_bar_type('PBEND', model.properties[5]), 'BEND')
        self.assertEqual(get_bar_type('PBEND', model.properties[6]), 'bend')

    def test_get_beam_sections_map_create_and_update(self):
        model = _build_beam_model()
        bar_pid_to_eids = get_beam_sections_map(model, [1, 2, 3, 4, 5, 6, 7, 8, 9, 10])
        self.assertEqual(set(bar_pid_to_eids.keys()), {1, 2, 5})
        self.assertEqual(bar_pid_to_eids[1], [1, 8])
        self.assertEqual(bar_pid_to_eids[2], [2])
        self.assertEqual(bar_pid_to_eids[5], [5])

        # Empty map -> None
        self.assertIsNone(create_3d_beams(model, {}))

        # Only bad element -> None
        self.assertIsNone(create_3d_beams(model, {1: [8]}))

        # Full create_3d_beams (PBARL + PBEAML + PBEND pipe + bad eid 8)
        ugrid = create_3d_beams(model, bar_pid_to_eids)
        self.assertIsNotNone(ugrid)
        self.assertEqual(ugrid.GetNumberOfCells(), 3)
        self.assertGreater(ugrid.GetNumberOfPoints(), 0)

        # update_3d_beams updates point coordinates in place
        npts_before = ugrid.GetNumberOfPoints()
        model.nodes[2].xyz = np.array([3., 0., 0.])
        update_3d_beams(ugrid, model, bar_pid_to_eids)
        self.assertEqual(ugrid.GetNumberOfPoints(), npts_before)

        # Unsupported property / beam_type error paths
        with self.assertRaises(NotImplementedError):
            create_3d_beams(model, {3: [3]})
        with self.assertRaises(NotImplementedError):
            create_3d_beams(model, {7: [7]})
        with self.assertRaises(NotImplementedError):
            update_3d_beams(ugrid, model, {7: [7]})
        # Non-pipe PBEND skipped cleanly
        self.assertIsNone(create_3d_beams(model, {6: [6]}))
        update_3d_beams(ugrid, model, {6: [6]})


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
