"""tests remove_unused"""
import os
import unittest

import numpy as np


from pyNastran.bdfv.mesh_utils.remove_unused import remove_unused

import pyNastran
from pyNastran.bdf.case_control_deck import CaseControlDeck
from pyNastran.bdfv.bdf import BDF, read_bdf # , PARAM
#from pyNastran.bdfv.mesh_utils.convert import convert, get_scale_factors
from cpylog import SimpleLogger

pkg_path = pyNastran.__path__[0]

np.set_printoptions(edgeitems=3, infstr='inf',
                    linewidth=75, nanstr='nan', precision=3,
                    suppress=True, threshold=1000, formatter=None)

log = SimpleLogger(level='error')
class TestVectorRemoveUnused(unittest.TestCase):
    """various BDF cleanup tests"""

    def test_remove_bar(self):
        """removes unused data from the bar model"""
        model_path = os.path.join(pkg_path, '..', 'models', 'beam_modes')
        bdf_filename = os.path.join(model_path, 'beam_modes.dat')
        bdf_filename_out = os.path.join(model_path, 'beam_modes_temp.bdf')
        model = read_bdf(bdf_filename, log=log, validate=False)

        remove_unused(model)
        #os.remove(bdf_filename_out)

    def _test_remove_isat(self):
        """removes unused data from the isat model"""
        model_path = os.path.join(pkg_path, '..', 'models', 'isat')
        bdf_filename = os.path.join(model_path, 'ISat_Dploy_Sm.dat')
        bdf_filename_out = os.path.join(model_path, 'isat.bdf')
        model = read_bdf(bdf_filename, log=log, validate=False)

        remove_unused(model)
        model.write_bdf(bdf_filename_out)
        os.remove(bdf_filename_out)

    def test_remove_bwb(self):
        """removes unused data from the bwb model"""
        bdf_filename = os.path.join(pkg_path, '..', 'models', 'bwb', 'bwb_saero.bdf')
        bdf_filename_out = os.path.join(pkg_path, '..', 'models', 'bwb', 'bwb_modes.bdf')
        model = read_bdf(bdf_filename, log=log, validate=False)

        remove_unused(model)
        model.write_bdf(bdf_filename_out)
        os.remove(bdf_filename_out)

    def test_remove_sine(self):
        """removes unused data from the sine model"""
        model_path = os.path.join(pkg_path, '..', 'models', 'freq_sine')
        bdf_filename = os.path.join(model_path, 'good_sine.dat')
        bdf_filename_out = os.path.join(model_path, 'sine_modes.bdf')
        model = read_bdf(bdf_filename, log=log, validate=False)

        remove_unused(model)
        model.write_bdf(bdf_filename_out)
        os.remove(bdf_filename_out)

    def test_remove_unused_case_control_loads(self) -> None:
        """
        LOAD/DLOAD referenced only by the case control must be kept

        Tests:
         - exact card counts after remove_unused (no tolerance)
         - static loads (FORCE, ACCEL1), SPCADD, MPC/MPCADD support remove_unused
        """
        model = BDF(log=log)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_conrod(1, 1, [1, 2], A=1.0)
        model.add_mat1(1, 3e7, None, 0.3)
        model.add_force(10, 2, 1.0, [1., 0., 0.])
        model.add_accel1(10, 1.0, [1., 0., 0.], [2])
        model.add_load(100, 1.0, [1.0], [10])
        model.add_tabled1(1, [0., 1.], [1., 1.])
        model.add_tload1(200, 10, 1)
        model.add_dload(300, 1.0, [1.0], [200])
        model.add_spc1(1, '123456', [1])
        model.add_spcadd(5, [1])
        model.add_mpc(2, [1, 2], [2, 2], [1., -1.])
        model.add_mpcadd(6, [2])
        model.case_control_deck = CaseControlDeck([
            'SUBCASE 1', '  LOAD = 100', '  DLOAD = 300',
            '  SPC = 5', '  MPC = 6'])
        model.setup()

        model2 = remove_unused(model)
        ncards = {card.type: card.n for card in model2._cards_to_setup}
        for card_type in ['LOAD', 'DLOAD', 'FORCE', 'ACCEL1', 'TLOAD1',
                          'SPC1', 'SPCADD', 'MPC', 'MPCADD']:
            assert ncards[card_type] == 1, (card_type, ncards[card_type])

    def test_remove_unused_partial(self) -> None:
        """
        Partially used cards are trimmed in place over multiple passes

        Tests (exact id arrays, no tolerance):
         - unused GRID 3, CORD2R 5, PROD 11 are removed
         - MAT1 101 (only used by the removed PROD 11) is removed on the 2nd pass
         - DESVAR/DVPREL1 (top-level SOL 200 cards) are kept
        """
        model = BDF(log=log)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [2., 0., 0.])
        model.add_crod(1, 10, [1, 2])
        model.add_prod(10, 100, 1.0)
        model.add_prod(11, 101, 1.0)
        model.add_mat1(100, 3e7, None, 0.3)
        model.add_mat1(101, 3e7, None, 0.3)
        model.add_cord2r(5, [0., 0., 0.], [0., 0., 1.], [1., 0., 0.])
        model.add_desvar(1, 'A', 1.0)
        model.add_dvprel1(1, 'PROD', 10, 'A', [1], [1.0])
        model.setup()

        remove_unused(model, inplace=True)
        assert np.array_equal(model.grid.node_id, [1, 2]), model.grid.node_id
        assert np.array_equal(model.coord.coord_id, [0]), model.coord.coord_id
        assert np.array_equal(model.prod.property_id, [10]), model.prod.property_id
        assert np.array_equal(model.mat1.material_id, [100]), model.mat1.material_id
        assert model.desvar.n == 1, model.desvar.n
        assert model.dvprel1.n == 1, model.dvprel1.n

    def test_remove_unused_selective_flags(self) -> None:
        """remove_nids/remove_cids/remove_pids/remove_mids flags selectively keep cards."""
        model = BDF(log=log)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [2., 0., 0.])  # unused
        model.add_crod(1, 10, [1, 2])
        model.add_prod(10, 100, 1.0)
        model.add_prod(11, 101, 1.0)  # unused
        model.add_mat1(100, 3e7, None, 0.3)
        model.add_mat1(101, 3e7, None, 0.3)  # unused
        model.add_cord2r(5, [0., 0., 0.], [0., 0., 1.], [1., 0., 0.])  # unused
        model.setup()

        m_keep_nodes = remove_unused(model, remove_nids=False)
        assert np.array_equal(m_keep_nodes.grid.node_id, [1, 2, 3])
        assert np.array_equal(m_keep_nodes.coord.coord_id, [0])
        assert np.array_equal(m_keep_nodes.prod.property_id, [10])
        assert np.array_equal(m_keep_nodes.mat1.material_id, [100])

        m_keep_cids_pids = remove_unused(model, remove_cids=False, remove_pids=False)
        assert np.array_equal(m_keep_cids_pids.grid.node_id, [1, 2])
        assert np.array_equal(m_keep_cids_pids.coord.coord_id, [0, 5])
        assert np.array_equal(m_keep_cids_pids.prod.property_id, [10, 11])
        # MAT1 101 is still referenced by kept PROD 11!
        assert np.array_equal(m_keep_cids_pids.mat1.material_id, [100, 101])

    def test_remove_unused_grdpnt_and_case_control(self) -> None:
        """PARAM,GRDPNT protects its GRID; string case control values don't crash."""
        model = BDF(log=log)
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(99, [5., 5., 5.])  # referenced only by PARAM,GRDPNT
        model.add_grid(100, [9., 9., 9.])  # truly unused
        model.add_conrod(1, 1, [1, 2], A=1.0)
        model.add_mat1(1, 3e7, None, 0.3)
        model.add_param('GRDPNT', [99])
        model.case_control_deck = CaseControlDeck([
            'SUBCASE 1',
            '  SPC = NONE',
            '  TEMPERATURE(LOAD) = 50',
        ])
        model.setup()

        model2 = remove_unused(model)
        assert np.array_equal(model2.grid.node_id, [1, 2, 99])


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
