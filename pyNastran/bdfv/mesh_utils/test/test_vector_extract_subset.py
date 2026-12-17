"""tests the vectorized extract_subset"""
import os
import unittest

import numpy as np

import pyNastran
from pyNastran.dev.bdf_vectorized3.bdf import BDF, read_bdf
from pyNastran.dev.bdf_vectorized3.mesh_utils.extract_subset import extract_subset
from cpylog import SimpleLogger

PKG_PATH = pyNastran.__path__[0]
MODEL_PATH = os.path.join(PKG_PATH, '..', 'models')
LOG_LEVEL = 'error'


def _card_count(model: BDF) -> dict[str, int]:
    """gets the number of rows per card type"""
    return {card.type: card.n for card in model._cards_to_setup if card.n}


class TestVectorExtractSubset(unittest.TestCase):
    """tests extract_subset"""

    def test_extract_subset_solid_shell_bar(self) -> None:
        """
        Extracts the pid=4 shells (+ nodes, property, material,
        coords, SPC/load sets) from static_solid_shell_bar.bdf.

        Tests (exact, no tolerance):
         - only the requested rows are in the new model (rows per card)
         - the source model is unchanged
         - copy=False shares cards where every row is kept (MAT1) and
           copies partial ones (CQUAD4); copy=True shares nothing
         - remove_unreferenced drops the SPC1s/FORCE that don't touch
           the shells and keeps the global SPCADD/LOAD
         - the new model writes and re-reads
         - missing ids raise a KeyError listing every missing id
        """
        log = SimpleLogger(level=LOG_LEVEL)
        bdf_filename = os.path.join(MODEL_PATH, 'sol_101_elements',
                                    'static_solid_shell_bar.bdf')
        bdf_filename_out = os.path.join(MODEL_PATH, 'sol_101_elements',
                                        'tmp_static_solid_shell_bar.vector_subset.bdf')
        model = read_bdf(bdf_filename, log=log)
        card_count0 = _card_count(model)

        eids = [6, 7, 8, 9, 10, 11]
        nids = [1, 2, 3, 4, 14, 15, 16, 17]
        kwargs = dict(nids=nids, eids=eids, pids=[4], mids=[1], cids=[1],
                      spc_ids=[2, 123456], load_ids=[10000, 123458])
        expected = {
            'GRID': 8, 'COORD': 2, 'CQUAD4': 2, 'CTRIA3': 4, 'PSHELL': 1, 'MAT1': 1,
            'SPCADD': 1, 'SPC1': 2, 'LOAD': 1, 'FORCE': 1,
        }
        for copy in [True, False]:
            new_model = extract_subset(model, copy=copy, **kwargs)
            assert _card_count(new_model) == expected, _card_count(new_model)
            assert _card_count(model) == card_count0
            assert np.array_equal(new_model.grid.node_id, nids)
            assert np.array_equal(new_model.coord.coord_id, [0, 1])
            assert (new_model.mat1 is model.mat1) is not copy
            assert new_model.cquad4 is not model.cquad4

            new_model.write_bdf(bdf_filename_out)
            model2 = read_bdf(bdf_filename_out, log=log, xref=False)
            assert _card_count(model2) == expected, _card_count(model2)
            os.remove(bdf_filename_out)

            new_model = extract_subset(model, copy=copy, remove_unreferenced=True,
                                       **kwargs)
            expected_removed = dict(expected)
            del expected_removed['SPC1'], expected_removed['FORCE']
            assert _card_count(new_model) == expected_removed, _card_count(new_model)

        with self.assertRaises(KeyError) as context:
            extract_subset(model, nids=[1, 999], eids=[6, 888], pids=[777])
        msg = str(context.exception)
        assert 'nids = [999]' in msg, msg
        assert 'eids = [888]' in msg, msg
        assert 'pids = [777]' in msg, msg

    def test_extract_subset_add_dependencies(self) -> None:
        """
        Checks add_dependencies=True on static_solid_shell_bar.bdf.

        Tests (exact, no tolerance):
         - shells only: the nodes, PSHELL, and MAT1 are added
         - every element: every node/property/material is added, it
           writes, and re-reads with the geometry check on
        """
        log = SimpleLogger(level=LOG_LEVEL)
        bdf_filename = os.path.join(MODEL_PATH, 'sol_101_elements',
                                    'static_solid_shell_bar.bdf')
        bdf_filename_out = os.path.join(MODEL_PATH, 'sol_101_elements',
                                        'tmp_static_solid_shell_bar.vector_deps.bdf')
        model = read_bdf(bdf_filename, log=log)

        new_model = extract_subset(model, eids=[6, 7, 8, 9, 10, 11],
                                   add_dependencies=True)
        assert np.array_equal(new_model.grid.node_id, [1, 2, 3, 4, 14, 15, 16, 17])
        assert _card_count(new_model) == {
            'GRID': 8, 'COORD': 1, 'CQUAD4': 2, 'CTRIA3': 4, 'PSHELL': 1, 'MAT1': 1}

        eids = np.hstack([card.element_id for card in model.element_cards if card.n])
        new_model = extract_subset(model, eids=eids, add_dependencies=True)
        count = _card_count(model)
        expected = {card_type: n for card_type, n in count.items()
                    if card_type not in {'SPC1', 'SPCADD', 'LOAD', 'FORCE'}}
        expected['COORD'] = 1  # coords 1-1000000 aren't used by the elements
        assert _card_count(new_model) == expected, _card_count(new_model)
        new_model.write_bdf(bdf_filename_out)
        read_bdf(bdf_filename_out, log=log)
        os.remove(bdf_filename_out)

    def test_extract_subset_remove_unreferenced(self) -> None:
        """
        Checks remove_unreferenced=True row by row on a model with
        every handled SPC/MPC/load type (nids=[1, 2, 3], eids=[1, 4]).

        Tests (exact, no tolerance):
         - node rows are kept when any node is kept (SPC1 with 1 of 2 nodes)
         - FORCE1 is judged by its node, not the G1/G2 direction nodes
         - SPC/SLOAD are stored one row per node, so they are filtered per node
         - element rows are kept when any element is kept (PLOAD4 1 THRU 2)
         - global rows (GRAV, LOAD, SPCADD, MPCADD, RFORCE NID=0) are kept
         - remove_unreferenced=False keeps everything
         - TEMP/SLOAD slicing keeps each row's nodes (regression)
        """
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        for nid in range(1, 9):
            model.add_grid(nid, [float(nid), 0., 0.])
        model.add_ctria3(1, 1, [1, 2, 3])
        model.add_ctria3(2, 1, [4, 5, 6])
        model.add_ctria3(3, 1, [6, 7, 8])
        model.add_cbar(4, 2, [1, 2], [0., 0., 1.], None)
        model.add_cbar(5, 2, [7, 8], [0., 0., 1.], None)
        model.add_pshell(1, mid1=1, t=0.1)
        model.add_pbar(2, 1, area=1.)
        model.add_mat1(1, 3e7, None, 0.3)

        sid = 10
        model.add_force(sid, 1, 1., [1., 0., 0.])  # kept
        model.add_force(sid, 7, 1., [1., 0., 0.])
        model.add_moment(sid, 8, 1., [1., 0., 0.])
        model.add_force1(sid, 1, 1., 7, 8)  # kept
        model.add_force1(sid, 7, 1., 1, 2)
        model.add_sload(sid, [5, 3], [1., 2.])  # node 3 kept
        model.add_sload(sid, [5], [1.])
        model.add_pload(sid, 1., [1, 2, 3])  # kept
        model.add_pload(sid, 1., [4, 5, 6])
        model.add_accel1(sid, 1., [0., 0., 1.], [7, 8])
        model.add_spcd(sid, [2], ['1'], [0.1])  # kept
        model.add_rforce(sid, 0, 1., [0., 0., 1.])  # kept (global)
        model.add_rforce(sid, 3, 1., [0., 0., 1.])  # kept
        model.add_rforce1(sid, 8, 1., -4, r123=[0., 0., 1.])
        model.add_pload4(sid, [1, 2], [1., None, None, None])  # kept
        model.add_pload4(sid, [2, 3], [1., None, None, None])
        model.add_pload2(sid, 1., [3])
        model.add_pload1(sid, 4, 'FZ', 'FR', 0., 1.)  # kept
        model.add_pload1(sid, 5, 'FZ', 'FR', 0., 1.)
        model.add_grav(sid, 1., [0., 0., 1.])  # kept
        model.add_temp(20, {3: 1., 8: 2.})  # kept
        model.add_temp(20, {7: 1.})
        model.add_load(30, 1., [1.], [sid])  # kept
        model.add_spc1(40, '123', [3, 4])  # kept
        model.add_spc1(40, '123', [4, 5])
        model.add_spc(40, [8, 2], ['1', '2'], [0., 0.])  # node 2 kept
        model.add_spcadd(41, [40])  # kept
        model.add_mpc(50, [2, 7], ['1', '1'], [1., -1.])  # kept
        model.add_mpc(50, [6, 7], ['1', '1'], [1., -1.])
        model.add_mpcadd(51, [50])  # kept
        model.setup()
        assert np.array_equal(model.temp.nnodes, [2, 1]), model.temp.nnodes
        assert np.array_equal(model.temp.node_id, [3, 8, 7]), model.temp.node_id

        kwargs = dict(nids=[1, 2, 3], eids=[1, 4], spc_ids=[40, 41], mpc_ids=[50, 51],
                      load_ids=[sid, 20, 30])
        geometry = {'GRID', 'COORD', 'CTRIA3', 'CBAR'}
        new_model = extract_subset(model, **kwargs)
        count = {key: n for key, n in _card_count(new_model).items() if key not in geometry}
        count0 = {key: n for key, n in _card_count(model).items()
                  if key not in geometry | {'PSHELL', 'PBAR', 'MAT1'}}
        assert count == count0, count

        new_model = extract_subset(model, remove_unreferenced=True, **kwargs)
        count = {key: n for key, n in _card_count(new_model).items() if key not in geometry}
        assert count == {
            'SPC': 1, 'SPC1': 1, 'SPCADD': 1, 'MPC': 1, 'MPCADD': 1, 'LOAD': 1,
            'FORCE': 1, 'FORCE1': 1, 'PLOAD': 1, 'PLOAD1': 1, 'PLOAD4': 1,
            'GRAV': 1, 'SLOAD': 1, 'TEMP': 1, 'SPCD': 1, 'RFORCE': 2}, count
        assert np.array_equal(new_model.force.node_id, [1])
        assert np.array_equal(new_model.force1.node_id, [1])
        assert np.array_equal(new_model.sload.nodes, [3])
        assert np.array_equal(new_model.spc.node_id, [2])
        assert np.array_equal(new_model.spc1.node_id, [3, 4])
        assert np.array_equal(new_model.mpc.node_id, [2, 7])
        assert np.array_equal(new_model.temp.node_id, [3, 8])
        assert np.array_equal(new_model.rforce.node_id, [0, 3])
        assert np.array_equal(new_model.pload1.element_id, [4])
        assert np.array_equal(new_model.pload4.element_ids, [1, 2])


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
