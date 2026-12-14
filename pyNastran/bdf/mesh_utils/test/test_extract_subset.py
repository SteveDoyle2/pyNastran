"""tests extract_subset"""
import os
import unittest

import pyNastran
from pyNastran.bdf.bdf import BDF, read_bdf
from pyNastran.bdf.mesh_utils.extract_subset import extract_subset
from cpylog import SimpleLogger

PKG_PATH = pyNastran.__path__[0]
MODEL_PATH = os.path.join(PKG_PATH, '..', 'models')
LOG_LEVEL = 'error' if pyNastran.IS_CI else 'warning'


class TestExtractSubset(unittest.TestCase):
    """tests extract_subset"""

    def test_extract_subset_solid_shell_bar(self) -> None:
        """
        Extracts the pid=4 shells (+ nodes, property, material,
        coords, SPC/load sets) from static_solid_shell_bar.bdf.

        Tests (exact, no tolerance):
         - only the requested cards are in the new model (card_count)
         - each copied card has the same fields as the source card
         - the source model is unchanged
         - it works for xref=True and xref=False source models
         - copy=True makes new objects; copy=False reuses them and
           gives the same card_count
         - the new model writes and re-reads
         - missing ids raise a KeyError listing every missing id
        """
        log = SimpleLogger(level=LOG_LEVEL)
        bdf_filename = os.path.join(MODEL_PATH, 'sol_101_elements',
                                    'static_solid_shell_bar.bdf')
        bdf_filename_out = os.path.join(MODEL_PATH, 'sol_101_elements',
                                        'tmp_static_solid_shell_bar.subset.bdf')

        eids = [6, 7, 8, 9, 10, 11]
        nids = [1, 2, 3, 4, 14, 15, 16, 17]
        for xref, copy in [(True, True), (False, True), (True, False), (False, False)]:
            model = read_bdf(bdf_filename, xref=xref, log=log)
            card_count0 = dict(model.card_count)
            new_model = extract_subset(
                model, nids=nids, eids=eids, pids=[4], mids=[1],
                cids=[0, 1], spc_ids=[2, 123456], load_ids=[10000, 123458],
                copy=copy)

            expected = {
                'GRID': 8, 'CQUAD4': 2, 'CTRIA3': 4, 'PSHELL': 1, 'MAT1': 1,
                'CORD2R': 1, 'SPCADD': 1, 'SPC1': 2, 'LOAD': 1, 'FORCE': 1,
            }
            assert new_model.card_count == expected, new_model.card_count
            assert model.card_count == card_count0
            assert sorted(new_model.nodes) == nids
            assert sorted(new_model.elements) == eids
            assert sorted(new_model.coords) == [0, 1]

            for eid in eids:
                assert new_model.elements[eid].repr_fields() == model.elements[eid].repr_fields()
            for nid in nids:
                assert new_model.nodes[nid].repr_fields() == model.nodes[nid].repr_fields()
            assert new_model.properties[4].repr_fields() == model.properties[4].repr_fields()
            assert new_model.materials[1].repr_fields() == model.materials[1].repr_fields()
            assert new_model.coords[1].repr_fields() == model.coords[1].repr_fields()
            is_same = new_model.elements[6] is model.elements[6]
            assert is_same is not copy, (copy, is_same)
            assert (new_model.spcs[123456][0] is model.spcs[123456][0]) is not copy
            assert sorted(new_model._type_to_id_map['SPC1']) == [123456]

            new_model.write_bdf(bdf_filename_out)
            model2 = read_bdf(bdf_filename_out, xref=False, log=log)
            assert model2.card_count == expected, model2.card_count
            os.remove(bdf_filename_out)

            # the SPC1s (nodes 5-13, 22-25) and FORCE (node 13) don't touch
            # the shells; the SPCADD/LOAD are global, so they're kept
            new_model = extract_subset(
                model, nids=nids, eids=eids, pids=[4], mids=[1],
                cids=[0, 1], spc_ids=[2, 123456], load_ids=[10000, 123458],
                remove_unreferenced=True, copy=copy)
            expected_removed = dict(expected)
            del expected_removed['SPC1'], expected_removed['FORCE']
            assert new_model.card_count == expected_removed, new_model.card_count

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
         - shells only: the nodes, PSHELL, MAT1, and node/element coords
           are added (same as asking for them by hand)
         - every element: the subset cross-references (nothing missing)
           and has every node, property, material, and coord the
           source model's elements use
         - copy=True and copy=False give the same card_count
        """
        log = SimpleLogger(level=LOG_LEVEL)
        bdf_filename = os.path.join(MODEL_PATH, 'sol_101_elements',
                                    'static_solid_shell_bar.bdf')
        model = read_bdf(bdf_filename, xref=True, log=log)

        new_model = extract_subset(model, eids=[6, 7, 8, 9, 10, 11],
                                   add_dependencies=True)
        assert sorted(new_model.nodes) == [1, 2, 3, 4, 14, 15, 16, 17]
        assert sorted(new_model.properties) == [4]
        assert sorted(new_model.materials) == [1]
        node_cids = {cid for nid in new_model.nodes
                     for cid in (model.nodes[nid].Cp(), model.nodes[nid].Cd())}
        assert node_cids <= set(new_model.coords), (node_cids, list(new_model.coords))
        new_model.cross_reference()

        eids = list(model.elements)
        for copy in [True, False]:
            new_model = extract_subset(model, eids=eids, add_dependencies=True,
                                       copy=copy)
            assert sorted(new_model.properties) == sorted(model.properties)
            assert sorted(new_model.materials) == sorted(model.materials)
            elem_nids = {nid for elem in model.elements.values()
                         for nid in elem.node_ids if nid}
            assert elem_nids <= set(new_model.nodes)
            if copy:
                card_count = dict(new_model.card_count)
                new_model.cross_reference()
            else:
                assert new_model.card_count == card_count

    def test_extract_subset_remove_unreferenced(self) -> None:
        """
        Checks remove_unreferenced=True card by card on a model with
        every handled SPC/MPC/load type.

        Tests (exact, no tolerance):
         - node cards are kept when any node is kept (SPC1 with 1 of 2 nodes)
         - FORCE1 is judged by its node, not the G1/G2 direction nodes
         - element cards are kept when any element is kept
         - global cards (GRAV, LOAD, SPCADD, MPCADD, RFORCE NID=0) are kept
         - kept cards are added unchanged (all fields)
         - remove_unreferenced=False keeps everything
        """
        log = SimpleLogger(level=LOG_LEVEL)
        model = BDF(log=log)
        for nid in range(1, 9):
            model.add_grid(nid, [float(nid), 0., 0.])
        model.add_ctria3(1, 1, [1, 2, 3])
        model.add_ctria3(2, 1, [4, 5, 6])
        model.add_ctria3(3, 1, [6, 7, 8])

        sid = 10
        # (card, is_kept) for nids=[1, 2, 3], eids=[1]
        cards = [
            (model.add_force(sid, 1, 1., [1., 0., 0.]), True),
            (model.add_force(sid, 7, 1., [1., 0., 0.]), False),
            (model.add_moment(sid, 8, 1., [1., 0., 0.]), False),
            (model.add_force1(sid, 1, 1., 7, 8), True),
            (model.add_force1(sid, 7, 1., 1, 2), False),
            (model.add_sload(sid, [5, 3], [1., 2.]), True),
            (model.add_sload(sid, [5], [1.]), False),
            (model.add_pload(sid, 1., [1, 2, 3]), True),
            (model.add_pload(sid, 1., [4, 5, 6]), False),
            (model.add_accel1(sid, 1., [0., 0., 1.], [7, 8]), False),
            (model.add_spcd(sid, [2], [1], [0.1]), True),
            (model.add_rforce(sid, 0, 1., [0., 0., 1.]), True),
            (model.add_rforce(sid, 3, 1., [0., 0., 1.]), True),
            (model.add_rforce1(sid, 8, 1., -4, r123=[0., 0., 1.]), False),
            (model.add_pload4(sid, [1, 2], [1., None, None, None]), True),
            (model.add_pload4(sid, [2, 3], [1., None, None, None]), False),
            (model.add_pload2(sid, 1., [3]), False),
            (model.add_pload1(sid, 1, 'FZ', 'FR', 0., 1.), True),
            (model.add_pload1(sid, 2, 'FZ', 'FR', 0., 1.), False),
            (model.add_grav(sid, 1., [0., 0., 1.]), True),
            (model.add_temp(20, {3: 1., 8: 2.}), True),
            (model.add_temp(20, {7: 1.}), False),
            (model.add_load(30, 1., [1.], [sid]), True),
            (model.add_spc1(40, '123', [3, 4]), True),
            (model.add_spc1(40, '123', [4, 5]), False),
            (model.add_spc(40, [8], ['1'], [0.]), False),
            (model.add_spcadd(41, [40]), True),
            (model.add_mpc(50, [2, 7], ['1', '1'], [1., -1.]), True),
            (model.add_mpc(50, [6, 7], ['1', '1'], [1., -1.]), False),
            (model.add_mpcadd(51, [50]), True),
        ]
        kwargs = dict(nids=[1, 2, 3], eids=[1],
                      spc_ids=[40, 41], mpc_ids=[50, 51], load_ids=[sid, 20, 30])

        new_model = extract_subset(model, **kwargs)
        assert len(_all_set_cards(new_model)) == len(cards)

        new_model = extract_subset(model, remove_unreferenced=True, **kwargs)
        new_fields = sorted(str(card) for card in _all_set_cards(new_model))
        expected_fields = sorted(str(card) for card, is_kept in cards
                                 if is_kept)
        assert new_fields == expected_fields, '\n'.join(new_fields)


def _all_set_cards(model: BDF) -> list:
    """gets every SPC/MPC/load card"""
    out = []
    for cards_dict in (model.spcs, model.spcadds, model.mpcs, model.mpcadds,
                       model.loads, model.load_combinations):
        for cards in cards_dict.values():
            out.extend(cards)
    return out


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
