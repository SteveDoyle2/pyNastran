"""tests vectorized extract_bodies / get_connected_bodies / get_free_node_ids"""
import os
import unittest

import numpy as np
from cpylog import SimpleLogger

import pyNastran
from pyNastran.bdfv.bdf import BDF
from pyNastran.bdfv.mesh_utils.extract_bodies import (
    IS_SCIPY,
    extract_bodies,
    get_connected_bodies,
    extract_bodies_from_connectivity,
    get_free_node_ids,
    _connected_components_numpy,
)
try:
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components as scipy_connected_components
except ImportError:  # pragma: no cover
    coo_matrix = None
    scipy_connected_components = None

LOG_LEVEL = 'error' if pyNastran.IS_CI else 'warning'

PKG_PATH = pyNastran.__path__[0]
MODEL_PATH = os.path.join(PKG_PATH, '..', 'models')


def _model() -> BDF:
    """empty vectorized model with basic properties"""
    log = SimpleLogger(level=LOG_LEVEL)
    model = BDF(log=log)
    model.add_mat1(1, 3.0e7, None, 0.3)
    model.add_prod(1, 1, A=1.0)
    model.add_pshell(2, mid1=1, t=0.1)
    model.add_pelas(3, 1000.)
    model.add_psolid(4, 1)
    model.add_pbar(5, 1, area=1.0, i1=1.0, i2=1.0, j=1.0)
    model.add_pbush(6, k=[100., 100., 100.], b=[], ge=[])
    return model


def _add_rods(model: BDF, nrods: int, nid0: int, eid0: int) -> None:
    """adds a chain of nrods CRODs starting at nid0/eid0"""
    for i in range(nrods + 1):
        model.add_grid(nid0 + i, [float(i), float(nid0), 0.])
    for i in range(nrods):
        model.add_crod(eid0 + i, 1, [nid0 + i, nid0 + i + 1])


def _body_ids(body_eids: dict[int, list[np.ndarray]]) -> list[tuple[list[int], list[int]]]:
    """converts the output to lists for easy comparison"""
    return [(elems.tolist(), rigids.tolist())
            for unused_ibody, (elems, rigids) in sorted(body_eids.items())]


class TestVectorExtractBodies(unittest.TestCase):
    """
    Tests vectorized extract_bodies / get_connected_bodies / get_free_node_ids.

    Everything is integer connectivity, so all checks are exact.
    """

    def test_extract_bodies_empty(self) -> None:
        """an empty model and a model with only nodes have no bodies"""
        model = _model()
        model.setup(run_geom_check=False)
        self.assertEqual(extract_bodies(model), {})
        self.assertEqual(get_connected_bodies(model), [])
        self.assertEqual(len(get_free_node_ids(model)), 0)

        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.setup(run_geom_check=False)
        self.assertEqual(extract_bodies(model), {})
        self.assertEqual(get_connected_bodies(model), [])
        self.assertEqual(get_free_node_ids(model).tolist(), [1, 2])

    def test_extract_bodies_single_mixed_mesh(self) -> None:
        """
        Single connected mesh combining shells (CQUAD4), solids (CHEXA +
        10-node zero-padded CTETRA), and bars (CBAR) -> 1 body.
        """
        model = _model()
        # HEXA on nodes 1-8
        nid = 1
        for z in [0., 1.]:
            for x, y in [(0., 0.), (1., 0.), (1., 1.), (0., 1.)]:
                model.add_grid(nid, [x, y, z])
                nid += 1
        model.add_chexa(10, 4, [1, 2, 3, 4, 5, 6, 7, 8])

        # CQUAD4 sharing nodes 2, 3 with the HEXA
        model.add_grid(9, [2., 0., 0.])
        model.add_grid(10, [2., 1., 0.])
        model.add_cquad4(20, 2, [2, 9, 10, 3])

        # 10-node CTETRA with zero-padded midside nodes sharing nodes 5, 6, 7
        model.add_grid(11, [0.5, 0.5, 2.])
        model.add_ctetra(30, 4, [5, 6, 7, 11, 0, 0, 0, 0, 0, 0])

        # CBAR attached to node 11
        model.add_grid(12, [0.5, 0.5, 3.])
        model.add_cbar(5, 5, [11, 12], x=[1., 0., 0.], g0=None)

        model.setup(run_geom_check=False)
        body_eids = extract_bodies(model)
        self.assertEqual(_body_ids(body_eids), [([5, 10, 20, 30], [])])
        elems, rigids = body_eids[0]
        self.assertEqual(elems.dtype, np.int64)
        self.assertEqual(rigids.dtype, np.int64)
        self.assertEqual(len(get_free_node_ids(model)), 0)

        bodies = get_connected_bodies(model)
        self.assertEqual(len(bodies), 1)
        self.assertEqual(bodies[0]['node_ids'].tolist(), list(range(1, 13)))
        self.assertEqual(bodies[0]['element_ids'].tolist(), [5, 10, 20, 30])
        self.assertEqual(bodies[0]['rigid_element_ids'].tolist(), [])

    def test_extract_bodies_many_islands(self) -> None:
        """5 disconnected rod chains -> 5 bodies sorted largest first"""
        model = _model()
        nrods_list = [1, 3, 2, 5, 4]
        for i, nrods in enumerate(nrods_list):
            _add_rods(model, nrods, nid0=100 * (i + 1), eid0=100 * (i + 1))
        model.setup(run_geom_check=False)

        body_eids = extract_bodies(model)
        self.assertEqual(len(body_eids), 5)

        expected = []
        for i, nrods in sorted(enumerate(nrods_list), key=lambda x: -x[1]):
            eid0 = 100 * (i + 1)
            expected.append((list(range(eid0, eid0 + nrods)), []))
        self.assertEqual(_body_ids(body_eids), expected)

        # every element is in exactly 1 body
        all_eids = np.hstack([elems for elems, unused_rigids in body_eids.values()])
        self.assertEqual(sorted(all_eids.tolist()), sorted(model.crod.element_id.tolist()))

    def test_extract_bodies_rigid_rbe2_rbe3_rbar_rrod_rbe1(self) -> None:
        """
        RBE2, RBE3, RBAR, RBAR1, RROD, RBE1 join disconnected islands;
        rigid ids may overlap element ids since they're returned separately.
        """
        model = _model()
        _add_rods(model, 2, nid0=1, eid0=1)    # nids 1-3
        _add_rods(model, 2, nid0=11, eid0=11)  # nids 11-13
        _add_rods(model, 2, nid0=21, eid0=21)  # nids 21-23
        _add_rods(model, 2, nid0=31, eid0=31)  # nids 31-33
        _add_rods(model, 2, nid0=41, eid0=41)  # nids 41-43
        _add_rods(model, 2, nid0=51, eid0=51)  # nids 51-53
        _add_rods(model, 2, nid0=61, eid0=61)  # nids 61-63
        model.setup(run_geom_check=False)
        self.assertEqual(len(extract_bodies(model)), 7)

        model.add_rbe2(1, 3, '123456', [11])                          # 1-11
        model.add_rbe3(2, 21, '123456', [1.0], ['123'], [[13, 12]])   # 11-21
        model.add_rbar(3, [23, 31], '123456', '', '', '123456')        # 21-31
        model.add_rbar1(4, [33, 41], '123456')                         # 31-41
        model.add_rrod(5, [43, 51], cma='1')                           # 41-51
        model.add_rbe1(6, [53], ['123456'], [61], ['123456'])          # 51-61
        model.setup(run_geom_check=False)

        body_eids = extract_bodies(model)
        self.assertEqual(_body_ids(body_eids), [
            ([1, 2, 11, 12, 21, 22, 31, 32, 41, 42, 51, 52, 61, 62],
             [1, 2, 3, 4, 5, 6]),
        ])

    def test_extract_bodies_rsscon(self) -> None:
        """RSSCON (GRID and ELEM types) join a shell to a solid"""
        for rigid_type in ['GRID', 'ELEM']:
            model = _model()
            nid = 1
            for z in [0., 1.]:
                for x, y in [(0., 0.), (1., 0.), (1., 1.), (0., 1.)]:
                    model.add_grid(nid, [x, y, z])
                    nid += 1
            model.add_chexa(1, 4, [1, 2, 3, 4, 5, 6, 7, 8])
            model.add_grid(11, [2., 0., 0.])
            model.add_grid(12, [2., 1., 0.])
            model.add_grid(13, [3., 1., 0.])
            model.add_grid(14, [3., 0., 0.])
            model.add_cquad4(2, 2, [11, 12, 13, 14])
            model.setup(run_geom_check=False)
            self.assertEqual(len(extract_bodies(model)), 2)

            if rigid_type == 'GRID':
                model.add_rsscon(7, 'GRID', shell_grids=[11],
                                 a_solid_grids=[2], b_solid_grids=[6])
            else:
                model.add_rsscon(7, 'ELEM', shell_eid=2, solid_eid=1)
            model.setup(run_geom_check=False)
            self.assertEqual(_body_ids(extract_bodies(model)), [([1, 2], [7])],
                             msg=rigid_type)

    def test_extract_bodies_mpc_and_mpcadd(self) -> None:
        """
        MPC / MPCADD join bodies:
         - mpc_id=None ignores MPCs
         - mpc_id=0 uses all sets
         - mpc_id>0 uses that MPC or MPCADD set (including nested MPCADD)
        """
        model = _model()
        _add_rods(model, 1, nid0=1, eid0=1)
        _add_rods(model, 1, nid0=11, eid0=11)
        _add_rods(model, 1, nid0=21, eid0=21)
        model.add_mpc(100, [2, 11], [1, 1], [1., -1.])
        model.add_mpc(200, [12, 21], [1, 1], [1., -1.])
        model.add_mpcadd(300, [100, 200])
        model.add_mpcadd(400, [300])
        model.setup(run_geom_check=False)

        self.assertEqual(len(extract_bodies(model, mpc_id=None)), 3)
        self.assertEqual(len(extract_bodies(model, mpc_id=0)), 1)
        self.assertEqual(len(extract_bodies(model)), 1)
        self.assertEqual(_body_ids(extract_bodies(model, mpc_id=100)),
                         [([1, 11], []), ([21], [])])
        self.assertEqual(_body_ids(extract_bodies(model, mpc_id=200)),
                         [([11, 21], []), ([1], [])])
        self.assertEqual(_body_ids(extract_bodies(model, mpc_id=300)),
                         [([1, 11, 21], [])])
        self.assertEqual(_body_ids(extract_bodies(model, mpc_id=400)),
                         [([1, 11, 21], [])])
        # non-existent mpc_id leaves bodies unconnected
        self.assertEqual(len(extract_bodies(model, mpc_id=999)), 3)

    def test_grounded_elements_do_not_connect_bodies(self) -> None:
        """
        Grounded CELAS2 / CBUSH / CELAS3 (with node 0) must NOT spuriously
        connect separate bodies through ground node 0.
        """
        model = _model()
        _add_rods(model, 2, nid0=1, eid0=1)    # nids 1-3, eids 1-2
        _add_rods(model, 2, nid0=11, eid0=11)  # nids 11-13, eids 11-12
        _add_rods(model, 1, nid0=21, eid0=21)  # nids 21-22, eid 21

        # Ground each island with CELAS2 and CBUSH referencing node 0
        model.add_celas2(101, 1000., [1, 0], c1=1, c2=0)
        model.add_celas2(102, 1000., [0, 11], c1=0, c2=1)
        model.add_cbush(103, 6, [3, 0], x=[0., 0., 1.], g0=None)
        model.add_cbush(104, 6, [13, 0], x=[0., 0., 1.], g0=None)
        model.add_cbush(105, 6, [21, 0], x=[0., 0., 1.], g0=None)
        model.setup(run_geom_check=False)

        body_eids = extract_bodies(model)
        self.assertEqual(len(body_eids), 3)
        self.assertEqual(_body_ids(body_eids), [
            ([1, 2, 101, 103], []),
            ([11, 12, 102, 104], []),
            ([21, 105], []),
        ])

    def test_masses_conm2_and_cmass(self) -> None:
        """
        CONM2 (single-node) and CMASS2 (2-node or grounded) are handled
        cleanly with include_masses=True and skipped with include_masses=False.
        """
        model = _model()
        _add_rods(model, 1, nid0=1, eid0=1)    # nids 1-2, eid 1
        _add_rods(model, 1, nid0=11, eid0=11)  # nids 11-12, eid 11
        model.add_grid(30, [5., 0., 0.])
        model.add_conm2(50, 2, 1.5)             # attached to body 1
        model.add_conm2(51, 30, 2.0)            # standalone single-node mass
        model.add_cmass2(52, 0.5, [2, 11], 1, 1)  # joins body 1 and body 2
        model.setup(run_geom_check=False)

        body_eids = extract_bodies(model, include_masses=True)
        self.assertEqual(_body_ids(body_eids), [
            ([1, 11, 50, 52], []),
            ([51], []),
        ])

        body_eids_no_mass = extract_bodies(model, include_masses=False)
        self.assertEqual(_body_ids(body_eids_no_mass), [
            ([1], []),
            ([11], []),
        ])

    def test_extract_bodies_spoints_and_epoints(self) -> None:
        """SPOINT/EPOINT connectivity, grounded springs, and implicit SPOINTs"""
        model = _model()
        model.add_spoint([1, 2, 3])
        model.add_epoint([4])
        model.add_celas2(1, 1000., [1, 2], c1=0, c2=0)
        model.add_celas2(2, 1000., [3, 0], c1=0, c2=0)
        model.add_celas3(3, 3, [4, 0])
        model.add_celas3(4, 3, [101, 102])  # implicit SPOINTs
        model.setup(run_geom_check=False)

        body_eids = extract_bodies(model)
        self.assertEqual(_body_ids(body_eids), [
            ([1], []), ([4], []), ([2], []), ([3], []),
        ])
        self.assertEqual(len(get_free_node_ids(model)), 0)

    def test_extract_bodies_element_ids(self) -> None:
        """element_ids limits edges to the requested elements/rigid elements"""
        model = _model()
        _add_rods(model, 3, nid0=1, eid0=1)     # eids 1-3, nids 1-4
        _add_rods(model, 2, nid0=11, eid0=11)   # eids 11-12, nids 11-13
        model.add_rbe2(101, 4, '123456', [11])  # joins the chains
        model.setup(run_geom_check=False)

        self.assertEqual(_body_ids(extract_bodies(model)), [
            ([1, 2, 3, 11, 12], [101]),
        ])

        body_eids = extract_bodies(model, element_ids=[1, 3, 11, 12, 101, 999])
        self.assertEqual(_body_ids(body_eids), [
            ([3, 11, 12], [101]),
            ([1], []),
        ])

        body_eids = extract_bodies(model, element_ids=np.array([1, 2, 3, 11, 12]))
        self.assertEqual(_body_ids(body_eids), [
            ([1, 2, 3], []),
            ([11, 12], []),
        ])
        self.assertEqual(extract_bodies(model, element_ids=[]), {})

    def test_extract_bodies_from_connectivity(self) -> None:
        """connectivity alone gives the same bodies as the BDF"""
        element_node_ids = {
            1: [1, 2],
            2: [2, 3],
            3: [3, 4, None, 0],
            11: [11, 12],
            12: [12, 13],
            21: [21, 22],
            31: [31, 32],
        }
        body_eids = extract_bodies_from_connectivity(
            element_node_ids, {101: [4, 11]}, [[22, 31]])
        self.assertEqual(_body_ids(body_eids), [
            ([1, 2, 3, 11, 12], [101]),
            ([21, 31], []),
        ])
        self.assertEqual(len(extract_bodies_from_connectivity(element_node_ids)), 4)
        self.assertEqual(extract_bodies_from_connectivity({}), {})

    def test_get_free_node_ids(self) -> None:
        """free nodes: unreferenced GRIDs, CONM2-only GRIDs, MPC-only GRIDs"""
        model = _model()
        _add_rods(model, 2, nid0=1, eid0=1)
        model.add_grid(10, [0., 0., 0.])
        model.add_grid(11, [0., 0., 0.])
        model.add_grid(12, [0., 0., 0.])
        model.add_conm2(100, 11, 1.0)
        model.add_mpc(1, [3, 12], [1, 1], [1., -1.])
        model.setup(run_geom_check=False)

        self.assertEqual(get_free_node_ids(model).tolist(), [10, 11])
        self.assertEqual(get_free_node_ids(model, include_masses=True).tolist(), [10])
        self.assertEqual(get_free_node_ids(model, mpc_id=None).tolist(), [10, 11, 12])

    def test_extract_bodies_large_ids(self) -> None:
        """element and node ids beyond int32 don't overflow"""
        model = _model()
        model.idtype = 'int64'
        eid = 80_000_000_603
        nid1 = 80_000_000_001
        nid2 = 80_000_000_002
        model.add_grid(nid1, [0., 0., 0.])
        model.add_grid(nid2, [1., 0., 0.])
        model.add_crod(eid, 1, [nid1, nid2])
        model.setup(run_geom_check=False)

        body_eids = extract_bodies(model)
        self.assertEqual(_body_ids(body_eids), [([eid], [])])

    def test_extract_bodies_file(self) -> None:
        """read from a file: cbar_orientation.bdf is 8 unconnected bars"""
        bdf_filename = os.path.join(MODEL_PATH, 'unit', 'bars', 'cbar_orientation.bdf')
        body_eids = extract_bodies(bdf_filename)
        self.assertEqual(len(body_eids), 8)
        for elems, rigids in body_eids.values():
            self.assertEqual(len(elems), 1)
            self.assertEqual(len(rigids), 0)
        self.assertEqual(len(get_free_node_ids(bdf_filename)), 0)

    def test_connected_components_numpy_fallback(self) -> None:
        """
        Tests the pure-NumPy connected components fallback directly,
        and verifies exact agreement with scipy when scipy is installed.
        """
        empty = np.zeros(0, dtype='int64')
        self.assertTrue(np.array_equal(_connected_components_numpy(3, empty, empty), [0, 1, 2]))

        # reverse chain 4-3-2-1-0
        irow = np.array([4, 3, 2, 1], dtype='int64')
        icol = np.array([3, 2, 1, 0], dtype='int64')
        self.assertTrue(np.array_equal(_connected_components_numpy(5, irow, icol), [0] * 5))

        # bodies {0, 3} and {1, 2, 4}; node 5 is free
        irow = np.array([3, 4, 2], dtype='int64')
        icol = np.array([0, 2, 1], dtype='int64')
        labels = _connected_components_numpy(6, irow, icol)
        self.assertTrue(np.array_equal(labels, [0, 1, 1, 0, 1, 2]))

        if not IS_SCIPY or coo_matrix is None:
            return
        rng = np.random.default_rng(42)
        for unused_i in range(50):
            nnodes = int(rng.integers(1, 200))
            nedges = int(rng.integers(0, 2 * nnodes))
            irow = rng.integers(0, nnodes, nedges)
            icol = rng.integers(0, nnodes, nedges)
            graph = coo_matrix((np.ones(nedges), (irow, icol)), shape=(nnodes, nnodes))
            unused_n, expected = scipy_connected_components(graph, directed=False)
            labels = _connected_components_numpy(nnodes, irow, icol)
            self.assertTrue(np.array_equal(labels, expected))


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
