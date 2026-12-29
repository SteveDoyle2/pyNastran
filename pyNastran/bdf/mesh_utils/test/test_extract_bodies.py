"""tests extract_bodies / get_free_node_ids"""
import os
import unittest

import numpy as np
from cpylog import SimpleLogger

import pyNastran
from pyNastran.bdf.bdf import BDF
from pyNastran.bdf.mesh_utils.extract_bodies import (
    extract_bodies, extract_bodies_from_connectivity,
    get_connected_bodies, get_free_node_ids,
    _connected_components_numpy)
try:
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
except ImportError:  # minimal no-scipy install
    coo_matrix = None

# quiet on CI; show warnings when running locally
LOG_LEVEL = 'error' if pyNastran.IS_CI else 'warning'

PKG_PATH = pyNastran.__path__[0]
MODEL_PATH = os.path.join(PKG_PATH, '..', 'models')


def _model() -> BDF:
    """empty model with a rod property"""
    log = SimpleLogger(level=LOG_LEVEL)
    model = BDF(log=log)
    model.add_mat1(1, 3.0e7, None, 0.3)
    model.add_prod(1, 1, A=1.0)
    model.add_pshell(2, mid1=1, t=0.1)
    model.add_pelas(3, 1000.)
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


class TestExtractBodies(unittest.TestCase):
    """
    Tests extract_bodies/get_free_node_ids

    Everything is integer connectivity, so all checks are exact
    (no tolerances).
    """

    def test_extract_bodies_empty(self):
        """an empty model and a model with only nodes have no bodies"""
        model = _model()
        self.assertEqual(extract_bodies(model), {})
        self.assertEqual(len(get_free_node_ids(model)), 0)

        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        self.assertEqual(extract_bodies(model), {})
        self.assertEqual(get_free_node_ids(model).tolist(), [1, 2])

    def test_extract_bodies_single(self):
        """a CQUAD4 + CROD sharing a node is 1 body; outputs are sorted int64"""
        model = _model()
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_grid(3, [1., 1., 0.])
        model.add_grid(4, [0., 1., 0.])
        model.add_grid(5, [2., 0., 0.])
        model.add_cquad4(20, 2, [1, 2, 3, 4])
        model.add_crod(10, 1, [2, 5])
        body_eids = extract_bodies(model)
        self.assertEqual(_body_ids(body_eids), [([10, 20], [])])
        elems, rigids = body_eids[0]
        self.assertEqual(elems.dtype, np.int64)
        self.assertEqual(rigids.dtype, np.int64)
        self.assertEqual(len(get_free_node_ids(model)), 0)

    def test_extract_bodies_many(self):
        """
        5 disconnected rod chains (the original code stopped after 1 body
        and errored above 4); bodies are sorted largest first
        """
        model = _model()
        nrods_list = [1, 3, 2, 5, 4]
        for i, nrods in enumerate(nrods_list):
            _add_rods(model, nrods, nid0=100 * (i + 1), eid0=100 * (i + 1))
        body_eids = extract_bodies(model)
        self.assertEqual(len(body_eids), 5)

        expected = []
        for i, nrods in sorted(enumerate(nrods_list), key=lambda x: -x[1]):
            eid0 = 100 * (i + 1)
            expected.append((list(range(eid0, eid0 + nrods)), []))
        self.assertEqual(_body_ids(body_eids), expected)

        # every element is in exactly 1 body
        all_eids = np.hstack([elems for elems, unused_rigids in body_eids.values()])
        self.assertEqual(sorted(all_eids.tolist()), sorted(model.elements))

    def test_extract_bodies_rigid(self):
        """
        RBE2/RBE3/RBAR/RROD join bodies; rigid ids may overlap element
        ids since they're returned separately
        """
        model = _model()
        _add_rods(model, 2, nid0=1, eid0=1)    # nids 1-3
        _add_rods(model, 2, nid0=11, eid0=11)  # nids 11-13
        _add_rods(model, 2, nid0=21, eid0=21)  # nids 21-23
        _add_rods(model, 2, nid0=31, eid0=31)  # nids 31-33
        _add_rods(model, 2, nid0=41, eid0=41)  # nids 41-43
        self.assertEqual(len(extract_bodies(model)), 5)

        model.add_rbe2(1, 3, '123456', [11])                         # 1-11
        model.add_rbe3(2, 21, '123456', [1.0], ['123'], [[13, 12]])  # 11-21
        model.add_rbar(3, [23, 31], '123456', '', '', '123456')       # 21-31
        body_eids = extract_bodies(model)
        self.assertEqual(_body_ids(body_eids), [
            ([1, 2, 11, 12, 21, 22, 31, 32], [1, 2, 3]),
            ([41, 42], []),
        ])

        model.add_rrod(4, [33, 41], cma='1')
        body_eids = extract_bodies(model)
        self.assertEqual(_body_ids(body_eids), [
            ([1, 2, 11, 12, 21, 22, 31, 32, 41, 42], [1, 2, 3, 4]),
        ])

    def test_extract_bodies_element_ids(self):
        """
        element_ids limits the edges to those elements/rigid elements:
        hiding the middle rod of a chain splits it; hiding the RBE2 that
        joins two chains splits them; unknown ids are ignored
        """
        model = _model()
        _add_rods(model, 3, nid0=1, eid0=1)     # eids 1-3, nids 1-4
        _add_rods(model, 2, nid0=11, eid0=11)   # eids 11-12, nids 11-13
        model.add_rbe2(101, 4, '123456', [11])  # joins the chains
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

    def test_extract_bodies_from_connectivity(self):
        """
        connectivity alone gives the same bodies as the BDF: rods, an
        RBE2 joining two chains, an MPC joining a third; None/0 skipped
        """
        model = _model()
        _add_rods(model, 3, nid0=1, eid0=1)     # eids 1-3, nids 1-4
        _add_rods(model, 2, nid0=11, eid0=11)   # eids 11-12, nids 11-13
        _add_rods(model, 1, nid0=21, eid0=21)   # eid 21, nids 21-22
        _add_rods(model, 1, nid0=31, eid0=31)   # eid 31, nids 31-32
        model.add_rbe2(101, 4, '123456', [11])
        model.add_mpc(1, [22, 31], [1, 1], [1., -1.])
        expected = _body_ids(extract_bodies(model))
        self.assertEqual(expected, [
            ([1, 2, 3, 11, 12], [101]),
            ([21, 31], []),
        ])

        element_node_ids = {eid: elem.node_ids for eid, elem in model.elements.items()}
        element_node_ids[3] = [3, 4, None, 0]
        body_eids = extract_bodies_from_connectivity(
            element_node_ids, {101: [4, 11]}, [[22, 31]])
        self.assertEqual(_body_ids(body_eids), expected)

        body_eids = extract_bodies_from_connectivity(element_node_ids)
        self.assertEqual(len(body_eids), 4)
        self.assertEqual(extract_bodies_from_connectivity({}), {})

    def test_extract_bodies_rigid_only(self):
        """a body made of only rigid elements is still a body"""
        model = _model()
        _add_rods(model, 1, nid0=1, eid0=1)
        model.add_grid(11, [0., 0., 0.])
        model.add_grid(12, [1., 0., 0.])
        model.add_rbe2(5, 11, '123456', [12])
        self.assertEqual(_body_ids(extract_bodies(model)), [([1], []), ([], [5])])

    def test_extract_bodies_rsscon(self):
        """RSSCON (GRID and ELEM types) join a shell to a solid"""
        for rigid_type in ['GRID', 'ELEM']:
            model = _model()
            model.add_psolid(4, 1)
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
            self.assertEqual(len(extract_bodies(model)), 2)

            if rigid_type == 'GRID':
                model.add_rsscon(7, 'GRID', shell_grids=[11],
                                 a_solid_grids=[2], b_solid_grids=[6])
            else:
                model.add_rsscon(7, 'ELEM', shell_eid=2, solid_eid=1)
            self.assertEqual(_body_ids(extract_bodies(model)), [([1, 2], [7])],
                             msg=rigid_type)

    def test_extract_bodies_mpc(self):
        """
        MPCs join bodies:
         - mpc_id=None ignores MPCs
         - mpc_id=0 uses all sets
         - mpc_id>0 uses that MPC/MPCADD set
        """
        model = _model()
        _add_rods(model, 1, nid0=1, eid0=1)
        _add_rods(model, 1, nid0=11, eid0=11)
        _add_rods(model, 1, nid0=21, eid0=21)
        model.add_mpc(100, [2, 11], [1, 1], [1., -1.])
        model.add_mpc(200, [12, 21], [1, 1], [1., -1.])
        model.add_mpcadd(300, [100, 200])

        self.assertEqual(len(extract_bodies(model, mpc_id=None)), 3)
        self.assertEqual(len(extract_bodies(model, mpc_id=0)), 1)
        self.assertEqual(len(extract_bodies(model)), 1)
        self.assertEqual(_body_ids(extract_bodies(model, mpc_id=100)),
                         [([1, 11], []), ([21], [])])
        self.assertEqual(_body_ids(extract_bodies(model, mpc_id=200)),
                         [([11, 21], []), ([1], [])])
        self.assertEqual(len(extract_bodies(model, mpc_id=300)), 1)

    def test_extract_bodies_spoints(self):
        """
        SPOINT/EPOINT connectivity with CELAS2/CELAS3; grounded springs;
        CELAS3 implicit SPOINTs that aren't defined
        """
        model = _model()
        model.add_spoint([1, 2, 3])
        model.add_epoint([4])
        model.add_celas2(1, 1000., [1, 0, 2, 0])     # 1-2
        model.add_celas2(2, 1000., [3, 0, 0, 0])     # 3 to ground
        model.add_celas3(3, 3, [4, 0])               # 4 to ground
        model.add_celas3(4, 3, [101, 102])           # implicit SPOINTs
        body_eids = extract_bodies(model)
        self.assertEqual(_body_ids(body_eids), [([1], []), ([4], []), ([2], []), ([3], [])])
        self.assertEqual(len(get_free_node_ids(model)), 0)

    def test_extract_bodies_large_ids(self):
        """element ids beyond int32 don't overflow"""
        model = _model()
        eid = 80_000_000_603
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.])
        model.add_crod(eid, 1, [1, 2])
        body_eids = extract_bodies(model)
        self.assertEqual(_body_ids(body_eids), [([eid], [])])

    def test_get_free_node_ids(self):
        """
        free nodes: unreferenced GRIDs and GRIDs with only a CONM2;
        nodes on an MPC aren't free (unless mpc_id=None)
        """
        model = _model()
        _add_rods(model, 2, nid0=1, eid0=1)
        model.add_grid(10, [0., 0., 0.])
        model.add_grid(11, [0., 0., 0.])
        model.add_grid(12, [0., 0., 0.])
        model.add_conm2(100, 11, 1.0)
        model.add_mpc(1, [3, 12], [1, 1], [1., -1.])
        self.assertEqual(get_free_node_ids(model).tolist(), [10, 11])
        self.assertEqual(get_free_node_ids(model, include_masses=True).tolist(), [10])
        self.assertEqual(get_free_node_ids(model, mpc_id=None).tolist(), [10, 11, 12])
        self.assertEqual(get_free_node_ids(model, mpc_id=None, include_masses=True).tolist(),
                         [10, 12])
        self.assertEqual(len(extract_bodies(model)), 1)
        self.assertEqual(len(extract_bodies(model, include_masses=True)), 2)

    def test_get_connected_bodies(self):
        """get_connected_bodies returns sorted per-body dicts, largest first"""
        model = _model()
        self.assertEqual(get_connected_bodies(model), [])

        model.add_grid(99, [0., 0., 0.])
        self.assertEqual(get_connected_bodies(model), [])

        # Body A: 3 rods (nids 1-4, eids 1-3) + RBE2 to nid 5 (rigid eid 50)
        _add_rods(model, 3, nid0=1, eid0=1)
        model.add_grid(5, [4., 1., 0.])
        model.add_rbe2(50, 4, '123456', [5])

        # Body B: 1 rod (nids 11-12, eid 11) + MPC to nid 13
        _add_rods(model, 1, nid0=11, eid0=11)
        model.add_grid(13, [2., 11., 0.])
        model.add_mpc(1, [12, 13], [1, 1], [1., -1.])

        # Standalone CONM2 on nid 20
        model.add_grid(20, [0., 20., 0.])
        model.add_conm2(200, 20, 1.5)

        bodies = get_connected_bodies(model)
        self.assertEqual(len(bodies), 3)
        self.assertEqual(bodies[0]['node_ids'].tolist(), [1, 2, 3, 4, 5])
        self.assertEqual(bodies[0]['element_ids'].tolist(), [1, 2, 3])
        self.assertEqual(bodies[0]['rigid_element_ids'].tolist(), [50])
        self.assertEqual(bodies[1]['node_ids'].tolist(), [11, 12, 13])
        self.assertEqual(bodies[1]['element_ids'].tolist(), [11])
        self.assertEqual(bodies[1]['rigid_element_ids'].tolist(), [])
        self.assertEqual(bodies[2]['node_ids'].tolist(), [20])
        self.assertEqual(bodies[2]['element_ids'].tolist(), [200])
        self.assertEqual(bodies[2]['rigid_element_ids'].tolist(), [])
        for body in bodies:
            for key in ('node_ids', 'element_ids', 'rigid_element_ids'):
                self.assertEqual(body[key].dtype, np.int64)

        # include_masses=False drops the standalone CONM2 body
        bodies_no_mass = get_connected_bodies(model, include_masses=False)
        self.assertEqual(len(bodies_no_mass), 2)
        self.assertEqual(bodies_no_mass[0]['node_ids'].tolist(), [1, 2, 3, 4, 5])
        self.assertEqual(bodies_no_mass[1]['node_ids'].tolist(), [11, 12, 13])

        # mpc_id=None drops nid 13 from Body B
        bodies_no_mpc = get_connected_bodies(model, mpc_id=None, include_masses=False)
        self.assertEqual(bodies_no_mpc[1]['node_ids'].tolist(), [11, 12])

        # element_ids filter
        bodies_sub = get_connected_bodies(model, element_ids=[1, 11, 200])
        self.assertEqual([b['element_ids'].tolist() for b in bodies_sub],
                         [[11], [1], [200]])

    def test_grounded_elements_do_not_connect_bodies(self):
        """
        Grounded CELAS2, CBUSH, and CMASS2 (node 0 / None) must never
        spuriously connect separate bodies through node 0.
        """
        model = _model()
        model.add_pbush(5, k=[100., 100., 100.])

        _add_rods(model, 2, nid0=1, eid0=1)    # nids 1-3, eids 1-2
        _add_rods(model, 1, nid0=11, eid0=11)  # nids 11-12, eid 11

        # Grounded springs, bushes, and scalar masses on both bodies
        model.add_celas2(101, 1000., [1, 0], c1=1, c2=0)
        model.add_celas2(102, 1000., [11, 0], c1=1, c2=0)
        model.add_cbush(201, 5, [2, 0], [0., 1., 0.], None)
        model.add_cbush(202, 5, [12, None], [0., 1., 0.], None)
        model.add_cmass2(301, 2.0, [3, 0], c1=1, c2=0)
        model.add_cmass2(302, 2.0, [12, 0], c1=1, c2=0)

        body_eids = extract_bodies(model)
        self.assertEqual(_body_ids(body_eids), [
            ([1, 2, 101, 201], []),
            ([11, 102, 202], []),
        ])

        bodies = get_connected_bodies(model, include_masses=True)
        self.assertEqual(len(bodies), 2)
        self.assertEqual(bodies[0]['node_ids'].tolist(), [1, 2, 3])
        self.assertEqual(bodies[0]['element_ids'].tolist(), [1, 2, 101, 201, 301])
        self.assertEqual(bodies[1]['node_ids'].tolist(), [11, 12])
        self.assertEqual(bodies[1]['element_ids'].tolist(), [11, 102, 202, 302])
        for body in bodies:
            self.assertNotIn(0, body['node_ids'])
        self.assertEqual(len(get_free_node_ids(model, include_masses=True)), 0)

    def test_extract_bodies_file(self):
        """read from a file: cbar_orientation.bdf is 8 unconnected bars"""
        bdf_filename = os.path.join(MODEL_PATH, 'unit', 'bars', 'cbar_orientation.bdf')
        body_eids = extract_bodies(bdf_filename)
        self.assertEqual(len(body_eids), 8)
        for elems, rigids in body_eids.values():
            self.assertEqual(len(elems), 1)
            self.assertEqual(len(rigids), 0)
        self.assertEqual(len(get_free_node_ids(bdf_filename)), 0)

    def test_connected_components_numpy(self) -> None:
        """
        Tests the numpy-only connected components (used without scipy).

        Tests
        -----
        - hand-built graphs (no edges, chain in reverse order, two bodies)
          give the exact expected labels
        - 50 random graphs (up to 200 nodes) give exactly the same labels
          as scipy.sparse.csgraph.connected_components (if scipy is installed)

        Tolerances: none (integer labels must match exactly)
        """
        empty = np.zeros(0, dtype='int64')
        assert np.array_equal(_connected_components_numpy(3, empty, empty), [0, 1, 2])

        # chain 4-3-2-1-0 given high-to-low, so labels need several passes
        irow = np.array([4, 3, 2, 1])
        icol = np.array([3, 2, 1, 0])
        assert np.array_equal(_connected_components_numpy(5, irow, icol), [0] * 5)

        # bodies {0, 3} and {1, 2, 4}; node 5 is free
        irow = np.array([3, 4, 2])
        icol = np.array([0, 2, 1])
        labels = _connected_components_numpy(6, irow, icol)
        assert np.array_equal(labels, [0, 1, 1, 0, 1, 2]), labels

        if coo_matrix is None:
            return
        rng = np.random.default_rng(42)
        for unused_i in range(50):
            nnodes = int(rng.integers(1, 200))
            nedges = int(rng.integers(0, 2 * nnodes))
            irow = rng.integers(0, nnodes, nedges)
            icol = rng.integers(0, nnodes, nedges)
            graph = coo_matrix((np.ones(nedges), (irow, icol)), shape=(nnodes, nnodes))
            unused_n, expected = connected_components(graph, directed=False)
            labels = _connected_components_numpy(nnodes, irow, icol)
            assert np.array_equal(labels, expected), (nnodes, nedges)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
