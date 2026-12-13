"""
Renumbers a small mixed-element deck by setting the ids on the cross-referenced
objects (eid/pid/mid/cid/nid), writes it, reads it back and checks that the
references followed the renumbering.

The deck is built in memory (it used to be read from ``before.bdf`` with a path
relative to the current directory, so the module only ran from this folder and
broke pytest collection from the repository root).
"""
import unittest
from io import StringIO

import numpy as np
from cpylog import SimpleLogger

from pyNastran.bdf.bdf import BDF, read_bdf
from pyNastran.bdf.mesh_utils.bdf_renumber import bdf_renumber
from pyNastran.bdf.mesh_utils.mass_properties import mass_properties


def build_renumber_model(log: SimpleLogger) -> BDF:
    """
    A mixed-element deck that exercises every id type the renumbering touches.

    * CORD2R 4: GRID CP=4 and CD=4
    * MAT1 1 (isotropic) / MAT8 2 (orthotropic), both with density
    * PSHELL/CQUAD4 (MAT8), PSOLID/CPENTA, PBAR/CBAR, PBEAM/CBEAM (x vector),
      PCOMP/CTRIA3
    * RBE2 and RBE3

    Ids are deliberately not 1..n in element order (CQUAD4 5-7, CPENTA 1, CBAR 2,
    CBEAM 3, CTRIA3 9, RBE3 4, RBE2 8) so a renumbered reference that points to
    the wrong card is detectable.
    """
    model = BDF(log=log)
    model.add_cord2r(4, [5., 7., 3.], [5.342026, 6.530154, 3.813798],
                     [5.925417, 7.318796, 2.795126])
    xyz = [
        [2392.082, -428.685, 884.3833],
        [2391.85, -428.977, 884.8707],
        [2392.692, -429.126, 885.182],
        [2391.972, -428.824, 884.6146],
        [2392.05, -427.982, 884.8039],
        [2391.819, -428.288, 885.2829],
        [2392.661, -428.436, 885.5941],
        [2391.941, -428.127, 885.0312],
    ]
    for nid, xyzi in enumerate(xyz, start=1):
        model.add_grid(nid, xyzi, cp=4, cd=4)

    model.add_mat1(1, 1.0e7, None, 0.33, rho=0.1)
    model.add_mat8(2, 1.0e5, 1.0e6, 0.3, g12=1000., g1z=1.0e4, g2z=1000., rho=0.1)

    model.add_pshell(1, mid1=2, t=0.1, mid2=2, mid3=2)
    model.add_cquad4(5, 1, [2, 6, 7, 3])
    model.add_cquad4(6, 1, [2, 4, 8, 6])
    model.add_cquad4(7, 1, [4, 1, 5, 8])

    model.add_psolid(2, 1)
    model.add_cpenta(1, 2, [2, 3, 4, 6, 7, 8])

    model.add_pbar(3, 1, A=0.0314159, i1=7.854e-5, i2=7.854e-5, j=1.5695e-4)
    model.add_cbar(2, 3, [1, 3], [0.3187958, 0.8231729, -0.469846], None)

    model.add_pbeam(4, 1, [0.], ['YES'], [0.125664], [0.0012566], [0.0012566],
                    [0.], [0.0025112])
    model.add_cbeam(3, 4, [1, 7], [0.3187958, 0.8231729, -0.469846], None)

    model.add_pcomp(5, [1, 1], [0.1, 0.1], thetas=[0., 45.])
    model.add_ctria3(9, 5, [3, 1, 7])

    model.add_rbe3(4, 6, '123', [1.], ['123'], [[8, 4]])
    model.add_rbe2(8, 5, '123456', [7])
    model.cross_reference()
    return model


def _element_xyz(model: BDF) -> dict[str, list[np.ndarray]]:
    """Basic-frame node locations of every element/rigid element, keyed by type,
    in element-id order (renumbering keeps the relative order)."""
    out: dict[str, list[np.ndarray]] = {}
    for unused_eid, elem in sorted(model.elements.items()):
        xyz = np.array([model.nodes[nid].get_position() for nid in elem.node_ids])
        out.setdefault(elem.type, []).append(xyz)
    for unused_eid, elem in sorted(model.rigid_elements.items()):
        nids = elem.independent_nodes + elem.dependent_nodes
        xyz = np.array([model.nodes[nid].get_position() for nid in nids])
        out.setdefault(elem.type, []).append(xyz)
    return out


def _reread(model: BDF, log: SimpleLogger) -> BDF:
    """Writes the model to a string and reads it back (fresh ids as dict keys)."""
    bdf_file = StringIO()
    model.write_bdf(bdf_file, interspersed=False, close=False)
    bdf_file.seek(0)
    return read_bdf(bdf_file, punch=True, log=log)


class TestRenumberUnit(unittest.TestCase):
    """renumbers a programmatic mixed-element deck"""

    def test_renumber_by_object_ids(self) -> None:
        """
        Sets eid/pid/mid/cid/nid on the cross-referenced objects (start 9000),
        writes and re-reads the deck.

        Tests (tolerances):
         * the re-read deck has exactly the new ids (exact)
         * every element/RBE keeps its node locations in the basic frame
           (atol=1e-8; GRIDs are in CORD2R 4, so a broken CP reference moves them)
         * mass, cg and inertia are unchanged (rtol=1e-12): the property ->
           material references followed the renumbering
         * coordinate system 0 is not renumbered (basic must stay 0)
        """
        log = SimpleLogger(level='warning')
        model = build_renumber_model(log)
        xyz0 = _element_xyz(model)
        mass0, cg0, inertia0 = mass_properties(model)

        start = 9000
        for i, elem in enumerate(model.elements.values()):
            elem.eid = start + i
        for i, elem in enumerate(model.rigid_elements.values()):
            elem.eid = start + i
        for i, prop in enumerate(model.properties.values()):
            prop.pid = start + i
        for i, mat in enumerate(model.materials.values()):
            mat.mid = start + i
        cids = [cid for cid in model.coords if cid != 0]
        for i, cid in enumerate(cids):
            model.coords[cid].cid = start + i
        for i, node in enumerate(model.nodes.values()):
            node.nid = start + i

        model2 = _reread(model, log)
        assert sorted(model2.nodes) == list(range(start, start + 8)), sorted(model2.nodes)
        assert sorted(model2.elements) == list(range(start, start + 7)), sorted(model2.elements)
        assert sorted(model2.rigid_elements) == [start, start + 1], sorted(model2.rigid_elements)
        assert sorted(model2.properties) == list(range(start, start + 5)), sorted(model2.properties)
        assert sorted(model2.materials) == [start, start + 1], sorted(model2.materials)
        assert sorted(model2.coords) == [0, start], sorted(model2.coords)
        assert all(node.cp == start and node.cd == start for node in model2.nodes.values())

        self._check_unchanged(model2, xyz0, mass0, cg0, inertia0)

    def test_bdf_renumber(self) -> None:
        """
        bdf_renumber on the same deck with every id type starting at 100.

        Tests (tolerances): node locations per element (atol=1e-8) and mass,
        cg, inertia (rtol=1e-12) of the re-read deck are unchanged; the new ids
        start at 100 (the returned model keeps the old dict keys, so its card ids
        are checked instead).
        """
        log = SimpleLogger(level='warning')
        model = build_renumber_model(log)
        xyz0 = _element_xyz(model)
        mass0, cg0, inertia0 = mass_properties(model)

        starting_id_dict = {
            'nid': 100, 'eid': 100, 'pid': 100, 'mid': 100, 'cid': 100,
        }
        bdf_file = StringIO()
        model2, unused_mapper = bdf_renumber(model, bdf_file, starting_id_dict=starting_id_dict,
                                             log=log)
        bdf_file.seek(0)
        model3 = read_bdf(bdf_file, punch=True, log=log)
        # the returned model keeps the old ids as dict keys; only the cards change
        assert min(node.nid for node in model2.nodes.values()) == 100
        assert min(elem.eid for elem in model2.elements.values()) == 100
        assert min(prop.pid for prop in model2.properties.values()) == 100
        assert min(mat.mid for mat in model2.materials.values()) == 100
        assert min(model3.nodes) == 100, sorted(model3.nodes)
        assert min(model3.elements) == 100, sorted(model3.elements)
        assert min(model3.properties) == 100, sorted(model3.properties)
        assert min(model3.materials) == 100, sorted(model3.materials)
        self._check_unchanged(model3, xyz0, mass0, cg0, inertia0)

    def _check_unchanged(self, model: BDF, xyz0: dict[str, list[np.ndarray]],
                         mass0: float, cg0: np.ndarray, inertia0: np.ndarray) -> None:
        """the geometry and mass of a renumbered model match the original"""
        xyz = _element_xyz(model)
        assert sorted(xyz) == sorted(xyz0), (sorted(xyz), sorted(xyz0))
        for etype, xyzs0 in xyz0.items():
            assert len(xyz[etype]) == len(xyzs0), etype
            for xyzi, xyzi0 in zip(xyz[etype], xyzs0):
                np.testing.assert_allclose(xyzi, xyzi0, atol=1e-8, err_msg=etype)
        mass, cg, inertia = mass_properties(model)
        np.testing.assert_allclose(mass, mass0, rtol=1e-12)
        np.testing.assert_allclose(cg, cg0, rtol=1e-12)
        np.testing.assert_allclose(inertia, inertia0, rtol=1e-12)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
