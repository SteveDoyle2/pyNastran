"""Tests for the parametric mesh generators in bdf_vectorized3.mesh."""
from io import StringIO
import unittest

import numpy as np
from cpylog import SimpleLogger

from pyNastran.utils.mathematics import trapezoid
from pyNastran.bdfv.bdf import BDF, read_bdf
from pyNastran.bdfv.mesh.mesh import Mesh, rotation_matrix
from pyNastran.bdfv.mesh import shapes


def _shell_normals(mesh: Mesh, etype: str) -> tuple[np.ndarray, np.ndarray]:
    """(centroid, unit normal) per shell element."""
    xyz = mesh.xyz[mesh.elements[etype]]
    if etype == 'CTRIA3':
        normal = np.cross(xyz[:, 1] - xyz[:, 0], xyz[:, 2] - xyz[:, 0])
    else:
        normal = np.cross(xyz[:, 2] - xyz[:, 0], xyz[:, 3] - xyz[:, 1])
    normal /= np.linalg.norm(normal, axis=1)[:, np.newaxis]
    return xyz.mean(axis=1), normal


def _faceted_cylinder_area(radius: float, length: float, ntheta: int) -> float:
    """Exact area of an ntheta-sided prism inscribed in the cylinder."""
    return ntheta * 2. * radius * np.sin(np.pi / ntheta) * length


def _model() -> BDF:
    log = SimpleLogger(level='warning')
    model = BDF(log=log)
    model.add_mat1(1, 1.0e7, None, 0.3, rho=0.1)
    model.add_pshell(1, mid1=1, t=0.1, mid2=1, mid3=1)
    model.add_psolid(4, 1)
    model.add_pbarl(2, 1, 'ROD', [0.1])
    model.add_pbarl(3, 1, 'ROD', [0.2])
    return model


class TestMeshShapes(unittest.TestCase):
    def test_shells(self):
        """
        Shell generators: element counts, total area and outward normals.

        Tolerances
        ----------
        - plate/box/annulus/faceted cylinder area: rtol=1e-12 (exact)
        - sphere/ogive faceted area vs analytic: rtol=2%
        - normal direction: dot(normal, expected) > 0.9
        """
        mesh = shapes.plate(2., 1., 4, 2)
        assert mesh.elements['CQUAD4'].shape == (8, 4)
        assert mesh.nnodes == 15
        np.testing.assert_allclose(mesh.shell_area(), 2., rtol=1e-12)
        unused_centroid, normal = _shell_normals(mesh, 'CQUAD4')
        assert np.all(normal[:, 2] > 0.999)

        mesh = shapes.quad_patch([0, 0, 0], [2, 0, 0], [2, 0, 1], [0, 0, 1], 4, 2)
        unused_centroid, normal = _shell_normals(mesh, 'CQUAD4')
        assert np.all(normal[:, 1] < -0.999)  # (p2-p1) x (p4-p1) = x cross z = -y

        # disk: center collapses to triangles
        radius = 1.0
        ntheta = 12
        mesh = shapes.disk(radius, 3, ntheta)
        assert len(mesh.elements['CTRIA3']) == ntheta
        assert len(mesh.elements['CQUAD4']) == 2 * ntheta
        assert mesh.nnodes == 1 + 3 * ntheta
        polygon_area = 0.5 * ntheta * radius ** 2 * np.sin(2. * np.pi / ntheta)
        np.testing.assert_allclose(mesh.shell_area(), polygon_area, rtol=1e-12)
        for etype in ('CTRIA3', 'CQUAD4'):
            unused_centroid, normal = _shell_normals(mesh, etype)
            assert np.all(normal[:, 2] > 0.999), etype

        mesh = shapes.box_shell(1., 2., 3., 2, 3, 4)
        np.testing.assert_allclose(mesh.shell_area(), 2. * (2. + 3. + 6.), rtol=1e-12)
        assert mesh.nnodes == 3 * 4 * 5 - 1 * 2 * 3  # all grid points - interior points
        centroid, normal = _shell_normals(mesh, 'CQUAD4')
        outward = centroid - np.array([0.5, 1.0, 1.5])
        assert np.all(np.einsum('ij,ij->i', outward, normal) > 0.)

        # closed cylinder seam is merged
        length = 2.
        mesh = shapes.cylinder(radius, length, 4, ntheta)
        assert mesh.nnodes == 5 * ntheta
        assert 'CTRIA3' not in mesh.elements
        np.testing.assert_allclose(
            mesh.shell_area(), _faceted_cylinder_area(radius, length, ntheta), rtol=1e-12)
        centroid, normal = _shell_normals(mesh, 'CQUAD4')
        radial = centroid.copy()
        radial[:, 0] = 0.
        radial /= np.linalg.norm(radial, axis=1)[:, np.newaxis]
        assert np.all(np.einsum('ij,ij->i', radial, normal) > 0.999)

        # partial cylinder: seam is not merged
        mesh = shapes.cylinder(radius, length, 4, 6, theta_start=0., theta_end=90.)
        assert mesh.nnodes == 5 * 7

        mesh = shapes.cone(1., 0., 2., 4, ntheta)
        assert len(mesh.elements['CTRIA3']) == ntheta
        centroid, normal = _shell_normals(mesh, 'CQUAD4')
        assert np.all(np.einsum('ij,ij->i', centroid[:, 1:], normal[:, 1:]) > 0.)

        mesh = shapes.sphere(radius, 24, 48)
        assert len(mesh.elements['CTRIA3']) == 2 * 48
        np.testing.assert_allclose(mesh.shell_area(), 4. * np.pi * radius ** 2, rtol=0.02)
        for etype in ('CTRIA3', 'CQUAD4'):
            centroid, normal = _shell_normals(mesh, etype)
            assert np.all(np.einsum('ij,ij->i', centroid, normal) > 0.), etype

        # tangent ogive: compare against numerically integrated surface of revolution
        length = 3.
        mesh = shapes.tangent_ogive(length, radius, 60, 96)
        rho = (radius ** 2 + length ** 2) / (2. * radius)
        x = np.linspace(0., length, 20001)
        r = np.sqrt(rho ** 2 - (length - x) ** 2) + radius - rho
        drdx = (length - x) / np.sqrt(rho ** 2 - (length - x) ** 2)
        area_exact = trapezoid(2. * np.pi * r * np.sqrt(1. + drdx ** 2), x)
        np.testing.assert_allclose(mesh.shell_area(), area_exact, rtol=0.02)
        tip = mesh.xyz[np.argmin(mesh.xyz[:, 0])]
        np.testing.assert_allclose(tip, [0., 0., 0.], atol=1e-12)

    def test_lines(self):
        """Line/polyline counts, end points and CROD (no orientation); exact."""
        mesh = shapes.line([0, 0, 0], [3, 0, 0], 3)
        assert mesh.elements['CBAR'].shape == (3, 2)
        np.testing.assert_allclose(mesh.orientation['CBAR'], [[0, 0, 1]] * 3)
        np.testing.assert_allclose(mesh.xyz[-1], [3, 0, 0])

        mesh = shapes.line([0, 0, 0], [1, 0, 0], 0, etype='CROD', s=[0., 0.1, 1.])
        assert mesh.elements['CROD'].shape == (2, 2)
        assert 'CROD' not in mesh.orientation
        np.testing.assert_allclose(mesh.xyz[1], [0.1, 0, 0])

        square = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]]
        mesh = shapes.polyline(square, etype='CBEAM', closed=True)
        assert mesh.elements['CBEAM'].tolist() == [[0, 1], [1, 2], [2, 3], [3, 0]]

    def test_solids(self):
        """
        Solid generators: positive volumes and total volume.

        Tolerances
        ----------
        - box / faceted tube / faceted solid cylinder volume: rtol=1e-12
        - every element volume > 0 (checked in the vectorized BDF)
        """
        mesh = shapes.box_solid(1., 2., 3., 2, 3, 4)
        assert mesh.elements['CHEXA'].shape == (24, 8)
        assert mesh.nnodes == 3 * 4 * 5

        radius = 1.
        ntheta = 16
        length = 2.
        cyl = shapes.solid_cylinder(radius, length, 3, ntheta, 4)
        assert len(cyl.elements['CPENTA']) == ntheta * 4
        assert len(cyl.elements['CHEXA']) == 2 * ntheta * 4
        np.testing.assert_allclose(cyl.xyz[:, 0].min(), 0., atol=1e-12)
        np.testing.assert_allclose(cyl.xyz[:, 0].max(), length, atol=1e-12)

        tube = shapes.tube_solid(1.0, 1.5, length, 2, 4, ntheta)
        assert len(tube.elements['CHEXA']) == 2 * 4 * ntheta

        # negative thickness still gives positive volumes
        down = shapes.extrude(shapes.plate(1., 1., 2, 2), -0.5, nlayers=2,
                              direction=[0., 0., 1.])

        polygon = 0.5 * ntheta * np.sin(2. * np.pi / ntheta)  # area of a unit-radius polygon
        for mesh, volume_expected in [
                (shapes.box_solid(1., 2., 3., 2, 3, 4), 6.),
                (cyl, polygon * radius ** 2 * length),
                (tube, polygon * (1.5 ** 2 - 1.0 ** 2) * length),
                (down, 0.5)]:
            model = _model()
            mesh.add_to_model(model)
            model.setup()
            volume = np.zeros(0)
            for card in (model.chexa, model.cpenta):
                if card.n:
                    volume = np.hstack([volume, card.volume()])
            assert np.all(volume > 0.), volume.min()
            np.testing.assert_allclose(volume.sum(), volume_expected, rtol=1e-12)

    def test_stiffened(self):
        """Stiffened panel/cylinder: bars share skin nodes, orientation is valid; exact counts."""
        mesh = shapes.stiffened_panel(2., 1., 4, 4, [0.3, 0.75])
        assert len(mesh.elements['CBAR']) == 2 * 4
        assert set(mesh.property_id['CBAR'].tolist()) == {2}
        ybar = mesh.xyz[mesh.elements['CBAR']][:, :, 1]
        assert set(np.round(ybar.ravel(), 12).tolist()) == {0.3, 0.75}

        nx = 6
        ntheta = 16
        nstringers = 4
        frame_x = [1.0, 2.0]
        mesh = shapes.stiffened_cylinder(1., 3., nx, ntheta, nstringers, frame_x)
        assert len(mesh.elements['CBAR']) == nstringers * nx + len(frame_x) * ntheta
        # every bar node is a skin node
        skin_nodes = set(mesh.elements['CQUAD4'].ravel().tolist())
        assert set(mesh.elements['CBAR'].ravel().tolist()) <= skin_nodes
        # orientation vector is not parallel to the bar axis
        xyz = mesh.xyz[mesh.elements['CBAR']]
        axis = xyz[:, 1] - xyz[:, 0]
        axis /= np.linalg.norm(axis, axis=1)[:, np.newaxis]
        orient = mesh.orientation['CBAR']
        orient = orient / np.linalg.norm(orient, axis=1)[:, np.newaxis]
        assert np.all(np.abs(np.einsum('ij,ij->i', axis, orient)) < 0.2)

        with self.assertRaises(AssertionError):
            shapes.stiffened_cylinder(1., 3., nx, 10, 4, frame_x)

        model = _model()
        node_id, element_id = mesh.add_to_model(model)
        model.setup()
        assert model.cbar.n == len(element_id['CBAR'])
        assert model.grid.n == len(node_id)
        assert np.all(model.cbar.length() > 0.)


class TestMeshOperations(unittest.TestCase):
    def test_transforms(self):
        """
        translate/rotate/scale/mirror/flip_normals.

        Tolerances: atol=1e-12 on coordinates; mirrored solids keep positive volume.
        """
        rot = rotation_matrix([0., 0., 1.], 90.)
        np.testing.assert_allclose(rot @ [1., 0., 0.], [0., 1., 0.], atol=1e-12)

        mesh = shapes.plate(1., 1., 2, 2)
        moved = mesh.translate([1., 2., 3.])
        np.testing.assert_allclose(moved.xyz - mesh.xyz, [[1., 2., 3.]] * mesh.nnodes)

        rotated = mesh.rotate([1., 0., 0.], 90.)  # normal +z -> -y
        unused_centroid, normal = _shell_normals(rotated, 'CQUAD4')
        np.testing.assert_allclose(normal, [[0., -1., 0.]] * 4, atol=1e-12)

        mirrored = mesh.mirror([0., 0., 1.])  # in-plane mirror: normal flips to -z
        unused_centroid, normal = _shell_normals(mirrored, 'CQUAD4')
        np.testing.assert_allclose(normal, [[0., 0., -1.]] * 4, atol=1e-12)
        flipped = mesh.flip_normals()
        unused_centroid, normal = _shell_normals(flipped, 'CQUAD4')
        np.testing.assert_allclose(normal, [[0., 0., -1.]] * 4, atol=1e-12)

        # mirrored cylinder normals stay outward
        cyl = shapes.cylinder(1., 1., 2, 8).mirror([1., 0., 0.], point=[-1., 0., 0.])
        centroid, normal = _shell_normals(cyl, 'CQUAD4')
        assert np.all(np.einsum('ij,ij->i', centroid[:, 1:], normal[:, 1:]) > 0.)

        # bar orientation follows the rotation
        bars = shapes.line([0, 0, 0], [1, 0, 0], 2).rotate([1., 0., 0.], 90.)
        np.testing.assert_allclose(bars.orientation['CBAR'], [[0., -1., 0.]] * 2, atol=1e-12)

        scaled = mesh.scale([2., 3., 1.])
        np.testing.assert_allclose(scaled.shell_area(), 6., rtol=1e-12)

        for solid in (shapes.box_solid(1., 1., 1., 2, 2, 2).mirror([0., 1., 0.]),
                      shapes.box_solid(1., 1., 1., 2, 2, 2).scale([-1., 1., 1.]),
                      shapes.solid_cylinder(1., 1., 2, 8, 2).mirror([1., 1., 0.])):
            model = _model()
            solid.add_to_model(model)
            model.setup()
            assert np.all(model.chexa.volume() > 0.)
            if model.cpenta.n:
                assert np.all(model.cpenta.volume() > 0.)

    def test_merge_equivalence(self):
        """Merging two plates along an edge then equivalencing; exact node counts."""
        left = shapes.plate(1., 1., 2, 2)
        right = shapes.plate(1., 1., 2, 2, pid=5).translate([1., 0., 0.])
        merged = left + right
        assert merged.nnodes == 18
        equiv = merged.equivalence()
        assert equiv.nnodes == 15
        assert equiv.nelements == 8
        assert sorted(set(equiv.property_id['CQUAD4'].tolist())) == [1, 5]

        # hex wedge collapse -> CPENTA (and unused nodes removed)
        mesh = Mesh(np.array([
            [0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 1., 0.],
            [0., 0., 1.], [1., 0., 1.], [0., 1., 1.], [0., 1., 1.]]))
        mesh.add_elements('CHEXA', [[0, 1, 2, 3, 4, 5, 6, 7]])
        equiv = mesh.equivalence()
        assert 'CHEXA' not in equiv.elements
        assert equiv.elements['CPENTA'].shape == (1, 6)
        assert equiv.nnodes == 6

    def test_add_to_model(self):
        """Ids continue after existing cards; BDF write/read round trip; exact counts."""
        model = _model()
        model.add_grid(100, [0., 0., -1.])
        model.add_conrod(50, 1, [100, 100], A=1.0)
        cyl = shapes.cylinder(1., 2., 4, 8, pid=1)
        node_id, element_id = cyl.add_to_model(model)
        assert node_id[0] == 101
        assert element_id['CQUAD4'][0] == 51

        bars = shapes.line([0, 0, 0], [1, 0, 0], 4, pid=2)
        unused_node_id2, element_id2 = bars.add_to_model(model, nid0=1000, eid0=1000)
        assert element_id2['CBAR'].tolist() == [1000, 1001, 1002, 1003]

        model.setup()
        assert model.cquad4.n == 32
        area = model.cquad4.area()
        np.testing.assert_allclose(area.sum(), _faceted_cylinder_area(1., 2., 8), rtol=1e-12)

        bdf_file = StringIO()
        model.write_bdf(bdf_file, close=False)
        bdf_file.seek(0)
        model2 = read_bdf(bdf_file, punch=True, log=model.log)
        assert model2.cquad4.n == 32
        assert model2.cbar.n == 4
        assert model2.grid.n == model.grid.n


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
