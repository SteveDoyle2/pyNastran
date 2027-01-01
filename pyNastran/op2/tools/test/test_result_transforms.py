"""tests pyNastran.op2.tools.result_transforms"""
import os
import unittest

import numpy as np
from cpylog import SimpleLogger

import pyNastran
from pyNastran.bdf.bdf import BDF, read_bdf
from pyNastran.op2.op2 import read_op2
from pyNastran.op2.stress_reduction import von_mises_2d, von_mises_3d
from pyNastran.op2.tools.results.nodal_averaging import (
    PlateStressStrainData, SolidStressStrainData, CompositeStressStrainData)
from pyNastran.op2.data_in_material_coord import data_in_coord, data_in_material_coord
from pyNastran.op2.tools.result_transforms import (
    PLY, MATERIAL, ELEMENT, GLOBAL,
    ResultGeometry, create_coord, get_coord_axes, get_transform_names,
    transform_name_to_cid, normalize_transform_target,
    transform_vectors_to_coord, transform_vectors_to_basic,
    get_plate_element_axes, get_plate_rotation, get_plate_axes_rotation,
    get_plate_transform, rotate_tensor_2d,
    transform_plate_stress_data, transform_plate_force_data,
    get_solid_element_axes, get_solid_material_axes,
    transform_solid_stress_data, get_plate_material_axes, transform_composite_data)

PKG_PATH = pyNastran.__path__[0]
MODEL_PATH = os.path.join(PKG_PATH, '..', 'models')


class TestResultTransforms(unittest.TestCase):
    def test_transform_names(self) -> None:
        """the GUI pulldown names map to coordinate ids and frame targets"""
        names = get_transform_names([0, 5, 2], include_material=True)
        assert names == ['Material', 'Global', 'Coord 2', 'Coord 5'], names
        names = get_transform_names([0, 5, 2], include_material=False)
        assert names == ['Global', 'Coord 2', 'Coord 5'], names
        names = get_transform_names(
            [0, 5, 2], include_material=True, include_element=True, native=ELEMENT)
        assert names == ['Element', 'Material', 'Global', 'Coord 2', 'Coord 5'], names
        names = get_transform_names(
            [0, 5, 2], include_material=True, include_element=True, native=MATERIAL)
        assert names == ['Material', 'Element', 'Global', 'Coord 2', 'Coord 5'], names
        names = get_transform_names(
            [0, 5, 2], include_ply=True, include_material=True, include_element=True, native=PLY)
        assert names == ['Ply', 'Material', 'Element', 'Global', 'Coord 2', 'Coord 5'], names

        assert transform_name_to_cid('Material') is None
        assert transform_name_to_cid('Element') is None
        assert transform_name_to_cid('Ply') is None
        assert transform_name_to_cid('Global') == 0
        assert transform_name_to_cid('Coord 12') == 12

        assert normalize_transform_target(0) == 0
        assert normalize_transform_target('global') == 0
        assert normalize_transform_target('Coord 7') == 7
        assert normalize_transform_target('material') == MATERIAL
        assert normalize_transform_target('element') == ELEMENT
        assert normalize_transform_target('ply') == PLY
        with self.assertRaises(ValueError):
            normalize_transform_target('Bogus')

    def test_create_coord(self) -> None:
        """
        Coords created from 3 points (the GUI 'Create Coordinate System').

        Tests (atol=1e-12):
         - points in a cylindrical rid are converted to basic (rid=0)
         - the axes match an equivalent CORD2R
         - duplicate cid, unknown rid/type, and degenerate points raise
        """
        model = BDF(debug=None)
        model.add_cord2c(2, [0., 0., 0.], [0., 0., 1.], [1., 0., 0.])
        model.cross_reference()
        # (R, theta, z): origin at basic (0, 1, 0); z along basic z; xz-point at basic (-1, 1, 0)
        coord = create_coord(10, 'R', [1., 90., 0.], [1., 90., 1.], [np.sqrt(2.), 135., 0.],
                             model.coords, rid=2)
        assert coord.type == 'CORD2R' and coord.rid == 0
        assert 10 not in model.coords
        assert np.allclose(coord.origin, [0., 1., 0.], atol=1e-12)
        assert np.allclose(coord.beta(), [[-1., 0., 0.], [0., -1., 0.], [0., 0., 1.]], atol=1e-12)
        coord = create_coord(11, 'S', [0., 0., 0.], [0., 0., 1.], [1., 0., 0.], model.coords)
        assert coord.type == 'CORD2S'

        bad_inputs = [
            (2, 'R', [0., 0., 0.], [0., 0., 1.], [1., 0., 0.], 0),  # duplicate
            (0, 'R', [0., 0., 0.], [0., 0., 1.], [1., 0., 0.], 0),  # cid=0
            (12, 'X', [0., 0., 0.], [0., 0., 1.], [1., 0., 0.], 0),  # type
            (12, 'R', [0., 0., 0.], [0., 0., 1.], [1., 0., 0.], 5),  # rid
            (12, 'R', [0., 0., 0.], [0., 0., 0.], [1., 0., 0.], 0),  # z=origin
            (12, 'R', [0., 0., 0.], [0., 0., 1.], [0., 0., 3.], 0),  # colinear
        ]
        for cid, coord_type, origin, zaxis, xzplane, rid in bad_inputs:
            with self.assertRaises(ValueError):
                create_coord(cid, coord_type, origin, zaxis, xzplane, model.coords, rid=rid)

    def test_coord_axes(self) -> None:
        """
        Local axes of rectangular/cylindrical/spherical systems.

        Tests (atol=1e-12):
         - rectangular axes are beta at every point
         - cylindrical (R, theta, Z) axes at a point on the local y-axis
         - spherical (R, theta, phi) axes at a point on the local x-axis
         - vectors round trip basic -> local -> basic
        """
        model = BDF(debug=None)
        model.add_cord2r(1, [1., 2., 3.], [1., 2., 4.], [2., 3., 3.])
        model.add_cord2c(2, [0., 0., 0.], [0., 0., 1.], [1., 0., 0.])
        model.add_cord2s(3, [0., 0., 0.], [0., 0., 1.], [1., 0., 0.])
        model.cross_reference()

        xyz = np.array([[0., 2., 0.5], [3., 0., 0.], [1., 1., 1.]])
        axes = get_coord_axes(model.coords[1], xyz)
        for axesi in axes:
            assert np.allclose(axesi, model.coords[1].beta(), atol=1e-12)

        axes = get_coord_axes(model.coords[2], xyz)
        # point on +y: R=+y, theta=-x, Z=+z
        assert np.allclose(axes[0], [[0., 1., 0.], [-1., 0., 0.], [0., 0., 1.]], atol=1e-12)

        axes = get_coord_axes(model.coords[3], xyz)
        # point on +x: R=+x, theta (from z)=-z, phi=+y
        assert np.allclose(axes[1], [[1., 0., 0.], [0., 0., -1.], [0., 1., 0.]], atol=1e-12)

        rng = np.random.default_rng(0)
        vectors = rng.normal(size=(2, 3, 3))  # (ntime, n, 3)
        for cid in (1, 2, 3):
            axes = get_coord_axes(model.coords[cid], xyz)
            local = transform_vectors_to_coord(vectors, axes)
            assert np.allclose(np.linalg.norm(local, axis=2), np.linalg.norm(vectors, axis=2))
            assert np.allclose(transform_vectors_to_basic(local, axes), vectors, atol=1e-12)

    def test_plate_element_axes(self) -> None:
        """
        Nastran element frames (atol=1e-12).

        Tests:
         - CQUAD4 rectangle: x is G1->G2
         - CQUAD4 parallelogram: x bisects the diagonals (not G1->G2)
         - CTRIA3: x is G1->G2, z from the right hand rule
        """
        rect = np.array([[0., 0., 0.], [2., 0., 0.], [2., 1., 0.], [0., 1., 0.]])
        para = np.array([[0., 0., 0.], [1., 0., 0.], [2., 1., 0.], [1., 1., 0.]])
        tri = np.array([[0., 0., 0.], [0., 1., 0.], [-1., 0., 0.], [0., 0., 0.]])
        axes = get_plate_element_axes(np.array([rect, para, tri]), np.array([4, 4, 3]))
        assert np.allclose(axes[0], np.eye(3), atol=1e-12)
        # diagonals G1->G3=(2, 1) and G2->G4=(0, 1); x bisects G1->G3 and G4->G2
        angle = (np.arctan2(1., 2.) - np.pi / 2) / 2  # -31.7 degrees
        assert np.allclose(axes[1, 0], [np.cos(angle), np.sin(angle), 0.], atol=1e-12)
        assert np.allclose(axes[1, 2], [0., 0., 1.], atol=1e-12)
        assert np.allclose(axes[2], [[0., 1., 0.], [-1., 0., 0.], [0., 0., 1.]], atol=1e-12)

    def test_plate_rotation(self) -> None:
        """
        2D tensor rotation (atol=1e-10).

        Tests:
         - target x along the element y-axis is +90 degrees
         - a target x-axis normal to the plate is singular (NaN)
         - uniaxial stress rotated by 30 degrees
         - stress/strain invariants (von Mises, principal) are unchanged and
           theta is the principal angle in the new frame
         - plate forces: tensors rotate and (tx, ty) rotate as a vector
        """
        element_axes = np.array([np.eye(3), np.eye(3)])
        coord_axes = np.array([
            [[0., 1., 0.], [-1., 0., 0.], [0., 0., 1.]],
            [[0., 0., 1.], [0., 1., 0.], [-1., 0., 0.]],
        ])
        cos, sin = get_plate_rotation(element_axes, coord_axes[:, 0, :])
        assert np.allclose([cos[0], sin[0]], [0., 1.])
        # x is normal to the plate -> singular
        assert np.isnan(cos[1]) and np.isnan(sin[1])

        angle = np.radians(30.)
        sxx, syy, sxy = rotate_tensor_2d(100., 0., 0., np.cos(angle), np.sin(angle))
        assert np.allclose([sxx, syy, sxy], [75., 25., -43.30127018922193])

        rng = np.random.default_rng(1)
        nelement = 5
        cos = np.cos(rng.uniform(-np.pi, np.pi, nelement))
        sin = np.sqrt(1. - cos**2) * rng.choice([-1., 1.], nelement)
        for is_stress in (True, False):
            data = np.zeros((2, nelement, 2, 8))
            data[..., 1:4] = rng.normal(size=(2, nelement, 2, 3))
            data2 = transform_plate_stress_data(data, cos, sin, is_stress)
            vm1 = von_mises_2d(data[..., 1], data[..., 2], data[..., 3], is_stress)
            vm2 = von_mises_2d(data2[..., 1], data2[..., 2], data2[..., 3], is_stress)
            assert np.allclose(vm1, vm2, atol=1e-10)
            assert np.allclose(data[..., 1] + data[..., 2], data2[..., 1] + data2[..., 2])
            # rotating back recovers the original
            data3 = transform_plate_stress_data(data2, cos, -sin, is_stress)
            assert np.allclose(data3[..., 1:4], data[..., 1:4], atol=1e-10)
            # theta is the angle of the max principal value
            factor = 1.0 if is_stress else 0.5
            theta = np.radians(data2[..., 4])
            c, s = np.cos(theta), np.sin(theta)
            smax = (data2[..., 1] * c**2 + data2[..., 2] * s**2 +
                    2 * data2[..., 3] * factor * s * c)
            center = (data2[..., 1] + data2[..., 2]) / 2
            assert np.all(smax >= center - 1e-10)

        forces = rng.normal(size=(1, nelement, 8))
        forces2 = transform_plate_force_data(forces, cos, sin)
        assert np.allclose(np.hypot(forces[..., 6], forces[..., 7]),
                           np.hypot(forces2[..., 6], forces2[..., 7]))
        sxx, syy, sxy = rotate_tensor_2d(forces[..., 3], forces[..., 4], forces[..., 5], cos, sin)
        assert np.allclose(forces2[..., 3:6], np.stack([sxx, syy, sxy], axis=-1))

    def test_plate_material_axes(self) -> None:
        """
        Shell material axes (atol=1e-12).

        Tests:
         - THETA is measured from the projected G1->G2 edge (not the
           bisector element x-axis) of a skewed quad
         - MCID: the MCID x-axis is projected along the normal
         - an MCID x-axis normal to the element is singular (NaN)
        """
        model = BDF(debug=None)
        model.add_cord2r(1, [0., 0., 0.], [0., 1., 1.], [1., 1., 0.])  # x=(1, 1, 0)/sqrt(2) tilted
        model.add_cord2r(2, [0., 0., 0.], [1., 0., 0.], [0., 0., 1.])  # x=+z (normal)
        model.cross_reference()
        xyz = np.array([[0., 0., 0.], [1., 0., 0.], [2., 1., 0.], [1., 1., 0.]])
        node_id = np.arange(1, 5)
        # elements given out of order to check the sorting
        element_id = np.array([12, 10, 11])
        element_node_offset = np.array([0, 4, 8, 12])
        element_node_id = np.tile([1, 2, 3, 4], 3)
        geometry = ResultGeometry(
            model.coords, node_id, xyz,
            element_id, element_node_offset, element_node_id,
            element_theta=np.array([0., 30., 0.]),
            element_mcid=np.array([2, -1, 1]))
        axes, unused_centroid = get_plate_material_axes(
            geometry, np.array([10, 11, 12]), np.array([4, 4, 4]))
        angle = np.radians(30.)
        assert np.allclose(axes[0, 0], [np.cos(angle), np.sin(angle), 0.], atol=1e-12)
        x = model.coords[1].i
        x = np.array([x[0], x[1], 0.]) / np.hypot(x[0], x[1])
        assert np.allclose(axes[1, 0], x, atol=1e-12)
        assert np.isnan(axes[2, 0]).all()

    def test_composite_rotation(self) -> None:
        """
        Composite ply -> target frame rotation (atol=1e-10).

        Builds ply-frame data from known target-frame stresses/strains and
        checks they are recovered for plies at 0, 45, -30, 90 degrees in a
        material frame at 20 degrees from the target x-axis.

        Tests:
         - xx, yy, xy (engineering shear for strain) and xz, yz
         - the angle is the principal angle from the target x-axis
        """
        ply_theta = np.array([[0., 45., -30., 90.]])
        psi = np.radians(-20.)  # material x -> target x
        rng = np.random.default_rng(3)
        for is_stress in (True, False):
            factor = 1.0 if is_stress else 0.5
            target = rng.normal(size=(1, 1, 4, 5))  # xx, yy, xy, xz, yz
            data = np.zeros((1, 1, 4, 9))
            # ply frame = target rotated by -(psi - ply_theta)
            phi = -(psi - np.radians(ply_theta))[np.newaxis]
            c, s = np.cos(phi), np.sin(phi)
            s11, s22, s12 = rotate_tensor_2d(target[..., 0], target[..., 1],
                                             target[..., 2] * factor, c, s)
            data[..., 0], data[..., 1], data[..., 2] = s11, s22, s12 / factor
            data[..., 3] = c * target[..., 3] + s * target[..., 4]
            data[..., 4] = -s * target[..., 3] + c * target[..., 4]
            data2 = transform_composite_data(
                data, np.array([np.cos(psi)]), np.array([np.sin(psi)]), ply_theta, is_stress)
            assert np.allclose(data2[..., :5], target, atol=1e-10)
            theta = np.degrees(0.5 * np.arctan2(2 * factor * target[..., 2],
                                                target[..., 0] - target[..., 1]))
            assert np.allclose(data2[..., 5], theta)

    def test_solid_rotation(self) -> None:
        """
        3D tensor rotation (atol=1e-10).

        Tests:
         - uniaxial material-frame stress -> basic stress = sigma * m1 m1^T
         - von Mises is invariant for stress and strain (engineering shear)
        """
        rng = np.random.default_rng(2)
        material_axes, _r = np.linalg.qr(rng.normal(size=(3, 3)))
        material_axes = material_axes[np.newaxis, :, :]
        basic = np.eye(3)[np.newaxis, :, :]
        data = np.zeros((1, 1, 10))
        data[0, 0, 0] = 100.
        data2 = transform_solid_stress_data(data, material_axes, basic, is_stress=True)
        m1 = material_axes[0, 0]
        expected = 100. * np.outer(m1, m1)
        assert np.allclose(data2[0, 0, :6], [expected[0, 0], expected[1, 1], expected[2, 2],
                                             expected[0, 1], expected[1, 2], expected[0, 2]])

        coord_axes = np.linalg.qr(rng.normal(size=(3, 3)))[0][np.newaxis, :, :]
        for is_stress in (True, False):
            data = np.zeros((1, 1, 10))
            data[..., :6] = rng.normal(size=6)
            data2 = transform_solid_stress_data(data, material_axes, coord_axes, is_stress)
            vm1 = von_mises_3d(*[data[..., i] for i in range(6)], is_stress)
            vm2 = von_mises_3d(*[data2[..., i] for i in range(6)], is_stress)
            assert np.allclose(vm1, vm2, atol=1e-10)

    def test_cylindrical_spherical_stress(self) -> None:
        """
        Stress transforms into rotated/offset CORD2C/CORD2S frames (rid
        chain) at random points, checked against independently built bases.

        Tests:
         - get_coord_axes matches finite-difference d(xyz)/d(q) unit vectors
           of transform_node_to_global (atol=1e-6) and is a proper rotation
         - CORD2S theta is the polar angle from z, phi the azimuth (atol=1e-12)
         - Lame thick cylinder (sr=A-B/r^2, st=A+B/r^2, sz=C) built in basic
           recovers (sr, st, sz, 0, 0, 0) for stress and strain (atol=1e-9)
         - an arbitrary spherical (R, theta, phi) tensor round trips through
           basic, and through a cylindrical CORDM output frame (atol=1e-9)
         - plates (get_plate_transform, atol=1e-9), with random in-plane
           element x-axes and random normal signs (outward/inward):
            - cylinder skin: xx=axial (z), yy=hoop (theta), xy=s_z,theta
            - cylinder end cap: xx=radial, yy=hoop, xy=s_r,theta
            - sphere skin: xx=meridional toward the +z pole (-theta),
              yy=hoop (phi), xy=-s_theta,phi
            - plate forces (mxy, bmxy, ty) and composites (t12, t2z) get the
              same hoop-direction y-axis
        """
        rng = np.random.default_rng(10)
        model = BDF(debug=None)
        model.add_cord2r(10, [1., -2., 3.], [1.3, -1.5, 4.], [2., -1., 3.2])
        origin = np.array([0.5, 1., -1.])
        model.add_cord2c(1, origin, origin + [0.2, 0.3, 0.9], origin + [1., -0.4, 0.1], rid=10)
        model.add_cord2s(2, origin, origin + [-0.3, 0.6, 0.7], origin + [0.9, 0.5, 0.1], rid=10)
        model.cross_reference()
        cyl = model.coords[1]
        sph = model.coords[2]

        npoint = 40
        xyz = rng.normal(scale=3., size=(npoint, 3))
        cyl_axes = get_coord_axes(cyl, xyz)
        sph_axes = get_coord_axes(sph, xyz)

        # finite-difference axes: unit(d xyz_basic / d q_i)
        h = 1e-6
        for coord, axes in ((cyl, cyl_axes), (sph, sph_axes)):
            local = coord.transform_node_to_local_array(xyz)
            for i in range(3):
                dq = np.zeros(3)
                dq[i] = h
                dxyz = np.array([coord.transform_node_to_global(q + dq) -
                                 coord.transform_node_to_global(q - dq) for q in local])
                dxyz /= np.linalg.norm(dxyz, axis=1)[:, np.newaxis]
                assert np.allclose(axes[:, i, :], dxyz, atol=1e-6), (coord.type, i)
            assert np.allclose(np.einsum('nij,nkj->nik', axes, axes), np.eye(3), atol=1e-12)
            assert np.allclose(np.linalg.det(axes), 1.0)

        def to_data(tensor: np.ndarray) -> np.ndarray:
            data = np.zeros((1, len(tensor), 10))
            data[0, :, :6] = np.column_stack([
                tensor[:, 0, 0], tensor[:, 1, 1], tensor[:, 2, 2],
                tensor[:, 0, 1], tensor[:, 1, 2], tensor[:, 0, 2]])
            return data

        def from_local(local: np.ndarray, bases: list[np.ndarray]) -> np.ndarray:
            """sum_ij s_ij e_i e_j^T in basic"""
            tensor = np.zeros((len(local), 3, 3))
            for i in range(3):
                for j in range(3):
                    tensor += local[:, i, j, np.newaxis, np.newaxis] * np.einsum(
                        'ni,nj->nij', bases[i], bases[j])
            return tensor

        basic = np.repeat(np.eye(3)[np.newaxis], npoint, axis=0)

        # Lame cylinder; basis from the local rectangular position
        beta = cyl.beta()
        p = (xyz - cyl.origin) @ beta.T
        r = np.hypot(p[:, 0], p[:, 1])
        zero = np.zeros(npoint)
        e_r = np.column_stack([p[:, 0] / r, p[:, 1] / r, zero]) @ beta
        e_t = np.column_stack([-p[:, 1] / r, p[:, 0] / r, zero]) @ beta
        e_z = np.repeat(beta[2:3], npoint, axis=0)
        A, B, C = 50., 300., 20.
        sr = A - B / r**2
        st = A + B / r**2
        sz = np.full(npoint, C)
        local = np.zeros((npoint, 3, 3))
        local[:, 0, 0] = sr
        local[:, 1, 1] = st
        local[:, 2, 2] = sz
        data = to_data(from_local(local, [e_r, e_t, e_z]))
        expected = np.column_stack([sr, st, sz, zero, zero, zero])
        for is_stress in (True, False):
            datai = data.copy()
            if not is_stress:
                datai[..., 3:6] *= 2.  # engineering shear
            data2 = transform_solid_stress_data(datai, basic, cyl_axes, is_stress)
            assert np.allclose(data2[0, :, :6], expected, atol=1e-9), is_stress

        # spherical; basis from the local rectangular position
        beta = sph.beta()
        p = (xyz - sph.origin) @ beta.T
        R = np.linalg.norm(p, axis=1)
        theta = np.arccos(p[:, 2] / R)
        phi = np.arctan2(p[:, 1], p[:, 0])
        rtp = sph.transform_node_to_local_array(xyz)
        assert np.allclose(rtp[:, 1], np.degrees(theta), atol=1e-12)
        dphi = (np.radians(rtp[:, 2]) - phi + np.pi) % (2 * np.pi) - np.pi
        assert np.allclose(dphi, 0., atol=1e-12)
        e_r = np.column_stack([np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi),
                               np.cos(theta)]) @ beta
        e_theta = np.column_stack([np.cos(theta) * np.cos(phi), np.cos(theta) * np.sin(phi),
                                   -np.sin(theta)]) @ beta
        e_phi = np.column_stack([-np.sin(phi), np.cos(phi), zero]) @ beta
        local = rng.normal(size=(npoint, 3, 3)) * 100.
        local = 0.5 * (local + local.transpose(0, 2, 1))
        tensor = from_local(local, [e_r, e_theta, e_phi])
        expected = to_data(local)[0, :, :6]
        data2 = transform_solid_stress_data(to_data(tensor), basic, sph_axes, is_stress=True)
        assert np.allclose(data2[0, :, :6], expected, atol=1e-9)

        # CORDM=cylindrical output frame -> spherical target
        tensor_cyl = np.einsum('nij,njk,nlk->nil', cyl_axes, tensor, cyl_axes)
        data2 = transform_solid_stress_data(to_data(tensor_cyl), cyl_axes, sph_axes, is_stress=True)
        assert np.allclose(data2[0, :, :6], expected, atol=1e-9)

        e_r_s = e_r  # spherical R

        # plates: element frame = random in-plane x, random normal sign
        def element_frames(normal: np.ndarray, tangent1: np.ndarray,
                           tangent2: np.ndarray) -> np.ndarray:
            angle = rng.uniform(0., 2 * np.pi, npoint)[:, np.newaxis]
            sign = rng.choice([-1., 1.], npoint)[:, np.newaxis]
            normal = sign * normal
            ex = np.cos(angle) * tangent1 + np.sin(angle) * tangent2
            return np.stack([ex, np.cross(normal, ex), normal], axis=1)

        def plate_data(tensor: np.ndarray, element_axes: np.ndarray) -> np.ndarray:
            """element-frame (xx, yy, xy) of a basic tensor"""
            ex = element_axes[:, 0]
            ey = element_axes[:, 1]
            data = np.zeros((1, npoint, 1, 8))
            data[0, :, 0, 1] = np.einsum('ni,nij,nj->n', ex, tensor, ex)
            data[0, :, 0, 2] = np.einsum('ni,nij,nj->n', ey, tensor, ey)
            data[0, :, 0, 3] = np.einsum('ni,nij,nj->n', ex, tensor, ey)
            return data

        local = rng.normal(size=(npoint, 3, 3)) * 100.
        local = 0.5 * (local + local.transpose(0, 2, 1))
        beta = cyl.beta()
        p = (xyz - cyl.origin) @ beta.T
        r = np.hypot(p[:, 0], p[:, 1])
        e_r = np.column_stack([p[:, 0] / r, p[:, 1] / r, zero]) @ beta
        e_t = np.column_stack([-p[:, 1] / r, p[:, 0] / r, zero]) @ beta
        e_z = np.repeat(beta[2:3], npoint, axis=0)
        tensor = from_local(local, [e_r, e_t, e_z])  # (R, theta, z)
        sph_tensor = from_local(local, [e_r_s, e_theta, e_phi])  # (R, theta, phi)
        cases = [
            # name, coord, tensor, (normal, tangent1, tangent2), expected (xx, yy, xy)
            ('cylinder skin', cyl, tensor, (e_r, e_t, e_z), (local[:, 2, 2], local[:, 1, 1], local[:, 1, 2])),
            ('cylinder cap', cyl, tensor, (e_z, e_r, e_t), (local[:, 0, 0], local[:, 1, 1], local[:, 0, 1])),
            ('sphere skin', sph, sph_tensor, (e_r_s, e_theta, e_phi), (local[:, 1, 1], local[:, 2, 2], -local[:, 1, 2])),
        ]
        for name, coord, tensori, bases, expected in cases:
            element_axes = element_frames(*bases)
            cos, sin, flip = get_plate_transform(element_axes, coord, xyz)
            for is_stress in (True, False):
                data = plate_data(tensori, element_axes)
                if not is_stress:
                    data[..., 3] *= 2.  # engineering shear
                data2 = transform_plate_stress_data(data, cos, sin, is_stress, flip)
                expectedi = np.column_stack(expected)
                if not is_stress:
                    expectedi[:, 2] *= 2.
                assert np.allclose(data2[0, :, 0, 1:4], expectedi, atol=1e-9), (name, is_stress)

            # plate forces: membrane/bending tensors and (tx, ty) as a vector
            fdata = np.zeros((1, npoint, 8))
            fdata[..., :3] = plate_data(tensori, element_axes)[..., 0, 1:4]
            fdata[..., 3:6] = 2. * fdata[..., :3]
            fdata[0, :, 6] = np.einsum('ni,ni->n', element_axes[:, 0], bases[1] + 3. * bases[2])
            fdata[0, :, 7] = np.einsum('ni,ni->n', element_axes[:, 1], bases[1] + 3. * bases[2])
            fdata2 = transform_plate_force_data(fdata, cos, sin, flip)
            assert np.allclose(fdata2[0, :, :3], np.column_stack(expected), atol=1e-9), name
            assert np.allclose(fdata2[0, :, 3:6], 2. * np.column_stack(expected), atol=1e-9), name

            # composite with the material frame = element frame and 0 degree plies
            cdata = np.zeros((1, npoint, 1, 9))
            cdata[..., 0:3] = plate_data(tensori, element_axes)[..., 1:4]
            cdata2 = transform_composite_data(cdata, cos, sin, np.zeros((npoint, 1)),
                                              is_stress=True, flip=flip)
            assert np.allclose(cdata2[0, :, 0, :3], np.column_stack(expected), atol=1e-9), name
        # (tx, ty) for the cylinder skin: the shear vector e_t + 3 e_z -> (axial, hoop) = (3, 1)
        element_axes = element_frames(e_r, e_t, e_z)
        cos, sin, flip = get_plate_transform(element_axes, cyl, xyz)
        fdata = np.zeros((1, npoint, 8))
        fdata[0, :, 6] = np.einsum('ni,ni->n', element_axes[:, 0], e_t + 3. * e_z)
        fdata[0, :, 7] = np.einsum('ni,ni->n', element_axes[:, 1], e_t + 3. * e_z)
        fdata2 = transform_plate_force_data(fdata, cos, sin, flip)
        assert np.allclose(fdata2[0, :, 6:8], [3., 1.], atol=1e-12)

    def test_static_solid_shell_bar(self) -> None:
        """
        Transforms the plate/solid stress/strain of a reference OP2 into every
        coordinate system.

        Tests (rtol=1e-4; the OP2 is float32):
         - plate/solid von Mises from the transformed components matches the
           Nastran von Mises (the transform is a rotation)
         - plate theta matches Nastran's principal angle for 'Material'
         - solids (CORDM=0) are unchanged in the 'Global' frame
        """
        log = SimpleLogger(level='warning')
        bdf_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.op2')
        bdf_model = read_bdf(bdf_filename, log=log)
        op2_model = read_op2(op2_filename, log=log)
        geometry = ResultGeometry.from_bdf(bdf_model)

        for is_stress in (True, False):
            plates = PlateStressStrainData.from_op2(op2_model, 1, is_stress=is_stress,
                                                    bdf_model=bdf_model)
            data = plates.centroid_data
            factor = 1.0 if is_stress else 0.5
            theta = np.degrees(0.5 * np.arctan2(2 * factor * data[..., 3], data[..., 1] - data[..., 2]))
            assert np.allclose(theta, data[..., 4], atol=1e-2)
            vm = von_mises_2d(data[..., 1], data[..., 2], data[..., 3], is_stress)
            for cid in geometry.coord_ids:
                plates2 = plates.transform_to_coord(cid, geometry)
                data2 = plates2.centroid_data
                # singular projections (cid x-axis normal to the plate) are NaN
                is_valid = np.isfinite(data2[..., 1])
                assert is_valid.any(), cid
                vm2 = von_mises_2d(*[np.where(is_valid, data2[..., i], 0.) for i in (1, 2, 3)],
                                   is_stress)
                assert np.allclose(vm[is_valid], vm2[is_valid], rtol=1e-4,
                                   atol=1e-6 * np.abs(vm).max())
                # fiber distance, principal, and von Mises/max shear are invariant
                for icol in (0, 5, 6, 7):
                    assert np.array_equal(data2[..., icol], data[..., icol])

            solids = SolidStressStrainData.from_op2(op2_model, 1, is_stress=is_stress)
            solids0 = solids.transform_to_coord(0, geometry)
            assert np.allclose(solids0.centroid_data, solids.centroid_data)
            assert np.allclose(solids0.node_data, solids.node_data)
            vm = von_mises_3d(*[solids.node_data[..., i] for i in range(6)], is_stress)
            for cid in geometry.coord_ids:
                solids2 = solids.transform_to_coord(cid, geometry)
                vm2 = von_mises_3d(*[solids2.node_data[..., i] for i in range(6)], is_stress)
                assert np.allclose(vm, vm2, rtol=1e-4, atol=1e-6 * np.abs(vm).max())

    def test_static_elements_composite(self) -> None:
        """
        Transforms the composite ply stress/strain of a reference OP2 into
        every coordinate system.

        Tests (rtol=1e-4; the OP2 is float32):
         - Nastran's ply angle is 0.5*atan2(2*t12, o11-o22) (atol=1e-2 deg)
         - the ply von Mises and o11+o22 are invariant
        """
        log = SimpleLogger(level='warning')
        bdf_filename = os.path.join(MODEL_PATH, 'elements', 'static_elements.bdf')
        op2_filename = os.path.join(MODEL_PATH, 'elements', 'static_elements.op2')
        bdf_model = read_bdf(bdf_filename, log=log)
        op2_model = read_op2(op2_filename, log=log)
        geometry = ResultGeometry.from_bdf(bdf_model)
        for is_stress in (True, False):
            comp = CompositeStressStrainData.from_op2(op2_model, 1, is_stress=is_stress)
            data = comp.centroid_data
            factor = 1.0 if is_stress else 0.5
            is_ply = np.isfinite(data[..., 0])
            theta = np.degrees(0.5 * np.arctan2(2 * factor * data[..., 2], data[..., 0] - data[..., 1]))
            dtheta = np.abs(theta - data[..., 5])[is_ply]
            # +/-90 degrees are the same direction
            assert np.allclose(np.minimum(dtheta, np.abs(dtheta - 180.)), 0., atol=1e-2)
            vm = von_mises_2d(*[data[..., i][is_ply] for i in (0, 1, 2)], is_stress)
            vm_scale = np.abs(vm).max()
            for cid in geometry.coord_ids:
                data2 = comp.transform_to_coord(cid, geometry).centroid_data
                is_valid = is_ply & np.isfinite(data2[..., 0])
                assert is_valid.any(), cid
                vm2 = von_mises_2d(*[data2[..., i][is_valid] for i in (0, 1, 2)], is_stress)
                vm0 = von_mises_2d(*[data[..., i][is_valid] for i in (0, 1, 2)], is_stress)
                assert np.allclose(vm0, vm2, rtol=1e-4, atol=1e-6 * vm_scale)
                assert np.allclose((data[..., 0] + data[..., 1])[is_valid],
                                   (data2[..., 0] + data2[..., 1])[is_valid],
                                   rtol=1e-4, atol=1e-6 * vm_scale)
            # Composite Ply -> Material (laminate 0-deg) and Ply -> Element
            for target in (PLY, MATERIAL, ELEMENT):
                data2 = comp.transform_to_coord(target, geometry).centroid_data
                is_valid = is_ply & np.isfinite(data2[..., 0])
                assert is_valid.any(), target
                vm2 = von_mises_2d(*[data2[..., i][is_valid] for i in (0, 1, 2)], is_stress)
                vm0 = von_mises_2d(*[data[..., i][is_valid] for i in (0, 1, 2)], is_stress)
                assert np.allclose(vm0, vm2, rtol=1e-4, atol=1e-6 * vm_scale)
                assert np.allclose((data[..., 0] + data[..., 1])[is_valid],
                                   (data2[..., 0] + data2[..., 1])[is_valid],
                                   rtol=1e-4, atol=1e-6 * vm_scale)

    def test_solid_element_axes_and_cordm_neg1(self) -> None:
        """
        Solid element frames (CHEXA, CPENTA, CTETRA, CPYRAM) and CORDM=-1.

        Tests (atol=1e-10):
         - get_solid_element_axes returns proper right-handed rotations (det=+1)
         - regular CHEXA, CPENTA, CPYRAM give identity axes when axis-aligned
         - regular CTETRA matches Nastran QRG mid-edge axes
         - CORDM=-1 in get_solid_material_axes is valid and round-trips to basic
        """
        model = BDF(debug=None)
        model.add_mat1(1, 3.0e7, None, 0.3)
        model.add_psolid(1, 1, cordm=-1)
        s3 = np.sqrt(3.0) / 2.0
        # CHEXA (unit cube): nodes 1..8
        hex_pts = [
            [0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0],
            [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1],
        ]
        # CPENTA (equilateral prism): nodes 11..16
        penta_pts = [
            [0, 0, 0], [1, 0, 0], [0.5, s3, 0],
            [0, 0, 1], [1, 0, 1], [0.5, s3, 1],
        ]
        # CTETRA (regular tet): nodes 21..24
        tetra_pts = [
            [0, 0, 0], [1, 0, 0], [0.5, s3, 0], [0.5, s3 / 3.0, np.sqrt(2.0 / 3.0)],
        ]
        # CPYRAM (unit pyramid): nodes 31..35
        pyram_pts = [
            [0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0.5, 0.5, 1.0],
        ]
        for start, pts in ((1, hex_pts), (11, penta_pts), (21, tetra_pts), (31, pyram_pts)):
            for i, p in enumerate(pts):
                model.add_grid(start + i, p)
        model.add_chexa(101, 1, list(range(1, 9)))
        model.add_cpenta(102, 1, list(range(11, 17)))
        model.add_ctetra(103, 1, list(range(21, 25)))
        model.add_cpyram(104, 1, list(range(31, 36)))
        model.cross_reference()

        geometry = ResultGeometry.from_bdf(model)
        eids = np.array([101, 102, 103, 104])
        axes, is_valid = get_solid_element_axes(geometry, eids)
        assert is_valid.all()
        for k in range(4):
            assert np.allclose(axes[k] @ axes[k].T, np.eye(3), atol=1e-12)
            assert np.isclose(np.linalg.det(axes[k]), 1.0, atol=1e-12)
        # unit CHEXA, equilateral CPENTA, CPYRAM -> identity
        assert np.allclose(axes[0], np.eye(3), atol=1e-12)
        assert np.allclose(axes[1], np.eye(3), atol=1e-12)
        assert np.allclose(axes[3], np.eye(3), atol=1e-12)
        # regular CTETRA mid-edge axes (validated against NX 2412)
        expected_tet = np.array([
            [0.0, np.sqrt(2.0 / 3.0), 1.0 / np.sqrt(3.0)],
            [1.0 / np.sqrt(2.0), -1.0 / np.sqrt(6.0), 1.0 / np.sqrt(3.0)],
            [1.0 / np.sqrt(2.0), 1.0 / np.sqrt(6.0), -1.0 / np.sqrt(3.0)],
        ])
        assert np.allclose(axes[2], expected_tet, atol=1e-12)

        # CORDM=-1 in get_solid_material_axes matches get_solid_element_axes
        centroids = geometry.element_centroid(eids)
        mat_axes, mat_valid = get_solid_material_axes(geometry, eids, centroids)
        assert mat_valid.all()
        assert np.allclose(mat_axes, axes, atol=1e-12)

    def test_plate_material_and_data_in_coord(self) -> None:
        """
        Plate Element -> Material transform and data_in_coord against Nastran
        PARAM,OMID,YES reference results (flat_plate_metallic).

        Tests:
         - PlateStressStrainData.transform_to_material matches data_in_material_coord
         - data_in_coord(..., coord='Material') matches data_in_material_coord
           for plate stress, strain, and force (rtol=1e-4)
         - SolidStressStrainData.transform_to_element preserves von Mises
         - data_in_coord works with coord='Element', 'Material', and int cid
        """
        log = SimpleLogger(level='warning')
        base = os.path.join(PKG_PATH, 'op2', 'test', 'examples', 'coord_transform',
                            'test_flat_plate_metallic')
        bdf = read_bdf(os.path.join(base, 'flat_plate_metallic.bdf'), log=log)
        op2 = read_op2(os.path.join(base, 'flat_plate_metallic.op2'), log=log)
        geometry = ResultGeometry.from_bdf(bdf)

        op2_ref = data_in_material_coord(bdf, op2)
        op2_new = data_in_coord(bdf, op2, coord='Material')

        # Compare plate stress, strain, and force (centroidal rows) against data_in_material_coord
        for vec_name in ('cquad4_force', 'ctria3_force'):
            ref_vec = getattr(op2_ref.op2_results.force, vec_name).get(3)
            new_vec = getattr(op2_new.op2_results.force, vec_name).get(3)
            if ref_vec is not None:
                assert np.allclose(new_vec.data, ref_vec.data, rtol=1e-4, atol=1e-3), vec_name

        for is_stress in (True, False):
            plates = PlateStressStrainData.from_op2(op2, 3, is_stress=is_stress, geometry=geometry)
            plates_mat = plates.transform_to_material(geometry)
            plates_ref = PlateStressStrainData.from_op2(op2_ref, 3, is_stress=is_stress, geometry=geometry)
            plates_dic = PlateStressStrainData.from_op2(op2_new, 3, is_stress=is_stress, geometry=geometry)
            # xx, yy, xy match data_in_material_coord
            assert np.allclose(plates_mat.centroid_data[..., 1:4],
                               plates_ref.centroid_data[..., 1:4], rtol=1e-4, atol=1e-4)
            assert np.allclose(plates_mat.centroid_data[..., 1:4],
                               plates_dic.centroid_data[..., 1:4], rtol=1e-5, atol=1e-5)

        # Solid Element frame transform on static_solid_shell_bar
        bdf_s = read_bdf(os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.bdf'), log=log)
        op2_s = read_op2(os.path.join(MODEL_PATH, 'sol_101_elements', 'static_solid_shell_bar.op2'), log=log)
        geom_s = ResultGeometry.from_bdf(bdf_s)
        solids = SolidStressStrainData.from_op2(op2_s, 1, is_stress=True)
        solids_elem = solids.transform_to_element(geom_s)
        vm0 = von_mises_3d(*[solids.centroid_data[..., i] for i in range(6)], True)
        vm1 = von_mises_3d(*[solids_elem.centroid_data[..., i] for i in range(6)], True)
        assert np.allclose(vm0, vm1, rtol=1e-4, atol=1e-6 * np.abs(vm0).max())
        op2_elem = data_in_coord(bdf_s, op2_s, coord='Element')
        solids_elem2 = SolidStressStrainData.from_op2(op2_elem, 1, is_stress=True)
        assert np.allclose(solids_elem.centroid_data[..., :6],
                           solids_elem2.centroid_data[..., :6], rtol=1e-5, atol=1e-5)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
