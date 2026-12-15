"""
Parametric mesh generators.

Every generator returns a ``Mesh`` (0-based connectivity, basic frame).
Combine them with ``Mesh.merge``/``Mesh.equivalence``, position them with
``translate``/``rotate``/``mirror``, then write them with
``Mesh.add_to_model``.

Conventions
-----------
- shell normals point "outward": +z for flat plates/disks, away from the
  axis for revolved bodies, out of the box for ``box_shell``
- solids have positive volume (CHEXA/CPENTA bottom face normal points
  toward the top face)
- revolved bodies are revolved about the x-axis; theta is measured from
  +y toward +z
- station arrays (``x=``, ``y=``, ``r=``) override the uniform ``n*``
  spacing so meshes can be biased/refined parametrically

Generators
----------
lines   : line, polyline
shells  : quad_patch, plate, annulus, disk, box_shell,
          revolve, cylinder, cone, sphere, tangent_ogive
solids  : extrude, box_solid, solid_cylinder, tube_solid
stiffened : stiffened_panel, stiffened_cylinder

TODO: wing box (spars/ribs/skins from planform + airfoil), CQUAD8/CTRIA6
"""
from __future__ import annotations

import numpy as np

from pyNastran.bdf.cards.aero.utils import (
    elements_from_quad, points_elements_from_quad_points)
from pyNastran.dev.bdf_vectorized3.mesh.mesh import Mesh


# ----------------------------------------------------------------------
# lines
def polyline(points: np.ndarray, etype: str='CBAR', pid: int=1,
             orientation: np.ndarray | list[float] | None=(0., 0., 1.),
             closed: bool=False) -> Mesh:
    """
    Line elements connecting consecutive points.

    Parameters
    ----------
    points : (npoints, 3) float ndarray
        the nodes in order
    etype : str; default='CBAR'
        CBAR, CBEAM or CROD
    pid : int; default=1
        property id
    orientation : (3, ) or (nelements, 3) float ndarray; default=(0, 0, 1)
        CBAR/CBEAM orientation vector (ignored for CROD)
    closed : bool; default=False
        connect the last point back to the first
    """
    points = np.asarray(points, dtype='float64').reshape(-1, 3)
    npoints = len(points)
    assert npoints >= 2, npoints
    i1 = np.arange(npoints - 1)
    nodes = np.column_stack([i1, i1 + 1])
    if closed:
        nodes = np.vstack([nodes, [npoints - 1, 0]])
    mesh = Mesh(points)
    etype = etype.upper()
    orient = None if etype == 'CROD' else orientation
    mesh.add_elements(etype, nodes, pid=pid, orientation=orient)
    return mesh


def line(p1: np.ndarray | list[float], p2: np.ndarray | list[float],
         nelements: int, etype: str='CBAR', pid: int=1,
         orientation: np.ndarray | list[float] | None=(0., 0., 1.),
         s: np.ndarray | None=None) -> Mesh:
    """
    Straight line from p1 to p2.

    Parameters
    ----------
    nelements : int
        number of elements (ignored if s is given)
    s : (npoints, ) float ndarray; default=None
        normalized stations in [0, 1] (for biased spacing)
    """
    p1 = np.asarray(p1, dtype='float64')
    p2 = np.asarray(p2, dtype='float64')
    s = np.linspace(0., 1., nelements + 1) if s is None else np.asarray(s, dtype='float64')
    points = p1 + s[:, np.newaxis] * (p2 - p1)
    return polyline(points, etype=etype, pid=pid, orientation=orientation)


# ----------------------------------------------------------------------
# flat shells
def structured_shell(grid: np.ndarray, pid: int=1) -> Mesh:
    """
    CQUAD4s from a structured (ni, nj, 3) grid of points.

    The normal is e_i x e_j.  Coincident points (closed seams, collapsed
    axes) are not merged; call ``equivalence``.
    """
    ni, nj, ndim = grid.shape
    assert ndim == 3, grid.shape
    mesh = Mesh(grid.reshape(-1, 3))
    mesh.add_elements('CQUAD4', elements_from_quad(ni, nj, dtype='int64'), pid=pid)
    return mesh


def quad_patch(p1: np.ndarray | list[float], p2: np.ndarray | list[float],
               p3: np.ndarray | list[float], p4: np.ndarray | list[float],
               n12: int, n14: int, pid: int=1,
               s12: np.ndarray | None=None, s14: np.ndarray | None=None) -> Mesh:
    """
    Bilinear CQUAD4 patch from 4 corner points (p1-p2-p3-p4 counterclockwise).

    Parameters
    ----------
    n12 / n14 : int
        elements in the p1->p2 / p1->p4 directions
    s12 / s14 : float ndarray; default=None
        normalized stations in [0, 1] that override n12/n14

    Notes
    -----
    The normal is (p2 - p1) x (p4 - p1).
    """
    s12 = np.linspace(0., 1., n12 + 1) if s12 is None else np.asarray(s12, dtype='float64')
    s14 = np.linspace(0., 1., n14 + 1) if s14 is None else np.asarray(s14, dtype='float64')
    points, elements = points_elements_from_quad_points(
        p1, p2, p3, p4, s12, s14, dtype='int64')
    mesh = Mesh(points)
    mesh.add_elements('CQUAD4', elements, pid=pid)
    return mesh


def plate(length: float, width: float, nx: int, ny: int, pid: int=1,
          x: np.ndarray | None=None, y: np.ndarray | None=None) -> Mesh:
    """
    Flat plate in the xy plane from (0, 0) to (length, width); normal +z.

    Parameters
    ----------
    x / y : float ndarray; default=None
        absolute stations that override length/nx and width/ny
    """
    x = np.linspace(0., length, nx + 1) if x is None else np.asarray(x, dtype='float64')
    y = np.linspace(0., width, ny + 1) if y is None else np.asarray(y, dtype='float64')
    xv, yv = np.meshgrid(x, y, indexing='ij')
    grid = np.stack([xv, yv, np.zeros_like(xv)], axis=-1)
    return structured_shell(grid, pid=pid)


def annulus(r_inner: float, r_outer: float, nr: int, ntheta: int, pid: int=1,
            theta_start: float=0., theta_end: float=360.,
            r: np.ndarray | None=None) -> Mesh:
    """
    Flat annulus/sector in the xy plane centered at the origin; normal +z.

    r_inner=0 gives a disk (center ring collapses to CTRIA3s).
    theta is in degrees, measured from +x toward +y.
    """
    r = np.linspace(r_inner, r_outer, nr + 1) if r is None else np.asarray(r, dtype='float64')
    theta = np.radians(np.linspace(theta_start, theta_end, ntheta + 1))
    rv, tv = np.meshgrid(r, theta, indexing='ij')
    grid = np.stack([rv * np.cos(tv), rv * np.sin(tv), np.zeros_like(rv)], axis=-1)
    return structured_shell(grid, pid=pid).equivalence()


def disk(radius: float, nr: int, ntheta: int, pid: int=1) -> Mesh:
    """Flat disk in the xy plane; CTRIA3s at the center, CQUAD4s elsewhere."""
    return annulus(0., radius, nr, ntheta, pid=pid)


def box_shell(lx: float, ly: float, lz: float, nx: int, ny: int, nz: int,
              pid: int=1) -> Mesh:
    """Closed box surface from (0, 0, 0) to (lx, ly, lz); outward normals."""
    faces = [
        # (p1, p2, p3, p4, n12, n14) with (p2-p1) x (p4-p1) outward
        ([0, 0, 0], [0, ly, 0], [lx, ly, 0], [lx, 0, 0], ny, nx),      # -z
        ([0, 0, lz], [lx, 0, lz], [lx, ly, lz], [0, ly, lz], nx, ny),  # +z
        ([0, 0, 0], [lx, 0, 0], [lx, 0, lz], [0, 0, lz], nx, nz),      # -y
        ([0, ly, 0], [0, ly, lz], [lx, ly, lz], [lx, ly, 0], nz, nx),  # +y
        ([0, 0, 0], [0, 0, lz], [0, ly, lz], [0, ly, 0], nz, ny),      # -x
        ([lx, 0, 0], [lx, ly, 0], [lx, ly, lz], [lx, 0, lz], ny, nz),  # +x
    ]
    patches = [quad_patch(p1, p2, p3, p4, n12, n14, pid=pid)
               for p1, p2, p3, p4, n12, n14 in faces]
    return patches[0].merge(*patches[1:]).equivalence()


# ----------------------------------------------------------------------
# revolved shells
def revolve(x: np.ndarray, r: np.ndarray, ntheta: int, pid: int=1,
            theta_start: float=0., theta_end: float=360.) -> Mesh:
    """
    Revolves an (x, r) profile about the x-axis.

    Parameters
    ----------
    x / r : (nstations, ) float ndarray
        profile stations; r >= 0.  r=0 points collapse to the axis (CTRIA3)
    ntheta : int
        elements around the circumference (over theta_start->theta_end)
    theta_start / theta_end : float; default=0/360
        degrees, from +y toward +z

    Notes
    -----
    The normal points away from the axis when x increases along the
    profile; reverse the profile (or call ``flip_normals``) otherwise.
    """
    x = np.asarray(x, dtype='float64')
    r = np.asarray(r, dtype='float64')
    assert x.shape == r.shape and x.ndim == 1, (x.shape, r.shape)
    assert np.all(r >= 0.), r
    theta = np.radians(np.linspace(theta_start, theta_end, ntheta + 1))
    # i=theta, j=profile -> normal = e_theta x e_x = outward
    tv, xv = np.meshgrid(theta, x, indexing='ij')
    unused_tv, rv = np.meshgrid(theta, r, indexing='ij')
    grid = np.stack([xv, rv * np.cos(tv), rv * np.sin(tv)], axis=-1)
    return structured_shell(grid, pid=pid).equivalence()


def cylinder(radius: float, length: float, nx: int, ntheta: int, pid: int=1,
             x: np.ndarray | None=None,
             theta_start: float=0., theta_end: float=360.) -> Mesh:
    """Open cylinder along x from 0 to length; outward normals."""
    x = np.linspace(0., length, nx + 1) if x is None else np.asarray(x, dtype='float64')
    return revolve(x, np.full(x.shape, radius), ntheta, pid=pid,
                   theta_start=theta_start, theta_end=theta_end)


def cone(radius1: float, radius2: float, length: float, nx: int, ntheta: int,
         pid: int=1, theta_start: float=0., theta_end: float=360.) -> Mesh:
    """Cone/frustum along x; radius1 at x=0, radius2 at x=length (0 -> apex)."""
    x = np.linspace(0., length, nx + 1)
    r = np.linspace(radius1, radius2, nx + 1)
    return revolve(x, r, ntheta, pid=pid, theta_start=theta_start, theta_end=theta_end)


def sphere(radius: float, nphi: int, ntheta: int, pid: int=1) -> Mesh:
    """Sphere centered at the origin, poles on the x-axis; outward normals."""
    phi = np.linspace(0., np.pi, nphi + 1)
    x = -radius * np.cos(phi)
    r = radius * np.sin(phi)
    r[[0, -1]] = 0.
    return revolve(x, r, ntheta, pid=pid)


def tangent_ogive(length: float, radius: float, nx: int, ntheta: int,
                  pid: int=1) -> Mesh:
    """
    Tangent-ogive nose cone; tip at x=0, base radius at x=length.

    r(x) = sqrt(rho^2 - (L - x)^2) + R - rho,  rho = (R^2 + L^2) / (2 R)
    """
    rho = (radius ** 2 + length ** 2) / (2. * radius)
    x = np.linspace(0., length, nx + 1)
    r = np.sqrt(rho ** 2 - (length - x) ** 2) + radius - rho
    r[0] = 0.
    r = np.clip(r, 0., None)
    return revolve(x, r, ntheta, pid=pid)


# ----------------------------------------------------------------------
# solids
def extrude(shell: Mesh, thickness: float, nlayers: int=1, pid: int=1,
            direction: np.ndarray | list[float] | None=None) -> Mesh:
    """
    Extrudes CQUAD4/CTRIA3s into CHEXA/CPENTA layers.

    Parameters
    ----------
    shell : Mesh
        mesh with CQUAD4/CTRIA3 elements (other elements are ignored)
    thickness : float
        total thickness; negative extrudes against the normal/direction
    nlayers : int; default=1
        solid layers through the thickness
    direction : (3, ) float ndarray; default=None
        fixed extrusion direction; None -> area-weighted node normals

    Notes
    -----
    With node normals, nodes are offset along the averaged normal, so
    the layer thickness at a corner/crease is not exactly ``thickness``
    measured normal to each face.
    """
    assert nlayers >= 1, nlayers
    if direction is None:
        offset_dir = shell.node_normals()
    else:
        direction = np.asarray(direction, dtype='float64')
        offset_dir = np.broadcast_to(direction / np.linalg.norm(direction),
                                     shell.xyz.shape)
    levels = np.linspace(0., thickness, nlayers + 1)
    nnodes = shell.nnodes
    xyz = (shell.xyz[np.newaxis, :, :] +
           levels[:, np.newaxis, np.newaxis] * offset_dir[np.newaxis, :, :])
    solid = Mesh(xyz.reshape(-1, 3))

    layer_offset = (np.arange(nlayers) * nnodes)[:, np.newaxis, np.newaxis]
    for shell_type, solid_type in (('CQUAD4', 'CHEXA'), ('CTRIA3', 'CPENTA')):
        if shell_type not in shell.elements:
            continue
        nodes = shell.elements[shell_type]
        bottom = nodes[np.newaxis, :, :] + layer_offset
        top = bottom + nnodes
        elements = np.concatenate([bottom, top], axis=-1).reshape(-1, 2 * nodes.shape[1])
        solid.add_elements(solid_type, elements, pid=pid)

    if thickness < 0.:
        solid._flip_handedness()
    solid._remove_unused_nodes()
    return solid


def box_solid(lx: float, ly: float, lz: float, nx: int, ny: int, nz: int,
              pid: int=1) -> Mesh:
    """CHEXA block from (0, 0, 0) to (lx, ly, lz)."""
    return extrude(plate(lx, ly, nx, ny), lz, nlayers=nz, pid=pid,
                   direction=[0., 0., 1.])


def solid_cylinder(radius: float, length: float, nr: int, ntheta: int,
                   nx: int, pid: int=1) -> Mesh:
    """Solid cylinder along x (CPENTA core, CHEXA elsewhere)."""
    face = disk(radius, nr, ntheta).rotate([0., 1., 0.], 90.)  # normal +z -> +x
    return extrude(face, length, nlayers=nx, pid=pid, direction=[1., 0., 0.])


def tube_solid(r_inner: float, r_outer: float, length: float,
               nr: int, nx: int, ntheta: int, pid: int=1) -> Mesh:
    """Thick-walled tube along x (CHEXA), nr layers through the wall."""
    assert 0. < r_inner < r_outer, (r_inner, r_outer)
    inner = cylinder(r_inner, length, nx, ntheta)
    # node normals on a closed faceted circle are exactly radial
    return extrude(inner, r_outer - r_inner, nlayers=nr, pid=pid)


# ----------------------------------------------------------------------
# stiffened structures
def stiffened_panel(length: float, width: float, nx: int, ny: int,
                    stringer_y: np.ndarray | list[float],
                    pid_skin: int=1, pid_stringer: int=2,
                    etype: str='CBAR') -> Mesh:
    """
    Flat xy-plane panel with x-direction stringers sharing the skin nodes.

    Parameters
    ----------
    stringer_y : float ndarray
        y locations of the stringers; added to the uniform y stations
    etype : str; default='CBAR'
        CBAR/CBEAM/CROD; bar orientation is +z (the skin normal)
    """
    stringer_y = np.asarray(stringer_y, dtype='float64')
    assert np.all((stringer_y >= 0.) & (stringer_y <= width)), stringer_y
    y = np.union1d(np.linspace(0., width, ny + 1), stringer_y)
    x = np.linspace(0., length, nx + 1)
    mesh = plate(length, width, nx, ny, pid=pid_skin, x=x, y=y)

    nyp = len(y)
    for ys in stringer_y:
        j = int(np.argmin(np.abs(y - ys)))
        node_line = np.arange(len(x)) * nyp + j
        _add_line_through(mesh, node_line, etype, pid_stringer, closed=False,
                          orientation=[0., 0., 1.])
    return mesh


def stiffened_cylinder(radius: float, length: float, nx: int, ntheta: int,
                       nstringers: int, frame_x: np.ndarray | list[float],
                       pid_skin: int=1, pid_stringer: int=2, pid_frame: int=3,
                       etype: str='CBAR') -> Mesh:
    """
    Cylinder along x with evenly spaced stringers and ring frames.

    Stringers and frames share the skin nodes; bar orientation is radial.

    Parameters
    ----------
    ntheta : int
        circumferential elements; must be a multiple of nstringers
    nstringers : int
        number of stringers (first at theta=0, i.e. +y); 0 for none
    frame_x : float ndarray
        x locations of the ring frames; added to the uniform x stations
    """
    if nstringers:
        assert ntheta % nstringers == 0, (
            f'ntheta={ntheta} must be a multiple of nstringers={nstringers}')
    frame_x = np.asarray(frame_x, dtype='float64')
    x = np.union1d(np.linspace(0., length, nx + 1), frame_x)
    mesh = cylinder(radius, length, nx, ntheta, pid=pid_skin, x=x)

    xyz = mesh.xyz
    tol = 1e-6 * max(radius, length)
    theta_node = np.arctan2(xyz[:, 2], xyz[:, 1])
    for istringer in range(nstringers):
        theta = 2. * np.pi * istringer / nstringers
        dtheta = np.angle(np.exp(1j * (theta_node - theta)))
        inodes = np.where(np.abs(dtheta) * radius < tol)[0]
        inodes = inodes[np.argsort(xyz[inodes, 0])]
        _add_line_through(mesh, inodes, etype, pid_stringer, closed=False,
                          orientation='radial')
    for xf in frame_x:
        inodes = np.where(np.abs(xyz[:, 0] - xf) < tol)[0]
        inodes = inodes[np.argsort(np.mod(theta_node[inodes], 2. * np.pi))]
        _add_line_through(mesh, inodes, etype, pid_frame, closed=True,
                          orientation='radial')
    return mesh


def _add_line_through(mesh: Mesh, inodes: np.ndarray, etype: str, pid: int,
                      closed: bool, orientation: list[float] | str) -> None:
    """Adds line elements connecting existing nodes in order."""
    inodes = np.asarray(inodes, dtype='int64')
    nodes = np.column_stack([inodes[:-1], inodes[1:]])
    if closed:
        nodes = np.vstack([nodes, [inodes[-1], inodes[0]]])
    etype = etype.upper()
    if etype == 'CROD':
        orient = None
    elif isinstance(orientation, str):
        assert orientation == 'radial', orientation
        mid = mesh.xyz[nodes].mean(axis=1)
        orient = np.column_stack([np.zeros(len(mid)), mid[:, 1], mid[:, 2]])
    else:
        orient = orientation
    mesh.add_elements(etype, nodes, pid=pid, orientation=orient)
