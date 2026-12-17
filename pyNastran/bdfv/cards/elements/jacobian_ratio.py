"""
Jacobian ratio element quality check for shells and solids.

The Jacobian ratio is the smallest Jacobian determinant sampled at the
element's corner nodes divided by the largest absolute one::

    jacobian_ratio = min(det J) / max(|det J|)

- 1.0  : ideal (parallelogram / parallelepiped, straight midside nodes)
- (0, 1): distorted; the farther from 1, the worse
- <= 0 : degenerate or inverted (a concave quad, a folded hex, a
         midside node pulled past the quarter point, ...)

Notes
-----
- det J is sampled at the corner nodes in parametric space (the HyperMesh /
  Abaqus "Jacobian ratio at nodes" style), not at the Gauss points. Corner
  sampling is the stricter check: a quad with a 180 degree corner has det J = 0
  at that corner but is still positive at the 2x2 Gauss points.
- Linear triangles and tetrahedra have a constant Jacobian, so their ratio is
  always 1.0 unless the element is degenerate.
- Shell det J is the in-plane area scale ``(dX/dxi x dX/deta) . n``, where n is
  the unit normal of the element's diagonals (quads) or corners (triangles).
  Projecting onto n (rather than taking the norm) keeps the sign, so concave
  and bow-tie quads go negative.
- Missing midside nodes (blank/0 on CTETRA/CPENTA/CHEXA/CTRIA6/CQUAD8) are
  placed at the straight edge midpoint, so partially quadratic elements are
  handled.
- Midside node order follows the NX QRG: CHEXA G9-G12 bottom, G13-G16
  vertical, G17-G20 top; CPENTA G7-G9 bottom, G10-G12 vertical, G13-G15 top.

TODO: CPYRAM uses its 5 corner nodes only (midside nodes 6-13 are ignored).
    det J of the collapsed-hex pyramid mapping is 0 at the apex, so each base
    corner is scored with the volume of the tetrahedron
    (corner, next corner, previous corner, apex) instead.
TODO: CQUAD uses nodes 1-8 (serendipity); the center node 9 is ignored.

"""
from __future__ import annotations
from typing import Callable, TYPE_CHECKING

import numpy as np

from .shell_mass import _dshape_quad4, _dshape_quad8, _dshape_tri6
from .solid_volume import _dshape_chexa20, _dshape_cpenta15, _dshape_ctetra10
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.dev.bdf_vectorized3.cards.grid import GRID


# parametric corner coordinates
_QUAD_CORNERS = [(-1., -1.), (1., -1.), (1., 1.), (-1., 1.)]
_TRI_CORNERS = [(1., 0.), (0., 1.), (0., 0.)]  # L1=xi, L2=eta, L3=1-xi-eta
_HEXA_CORNERS = [
    (-1., -1., -1.), (1., -1., -1.), (1., 1., -1.), (-1., 1., -1.),
    (-1., -1., 1.), (1., -1., 1.), (1., 1., 1.), (-1., 1., 1.),
]
_PENTA_CORNERS = [
    (1., 0., -1.), (0., 1., -1.), (0., 0., -1.),
    (1., 0., 1.), (0., 1., 1.), (0., 0., 1.),
]
_TETRA_CORNERS = [(1., 0., 0.), (0., 1., 0.), (0., 0., 1.), (0., 0., 0.)]

# midside node -> (corner a, corner b) in Nastran order (0-based)
_TRIA6_EDGES = [(0, 1), (1, 2), (2, 0)]
_QUAD8_EDGES = [(0, 1), (1, 2), (2, 3), (3, 0)]
_TETRA10_EDGES = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]
_PENTA15_EDGES = [(0, 1), (1, 2), (2, 0),
                  (0, 3), (1, 4), (2, 5),
                  (3, 4), (4, 5), (5, 3)]
_HEXA20_EDGES = [(0, 1), (1, 2), (2, 3), (3, 0),
                 (0, 4), (1, 5), (2, 6), (3, 7),
                 (4, 5), (5, 6), (6, 7), (7, 4)]


def _ratio(det_j: np.ndarray) -> np.ndarray:
    """
    min(det J) / max(|det J|) per element

    Parameters
    ----------
    det_j : (nelements, nsample) np.ndarray
        Jacobian determinant at each sample point

    Returns
    -------
    jacobian_ratio : (nelements,) np.ndarray
        nan if every det J is 0 (fully collapsed element)

    """
    max_abs = np.abs(det_j).max(axis=1)
    with np.errstate(divide='ignore', invalid='ignore'):
        ratio = det_j.min(axis=1) / max_abs
    ratio[max_abs == 0.] = np.nan
    return ratio


def _element_xyz(grid: GRID, nodes: np.ndarray,
                 edges: list[tuple[int, int]]) -> np.ndarray:
    """
    Gets the node xyz in the basic frame for each element, placing missing
    midside nodes (0/blank) at the straight edge midpoint.

    Parameters
    ----------
    grid : GRID
        the grid card
    nodes : (nelements, ncorner + nmid) np.ndarray
        node ids; the last ``len(edges)`` columns are the midside nodes
    edges : list[tuple[int, int]]
        (corner a, corner b) for each midside node in Nastran order;
        [] for a linear element

    Returns
    -------
    xyz : (nelements, ncorner + nmid, 3) np.ndarray

    """
    nid = grid.node_id
    xyz_cid0 = grid.xyz_cid0()
    nelements, nnodes = nodes.shape
    ncorner = nnodes - len(edges)
    xyz = np.full((nelements, nnodes, 3), np.nan, dtype='float64')
    is_node = nodes > 0
    inode = np.searchsorted(nid, nodes[is_node])
    assert np.array_equal(nid[inode], nodes[is_node]), 'missing GRID'
    xyz[is_node] = xyz_cid0[inode]
    for imid, (ia, ib) in enumerate(edges):
        icol = ncorner + imid
        missing = ~is_node[:, icol]
        xyz[missing, icol] = (xyz[missing, ia] + xyz[missing, ib]) / 2.
    return xyz


def _shell_normal(xyz: np.ndarray, ncorner: int) -> np.ndarray:
    """unit normal from the diagonals (quads) or the corners (triangles)"""
    if ncorner == 4:
        normal = np.cross(xyz[:, 2] - xyz[:, 0], xyz[:, 3] - xyz[:, 1])
    else:
        normal = np.cross(xyz[:, 1] - xyz[:, 0], xyz[:, 2] - xyz[:, 0])
    norm = np.linalg.norm(normal, axis=1)
    norm[norm == 0.] = 1.  # collapsed element; det J = 0 -> ratio = nan
    return normal / norm[:, np.newaxis]


def _shell_jacobian_ratio(xyz: np.ndarray, ncorner: int,
                          corners: list[tuple[float, float]],
                          dshape_func: Callable[[float, float], np.ndarray]) -> np.ndarray:
    """
    Jacobian ratio for an isoparametric shell

    Parameters
    ----------
    xyz : (nelements, nnodes, 3) np.ndarray
        node locations; nnodes must match dshape_func
    ncorner : int
        3 (tri) or 4 (quad)
    corners : list[tuple[float, float]]
        parametric (xi, eta) of each corner
    dshape_func : Callable[[float, float], np.ndarray]
        (xi, eta) -> (nnodes, 2) shape function derivatives

    Returns
    -------
    jacobian_ratio : (nelements,) np.ndarray

    """
    normal = _shell_normal(xyz, ncorner)
    det_j = np.zeros((xyz.shape[0], len(corners)), dtype='float64')
    for i, (xi, eta) in enumerate(corners):
        dN = dshape_func(xi, eta)  # (nnodes, 2)
        dx_dxi = np.einsum('k,eki->ei', dN[:, 0], xyz)
        dx_deta = np.einsum('k,eki->ei', dN[:, 1], xyz)
        det_j[:, i] = np.einsum('ei,ei->e', np.cross(dx_dxi, dx_deta), normal)
    return _ratio(det_j)


def _solid_jacobian_ratio(xyz: np.ndarray,
                          corners: list[tuple[float, float, float]],
                          dshape_func: Callable[[float, float, float], np.ndarray],
                          sign: float=1.0) -> np.ndarray:
    """
    Jacobian ratio for an isoparametric solid

    Parameters
    ----------
    xyz : (nelements, nnodes, 3) np.ndarray
        node locations; nnodes must match dshape_func
    corners : list[tuple[float, float, float]]
        parametric (xi, eta, zeta) of each corner
    dshape_func : Callable[[float, float, float], np.ndarray]
        (xi, eta, zeta) -> (nnodes, 3) shape function derivatives
    sign : float; default=1.0
        -1.0 if the parametric mapping is left-handed relative to the
        Nastran node ordering

    Returns
    -------
    jacobian_ratio : (nelements,) np.ndarray

    """
    det_j = np.zeros((xyz.shape[0], len(corners)), dtype='float64')
    for i, (xi, eta, zeta) in enumerate(corners):
        dN = dshape_func(xi, eta, zeta)  # (nnodes, 3)
        jac = np.einsum('kj,eki->eji', dN, xyz)
        det_j[:, i] = sign * np.linalg.det(jac)
    return _ratio(det_j)


def tria_jacobian_ratio(grid: GRID, nodes: np.ndarray) -> np.ndarray:
    """
    Jacobian ratio for CTRIA3/CTRIAR (3 nodes) and CTRIA6 (6 nodes)

    Parameters
    ----------
    grid : GRID
        the grid card
    nodes : (nelements, 3 or 6) np.ndarray
        node ids

    Returns
    -------
    jacobian_ratio : (nelements,) np.ndarray
        1.0 for a non-degenerate linear triangle

    """
    edges = _TRIA6_EDGES if nodes.shape[1] == 6 else []
    xyz = _element_xyz(grid, nodes, edges)
    if not edges:
        # constant Jacobian; place the midside nodes on the edges
        xyz = np.concatenate([xyz] + [(xyz[:, [a]] + xyz[:, [b]]) / 2. for a, b in _TRIA6_EDGES], axis=1)
    return _shell_jacobian_ratio(xyz, 3, _TRI_CORNERS, _dshape_tri6)


def quad_jacobian_ratio(grid: GRID, nodes: np.ndarray) -> np.ndarray:
    """
    Jacobian ratio for CQUAD4/CQUADR (4 nodes), CQUAD8 (8 nodes) and
    CQUAD (9 nodes; the center node is ignored)

    Parameters
    ----------
    grid : GRID
        the grid card
    nodes : (nelements, 4, 8 or 9) np.ndarray
        node ids

    Returns
    -------
    jacobian_ratio : (nelements,) np.ndarray

    """
    if nodes.shape[1] == 4:
        xyz = _element_xyz(grid, nodes, [])
        return _shell_jacobian_ratio(xyz, 4, _QUAD_CORNERS, _dshape_quad4)
    xyz = _element_xyz(grid, nodes[:, :8], _QUAD8_EDGES)
    return _shell_jacobian_ratio(xyz, 4, _QUAD_CORNERS, _dshape_quad8)


def tetra_jacobian_ratio(grid: GRID, nodes: np.ndarray) -> np.ndarray:
    """
    Jacobian ratio for CTETRA (4 or 10 nodes)

    Parameters
    ----------
    grid : GRID
        the grid card
    nodes : (nelements, 4 or 10) np.ndarray
        node ids; blank midside nodes are 0

    Returns
    -------
    jacobian_ratio : (nelements,) np.ndarray

    """
    nodes = _pad_nodes(nodes, 10)
    xyz = _element_xyz(grid, nodes, _TETRA10_EDGES)
    # det J = det[x1-x4, x2-x4, x3-x4] for (L1, L2, L3) = (xi, eta, zeta), which
    # is negative for Nastran's positive-volume ordering
    # ((x2-x1) x (x3-x1)) . (x4-x1) > 0, so flip the sign
    return _solid_jacobian_ratio(xyz, _TETRA_CORNERS, _dshape_ctetra10, sign=-1.0)


def penta_jacobian_ratio(grid: GRID, nodes: np.ndarray) -> np.ndarray:
    """
    Jacobian ratio for CPENTA (6 or 15 nodes)

    Parameters
    ----------
    grid : GRID
        the grid card
    nodes : (nelements, 6 or 15) np.ndarray
        node ids; blank midside nodes are 0

    Returns
    -------
    jacobian_ratio : (nelements,) np.ndarray

    """
    nodes = _pad_nodes(nodes, 15)
    xyz = _element_xyz(grid, nodes, _PENTA15_EDGES)
    return _solid_jacobian_ratio(xyz, _PENTA_CORNERS, _dshape_cpenta15)


def hexa_jacobian_ratio(grid: GRID, nodes: np.ndarray) -> np.ndarray:
    """
    Jacobian ratio for CHEXA (8 or 20 nodes)

    Parameters
    ----------
    grid : GRID
        the grid card
    nodes : (nelements, 8 or 20) np.ndarray
        node ids; blank midside nodes are 0

    Returns
    -------
    jacobian_ratio : (nelements,) np.ndarray

    """
    nodes = _pad_nodes(nodes, 20)
    xyz = _element_xyz(grid, nodes, _HEXA20_EDGES)
    return _solid_jacobian_ratio(xyz, _HEXA_CORNERS, _dshape_chexa20)


def pyram_jacobian_ratio(grid: GRID, nodes: np.ndarray) -> np.ndarray:
    """
    Jacobian ratio for CPYRAM using the 5 corner nodes

    Each base corner is scored with 6x the volume of the tetrahedron
    (corner, next corner, previous corner, apex), which is the linear
    pyramid's det J at that corner up to a constant.

    Parameters
    ----------
    grid : GRID
        the grid card
    nodes : (nelements, 5 or 13) np.ndarray
        node ids; only the first 5 are used

    Returns
    -------
    jacobian_ratio : (nelements,) np.ndarray

    """
    xyz = _element_xyz(grid, nodes[:, :5], [])
    apex = xyz[:, 4]
    det_j = np.zeros((xyz.shape[0], 4), dtype='float64')
    for i in range(4):
        corner = xyz[:, i]
        next_corner = xyz[:, (i + 1) % 4]
        prev_corner = xyz[:, (i - 1) % 4]
        det_j[:, i] = np.einsum(
            'ei,ei->e',
            np.cross(next_corner - corner, prev_corner - corner),
            apex - corner)
    return _ratio(det_j)


def _pad_nodes(nodes: np.ndarray, nnodes: int) -> np.ndarray:
    """adds blank (0) midside node columns to a linear element"""
    nelements, ncol = nodes.shape
    if ncol >= nnodes:
        return nodes[:, :nnodes]
    pad = np.zeros((nelements, nnodes - ncol), dtype=nodes.dtype)
    return np.column_stack([nodes, pad])
