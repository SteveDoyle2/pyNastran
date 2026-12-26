from __future__ import annotations
from typing import TYPE_CHECKING

import numpy as np
from .shell_quality import tri_quality_xyz0, quad_quality_xyz, Quality, _fast_searchsorted
if TYPE_CHECKING:  # pragma: no cover
    from .solid import CTETRA, CHEXA, CPENTA, CPYRAM


def penta_quality(self: CPENTA) -> Quality:
    """
    4-5-6

    1-2-3"""
    grid = self.model.grid
    nodes = self.base_nodes

    xyz = grid.xyz_cid0()
    nid = grid.node_id
    inode = _fast_searchsorted(nid, nodes)

    tri_faces = [
        (3, 4, 5),
        (0, 1, 2),
    ]
    quad_faces = [
        (0, 1, 4, 3),
        (1, 2, 5, 4),
        (2, 0, 3, 5),
    ]
    out = _tri_quad_quality(tri_faces, quad_faces, inode, xyz)
    return out


def pyram_quality(self: CPYRAM) -> Quality:
    """
       5

    1-2-3-4
    """
    grid = self.model.grid
    nodes = self.base_nodes

    xyz = grid.xyz_cid0()
    nid = grid.node_id
    inode = _fast_searchsorted(nid, nodes)

    tri_faces = [
        (0, 1, 4),
        (1, 2, 4),
        (2, 3, 4),
        (3, 0, 4),
    ]
    quad_faces = [(0, 1, 2, 3)]
    out = _tri_quad_quality(tri_faces, quad_faces, inode, xyz)
    return out

def tetra_quality(self: CTETRA) -> Quality:
    grid = self.model.grid
    nodes = self.base_nodes

    xyz = grid.xyz_cid0()
    nid = grid.node_id
    inode = _fast_searchsorted(nid, nodes)
    faces = [
        (0, 1, 2),
        (0, 1, 3),
        (1, 2, 3),
        (2, 0, 3),
    ]
    return _tri_quality(faces, inode, xyz)


def chexa_quality(self: CHEXA) -> Quality:
    grid = self.model.grid
    nodes = self.base_nodes

    xyz = grid.xyz_cid0()
    nid = grid.node_id
    inode = _fast_searchsorted(nid, nodes)

    quad_faces = [
        (0, 1, 2, 3),  # 1, 2, 3, 4 # inward
        (0, 1, 5, 4),  # 1, 2, 6, 5
        (1, 2, 6, 5),  # 2, 3, 7, 6
        (2, 3, 7, 6),  # 3, 4, 8, 7
        (3, 0, 4, 7),  # 4, 1, 5, 8
        (4, 5, 6, 7),  # 5, 6, 7, 8
    ]
    out = _quad_quality(quad_faces, inode, xyz)
    #nelements = inode.shape[0]
    #area = np.full(nelements, np.nan, dtype='float64')
    #taper_ratio = np.full((nelements, 6), np.nan, dtype='float64')
    #area_ratio = np.full((nelements, 6), np.nan, dtype='float64')
    #max_skew = np.full((nelements, 6), np.nan, dtype='float64')
    #aspect_ratio = np.full((nelements, 6), np.nan, dtype='float64')
    #min_theta = np.full((nelements, 6), np.nan, dtype='float64')
    #max_theta = np.full((nelements, 6), np.nan, dtype='float64')
    #dideal_theta = np.full((nelements, 6), np.nan, dtype='float64')
    #min_edge_length = np.full((nelements, 6), np.nan, dtype='float64')
    #max_warp = np.full((nelements, 6), np.nan, dtype='float64')
    #for i, face in enumerate(faces):
        ##if len(face) == 3:
        #in1 = inode[:, face[0]]
        #in2 = inode[:, face[1]]
        #in3 = inode[:, face[2]]
        #in4 = inode[:, face[3]]
        #n1 = xyz[in1, :]
        #n2 = xyz[in2, :]
        #n3 = xyz[in3, :]
        #n4 = xyz[in4, :]
        #qualityi = quad_quality_xyz(n1, n2, n3, n4)
        #(areai, taper_ratioi, area_ratioi, max_skewi, aspect_ratioi,
         #min_thetai, max_thetai, dideal_thetai, min_edge_lengthi, max_warpi) = qualityi
        #taper_ratio[:, i] = taper_ratioi
        #area_ratio[:, i] = area_ratioi
        #max_skew[:, i] = max_skewi
        #aspect_ratio[:, i] = aspect_ratioi
        #min_theta[:, i] = min_thetai
        #max_theta[:, i] = max_thetai
        #dideal_theta[:, i] = dideal_thetai
        #min_edge_length[:, i] = min_edge_lengthi
        #max_warp[:, i] = max_warpi

    #taper_ratio = np.max(taper_ratio, axis=1)
    #area_ratio = np.max(area_ratio, axis=1)
    #max_skew = np.max(max_skew, axis=1)
    #aspect_ratio = np.max(aspect_ratio, axis=1)
    #min_theta = np.min(min_theta, axis=1)
    #max_theta = np.max(max_theta, axis=1)
    #dideal_theta = np.max(dideal_theta, axis=1)
    #min_edge_length = np.max(min_edge_length, axis=1)
    #max_warp = np.max(max_warp, axis=1)
    #assert len(taper_ratio) == nelements

    #out = (area, taper_ratio, area_ratio, max_skew, aspect_ratio,
           #min_theta, max_theta, dideal_theta, min_edge_length, max_warp)
    return out


def _tri_quad_quality(tri_faces: list[tuple[int, int, int]],
                      quad_faces: list[tuple[int, int, int, int]],
                      inode: np.ndarray, xyz: np.ndarray) -> Quality:
    # Gather each unique vertex once and share across tri and quad faces
    verts = {k: xyz[inode[:, k], :] for face in tri_faces for k in face}
    for face in quad_faces:
        for k in face:
            if k not in verts:
                verts[k] = xyz[inode[:, k], :]

    quality3 = _tri_quality(tri_faces, inode, xyz, verts=verts)
    quality4 = _quad_quality(quad_faces, inode, xyz, verts=verts)
    (area3, taper_ratio3, area_ratio3, max_skew3, aspect_ratio3,
     min_theta3, max_theta3, dideal_theta3, min_edge_length3, unused_max_warp3,
     nastran_skew3, nastran_taper3, nastran_warp3) = quality3
    (area4, taper_ratio4, area_ratio4, max_skew4, aspect_ratio4,
     min_theta4, max_theta4, dideal_theta4, min_edge_length4, max_warp4,
     nastran_skew4, nastran_taper4, nastran_warp4) = quality4
    area = 0.5 * (area3 + area4)
    taper_ratio     = np.maximum(taper_ratio3, taper_ratio4)
    area_ratio      = np.maximum(area_ratio3, area_ratio4)
    max_skew        = np.maximum(max_skew3, max_skew4)
    aspect_ratio    = np.maximum(aspect_ratio3, aspect_ratio4)
    min_theta       = np.minimum(min_theta3, min_theta4)
    max_theta       = np.maximum(max_theta3, max_theta4)
    dideal_theta    = np.maximum(dideal_theta3, dideal_theta4)
    min_edge_length = np.maximum(min_edge_length3, min_edge_length4)
    max_warp = max_warp4
    nastran_skew    = np.minimum(nastran_skew3, nastran_skew4)
    nastran_taper   = np.maximum(nastran_taper3, nastran_taper4)
    nastran_warp    = np.maximum(nastran_warp3, nastran_warp4)

    out = (area, taper_ratio, area_ratio, max_skew, aspect_ratio,
           min_theta, max_theta, dideal_theta, min_edge_length, max_warp,
           nastran_skew, nastran_taper, nastran_warp)
    return out


def _tri_quality(tri_faces: list[tuple[int, int, int]],
                 inode: np.ndarray,
                 xyz: np.ndarray,
                 verts: dict[int, np.ndarray] | None=None) -> Quality:
    nelements = len(inode)
    if verts is None:
        verts = {k: xyz[inode[:, k], :] for face in tri_faces for k in face}

    area = np.full(nelements, np.nan, dtype='float64')
    f0 = tri_faces[0]
    (_, taper_ratio, area_ratio, max_skew, aspect_ratio,
     min_theta, max_theta, dideal_theta, min_edge_length, max_warp,
     nastran_skew, nastran_taper, nastran_warp) = tri_quality_xyz0(
         verts[f0[0]], verts[f0[1]], verts[f0[2]])

    for face in tri_faces[1:]:
        (_, taper_ratioi, area_ratioi, max_skewi, aspect_ratioi,
         min_thetai, max_thetai, dideal_thetai, min_edge_lengthi, max_warpi,
         nastran_skewi, nastran_taperi, nastran_warpi) = tri_quality_xyz0(
             verts[face[0]], verts[face[1]], verts[face[2]])
        np.maximum(taper_ratio, taper_ratioi, out=taper_ratio)
        np.maximum(area_ratio, area_ratioi, out=area_ratio)
        np.maximum(max_skew, max_skewi, out=max_skew)
        np.maximum(aspect_ratio, aspect_ratioi, out=aspect_ratio)
        np.minimum(min_theta, min_thetai, out=min_theta)
        np.maximum(max_theta, max_thetai, out=max_theta)
        np.maximum(dideal_theta, dideal_thetai, out=dideal_theta)
        np.maximum(min_edge_length, min_edge_lengthi, out=min_edge_length)
        np.maximum(max_warp, max_warpi, out=max_warp)
        np.minimum(nastran_skew, nastran_skewi, out=nastran_skew)
        np.maximum(nastran_taper, nastran_taperi, out=nastran_taper)
        np.maximum(nastran_warp, nastran_warpi, out=nastran_warp)

    out = (area, taper_ratio, area_ratio, max_skew, aspect_ratio,
           min_theta, max_theta, dideal_theta, min_edge_length, max_warp,
           nastran_skew, nastran_taper, nastran_warp)
    return out


def _quad_quality(quad_faces: list[tuple[int, int, int, int]],
                  inode: np.ndarray,
                  xyz: np.ndarray,
                  verts: dict[int, np.ndarray] | None=None) -> Quality:
    nelements = len(inode)
    if verts is None:
        verts = {k: xyz[inode[:, k], :] for face in quad_faces for k in face}

    area = np.full(nelements, np.nan, dtype='float64')
    f0 = quad_faces[0]
    (_, taper_ratio, area_ratio, max_skew, aspect_ratio,
     min_theta, max_theta, dideal_theta, min_edge_length, max_warp,
     nastran_skew, nastran_taper, nastran_warp) = quad_quality_xyz(
         verts[f0[0]], verts[f0[1]], verts[f0[2]], verts[f0[3]])

    for face in quad_faces[1:]:
        (_, taper_ratioi, area_ratioi, max_skewi, aspect_ratioi,
         min_thetai, max_thetai, dideal_thetai, min_edge_lengthi, max_warpi,
         nastran_skewi, nastran_taperi, nastran_warpi) = quad_quality_xyz(
             verts[face[0]], verts[face[1]], verts[face[2]], verts[face[3]])
        np.maximum(taper_ratio, taper_ratioi, out=taper_ratio)
        np.maximum(area_ratio, area_ratioi, out=area_ratio)
        np.maximum(max_skew, max_skewi, out=max_skew)
        np.maximum(aspect_ratio, aspect_ratioi, out=aspect_ratio)
        np.minimum(min_theta, min_thetai, out=min_theta)
        np.maximum(max_theta, max_thetai, out=max_theta)
        np.maximum(dideal_theta, dideal_thetai, out=dideal_theta)
        np.maximum(min_edge_length, min_edge_lengthi, out=min_edge_length)
        np.maximum(max_warp, max_warpi, out=max_warp)
        np.minimum(nastran_skew, nastran_skewi, out=nastran_skew)
        np.maximum(nastran_taper, nastran_taperi, out=nastran_taper)
        np.maximum(nastran_warp, nastran_warpi, out=nastran_warp)

    out = (area, taper_ratio, area_ratio, max_skew, aspect_ratio,
           min_theta, max_theta, dideal_theta, min_edge_length, max_warp,
           nastran_skew, nastran_taper, nastran_warp)
    return out
