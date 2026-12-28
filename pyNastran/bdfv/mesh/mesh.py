"""
Defines the ``Mesh`` container used by the parametric mesh generators.

A ``Mesh`` is a lightweight, model-independent description of nodes and
elements (0-based node indices).  Meshes can be transformed, mirrored,
merged and equivalenced before being written into a vectorized ``BDF``
with ``Mesh.add_to_model``.
"""
from __future__ import annotations
from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdfv.bdf import BDF

#: number of nodes per supported element type
NNODES = {
    'CROD': 2,
    'CBAR': 2,
    'CBEAM': 2,
    'CTRIA3': 3,
    'CQUAD4': 4,
    'CTETRA': 4,
    'CPENTA': 6,
    'CHEXA': 8,
}
ORIENTED_ETYPES = ('CBAR', 'CBEAM')

#: node reordering that reverses the handedness of an element
#: (used by mirror and flip_normals)
_FLIP = {
    'CROD': [0, 1],
    'CBAR': [0, 1],
    'CBEAM': [0, 1],
    'CTRIA3': [0, 2, 1],
    'CQUAD4': [0, 3, 2, 1],
    'CTETRA': [0, 2, 1, 3],
    'CPENTA': [0, 2, 1, 3, 5, 4],
    'CHEXA': [0, 3, 2, 1, 4, 7, 6, 5],
}


class Mesh:
    """
    Nodes + elements with 0-based connectivity.

    Attributes
    ----------
    xyz : (nnodes, 3) float ndarray
        node locations in the basic frame
    elements : dict[str, (nelements, nnodes_per_element) int ndarray]
        connectivity per element type (0-based indices into xyz)
    property_id : dict[str, (nelements, ) int ndarray]
        property id per element
    orientation : dict[str, (nelements, 3) float ndarray]
        CBAR/CBEAM orientation vector (basic frame)

    Notes
    -----
    Supported element types are the keys of ``NNODES``
    (linear elements only).
    TODO: add quadratic elements (CQUAD8, CTRIA6, CHEXA20, ...)
    """
    def __init__(self, xyz: np.ndarray | None=None) -> None:
        if xyz is None:
            xyz = np.zeros((0, 3), dtype='float64')
        self.xyz = np.asarray(xyz, dtype='float64').reshape(-1, 3)
        self.elements: dict[str, np.ndarray] = {}
        self.property_id: dict[str, np.ndarray] = {}
        self.orientation: dict[str, np.ndarray] = {}

    def __repr__(self) -> str:
        msg = ', '.join(f'{etype}={len(elem)}' for etype, elem in self.elements.items())
        return f'Mesh(nnodes={self.nnodes}, {msg})'

    @property
    def nnodes(self) -> int:
        return self.xyz.shape[0]

    @property
    def nelements(self) -> int:
        return sum(len(elem) for elem in self.elements.values())

    def add_elements(self, etype: str, nodes: np.ndarray, pid: int | np.ndarray=1,
                     orientation: np.ndarray | list[float] | None=None) -> None:
        """
        Adds elements of a single type.

        Parameters
        ----------
        etype : str
            element type (e.g., 'CQUAD4')
        nodes : (nelements, nnodes_per_element) int ndarray
            0-based node indices
        pid : int / (nelements, ) int ndarray; default=1
            property id
        orientation : (3, ) / (nelements, 3) float ndarray; default=None
            CBAR/CBEAM orientation vector (required for CBAR/CBEAM)
        """
        etype = etype.upper()
        nnodes = NNODES[etype]
        nodes = np.asarray(nodes, dtype='int64').reshape(-1, nnodes)
        nelements = nodes.shape[0]
        if nelements == 0:
            return
        assert nodes.min() >= 0 and nodes.max() < self.nnodes, (
            f'{etype}: node index out of range [0, {self.nnodes})')
        pids = np.broadcast_to(np.asarray(pid, dtype='int64'), (nelements, )).copy()

        if etype in ORIENTED_ETYPES:
            assert orientation is not None, f'{etype} requires an orientation vector'
            orient = np.broadcast_to(
                np.asarray(orientation, dtype='float64'), (nelements, 3)).copy()
            self.orientation[etype] = np.vstack(
                [self.orientation.get(etype, np.zeros((0, 3))), orient])

        if etype in self.elements:
            self.elements[etype] = np.vstack([self.elements[etype], nodes])
            self.property_id[etype] = np.hstack([self.property_id[etype], pids])
        else:
            self.elements[etype] = nodes
            self.property_id[etype] = pids

    def copy(self) -> Mesh:
        mesh = Mesh(self.xyz.copy())
        mesh.elements = {key: value.copy() for key, value in self.elements.items()}
        mesh.property_id = {key: value.copy() for key, value in self.property_id.items()}
        mesh.orientation = {key: value.copy() for key, value in self.orientation.items()}
        return mesh

    # ------------------------------------------------------------------
    # transforms (all return a new Mesh)
    def translate(self, dxyz: np.ndarray | list[float]) -> Mesh:
        """Translates the mesh by dxyz."""
        mesh = self.copy()
        mesh.xyz += np.asarray(dxyz, dtype='float64')
        return mesh

    def scale(self, factor: float | np.ndarray | list[float],
              origin: np.ndarray | list[float]=(0., 0., 0.)) -> Mesh:
        """
        Scales the mesh about origin.

        A negative component count is a mirror and flips the element
        handedness so the element normals/volumes stay consistent.
        """
        factor = np.broadcast_to(np.asarray(factor, dtype='float64'), (3, ))
        assert np.all(factor != 0.), factor
        origin = np.asarray(origin, dtype='float64')
        mesh = self.copy()
        mesh.xyz = (mesh.xyz - origin) * factor + origin
        for etype, orient in mesh.orientation.items():
            mesh.orientation[etype] = orient * factor
        if np.prod(np.sign(factor)) < 0:
            mesh._flip_handedness()
        return mesh

    def rotate(self, axis: np.ndarray | list[float], angle_deg: float,
               origin: np.ndarray | list[float]=(0., 0., 0.)) -> Mesh:
        """Rotates the mesh about an axis through origin (right-hand rule)."""
        rot = rotation_matrix(axis, angle_deg)
        origin = np.asarray(origin, dtype='float64')
        mesh = self.copy()
        mesh.xyz = (mesh.xyz - origin) @ rot.T + origin
        for etype, orient in mesh.orientation.items():
            mesh.orientation[etype] = orient @ rot.T
        return mesh

    def mirror(self, normal: np.ndarray | list[float],
               point: np.ndarray | list[float]=(0., 0., 0.)) -> Mesh:
        """
        Mirrors the mesh across a plane.

        Element node order is flipped so shell normals stay outward
        (relative to the mirrored body) and solids keep positive volume.
        """
        normal = np.asarray(normal, dtype='float64')
        normal = normal / np.linalg.norm(normal)
        point = np.asarray(point, dtype='float64')
        householder = np.eye(3) - 2. * np.outer(normal, normal)
        mesh = self.copy()
        mesh.xyz = (mesh.xyz - point) @ householder.T + point
        for etype, orient in mesh.orientation.items():
            mesh.orientation[etype] = orient @ householder.T
        mesh._flip_handedness()
        return mesh

    def flip_normals(self) -> Mesh:
        """Reverses the node order of shells (and solids) to flip the normals."""
        mesh = self.copy()
        mesh._flip_handedness()
        return mesh

    def _flip_handedness(self) -> None:
        for etype, nodes in self.elements.items():
            self.elements[etype] = nodes[:, _FLIP[etype]]

    # ------------------------------------------------------------------
    def merge(self, *others: Mesh) -> Mesh:
        """
        Concatenates meshes (nodes are not equivalenced; see ``equivalence``).
        """
        mesh = self.copy()
        for other in others:
            offset = mesh.nnodes
            mesh.xyz = np.vstack([mesh.xyz, other.xyz])
            for etype, nodes in other.elements.items():
                mesh.add_elements(etype, nodes + offset,
                                  pid=other.property_id[etype],
                                  orientation=other.orientation.get(etype))
        return mesh

    def __add__(self, other: Mesh) -> Mesh:
        return self.merge(other)

    def equivalence(self, tol: float | None=None) -> Mesh:
        """
        Merges coincident nodes and removes unused nodes.

        Elements that become degenerate are collapsed:
         - CQUAD4 with 3 unique nodes -> CTRIA3
         - CHEXA with one collapsed edge pair (wedge) -> CPENTA
         - anything with fewer unique nodes than a valid element is removed

        Parameters
        ----------
        tol : float; default=None
            merge tolerance; None -> 1e-8 * bounding box diagonal

        Notes
        -----
        Coincident nodes are grouped with connected components, so a chain
        of nodes each within tol of the next is merged into one node even
        if the ends are further than tol apart.
        """
        mesh = self.copy()
        if mesh.nnodes == 0:
            return mesh
        if tol is None:
            diag = np.linalg.norm(mesh.xyz.max(axis=0) - mesh.xyz.min(axis=0))
            tol = 1e-8 * max(diag, 1.0)

        old_to_rep = _equivalence_node_map(mesh.xyz, tol)
        for etype, nodes in mesh.elements.items():
            mesh.elements[etype] = old_to_rep[nodes]
        mesh._collapse_degenerate()
        mesh._remove_unused_nodes()
        return mesh

    def _collapse_degenerate(self) -> None:
        """Converts/removes elements with repeated nodes."""
        new = Mesh(self.xyz)
        for etype, nodes in self.elements.items():
            pid = self.property_id[etype]
            orient = self.orientation.get(etype)
            nunique = np.array([len(set(row)) for row in nodes.tolist()], dtype='int64')
            nnodes = NNODES[etype]
            ok = (nunique == nnodes)
            new.add_elements(etype, nodes[ok], pid=pid[ok],
                             orientation=None if orient is None else orient[ok])

            if etype == 'CQUAD4':
                itri = np.where(nunique == 3)[0]
                if len(itri):
                    tris = np.array([_unique_in_order(row) for row in nodes[itri].tolist()])
                    new.add_elements('CTRIA3', tris, pid=pid[itri])
            elif etype == 'CHEXA':
                ipenta = np.where(nunique == 6)[0]
                pentas = []
                ipenta_ok = []
                for i in ipenta:
                    penta = _hex_to_penta(nodes[i])
                    if penta is not None:
                        pentas.append(penta)
                        ipenta_ok.append(i)
                if pentas:
                    new.add_elements('CPENTA', np.array(pentas), pid=pid[ipenta_ok])
        self.elements = new.elements
        self.property_id = new.property_id
        self.orientation = new.orientation

    def _remove_unused_nodes(self) -> None:
        used = np.zeros(self.nnodes, dtype='bool')
        for nodes in self.elements.values():
            used[nodes.ravel()] = True
        new_index = np.cumsum(used) - 1
        self.xyz = self.xyz[used]
        for etype, nodes in self.elements.items():
            self.elements[etype] = new_index[nodes]

    # ------------------------------------------------------------------
    def node_normals(self) -> np.ndarray:
        """
        Area-weighted average shell normal at each node (CTRIA3/CQUAD4).

        Returns
        -------
        normals : (nnodes, 3) float ndarray
            unit normals; zero for nodes not on a shell
        """
        normals = np.zeros((self.nnodes, 3), dtype='float64')
        for etype in ('CTRIA3', 'CQUAD4'):
            if etype not in self.elements:
                continue
            nodes = self.elements[etype]
            xyz = self.xyz[nodes]
            if etype == 'CTRIA3':
                area_normal = 0.5 * np.cross(xyz[:, 1] - xyz[:, 0], xyz[:, 2] - xyz[:, 0])
            else:
                area_normal = 0.5 * np.cross(xyz[:, 2] - xyz[:, 0], xyz[:, 3] - xyz[:, 1])
            for i in range(nodes.shape[1]):
                np.add.at(normals, nodes[:, i], area_normal)
        norm = np.linalg.norm(normals, axis=1)
        inonzero = norm > 0.
        normals[inonzero] /= norm[inonzero, np.newaxis]
        return normals

    def shell_area(self) -> float:
        """Total CTRIA3/CQUAD4 area (quads use the diagonal cross product)."""
        area = 0.
        for etype in ('CTRIA3', 'CQUAD4'):
            if etype not in self.elements:
                continue
            xyz = self.xyz[self.elements[etype]]
            if etype == 'CTRIA3':
                cross = np.cross(xyz[:, 1] - xyz[:, 0], xyz[:, 2] - xyz[:, 0])
            else:
                cross = np.cross(xyz[:, 2] - xyz[:, 0], xyz[:, 3] - xyz[:, 1])
            area += 0.5 * np.linalg.norm(cross, axis=1).sum()
        return area

    # ------------------------------------------------------------------
    def add_to_model(self, model: BDF, nid0: int | None=None,
                     eid0: int | None=None) -> tuple[np.ndarray, dict[str, np.ndarray]]:
        """
        Writes GRIDs and elements into a vectorized BDF.

        Parameters
        ----------
        model : BDF
            the vectorized model
        nid0 / eid0 : int; default=None
            first node/element id; None -> 1 + the max id already in the
            model (based on cards added but not yet parsed)

        Returns
        -------
        node_id : (nnodes, ) int ndarray
            the node ids (node_id[i] is self.xyz[i])
        element_id : dict[str, (nelements, ) int ndarray]
            element ids per element type

        Notes
        -----
        Properties/materials are not created; reference them with the
        property ids passed to the generators.
        """
        if nid0 is None:
            nid0 = _next_id([model.grid])
        if eid0 is None:
            eid0 = _next_id(model.element_cards)

        node_id = np.arange(nid0, nid0 + self.nnodes, dtype='int64')
        for nid, xyz in zip(node_id.tolist(), self.xyz.tolist()):
            model.add_grid(nid, xyz)

        element_id = {}
        eid = eid0
        for etype, nodes in self.elements.items():
            nelements = len(nodes)
            eids = np.arange(eid, eid + nelements, dtype='int64')
            element_id[etype] = eids
            nids = node_id[nodes].tolist()
            pids = self.property_id[etype].tolist()
            if etype in ORIENTED_ETYPES:
                add = model.add_cbar if etype == 'CBAR' else model.add_cbeam
                for eidi, pid, nidsi, x in zip(eids.tolist(), pids, nids,
                                              self.orientation[etype].tolist()):
                    add(eidi, pid, nidsi, x, None)
            else:
                add = getattr(model, f'add_{etype.lower()}')
                for eidi, pid, nidsi in zip(eids.tolist(), pids, nids):
                    add(eidi, pid, nidsi)
            eid += nelements
        return node_id, element_id


def rotation_matrix(axis: np.ndarray | list[float], angle_deg: float) -> np.ndarray:
    """Rodrigues rotation matrix about a (not necessarily unit) axis."""
    axis = np.asarray(axis, dtype='float64')
    axis = axis / np.linalg.norm(axis)
    theta = np.radians(angle_deg)
    kx, ky, kz = axis
    kmat = np.array([
        [0., -kz, ky],
        [kz, 0., -kx],
        [-ky, kx, 0.]])
    return np.eye(3) + np.sin(theta) * kmat + (1. - np.cos(theta)) * kmat @ kmat


def _unique_in_order(row: list[int]) -> list[int]:
    """Drops repeated nodes, keeping the first occurrence (cyclic order)."""
    out = []
    for value in row:
        if value not in out:
            out.append(value)
    return out


def _hex_to_penta(hexa: np.ndarray) -> list[int] | None:
    """
    Converts a CHEXA with one collapsed edge on both the bottom (1-4) and
    top (5-8) faces into a CPENTA.

    The collapsed edge must be the same edge on both faces (i.e., the hex
    is a wedge swept from bottom to top).  Returns None for other
    degenerate patterns.
    """
    bottom = list(hexa[:4])
    top = list(hexa[4:])
    for i in range(4):
        j = (i + 1) % 4
        if bottom[i] == bottom[j] and top[i] == top[j]:
            # drop node j; keep the cyclic order of the remaining 3
            keep = [(j + 1) % 4, (j + 2) % 4, (j + 3) % 4]
            tri_bottom = [bottom[k] for k in keep]
            tri_top = [top[k] for k in keep]
            penta = tri_bottom + tri_top
            if len(set(penta)) == 6:
                return penta
    return None


def _next_id(cards: list) -> int:
    """1 + max id (first field) of the cards, parsed or pending."""
    max_id = 0
    for card in cards:
        for pending in card.cards:
            max_id = max(max_id, int(pending[0]))
        ids = getattr(card, 'node_id', None)
        if ids is None:
            ids = getattr(card, 'element_id', None)
        if ids is not None and len(ids):
            max_id = max(max_id, int(np.max(ids)))
    return max_id + 1


def _equivalence_node_map(xyz: np.ndarray, tol: float) -> np.ndarray:
    """
    Maps each node index to the lowest node index in its connected component
    of points within ``tol`` of each other.
    """
    nnodes = len(xyz)
    try:
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import connected_components
        from scipy.spatial import cKDTree
    except ModuleNotFoundError:
        return _equivalence_node_map_numpy(xyz, tol)

    tree = cKDTree(xyz)
    pairs = tree.query_pairs(tol, output_type='ndarray')
    graph = coo_matrix(
        (np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])),
        shape=(nnodes, nnodes))
    unused_ncomponents, label = connected_components(graph, directed=False)

    rep = np.full(label.max() + 1, nnodes, dtype='int64')
    np.minimum.at(rep, label, np.arange(nnodes))
    return rep[label]


def _equivalence_node_map_numpy(xyz: np.ndarray, tol: float) -> np.ndarray:
    """Pure-NumPy spatial-hash + union-find fallback when scipy is unavailable."""
    nnodes = len(xyz)
    parent = list(range(nnodes))

    def find(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def union(a: int, b: int) -> None:
        ra, rb = find(a), find(b)
        if ra < rb:
            parent[rb] = ra
        elif rb < ra:
            parent[ra] = rb

    tol2 = tol * tol
    if tol <= 0.0:
        cells: dict[tuple[float, float, float], list[int]] = {}
        for i, pt in enumerate(xyz):
            cells.setdefault((float(pt[0]), float(pt[1]), float(pt[2])), []).append(i)
        for idxs in cells.values():
            first = idxs[0]
            for j in idxs[1:]:
                union(first, j)
        return np.array([find(i) for i in range(nnodes)], dtype='int64')

    grid_coords = np.floor(xyz / tol).astype('int64')
    buckets: dict[tuple[int, int, int], list[int]] = {}
    for i, c in enumerate(grid_coords):
        buckets.setdefault((int(c[0]), int(c[1]), int(c[2])), []).append(i)

    # half-space neighbor offsets (including (0, 0, 0)) so each pair of buckets is checked once
    offsets = [
        (dx, dy, dz)
        for dx in (-1, 0, 1)
        for dy in (-1, 0, 1)
        for dz in (-1, 0, 1)
        if (dx, dy, dz) >= (0, 0, 0)
    ]
    for key, idxs_a in buckets.items():
        pts_a = xyz[idxs_a]
        for dx, dy, dz in offsets:
            nkey = (key[0] + dx, key[1] + dy, key[2] + dz)
            idxs_b = buckets.get(nkey)
            if idxs_b is None:
                continue
            pts_b = xyz[idxs_b]
            diff = pts_a[:, np.newaxis, :] - pts_b[np.newaxis, :, :]
            d2 = np.einsum('ijk,ijk->ij', diff, diff)
            if dx == 0 and dy == 0 and dz == 0:
                ia, ib = np.where(np.triu(d2 <= tol2, k=1))
            else:
                ia, ib = np.where(d2 <= tol2)
            for a, b in zip(ia, ib):
                union(idxs_a[int(a)], idxs_b[int(b)])

    return np.array([find(i) for i in range(nnodes)], dtype='int64')
