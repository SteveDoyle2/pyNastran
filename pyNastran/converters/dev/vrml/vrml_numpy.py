"""
Fast NumPy-backed VRML 2.0 (.wrl / .wrz) reader.

Parses VRML 2.0 geometry (IndexedFaceSet, Transform hierarchies, Group/Switch/LOD/
Collision/Anchor/Billboard, DEF/USE, and nested Inline files) by slicing numeric
array blocks and parsing them in C via ``np.fromstring`` while skipping unused
blocks (appearance, normals, texture coordinates, etc.).
"""
from __future__ import annotations

import gzip
import math
import os
import re
from typing import Any, Optional

import numpy as np


_TOKEN_RE = re.compile(
    r'(?:[\s,]+|#[^\n]*)*'
    r'(\{|\}|\[|\]|"(?:\\.|[^"\\])*"|[^\s,{}\[\]#"]+)'
)
_BRACE_SKIP_RE = re.compile(r'"(?:\\.|[^"\\])*"|#[^\n]*|\{|\}')
_BRACKET_SKIP_RE = re.compile(r'"(?:\\.|[^"\\])*"|#[^\n]*|\[|\]')
_COMMENT_RE = re.compile(r'#[^\n]*')
_NUMBER_RE = re.compile(r'^[+-]?(?:(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?|0[xX][0-9a-fA-F]+)$')

_GROUPING_NODES = frozenset({
    'Group', 'Collision', 'Anchor', 'Billboard', 'LOD', 'Switch',
})


def _read_vrml_text(filename: str) -> str:
    """Reads plain UTF-8/latin-1 or gzip-compressed VRML text."""
    with open(filename, 'rb') as fp:
        magic = fp.read(2)
    if magic == b'\x1f\x8b':
        with gzip.open(filename, 'rt', encoding='utf-8', errors='replace') as fp:
            return fp.read()
    with open(filename, 'r', encoding='utf-8', errors='replace') as fp:
        return fp.read()


def _unquote(tok: str) -> str:
    if len(tok) >= 2 and tok[0] == '"' and tok[-1] == '"':
        return tok[1:-1].replace('\\"', '"').replace('\\\\', '\\')
    return tok


def _axis_angle_rotation(x: float, y: float, z: float, angle: float) -> np.ndarray:
    """Returns a 3x3 rotation matrix for VRML (x, y, z, angle_rad)."""
    norm = math.sqrt(x * x + y * y + z * z)
    if norm == 0.0 or angle == 0.0:
        return np.eye(3, dtype=np.float64)
    ux, uy, uz = x / norm, y / norm, z / norm
    c = math.cos(angle)
    s = math.sin(angle)
    t = 1.0 - c
    return np.array([
        [t * ux * ux + c,      t * ux * uy - s * uz, t * ux * uz + s * uy],
        [t * ux * uy + s * uz, t * uy * uy + c,      t * uy * uz - s * ux],
        [t * ux * uz - s * uy, t * uy * uz + s * ux, t * uz * uz + c],
    ], dtype=np.float64)


def _build_transform_matrix(
    translation: Optional[tuple[float, float, float]],
    rotation: Optional[tuple[float, float, float, float]],
    scale: Optional[tuple[float, float, float]],
    scale_orientation: Optional[tuple[float, float, float, float]],
    center: Optional[tuple[float, float, float]],
) -> Optional[np.ndarray]:
    """
    Builds a 4x4 homogeneous transform matrix per VRML 2.0 spec:
      P' = T * C * R * SR * S * SR^-1 * C^-1 * P
    Returns None if the transform is identity.
    """
    if (translation is None and rotation is None and scale is None
            and scale_orientation is None and center is None):
        return None

    m = np.eye(4, dtype=np.float64)
    if translation is not None:
        m[0, 3], m[1, 3], m[2, 3] = translation

    if center is not None:
        c_mat = np.eye(4, dtype=np.float64)
        c_mat[0, 3], c_mat[1, 3], c_mat[2, 3] = center
        m = m @ c_mat

    if rotation is not None:
        r_mat = np.eye(4, dtype=np.float64)
        r_mat[:3, :3] = _axis_angle_rotation(*rotation)
        m = m @ r_mat

    if scale is not None:
        sr_mat = None
        if scale_orientation is not None:
            sr_mat = np.eye(4, dtype=np.float64)
            sr_mat[:3, :3] = _axis_angle_rotation(*scale_orientation)
            m = m @ sr_mat

        s_mat = np.diag([scale[0], scale[1], scale[2], 1.0])
        m = m @ s_mat

        if sr_mat is not None:
            m = m @ sr_mat.T

    if center is not None:
        c_inv = np.eye(4, dtype=np.float64)
        c_inv[0, 3], c_inv[1, 3], c_inv[2, 3] = -center[0], -center[1], -center[2]
        m = m @ c_inv

    if np.allclose(m, np.eye(4)):
        return None
    return m


def _combine_transforms(
    parent: Optional[np.ndarray],
    local: Optional[np.ndarray],
) -> Optional[np.ndarray]:
    if parent is None:
        return local
    if local is None:
        return parent
    return parent @ local


def coord_index_to_quads_tris(
    coord_index: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Vectorized conversion of a 1D VRML ``coordIndex`` array (delimited by -1)
    into ``(quads, tris)`` int32 arrays. N-gons (>4 vertices) are fan-triangulated.
    """
    empty_quads = np.empty((0, 4), dtype=np.int32)
    empty_tris = np.empty((0, 3), dtype=np.int32)
    if coord_index.size == 0:
        return empty_quads, empty_tris

    if coord_index[-1] != -1:
        coord_index = np.append(coord_index, np.int32(-1))

    iminus1 = np.flatnonzero(coord_index == -1)
    if iminus1.size == 0:
        return empty_quads, empty_tris

    starts = np.empty_like(iminus1)
    starts[0] = 0
    starts[1:] = iminus1[:-1] + 1
    lengths = iminus1 - starts

    # Fast paths for homogeneous meshes (zero-copy reshape)
    if np.all(lengths == 3):
        tris = np.ascontiguousarray(coord_index.reshape(-1, 4)[:, :3], dtype=np.int32)
        return empty_quads, tris
    if np.all(lengths == 4):
        quads = np.ascontiguousarray(coord_index.reshape(-1, 5)[:, :4], dtype=np.int32)
        return quads, empty_tris

    tri_starts = starts[lengths == 3]
    quad_starts = starts[lengths == 4]

    if tri_starts.size:
        tris = coord_index[tri_starts[:, None] + np.arange(3, dtype=np.intp)]
    else:
        tris = empty_tris

    if quad_starts.size:
        quads = coord_index[quad_starts[:, None] + np.arange(4, dtype=np.intp)]
    else:
        quads = empty_quads

    ngon_mask = lengths > 4
    if np.any(ngon_mask):
        ngon_tris = []
        for s, e in zip(starts[ngon_mask], iminus1[ngon_mask]):
            face = coord_index[s:e]
            v0 = face[0]
            for k in range(1, len(face) - 1):
                ngon_tris.append((v0, face[k], face[k + 1]))
        if ngon_tris:
            extra = np.array(ngon_tris, dtype=np.int32)
            tris = np.vstack([tris, extra]) if tris.size else extra

    return quads, tris


class _VRMLScanner:
    """Fast scanner over a VRML 2.0 text buffer."""

    def __init__(self, text: str) -> None:
        self.text = text
        self.pos = 0
        self.n = len(text)

    def next_token(self) -> Optional[str]:
        m = _TOKEN_RE.match(self.text, self.pos)
        if m is None:
            self.pos = self.n
            return None
        self.pos = m.end()
        return m.group(1)

    def peek_token(self) -> Optional[str]:
        m = _TOKEN_RE.match(self.text, self.pos)
        if m is None:
            return None
        return m.group(1)

    def expect(self, expected: str) -> None:
        tok = self.next_token()
        if tok != expected:
            raise ValueError(
                f'Expected {expected!r}, got {tok!r} near offset {self.pos}'
            )

    def skip_braced_block(self) -> None:
        """Skips until the matching '}' (assumes opening '{' was already consumed)."""
        depth = 1
        pos = self.pos
        text = self.text
        while depth > 0:
            m = _BRACE_SKIP_RE.search(text, pos)
            if m is None:
                self.pos = self.n
                return
            tok = m.group(0)
            pos = m.end()
            if tok == '{':
                depth += 1
            elif tok == '}':
                depth -= 1
        self.pos = pos

    def skip_bracket_block(self) -> None:
        """Skips until the matching ']' (assumes opening '[' was already consumed)."""
        depth = 1
        pos = self.pos
        text = self.text
        while depth > 0:
            m = _BRACKET_SKIP_RE.search(text, pos)
            if m is None:
                self.pos = self.n
                return
            tok = m.group(0)
            pos = m.end()
            if tok == '[':
                depth += 1
            elif tok == ']':
                depth -= 1
        self.pos = pos

    def read_numeric_bracket_block(self, dtype: np.dtype) -> np.ndarray:
        """
        Reads a '[ ... ]' numeric array block (assumes '[' was already consumed)
        and parses it in C using ``np.fromstring``.
        """
        text = self.text
        start = self.pos
        end = text.find(']', start)
        if end == -1:
            raise ValueError(f'Unterminated "[" near offset {start}')

        # Fast path: no '#' comment inside the bracket block
        if text.find('#', start, end) == -1:
            raw = text[start:end]
            self.pos = end + 1
        else:
            # Comment present: locate the true closing ']' ignoring comments
            depth = 1
            pos = start
            true_end = end
            while depth > 0:
                m = _BRACKET_SKIP_RE.search(text, pos)
                if m is None:
                    raise ValueError(f'Unterminated "[" near offset {start}')
                tok = m.group(0)
                pos = m.end()
                if tok == '[':
                    depth += 1
                elif tok == ']':
                    depth -= 1
                    if depth == 0:
                        true_end = m.start()
            raw = _COMMENT_RE.sub('', text[start:true_end])
            self.pos = pos

        if ',' in raw:
            raw = raw.replace(',', ' ')
        if not raw.strip():
            return np.empty(0, dtype=dtype)
        return np.fromstring(raw, sep=' ', dtype=dtype)

    def read_floats(self, count: int) -> tuple[float, ...]:
        return tuple(float(self.next_token()) for _ in range(count))

    def read_mfstring(self) -> list[str]:
        """Reads either a single quoted string or a '[ "..." ... ]' list."""
        tok = self.next_token()
        if tok is None:
            return []
        if tok == '[':
            out: list[str] = []
            while True:
                t = self.next_token()
                if t is None or t == ']':
                    break
                out.append(_unquote(t))
            return out
        return [_unquote(tok)]

    def skip_field_value(self) -> None:
        """Skips the value of an unhandled VRML field inside a node."""
        tok = self.peek_token()
        if tok is None or tok == '}':
            return
        if tok == '{':
            self.next_token()
            self.skip_braced_block()
            return
        if tok == '[':
            self.next_token()
            self.skip_bracket_block()
            return
        if tok == 'DEF':
            self.next_token()  # DEF
            self.next_token()  # name
            self.skip_field_value()
            return
        if tok == 'USE':
            self.next_token()  # USE
            self.next_token()  # name
            return
        if tok == 'NULL':
            self.next_token()
            return
        if tok.startswith('"'):
            self.next_token()
            return

        # NodeType { ... }
        if tok[0].isupper() and tok not in ('TRUE', 'FALSE'):
            self.next_token()
            if self.peek_token() == '{':
                self.next_token()
                self.skip_braced_block()
            return

        # Primitive scalar or vector (e.g. 0.5, TRUE, 1.0 0.0 0.0)
        while True:
            t = self.peek_token()
            if t is None or t in ('}', ']', '{', '['):
                break
            if t in ('TRUE', 'FALSE') or t.startswith('"') or _NUMBER_RE.match(t):
                self.next_token()
            else:
                break


class _VRMLFastParser:
    """Recursive-descent VRML 2.0 geometry parser."""

    def __init__(self, log: Any = None) -> None:
        self.log = log
        self.all_points: list[np.ndarray] = []
        self.all_quads: list[np.ndarray] = []
        self.all_tris: list[np.ndarray] = []
        self.inode0 = 0
        self._active_files: set[str] = set()

    def parse_file(
        self,
        vrml_filename: str,
        transform: Optional[np.ndarray] = None,
    ) -> None:
        real_path = os.path.realpath(vrml_filename)
        if real_path in self._active_files:
            if self.log is not None:
                self.log.warning(f'Skipping cyclic VRML Inline: {vrml_filename}')
            return

        self._active_files.add(real_path)
        try:
            text = _read_vrml_text(vrml_filename)
            base_dir = os.path.dirname(os.path.abspath(vrml_filename))
            scanner = _VRMLScanner(text)
            defs: dict[str, Any] = {}
            while True:
                tok = scanner.peek_token()
                if tok is None:
                    break
                self._parse_statement(scanner, base_dir, transform, defs)
        finally:
            self._active_files.discard(real_path)

    def _emit_mesh(
        self,
        points: Optional[np.ndarray],
        quads: np.ndarray,
        tris: np.ndarray,
        transform: Optional[np.ndarray],
    ) -> None:
        if points is None or points.size == 0:
            return
        if transform is not None:
            pts = points @ transform[:3, :3].T + transform[:3, 3]
        else:
            pts = points
        self.all_points.append(pts)
        if quads.size:
            self.all_quads.append(quads + self.inode0)
        if tris.size:
            self.all_tris.append(tris + self.inode0)
        self.inode0 += pts.shape[0]

    def _emit_def_object(
        self,
        obj: Any,
        transform: Optional[np.ndarray],
    ) -> None:
        if obj is None:
            return
        kind = obj[0]
        if kind == 'mesh':
            _, points, quads, tris = obj
            self._emit_mesh(points, quads, tris, transform)
        elif kind == 'meshes':
            for points, quads, tris, local_tf in obj[1]:
                self._emit_mesh(points, quads, tris, _combine_transforms(transform, local_tf))

    def _parse_statement(
        self,
        scanner: _VRMLScanner,
        base_dir: str,
        transform: Optional[np.ndarray],
        defs: dict[str, Any],
        collect_meshes: Optional[list[tuple[np.ndarray, np.ndarray, np.ndarray, Optional[np.ndarray]]]] = None,
    ) -> None:
        tok = scanner.next_token()
        if tok is None:
            return

        if tok == 'DEF':
            def_name = scanner.next_token()
            node_type = scanner.next_token()
            if node_type is None:
                return
            captured: list[tuple[np.ndarray, np.ndarray, np.ndarray, Optional[np.ndarray]]] = []
            self._parse_node(scanner, node_type, base_dir, transform, defs, def_name, captured)
            if def_name is not None and def_name not in defs and captured:
                defs[def_name] = ('meshes', captured)
            if collect_meshes is not None and captured:
                collect_meshes.extend(captured)
            return

        if tok == 'USE':
            use_name = scanner.next_token()
            if use_name in defs:
                obj = defs[use_name]
                self._emit_def_object(obj, transform)
                if collect_meshes is not None and obj[0] == 'meshes':
                    collect_meshes.extend(obj[1])
                elif collect_meshes is not None and obj[0] == 'mesh':
                    _, pts, quads, tris = obj
                    collect_meshes.append((pts, quads, tris, None))
            return

        if tok == 'ROUTE':
            # ROUTE NodeA.eventOut TO NodeB.eventIn
            scanner.next_token()
            scanner.next_token()
            scanner.next_token()
            return

        if tok in ('PROTO', 'EXTERNPROTO'):
            scanner.next_token()  # proto name
            if scanner.peek_token() == '[':
                scanner.next_token()
                scanner.skip_bracket_block()
            if tok == 'PROTO' and scanner.peek_token() == '{':
                scanner.next_token()
                scanner.skip_braced_block()
            elif tok == 'EXTERNPROTO':
                scanner.skip_field_value()
            return

        self._parse_node(scanner, tok, base_dir, transform, defs, None, collect_meshes)

    def _parse_node(
        self,
        scanner: _VRMLScanner,
        node_type: str,
        base_dir: str,
        transform: Optional[np.ndarray],
        defs: dict[str, Any],
        def_name: Optional[str],
        collect_meshes: Optional[list[tuple[np.ndarray, np.ndarray, np.ndarray, Optional[np.ndarray]]]],
    ) -> None:
        if scanner.peek_token() != '{':
            return
        scanner.next_token()  # '{'

        if node_type == 'Transform':
            self._parse_transform(scanner, base_dir, transform, defs, collect_meshes)
        elif node_type in _GROUPING_NODES:
            self._parse_group(scanner, base_dir, transform, defs, collect_meshes)
        elif node_type == 'Shape':
            mesh = self._parse_shape(scanner, defs)
            if mesh is not None:
                pts, quads, tris = mesh
                self._emit_mesh(pts, quads, tris, transform)
                if def_name is not None:
                    defs[def_name] = ('mesh', pts, quads, tris)
                if collect_meshes is not None:
                    collect_meshes.append((pts, quads, tris, None))
        elif node_type == 'Inline':
            self._parse_inline(scanner, base_dir, transform)
        else:
            scanner.skip_braced_block()

    def _parse_transform(
        self,
        scanner: _VRMLScanner,
        base_dir: str,
        parent_transform: Optional[np.ndarray],
        defs: dict[str, Any],
        collect_meshes: Optional[list[tuple[np.ndarray, np.ndarray, np.ndarray, Optional[np.ndarray]]]],
    ) -> None:
        translation = None
        rotation = None
        scale = None
        scale_orientation = None
        center = None
        children_positions: list[tuple[int, bool]] = []

        # First pass over Transform fields so transform fields appearing *after*
        # children [...] still apply to children (valid in VRML 2.0).
        while True:
            field = scanner.next_token()
            if field is None or field == '}':
                break
            if field == 'translation':
                translation = scanner.read_floats(3)
            elif field == 'rotation':
                rotation = scanner.read_floats(4)
            elif field == 'scale':
                scale = scanner.read_floats(3)
            elif field == 'scaleOrientation':
                scale_orientation = scanner.read_floats(4)
            elif field == 'center':
                center = scanner.read_floats(3)
            elif field == 'children':
                tok = scanner.peek_token()
                if tok == '[':
                    scanner.next_token()
                    children_positions.append((scanner.pos, True))
                    scanner.skip_bracket_block()
                else:
                    children_positions.append((scanner.pos, False))
                    scanner.skip_field_value()
            else:
                scanner.skip_field_value()

        end_pos = scanner.pos
        local_tf = _build_transform_matrix(
            translation, rotation, scale, scale_orientation, center
        )
        combined_tf = _combine_transforms(parent_transform, local_tf)

        child_meshes: Optional[list[tuple[np.ndarray, np.ndarray, np.ndarray, Optional[np.ndarray]]]] = (
            [] if collect_meshes is not None else None
        )
        for child_pos, is_list in children_positions:
            scanner.pos = child_pos
            if is_list:
                while True:
                    tok = scanner.peek_token()
                    if tok is None or tok == ']':
                        break
                    self._parse_statement(scanner, base_dir, combined_tf, defs, child_meshes)
            else:
                self._parse_statement(scanner, base_dir, combined_tf, defs, child_meshes)

        if collect_meshes is not None and child_meshes:
            for pts, quads, tris, sub_tf in child_meshes:
                collect_meshes.append((pts, quads, tris, _combine_transforms(local_tf, sub_tf)))

        scanner.pos = end_pos

    def _parse_group(
        self,
        scanner: _VRMLScanner,
        base_dir: str,
        transform: Optional[np.ndarray],
        defs: dict[str, Any],
        collect_meshes: Optional[list[tuple[np.ndarray, np.ndarray, np.ndarray, Optional[np.ndarray]]]],
    ) -> None:
        while True:
            field = scanner.next_token()
            if field is None or field == '}':
                break
            if field in ('children', 'level', 'choice'):
                tok = scanner.peek_token()
                if tok == '[':
                    scanner.next_token()
                    while True:
                        t = scanner.peek_token()
                        if t is None or t == ']':
                            scanner.next_token()
                            break
                        self._parse_statement(scanner, base_dir, transform, defs, collect_meshes)
                else:
                    self._parse_statement(scanner, base_dir, transform, defs, collect_meshes)
            else:
                scanner.skip_field_value()

    def _parse_inline(
        self,
        scanner: _VRMLScanner,
        base_dir: str,
        transform: Optional[np.ndarray],
    ) -> None:
        urls: list[str] = []
        while True:
            field = scanner.next_token()
            if field is None or field == '}':
                break
            if field == 'url':
                urls = scanner.read_mfstring()
            else:
                scanner.skip_field_value()

        # Per VRML 2.0 spec, Inline.url is an ordered list of fallback URLs
        for url in urls:
            if url.startswith(('http://', 'https://', 'ftp://')):
                if self.log is not None:
                    self.log.warning(f'Skipping remote VRML Inline URL: {url}')
                continue
            path = url[7:] if url.startswith('file://') else url
            if not os.path.isabs(path):
                path = os.path.normpath(os.path.join(base_dir, path))
            if os.path.exists(path):
                self.parse_file(path, transform=transform)
                return

        if urls and self.log is not None:
            self.log.warning(f'Could not resolve VRML Inline url={urls!r} from {base_dir}')

    def _parse_shape(
        self,
        scanner: _VRMLScanner,
        defs: dict[str, Any],
    ) -> Optional[tuple[np.ndarray, np.ndarray, np.ndarray]]:
        mesh = None
        while True:
            field = scanner.next_token()
            if field is None or field == '}':
                break
            if field == 'geometry':
                mesh = self._parse_geometry_value(scanner, defs)
            else:
                scanner.skip_field_value()
        return mesh

    def _parse_geometry_value(
        self,
        scanner: _VRMLScanner,
        defs: dict[str, Any],
    ) -> Optional[tuple[np.ndarray, np.ndarray, np.ndarray]]:
        tok = scanner.next_token()
        if tok is None or tok == 'NULL':
            return None
        def_name = None
        if tok == 'DEF':
            def_name = scanner.next_token()
            tok = scanner.next_token()
        elif tok == 'USE':
            use_name = scanner.next_token()
            obj = defs.get(use_name)
            if obj is not None and obj[0] == 'mesh':
                return obj[1], obj[2], obj[3]
            return None

        if tok == 'IndexedFaceSet':
            scanner.expect('{')
            mesh = self._parse_indexed_face_set(scanner, defs)
            if def_name is not None and mesh is not None:
                defs[def_name] = ('mesh', mesh[0], mesh[1], mesh[2])
            return mesh

        # Other geometry primitives (Sphere, Box, Cone, Cylinder, etc.)
        if scanner.peek_token() == '{':
            scanner.next_token()
            scanner.skip_braced_block()
        return None

    def _parse_indexed_face_set(
        self,
        scanner: _VRMLScanner,
        defs: dict[str, Any],
    ) -> Optional[tuple[np.ndarray, np.ndarray, np.ndarray]]:
        points: Optional[np.ndarray] = None
        quads = np.empty((0, 4), dtype=np.int32)
        tris = np.empty((0, 3), dtype=np.int32)

        while True:
            field = scanner.next_token()
            if field is None or field == '}':
                break
            if field == 'coord':
                points = self._parse_coord_value(scanner, defs)
            elif field == 'coordIndex':
                tok = scanner.next_token()
                if tok == '[':
                    coord_index = scanner.read_numeric_bracket_block(np.int32)
                    quads, tris = coord_index_to_quads_tris(coord_index)
                elif tok is not None:
                    # Single-value edge case
                    pass
            else:
                scanner.skip_field_value()

        if points is None:
            return None
        return points, quads, tris

    def _parse_coord_value(
        self,
        scanner: _VRMLScanner,
        defs: dict[str, Any],
    ) -> Optional[np.ndarray]:
        tok = scanner.next_token()
        if tok is None or tok == 'NULL':
            return None
        def_name = None
        if tok == 'DEF':
            def_name = scanner.next_token()
            tok = scanner.next_token()
        elif tok == 'USE':
            use_name = scanner.next_token()
            obj = defs.get(use_name)
            if obj is not None and obj[0] == 'coord':
                return obj[1]
            return None

        if tok != 'Coordinate':
            if scanner.peek_token() == '{':
                scanner.next_token()
                scanner.skip_braced_block()
            return None

        scanner.expect('{')
        points: Optional[np.ndarray] = None
        while True:
            field = scanner.next_token()
            if field is None or field == '}':
                break
            if field == 'point':
                scanner.expect('[')
                flat = scanner.read_numeric_bracket_block(np.float64)
                points = flat.reshape(-1, 3) if flat.size else np.empty((0, 3), dtype=np.float64)
            else:
                scanner.skip_field_value()

        if def_name is not None and points is not None:
            defs[def_name] = ('coord', points)
        return points

    def get_arrays(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        if not self.all_points:
            points = np.empty((0, 3), dtype=np.float64)
        elif len(self.all_points) == 1:
            points = self.all_points[0]
        else:
            points = np.vstack(self.all_points)

        if not self.all_quads:
            quads = np.empty((0, 4), dtype=np.int32)
        elif len(self.all_quads) == 1:
            quads = self.all_quads[0]
        else:
            quads = np.vstack(self.all_quads)

        if not self.all_tris:
            tris = np.empty((0, 3), dtype=np.int32)
        elif len(self.all_tris) == 1:
            tris = self.all_tris[0]
        else:
            tris = np.vstack(self.all_tris)

        return points, quads, tris


def read_vrml_fast(
    vrml_filename: str,
    log: Any = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Reads a VRML 2.0 file (.wrl or gzip-compressed .wrz) into NumPy arrays.

    Parameters
    ----------
    vrml_filename : str
        Path to the VRML file.
    log : SimpleLogger, optional
        Optional logger for warnings.

    Returns
    -------
    nodes : (N, 3) float64 ndarray
    quads : (Nq, 4) int32 ndarray
    tris : (Nt, 3) int32 ndarray
    """
    if not os.path.exists(vrml_filename):
        raise FileNotFoundError(f'VRML file not found: {vrml_filename!r}')
    parser = _VRMLFastParser(log=log)
    parser.parse_file(vrml_filename)
    return parser.get_arrays()
