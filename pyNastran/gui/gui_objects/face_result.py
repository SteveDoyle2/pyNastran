"""
defines:
 - FaceResult

"""
from __future__ import annotations
from typing import Optional
import numpy as np

from pyNastran.gui.gui_objects.gui_result import GuiResult


class FaceResult(GuiResult):
    """
    A scalar on a set of element faces (e.g., applied pressure) with an
    optional vector on each face.

    The faces are drawn as their own actor, so a value on one face of a
    solid colors that face (not the whole element).

     - Fringe: the faces colored by the value
     - Vector: an arrow on each face along ``face_vector``

    The model itself is drawn in the NaN color.
    """
    def __init__(self, subcase_id: int, header: str, title: str,
                 nelements: int,
                 element_index: np.ndarray,
                 face_xyz: np.ndarray,
                 face_nnodes: np.ndarray,
                 face_centroid: np.ndarray,
                 face_value: np.ndarray,
                 face_vector: np.ndarray,
                 face_outward: np.ndarray,
                 data_format: Optional[str]=None,
                 uname: str='FaceResult'):
        """
        Parameters
        ----------
        subcase_id : int
            the flag that points to self.subcases for a message
        header : str
            the sidebar word that goes in the lower left
        title : str
            the legend title
        nelements : int
            the number of cells in the model grid
        element_index : (nfaces, ) int ndarray
            the grid cell index of the element that owns each face
        face_xyz : (nfaces, 4, 3) float ndarray
            the corner positions; face_xyz[i, 3] is ignored for a triangle
        face_nnodes : (nfaces, ) int ndarray
            3 (triangle) or 4 (quad)
        face_centroid : (nfaces, 3) float ndarray
            the face centroids
        face_value : (nfaces, ) float ndarray
            the fringe value on each face
        face_vector : (nfaces, 3) float ndarray
            the unit direction a positive value acts in
        face_outward : (nfaces, 3) float ndarray
            the unit normal pointing away from the element; the faces are
            offset along it so they're drawn on top of the model
        data_format : str; default=None -> '%.2f'
            the legend format

        Notes
        -----
        The base class ``scalar`` (``get_fringe_result``) holds the face
        value of each element (NaN if unloaded; the last face wins if an
        element has several), so probing and the min/max markers work on
        the model grid.  The GUI draws the model in the NaN color instead
        of this fringe (``GuiQtCommon._set_case``).

        """
        nfaces = len(element_index)
        assert face_xyz.shape == (nfaces, 4, 3), face_xyz.shape
        assert face_nnodes.shape == (nfaces, ), face_nnodes.shape
        assert face_centroid.shape == (nfaces, 3), face_centroid.shape
        assert face_value.shape == (nfaces, ), face_value.shape
        assert face_vector.shape == (nfaces, 3), face_vector.shape
        assert face_outward.shape == (nfaces, 3), face_outward.shape
        scalar = np.full(nelements, np.nan, dtype='float32')
        scalar[element_index] = face_value
        GuiResult.__init__(self, subcase_id, header, title, 'centroid', scalar,
                           data_format=data_format, uname=uname)
        self.element_index = element_index
        self.face_xyz = face_xyz
        self.face_nnodes = face_nnodes
        self.face_centroid = face_centroid
        self.face_value = face_value
        self.face_vector = face_vector
        self.face_outward = face_outward

        # the min/max come from the faces (an element may have several)
        iface_min = int(np.argmin(face_value))
        iface_max = int(np.argmax(face_value))
        self.imin = int(element_index[iface_min])
        self.imax = int(element_index[iface_max])
        self.min_default = face_value[iface_min]
        self.max_default = face_value[iface_max]
        self.min_value = self.min_default
        self.max_value = self.max_default

    def has_output_checks(self, i: int, resname: str) -> tuple[bool, bool, bool,
                                                               bool, bool, bool]:
        """Fringe (colored faces) and Vector (arrows) are both on by default"""
        is_enabled_fringe = True
        is_checked_fringe = True
        is_enabled_disp = False
        is_checked_disp = False
        is_enabled_vector = True
        is_checked_vector = True
        out = (
            is_enabled_fringe, is_checked_fringe,
            is_enabled_disp, is_checked_disp,
            is_enabled_vector, is_checked_vector)
        return out

    def get_face_polygons(self, offset: float) -> tuple[np.ndarray, list[np.ndarray]]:
        """
        Gets the face corners, offset along the outward normal

        Parameters
        ----------
        offset : float
            the distance to move each face off the element

        Returns
        -------
        xyz : (npoints, 3) float ndarray
            the corners (faces don't share points)
        polygons : list[(3, ) or (4, ) int ndarray]
            the point indices of each face

        """
        xyz_list = []
        polygons = []
        ipoint = 0
        for xyz, nnodes, outward in zip(self.face_xyz, self.face_nnodes, self.face_outward):
            xyz_list.append(xyz[:nnodes] + offset * outward)
            polygons.append(np.arange(ipoint, ipoint + nnodes))
            ipoint += nnodes
        return np.vstack(xyz_list), polygons

    def get_face_arrows(self, arrow_length: float) -> tuple[np.ndarray, np.ndarray]:
        """
        Gets the arrows; the length scales with |value|

        Parameters
        ----------
        arrow_length : float
            the length of the arrow with the largest |value|

        Returns
        -------
        tail : (nfaces, 3) float ndarray
            the arrow start; a positive value points at the face from
            outside of it, a negative value points away from the face
        arrow : (nfaces, 3) float ndarray
            the arrow vector

        """
        value = self.face_value.astype('float64')
        max_abs = np.abs(value).max()
        scale = arrow_length / max_abs if max_abs > 0. else 0.
        arrow = (scale * value)[:, np.newaxis] * self.face_vector
        tail = self.face_centroid.copy()
        ipositive = value > 0.
        tail[ipositive] -= arrow[ipositive]
        return tail, arrow

    def __repr__(self) -> str:
        msg = (f'FaceResult(title={self.title!r}, subcase_id={self.subcase_id}, '
               f'nfaces={len(self.face_value)})')
        return msg
