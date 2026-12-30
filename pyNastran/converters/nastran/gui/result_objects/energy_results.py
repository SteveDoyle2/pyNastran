"""
GUI result wrapper for centroidal element scalars (Element Strain Energy,
Percent of Total Strain, Strain Energy Density, Kinetic Energy) that also
supports nodal averaging and Patran-style averaging domains.
"""
from __future__ import annotations
from typing import Optional
import numpy as np

from pyNastran.gui.gui_objects.gui_result import GuiResult
from pyNastran.op2.tools.nodal_averaging import ElementScalarData
from pyNastran.op2.tools.result_transforms import (
    AVERAGING_DOMAIN_ALL, AVERAGING_DOMAINS, ResultGeometry,
    normalize_averaging_domain)

NODAL_COMBINE_METHODS = [
    'Centroid', 'Absolute Max', 'Mean', 'Min', 'Max',
    'Std. Dev.', 'Difference']


class CentroidalNodalGuiResult(GuiResult):
    """
    A ``GuiResult`` whose default view is centroidal, with optional
    elemental->nodal averaging and Patran-style averaging domains.
    """
    def __init__(self,
                 subcase_id: int,
                 header: str,
                 title: str,
                 scalar: np.ndarray,
                 element_id: np.ndarray,
                 node_id: Optional[np.ndarray]=None,
                 geometry: Optional[ResultGeometry]=None,
                 data_format: str='%.3e',
                 mask_value=None,
                 nlabels=None, labelsize=None, ncolors=None,
                 colormap: str='',
                 uname: str='CentroidalNodalGuiResult'):
        self.geometry = geometry
        super().__init__(
            subcase_id, header=header, title=title, location='centroid',
            scalar=scalar, mask_value=mask_value,
            nlabels=nlabels, labelsize=labelsize, ncolors=ncolors,
            colormap=colormap, data_format=data_format, uname=uname)
        self.element_id = np.asarray(element_id, dtype='int64')
        self.node_id = (
            np.asarray(node_id, dtype='int64') if node_id is not None
            else (geometry.node_id if geometry is not None else np.zeros(0, dtype='int64'))
        )
        self.data = ElementScalarData(self.element_id, self.scalar, geometry=geometry)
        self.nodal_combine = 'Centroid'
        self.averaging_domain = AVERAGING_DOMAIN_ALL
        self._base_header = header

    def has_nodal_combine_transform(self, i: int, resname: str) -> tuple[bool, list[str]]:
        if self.geometry is None:
            return False, []
        return True, list(NODAL_COMBINE_METHODS)

    def has_averaging_domain(self, i: int, resname: str) -> tuple[bool, list[str]]:
        if self.geometry is None:
            return False, []
        return True, list(AVERAGING_DOMAINS)

    def get_averaging_domain(self, i: int, resname: str) -> str:
        if self.nodal_combine == 'Centroid':
            return AVERAGING_DOMAIN_ALL
        return self.averaging_domain

    def get_location(self, i: int, name: str) -> str:
        if self.nodal_combine == 'Centroid':
            return 'centroid'
        return 'node'

    def set_sidebar_args(self, i: int, name: str,
                         nodal_combine: str='',
                         averaging_domain: str='',
                         **kwargs) -> None:
        if self.geometry is None:
            return
        if nodal_combine and nodal_combine in NODAL_COMBINE_METHODS:
            self.nodal_combine = nodal_combine
        elif not nodal_combine:
            self.nodal_combine = 'Centroid'

        if averaging_domain:
            domain = normalize_averaging_domain(averaging_domain)
            self.averaging_domain = domain if domain in AVERAGING_DOMAINS else AVERAGING_DOMAIN_ALL
        else:
            self.averaging_domain = AVERAGING_DOMAIN_ALL

    def get_annotation(self, i: int, name: str) -> str:
        if self.nodal_combine == 'Centroid':
            return self._base_header
        if self.averaging_domain == AVERAGING_DOMAIN_ALL:
            return f'{self._base_header} ({self.nodal_combine})'
        return f'{self._base_header} ({self.nodal_combine}, {self.averaging_domain})'

    def _get_nodal_sparse(self) -> tuple[np.ndarray, np.ndarray]:
        return self.data.get_result(
            itime=0, location='node',
            nodal_combine=self.nodal_combine,
            averaging_domain=self.averaging_domain,
            geometry=self.geometry)

    def get_domain_fringe_result(self, i: int, name: str,
                                 ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Gets (node_ids, domain_ids, values) for split-mesh nodal plotting."""
        ids, vals = self._get_nodal_sparse()
        return ids[:, 0], ids[:, 1], vals

    def get_fringe_result(self, i: int, name: str) -> np.ndarray:
        if self.nodal_combine == 'Centroid':
            return super().get_fringe_result(i, name)
        ids, vals = self._get_nodal_sparse()
        if self.averaging_domain != AVERAGING_DOMAIN_ALL:
            return vals
        nnode = len(self.node_id)
        out = np.full(nnode, np.nan, dtype=vals.dtype)
        inodes = np.searchsorted(self.node_id, ids)
        valid = (inodes < nnode) & (self.node_id[np.minimum(inodes, max(nnode - 1, 0))] == ids)
        out[inodes[valid]] = vals[valid]
        return out

    def get_fringe_vector_result(self, i: int, name: str) -> tuple[np.ndarray, None]:
        return self.get_fringe_result(i, name), None

    def get_min_max(self, i: int, name: str) -> tuple[float, float]:
        if self.nodal_combine == 'Centroid':
            return super().get_min_max(i, name)
        unused_ids, vals = self._get_nodal_sparse()
        if len(vals) == 0 or not np.any(np.isfinite(vals)):
            return np.nan, np.nan
        return float(np.nanmin(vals)), float(np.nanmax(vals))
