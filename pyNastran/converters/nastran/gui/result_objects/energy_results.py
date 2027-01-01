"""
GUI result wrapper for centroidal element scalars (Element Strain Energy,
Percent of Total Strain, Strain Energy Density, Kinetic Energy) that also
supports nodal averaging and Patran-style averaging domains.
"""
from __future__ import annotations
from typing import Optional
import numpy as np

from pyNastran.gui.gui_objects.gui_result import GuiResult
from pyNastran.op2.tools.results.nodal_averaging import ElementScalarData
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

    def write_h5(self, h5_group) -> None:
        """Writes this CentroidalNodalGuiResult to an HDF5 group."""
        super().write_h5(h5_group)
        h5_group.attrs['nodal_combine'] = str(self.nodal_combine)
        h5_group.attrs['averaging_domain'] = str(self.averaging_domain)
        h5_group.attrs['base_header'] = str(self._base_header)
        if self.element_id is not None and len(self.element_id) > 0:
            h5_group.create_dataset('element_id', data=np.asarray(self.element_id, dtype='int64'))

    @classmethod
    def load_h5(cls, h5_group, context=None) -> CentroidalNodalGuiResult:
        """Loads a CentroidalNodalGuiResult from an HDF5 group written by ``write_h5``."""
        from pyNastran.gui.gui_objects.pynas_result_h5 import attr_str
        base = GuiResult.load_h5(h5_group)
        ctx = context or {}
        if 'element_id' in h5_group:
            element_id = np.asarray(h5_group['element_id'][()], dtype='int64')
        else:
            element_id = np.asarray(ctx.get('element_id', np.zeros(0, dtype='int64')), dtype='int64')
        node_id = ctx.get('node_id', None)
        geometry = ctx.get('geometry', None)
        base_header = attr_str(h5_group, 'base_header', base.header_default)
        obj = cls(
            subcase_id=base.subcase_id,
            header=base_header,
            title=base.title_default,
            scalar=base.scalar,
            element_id=element_id,
            node_id=node_id,
            geometry=geometry,
            data_format=base.data_format_default,
            nlabels=base.nlabels_default,
            labelsize=base.labelsize_default,
            ncolors=base.ncolors_default,
            colormap=base.colormap_default,
            uname=base.uname,
        )
        obj.header = base.header
        obj.title = base.title
        obj.data_format = base.data_format
        obj.colormap = base.colormap
        obj.nlabels = base.nlabels
        obj.labelsize = base.labelsize
        obj.ncolors = base.ncolors
        obj.min_value = base.min_value
        obj.max_value = base.max_value
        obj.min_default = base.min_default
        obj.max_default = base.max_default
        obj.nodal_combine = attr_str(h5_group, 'nodal_combine', 'Centroid')
        obj.averaging_domain = attr_str(h5_group, 'averaging_domain', AVERAGING_DOMAIN_ALL)
        return obj
