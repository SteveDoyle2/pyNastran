"""
Vectorized BDF (``bdfv``) section-stiffness extraction along a structural span.

Cuts a shell (and optionally bar/beam) ``bdfv.BDF`` model at user-specified
stations, integrates the section properties at each cut, and produces:

- area, second moments of area, and polar moment (A, I, J)
- modulus-weighted stiffnesses (EA, EI, GJ) with composite laminate support
- Bredt-Batho torsion and transverse-shear-flow shear center
- an equivalent CBEAM stick model (written via ``bdfv.BDF``)
- span-wise CSV and optional matplotlib PNG plots (lazy-imported)

The primary entry point is ``cut_and_plot_moi``.
"""
from __future__ import annotations
import os
from itertools import count
from pathlib import Path
from typing import Any, Optional, TYPE_CHECKING

import numpy as np
from cpylog import SimpleLogger

from pyNastran.bdf.cards.coordinate_systems import (
    CORD2R,
    rtz_to_xyz_array,
    xyz_to_rtz_array,
)
from pyNastran.bdf.field_writer_8 import print_card_8
from pyNastran.bdf.mesh_utils.cut.shear_center import shear_center
from pyNastran.bdf.mesh_utils.cut.torsion import bredt_batho_gj
from pyNastran.bdfv.bdf import BDF, read_bdf
from pyNastran.bdfv.mesh_utils.cut.cut_model_by_plane import (
    _setup_faces,
    cut_face_model_by_coord,
)

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.utils import PathLike

Rods = tuple[np.ndarray, np.ndarray, np.ndarray]

_SHELL_TYPES = frozenset(['CTRIA3', 'CQUAD4', 'CTRIA6', 'CQUAD8', 'CTRIAR', 'CQUADR'])


def _element_triad(xyz_a: np.ndarray,
                   xyz_b: np.ndarray,
                   x_vector: np.ndarray,
                   ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    The MSC CBEAM element triad for ``offt='GGG'`` (orientation vector in the
    basic frame)::

        x_e  along GA+WA -> GB+WB
        y_e  the part of v normal to x_e   (plane 1 contains x_e and v)
        z_e  = x_e cross y_e
    """
    dxyz = xyz_b - xyz_a
    norm = np.linalg.norm(dxyz)
    if norm == 0.0:
        raise ValueError(f'coincident beam ends {xyz_a} and {xyz_b}')
    x_e = dxyz / norm

    y_e = x_vector - x_vector.dot(x_e) * x_e
    norm_y = np.linalg.norm(y_e)
    if norm_y < 1e-8:
        raise ValueError(
            f'x_vector={x_vector} is parallel to the beam axis {x_e}; '
            'the CBEAM orientation plane is undefined')
    y_e /= norm_y
    z_e = np.cross(x_e, y_e)
    return x_e, y_e, z_e


def _project_section(ixx: float, izz: float, ixz: float,
                     y_e: np.ndarray, z_e: np.ndarray,
                     plane_i: np.ndarray, plane_k: np.ndarray,
                     ) -> tuple[float, float, float]:
    """
    Rotates the cut-plane second moments onto the element axes.

    Returns ``(I1, I2, I12)``.
    """
    def _in_plane(vec: np.ndarray) -> tuple[float, float]:
        c = vec.dot(plane_i)
        s = vec.dot(plane_k)
        norm = np.hypot(c, s)
        if norm < 1e-8:
            raise ValueError(
                f'element axis {vec} is normal to the cut plane spanned by '
                f'{plane_i} and {plane_k}; the section cannot be projected')
        return c / norm, s / norm

    cy, sy = _in_plane(y_e)
    cz, sz = _in_plane(z_e)

    i1 = cy * cy * ixx + 2. * cy * sy * ixz + sy * sy * izz
    i2 = cz * cz * ixx + 2. * cz * sz * ixz + sz * sz * izz
    i12 = cy * cz * ixx + (cy * sz + sy * cz) * ixz + sy * sz * izz
    return i1, i2, i12


def cut_and_plot_moi(bdf_filename: PathLike | BDF,
                     normal_plane: np.ndarray,
                     log: SimpleLogger,
                     stations: list[float] | np.ndarray,
                     coords: list[CORD2R],
                     x_vector: list[float],
                     include_lines: bool=False,
                     include_solids: bool=False,
                     torsion_mode: str='auto',
                     face_data: Optional[Any]=None,
                     dirname: PathLike='',
                     ifig: int=1,
                     debug_vectorize: bool=True,
                     debug_v3: bool=False,
                     rho: float=1.0,
                     xyz_round: int | None=None,
                     area_round: int | None=None,
                     inertia_round: int | None=None,
                     beam_grid_xyz: Optional[np.ndarray]=None,
                     beam_grid_ids: Optional[np.ndarray]=None,
                     beam_id0: int=1,
                     stop_on_failure: bool=False,
                     cut_data_span_filename: PathLike='cut_data_vs_span.csv',
                     beam_model_bdf_filename: PathLike='equivalent_beam_model.bdf',
                     thetas_csv_filename: PathLike='thetas.csv',
                     normalized_inertia_png_filename: PathLike='normalized_inertia_vs_span.png',
                     area_span_png_filename: PathLike='area_vs_span.png',
                     amoi_span_png_filename: PathLike='amoi_vs_span.png',
                     e_amoi_span_png_filename: PathLike='e_amoi_vs_span.png',
                     centroid_span_png_filename: PathLike='centroid_vs_span.png',
                     plot: bool=True,
                     show: bool=False) -> tuple[dict[str, np.ndarray],
                                                list[str], list[str], int]:
    """
    Cut a ``bdfv.BDF`` shell (and optionally bar/beam) FEM at prescribed
    stations and return the section stiffness distribution along the span.
    """
    assert isinstance(x_vector, list), x_vector
    assert len(x_vector) == 3, x_vector

    if isinstance(dirname, str):
        dirname = Path(dirname)
    if isinstance(bdf_filename, BDF):
        model = bdf_filename
        if model.grid.n == 0 and len(model.grid.cards) > 0:
            model.setup()
    else:
        model = read_bdf(bdf_filename, log=log)

    normal_plane_arr = np.asarray(normal_plane, dtype='float64')

    out = _get_station_data(
        model, model,
        stations, coords, normal_plane_arr,
        dirname, face_data=face_data,
        include_lines=include_lines, include_solids=include_solids,
        debug_vectorize=debug_vectorize,
        debug_v3=debug_v3,
        stop_on_failure=stop_on_failure,
        torsion_mode=torsion_mode,
    )
    (thetas, stations_out, dx, dz, L, A, I, J, ExI, EyI, GJ, avg_centroid,
     plane_bdf_filenames, plane_bdf_filenames2, ExA, EyA, GA,
     avg_centroid_global, neutral_axis_global, shear_center_global,
     neutral_axis_offset) = out

    assert len(stations_out) > 0, stations_out
    if thetas_csv_filename:
        thetas_path = dirname / thetas_csv_filename
        with open(thetas_path, 'w') as csv_file:
            csv_file.write('# eid(%d),theta,Ex,Ey,Gxy\n')
            for eid, (theta, ex, ey, gxy) in sorted(thetas.items()):
                csv_file.write(f'{eid:d},{theta},{ex},{ey},{gxy}\n')

    avg_centroid[:, 1] = stations_out

    Ix = I[:, 0]
    Iz = I[:, 2]
    ExIx = ExI[:, 0]
    ExIz = ExI[:, 2]
    ExIxz = ExI[:, 5]
    J = Ix + Iz

    if beam_model_bdf_filename:
        beam_path = dirname / beam_model_bdf_filename
        plane_i = np.array([coord.i for coord in coords], dtype='float64')
        plane_k = np.array([coord.k for coord in coords], dtype='float64')
        _write_beam_model(
            neutral_axis_global, shear_center_global, neutral_axis_offset,
            A, ExA, GA,
            ExIx, ExIz, ExIxz, GJ,
            x_vector=x_vector,
            plane_i=plane_i, plane_k=plane_k,
            bdf_filename=beam_path,
            rho=rho, xyz_round=xyz_round, area_round=area_round,
            inertia_round=inertia_round,
            beam_grid_xyz=beam_grid_xyz, beam_grid_ids=beam_grid_ids,
            beam_id0=beam_id0, log=log,
        )

    if cut_data_span_filename:
        csv_path = dirname / cut_data_span_filename
        inotnan = np.isfinite(stations_out)
        X = np.column_stack([
            stations_out, dx, dz, A,
            I, J,
            ExI,
            EyI,
            GJ,
            avg_centroid,
        ])[inotnan, :]
        header = (
            'station,dx,dz,A,'
            'Ix,Iy,Iz,Ixy,Ixz,Iyz,J,'
            'Ex*Ix,Ex*Iy,Ex*Iz,Ex*Ixy,Ex*Ixz,Ex*Iyz,'
            'Ey*Ix,Ey*Iy,Ey*Iz,Ey*Ixy,Ey*Ixz,Ey*Iyz,'
            'GJ,'
            'xcentroid,ycentroid,zcentroid'
        )
        np.savetxt(csv_path, X, header=header, delimiter=',')

    if plot:
        ifig = plot_inertia(
            log, stations_out, A, I, J,
            ExI, EyI, GJ, avg_centroid, show=show,
            dirname=dirname, ifig=ifig,
            normalized_inertia_png_filename=normalized_inertia_png_filename,
            amoi_span_png_filename=amoi_span_png_filename,
            e_amoi_span_png_filename=e_amoi_span_png_filename,
            centroid_span_png_filename=centroid_span_png_filename,
        )

    out_dict = {
        'stations': stations_out, 'L': L, 'A': A, 'I': I, 'J': J,
        'ExI': ExI, 'EyI': EyI, 'GJ': GJ, 'avg_centroid': avg_centroid,
        'neutral_axis': neutral_axis_global,
        'shear_center': shear_center_global,
    }
    return out_dict, plane_bdf_filenames, plane_bdf_filenames2, ifig


def load_moi_data(csv_filename: PathLike) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray,
                                                   np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Read a ``cut_data_vs_span.csv`` written by ``cut_and_plot_moi`` and
    return ``(y, A, I, J, ExI, EyI, GJ, avg_centroid)``.

    Pure numpy implementation (does not require ``pandas``).
    """
    data = np.loadtxt(csv_filename, delimiter=',', comments='#', ndmin=2)
    y = data[:, 0]
    A = data[:, 3]
    I = data[:, 4:10]
    J = data[:, 10]
    ExI = data[:, 11:17]
    EyI = data[:, 17:23]
    GJ = data[:, 23]
    avg_centroid = data[:, 24:27]
    return y, A, I, J, ExI, EyI, GJ, avg_centroid


def _write_beam_model(neutral_axis: np.ndarray,
                      shear_center_arr: np.ndarray,
                      neutral_axis_offset: np.ndarray,
                      A: np.ndarray,
                      ExA: np.ndarray,
                      GA: np.ndarray,
                      ExIxx: np.ndarray,
                      ExIzz: np.ndarray,
                      ExIxz: np.ndarray,
                      GJ: np.ndarray,
                      x_vector: list[float],
                      plane_i: np.ndarray,
                      plane_k: np.ndarray,
                      bdf_filename: PathLike='',
                      rho: float=0.1,
                      xyz_round: int | None=None,
                      area_round: int | None=None,
                      inertia_round: int | None=None,
                      beam_grid_xyz: Optional[np.ndarray]=None,
                      beam_grid_ids: Optional[np.ndarray]=None,
                      beam_id0: int=1,
                      log=None) -> None:
    """Writes an equivalent CBEAM stick model using ``bdfv.BDF``."""
    if isinstance(bdf_filename, str) and len(bdf_filename) == 0:
        return

    nstation = len(A)
    x_vec = np.asarray(x_vector, dtype='float64')
    plane_i = np.asarray(plane_i, dtype='float64')
    plane_k = np.asarray(plane_k, dtype='float64')
    neutral_axis = np.asarray(neutral_axis, dtype='float64')
    shear_center_arr = np.asarray(shear_center_arr, dtype='float64')
    neutral_axis_offset = np.asarray(neutral_axis_offset, dtype='float64')

    for nm, arr in (('plane_i', plane_i), ('plane_k', plane_k),
                    ('neutral_axis', neutral_axis),
                    ('shear_center', shear_center_arr)):
        if arr.shape != (nstation, 3):
            raise ValueError(
                f'{nm} must be ({nstation:d}, 3) to match the stations; '
                f'got {arr.shape}')
    if neutral_axis_offset.shape != (nstation, 2):
        raise ValueError(
            f'neutral_axis_offset must be ({nstation:d}, 2) to match the '
            f'stations; got {neutral_axis_offset.shape}')
    if beam_grid_xyz is not None:
        beam_grid_xyz = np.asarray(beam_grid_xyz, dtype='float64')
        if beam_grid_xyz.shape != (nstation, 3):
            raise ValueError(
                f'beam_grid_xyz must be ({nstation:d}, 3) to match the '
                f'stations; got {beam_grid_xyz.shape}')
        if not np.isfinite(beam_grid_xyz).all():
            raise ValueError('beam_grid_xyz contains NaN/inf')
    if beam_grid_ids is not None:
        if beam_grid_xyz is None:
            raise ValueError('beam_grid_ids requires beam_grid_xyz')
        beam_grid_ids = np.asarray(beam_grid_ids, dtype='int64')
        if beam_grid_ids.shape != (nstation,):
            raise ValueError(
                f'beam_grid_ids must be ({nstation:d},) to match the '
                f'stations; got {beam_grid_ids.shape}')
        if len(np.unique(beam_grid_ids)) != nstation:
            raise ValueError('beam_grid_ids are not unique')

    ivalid = np.where(
        np.isfinite(A) & np.isfinite(ExA) & np.isfinite(GA) &
        np.isfinite(neutral_axis).all(axis=1))[0]
    if len(ivalid) < 2:
        raise RuntimeError(
            f'cannot write an equivalent beam model; only {len(ivalid):d} '
            'valid station(s) were cut (2 are needed to make a CBEAM)')
    if beam_grid_xyz is not None and len(ivalid) != nstation and log is not None:
        idropped = np.setdiff1d(np.arange(nstation), ivalid)
        dropped = (beam_grid_ids[idropped].tolist()
                   if beam_grid_ids is not None else idropped.tolist())
        log.warning(
            f'{len(idropped):d} of {nstation:d} prescribed beam grid points '
            f'had no cut and were dropped: {dropped}.')

    neutral_axis = neutral_axis[ivalid, :]
    shear_center_arr = shear_center_arr[ivalid, :]
    neutral_axis_offset = neutral_axis_offset[ivalid, :]
    if beam_grid_xyz is not None:
        beam_grid_xyz = beam_grid_xyz[ivalid, :]
    if beam_grid_ids is not None:
        beam_grid_ids = beam_grid_ids[ivalid]
    A = A[ivalid]
    ExA = ExA[ivalid]
    GA = GA[ivalid]
    ExIxx = ExIxx[ivalid]
    ExIzz = ExIzz[ivalid]
    ExIxz = ExIxz[ivalid]
    GJ = GJ[ivalid]
    plane_i = plane_i[ivalid, :]
    plane_k = plane_k[ivalid, :]

    nofound = ~np.isfinite(shear_center_arr).all(axis=1)
    axis_xyz = np.where(nofound[:, np.newaxis], neutral_axis, shear_center_arr)
    if nofound.any() and log is not None:
        log.warning(
            f'{int(nofound.sum()):d} of {len(ivalid):d} stations have no shear '
            'center; the beam axis there falls back to the neutral axis and '
            'N1/N2 are written as 0.')

    du = neutral_axis_offset[:, 0]
    dv = neutral_axis_offset[:, 1]
    ExIxx = ExIxx - ExA * du ** 2
    ExIzz = ExIzz - ExA * dv ** 2
    ExIxz = ExIxz - ExA * du * dv

    Atotal = A.sum()
    E_ref = ExA.sum() / Atotal
    G_ref = GA.sum() / Atotal
    nu = E_ref / (2. * G_ref) - 1.

    area_eff = ExA / E_ref
    ixx_eff = ExIxx / E_ref
    izz_eff = ExIzz / E_ref
    ixz_eff = ExIxz / E_ref
    j_eff = GJ / G_ref
    k_eff = GA / (G_ref * area_eff)

    mid = beam_id0
    beam_model = BDF(debug=False)
    beam_model.add_mat1(mid=mid, E=E_ref, G=G_ref, nu=nu, rho=rho)

    if beam_grid_xyz is None:
        grid_xyz = axis_xyz
        offset = None
        if xyz_round is not None:
            grid_xyz = grid_xyz.round(xyz_round)
    else:
        grid_xyz = beam_grid_xyz
        offset = axis_xyz - beam_grid_xyz
        if xyz_round is not None:
            offset = offset.round(xyz_round)

    nid = (np.arange(1, len(grid_xyz) + 1) if beam_grid_ids is None
           else beam_grid_ids)
    if area_round is not None:
        area_eff = area_eff.round(area_round)
    if inertia_round is not None:
        j_eff = j_eff.round(inertia_round)

    for nidi, xyz in zip(nid, grid_xyz):
        beam_model.add_grid(int(nidi), xyz.tolist())

    axis_written = grid_xyz if offset is None else grid_xyz + offset

    skewed = 0
    for ielem in range(1, len(A)):
        eid = pid = beam_id0 + ielem - 1
        nids = [int(nid[ielem - 1]), int(nid[ielem])]
        g0 = None
        if offset is None:
            wa = None
            wb = None
        else:
            wa = offset[ielem - 1, :].tolist()
            wb = offset[ielem, :].tolist()
        beam_model.add_cbeam(
            eid, pid, nids, x_vec.tolist(), g0,
            offt='GGG', bit=None,
            pa=0, pb=0, wa=wa, wb=wb, sa=0, sb=0, comment='',
        )
        so = ['YES', 'YES']
        xxb = [0., 1.]
        area = [float(area_eff[ielem - 1]), float(area_eff[ielem])]

        xyz_a = axis_written[ielem - 1, :]
        xyz_b = axis_written[ielem, :]
        x_e, y_e, z_e = _element_triad(xyz_a, xyz_b, x_vec)
        i1, i2, i12, n1, n2 = [], [], [], [], []
        for iend in (ielem - 1, ielem):
            normal = np.cross(plane_i[iend, :], plane_k[iend, :])
            if abs(x_e.dot(normal)) < 0.966:
                skewed += 1
            i1i, i2i, i12i = _project_section(
                ixx_eff[iend], izz_eff[iend], ixz_eff[iend],
                y_e, z_e, plane_i[iend, :], plane_k[iend, :])
            if inertia_round is not None:
                i1i = round(i1i, inertia_round)
                i2i = round(i2i, inertia_round)
                i12i = round(i12i, inertia_round)
            i1.append(float(i1i))
            i2.append(float(i2i))
            i12.append(float(i12i))

            dxyz = neutral_axis[iend, :] - axis_written[iend, :]
            n1i = float(dxyz.dot(y_e))
            n2i = float(dxyz.dot(z_e))
            if xyz_round is not None:
                n1i = round(n1i, xyz_round)
                n2i = round(n2i, xyz_round)
            n1.append(n1i)
            n2.append(n2i)
        j = [float(j_eff[ielem - 1]), float(j_eff[ielem])]
        k1 = k2 = float(0.5 * (k_eff[ielem - 1] + k_eff[ielem]))
        beam_model.add_pbeam(
            pid, mid, xxb, so, area, i1, i2, i12, j, nsm=None,
            c1=None, c2=None, d1=None, d2=None, e1=None, e2=None, f1=None, f2=None,
            k1=k1, k2=k2, s1=0., s2=0., nsia=0., nsib=None, cwa=0., cwb=None,
            m1a=0., m2a=0., m1b=None, m2b=None,
            n1a=n1[0], n2a=n2[0], n1b=n1[1], n2b=n2[1],
            comment='',
        )
    if skewed and log is not None:
        log.warning(
            f'{skewed:d} of {2 * (len(A) - 1):d} beam ends have the element axis '
            'more than ~15 deg off the cut-plane normal (swept/canted beam).')
    beam_model.setup()
    beam_model.write_bdf(bdf_filename)


class _ShellLookup:
    """Vectorized lookup table of shell geometry & property IDs for a ``bdfv.BDF``."""

    def __init__(self, model: BDF) -> None:
        eids_list: list[np.ndarray] = []
        pids_list: list[np.ndarray] = []
        thick_list: list[np.ndarray] = []
        imat_list: list[np.ndarray] = []
        norm_list: list[np.ndarray] = []

        for card in model.element_cards:
            if card.n == 0 or card.type not in _SHELL_TYPES:
                continue
            _dxyz, _centroid, imat, _jmat, normal = card.material_coordinate_system()
            thickness = card.total_thickness()
            eids_list.append(card.element_id.astype('int32'))
            pids_list.append(card.property_id.astype('int32'))
            thick_list.append(thickness.astype('float64'))
            imat_list.append(imat.astype('float64'))
            norm_list.append(normal.astype('float64'))

        if eids_list:
            eids = np.hstack(eids_list)
            pids = np.hstack(pids_list)
            thick = np.hstack(thick_list)
            imats = np.vstack(imat_list)
            norms = np.vstack(norm_list)
            isort = np.argsort(eids)
            self.eids = eids[isort]
            self.pids = pids[isort]
            self.thickness = thick[isort]
            self.imat = imats[isort]
            self.normal = norms[isort]
        else:
            self.eids = np.empty(0, dtype='int32')
            self.pids = np.empty(0, dtype='int32')
            self.thickness = np.empty(0, dtype='float64')
            self.imat = np.empty((0, 3), dtype='float64')
            self.normal = np.empty((0, 3), dtype='float64')

        # Build property lookup sets for pshell, pcomp, pcompg
        self.pshell = model.pshell
        self.pcomp = model.pcomp
        self.pcompg = model.pcompg

    def get_prop_card(self, pid: int):
        for prop_card in (self.pshell, self.pcomp, self.pcompg):
            if prop_card.n == 0:
                continue
            idx = int(np.searchsorted(prop_card.property_id, pid))
            if idx < prop_card.n and prop_card.property_id[idx] == pid:
                return prop_card
        raise KeyError(f'Shell property pid={pid} not found in pshell/pcomp/pcompg')


def _get_equivalent_moduli(prop_card, pid: int,
                           imat_rotation_angle_deg: float,
                           thickness: float) -> tuple[float, float, float, float]:
    """
    Computes equivalent ``(Ex, Ey, Gxy, nu_xy)`` from ``[A]^{-1}`` for a single
    ``bdfv`` shell property (``PSHELL``, ``PCOMP``, or ``PCOMPG``).
    """
    if thickness == 0.0:
        return 0., 0., 0., 0.
    prop_i = prop_card.slice_card_by_id([pid])
    ABD = prop_i.get_ABD_matrices(imat_rotation_angle_deg, degrees=True)
    A = ABD[0, :3, :3]
    if np.linalg.det(A) == 0.0:
        raise RuntimeError(f'singular A matrix for pid={pid}: A={A.tolist()}')
    Ainv = np.linalg.inv(A)
    S = thickness * Ainv
    Ex = float(1. / S[0, 0])
    Ey = float(1. / S[1, 1])
    Gxy = float(1. / S[2, 2])
    nu_xy = float(-S[0, 1] / Ex)
    return Ex, Ey, Gxy, nu_xy


def _get_shell_inertia(model: BDF,
                       eid: int,
                       normal_plane: np.ndarray,
                       lengthi: float,
                       shell_lookup: Optional[_ShellLookup]=None,
                       ) -> tuple[float, float, float, float, float, float, float]:
    """
    Computes ``(thickness, area, imat_rotation_angle_deg, Ex, Ey, Gxy, nu_xy)``
    for a single shell element ``eid`` in a ``bdfv.BDF`` model.
    """
    if shell_lookup is None:
        shell_lookup = _ShellLookup(model)
    idx = int(np.searchsorted(shell_lookup.eids, eid))
    if idx >= len(shell_lookup.eids) or shell_lookup.eids[idx] != eid:
        raise KeyError(f'Shell element eid={eid} not found')

    thicknessi = float(shell_lookup.thickness[idx])
    imat = shell_lookup.imat[idx]
    element_normal = shell_lookup.normal[idx]
    pid = int(shell_lookup.pids[idx])

    # Rodrigues rotation maximizing rotated imat dot normal_plane:
    #   R1 @ imat = element_normal x imat
    #   R2 @ imat = imat - (element_normal . imat) * element_normal
    b = float(normal_plane @ np.cross(element_normal, imat))
    c = float(normal_plane @ (imat - (element_normal @ imat) * element_normal))
    imat_rotation_angle = float(np.arctan2(b, c))
    imat_rotation_angle_deg = float(np.degrees(imat_rotation_angle))
    if imat_rotation_angle_deg <= -90.:
        imat_rotation_angle_deg += 180.
    elif imat_rotation_angle_deg > 90.:
        imat_rotation_angle_deg -= 180.

    abs_cos_theta = abs(float(normal_plane @ element_normal))
    if abs_cos_theta > 0.9:  # <25.8 degrees (in-plane element)
        thicknessi = 0.
        areai = 0.
        Ex = Ey = Gxy = nu_xy = 0.
    else:
        prop_card = shell_lookup.get_prop_card(pid)
        Ex, Ey, Gxy, nu_xy = _get_equivalent_moduli(
            prop_card, pid, imat_rotation_angle_deg, thicknessi)
        areai = thicknessi * lengthi

    return thicknessi, areai, imat_rotation_angle_deg, Ex, Ey, Gxy, nu_xy


def get_element_inertias(
    model: BDF,
    normal_plane: np.ndarray,
    thetas: dict[int, tuple[float, float, float, float]],
    eids: np.ndarray,
    length: np.ndarray,
    centroid: np.ndarray,
    shell_prop_cache: dict[int, tuple[float, float, float, float, float]] | None=None,
    shell_lookup: Optional[_ShellLookup]=None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Vectorized extraction of per-element thickness, area, and equivalent
    moduli ``(Ex, Ey, Gxy)`` for every shell element in the cut ring.
    """
    if shell_lookup is None:
        shell_lookup = _ShellLookup(model)

    normal_plane_arr = np.asarray(normal_plane, dtype='float64')
    cg_list: list[np.ndarray] = []
    area_list: list[float] = []
    length_list: list[float] = []
    thickness_list: list[float] = []
    E_list: list[tuple[float, float, float]] = []

    for eid_raw, lengthi, centroidi in zip(eids, length, centroid):
        eid = int(eid_raw)
        if shell_prop_cache is not None and eid in shell_prop_cache:
            thicknessi, thetad, Ex, Ey, Gxy = shell_prop_cache[eid]
        else:
            idx = int(np.searchsorted(shell_lookup.eids, eid))
            if idx >= len(shell_lookup.eids) or shell_lookup.eids[idx] != eid:
                model.log.warning(f'skipping non-shell element eid={eid}')
                continue
            thicknessi, _areai, thetad, Ex, Ey, Gxy, _nu_xy = _get_shell_inertia(
                model, eid, normal_plane_arr, float(lengthi), shell_lookup=shell_lookup)
            if shell_prop_cache is not None:
                shell_prop_cache[eid] = (thicknessi, thetad, Ex, Ey, Gxy)

        areai = thicknessi * float(lengthi)
        thetas[eid] = (thetad, Ex, Ey, Gxy)
        thickness_list.append(thicknessi)
        length_list.append(float(lengthi))
        area_list.append(areai)
        cg_list.append(centroidi)
        E_list.append((Ex, Ey, Gxy))

    centroid_out = np.array(cg_list, dtype='float64')
    length_out = np.array(length_list, dtype='float64')
    area_out = np.array(area_list, dtype='float64')
    thickness_out = np.array(thickness_list, dtype='float64')
    E_out = np.array(E_list, dtype='float64')
    return centroid_out, length_out, area_out, thickness_out, E_out


def _get_station_data(model: BDF,
                      model_static: BDF,
                      dys: list[float] | np.ndarray,
                      coords: list[CORD2R],
                      normal_plane: np.ndarray,
                      dirname: Path,
                      plane_atol: float=1e-5,
                      include_lines: bool=False,
                      include_solids: bool=False,
                      debug_vectorize: bool=True,
                      debug_v3: bool=False,
                      stop_on_failure: bool=False,
                      face_data=None,
                      torsion_mode: str='auto'):
    """
    Loop over stations, cut the ``bdfv.BDF`` model at each one, and accumulate
    all section properties into span-length arrays.
    """
    log = model.log

    # Initialize thetas dict for all elements in the model
    thetas: dict[int, tuple[float, float, float, float]] = {}
    for card in model.element_cards:
        if card.n > 0:
            for eid in card.element_id:
                thetas[int(eid)] = (0., 0., 0., 0.)

    if face_data is None:
        _log, *face_data = _setup_faces(
            model, include_lines=include_lines, include_solids=include_solids)

    shell_lookup = _ShellLookup(model)
    shell_prop_cache: dict[int, tuple[float, float, float, float, float]] = {}

    plane_bdf_filenames1: list[str] = []
    plane_bdf_filenames2: list[str] = []

    ny = len(dys)
    assert ny > 0, dys
    assert len(dys) == len(coords), (len(dys), len(coords))

    y = np.full(ny, np.nan, dtype='float64')
    dx = np.full(ny, np.nan, dtype='float64')
    dz = np.full(ny, np.nan, dtype='float64')
    length = np.full(ny, np.nan, dtype='float64')
    area = np.full(ny, np.nan, dtype='float64')
    inertia = np.full((ny, 6), np.nan, dtype='float64')
    J = np.full(ny, np.nan, dtype='float64')
    ExI = np.full((ny, 6), np.nan, dtype='float64')
    EyI = np.full((ny, 6), np.nan, dtype='float64')
    GJ = np.full(ny, np.nan, dtype='float64')
    avg_centroid = np.full((ny, 3), np.nan, dtype='float64')
    ExA = np.full(ny, np.nan, dtype='float64')
    EyA = np.full(ny, np.nan, dtype='float64')
    GA = np.full(ny, np.nan, dtype='float64')
    avg_centroid_global = np.full((ny, 3), np.nan, dtype='float64')
    neutral_axis_global = np.full((ny, 3), np.nan, dtype='float64')
    shear_center_global = np.full((ny, 3), np.nan, dtype='float64')
    neutral_axis_offset = np.zeros((ny, 2), dtype='float64')

    ncuts_found = 0
    for icut, dy, coord in zip(count(), dys, coords):
        plane_bdf_filename1 = dirname / f'plane_face1_{icut:d}.bdf'
        plane_bdf_filename2 = dirname / f'plane_face2_{icut:d}.bdf'
        cut_face_filename = dirname / f'cut_face_{icut:d}.csv'
        if os.path.exists(cut_face_filename):
            os.remove(cut_face_filename)

        found_cut, rods = _get_station_datai(
            model, model_static,
            dy, coord, plane_atol=plane_atol,
            debug_vectorize=debug_vectorize,
            debug_v3=debug_v3,
            stop_on_failure=stop_on_failure,
            plane_bdf_filename1=plane_bdf_filename1,
            plane_bdf_filename2=plane_bdf_filename2,
            face_data=face_data, log=log)

        if not found_cut:
            log.debug(f'skipping calculate_area_moi {icut:d} (station={dy:g})')
            continue

        plane_bdf_filenames1.append(plane_bdf_filename1)
        plane_bdf_filenames2.append(plane_bdf_filename2)
        log.info(f'calculate_area_moi {icut:d} (station={dy})')

        bar_data = None
        if include_lines:
            bar_data = _find_bar_beam_crossings(model, coord, log=log)

        (dxi, dzi, lengthi, areai,
         inertiai, Ji,
         ExIi, EyIi, GJi, avg_centroidi,
         ExAi, EyAi, GAi,
         neutral_axisi, shear_centeri) = calculate_area_moi(
            model, rods, normal_plane, thetas,
            moi_filename='',
            bar_data=bar_data,
            shell_prop_cache=shell_prop_cache,
            shell_lookup=shell_lookup,
            torsion_mode=torsion_mode)

        y[icut] = dy
        dx[icut] = dxi
        dz[icut] = dzi
        length[icut] = lengthi
        area[icut] = areai
        inertia[icut, :] = inertiai
        J[icut] = Ji
        ExI[icut, :] = ExIi
        EyI[icut, :] = EyIi
        GJ[icut] = GJi
        avg_centroid[icut, :] = avg_centroidi
        avg_centroid_global[icut, :] = coord.transform_node_to_global(avg_centroidi)
        neutral_axis_global[icut, :] = coord.transform_node_to_global(neutral_axisi)
        neutral_axis_offset[icut, :] = (neutral_axisi[[0, 2]] - avg_centroidi[[0, 2]])
        if np.isfinite(shear_centeri).all():
            shear_center_global[icut, :] = coord.transform_node_to_global(shear_centeri)
        ExA[icut] = ExAi
        EyA[icut] = EyAi
        GA[icut] = GAi
        ncuts_found += 1

    if ncuts_found == 0:
        raise RuntimeError('no cuts found...')

    return (
        thetas, y, dx, dz,
        length, area, inertia, J,
        ExI, EyI, GJ,
        avg_centroid, plane_bdf_filenames1, plane_bdf_filenames2,
        ExA, EyA, GA, avg_centroid_global,
        neutral_axis_global, shear_center_global, neutral_axis_offset,
    )


def _get_station_datai(model: BDF,
                       model_static: BDF,
                       dy: float,
                       coord: CORD2R,
                       plane_atol: float=1e-5,
                       debug_vectorize: bool=True,
                       debug_v3: bool=False,
                       stop_on_failure: bool=False,
                       plane_bdf_filename1: PathLike='',
                       plane_bdf_filename2: PathLike='',
                       face_data=None,
                       log=None):
    """Cut the model at a single station and return ``(found_cut, rods)``."""
    try:
        out = cut_face_model_by_coord(
            model_static, coord,
            None, plane_atol=plane_atol,
            skip_cleanup=True,
            csv_filename='',
            plane_bdf_filename1=plane_bdf_filename1,
            plane_bdf_filename2=plane_bdf_filename2,
            plane_y_offset=dy, face_data=face_data,
            debug_vectorize=debug_vectorize,
            debug_v3=debug_v3,
            stop_on_failure=stop_on_failure,
        )
    except RuntimeError as error:
        if stop_on_failure:
            raise
        if log is not None:
            log.warning(f'no cut at station={dy:g} (coord {coord.cid:d}): {error}')
        return False, []
    found_cut, _geom, _res, rods = out
    return found_cut, rods


def calculate_area_moi(
    model: BDF,
    rods: Rods,
    normal_plane: np.ndarray,
    thetas: dict[int, tuple[float, float, float, float]],
    moi_filename: PathLike='',
    eid_filename: PathLike='eid_file.csv',
    torsion_mode: str='auto',
    use_shear_center: bool=True,
    bar_data=None,
    shell_prop_cache: dict[int, tuple[float, float, float, float, float]] | None=None,
    shell_lookup: Optional[_ShellLookup]=None,
) -> tuple[float, float, float, float,
           np.ndarray, float,
           np.ndarray, np.ndarray, float, np.ndarray,
           float, float, float,
           np.ndarray, np.ndarray]:
    """Integrate section properties at a single cut."""
    assert isinstance(rods, tuple), type(rods)
    assert isinstance(thetas, dict), type(thetas)
    rod_eid_nodes, rod_nids, rod_xyzs = rods
    assert isinstance(rod_eid_nodes, np.ndarray), type(rod_eid_nodes)
    assert isinstance(rod_nids, np.ndarray), type(rod_nids)
    assert isinstance(rod_xyzs, np.ndarray), type(rod_xyzs)

    eids = np.abs(rod_eid_nodes[:, 0])
    n1 = rod_eid_nodes[:, 1]
    n2 = rod_eid_nodes[:, 2]
    inid1 = np.searchsorted(rod_nids, n1)
    inid2 = np.searchsorted(rod_nids, n2)
    xyz1 = rod_xyzs[inid1, :]
    xyz2 = rod_xyzs[inid2, :]
    centroid = (xyz1 + xyz2) / 2.
    length = np.linalg.norm(xyz2 - xyz1, axis=1)

    centroid, length, area, thickness, E = get_element_inertias(
        model, normal_plane, thetas,
        eids, length, centroid,
        shell_prop_cache=shell_prop_cache,
        shell_lookup=shell_lookup,
    )

    nshell = len(area)
    bar_own_I_arr = None
    bar_own_J_arr = None
    if bar_data is not None:
        bar_centroids, bar_areas, bar_own_I, bar_own_J, bar_E = bar_data
        if len(bar_areas) > 0:
            centroid = np.vstack([centroid, bar_centroids])
            area = np.concatenate([area, bar_areas])
            E = np.vstack([E, bar_E])
            bar_own_I_arr = bar_own_I
            bar_own_J_arr = bar_own_J
            model.log.debug(
                f'  {len(bar_areas):d} bar/beam element(s) cross '
                f'this cut (total bar area = {bar_areas.sum():g})')

    inertia = np.zeros((len(area), 6), dtype='float64')
    ex = E[:, 0]
    ey = E[:, 1]
    gxy = E[:, 2]

    total_length = float(length.sum())
    total_area = float(area.sum())
    if total_area == 0.0:
        avg_centroid = centroid.mean(axis=0)
    else:
        avg_centroid = (centroid * area[:, np.newaxis]).sum(axis=0) / total_area

    x = centroid[:, 0] - avg_centroid[0]
    y = centroid[:, 1] - avg_centroid[1]
    z = centroid[:, 2] - avg_centroid[2]

    xmin = x.min()
    xmax = x.max()
    ixmin = int(np.where(x == xmin)[0][0])
    ixmax = int(np.where(x == xmax)[0][0])

    d = centroid[ixmax, :] - centroid[ixmin, :]
    theta = np.arctan2(d[0], d[2])
    thetad = np.degrees(theta)

    nnodes = len(x)
    delta = np.zeros((nnodes, 3))
    delta[:, 1] = thetad

    xyz = np.zeros((nnodes, 3))
    xyz[:, 0] = x
    xyz[:, 1] = z
    rtz = xyz_to_rtz_array(xyz)
    xyz_rot = rtz_to_xyz_array(rtz + delta)
    dxi = float(xyz_rot[:, 0].max() - xyz_rot[:, 0].min())
    dyi = float(xyz_rot[:, 1].max() - xyz_rot[:, 1].min())

    inertia[:, 0] = area * (x * x)
    inertia[:, 1] = area * (y * y)
    inertia[:, 2] = area * (z * z)
    inertia[:, 3] = area * (x * y)
    inertia[:, 4] = area * (y * z)
    inertia[:, 5] = area * (x * z)

    if bar_own_I_arr is not None and len(bar_own_I_arr) > 0:
        inertia[nshell:, 0] += bar_own_I_arr[:, 0]
        inertia[nshell:, 2] += bar_own_I_arr[:, 1]
        inertia[nshell:, 5] += bar_own_I_arr[:, 2]

    J = inertia[:, 0] + inertia[:, 2]
    Isum = inertia.sum(axis=0)
    Jsum = float(J.sum())
    ExIsum = (ex[:, np.newaxis] * inertia).sum(axis=0)
    EyIsum = (ey[:, np.newaxis] * inertia).sum(axis=0)
    GJsum = float((gxy[:nshell] * J[:nshell]).sum())

    ExAsum = float((ex * area).sum())
    EyAsum = float((ey * area).sum())
    GAsum = float((gxy * area).sum())

    _valid_torsion_modes = ('auto', 'closed', 'open', 'polar')
    if torsion_mode not in _valid_torsion_modes:
        raise ValueError(
            f'torsion_mode={torsion_mode!r} not in {_valid_torsion_modes}')

    if torsion_mode != 'polar' and len(xyz1) == len(thickness):
        force = 'open' if torsion_mode == 'open' else 'auto'
        gj_bredt, torsion_method, ncells = bredt_batho_gj(
            xyz1, xyz2, length, thickness, gxy[:nshell],
            log=model.log, force_mode=force)

        if torsion_method == 'none':
            model.log.warning(
                'no usable walls for the torsion calculation; '
                'falling back to GJ = G*(Ix+Iz)')
        elif torsion_method == 'open' and torsion_mode == 'closed':
            model.log.warning(
                'torsion_mode="closed" but no closed cell found in '
                f'this cut; discarding open-section GJ={gj_bredt:g} '
                f'and keeping polar G*Ip={GJsum:g} as fallback.')
        else:
            if torsion_method == 'open':
                model.log.warning(
                    f'no closed cell found in this cut; using open-section GJ={gj_bredt:g}')
            else:
                model.log.debug(
                    f'GJ: {torsion_method} section, {ncells:d} cell(s); '
                    f'Bredt-Batho GJ={gj_bredt:g} vs polar G*Ip={GJsum:g}')
            GJsum = float(gj_bredt)

    xyz_shear_center = np.full(3, np.nan, dtype='float64')
    xyz_neutral_axis = avg_centroid.copy()
    if use_shear_center and len(xyz1) == len(thickness):
        result = shear_center(
            xyz1, xyz2, length, thickness,
            ex[:nshell], gxy[:nshell], log=model.log)
        xyz_neutral_axis[0] = result.xy_neutral_axis[0]
        xyz_neutral_axis[2] = result.xy_neutral_axis[1]
        if result.method == 'none':
            model.log.warning(
                'no shear center for this cut; falling back to neutral axis')
        else:
            xyz_shear_center[:] = xyz_neutral_axis
            xyz_shear_center[0] = result.xy_shear_center[0]
            xyz_shear_center[2] = result.xy_shear_center[1]

    if bar_own_J_arr is not None and len(bar_own_J_arr) > 0:
        GJsum += float((gxy[nshell:] * bar_own_J_arr).sum())

    if moi_filename:
        dirname = os.path.dirname(moi_filename)
        eid_path = os.path.join(dirname, eid_filename)
        _write_moi_file(
            moi_filename, eid_path,
            eids, n1, n2, xyz1, xyz2, length, thickness, area,
            centroid, avg_centroid, inertia, E,
        )

    return (
        dxi, dyi, total_length, total_area,
        Isum, Jsum,
        ExIsum, EyIsum, GJsum, avg_centroid,
        ExAsum, EyAsum, GAsum,
        xyz_neutral_axis, xyz_shear_center,
    )


def _write_moi_file(moi_filename: PathLike,
                    eid_filename: PathLike,
                    eids, n1, n2, xyz1, xyz2,
                    length, thickness, area,
                    centroid, avg_centroid, I, E) -> None:
    """Write diagnostic CONROD BDF and per-element CSV for a cut ring."""
    eidi = 1
    mid = 1
    nid0 = int(max(n1.max(), n2.max())) + 1
    with open(moi_filename, 'w') as bdf_file, open(eid_filename, 'w') as eid_file:
        bdf_file.write('$ pyNastran: punch=True\n')
        bdf_file.write('MAT1,1,3.0e7,,0.3\n')
        grid = ['GRID', nid0, 0, avg_centroid[0], avg_centroid[2], 0.]
        bdf_file.write(print_card_8(grid))
        bdf_file.write(f'CONM2   {1:8d}{nid0:8d}\n')

        fmt = ('%s,' * 7)[:-1] + '\n'
        eid_file.write('# eid(%i),pid(%i),area,thickness,Ixx,Izz,Ixz\n')
        for eid, n1i, n2i, xyz1i, xyz2i, thicknessi, areai, Ii in zip(
                eids, n1, n2, xyz1, xyz2, thickness, area, I):
            actual_eid = int(abs(eid))
            grid1 = ['GRID', int(n1i), None] + xyz1i.tolist()
            grid2 = ['GRID', int(n2i), None] + xyz2i.tolist()
            conrod = ['CONROD', eidi, int(n1i), int(n2i), mid, float(areai), float(Ii[0] + Ii[2]), 0., 0.]
            bdf_file.write(print_card_8(grid1))
            bdf_file.write(print_card_8(grid2))
            bdf_file.write(print_card_8(conrod))
            eidi += 1
            eid_file.write(fmt % (eidi, actual_eid, areai, thicknessi, Ii[0], Ii[2], Ii[5]))


def _bar_own_I_in_cut_frame(i1: float, i2: float, i12: float,
                            ga_global: np.ndarray,
                            gb_global: np.ndarray,
                            v_orient: np.ndarray,
                            plane_i: np.ndarray,
                            plane_k: np.ndarray) -> tuple[float, float, float]:
    """Rotate a bar/beam element's own bending inertias into the cut-plane frame."""
    dxyz = gb_global - ga_global
    L = float(np.linalg.norm(dxyz))
    if L < 1e-12:
        return 0., 0., 0.
    x_e = dxyz / L

    y_e = v_orient - float(v_orient.dot(x_e)) * x_e
    norm_y = float(np.linalg.norm(y_e))
    if norm_y < 1e-8:
        return 0., 0., 0.
    y_e = y_e / norm_y
    z_e = np.cross(x_e, y_e)

    def _components(vec: np.ndarray) -> tuple[float, float]:
        c = float(vec.dot(plane_i))
        s = float(vec.dot(plane_k))
        n = float(np.hypot(c, s))
        if n < 1e-8:
            return 0., 0.
        return c / n, s / n

    cy, sy = _components(y_e)
    cz, sz = _components(z_e)

    ixx = cy * cy * i1 + 2. * cy * cz * i12 + cz * cz * i2
    izz = sy * sy * i1 + 2. * sy * sz * i12 + sz * sz * i2
    ixz = cy * sy * i1 + (cy * sz + sy * cz) * i12 + cz * sz * i2
    return ixx, izz, ixz


def _lookup_bar_prop(model: BDF, pid: int, t: float) -> tuple[float, float, float, float, float, float, float]:
    """Returns ``(A, i1, i2, i12, j, E, G)`` for a bar/beam ``pid`` at fraction ``t``."""
    # PBAR
    if model.pbar.n > 0:
        idx = int(np.searchsorted(model.pbar.property_id, pid))
        if idx < model.pbar.n and model.pbar.property_id[idx] == pid:
            p = model.pbar.slice_card_by_index([idx])
            e_g_nu = p.e_g_nu()[0]
            return (float(p.A[0]), float(p.i1[0]), float(p.i2[0]),
                    float(p.i12[0]), float(p.j[0]),
                    float(e_g_nu[0]), float(e_g_nu[1]))
    # PBARL
    if model.pbarl.n > 0:
        idx = int(np.searchsorted(model.pbarl.property_id, pid))
        if idx < model.pbarl.n and model.pbarl.property_id[idx] == pid:
            p = model.pbarl.slice_card_by_index([idx])
            A = float(p.area()[0])
            inert = p.inertia()[0]  # [I1, I2, I12, J]
            e_g_nu = p.e_g_nu()[0]
            return (A, float(inert[0]), float(inert[1]), float(inert[2]), float(inert[3]),
                    float(e_g_nu[0]), float(e_g_nu[1]))
    # PBEAM
    if model.pbeam.n > 0:
        idx = int(np.searchsorted(model.pbeam.property_id, pid))
        if idx < model.pbeam.n and model.pbeam.property_id[idx] == pid:
            p = model.pbeam.slice_card_by_index([idx])
            i0, i1_st = p.istation[0]
            xxb = p.xxb[i0:i1_st]
            A = float(np.interp(t, xxb, p.A[i0:i1_st]))
            i1 = float(np.interp(t, xxb, p.I1[i0:i1_st]))
            i2 = float(np.interp(t, xxb, p.I2[i0:i1_st]))
            i12 = float(np.interp(t, xxb, p.I12[i0:i1_st]))
            j = float(np.interp(t, xxb, p.J[i0:i1_st]))
            e_g_nu = p.e_g_nu()[0]
            return A, i1, i2, i12, j, float(e_g_nu[0]), float(e_g_nu[1])
    raise KeyError(f'Bar/beam property pid={pid} not found in pbar/pbarl/pbeam')


def _find_bar_beam_crossings(model: BDF,
                             coord: CORD2R,
                             log=None) -> tuple[np.ndarray, np.ndarray,
                                                np.ndarray, np.ndarray, np.ndarray]:
    """
    Vectorized detection of ``CBAR`` / ``CBEAM`` elements straddling ``y_local = 0``
    in ``coord``, returning ``(centroids, areas, own_I, own_J, E_arr)``.
    """
    centroids: list[np.ndarray] = []
    areas: list[float] = []
    own_I: list[tuple[float, float, float]] = []
    own_J: list[float] = []
    E_arr: list[tuple[float, float, float]] = []

    node_ids = model.grid.node_id
    xyz_cid0 = model.grid.xyz_cid0()
    if len(node_ids) > 1 and not np.all(node_ids[:-1] <= node_ids[1:]):
        isort = np.argsort(node_ids)
        node_ids = node_ids[isort]
        xyz_cid0 = xyz_cid0[isort]

    plane_i = coord.i
    plane_k = coord.k

    for card in (model.cbar, model.cbeam):
        if card.n == 0:
            continue
        in1 = np.searchsorted(node_ids, card.nodes[:, 0])
        in2 = np.searchsorted(node_ids, card.nodes[:, 1])
        ga_all = xyz_cid0[in1, :]
        gb_all = xyz_cid0[in2, :]
        ga_loc = coord.transform_node_to_local_array(ga_all)
        gb_loc = coord.transform_node_to_local_array(gb_all)

        ya = ga_loc[:, 1]
        yb = gb_loc[:, 1]
        dy = yb - ya
        mask = (ya * yb <= 0.) & (np.abs(dy) >= 1e-12)
        icross = np.where(mask)[0]
        if len(icross) == 0:
            continue

        for i in icross:
            t = float(-ya[i] / dy[i])
            xyz_cross = ga_loc[i] + t * (gb_loc[i] - ga_loc[i])
            pid = int(card.property_id[i])
            A_val, i1, i2, i12_val, j_val, E_val, G_val = _lookup_bar_prop(model, pid, t)
            if A_val <= 0.:
                continue

            if card.is_g0[i]:
                ig0 = int(np.searchsorted(node_ids, card.g0[i]))
                v_orient = xyz_cid0[ig0] - ga_all[i]
            else:
                v_orient = np.asarray(card.x[i], dtype='float64')

            ixx, izz, ixz = _bar_own_I_in_cut_frame(
                i1, i2, i12_val, ga_all[i], gb_all[i], v_orient, plane_i, plane_k)

            centroids.append(xyz_cross)
            areas.append(A_val)
            own_I.append((ixx, izz, ixz))
            own_J.append(j_val)
            E_arr.append((E_val, E_val, G_val))

    if len(centroids) == 0:
        return (
            np.empty((0, 3), dtype='float64'),
            np.empty(0, dtype='float64'),
            np.empty((0, 3), dtype='float64'),
            np.empty(0, dtype='float64'),
            np.empty((0, 3), dtype='float64'),
        )

    return (
        np.array(centroids, dtype='float64'),
        np.array(areas, dtype='float64'),
        np.array(own_I, dtype='float64'),
        np.array(own_J, dtype='float64'),
        np.array(E_arr, dtype='float64'),
    )


def plot_inertia(log: SimpleLogger,
                 station: np.ndarray, A: np.ndarray,
                 I: np.ndarray, J: np.ndarray,
                 ExI: np.ndarray, EyI: np.ndarray, GJ: np.ndarray,
                 avg_centroid: np.ndarray,
                 linestyle: str='-',
                 dirname: PathLike='',
                 x: str='x',
                 y: str='y',
                 z: str='z',
                 station_word: str='Span',
                 save: bool=True,
                 show: bool=True,
                 ifig: int=1,
                 tag: str='',
                 normalized_inertia_png_filename: PathLike='normalized_inertia_vs_span.png',
                 amoi_span_png_filename: PathLike='amoi_vs_span.png',
                 e_amoi_span_png_filename: PathLike='e_amoi_vs_span.png',
                 centroid_span_png_filename: PathLike='centroid_vs_span.png') -> int:
    """
    Generate matplotlib span-wise plots of section properties.
    ``matplotlib`` is imported lazily inside this function.
    """
    import matplotlib.pyplot as plt

    absI = np.abs(I)
    absExI = np.abs(ExI)

    assert isinstance(ifig, int), ifig
    fig = plt.figure(ifig)
    ax = fig.gca()
    ai_max = np.nanmax(absI[:, :3], axis=0)
    aei_max = np.nanmax(absExI[:, :3], axis=0)
    ai_max[ai_max == 0] = 1.
    aei_max[aei_max == 0] = 1.
    xx = f'{x}{x}'
    zz = f'{z}{z}'
    xz = f'{x}{z}'
    log.info(f'ai_max={ai_max}')
    log.info(f'aei_max={aei_max}')
    ax.plot(station, I[:, 0] / ai_max[0], 'ro-', label=f'{tag}I{xx}')
    ax.plot(station, I[:, 1] / ai_max[1], 'bo-', label=f'{tag}I{zz}')
    ax.plot(station, I[:, 2] / ai_max[2], 'go-', label=f'{tag}I{xz}')

    ax.plot(station, ExI[:, 0] / aei_max[0], 'ro', label=f'{tag}E{x}I{xx}', linestyle='--')
    ax.plot(station, ExI[:, 1] / aei_max[1], 'bo', label=f'{tag}E{x}I{zz}', linestyle='--')
    ax.plot(station, ExI[:, 2] / aei_max[2], 'go', label=f'{tag}E{x}I{xz}', linestyle='--')

    ax.grid(True)
    ax.set_xlabel(f'{station_word}, {y}')
    ax.set_ylabel('Normalized Area MOI, I')
    ax.legend()
    if save:
        png_filename = os.path.join(dirname, normalized_inertia_png_filename)
        log.info(f'saving {png_filename}')
        fig.savefig(png_filename)

    fig = plt.figure(ifig + 2)
    ax = fig.gca()
    ax.plot(station, I[:, 0], 'ro', linestyle=linestyle, label=f'{tag}Ixx')
    ax.plot(station, I[:, 1], 'bo', linestyle=linestyle, label=f'{tag}Iyy')
    ax.plot(station, I[:, 2], 'go', linestyle=linestyle, label=f'{tag}Izz')
    ax.grid(True)
    ax.set_xlabel(f'{station_word}, {y}')
    ax.set_ylabel('Area MOI, I')
    ax.legend()
    if save:
        png_filename = os.path.join(dirname, amoi_span_png_filename)
        log.info(f'saving {png_filename}')
        fig.savefig(png_filename)

    fig = plt.figure(ifig + 3)
    ax = fig.gca()
    ax.plot(station, ExI[:, 0], 'ro', linestyle=linestyle, label=f'{tag}EI{xx}')
    ax.grid(True)
    ax.set_xlabel(f'{station_word}, {y}')
    ax.set_ylabel(f'E{xx}*Area MOI, E{xx}*I')
    ax.legend()
    if save:
        png_filename = os.path.join(dirname, e_amoi_span_png_filename)
        log.info(f'saving {png_filename}')
        fig.savefig(png_filename)

    fig = plt.figure(ifig + 4)
    ax = fig.gca()
    ax.plot(station, avg_centroid[:, 0], 'ro', linestyle=linestyle, label=f'{tag}{x}cg')
    ax.plot(station, avg_centroid[:, 2], 'bo', linestyle=linestyle, label=f'{tag}{z}cg')
    ax.grid(True)
    ax.set_xlabel(f'{station_word}, {y}')
    ax.set_ylabel('Centroid')
    ax.legend()
    if save:
        png_filename = os.path.join(dirname, centroid_span_png_filename)
        log.info(f'saving {png_filename}')
        fig.savefig(png_filename)

    if show:
        plt.show()
    ifig += 4
    return ifig


def plot_compare_inertia(log: SimpleLogger,
                         csv_filenames: list[tuple[Path, str, str]],
                         x: str='x',
                         y: str='y',
                         z: str='z',
                         yrange=None,
                         span_label: str='Span, y (in)',
                         dirname: PathLike='',
                         save: bool=True,
                         ylim_GJ_ratio=None,
                         ylim_EyIzz_ratio=None,
                         show: bool=True) -> int:
    """
    Overlay section-property span plots from multiple CSV files.
    ``matplotlib`` is imported lazily inside this function.
    """
    import matplotlib.pyplot as plt

    dirname_path = Path(dirname)
    xx = f'{x}{x}'
    xy = ''.join(sorted(f'{x}{y}'))
    xz = ''.join(sorted(f'{x}{z}'))
    zz = f'{z}{z}'
    marker = ''

    save0 = save
    save_now = False
    ilast_file = len(csv_filenames) - 1
    data = []
    ifig = 1
    for ifile, (cut_data_span_filename, tag, linestyle) in enumerate(csv_filenames):
        if ifile == ilast_file:
            save_now = save0
        linestyle_marker = {'linestyle': linestyle, 'marker': marker}

        log.info(f'loading {str(cut_data_span_filename)}')
        datai = load_moi_data(cut_data_span_filename)
        data.append(datai)
        station, A, I, J, ExI, EyI, GJ, avg_centroid = datai

        Ixx = I[:, 0]
        Izz = I[:, 2]
        Ixz = I[:, 5]
        Ex = ExI[:, 0] / Ixx
        Ey = EyI[:, 0] / Ixx
        G = GJ / J
        EyA = Ex * A

        ifig = 1
        fig = plt.figure(ifig)
        ax = fig.gca()
        ax.plot(station, A, 'r', label=f'{tag}Area', **linestyle_marker)
        ax.grid(True)
        ax.set_xlabel(span_label)
        ax.set_ylabel('Area, A ($in^2$)')
        ax.legend()
        if save_now:
            fig.savefig(dirname_path / f'Area{y}_vs_span.png')
        ifig += 1

        fig = plt.figure(ifig)
        ax = fig.gca()
        ax.semilogy(station, Ixx, 'C0', label=f'{tag}I{xx}', **linestyle_marker)
        ax.semilogy(station, Izz, 'C2', label=f'{tag}I{zz}', **linestyle_marker)
        ax.semilogy(station, np.abs(Ixz), 'C5', label=f'{tag}I{xz}', **linestyle_marker)
        ax.semilogy(station, J, 'k', label=f'{tag}J', **linestyle_marker)
        ax.grid(True)
        ax.set_xlabel(span_label)
        ax.set_ylabel('Area MOI, I ($in^4$)')
        ax.legend()
        if save_now:
            fig.savefig(dirname_path / f'I{xx}_I{zz}_I{xz}_J_log.png')
        ifig += 1

        fig = plt.figure(ifig)
        ax = fig.gca()
        ax.plot(station, Ixx, 'C0', label=f'{tag}I{xx}', **linestyle_marker)
        ax.plot(station, Izz, 'C2', label=f'{tag}I{zz}', **linestyle_marker)
        ax.plot(station, Ixz, 'C5', label=f'{tag}I{xz}', **linestyle_marker)
        ax.plot(station, J, 'k', label=f'{tag}J', **linestyle_marker)
        ax.grid(True)
        ax.set_xlabel(span_label)
        ax.set_ylabel('Area MOI, I ($in^4$)')
        ax.legend()
        if save_now:
            fig.savefig(dirname_path / f'I{xx}_I{zz}_I{xz}_J.png')
        ifig += 1

        fig = plt.figure(ifig)
        ax = fig.gca()
        ax.plot(station, ExI[:, 2], color='r', label=f'{tag}E{y}*I{zz}', **linestyle_marker)
        ax.grid(True)
        ax.set_xlabel(span_label)
        ax.set_ylabel(f'Stiffness: E{y}*I{zz}')
        ax.legend()
        if save_now:
            fig.savefig(dirname_path / f'stiffness_E{y}I{zz}.png')
        ifig += 1

        fig = plt.figure(ifig)
        ax = fig.gca()
        ax.plot(station, GJ, color='k', label=f'{tag}G{xy}*J{xz}', **linestyle_marker)
        ax.grid(True)
        ax.set_xlabel(span_label)
        ax.set_ylabel(f'Stiffness: G{xy}*J{xz}')
        ax.legend()
        if save_now:
            fig.savefig(dirname_path / f'stiffness_G{xy}J{xz}.png')
        ifig += 1

        fig = plt.figure(ifig)
        ax = fig.gca()
        ax.plot(station, GJ, 'k', label=f'{tag}G{xy}*J{xz}', **linestyle_marker)
        ax.plot(station, ExI[:, 0], 'r', label=f'{tag}E{y}*I{xx}', **linestyle_marker)
        ax.plot(station, EyA, 'b', label=f'{tag}E{y}*A{y}', **linestyle_marker)
        ax.grid(True)
        ax.set_xlabel(span_label)
        ax.set_ylabel(f'Stiffness: G{xy}*J{xz}')
        ax.legend()
        if save_now:
            fig.savefig(dirname_path / f'stiffness_E{x}I{xx}_G{xy}J{xz}.png')
        ifig += 1

        fig = plt.figure(ifig)
        ax = fig.gca()
        ax.plot(station, G, color='k', label=f'G{xy}', **linestyle_marker)
        ax.plot(station, Ex, color='r', label=f'E{y}', **linestyle_marker)
        ax.plot(station, Ey, color='b', label=f'E{x}', **linestyle_marker)
        ax.grid(True)
        ax.set_xlabel(span_label)
        ax.set_ylabel(f'Effective Modulus: E{x}, E{z}, G{xy}')
        ax.legend()
        if save_now:
            fig.savefig(dirname_path / f'stiffness_E{x}_E{z}_G{xy}.png')
        ifig += 1

        fig = plt.figure(ifig)
        ax = fig.gca()
        ax.plot(station, avg_centroid[:, 0], color='r', label=f'{tag}xcg', **linestyle_marker)
        ax.plot(station, avg_centroid[:, 2], color='b', label=f'{tag}zcg', **linestyle_marker)
        ax.grid(True)
        ax.set_xlabel(span_label)
        ax.set_ylabel('Centroid (in)')
        ax.legend()
        if save_now:
            fig.savefig(dirname_path / 'centroid_vs_span.png')
        ifig += 4

    if show:
        plt.show()
    return ifig


__all__ = [
    'cut_and_plot_moi',
    'load_moi_data',
    'plot_inertia',
    'plot_compare_inertia',
    'calculate_area_moi',
    'get_element_inertias',
    '_get_station_data',
    '_get_shell_inertia',
    '_find_bar_beam_crossings',
    '_bar_own_I_in_cut_frame',
    '_write_beam_model',
]
