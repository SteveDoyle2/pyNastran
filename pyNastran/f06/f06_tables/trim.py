from collections import defaultdict
from typing import Optional, Any
import io
import numpy as np
from pyNastran.utils import PathLike
from pyNastran.utils.numpy_utils import integer_types
TrimVariable = tuple[int, str, str, float, str]
ControllerState = dict[str, float]

# AEROS SYMXZ convention (also used for the OP2 header word 12)
aero_symmetry_map = {
    -1: 'ANTISYMMETRIC',
    0: 'ASYMMETRIC',
    1: 'SYMMETRIC',
}
# AEROS SYMXY uses the opposite sign (-1 = symmetric, i.e., ground effect)
aero_symmetry_xy_map = {
    -1: 'SYMMETRIC',
    0: 'ASYMMETRIC',
    1: 'ANTISYMMETRIC',
}


class Statics:
    def __init__(self, title: str, subtitle: str, label: str):
        self.nonlinear_factor = None
        self.is_complex = False
        self.is_real = False

        assert isinstance(title, str), title
        assert isinstance(subtitle, str), subtitle
        assert isinstance(label, str), label
        self.title = title
        self.subtitle = subtitle
        self.label = label

    def print_f06(self) -> str:
        f06_file = io.StringIO()
        header = []
        page_stamp = '%d'
        out = self.write_f06(f06_file, header, page_stamp)
        return f06_file.getvalue()[:-1]


class MonitorLoads:
    def __init__(self, name: np.ndarray,
                 comp: np.ndarray,
                 classi: np.ndarray,
                 label: np.ndarray,
                 cp: np.ndarray,
                 xyz: np.ndarray,
                 coefficient: np.ndarray,
                 cd: np.ndarray):
        self.name = name
        self.comp = comp
        self.group = classi
        self.label = label
        self.cp = cp
        self.xyz = xyz
        self.coefficient = coefficient
        self.cd = cd

    def __repr__(self) -> str:
        msg = f'MonitorLoads; n={len(self.name)}'
        return msg


class AeroPressure(Statics):
    """
    AERODYNAMIC PRESSURES ON THE AERODYNAMIC ELEMENTS

    These are located at the k-set degrees of freedom, so centroid of the aero panel.
    Pressures act in the direction of the aero panel, which may be flipped, so:
     - signed_pressure = pressure * normal
     - force = signed_pressure * area
    """
    def __init__(self, subcase: int,
                 mach: float, q: float,
                 cref: float, bref: float, sref: float,
                 nodes: np.ndarray,
                 elements: np.ndarray,
                 cp: np.ndarray, pressure: np.ndarray,  # labels: np.ndarray,
                 subtitle: str='', title: str='', label: str='',
                 symxy: int=0, symxz: int=0,
                 box_labels: Optional[np.ndarray]=None,
                 configuration: str='AEROSG2D'):
        """
        Parameters
        ----------
        symxy : int; default=0
            AEROS SYMXY (-1=symmetric, 0=asymmetric, 1=antisymmetric)
        symxz : int; default=0
            AEROS SYMXZ (-1=antisymmetric, 0=asymmetric, 1=symmetric)
        box_labels : (nboxes, ) str ndarray; default=None -> 'LS'
            the LABEL column (e.g., 'LS' lifting surface, 'ZS'/'YS' body)
        configuration : str; default='AEROSG2D'
            the aero configuration name from the OAEROP header

        Notes
        -----
        box_labels and configuration are only needed to write OAEROP
        back to an OP2 (``OP2.write_op2``).
        """
        super().__init__(title, subtitle, label)
        self.subcase = subcase
        assert isinstance(self.subcase, integer_types), self.subcase
        self.mach = mach
        self.q = q
        self.cref = cref
        self.bref = bref
        self.sref = sref
        self.symxy = symxy
        self.symxz = symxz

        self.nodes = nodes  # centroidal nodes
        self.elements = elements
        self.pressure = pressure
        self.cp = cp
        if box_labels is None:
            box_labels = np.full(len(nodes), 'LS')
        self.box_labels = np.asarray(box_labels)
        self.configuration = configuration

    @classmethod
    def from_f06(cls, subcase: int,
                 nodes: np.ndarray,
                 elements: np.ndarray,
                 cp_pressure: np.ndarray,
                 # labels: np.ndarray,
                 metadata: dict[str, Any]):
        title = metadata['title']
        subtitle = metadata['subtitle']
        label = metadata['label']
        mach = metadata['mach']
        q = metadata['q']
        cref = metadata['cref']
        bref = metadata['bref']
        sref = metadata['sref']
        apress = AeroPressure(
            subcase,
            mach, q,
            cref, bref, sref,
            nodes, elements,
            cp_pressure[:, 0], cp_pressure[:, 1],  # labels,
            title=title, subtitle=subtitle, label=label,
        )
        return apress

    def get_stats(self, short: bool=False) -> str:
        msg = ''
        msg += f'  aero_pressure[{self.subcase}]:\n'

        # if short:
        msg += f'    nodes:     n={len(self.nodes)}\n'
        msg += f'    pressure:  {str(self.pressure.shape)}\n'
        msg += f'    cp:        {str(self.cp.shape)}\n'
        # else:
        #     for (name, typei, status, units), data in zip(self.name_type_status_units, self.data):
        #         msg += f'   {name:<8} {typei:<8} {status:<8}: {data} {units}\n'
        return msg

    def get_element_pressure(self, nid_to_eid_map: dict[int, list[int]]):
        """
                           AERODYNAMIC PRES.       AERODYNAMIC
        GRID   LABEL          COEFFICIENTS           PRESSURES             ELEMENT
        156     LS            6.035214E-01         9.052821E-01            900014
        """
        element_pressures = defaultdict(list)
        nids = self.nodes
        nnids = len(nids)
        pressure = self.pressure
        assert pressure.shape == (nnids,)
        for nid, cp in zip(nids, self.cp):
            # print(nid, cp, q)
            eids = nid_to_eid_map[nid]
            for eid in eids:
                element_pressures[eid].append(cp)
        return dict(element_pressures)

    def write_f06(self, f06_file, header: list[str], page_stamp: str, page_num: int=1,
                  is_mag_phase: bool=False, is_sort1: bool=True):
        f06_file.write(''.join(header))
        config = 'AEROSG2D'
        xy_sym = aero_symmetry_xy_map[self.symxy]
        xz_sym = aero_symmetry_map[self.symxz]
        msg = (
            '                               A E R O S T A T I C   D A T A   R E C O V E R Y   O U T P U T   T A B L E S\n'
            f'                         CONFIGURATION = {config:8s}     XY-SYMMETRY = {xy_sym:<10}     XZ-SYMMETRY = {xz_sym}\n'
            f'                                           MACH = {self.mach:12.6E}                Q = {self.q:12.6E}\n'
            f'                         CHORD = {self.cref:10.4E}           SPAN = {self.bref:10.4E}            AREA = {self.sref:10.4E}\n'
            '\n'
            '\n'
            '                                            AERODYNAMIC PRESSURES ON THE AERODYNAMIC ELEMENTS\n'
            '\n'
            '                                                             AERODYNAMIC PRES.AERODYNAMIC\n'
            '                                         GRID   LABEL          COEFFICIENTS           PRESSURES             ELEMENT\n')
        for (nid, press, cp) in zip(self.nodes, self.pressure, self.cp):
            msg += f'                                  {nid:10d}     LS           {cp:13.6e}        {press:13.6e}            ??????\n'
        f06_file.write(msg)
        f06_file.write(page_stamp % page_num)
        return page_num + 1

    def __repr__(self) -> str:
        nnids = len(self.nodes)
        msg = (
            'AeroPressure:\n'
            f' - nodes ({nnids}); range=[{self.nodes.min()}, {self.nodes.max()}]\n'
            f' - elements ({len(self.elements)}); range=[{self.elements.min()}, {self.elements.max()}]\n'
            f' - cp {self.cp.shape}\n'
            f' - pressure {self.cp.shape}'
        )
        return msg


class AeroForce(Statics):
    def __init__(self, subcase: int,
                 mach: float, q: float,
                 cref: float, bref: float, sref: float,
                 nodes: np.ndarray,
                 force: np.ndarray,
                 force_label: np.ndarray,
                 title: str='', subtitle: str='', label='',
                 symxy: int=0, symxz: int=0,
                 configuration: str='AEROSG2D'):
        """
        Parameters
        ----------
        force : (nboxes, 6) float ndarray
            the k-set force/moment at each box (T1, T2, T3, R1, R2, R3)
        force_label : (nboxes, ) str ndarray
            the LABEL column (e.g., 'LS')
        symxy / symxz : int; default=0
            AEROS SYMXY / SYMXZ (see ``AeroPressure``)
        configuration : str; default='AEROSG2D'
            the aero configuration name; only used to write OAEROF
        """
        super().__init__(title, subtitle, label)
        self.subcase = subcase
        assert isinstance(self.subcase, integer_types), self.subcase
        self.mach = mach
        self.q = q
        self.cref = cref
        self.bref = bref
        self.sref = sref
        self.symxy = symxy
        self.symxz = symxz

        self.nodes = nodes  # centroidal nodes
        self.force = force
        self.force_label = force_label
        self.configuration = configuration

    @classmethod
    def from_f06(cls, subcase: int,
                 nodes: np.ndarray,
                 force: np.ndarray,
                 force_label: np.ndarray,
                 metadata: dict[str, Any]):
        title = metadata['title']
        subtitle = metadata['subtitle']
        label = metadata['label']
        mach = metadata['mach']
        q = metadata['q']
        cref = metadata['cref']
        bref = metadata['bref']
        sref = metadata['sref']
        aforce = AeroForce(
            subcase,
            mach, q,
            cref, bref, sref,
            nodes, force, force_label,
            title=title, subtitle=subtitle, label=label)
        return aforce

    def get_stats(self, short: bool=False) -> str:
        msg = ''
        msg += f'  aero_force[{self.subcase}]:\n'

        # if short:
        msg += f'    nodes:        n={len(self.nodes)}\n'
        msg += f'    force:        {str(self.force.shape)}\n'
        msg += f'    force_label:  {str(self.force_label.shape)}\n'
        # else:
        #     for (name, typei, status, units), data in zip(self.name_type_status_units, self.data):
        #         msg += f'   {name:<8} {typei:<8} {status:<8}: {data} {units}\n'
        return msg

    @property
    def PK(self) -> tuple[np.ndarray, np.ndarray]:
        """only handles CAERO1s"""
        dof3 = self.force[:, 2]
        dof5 = self.force[:, 4]
        PK = np.column_stack((dof3, dof5))
        PK_NORM = np.linalg.norm(PK)
        return PK.ravel(), PK_NORM

    @property
    def total_force(self) -> np.ndarray:
        force = self.force[:, :3]
        total_force = force.sum(axis=0)
        return total_force

    def write_f06(self, f06_file, header: list[str], page_stamp: str, page_num: int=1,
                  is_mag_phase: bool=False, is_sort1: bool=True):
        f06_file.write(''.join(header))
        config = 'AEROSG2D'
        xy_sym = aero_symmetry_xy_map[self.symxy]
        xz_sym = aero_symmetry_map[self.symxz]
        msg = (
            '                               A E R O S T A T I C   D A T A   R E C O V E R Y   O U T P U T   T A B L E S\n'
            '\n'
            f'                         CONFIGURATION = {config}     XY-SYMMETRY = {xy_sym:<10}     XZ-SYMMETRY = {xz_sym}\n'
            f'                                          MACH = {self.mach:12.6E}                Q = {self.q:12.6E}\n'
            f'                         CHORD = {self.cref:10.4E}           SPAN = {self.bref:10.4E}            AREA = {self.sref:10.4E}\n'
            '\n'
            '\n'
            '                                             AERODYNAMIC FORCES ON THE AERODYNAMIC ELEMENTS\n'
            '\n'
            '    GROUP  GRID ID  LABEL        T1                T2                T3                R1                R2                R3\n'
            #'        1   900015   LS     0.000000E+00      0.000000E+00      1.032646E+03      0.000000E+00      1.000156E+04      0.000000E+00\n'
        )
        for (nid, force, label) in zip(self.nodes, self.force, self.force_label):
            # print(nid, force, label)
            fx, fy, fz, mx, my, mz = force
            msg += f'        1 {nid:>8d}   LS    {fx:13.6e}     {fy:13.6e}     {fz:13.6e}'\
                   f'     {mx:13.6e}     {my:13.6e}     {mz:13.6e}\n'
        f06_file.write(msg)
        f06_file.write(page_stamp % page_num)
        return page_num + 1

    def __repr__(self) -> str:
        nnids = len(self.nodes)
        msg = (
            'AeroForce:\n'
            f' - nodes ({nnids})\n'
            f' - force ({nnids}, 6)'
        )
        return msg


class TrimResults:
    def __init__(self):
        self.metadata = {}

        # aero_pressure[subcase] = AeroPressure(...)
        self.aero_pressure: dict[int, AeroPressure] = {}

        # aero_force[subcase] = AeroForce(...)
        self.aero_force: dict[int, AeroForce] = {}
        self.structural_monitor_loads: dict[int, MonitorLoads] = {}

        # controller_state = {'ALPHA': 2.0}
        self.controller_state: dict[int, ControllerState] = {}

        # trim_variables[name] = [idi, Type, trim_status, ux, ux_unit]
        self.trim_variables: dict[int, TrimVariables] = {}

        # hinge_moment_derivatives[(subcase, cs_name)] = HingeMomentDerivatives(...)
        self.hinge_moment_derivatives: dict[tuple[int, str], HingeMomentDerivatives] = {}

    def __repr__(self) -> str:
        msg = (
            'TrimResults:'
        )
        if len(self.aero_force):
            keys = [str(case) for case in self.aero_force]
            msg += '\n  aero_force keys:\n - ' + '\n   - '.join(keys)
        else:
            msg += '\n  len(aero_force) = 0'

        if len(self.aero_pressure):
            keys = [str(case) for case in self.aero_pressure]
            msg += '\n  aero_pressure keys:\n - ' + '\n   - '.join(keys)
        else:
            msg += '\n  len(aero_pressure) = 0'
        return msg


class TrimVariables(Statics):
    """

                                   A E R O S T A T I C   D A T A   R E C O V E R Y   O U T P U T   T A B L E S
                             CONFIGURATION = AEROSG2D     XY-SYMMETRY = ASYMMETRIC     XZ-SYMMETRY = SYMMETRIC
                                               MACH = 7.890000E-01                Q = 1.500000E+00
                             CHORD = 1.3110E+02           SPAN = 2.5564E+03            AREA = 7.3400E+05

              TRIM ALGORITHM USED: LINEAR TRIM SOLUTION WITHOUT REDUNDANT CONTROL SURFACES.


                                                          AEROELASTIC TRIM VARIABLES

                                      ID     LABEL                 TYPE        TRIM STATUS      VALUE OF UX

                                             INTERCEPT          RIGID BODY           FIXED      1.000000E+00
                                     500     ANGLEA             RIGID BODY            FREE      1.047265E-01  RADIANS
                                     501     PITCH              RIGID BODY           FIXED      0.000000E+00  NONDIMEN. RATE
                                     502     URDD3              RIGID BODY           FIXED      2.500000E+00  LOAD FACTOR
                                     503     URDD5              RIGID BODY           FIXED      0.000000E+00  LOAD FACTOR
                                  110000     TFLAP         CONTROL SURFACE            FREE     -4.541439E-01  RADIANS


                                               CONTROL SURFACE POSITION AND HINGE MOMENT RESULTS

                                ACTIVE LIMITS ARE FLAGGED WITH AN (A),  VIOLATED LIMITS ARE FLAGGED WITH A (V).

                                                    POSITION                                         HINGE MOMENT
              CONTROL SURFACE      LOWER LIMIT       VALUE         UPPER LIMIT        LOWER LIMIT       VALUE         UPPER LIMIT
                  TFLAP          -1.570796E+00   -4.541439E-01    1.570796E+00            N/A        1.672770E+06         N/A
    1    N2A STATIC AEROELASTIC AND FLUTTER MODEL                                 MARCH  10, 2025  SIMCENTER NASTRAN  8/25/23   PAGE    24

    """
    def __init__(self, mach: float, q: float,
                 cref: float, bref: float, sref: float,
                 names: list[str],
                 trim_type: list[str],
                 trim_status: list[str],
                 units: list[str],
                 data: np.ndarray,
                 ids: Optional[np.ndarray]=None,
                 subcase: int=1, title: str='', subtitle: str='', label: str='',
                 symxy: int=0, symxz: int=0,
                 configuration: str='AEROSG2D',
                 trim_type_int: Optional[np.ndarray]=None,
                 trim_status_int: Optional[np.ndarray]=None):
        """
        Parameters
        ----------
        symxy / symxz : int; default=0
            AEROS SYMXY / SYMXZ (see ``AeroPressure``)
        configuration : str; default='AEROSG2D'
            the aero configuration name; only used to write OAEROTV
        trim_type_int / trim_status_int : (nnames, ) int ndarray; default=None
            the raw OAEROTV codes behind trim_type / trim_status; only used
            to write OAEROTV (None -> derived from the strings)

        Notes
        -----
        The string maps are lossy (status 1 and 2 are both 'Free'; INTERCPT is
        type 1, 'Rigid body'), which is why the raw codes are kept.
        """
        super().__init__(title, subtitle, label)
        self.mach = mach
        self.q = q
        self.cref = cref
        self.bref = bref
        self.sref = sref
        self.subcase = subcase
        self.symxy = symxy
        self.symxz = symxz
        assert isinstance(self.subcase, integer_types), self.subcase
        self.names = names
        self.trim_type = trim_type
        self.trim_status = trim_status
        self.units = units

        if ids is None:
            nnames = len(names)
            ids = np.full(nnames, -1, dtype='int32')
        self.ids = ids
        self.data = data
        self.configuration = configuration
        self.trim_type_int = trim_type_int
        self.trim_status_int = trim_status_int

    @classmethod
    def from_f06(cls, trim_variables: dict[str, TrimVariable],
                 metadata: dict[str, Any], isubcase: int):
        nvars = len(trim_variables)
        ids = np.full(nvars, -1, dtype='int32')
        values = np.zeros(nvars, dtype='float64')
        i = 0
        name = []
        trim_type = []
        trim_status = []
        trim_unit = []
        for namei, (idi, trim_typei, trim_statusi, uxi, ux_uniti) in trim_variables.items():
            ids[i] = idi
            name.append(namei)
            trim_type.append(trim_typei)
            trim_status.append(trim_statusi)
            trim_unit.append(ux_uniti)
            values[i] = uxi
            i += 1

        # 'mach': mach, 'q': q,
        # 'cref': cref, 'bref': bref, 'sref': sref,
        mach = metadata['mach']
        q = metadata['q']
        cref = metadata['cref']
        bref = metadata['bref']
        sref = metadata['sref']
        title = metadata.get('title', '')
        subtitle = metadata.get('subtitle', '')
        label = metadata.get('label', '')
        out = TrimVariables(
            mach, q, cref, bref, sref,
            name, trim_type, trim_status, trim_unit, values,
            ids=ids,
            subcase=isubcase, title=title, subtitle=subtitle, label=label)
        return out

    def __eq__(self, other) -> bool:
        return True

    def get_stats(self, short: bool=False) -> str:
        msg = ''
        msg += f'  variables[{self.subcase}]:\n'
        # self.data = data

        if short:
            nnames = len(self.names)
            #msg += f'    name_type_status_units: {self.name_type_status_units.tolist()}; n={nnames}\n'
            #msg += f'    data.shape = {str(self.data.shape)}\n'
            msg += (
                f'    names: {self.names.tolist()}; n={nnames}\n'
                f'    trim_type: {self.trim_type}\n'
                f'    status: {self.status}\n'
                f'    units: {self.units.tolist()}\n'
                f'    data.shape = {str(self.data.shape)}\n'
            )
        else:
            for name, typei, status, units, data in zip(
                    self.names, self.trim_type, self.trim_status, self.units, self.data):
                msg += f'   {name:<8} {typei:<8} {status:<8}: {data} {units}\n'
        return msg

    def write_f06(self, f06_file, header: list[str], page_stamp: str, page_num: int=1,
                  is_mag_phase: bool=False, is_sort1: bool=True):
        f06_file.write(''.join(header))

        config = 'AEROSG2D'
        xy_sym = aero_symmetry_xy_map[self.symxy]
        xz_sym = aero_symmetry_map[self.symxz]
        msg = (
            ''
            '                               A E R O S T A T I C   D A T A   R E C O V E R Y   O U T P U T   T A B L E S\n'
            f'                         CONFIGURATION = {config}     XY-SYMMETRY = {xy_sym:<10s}     XZ-SYMMETRY = {xz_sym}\n'
            f'                                           MACH = {self.mach:13.6E}                Q = {self.q:13.6E}\n'
            f'                         CHORD = {self.cref:7.4E}           SPAN = {self.bref:7.4E}            AREA = {self.sref:7.4E}\n'
            '\n'
            '          TRIM ALGORITHM USED: LINEAR TRIM SOLUTION WITHOUT REDUNDANT CONTROL SURFACES.                                           \n'
            '\n'
            '\n'
            '                                                      AEROELASTIC TRIM VARIABLES'
            '\n'
            '                                  ID     LABEL                 TYPE        TRIM STATUS      VALUE OF UX\n'
            '\n'
            # '                                         INTERCEPT          RIGID BODY           FIXED      1.000000E+00\n'
            # '                                 500     ANGLEA             RIGID BODY            FREE      1.047265E-01  RADIANS         \n'
            # '                                 501     PITCH              RIGID BODY           FIXED      0.000000E+00  NONDIMEN. RATE  \n'
            # '                                 502     URDD3              RIGID BODY           FIXED      2.500000E+00  LOAD FACTOR     \n'
            # '                                 503     URDD5              RIGID BODY           FIXED      0.000000E+00  LOAD FACTOR     \n'
            # '                              110000     TFLAP         CONTROL SURFACE            FREE     -4.541439E-01  RADIANS         \n'
            # '\n'
            # '\n'
            # '                                           CONTROL SURFACE POSITION AND HINGE MOMENT RESULTS\n'
            # '\n'
            # '                            ACTIVE LIMITS ARE FLAGGED WITH AN (A),  VIOLATED LIMITS ARE FLAGGED WITH A (V).\n'
            # '\n'
            # '                                                POSITION                                         HINGE MOMENT\n'
            # '          CONTROL SURFACE      LOWER LIMIT       VALUE         UPPER LIMIT        LOWER LIMIT       VALUE         UPPER LIMIT\n'
            # '              TFLAP          -1.570796E+00   -4.541439E-01    1.570796E+00            N/A        1.672770E+06         N/A     \n'
        )
        # for (name, typei, status) in self.name_type_status:
        for idi, name, typei, status, units, data in zip(
                self.ids, self.names, self.trim_type, self.trim_status, self.units, self.data):
            value = data
            extra = ''

            if 'RADIANS' in units:
                #extra = f'  {np.degrees(value):13.6E}  DEGREES'
                extra = f'  {np.degrees(value):13.6f}  DEGREES'
            elif units == 'NONDIMEN. RATE':
                #extra = f'  {np.degrees(value):13.6E}  DEGREES/SEC'
                extra = f'  {np.degrees(value):13.6f}  DEGREES/SEC'

            id_str = '' if idi == -1 else str(idi)
            msg += f'                            {id_str:>8}     {name.upper():<10}    {typei.upper():>16}      {status.upper():>10}     {value:13.6E}  {units.upper():<14s}{extra}\n'

        f06_file.write(msg)
        f06_file.write(page_stamp % page_num)
        return page_num + 1


class TrimDerivatives(Statics):
    def __init__(self, mach: float, q: float,
                 cref: float, bref: float, sref: float,
                 names: np.ndarray, derivatives: np.ndarray,
                 subcase: int=1, title: str='', subtitle: str='', label: str='',
                 symxy: int=0, configuration: str='AEROSG2D'):
        """
        Parameters
        ----------
        cref, bref, sref : int/float
            NX writes these to the OP2 truncated to integers
            (e.g., REFC=131.1 -> 131)
        derivatives : (nnames, 6, 6) float ndarray
            [name, coefficient (Cx..Cmz), (rigid unsplined, rigid splined,
            elastic restrained/unrestrained, inertial restrained/unrestrained)]
        symxy : int; default=0
            AEROS SYMXY (-1=symmetric); OAEROSCD has no SYMXZ word
        configuration : str; default='AEROSG2D'
            the aero configuration name; only used to write OAEROSCD
        """
        super().__init__(title, subtitle, label)

        self.mach = mach
        self.q = q
        self.cref = cref
        self.bref = bref
        self.sref = sref
        self.subcase = subcase
        assert isinstance(self.subcase, integer_types), self.subcase

        self.names = names
        self.data = derivatives
        self.symxy = symxy
        self.configuration = configuration

    def __eq__(self, other) -> bool:
        return True

    def rigid_unsplined(self) -> np.ndarray:
        """return the rigid derivative matrix to determine controllability"""
        nnames = len(self.names)
        # should this be transposed?
        rigid_unsplined = self.data[:, 0].reshape(nnames, 6)
        return rigid_unsplined

    def to_excel(self, csv_filename: PathLike) -> None:
        rigid_unsplined = self.rigid_unsplined().tolist()
        with open(csv_filename, 'w') as csv_file:
            assert len(self.names) == len(rigid_unsplined)
            for name, ru in zip(self.names, rigid_unsplined):
                list_ru = [str(rui) for rui in ru]
                line = ','.join(list_ru)
                csv_file.write(line + '\n')

    def get_stats(self, short: bool=False) -> str:
        msg = ''
        msg += f'  derivatives[{self.subcase}]:\n'
        coeffs = ['Cx', 'Cy', 'Cz', 'Cmx', 'Cmy', 'Cmz']
        headers = ['rigid_unsplined', 'rigid_splined', 'elastic_restrained', 'elastic_unrestrained',
                   'inertial_restrained', 'inertial_unrestrained']

        if short:
            nnames = len(self.names)
            msg += f'    names   = {self.names.tolist()}; n={nnames}\n'
            msg += f'    headers = {headers}\n'
            msg += f'    coeffs  = {coeffs}\n'
            msg += f'    data.shape = ({nnames}, 6, 6)\n'
        else:
            for name, derivs in zip(self.names, self.data):
                msg += f'    {name}:\n'
                for coeff, line in zip(coeffs, derivs):
                    msg += f'     {coeff}: {line}\n'
        return msg

    def write_f06(self, f06_file, header: list[str], page_stamp: str, page_num: int=1,
                  is_mag_phase: bool=False, is_sort1: bool=True):
        f06_file.write(''.join(header))
        config = 'AEROSG2D'
        xz_sym = 'ASYMMETRIC'
        msg = (
            '    N O N - D I M E N S I O N A L   S T A B I L I T Y   A N D   C O N T R O L   D E R I V A T I V E   C O E F F I C I E N T S\n'
            f'                         CONFIGURATION = {config:8}     XY-SYMMETRY = ASYMMETRIC     XZ-SYMMETRY = {xz_sym}\n'
            f'                                         MACH = {self.mach:10.4E}                    Q = {self.q:10.4E}\n'
            f'                         CHORD = {self.cref:10.4E}           SPAN = {self.bref:10.4E}            AREA = {self.sref:10.4E}\n'
            '\n'
            '    CONTROLLER STATE: INTERCEPT ONLY, ALL CONTROLLERS ARE ZERO\n\n'
            '    TRIM VARIABLE   COEFFICIENT              RIGID                         ELASTIC                          INERTIAL                  ELASTIC/RIGID\n'
            '                                   UNSPLINED        SPLINED       RESTRAINED      UNRESTRAINED     RESTRAINED      UNRESTRAINED    UNSPLINED  SPLINED\n'
            '\n')

        coeffs = ['CX', 'CY', 'CZ', 'CMX', 'CMY', 'CMZ']
        for name, derivs in zip(self.names, self.data):
            # msg += f'    {name}:\n'
            name_str = name
            for coeff, line in zip(coeffs, derivs):
                # msg += f'     {coeff}: {line}\n'
                rigid_unsplined, rigid_splined, elastic_restrained, elastic_unrestrained, inertial_restrained, inertial_unrestrained = line
                try:
                    e2r_unsplined = elastic_restrained / rigid_unsplined
                except FloatingPointError:
                    e2r_unsplined = np.nan
                try:
                    e2r_splined = elastic_restrained / rigid_splined
                except FloatingPointError:
                    e2r_splined = np.nan
                msg += (
                    f'    {name_str:<14}   {coeff:9s}   '
                    f'{rigid_unsplined:>13.6E}  {rigid_splined:>13.6E}  '
                    f'{elastic_restrained:>13.6E}  {elastic_unrestrained:>13.6E}  '
                    f'{inertial_restrained:>13.6E}  {inertial_unrestrained:>13.6e}  '
                    f'{e2r_unsplined:>13.6E}  {e2r_splined:>13.6E}  \n')
                name_str = ''
            msg += '\n'
        f06_file.write(msg)
        f06_file.write(page_stamp % page_num)
        return page_num + 1

    def __repr__(self):
        return f'TrimDerivatives(subcase={self.subcase}, title, subtitle)'


class HingeMomentDerivatives(Statics):
    # 1 LABEL(2) CHAR4 Trim variable name
    # 3 RIGID       RS Rigid hinge moment derivative
    # 4 ELSTRES     RS Elastic    restrained hinge moment derivative
    # 5 ELSTURSTN   RS Elastic  unrestrained hinge moment derivative
    # 6 INRLRES     RS Inertial   restrained hinge moment derivative
    # 7 INRLURSTN   RS Inertial unrestrained hinge moment derivative
    def __init__(self, mach: float, q: float,
                 cref: float, bref: float, sref: float,
                 cs_name: str, names: np.ndarray, derivatives: np.ndarray,
                 subcase: int=1, title: str='', subtitle: str='', label: str='',
                 symxy: int=0, aeros_chord: int=0,
                 configuration: str='AEROSG2D'):
        """
        Parameters
        ----------
        cref / sref : int/float
            from the OP2: OAEROHMD words 15/16, which NX 2412 sets to
            1 if 1 <= AESURF CREFC (CREFS) < 2, else 0 (not the values; e.g.,
            CREFC=12.7 -> 0); the f06 prints the real CREFC/CREFS.
            bref is unused
        derivatives : (nnames, 5) float ndarray
            rigid, elastic restrained/unrestrained,
            inertial restrained/unrestrained
        symxy : int; default=0
            AEROS SYMXY (-1=symmetric); OAEROHMD has no SYMXZ word
        aeros_chord : int; default=0
            AEROS REFC truncated to an integer (OAEROHMD header word 12)
        configuration : str; default='AEROSG2D'
            the aero configuration name; only used to write OAEROHMD
        """
        super().__init__(title, subtitle, label)

        self.mach = mach
        self.q = q
        self.cref = cref
        self.bref = bref
        self.sref = sref
        self.subcase = subcase
        assert isinstance(self.subcase, integer_types), self.subcase

        assert 'INTERCPT' not in names, names
        self.cs_name = cs_name
        self.names = names
        self.data = derivatives
        self.symxy = symxy
        self.aeros_chord = aeros_chord
        self.configuration = configuration

    def __eq__(self, other) -> bool:
        return True

    def get_stats(self, short: bool=False) -> str:
        msg = ''
        msg += f'  derivatives[{self.subcase}]:\n'
        headers = ['rigid', 'elastic_restrained', 'elastic_unrestrained',
                   'inertial_restrained', 'inertial_unrestrained']

        # if short:
        nnames = len(self.names)
        msg += f'    cs_name = {self.cs_name}\n'
        msg += f'    names   = {self.names.tolist()}; n={nnames}\n'
        msg += f'    headers = {headers}\n'
        msg += f'    data.shape = ({nnames}, 6, 6)\n'
        # else:
        # for name, derivs in zip(self.names, self.data):
        #     msg += f'    {name}:\n'
        #     for coeff, line in zip(coeffs, derivs):
        #         msg += f'     {coeff}: {line}\n'
        return msg

    def write_f06(self, f06_file, header: list[str],
                  page_stamp: str, page_num: int=1,
                  is_mag_phase: bool=False, is_sort1: bool=True):

        config = 'AEROSG2D'
        xz_sym = 'SYMMETRIC'
        msg = (
            '          N O N - D I M E N S I O N A L    H I N G E    M O M E N T    D E R I V A T I V E   C O E F F I C I E N T S\n'
            '\n'
            '\n'
            '\n'
            f'                         CONFIGURATION = {config:8}     XY-SYMMETRY = ASYMMETRIC     XZ-SYMMETRY = {xz_sym}\n'
            f'                                         MACH = {self.mach:10.4E}                    Q = {self.q:10.4E}\n'
            '\n'
            f'          CONTROL SURFACE = {self.cs_name:<8}     REFERENCE CHORD LENGTH = {self.cref:13.6E}     REFERENCE AREA = {self.sref:13.6E}\n'
            '\n'
            '              TRIM VARIABLE               RIGID                             ELASTIC                            INERTIAL\n'
            '                                                                 RESTRAINED      UNRESTRAINED         RESTRAINED      UNRESTRAINED\n'
            # '              AT REFERENCE        -1.755193E-08                -1.012858E-08   -3.274050E-08         0.000000E+00    0.000000E+00\n'
            # '              ANGLEA              -1.182591E+06                 1.878529E+05   -3.780457E+06         0.000000E+00    0.000000E+00\n'
            # '              PITCH               -5.310635E+07                -1.626132E+07   -9.906901E+07         0.000000E+00    0.000000E+00\n'
            # '              URDD3               -8.998529E-09                -7.873939E+04   -1.591768E-08         0.000000E+00    0.000000E+00\n'
            # '              URDD5               -6.830205E-10                 8.565215E+07   -1.381070E-09         0.000000E+00    0.000000E+00\n'
            # '              TFLAP               -5.072132E+06                -2.845695E+06   -3.332897E+06         0.000000E+00    0.000000E+00\n'
        )

        f06_file.write(''.join(header))

        # for name, derivs in zip(self.names, self.data):
        #     name_str = name
        #     for coeff, line in zip(coeffs, derivs):
        for name, line in zip(self.names, self.data):
            # 3 RIGID       RS Rigid hinge moment derivative
            # 4 ELSTRES     RS Elastic    restrained hinge moment derivative
            # 5 ELSTURSTN   RS Elastic  unrestrained hinge moment derivative
            # 6 INRLRES     RS Inertial   restrained hinge moment derivative
            # 7 INRLURSTN   RS Inertial unrestrained hinge moment derivative
            (rigid,
             elastic_restrained, elastic_unrestrained,
             inertial_restrained, inertial_unrestrained) = line
            try:
                e2r_restrained = elastic_restrained / rigid
            except FloatingPointError:
                e2r_restrained = np.nan
            try:
                e2r_unrestrained = elastic_unrestrained / rigid
            except FloatingPointError:
                e2r_unrestrained = np.nan

            msg += (
                 f'              {name:<12}        {rigid:>13.6E}                '
                 f'{elastic_restrained :>13.6E}   {elastic_unrestrained :>13.6E}        '
                 f'{inertial_restrained:>13.6E}   {inertial_unrestrained:>13.6E}  '
                 f'{e2r_restrained:>13.6E}  {e2r_unrestrained:>13.6E}  \n')
        f06_file.write(msg)
        f06_file.write(page_stamp % page_num)
        return page_num + 1

    def __repr__(self):
        return f'HingeMomentDerivatives(subcase={self.subcase}, title, subtitle)'


class ControlSurfacePositionHingeMoment(Statics):
    def __init__(self, mach: float, q: float,
                 chord: float, span: float, sref: float,
                 names: np.ndarray,
                 trim_values: np.ndarray,
                 hinge_moments: np.ndarray,
                 subcase: int=1, title: str='', subtitle: str='', label: str='',
                 symxy: int=0, symxz: int=0,
                 configuration: str='AEROSG2D'):
        """
        Parameters
        ----------
        trim_values : (nnames, ) float ndarray
            the control surface position
        hinge_moments : (nnames, 5) float ndarray
            position lower/upper limit, hinge moment, hinge moment lower/upper
        symxy / symxz : int; default=0
            AEROS SYMXY / SYMXZ (see ``AeroPressure``)
        configuration : str; default='AEROSG2D'
            the aero configuration name; only used to write OAERCSHM
        """
        super().__init__(title, subtitle, label)

        self.mach = mach
        self.q = q
        self.chord = chord
        self.span = span
        self.sref = sref
        self.subcase = subcase
        assert isinstance(self.subcase, integer_types), self.subcase

        self.names = names
        self.trim_values = trim_values
        self.data = hinge_moments
        self.symxy = symxy
        self.symxz = symxz
        self.configuration = configuration

    def __eq__(self, other) -> bool:
        return True

    def get_stats(self, short: bool=False) -> str:
        msg = ''
        msg += f'  control_surface_position_hinge_moment[{self.subcase:d}]:\n'
        coeffs = ['Cx', 'Cy', 'Cz', 'Cmx', 'Cmy', 'Cmz']
        nnames = len(self.names)

        if short or 1:
            nnames = len(self.names)
            msg += f'    names       = {self.names.tolist()}; n={nnames:d}\n'
            msg += f'    trim_values = {self.trim_values.tolist()}\n'
        else:
            for name, derivs in zip(self.names, self.data):
                msg += f'    {name}:\n'
                for coeff, line in zip(coeffs, derivs):
                    msg += f'     {coeff}: {line}\n'
        return msg

    def write_f06(self, f06_file, header: list[str], page_stamp: str, page_num: int=1,
                  is_mag_phase: bool=False, is_sort1: bool=True):
        f06_file.write(''.join(header))
        msg = (
            '                                           CONTROL SURFACE POSITION AND HINGE MOMENT RESULTS\n\n'
            '                            ACTIVE LIMITS ARE FLAGGED WITH AN (A),  VIOLATED LIMITS ARE FLAGGED WITH A (V).\n'
            '\n'
            '                                                POSITION                                         HINGE MOMENT\n'
            '          CONTROL SURFACE      LOWER LIMIT       VALUE         UPPER LIMIT        LOWER LIMIT       VALUE         UPPER LIMIT\n'
        )
        assert len(self.names), self.names
        assert len(self.trim_values), self.trim_values
        assert len(self.data), self.data
        for name, trim_value, values in zip(self.names, self.trim_values, self.data):
            # values = [-1.571e+00  1.571e+00  1.673e+06 - 1.000e+10  1.000e+10]
            (position_lower, position_upper, hinge_moment,
             hinge_moment_lower, hinge_moment_upper) = values
            hinge_moment_lower = f'{hinge_moment_lower:>13.6E}' if not np.allclose(hinge_moment_lower, -1e10) else '    N/A    '
            hinge_moment_upper = f'{hinge_moment_upper:>13.6E}' if not np.allclose(hinge_moment_upper, 1e10) else '    N/A    '
            msg += (
                f'              {name:<14} '
                f'{position_lower:>13.6E}   {trim_value:>13.6E}   {position_upper:>13.6E}        '
                f'{hinge_moment_lower}   {hinge_moment:>13.6E}     {hinge_moment_upper}\n')
        f06_file.write(msg)
        f06_file.write(page_stamp % page_num)
        return page_num + 1

    def __repr__(self) -> str:
        out = f'ControlSurfacePositionHingeMoment(subcase={self.subcase!r}, '\
              f'title={self.title!r}, subtitle={self.subtitle!r})'
        return out
