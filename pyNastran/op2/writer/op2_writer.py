#pylint: disable=W0201,C0301,C0111
from __future__ import annotations
import datetime
import inspect
import socket
from collections import defaultdict
from struct import pack, Struct
from typing import BinaryIO, TextIO, Optional, Any, TYPE_CHECKING
from cpylog import get_logger, SimpleLogger

#import pyNastran
from pyNastran.op2.op2_interface.op2_f06_common import OP2_F06_Common
from pyNastran.op2.op2_interface.nx_tables import NX_VERSIONS
from pyNastran.op2.op2_interface.write_utils import (
    TrashWriter, _write_markers, pack_markers, pack_record, struct_size)
#from pyNastran.op2.errors import FatalError
from .case_writer import write_casecc
from .geom1_writer import write_geom1
from .geom2_writer import write_geom2
from .geom3_writer import write_geom3
from .geom4_writer import write_geom4
from .ept_writer import write_ept
from .mpt_writer import write_mpt
from .edt_writer import write_edt
from .edom_writer import write_edom
from .dynamic_writer import write_dynamic
from .dit_writer import write_dit
from .contact_writer import write_contact
from .trim_writer import write_trim_tables
from .flutter_writer import write_ovg
from .trmb_writer import write_trmbu, write_trmbd
#from .dynamic_writer import write_dynamic
from .h5_writer import get_h5_elemental_nodal, write_h5_results
from pyNastran.utils import PathLike, PurePath
from pyNastran.utils.numpy_utils import integer_types, float_types

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.op2.op2 import OP2


def apply_default_keys(op2_flags: dict[str, dict[str, bool]],
                       op2_flags_default: dict[str, dict[str, bool]]) -> None:
    assert op2_flags is not None, op2_flags
    assert op2_flags_default is not None, op2_flags_default
    for key, defaults in op2_flags_default.items():
        if key not in op2_flags:
            op2_flags[key] = defaults
            continue
        for keyi, default in defaults.items():
            if keyi not in op2_flags[key]:
                op2_flags[key][keyi] = default
    return op2_flags


class OP2Writer(OP2_F06_Common):
    def __init__(self, log=None, debug: bool=False):
        self.log = get_logger(log, debug)
        OP2_F06_Common.__init__(self)
        self.card_count = {}

    def write_h5(self, h5_filename: PathLike,
                 include_geometry: bool=True,
                 op2_flags: dict[str, dict[str, bool]]=None,
                 sol: int=101,
                 version: str='msc20200') -> None:
        from tables import File
        elemental_dicts, nodal_dicts, se_dicts, key_to_id_map = get_h5_elemental_nodal(self)

        hostname = socket.gethostname()

        # might change this to the run date vs. the conversion date
        local_now = datetime.datetime.now().astimezone()
        offset_hours = local_now.utcoffset().total_seconds() / 3600
        local_time = local_now.strftime("%a %b %d %H:%M:%S %Y") + ' (UTC%+d)' % offset_hours  # (UTC-8)

        #print(utc_now.strftime("%a %b %d %H:%M:%S %Y (UTC-8)"))
        with File(h5_filename, 'w') as h5file:
            nastran_group = h5file.create_group('/', 'NASTRAN')
            h5file.set_node_attr(nastran_group, "ARCH", 'win64i8')
            h5file.set_node_attr(nastran_group, "HOSTNAME", hostname)
            h5file.set_node_attr(nastran_group, "IFPSTAR", 'YES')  # yes=strict parser
            h5file.set_node_attr(nastran_group, "INPUT", 'A1') # TODO: what is this???
            h5file.set_node_attr(nastran_group, "SOL", str(sol))
            h5file.set_node_attr(nastran_group, "TIME", local_time)  # Tue Dec 29 13:07:22 2020 (UTC-8)
            h5file.set_node_attr(nastran_group, "VERSION", version)
            if include_geometry:
                # print(self)
                if hasattr(self, 'writer'):
                    self.writer.write_h5(h5file, nastran_group)
                else:
                    self.log.warning('skipping include_geometry')
            write_h5_results(self, h5file, nastran_group, key_to_id_map,
                             elemental_dicts, nodal_dicts, se_dicts, root='/')

    def write_op2(self, op2_out_filename: PathLike,
                  post: int=-1,
                  endian: bytes=b'<',
                  op2_flags: Optional[dict[str, dict[str, bool]]]=None,
                  includes: Optional[list[str]]=None,
                  skips: Optional[list[str]]=None,
                  nastran_format: Optional[str]=None,
                  nastran_revision: Optional[str]=None,
                  size: int=4) -> int:
        """
        Writes an OP2 file based on the data we have stored in the object

        Parameters
        ----------
        op2_out_filename : str
            the name of the F06 file to write
        post : int; default=-1
            the PARAM,POST flag
        endian : bytes; default=b'<'
            little endian is strongly recommended
        includes : list[str]; default=None
            skips=None -> all included
            list of results to include; exclusive with skips; default for both includes
        skips : list[str]; default=None
            list of results to skip; exclusive with includes
        nastran_format : str; default=None -> 'msc'
            supported formats: ['msc', 'nx', 'optistruct']
        nastran_revision : str; default=None -> self._nastran_revision or 'XXXXXXXX'
            FEMAP won't read in specific results if your OP2 version is too old.
            Lagely this is automatic, but it might be needed.
        size : int; default=4
            4: 32-bit OP2
            8: 64-bit NX OP2 (PARAM,OP2FMT,64 layout: 8-byte ints/floats,
               interlaced strings; float64 data isn't downcast). Geometry,
               PARAMs and results are written. Results whose write_op2 has
               no ``size`` argument raise NotImplementedError before the
               file is opened (use skips).
               TODO: MSC 64-bit (strings aren't interlaced), big endian,
               post=-2
        #is_mag_phase : bool; default=False
            #should complex data be written using Magnitude/Phase
            #instead of Real/Imaginary (default=False; Real/Imag)
            #Real objects don't use this parameter.

        """
        if nastran_format is None:
            nastran_format = self._nastran_format
        if nastran_revision is not None:
            self._nastran_revision = nastran_revision
        if op2_flags is None:
            op2_flags = {}
        assert nastran_format in {'msc', 'nx', 'optistruct'}, nastran_format
        skips = _set_skips(self, includes, skips)

        op2_flags_default = {
            'MAT10': {'include_alpha': False,},
            'RBAR': {'include_tref': False,},
        }
        op2_flags = apply_default_keys(op2_flags, op2_flags_default)

        if size == 8:
            # raise before the file is opened
            _check_size8(self, skips, endian)
        else:
            assert size == 4, size

        #print('writing %s' % op2_outname)

        if isinstance(op2_out_filename, (str, PurePath)):
            op2_file = open(op2_out_filename, 'wb')
            if 0:  # pragma: no cover
                import os
                op2_outname = os.path.splitext(op2_out_filename)[0]
                print(f'op2_outname = {op2_outname}')
                fop2_ascii = open(op2_outname + '.txt', 'w')
            else:
                fop2_ascii = TrashWriter()
            #print('op2 out = %r' % op2_outname)
            close = True
        else:
            assert hasattr(op2_out_filename, 'write'), f'op2_out_filename = {op2_out_filename}'
            op2_file = op2_out_filename
            op2_outname = getattr(op2_out_filename, 'name', 'op2_out')
            fop2_ascii = TrashWriter()
            close = False
            #print('op2_outname =', op2_outname)

        assert op2_flags is not None, op2_flags
        try:
            total_case_count, table_names = _write_op2(
                op2_file, fop2_ascii, self,
                skips, op2_flags,
                post=post, endian=endian,
                nastran_format=nastran_format,
                nastran_revision=self._nastran_revision,
                size=size,
            )
        except Exception:  # NotImplementedError
            if close:
                op2_file.close()
                fop2_ascii.close()
            raise
        matrices = getattr(self, 'matrices', {})
        if matrices:
            # TODO: write op2.matrices via OP2StreamWriter.write_matrix
            self.log.warning(f'matrices are not written: {sorted(matrices)}')
        if total_case_count == 0:
            # a geometry/PARAM-only OP2 (e.g., a matrix-only or EXTSEOUT OP2)
            # nodes: non-vectorized model, grid: vectorized model
            nnodes = len(getattr(self, 'nodes', {})) or len(getattr(self, 'grid', []))
            assert len(getattr(self, 'params', {})) or nnodes, (
                table_names, total_case_count)
        else:
            assert len(table_names) > 0, table_names
        # print(f'table_names = {table_names}')
        return total_case_count

    def open_op2_writer(
        self,
        op2_out_filename: PathLike | BinaryIO,
        post: int=-1,
        endian: bytes=b'<',
        nastran_format: Optional[str]=None,
        nastran_revision: Optional[str]=None,
        date: Optional[tuple[int, int, int]]=None,
        size: int=4,
        delete_on_error: bool=False,
    ) -> Any:
        """
        Opens an ``OP2StreamWriter`` configured from this model's metadata.

        Parameters
        ----------
        op2_out_filename : PathLike | BinaryIO
            the OP2 file path or open binary file handle to write to
        post : int; default=-1
            the PARAM,POST flag (-1 or -2)
        endian : bytes; default=b'<'
            little endian is strongly recommended
        nastran_format : str; default=None -> self._nastran_format
            supported formats: ['msc', 'nx', 'optistruct']
        nastran_revision : str; default=None -> self._nastran_revision
            NX version string in the header ('' -> '8.5')
        date : (month, day, year); default=None -> self.date
            date written to the header and table headers
        size : int; default=4
            4: 32-bit OP2; 8: 64-bit NX OP2
        delete_on_error : bool; default=False
            if True and an exception exits the ``with`` block, remove the
            incomplete output file

        Returns
        -------
        stream : OP2StreamWriter
            an open streaming OP2 writer (use as a context manager)

        """
        from pyNastran.op2.writer.op2_stream_writer import OP2StreamWriter
        if nastran_format is None:
            nastran_format = self._nastran_format
        if nastran_revision is None:
            nastran_revision = getattr(self, '_nastran_revision', '')
        if date is None:
            date = getattr(self, 'date', None)
        return OP2StreamWriter(
            op2_out_filename,
            nastran_format=nastran_format,
            nastran_revision=nastran_revision,
            date=date,
            post=post,
            endian=endian,
            size=size,
            delete_on_error=delete_on_error,
            log=self.log,
        )


#: op2_results that aren't written
#: vg_vf_response: written by write_ovg
#: TODO: cddata (CDDATA Campbell diagram) has no writer
SKIP_RESULTS = {'gpdt', 'bgpdt', 'eqexin', 'psds', 'monitor1', 'monitor3', 'cstm',
                'vg_vf_response', 'cddata', 'trmbu', 'trmbd'}
GEOM_TABLES = {'GEOM1', 'GEOM2', 'GEOM3', 'GEOM4', 'EPT', 'MPT', 'DYNAMIC',
               'EDT', 'EDOM', 'DIT'}


def _check_size8(model: OP2Writer, skips: set[str], endian: bytes) -> None:
    """checks the 64-bit (size=8) writing limitations"""
    if endian != b'<':
        raise NotImplementedError('64-bit OP2 writing only supports little endian')
    if not model.is_nx:
        # MSC 64-bit strings aren't interlaced (see reshape_bytes_block)
        raise NotImplementedError('64-bit OP2 writing only supports NX')

    # results without a size argument in write_op2 are 32-bit only
    unsupported = set()
    for table_type in model.get_table_types():
        if table_type in SKIP_RESULTS or table_type in skips or table_type.startswith(('responses.', 'trim.')):
            continue
        res_dict = model.get_result(table_type)
        if not isinstance(res_dict, dict):
            continue
        for res in res_dict.values():
            if not hasattr(res, 'write_op2') or 'size' not in inspect.signature(res.write_op2).parameters:
                unsupported.add(f'{table_type} ({res.__class__.__name__})')
    if unsupported:
        raise NotImplementedError(
            f'64-bit OP2 writing is not supported for {sorted(unsupported)}; use skips')


def _set_skips(model: OP2Writer,
               includes: Optional[list[str]],
               skips: Optional[list[str]]):
    """
    Helper method for ``write_op2``

    Parameters
    ----------
    includes : list[str]; default=None
        list of results to include; exclusive with skips
        default for both includes/skips=None -> all included
    skips : list[str]; default=None
        list of results to skip; exclusive with includes

    """
    if skips is not None and includes is not None:
        raise RuntimeError('Neither skips nor includes is None')
    elif skips is None and includes is None:
        skips = set()
    elif skips is not None:
        skips = set(skips)
    elif includes is not None:
        includes = set(includes)

        all_tables = {
            'GEOM1', 'GEOM2', 'GEOM3', 'GEOM4', 'EPT', 'MPT', 'EDT', 'EDOM', 'DIT', 'DYNAMIC',
            'params', 'grid_point_weight',
            'aero_pressure', 'aero_force', 'trim_variables',
            'control_surface_position_hinge_moment', 'trim_derivatives',
            'hinge_moment_derivatives',
            'eigenvalues', 'eigenvalues_fluid',

            'displacements', 'mpc_forces', 'spc_forces', 'load_vectors',
            'cbeam_force', 'cbeam_stress',
            'grid_point_forces',
        }
        bad_tables = includes - all_tables
        if bad_tables:
            model.log.error(f'The following tables are not part of "all_tables"\n{bad_tables}')
        skips = all_tables - includes
        #model.log.warning("includes is poorly supported!")
    else:
        print(f'skips={skips}')
        print(f'includes={includes}')
        raise RuntimeError('Can this happen?')

    #if skips is None and includes is None:
        #skips = set([])
    #if skips is None:
        #skips = set([])
    #else:
        #skips = set(skips)
    skips.add('params')
    return skips


def _write_op2(op2_file, fop2_ascii, obj: OP2,
               skips: set[str],
               op2_flags: dict[str, dict[str, bool]],
               post: int=-1, endian: bytes=b'<',
               nastran_format: str='nx',
               nastran_revision: str='',
               size: int=4) -> tuple[int, list[str]]:
    """actually writes the op2"""
    date = obj.date
    #op2_ascii.write('writing [3, 7, 0] header\n')

    struct_3i = Struct(endian + b'3i')
    write_op2_header(obj, op2_file, fop2_ascii, struct_3i,
                     nastran_revision=nastran_revision,
                     post=post, endian=endian, size=size)
    #if 'CASECC' not in skips:
        #write_casecc(op2_file, fop2_ascii, obj, endian=endian, nastran_format=nastran_format)
    obj.log.debug(f'nastran_format={nastran_format}')

    # <class 'pyNastran.op2.op2.OP2'>
    obj_type = str(type(obj))

    if hasattr(obj, 'params'):
        write_params(op2_file, fop2_ascii, obj, obj.params,
                     endian=endian, size=size)
    dti_units = getattr(obj, 'dti', {}).get('UNITS')
    if dti_units is not None and 'UNITS' not in skips:
        write_units(op2_file, fop2_ascii, obj, dti_units,
                    endian=endian, size=size)

    if not obj_type.endswith("OP2'>"):
        if hasattr(obj, 'grid'):
            # vectorized model (bdfv/op2v)
            from pyNastran.op2v.geom_writer.geom1_writer import write_geomv
            write_geomv(skips, op2_file, fop2_ascii, obj, op2_flags=op2_flags,
                        endian=endian, nastran_format=nastran_format, size=size)
        else:
            write_geom(skips, op2_file, fop2_ascii,
                       op2_flags, obj,
                       endian=endian, nastran_format=nastran_format, size=size)

    if 'grid_point_weight' not in skips:
        for key, weight in obj.grid_point_weight.items():
            weight.write_op2(op2_file, fop2_ascii, date, endian=endian, size=size)

    #is_mag_phase = False
    # we write all the other tables
    # nastran puts the tables in order of the Case Control deck,
    # but we're lazy so we just hardcode the order

    # NX writes the SOL 144 aero tables after OGPWG and before OUGV1
    naero = 0
    aero_table_names = []
    if hasattr(obj, 'op2_results'):
        naero, aero_table_names = write_trim_tables(
            op2_file, fop2_ascii, obj.op2_results.trim, skips, endian=endian, size=size)

    # SOL 145 flutter (OVG)
    nflutter = 0
    if hasattr(obj, 'op2_results') and 'vg_vf_response' not in skips:
        nflutter = write_ovg(op2_file, fop2_ascii, obj.op2_results.vg_vf_response, size=size)
        if nflutter:
            aero_table_names = aero_table_names + ['OVG']

    # NX SOL 401/402 material-to-basic axis-angle transforms (TRMBU, TRMBD)
    ntrmb = 0
    if hasattr(obj, 'op2_results'):
        if 'trmbu' not in skips and obj.op2_results.trmbu:
            n_u = write_trmbu(op2_file, fop2_ascii, obj.op2_results.trmbu, size=size)
            if n_u:
                ntrmb += n_u
                aero_table_names = aero_table_names + ['TRMBU']
        if 'trmbd' not in skips and obj.op2_results.trmbd:
            n_d = write_trmbd(op2_file, fop2_ascii, obj.op2_results.trmbd, size=size)
            if n_d:
                ntrmb += n_d
                aero_table_names = aero_table_names + ['TRMBD']

    case_count, table_names = _write_result_tables(
        obj, op2_file, fop2_ascii, struct_3i, endian, skips, size=size)
    case_count += naero + nflutter + ntrmb
    table_names = aero_table_names + table_names
    return case_count, table_names

def write_geom(skips: set[str],
               op2_file, fop2_ascii,
               op2_flags: dict[str, dict[str, bool]],
               obj: OP2, endian: bytes=b'<', nastran_format: str='nx',
               size: int=4) -> None:
    """
    writes the geometry tables; size=8 writes 64-bit tables

    Notes
    -----
    OptiStruct geometry is written in the MSC layout.
    TODO: verify the OptiStruct layouts for the dual-format records
          (e.g., SPC, RBAR, PBUSH); the readers accept both MSC and NX
    """
    if nastran_format == 'optistruct':
        nastran_format = 'msc'
    kwargs = {'endian': endian, 'nastran_format': nastran_format, 'size': size}
    if 'GEOM1' not in skips:  # nodes
        write_geom1(op2_file, fop2_ascii, obj, **kwargs)
    if 'GEOM2' not in skips:  # elements
        write_geom2(op2_file, fop2_ascii, obj, **kwargs)
    if 'GEOM3' not in skips:  # constraints
        write_geom3(op2_file, fop2_ascii, obj, **kwargs)
    if 'GEOM4' not in skips:  # loads
        write_geom4(op2_file, fop2_ascii, obj, op2_flags, **kwargs)
    if 'EPT' not in skips:    # properties
        write_ept(op2_file, fop2_ascii, obj, **kwargs)
    if 'MPT' not in skips:    # materials
        write_mpt(op2_file, fop2_ascii, obj, op2_flags, **kwargs)
    if 'DYNAMIC' not in skips:    # dynamics
        write_dynamic(op2_file, fop2_ascii, obj, **kwargs)

    if 'EDT' not in skips:  # aero
        write_edt(op2_file, fop2_ascii, obj, **kwargs)
    if 'EDOM' not in skips:  # optimization
        write_edom(op2_file, fop2_ascii, obj, **kwargs)
    if 'DIT' not in skips:  # tables
        write_dit(op2_file, fop2_ascii, obj, **kwargs)
    if 'CONTACT' not in skips:  # BSURFS, AMLREG
        write_contact(op2_file, fop2_ascii, obj, **kwargs)

PRETABLES = ['LAMA', 'LAMAS', 'LAMAF', 'BLAMA', 'CLAMA']
TABLE_ORDER = [
    'OUGV1', 'OUGV2', 'BOUGV1',
    'OUGF1', 'OUGF2', 'OUG1F', 'BOUGF1',
    'TOUGV1', 'TOUGV2', 'OTEMP1', 'OUG1S',

    'OAG1', 'OVG1', 'OUG1', 'OUGV1PAT',

    # eigenvectors, basic eigenvectors, basic fluid eigenvectors
    'OPHIG', 'BOPHIG', 'BOPHIGF', 'BOPHIGS',
    # eigenvectors in SOL 401 - NX
    'OUXY1', 'OUXY2', 'OPHSA',

    # spc/mpc forces
    'OQG1', 'OQG2',
    'OQGV1',
    'OQP1',
    'OQMG1', 'OQMG2',
    # contact/glue forces
    'OQGCF1', 'OQGCF2', 'OQGGF1', 'OQGGF2',
    'OBC1',
    # load vectors
    'OPG1', 'OPG2', 'BOPG1', 'OPGV1', 'OPNL1', 'OPNL2',

    # ---------------
    # random displacement-style tables
    'OUGATO1', 'OUGCRM1', 'OUGNO1', 'OUGPSD1', 'OUGRMS1',  # disp/vel/acc/eigenvector
    'OUGATO2', 'OUGCRM2', 'OUGNO2', 'OUGPSD2', 'OUGRMS2',
    'OUGPK1',  # NX peak (stored in rms.*)

    'OVGATO1', 'OVGCRM1', 'OVGNO1', 'OVGPSD1', 'OVGRMS1',  # velocity
    'OVGATO2', 'OVGCRM2', 'OVGNO2', 'OVGPSD2', 'OVGRMS2',

    'OAGATO1', 'OAGCRM1', 'OAGNO1', 'OAGPSD1', 'OAGRMS1',  # acceleration
    'OAGATO2', 'OAGCRM2', 'OAGNO2', 'OAGPSD2', 'OAGRMS2',

    'OQGATO1', 'OQGCRM1', 'OQGNO1', 'OQGPSD1', 'OQGRMS1',  # spc/mpc forces
    'OQGATO2', 'OQGCRM2', 'OQGNO2', 'OQGPSD2', 'OQGRMS2',

    'OQMATO1', 'OQMCRM1', 'OQMNO1', 'OQMPSD1', 'OQMRMS1',  # mpc forces
    'OQMATO2', 'OQMCRM2', 'OQMNO2', 'OQMPSD2', 'OQMRMS2',

    'OPGATO1', 'OPGCRM1', 'OPGNO1', 'OPGPSD1', 'OPGRMS1',  # load vector
    'OPGATO2', 'OPGCRM2', 'OPGNO2', 'OPGPSD2', 'OPGRMS2',

    'OPRATO1', 'OPRCRM1', 'OPRNO1', 'OPRPSD1', 'OPRRMS1',  # pressure
    'OPRATO2', 'OPRCRM2', 'OPRNO2', 'OPRPSD2', 'OPRRMS2',

    # NX acoustic (pyNastran.op2.tables.acoustic)
    'OACVELO1', 'OACVELO2', 'OACINT1', 'OACINT2',
    'OACPWR2', 'OACPWRI2', 'OACPWRT2', 'OACTRLS2', 'OAPPSD2',
    'OERP', 'OERPEL1', 'OERPEL2',
    'OUGPC1', 'OUGPC2', 'OUGGC1', 'OUGGC2', 'OUGRC1', 'OUGRC2', 'OUGMC1',

    'RADCONS', 'RADEATC', 'RADEFFM',

    # ---------------
    # force/heat flux
    'HOEF1',
    'OEF1', 'OEF1X', 'OEF2',
    'OEF1XMC',
    'OEFATO1', 'OEFCRM1', 'OEFNO1', 'OEFPSD1', 'OEFRMS1',
    'OEFATO2', 'OEFCRM2', 'OEFNO2', 'OEFPSD2', 'OEFRMS2',
    'OEFPK1',  # NX peak (stored in rms.*)

    # ---------------
    # stress
    'OESNLXD', 'OESNLXR', 'OESNL1X',
    'OES1', 'OES1X', 'OES1X1', 'OES1C', 'OESVM1', 'OESVM1C',
    'OES1XMC',
    'OES1A',
    'OES2', 'OES2C', 'OESVM2', 'OESVM2C',
    'OESCP',
    'OESNL1',

    'OCRPG', 'OCRUG',
    'OESATO1', 'OESCRM1', 'OESNO1', 'OESPSD1', 'OESRMS1', 'OESXNO1', 'OESXRMS1',
    'OESATO2', 'OESCRM2', 'OESNO2', 'OESPSD2', 'OESRMS2',

    # ---------------
    # strain
    'OSTR1', 'OSTR1X', 'OSTR1C', 'OSTRVM1', 'OSTRVM1C',
    'OSTR1EL', 'OSTR1ELC',
    'OSTR1TH', 'OSTR1THC',
    'OSTR1PL', 'OSTR1PLC',
    'OSTR1CR', 'OSTR1CRC',
    'OSTR2', 'OSTR2C',
    'OESTRCP',

    'OSTRATO1', 'OSTRCRM1', 'OSTRNO1', 'OSTRPSD1', 'OSTRRMS1', 'OSTRXNO1', 'OSTRXRMS1',
    'OSTRATO2', 'OSTRCRM2', 'OSTRNO2', 'OSTRPSD2', 'OSTRRMS2',
    'OSTRVM2', 'OSTRVM2C',
    'OSTR1XMC',
    # ---------------
    # shock response spectra
    'OUPV1',  # displacment
    'DOEF1',  # force
    'DOES1',  # stress

    # ---------------
    'OGPFB1',
    'ONRGY', 'ONRGY1', 'ONRGY2', 'OEKE1',
    'OGS1', 'OGSTR1',
    'OEFIT', 'OESRT',
    'OSPDS1', 'OSPDSI1',
    'OSLIDE1', 'OSLIDEG1',
    'OBOLT1',
    'RAFCONS', 'RAFEATC',
    'RAGCONS', 'RAGEATC',
    'RANCONS', 'RANEATC',
]


def _write_result_tables(obj: OP2, op2_file, fop2_ascii,
                         struct_3i,
                         endian, skips: set[str], size: int=4) -> tuple[int, list[str]]:
    """writes the op2 result tables"""
    table_names_found = []
    date = obj.date
    log = obj.log
    table_order = TABLE_ORDER

    sort_subcases = True
    subcases_set = set([])
    res_categories2 = defaultdict(list)
    for table_type in obj.get_table_types():
        if table_type in SKIP_RESULTS or table_type in skips or table_type.startswith(('responses.', 'trim.')):  # trim: write_trim_tables
            continue

        res_dict = obj.get_result(table_type)
        if not isinstance(res_dict, dict):
            raise TypeError(table_type)

        for subcase_key, res in res_dict.items():
            #print(subcase_key)
            #print(res)
            subcase_id = _fix_subcase_id(subcase_key, res)
            if hasattr(res, 'table_name_str') and res.table_name_str not in {'LAMA'}: # params
                #print(table_type)
                subcases_set.add(subcase_id)
                # a SORT2 table that was stored as SORT1 is written as SORT2
                # (e.g., OUGV2); see ComplexTableArray.op2_table_name
                table_name = getattr(res, 'op2_table_name', res.table_name_str)
                if sort_subcases:
                    res_categories2[(subcase_id, table_name)].append(res)
                else:  # pragma: no cover
                    res_categories2[table_name].append(res)
            else:
                # grid_point
                #print(table_type, unused_key)
                #print(res)
                class_name = res.__class__.__name__
                log.debug(class_name)
                if class_name not in ['GridPointWeight', 'PARAM',
                                     'RealEigenvalues', 'ComplexEigenvalues']:
                    log.warning(class_name)
            del subcase_id

    if not sort_subcases:
        for table_name, results in sorted(res_categories2.items()):
            assert table_name in table_order, table_name
    else:
        # tables that aren't in table_order aren't written
        unwritten = sorted({table_name for (unused_subcase, table_name) in res_categories2
                            if table_name not in table_order})
        if unwritten:
            log.warning(f'result tables not in the OP2 writer table order are not written: {unwritten}')

    total_case_count = 0
    pretables = PRETABLES
    eigenvalues_list = ['eigenvalues', 'eigenvalues_fluid']
    # The eigenvalue tables (LAMA) have no subcase id when read from an op2
    # (isubcase is unset/None), so they're attached to the first subcase,
    # which puts them ahead of the eigenvectors like Nastran does.
    int_subcases = [subcase for subcase in subcases_set
                    if isinstance(subcase, integer_types)]
    default_subcase_id = min(int_subcases) if int_subcases else 1
    if sort_subcases:
        for key in eigenvalues_list:
            if key in skips:
                continue
            slot_dict = getattr(obj, key)  # obj.eigenvalues
            for unused_title, eigenvalue in slot_dict.items():
                subcase_id = getattr(eigenvalue, 'isubcase', None)
                if subcase_id is None:
                    subcase_id = default_subcase_id
                subcases_set.add(subcase_id)
                table_name = _table_name_str(eigenvalue.table_name)
                res_categories2[(subcase_id, table_name)].append(eigenvalue)
    else:  # pragma: no cover
        for key in eigenvalues_list:
            if key in skips:
                continue
            slot_dict = getattr(obj, key)  # obj.eigenvalues
            for unused_title, eigenvalue in slot_dict.items():
                table_name = _table_name_str(eigenvalue.table_name)
                res_categories2[table_name].append(eigenvalue)
    subcases_list = list(subcases_set)
        # if 'eigenvalues_structure' not in skips:
        #     for unused_title, eigenvalue in obj.eigenvalues_structure.items():
        #         res_categories2[eigenvalue.table_name].append(eigenvalue)
    # res_categories2 is a dictionary:
    #  - key: table_name
    #  - value:  displacment/stress/etc.

    skip_tables = [
        #'OGPFB1',
        #'OESVM1', 'OESVM1C',
        #'OSTRVM1',
        #'OEF1X',
        #'OPG1',
        #'OQG1',
        #'OUGV1',
    ]

    footer = [4, 0, 4]
    footer_bytes = struct_3i.pack(*footer) if size == 4 else pack_markers([0], size)

    struct_9i = Struct(endian + b'9i')
    # print(res_categories2)
    if sort_subcases:
        for subcase in subcases_list:
            for table_name in pretables + table_order:
                subcase_table_name = (subcase, table_name)
                if subcase_table_name not in res_categories2:
                    # no LAMA table in a static run
                    continue
                if table_name in skip_tables:
                    log.warning(f'skipping table={table_name}')
                    continue
                results = res_categories2[subcase_table_name]
                case_count = _write_results_for_table(
                    op2_file, fop2_ascii,
                    table_name, results,
                    table_names_found, endian, log,
                    struct_9i, date, size=size)
                #print(f'op2_writer close? case_count={case_count} table_name={table_name}')
                if case_count:
                    #print(f'closing table_name={table_name}')
                    # print(result.table_name, itable)
                    # print('res_category_name=%s case_count=%s'  % (res_category_name, case_count))
                    # close off the result - [4, 0, 4]
                    op2_file.write(footer_bytes)
                    fop2_ascii.write('close_a = %s\n' % footer)
                    fop2_ascii.write('---------------\n')
                    total_case_count += case_count

    else:  # pragma: no cover
        for table_name in pretables + table_order:
            if table_name not in res_categories2:
                # no LAMA table in a static run
                continue
            if table_name in skip_tables:
                log.warning(f'skipping table={table_name}')
                continue
            results = res_categories2[table_name]
            case_count = _write_results_for_table(
                op2_file, fop2_ascii,
                table_name, results,
                table_names_found, endian, log,
                struct_9i, date, size=size)
            # print(f'op2_writer close? case_count={case_count} table_name={table_name}')
            if case_count:
                # print(f'closing table_name={table_name}')
                # print(result.table_name, itable)
                # print('res_category_name=%s case_count=%s'  % (res_category_name, case_count))
                # close off the result - [4, 0, 4]
                op2_file.write(footer_bytes)
                fop2_ascii.write('close_a = %s\n' % footer)
                fop2_ascii.write('---------------\n')
                total_case_count += case_count

    #if total_case_count == 0:
        #raise FatalError('total_case_count = 0')

    # close off the op2 - [4, 0, 4]
    op2_file.write(footer_bytes)
    fop2_ascii.write('close_b = %s\n' % footer)
    op2_file.close()
    fop2_ascii.close()
    return total_case_count, table_names_found


def _write_results_for_table(op2_file: BinaryIO, fop2_ascii: TextIO,
                             table_name: str, results: list,
                             table_names_found: list[str],
                             endian: bytes, log: SimpleLogger,
                             struct_9i,
                             date: tuple[int, int, int],
                             size: int=4) -> int:
    # print(f'op2_writer: nresults = {len(results)}')
    itable = -1
    case_count = 0
    for result in results:
        # print('  ', result.class_name)
        element_name = ''
        new_result = True
        if hasattr(result, 'element_name'):
            element_name = ' - ' + result.element_name
            #print(element_name)

        #print(result.class_name)
        if hasattr(result, 'write_op2'):
            if result.table_name not in table_names_found:
                table_names_found.append(result.table_name)

            fop2_ascii.write('-' * 60 + '\n')
            #if hasattr(result, 'is_bilinear') and result.is_bilinear():
                #obj.log.warning("  *op2 - %s (%s) not written" % (
                    #result.__class__.__name__, result.element_name))
                #continue
            isubcase = ''
            if hasattr(result, 'isubcase'):  # no for eigenvalues
                isubcase = result.isubcase
                #print(f' {result.__class__.__name__} - isubcase={isubcase}')

            try:
                #print(' %-6s - %s - isubcase=%s%s; itable=%s %s' % (
                    #table_name, result.__class__.__name__,
                    #isubcase, element_name, itable, new_result))
                # size is only passed for 64-bit, so 32-bit-only writers still work
                size_kwargs = {} if size == 4 else {'size': size}
                itable = result.write_op2(op2_file, fop2_ascii, itable, new_result,
                                          date, is_mag_phase=False, endian=endian,
                                          **size_kwargs)
            except Exception:
                print(f' {result.__class__.__name__} - isubcase={isubcase}{element_name}')
                raise
        elif hasattr(result, 'element_name') and result.element_name in ['CBAR', 'CBEND']:
            log.warning('skipping:\n%s' % result)
            continue
        else:
            # Don't fall through: writing the record-4 footer without a
            # table3/table4 pair produces a corrupt op2 (EmptyRecord on re-read).
            raise NotImplementedError(
                f'{result.__class__.__name__}.write_op2 is not implemented '
                f'(table_name={result.table_name!r}{element_name})')

        case_count += 1
        header = [
            4, itable, 4,
            4, 1, 4,
            4, 0, 4,
        ]
        #print('writing itable=%s' % itable)
        assert itable is not None, '%s itable is None' % result.__class__.__name__
        if size == 4:
            op2_file.write(struct_9i.pack(*header))
        else:
            op2_file.write(pack_markers(header[1::3], size))
        fop2_ascii.write('footer2 = %s\n' % header)
        new_result = False

    #assert case_count > 0, case_count
    # print(f'op2_writer: itable={itable}; case_count={case_count}')
    return case_count

def _table_name_str(table_name: str | bytes) -> str:
    """the op2 reader stores some table names (e.g., LAMA) as bytes"""
    if isinstance(table_name, bytes):
        table_name = table_name.decode('latin1')
    return table_name.strip()


def _fix_subcase_id(key: int | tuple[Any], res: Any) -> int:
    """
    The subcase id may be inconsistent between the op2 result object
    and the key. The key takes priority to make doing a load case
    combination easier.
    """
    subcase_id = key
    if isinstance(key, tuple):
        subcase_id = key[0]
    res.isubcase = subcase_id
    return subcase_id


def write_op2_header(model: OP2, op2_file, fop2_ascii,
                     struct_3i: Struct,
                     nastran_revision: str='',
                     post: int=-1, endian: bytes=b'<', size: int=4):
    """writes the op2 header"""
    is_nx = model.is_nx
    is_msc = model.is_msc
    is_optistruct = model.is_optistruct
    if model.date == (1, 1, 2000):  # (7, 24, 2020)
        today = datetime.datetime.today()
        model.date = (today.month, today.day, today.year)

    if size == 8:
        _write_op2_header8(model, op2_file, nastran_revision, post)
        return

    if post == -1:
        #_write_markers(op2_file, op2_ascii, [3, 0, 7])
        op2_file.write(struct_3i.pack(*[4, 3, 4,]))
        tape_code = b'NASTRAN FORT TAPE ID CODE - '
        if is_nx:
            # NX writes the (month, day, year-2000) date record like MSC; a
            # 1-word record here breaks other readers (e.g., pyyeti)
            month, day, year = model.date
            op2_file.write(pack(endian + b'9i 28s i', *[12,
                                                        month, day, year - 2000,
                                                        12, 4, 7, 4,
                                                        28, tape_code, 28]))
            if nastran_revision in {None, ''}:
                nastran_revision = '8.5'
            nastran_version_str = f'NX{nastran_revision:6s}'
            nastran_version = nastran_version_str.encode('utf8')

        elif is_msc or is_optistruct:
            month, day, year = model.date
            op2_file.write(pack(endian + b'9i 28s i', *[12,
                                                        month, day, year - 2000,
                                                        12, 4, 7, 4,
                                                        28, tape_code, 28]))
            nastran_version = b'XXXXXXXX'
        else:  # pragma: no cover
            raise NotImplementedError(model._nastran_format)

        op2_file.write(pack(endian + b'4i 8s i', *[4, 2, 4,
                                                   #4, 2, 4,
                                                   #4, 1, 4,
                                                   #4, 8, 4,
                                                   8, nastran_version, 8]))
        op2_file.write(pack(endian + b'6i', *[4, -1, 4,
                                              4, 0, 4,]))
    elif post == -2:
        _write_markers(op2_file, fop2_ascii, [2, 4])
    else:  # pragma: no cover
        raise RuntimeError(f'post = {post:d}; use -1 or -2')

def _write_op2_header8(model: OP2, op2_file: BinaryIO,
                       nastran_revision: str, post: int) -> None:
    """writes the 64-bit (size=8) NX op2 header"""
    assert model.is_nx, 'only NX supports 64-bit OP2 writing'
    if post != -1:
        raise NotImplementedError(f'64-bit OP2 writing requires post=-1; post={post}')
    if nastran_revision in {None, ''} or nastran_revision.strip() not in NX_VERSIONS:
        # the 64-bit reader only accepts known NX versions (e.g., an NX model
        # with an MSC-style 'XXXXXXXX' revision)
        nastran_revision = '8.5'
    # the version record is 8 characters
    nastran_version = f'NX{nastran_revision[:6]:6s}'.encode('utf8')
    month, day, year = model.date
    op2_file.write(b''.join([
        pack_markers([3], 8),
        pack_record(b'3i', [month, day, year - 2000], 8),
        pack_markers([7], 8),
        pack_record(b'28s', [b'NASTRAN FORT TAPE ID CODE - '], 8),
        pack_markers([2], 8),
        pack_record(b'8s', [nastran_version], 8),
        pack_markers([-1, 0], 8),
    ]))


def write_units(op2_file: BinaryIO,
                op2_ascii,
                op2: OP2,
                dti_units: Any,
                endian: bytes=b'<',
                size: int=4) -> None:
    """
    Writes the UNITS table (DTI,UNITS)

    Layout (matches what OP2Reader._read_units expects):
      [2] 'UNITS   ' [-1] [7] (101, 32767, 32767, 32767, 32767, 32767, 32767)
      [-2, 1, 0] [2] 'UNITS   '
      [-3, 1, 0] [8] (MASS(2), FORCE(2), LENGTH(2), TIME(2))  CHAR4
      [-4, 1, 0] [0]

    Notes
    -----
    MSC DMAP 2020 has a 5th word pair (STRESS), but the reader only
    accepts the 4 word pairs, so STRESS/TEMPERATURE isn't written.
    The reader is 32-bit only, so the table is skipped for size=8.
    """
    if size != 4:
        op2.log.warning('the UNITS table (DTI,UNITS) is not written for 64-bit OP2s')
        return

    fields = dti_units.fields
    words = []
    for key in ['mass', 'force', 'length', 'time']:
        value = fields.get(key)
        value = '' if value is None else value.strip()
        assert len(value) <= 8, f'DTI,UNITS {key}={value!r} is too long'
        words.append(b'%-8s' % value.encode('ascii'))

    table_name = b'UNITS   '
    op2_file.write(pack(endian + b'3i i8si', 4, 2, 4, 8, table_name, 8))
    op2_file.write(pack(endian + b'3i 3i', 4, -1, 4, 4, 7, 4))
    op2_file.write(pack(endian + b'9i', 28, 101, 32767, 32767, 32767, 32767, 32767, 32767, 28))
    op2_file.write(pack(endian + b'9i 3i', 4, -2, 4, 4, 1, 4, 4, 0, 4, 4, 2, 4))
    op2_file.write(pack(endian + b'i8si', 8, table_name, 8))
    op2_file.write(pack(endian + b'9i 3i', 4, -3, 4, 4, 1, 4, 4, 0, 4, 4, 8, 4))
    op2_file.write(pack(endian + b'i 8s8s8s8s i', 32, *words, 32))
    op2_file.write(pack(endian + b'9i 3i', 4, -4, 4, 4, 1, 4, 4, 0, 4, 4, 0, 4))
    op2_ascii.write(f'UNITS = {words}\n')


def write_params(op2_file: BinaryIO,
                 op2_ascii,
                 op2: OP2,
                 params: dict[str, Any],
                 endian: bytes=b'<',
                 size: int=4) -> None:
    """
    Writes the PVT0 table (PARAM cards)

    Layout (matches what _read_pvto_4 expects; from an NX op2):
      [2] 'PVT0    ' [-1] [7] (101, nwords, 0, 0, 0, 0, 0)
      [-2, 1, 0] [2] 'PVT     '
      [-3, 1, 0] [nwords] (key(2), flag, value(1 or 2), ...)
      [-4, 1, 0] [0]

    where each entry is:
      flag=1 int:     8s i i
      flag=2 float:   8s i f
      flag=3 string:  8s i 8s
      flag=5 2 float: 8s i ff

    For size=8, ints/floats are 8 bytes and strings are interlaced
    (see struct_size).
    """
    assert size in (4, 8), size
    if not params:
        return

    from pyNastran.bdf.cards.params import FLOAT2_PARAMS

    data_bytes_list = []
    for param_name, param in params.items():
        # Nastran pads with spaces (not nulls); the reader only strips spaces
        assert len(param_name) <= 8, f'PARAM name={param_name!r} is too long'
        param_name_bytes = b'%-8s' % param_name.encode('ascii')
        values = param.values
        nvalue = len(values)
        if nvalue == 1:
            value = values[0]
            if isinstance(value, integer_types):  # flag=1
                values_list = [param_name_bytes, 1, value]
                fmt = b'8s 2i'
            elif isinstance(value, float_types):  # flag=2
                values_list = [param_name_bytes, 2, value]
                fmt = b'8s if'
            elif isinstance(value, str):  # flag=3
                assert len(value) <= 8, f'PARAM {param_name} value={value!r} is too long'
                word_bytes = b'%-8s' % value.encode('ascii')
                values_list = [param_name_bytes, 3, word_bytes]
                fmt = b'8s i 8s'
            # elif flag == 7:  # logical/int
            else:
                raise NotImplementedError(f'invalid length=1 PARAM\n{str(param)}')
        elif nvalue == 2:
            # flag=5 (CMPLXS); the reader stores every flag=5 PARAM as 2 floats
            # (e.g., the NX ZUZRC* superelement PARAMs)
            if param_name in FLOAT2_PARAMS or (
                    param_name[0] == 'G' and param_name[1:].isdigit()) or all(
                    isinstance(value, float_types) for value in values):
                values_list = [param_name_bytes, 5] + list(values)
                fmt = b'8s i 2f'
            else:
                raise NotImplementedError(f'invalid length=2 PARAM\n{str(param)}')
        else:
            raise NotImplementedError(f'invalid PARAM (must be of length = [1,2])\n{str(param)}')
        data_bytes_list.append(struct_size(endian + fmt, size).pack(*values_list))

    data_bytes = b''.join(data_bytes_list)
    nbytes = len(data_bytes)
    nwords = nbytes // size

    # table name + header record: (101, nwords, 0, 0, 0, 0, 0)
    header = [
        4, 2, 4,
        8, b'PVT0    ', 8,
        4, -1, 4,
        4, 7, 4,
        28, 101, nwords, 0, 0, 0, 0, 0, 28,
    ]
    # subtable name (no date)
    subtable = [
        4, -2, 4,
        4, 1, 4,
        4, 0, 4,
        4, 2, 4,
        8, b'PVT     ', 8,
    ]
    close = [
        4, -4, 4,
        4, 1, 4,
        4, 0, 4,
        4, 0, 4,
    ]
    if size == 4:
        op2_file.write(pack(endian + b'4i 8s i 6i 9i', *header))
        op2_file.write(pack(endian + b'13i 8s i', *subtable))
        # PARAM record
        op2_file.write(pack(endian + b'13i', *[
            4, -3, 4,
            4, 1, 4,
            4, 0, 4,
            4, nwords, 4,
            nbytes]))
    else:
        op2_file.write(b''.join([
            pack_markers([2], size),
            pack_record(b'8s', [b'PVT0    '], size),
            pack_markers([-1, 7], size),
            pack_record(b'7i', [101, nwords, 0, 0, 0, 0, 0], size),
            pack_markers([-2, 1, 0, 2], size),
            pack_record(b'8s', [b'PVT     '], size),
            pack_markers([-3, 1, 0, nwords], size),
            pack(b'<i', nbytes),
        ]))
    op2_ascii.write(f'PVT0 header = {header}\n')
    op2_ascii.write(f'PVT0 subtable = {subtable}\n')
    op2_file.write(data_bytes)
    op2_file.write(pack(endian + b'i', nbytes))
    op2_ascii.write(f'PVT0 params (nwords={nwords}) = {list(params)}\n')

    # close the table
    op2_file.write(pack_markers([-4, 1, 0, 0], size))
    op2_ascii.write(f'PVT0 close = {close}\n')
