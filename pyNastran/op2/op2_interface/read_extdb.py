"""
read_extdb(op2_reader)
"""
from __future__ import annotations
from struct import Struct
from typing import TYPE_CHECKING

import numpy as np

from pyNastran.op2.op2_interface.utils import (
    mapfmt, reshape_bytes_block,)

from pyNastran.op2.op2_interface.extdb import (
    read_extdb_dmig, read_extdb_geomx, read_extdb_phip)
from pyNastran.op2.op2_interface.read_matrix import (
    read_matrix, read_matrix_mat)
if TYPE_CHECKING:  # pragma: no cover
    from cpylog import SimpleLogger
    from pyNastran.op2.op2_interface.op2_reader import OP2Reader
    from pyNastran.op2.op2 import OP2

def read_tug1(op2_reader: OP2Reader) -> None:
    """TUG1: table UG1"""
    op2: OP2 = op2_reader.op2
    table_name = op2_reader._read_table_name(rewind=False)
    op2.table_name = table_name
    #op2_reader.log.debug('table_name = %r' % op2.table_name)
    if op2.is_debug_file:
        op2.binary_debug.write('_read_superelement - %s\n' % table_name)

    #data = op2_reader._read_record()
    #op2_reader.show_data(data, types='ifsqd', endian=None, force=False)
    #op2_reader.show(data, types='ifsqd', endian=None, force=False)

    op2_reader.read_markers([-1])
    if op2.read_mode == 1:
        data0 = op2_reader._read_record()
        out0 = Struct(b'7i').unpack(data0)
        # (101, 240, 34, 32767, 0, 7, 0)
        # (101, 184, 34, 32767, 0, 1004, 0)
        #(101, 132, 18, 32767, 0, 7, 0)
        aa, bb, ngrid, cc, dd, seven, ee = out0
        #assert ngrid == 34, out
        data_dict = {
            -1: {
                'data': out0,
                '3_ngrid': ngrid,
            },
        }
        analysis_code_expected = 0
        if table_name == b'TUG1':
            analysis_code_expected = 7
            table_subname_expected = 'PHIP'
        elif table_name == b'TES1':
            analysis_code_expected = 5
            table_subname_expected = 'TES'
        elif table_name == b'TEF1':
            analysis_code_expected = 4
            table_subname_expected = 'TEF'
        elif table_name == b'TEE1':
            analysis_code_expected = 5
            table_subname_expected = 'TEE'
        elif table_name == b'TQMG1':
            analysis_code_expected = 39
            table_subname_expected = 'TQMP'
        else:
            raise NotImplementedError(op2.table_name)
        assert seven in {7, 1004, 1005, 39}, f'seven={seven:d} out0={out0}'
    else:
        data = op2_reader._skip_record()

    op2_reader.read_markers([-2, 1, 0])
    if op2.read_mode == 1:
        data = op2_reader._read_record()
        out = Struct('8s i 12s i').unpack(data)
        #print(out)
        table_subname, analysis_code, table_type, precision = out # TODO: verify
        data_dict[-2] = {
            'data': out,
            '1_table_subname': table_subname,
            '2_analysis_code': analysis_code,
            '3_table_type': table_type,
            '4_precision?': precision,
        }
        table_subname = table_subname.strip().decode(op2_reader._encoding)
        table_type = table_type.strip().decode(op2_reader._encoding)
        assert table_subname == table_subname_expected, table_subname # {'PHIP', 'TEF', 'TES', 'TEE', 'TQMP'}, table_subname
        assert analysis_code == analysis_code_expected, out # in {7, 4, 5, 39}, out
        assert table_type == 'REAL', table_type
        assert precision == 1, precision
        op2.log.info(f'table_name={op2.table_name} out0={out0} out={out}')
    else:
        data = op2_reader._skip_record()
    #op2_reader.show_data(data, types='ifsq', endian=None, force=False)

    itable = -3
    op2_reader.read_markers([itable, 1, 0])
    itable -= 1
    marker = op2_reader.get_marker1(rewind=True)
    while marker != 0:
        if op2.read_mode == 1:
            data = op2_reader._read_record()
            ints = np.frombuffer(data, dtype='int32')
            if ints.max() > 500_000_000:
                assert table_name in {b'TES1', b'TEF1', b'TEE1'}, table_name
                strings = np.frombuffer(data, dtype='|S8')

                #op2_reader.show_data(data, types='ifsq', endian=None, force=False)
                #data2 = data.split()
                try:
                    ints = np.array(strings, dtype='int32')
                except ValueError:
                    ints = strings
            else:
                assert table_name in {b'TUG1', b'TEF1', b'TES1', b'TEE1', b'TQMG1'}, table_name
            if ints.dtype.name in {'int32'}:
                ints = ints.reshape(len(ints) // 2, 2)
            #print(ints, ints.shape)
            data_dict[itable+1] = {'data': ints}
        else:
            data = op2_reader._skip_record()

        op2_reader.read_markers([itable, 1, 0])
        itable -= 1
        marker = op2_reader.get_marker1(rewind=True)
        if marker == 0:
            break

        if op2.read_mode == 1:
            data = op2_reader._read_record()

            #header = b'TYPE  IDCOMP ROW    TYPE  IDCOMP ROW    '
            header = data[:40]
            #print(header)
            ints2 = np.frombuffer(data[40:], dtype='int32')
            nints = len(ints2)
            ints2 = ints2.reshape(nints//5, 5)
            #print(ints2)
            #print(ints2.shape)
            data_dict[itable+1] = {'header': header, 'data': ints2}
        else:
            data = op2_reader._skip_record()

        op2_reader.read_markers([itable, 1, 0])
        itable -= 1
        #op2_reader.show_data(data, types='ifsqd', endian=None, force=False)
        marker = op2_reader.get_marker1(rewind=True)

    op2_reader.read_markers([0])
    if op2.read_mode == 1:
        table_name_str = table_name.decode(op2_reader._encoding)
        op2.op2_results.superelement_tables[table_name_str] = data_dict
    return


def read_mef1(op2_reader: OP2Reader) -> None:
    read_matrix_mat(op2_reader)
    return
    op2: OP2 = op2_reader.op2
    endian = op2_reader._endian
    #size = op2_reader.size

    op2.table_name = op2_reader._read_table_name(rewind=False)
    #op2_reader.log.debug('table_name = %r' % op2.table_name)
    if op2.is_debug_file:
        op2.binary_debug.write('_read_geom_table - %s\n' % op2.table_name)
    op2_reader.read_markers([-1])
    data = op2_reader._read_record()
    op2_reader.show_data(data, types='i', endian=None, force=False)

    op2_reader.read_markers([-2, 1, 0])
    data = op2_reader._read_record()
    op2_reader.show_data(data, types='is', endian=None, force=False)

    #op2_reader.show_data(data, types='ifs', endian=None, force=False)

    #op2_reader.show(1000, types='ifsqd')

    itable = -3
    itable_next = -4

    s12 = Struct(endian + b'i d')
    s20 = Struct(endian + b'i dd')
    while 1:
        op2_reader.read_markers([itable, 1, ])
        stop_marker = op2_reader.get_marker1(rewind=True)
        if stop_marker == 0:
            break
        assert stop_marker == 1, stop_marker
        stop_marker = op2_reader.get_marker1(rewind=False)

        while 1:
            n = op2.n
            data = op2_reader.read_block4()
            block_value, = op2.struct_i.unpack(data)
            if block_value == itable_next:
                op2.f.seek(n)
                op2.n = n
                break
            data = op2_reader.read_block4()
            ndata = len(data)
            if ndata == 12:
                out = s12.unpack(data)
                print(block_value, out)
            elif ndata == 20:
                out = s20.unpack(data)
                print(block_value, out)
            else:
                out = np.frombuffer(data[4:], dtype='float64')
                print(block_value, out.tolist())
                #op2_reader.show_data(data, types='ifsqd', endian=None, force=False)
                #raise RuntimeError()
            #op2_reader.show(100, types='ifsqd')
        itable -= 1
        itable_next -= 1
    stop_marker = op2_reader.get_marker1(rewind=False)
    #op2_reader.show(1000, types='ifsqd', endian=None, force=False)

    #for table=-3
    ##ints = (
    ##  4, 1, 4,
    ##  4, 2, 4, 12, 4, 858993456, 1039588147, 12,
    ##  4, 2, 4, 12, 6, 0, -1115684864, 12,
    ##  4, 2, 4, 12, 10, 0, 1039138816, 12,
    ##  4, 2, 4, 12, 12, 0, 1039138816, 12,
    #   4, 2, 4, 12, 15, 0, -1109393408, 12,
    #   4, 2, 4, 12, 18, 0, 1039663104, 12,
    #   4, 2, 4, 12, 20, 0, 1039663104, 12,
    #   4, 2, 4, 12, 23, 0, -1110441984, 12,
    #   4, 2, 4, 12, 26, 0, 1039663104, 12,
    #   4, 2, 4, 12, 28, -1717986904, -1109093991, 12,
    #   4, 4, 4, 20, 30, 0, 1032323072, 0, -1109393408, 20,
    #   4, 2, 4, 12, 34, 0, -1107820544, 12,
    #   4, 2, 4, 12, 36, 1717986916, -1106434970, 12,
    #   4, 2, 4, 12, 38, 0, 1032323072, 12,
    #   4, 2, 4, 12, 42, 0, -1107034112, 12,
    #   4, 2, 4, 12, 44, 858993460, -1106079181, 12,
    #   4, 4, 4, 20, 46, 0, 1032323072, 0, 1038090240, 20,
    #   4, 2, 4, 12, 50, 0, -1105920000, 12,
    #   4, 2, 4, 12, 52, 1717986919, -1105264666, 12,
    #   4, 2, 4, 12, 54, 0, 1032585216, 12,
    #   4, 2, 4, 12, 58, 0, -1105297408, 12,
    #   4, 2, 4, 12, 60, 0, -1105014208, 12,
    #   4, 2, 4, 12, 62, 0, 1032060928, 12,
    #   4, 2, 4, 12, 66, 0, -1104949248, 12,
    #   4, 2, 4, 12, 68, -1717986918, -1104605303, 12,
    #   4, 4, 4, 20, 70, 0, 1031995392, 0, 1038352384, 20,
    #   4, 2, 4, 12, 74, -208725392, -1060776204, 12, 4, 2, 4, 12, 76, -1785409415, -1060783274, 12, 4, 4, 4, 20, 78, 1273831424, -1075489352, -82081896, -1057262893, 20, 4, 2, 4, 12, 82, -1785409368, -1060783274)

    #ints = (
    # 4, -4, 4,
    # 4, 1, 4,
    # 4, 1, 4,
    # 4, 2, 4, 12, 1, 0, -1101004800, 12,
    # 4, 2, 4, 12, 3, -858993472, 1045130444, 12,
    # 4, 2, 4, 12, 5, 0, -1108344832, 12, 4, 2, 4, 12, 19, 858993456, 1047976755, 12, 4, 2, 4, 12, 21, 0, -1107296256, 12, 4, 4, 4, 20, 24, 0, -1118830592, 0, 1048051712, 20, 4, 2, 4, 12, 27, -1717986916, 1049062809, 12, 4, 2, 4, 12, 29, 0, -1107296256, 12, 4, 4, 4, 20, 32, 0, -1117782016, 0, 1049362432, 20, 4, 2, 4, 12, 35, 858993458, 1050055219, 12, 4, 2, 4, 12, 37, 0, -1106771968, 12, 4, 4, 4, 20, 40, 0, -1117519872, 0, 1050148864, 20, 4, 2, 4, 12, 43, -1717986918, 1050691865, 12, 4, 2, 4, 12, 45, 0, -1106771968, 12, 4, 4, 4, 20, 48, 0, -1116602368, 0, 1050705920, 20, 4, 2, 4, 12, 51, 0, 1051174016, 12, 4, 2, 4, 12, 53, 0, -1105985536, 12, 4, 4, 4, 20, 56, 0, -1116733440, 0, 1051099136, 20, 4, 2, 4, 12, 59, -858993460, 1051473612, 12, 4, 2, 4, 12, 61, 0, -1106247680, 12, 4, 4, 4, 20, 64, 0, 1034108928, 0, 1051574272, 20, 4, 2, 4, 12, 67, 0, 1052010048, 12, 4, 2, 4, 12, 69, 0, -1105985536, 12, 4, 4, 4, 20, 72, 0, 1036075008, -247389120, -1050902653, 20, 4, 2, 4, 12, 75, 125277002, -1051393547, 12, 4, 2, 4, 12, 77, -993396224, -1059642086, 12, 4, 4, 4, 20, 80, -1898174180, -1065569672, 125276976, -1051393547, 20, 4, 2, 4, 12, 83, -1556319668, -1053694050, 12, 4)

    #data = op2_reader._read_record()
    #op2_reader.show_data(data, types='ifsqd', endian=None, force=False)

    #op2_reader.show(100, types='ifsqd')
    #op2_reader.show_data(data, types='ifsqd', endian=None, force=False)


def read_extdb(op2_reader: OP2Reader) -> None:
    r"""
    Reads an EXTDB table from an ``EXTSEOUT(...,DMIGOP2=unit)`` OP2

    The XSOP2DIR directory (see ``OP2Reader.read_xsop2dir``) names each
    EXTDB table.  There are 4 kinds of EXTDB table:

    ===========  ==========================  =============================
    kind         examples                    stored in
    ===========  ==========================  =============================
    geometry     GEOM1EX, GEOM2EX, GEOM4EX   the BDF cards (read_op2_geom)
    DMIG         MATK, MATM, MATV            op2.matrices (DMIG labels)
    OTM table    TUG1, TES1, TEF1            op2.dti (same as the .pch DTI)
    OTM matrix   MUG1, MES1, MEF1            op2.matrices (standard matrix)
    ===========  ==========================  =============================

    Notes
    -----
    Validated against EXTSEOUT MATOP4/DMIGPCH runs of the same model
    (NX 2019 32-bit and NX 2412 64-bit OP2s).

    Datablocks that may be written (MSC Superelements User's Guide,
    "OUTPUT2 Files"):

    ========  ========  ===========
    DB NAME   op2 Name  Description
    ========  ========  ===========
    XSOP2DIR  XSOP2DIR  Table of contents of the op2 file (always first)
    GEOM1X    GEOM1X    GRID point geometry.
    GEOM2X    GEOM2X    SPOINTs.
    GEOM4X    GEOM4X    ASET/ASET1 and QSET/QSET1 entries.
    EXTDB     MATK      Boundary stiffness.
    EXTDB     MATM      Boundary mass.
    EXTDB     MATB      Boundary viscous damping.
    EXTDB     MATK4     Boundary structural damping.
    EXTDB     MATP      Boundary loads.
    EXTDB     MATV      Boundary fluid-structure partitioning vector.
    EXTDB     MATGP     Aerodynamic transformation matrix for loads.
    EXTDB     MATGD     Aerodynamic transformation matrix for displacements.
    EXTDB     MATRGA    Unit transformation from boundary to interior DOF.
    EXTDB     MATVAFS   Fluid-structure partitioning vector.
    EXTDB     MATA      Partitioned acoustic coupling.
    EXTDB     MATRV     Residual vector partitioning vector.
    EXTDB     MATPC     Access points.
    EXTDB     MATKSM    Aerodynamic generalized stiffness.
    EXTDB     MATMSM    Aerodynamic generalized mass.
    EXTDB     LAMAAVP   Eigenvalue table for AVL POST.
    EXTDB     MATAPH    Eigenvectors for AVL POST.
    EXTDB     MATAEK    Diagonal matrix of eigenvalues for AVL POST.
    EXTDB     MATAM0    Generalized mass for AVL POST.
    EXTDB     MATAKA    Boundary stiffness in basic (Adams POST).
    EXTDB     MATPH2    Eigenvectors in basic (Adams POST).
    EXTDB     MATAMA    Boundary mass in basic, WTMASS removed (Adams POST).
    EXTDB     TUG1      Displacement OTM table.
    EXTDB     MUG1      Displacement OTM matrix.
    EXTDB     MUG1O     Displacement OTM for loaded interior DOF.
    EXTDB     MUG1B     Displacement OTM matrix in basic.
    EXTDB     MUG1OB    Displacement OTM in basic for loaded interior DOF.
    EXTDB     TQG1      SPCFORCE OTM table.
    EXTDB     MKQG1     SPCFORCE stiffness contribution OTM.
    EXTDB     MBQG1     SPCFORCE viscous damping contribution OTM.
    EXTDB     MMQG1     SPCFORCE mass contribution OTM.
    EXTDB     MK4QG1    SPCFORCE structural damping contribution OTM.
    EXTDB     MKQG1O    SPCFORCE stiffness OTM for loaded interior DOF.
    EXTDB     TELAF1    Elastic element force OTM table.
    EXTDB     MELAF1    Elastic element force OTM matrix.
    EXTDB     TES1      Stress OTM table.
    EXTDB     MES1      Stress OTM matrix.
    EXTDB     MES1O     Stress OTM matrix for loaded interior DOF.
    EXTDB     TEF1      Force OTM table.
    EXTDB     MEF1      Force OTM matrix.
    EXTDB     MEF1O     Force OTM matrix for loaded interior DOF.
    EXTDB     TEE1      Strain OTM table.
    EXTDB     MEE1      Strain OTM matrix.
    EXTDB     MEE1O     Strain OTM matrix for loaded interior DOF.
    EXTDB     TQMG1     MPCFORCE OTM table.
    EXTDB     MKQMG1    MPCFORCE stiffness contribution OTM.
    EXTDB     MBQMG1    MPCFORCE viscous damping contribution OTM.
    EXTDB     MMQMG1    MPCFORCE mass contribution OTM.
    EXTDB     MK4QMG1   MPCFORCE structural damping contribution OTM.
    EXTDB     MKQMG1O   MPCFORCE stiffness OTM for loaded interior DOF.
    ========  ========  ===========

    https://help.hexagonmi.com/bundle/MSC_Nastran_2022.2/page/Nastran_Combined_Book/Superelements_User_s_Guide/superOTM/TOC.OUTPUT2.Files.xhtml
    """
    op2: OP2 = op2_reader.op2
    xsop2dir_name = _get_xsop2dir_name(op2_reader)

    istart = op2.f.tell()
    op2.table_name = op2_reader._read_table_name(rewind=False)
    op2_reader.read_markers([-1])
    trailer = np.frombuffer(op2_reader._read_record(), dtype=op2.idtype8)
    if _is_standard_matrix(trailer):
        # MUG1/MES1/MEF1: a "standard" column matrix named EXTDB
        op2_reader._goto(istart)
        read_matrix(op2_reader, b'EXTDB', matrix_name=xsop2dir_name)
        return

    op2_reader.read_3_markers([-2, 1, 0])
    if op2.read_mode == 1:
        _skip_extdb_records(op2_reader)
        return
    _read_extdb_records(op2_reader, xsop2dir_name, trailer)


def _get_xsop2dir_name(op2_reader: OP2Reader) -> str:
    """the name of the current EXTDB table from the XSOP2DIR directory"""
    op2: OP2 = op2_reader.op2
    # table_count is incremented before the table is read, so it's 1-based
    iextdb = op2.table_count[b'EXTDB'] - 1
    names = getattr(op2_reader, 'xsop2dir_names', [])
    if iextdb < len(names):
        return names[iextdb]
    op2.log.warning(f'EXTDB table {iextdb} is not in XSOP2DIR={names}')
    return f'EXTDB{iextdb}'


def _is_standard_matrix(trailer: np.ndarray) -> bool:
    """
    A standard matrix trailer is (101, ncols, nrows, form, tout, ...).

    The other EXTDB headers have nrows=0 (geometry/DMIG) or form=32767
    (the TUG1/TES1 OTM tables)::

      GEOM1EX (101, 1, 0, 8, 0, 0, 0)
      MATK    (101, 32768, 0, 0, 0, 0, 0)
      TUG1    (101, 1038, 28, 32767, 0, 7, 0)
      MUG1    (101, 28, 1038, 2, 1, 991, 5460)
    """
    unused_matrix_num, ncols, nrows, form, tout = trailer[:5]
    return bool(ncols > 0 and nrows > 0 and
                form in {1, 2, 3, 4, 5, 6, 8, 9} and tout in {1, 2, 3, 4})


def _skip_extdb_records(op2_reader: OP2Reader) -> None:
    """skips records -2, -3, ... of a non-matrix EXTDB table"""
    op2_reader._skip_record()
    marker = -3
    while 1:
        op2_reader.read_3_markers([marker, 1, 0])
        nfields = op2_reader.get_marker1(rewind=True)
        if nfields == 0:
            break
        op2_reader._skip_record()
        marker -= 1
    op2_reader.read_markers([0])


def _read_extdb_records(op2_reader: OP2Reader, xsop2dir_name: str,
                        trailer: np.ndarray) -> None:
    """
    Reads records -2, -3, ... of a geometry, DMIG or OTM-table EXTDB table

    Record -2 is the subtable name:
     - GEOM1/GEOM2/IGEOM2X/GEOM4: the records are GEOMx records
     - EXTDB: one DMIG record (MATK/MATM/MATV)
     - (PHIP|TES|TEF|TEE|TQP, ncode, 'REAL', 1): the OTM row tables
    The last record is (65535, 65535, 65535).
    """
    op2: OP2 = op2_reader.op2
    log: SimpleLogger = op2.log
    endian = op2_reader._endian
    size = op2_reader.size

    data, ndata = op2_reader._read_record_ndata()
    nfields = ndata // size
    assert ndata % size == 0, ndata
    name = ''
    name1 = ''
    if nfields in {2, 4}:
        # GEOM1, EXTDB, ...; MUG1-style (name, 170, 170) isn't used here
        name_bytes = data[:8 * op2_reader.factor]
        if size == 8:
            name_bytes = reshape_bytes_block(name_bytes)
        name = name_bytes.decode('latin1').strip()
    elif nfields == 7:
        # (PHIP, 7, REAL, 1)
        if size == 4:
            name1_bytes, int1, dtype_bytes, int2 = Struct(endian + b'8s i 12s i').unpack(data)
        else:
            name1_bytes, int1, dtype_bytes, int2 = Struct(endian + b'16s q 24s q').unpack(data)
            name1_bytes = reshape_bytes_block(name1_bytes)
            dtype_bytes = reshape_bytes_block(dtype_bytes)
        name1 = name1_bytes.decode('latin1').strip()
        dtype_str = dtype_bytes.decode('latin1').strip()

        # DTI     TUG1    0       1038    28      32767   0       7       0
        #         PHIP            7                       REAL           1ENDREC
        # blank DTI fields are read from the .pch as 32767, so match that
        unused_matrix_num, *words = trailer.tolist()
        if op2.make_geom:  # DTIs are BDF cards; read_op2 can't store them
            op2.add_dti(xsop2dir_name, {
                0: words + [name1, 32767, int1, 32767, 32767, dtype_str, int2, 'ENDREC'],
            })
    else:
        raise RuntimeError(f'EXTDB {xsop2dir_name}: unexpected record -2; ndata={ndata}')
    log.debug(f'EXTDB {xsop2dir_name}: name={name!r} name1={name1!r}')

    geom_maps = {}
    if op2.make_geom:
        geom_maps = {
            'GEOM1': op2.reader_geom1.geom1_map,
            'GEOM2': op2.reader_geom2.geom2_map,
            'IGEOM2X': op2.reader_geom2.geom2_map,
            'GEOM4': op2.reader_geom4.geom4_map,
        }
    end_records = {(65535, 65535, 65535), (65535, 65535, 25535)}
    struct_3i = Struct(mapfmt(endian + b'3i', size))

    marker = -3
    while 1:
        op2_reader.read_3_markers([marker, 1, 0])
        nfields = op2_reader.get_marker1(rewind=True)
        if nfields == 0:
            break
        data, ndata = op2_reader._read_record_ndata()
        if ndata == 3 * size and struct_3i.unpack(data) in end_records:
            pass
        elif name in {'GEOM1', 'GEOM2', 'IGEOM2X', 'GEOM4'}:
            if op2.make_geom:
                read_extdb_geomx(op2_reader, data, endian, geom_maps[name])
        elif name == 'EXTDB':
            read_extdb_dmig(op2_reader, xsop2dir_name, data)
        elif name1 in {'PHIP', 'TES', 'TEF', 'TEE', 'TQP', 'TQMP'}:
            read_extdb_phip(op2_reader, xsop2dir_name, marker, data)
        else:
            log.warning(f'EXTDB {xsop2dir_name}: skipping record {marker}; '
                        f'name={name!r} name1={name1!r} ndata={ndata}')
        marker -= 1
    op2_reader.read_markers([0])
