#from collections import defaultdict
from typing import TextIO, Optional

import numpy as np
from pyNastran.utils.scipy_sparse_utils import coo_matrix
from cpylog import SimpleLogger, get_logger


TABLES_2D = {'MKLIST'}
MATRICES_DENSE = {'QHHA', 'AJJT'}
SKIP_FLAGS = [
    'All Rights Reserved.',
    'This software and related documentation are',
    'THE USER SUPPLIED PCOMP BULK DATA CARDS ARE REPLACED BY THE FOLLOWING PSHELL AND MAT2 CARDS.',
    'LIMITATIONS TO U.S. GOVERNMENT RIGHTS. UNPUBLISHED',
    'N A S T R A N    F I L E    A N D    S Y S T E M    P A R A M E T E R    E C H O',
    'N A S T R A N    E X E C U T I V E    C O N T R O L    E C H O',
    'S O R T E D   B U L K   D A T A   E C H O',
    'N A S T R A N   S O U R C E   P R O G R A M   C O M P I L A T I O N',
    'M O D E L   S U M M A R Y',
    'C A S E    C O N T R O L    E C H O',
    'E L E M E N T   G E O M E T R Y   T E S T   R E S U L T S   S U M M A R Y',
    'O U T P U T   F R O M   G R I D   P O I N T   W E I G H T   G E N E R A T O R',

    # SOL 144
    'N O N - D I M E N S I O N A L   S T A B I L I T Y   A N D   C O N T R O L   D E R I V A T I V E   C O E F F I C I E N T S',
    'A E R O S T A T I C   D A T A   R E C O V E R Y   O U T P U T   T A B L E S',
    'A E R O D Y N A M I C   M O N I T O R   P O I N T   I N T E G R A T E D   L O A D S',
    'S T R U C T U R A L   M O N I T O R   P O I N T   I N T E G R A T E D   L O A D S',
    #'E I G E N V A L U E  A N A L Y S I S   S U M M A R Y   (READ MODULE)',
    #'R E A L   E I G E N V A L U E S',
    'MAXIMUM  DISPLACEMENTS',
    'FLUTTER  SUMMARY',
    'LESS CRITICAL REAL ROOTS FOR LOOP',
    'EIGENVECTOR FROM THE PK METHOD',
    #'* * * *  A N A L Y S I S  S U M M A R Y  T A B L E  * * * *',  # causes a crash
]
def read_f06_matrices(f06_filename: str,
                      log: Optional[SimpleLogger]=None,
                      nlines_max: int=1_000_000,
                      load_eigenvalues: bool=True) -> tuple[Optional[np.ndarray],
                                                            dict[str, np.ndarray],
                                                            dict[str, np.ndarray]]:
    """TODO: doesn't handle extra PAGE headers; requires LINE=1000000"""
    log = get_logger(log=log, level='debug', encoding='utf-8')
    real_eigenvalues = None
    real_eigenvalues_list = []
    with open(f06_filename, 'r') as f06_file:
        real_eigenvalues_list, tables, matrices = _read_f06_matrices(
            f06_file, log, nlines_max,
            load_eigenvalues, real_eigenvalues_list)

    if real_eigenvalues_list:
        if len(real_eigenvalues_list) == 1:
            real_eigenvalues = real_eigenvalues_list[0]
        else:
            real_eigenvalues = np.vstack(real_eigenvalues_list)
    if len(tables):
        log.info('found the following tables in the f06: %s' % (list(tables)))
    if len(matrices):
        log.info('found the following matrices in the f06: %s' % (list(matrices)))
    return real_eigenvalues, tables, matrices


def _read_f06_matrices(f06_file: TextIO,
                       log: SimpleLogger,
                       nlines_max: int,
                       load_eigenvalues: bool,
                       real_eigenvalues_list: list) -> dict[str, np.ndarray]:
    i = 0
    debug = False
    tables = {}
    matrices = {}
    iblank_count = 0
    while True:
        line = f06_file.readline()
        i += 1
        if debug:
            log.debug(f'i={i} {line.strip()}')
        if '* * * END OF JOB * * *' in line:
            #print("****done****")
            break
        iflags = [datai in line for datai in SKIP_FLAGS]
        if any(iflags):
            flag = SKIP_FLAGS[iflags.index(True)]
            if debug:
                log.info(f'******* found skip flag: {flag}')
            #print('skip', line)
            line = f06_file.readline()
            i += 1
            # JANUARY  26, 2022  SIMCENTER NASTRAN  3/12/20   PAGE     2
            while 'NASTRAN' not in line and 'PAGE' not in line:
                line = f06_file.readline()
                i += 1
                if i > nlines_max:
                    raise RuntimeError(f'{nlines_max:d} lines in file is max?...\n'
                                       'this will be removed once the parser is better tested')
            #log.debug(f'line = {line.rstrip()}')
            continue

        # if debug:
        # log.debug(f'i={i} {line.strip()}')
        if 'R E A L   E I G E N V A L U E S' in line and load_eigenvalues:
            log.info('found real eigenvalues')
            real_eigenvaluesi = read_real_eigenvalues(f06_file, log, line, i)
            real_eigenvalues_list.append(real_eigenvaluesi)

        if line.startswith('0    TABLE'):
            table_name, table, line, i = _read_table(f06_file, line, i, log)
            log.info(f'found table={table_name}')
            tables[table_name] = table
            del table_name, table
            debug = False
        elif line.startswith('0      MATRIX '):
            matrix_name, matrix, line, i = _read_matrix(f06_file, line, i, log, debug)
            log.info(f'found matrix={matrix_name}')
            assert isinstance(matrix, (np.ndarray, scipy.sparse.coo_matrix))

            if matrix_name not in matrices:
                matrices[matrix_name] = []
            matrices[matrix_name].append(matrix)
            del matrix_name, matrix
        else:
            line_strip = line.strip()
            if len(line_strip) == 0:
                iblank_count += 1
            #print(line)
        #print('----')
        if iblank_count == 1000:
            log.warning('breaking because 1000 blank lines were found; assuming theres an error (or incomplete deck)')
            break
        if i > nlines_max:
            raise RuntimeError(f'{nlines_max:d} lines in file is max?...\n'
                               'this will be removed once the parser is better tested')
        if i % 1000 == 0:
            log.debug(f'i={i}')

    matrices2 = _compress_matrices(matrices)
    return real_eigenvalues_list, tables, matrices2

def _compress_matrices(matrices: dict[str, list[np.ndarray]]) -> dict[str, np.ndarray]:
    matrices2 = {}
    for key, list_matrices in matrices.items():
        if len(list_matrices) == 1:
            matrix = list_matrices[0]
        else:
            matrix0 = list_matrices[0]
            if isinstance(matrix0, np.ndarray):
                if list_matrices.ndim == 2:
                    matrices2[key] = list_matrices
                    continue

                try:
                    matrix = np.stack(list_matrices, axis=2)
                except ValueError:  # pragma: no cover
                    for i, lst in enumerate(list_matrices):
                        print(i, lst, len(lst))
                    raise
            elif isinstance(matrix0, scipy.sparse.coo_matrix):
                # list of sparse matrices
                matrix = list_matrices
            else:  # pragma: no cover
                raise TypeError(type(matrix0))

            #print(key, matrix.shape)
        matrices2[key] = matrix
    return matrices2

def read_real_eigenvalues(f06_file: TextIO,
                          log: SimpleLogger,
                          line: str, i: int) -> np.ndarray:
    """
    Starts with line='R E A L   E I G E N V A L U E S'

    Parameters
    ----------
    """
    line1 = f06_file.readline()
    if '(' in line1 and ')' in line1:
        # (ACTUAL MODES USED IN THE DYNAMIC ANALYSIS)
        unused_line1 = f06_file.readline()

    unused_line2 = f06_file.readline()
    line3 = f06_file.readline()
    line_strip = line3.strip()
    i += 3

    #line_strip = '1         1        4.637141E+01        6.809655E+00        1.083790E+00        1.000000E+00        4.637141E+01'
    #R E A L   E I G E N V A L U E S
    #MODE    EXTRACTION      EIGENVALUE            RADIANS             CYCLES            GENERALIZED         GENERALIZED
    #    NO.       ORDER                                                                       MASS              STIFFNESS
    #        1         1        4.637141E+01        6.809655E+00        1.083790E+00        1.000000E+00        4.637141E+01
    #        2         2        2.369379E+02        1.539279E+01        2.449838E+00        1.000000E+00        2.369379E+02
    frequencies_list = []
    Mhh_list = []
    Khh_list = []
    Bhh_list = []
    #log.debug("mode_num, extraction_order, eigenvalue, radians, cycles, gen_mass, gen_stiffness")
    while len(line_strip):
        sline = line_strip.split()
        if '***' in sline or 'NASTRAN' in sline or 'PAGE' in sline:
            break
        #log.debug(f'eigenvalue: {line_strip}')
        assert len(sline) == 7, sline
        mode_num, extraction_order, eigenvalue_str, radians, cycle_str, gen_mass_str, gen_stiffness_str = sline
        cycle = float(cycle_str)
        #print(f'mode_num={mode_num} cycle={cycle}')
        eigenvalue = float(eigenvalue_str)
        gen_mass = float(gen_mass_str)
        frequencies_list.append(cycle)
        Mhh_list.append(gen_mass)
        Bhh_list.append(0.)
        Khh_list.append(eigenvalue)
        line = f06_file.readline()
        line_strip = line.strip()
        i += 1
    frequencies = np.array(frequencies_list, dtype='float64')
    Mhh = np.array(Mhh_list, dtype='float64')
    Bhh = np.array(Bhh_list, dtype='float64')
    Khh = np.array(Khh_list, dtype='float64')
    out = np.column_stack([frequencies, Mhh, Bhh, Khh])
    return out


def _read_intermediate_matrix(f06_file: TextIO,
                              line: str, i: int, log: SimpleLogger,
                              debug: bool) -> tuple[str, np.ndarray, str, int]:
    """
    #                                                   INTERMEDIATE MATRIX ... HP
    #
    #
    #                                                             COLUMN      1
    #      1        -2.191702E-18       7.758670E-17       7.162560E-18       2.993680E-18       4.282609E-18       9.579713E-18        6
    #
    #                                                             COLUMN      2
    #      1        -3.461280E-03       2.578705E-03      -5.004902E-02       8.190803E-03       2.574263E-03       5.180945E-04        6
    #
    # 1                                                                               MAY  12, 2026  SIMCENTER NASTRAN 11/ 8/24   PAGE    15

    #-----------------
    #                                                   INTERMEDIATE MATRIX ... UX
    #
    #
    #                                                             COLUMN      1
    #      1         1.000000E+00       0.000000E+00       5.000000E+00       0.000000E+00       0.000000E+00       0.000000E+00        6
    #      7        -2.257025E+02       0.000000E+00      -1.932297E+00       0.000000E+00       5.376152E+04       0.000000E+00       12
    #     13         1.711067E+01      -1.050999E+01       0.000000E+00       5.474871E-02                                             16
    """
    name = line.strip().split()[-1]
    # log.info(f'intermediate_name = {line!r}')
    log.info(f'  intermediate_name = {name!r}')
    cols_dict = {}
    max_i1 = -1
    while 'PAGE' not in line and i < 1_000_000:
        line = f06_file.readline().strip()
        if 'PAGE' in line:
            break
        i += 1
        if len(line) == 0:
            continue
        if 'COLUMN' in line:
            sline = line.split()
            assert len(sline) == 2, sline
            column_id = int(sline[1])
            cols_dict[column_id] = []
            continue
        sline = line.split()
        #log.info(str(sline))
        i0 = int(sline[0])
        i1 = int(sline[-1])
        values = sline[1:-1]
        cols_dict[column_id].append((i0, i1, values))
        max_i1 = max(i1, max_i1)
    assert max_i1 > 0
    ncol = max(cols_dict)
    nrow = max_i1
    mat = np.zeros((nrow, ncol), dtype='float64')
    # print(mat.shape)
    for column_id, i_values_list in cols_dict.items():
        j = column_id - 1
        # print(f'j = {j}')
        for (i0, i1, values) in i_values_list:
            irange = np.arange(i0-1, i1)
            # print(values)
            # print(j, irange)
            # mat[:, j]
            # mat[irange, :]
            mat[irange, j] = values
            # mat[i0-1:i1, j] = values
    log.debug(mat)
    return name, mat, line, i

def _read_matrix(f06_file: TextIO,
                 line: str, i: int, log: SimpleLogger,
                 debug: bool) -> tuple[str, np.ndarray, str, int]:
    """
    0      MATRIX QHHA     (GINO NAME 101 ) IS A COMPLEX          100 COLUMN X          10 ROW RECTANG  MATRIX.
    0COLUMN        1      ROWS        1 THRU       10 --------------------------------------------------
    ROW
        1) -3.5846E+01,-1.3275E+02  -1.5510E+01, 2.3578E-01  -3.2339E+01,-4.9373E+00   6.8078E+01, 1.3428E+01   3.0262E+01, 2.4554E+01
        6)  1.5360E-04,-1.1042E-04  -4.7606E-04, 2.3069E-04   1.0359E-03,-1.5668E-04  -1.3075E-03, 7.8472E-04   2.3471E-04,-4.8359E-04
    """
    header = line[1:].strip()
    #header_sline = header.split()
    header_left, header_midright = header.split('(')
    table_name = header_left.strip().split()[1]

    # (GINO NAME 101 )
    # IS A COMPLEX          100 COLUMN X          10 ROW RECTANG  MATRIX.
    # IS A REAL               4 COLUMN X           4 ROW SQUARE   MATRIX.
    # IS A DB  PREC           7 COLUMN X           7 ROW SYMMETRC MATRIX.

    header_mid, header_right = header_midright.split(')')
    del header_midright

    is_complex = ('COMPLEX' in header_right) or ('CMP D.P.' in header_right)
    is_real = ('REAL' in header_right) or ('DB  PREC' in header_right)
    assert 'COLUMN' in header_right, header_right
    assert 'ROW' in header_right, header_right

    # one must be True
    assert is_complex ^ is_real
    assert is_complex or is_real

    header_sline_right = header_right.split()
    matrix_shape_str = header_sline_right[-2]
    assert matrix_shape_str in {'SQUARE', 'RECTANG', 'SYMMETRC'}, matrix_shape_str
    icolumn = header_sline_right.index('COLUMN')
    irow = header_sline_right.index('ROW')

    ncolumns_str = header_sline_right[icolumn-1]
    nrow_str = header_sline_right[irow-1]
    ncolumn = int(ncolumns_str)
    nrow = int(nrow_str)
    log.info(f' - {table_name}: ({nrow},{ncolumn}) is_complex={is_complex}')

    line = f06_file.readline()
    i += 1
    col_list = []
    row_list = []
    data_list = []
    while '0COLUMN' in line:
        if 'NULL' in line:
            if debug:
                log.debug(f'found NULL line; {line.rstrip()}')
            line = f06_file.readline()
            i += 1
            continue

        # column header
        # 0COLUMNS       3 THRU       3 ARE NULL.
        #
        # valid case
        #    0           1        2         3  4          5
        # 0COLUMN        1      ROWS        1 THRU       10 --------------------------------------------------
        # 0COLUMN      100      ROWS        1 THRU       10
        sline = line[1:].strip().split()
        column = int(sline[1])
        unused_row0 = int(sline[3])
        unused_row1 = int(sline[5])
        #log.debug(line)

        line = f06_file.readline().rstrip()
        i += 1
        assert line.strip() == 'ROW', line

        line = f06_file.readline().rstrip()
        i += 1
        while ')' not in line:
            line = f06_file.readline().rstrip()
            i += 1
        assert ')' in line, line

        row_lines = [line]
        while ')' in line:
            line = f06_file.readline().rstrip()
            i += 1
            if ')' not in line:
                #print("****breaking on", line.strip())
                break
            row_lines.append(line)

        if is_complex:
            row_indexi, datai = _parse_complex_row_lines(row_lines)
        elif is_real:
            row_indexi, datai = _parse_real_row_lines(row_lines)
        else:  # pragma: no cover
            raise RuntimeError(is_complex)
        #print(column)
        ndatai = len(datai)
        col_indexi = np.ones(ndatai, dtype='int32') * column
        col_list.append(col_indexi)
        row_list.append(row_indexi)
        data_list.append(datai)
        # ROW
        #    1) -3.5846E+01,-1.3275E+02  -1.5510E+01, 2.3578E-01  -3.2339E+01,-4.9373E+00   6.8078E+01, 1.3428E+01   3.0262E+01, 2.4554E+01
        #    6) -3.5846E+01,-1.3275E+02  -1.5510E+01, 2.3578E-01  -3.2339E+01,-4.9373E+00   6.8078E+01, 1.3428E+01   3.0262E+01, 2.4554E+01

    cols = np.hstack(col_list)  # - 1
    rows = np.hstack(row_list)  # - 1
    data = np.hstack(data_list)
    #urows = np.unique(rows)
    #ucols = np.unique(cols)
    #scipy.sparse.coo_matrix

    dtype = 'float64'
    if is_complex:
        dtype = 'complex128'
    sparse_matrix = coo_matrix(
        (data, (rows-1, cols-1)),
        shape=(nrow, ncolumn), dtype=dtype)

    matrix = sparse_matrix
    if table_name in MATRICES_DENSE:
        matrix = sparse_matrix.toarray()
    #print(matrix)
    return table_name, matrix, line, i


def _parse_complex_row_lines(lines: list[str]) -> tuple[np.ndarray, np.ndarray]:
    """
    1) -3.5846E+01,-1.3275E+02  -1.5510E+01, 2.3578E-01  -3.2339E+01,-4.9373E+00   6.8078E+01, 1.3428E+01   3.0262E+01, 2.4554E+01
    6) -3.5846E+01,-1.3275E+02  -1.5510E+01, 2.3578E-01  -3.2339E+01,-4.9373E+00   6.8078E+01, 1.3428E+01   3.0262E+01, 2.4554E+01
    """
    #lines = [
        #'        1) -3.5846E+01,-1.3275E+02  -1.5510E+01, 2.3578E-01  -3.2339E+01,-4.9373E+00   6.8078E+01, 1.3428E+01   3.0262E+01, 2.4554E+01',
        #'        6)  1.5360E-04,-1.1042E-04  -4.7606E-04, 2.3069E-04   1.0359E-03,-1.5668E-04  -1.3075E-03, 7.8472E-04   2.3471E-04,-4.8359E-04',
    #]
    #lines = [
        #'        1) -3.5846E+01,-1.3275E+02',
        #'        6)  1.5360E-04,-1.1042E-04',
    #]

    row_index_list = []
    data_list = []
    for line in lines:
        line2 = line.replace('D', 'E')
        row_id_str, data_str = line2.split(')')

        # split based on double spaces, but we need a character that is valid
        pairs = data_str.replace('  ', '!').strip('!').split('!')
        #pairs = [line2[10:35], line2[35:61], line2[61:84], line2[84:110], line2[110:135]]
        row_i = int(row_id_str)
        for pair in pairs:
            if len(pair) == 0:
                break
            real_str, complex_str = pair.split(',')
            reali = float(real_str)
            complexi = float(complex_str)
            datai = complex(reali, complexi)
            data_list.append(datai)
            row_index_list.append(row_i)
            # print(f'  {row_i}: {datai}')
            row_i += 1
    row_index = np.array(row_index_list, dtype='int32')
    data = np.array(data_list, dtype='complex128')
    return row_index, data


def _parse_real_row_lines(lines: list[str]) -> tuple[np.ndarray, np.ndarray]:
    """
    1)    1.1010E+01  1.3762E+00 -4.2021E+00 -5.2526E-01
    """
    row_index_list = []
    data_list = []
    for line in lines:
        row_id_str, data_str = line.split(')')
        # pairs = [line[10:35], line[35:61], line[61:84], line[84:110], line[110:135]]
        reals_str = data_str.replace('D', 'E').split()
        reals = [float(val) for val in reals_str]
        nreals = len(reals)
        row_i = int(row_id_str)

        indexs = list(range(row_i, row_i+nreals))
        assert len(indexs) == nreals
        data_list.extend(reals)
        row_index_list.extend(indexs)
        #for pair in pairs:
            #if len(pair) == 0:
                #break
            #real_str, complex_str = pair.split(',')
            #reali = float(real_str)
            #complexi = float(complex_str)
            #datai = complex(reali, complexi)
            #data_list.append(datai)
            #row_index_list.append(row_i)
            #row_i += 1
    row_index = np.array(row_index_list, dtype='int32')
    data = np.array(data_list, dtype='float64')
    return row_index, data

def _read_table(f06_file: TextIO, line: str, i: int,
                log: SimpleLogger) -> tuple[str, np.ndarray, str, int]:
    """
    '0    TABLE   MKLIST                      LINES CONTAINING BINARY  ZERO HAVE BEEN DELETED.\n'
    ''
    ''
    '0RECORD NO.    0'
    '      1)         MKLI        ST  '
    '                                END OF       2 WORD RECORD.'
    '0RECORD NO.    1'
    '      1)  8.50000E-01 1.20000E+00 8.50000E-01 1.60000E+00 8.50000E-01 1.00000E-03 8.50000E-01 3.00000E-03 8.50000E-01 1.00000E-02'
    '     11)  8.50000E-01 3.00000E-02 8.50000E-01 1.00000E-01 8.50000E-01 2.00000E-01 8.50000E-01 4.00000E-01 8.50000E-01 8.00000E-01'
    '                                END OF      20 WORD RECORD.'
    '0RECORD NO.    2'
    '0END OF FILE'
    """
    table_name = line[1:].split()[1]
    records = []
    irecord_expected = 0
    while '0END OF FILE' not in line:
        while '0RECORD' not in line:
            line = f06_file.readline()
            i += 1
        irecord_str = line.split()[-1]
        irecord = int(irecord_str)
        assert irecord == irecord_expected, f'irecord={irecord} irecord_expected={irecord_expected}'
        irecord_expected += 1

        line = f06_file.readline()
        if '0END OF FILE' in line:
            break
        assert ') ' in line, line
        i += 1
        record_lines = [line]
        while ') ' in line:
            line = f06_file.readline()
            i += 1
            if ') ' in line:
                record_lines.append(line)
        # 'END OF       2 WORD RECORD.'
        records.append(record_lines)

    matrix = _parse_table_records(table_name, records, log)
    # MATRIX QHHA   3280 COLUMN X  40 ROW RECTANG  MATRIX.   (40, 3280)
     #MATRIX QHHA     63 COLUMN X   7 ROW RECTANG  MATRIX.   (7, 63)
    log.info(f' - {table_name}: {matrix.shape}')
    return table_name, matrix, line, i


def _parse_table_records(table_name: str, records: list[str], log: SimpleLogger) -> np.ndarray:
    #records = [
        #['      1)         MKLI        ST  \n'],
        #['      1)  8.50000E-01 1.20000E+00 8.50000E-01 1.60000E+00 8.50000E-01 1.00000E-03 8.50000E-01 3.00000E-03 8.50000E-01 1.00000E-02\n',
         #'     11)  8.50000E-01 3.00000E-02 8.50000E-01 1.00000E-01 8.50000E-01 2.00000E-01 8.50000E-01 4.00000E-01 8.50000E-01 8.00000E-01\n']]
    record1 = records[1]

    # breakup the data into index and data
    matrix_index = []
    matrix_data = []
    for line in record1:
        istart_str, data_str = line.split(') ')
        sline = data_str.strip().split()
        floats = [float(val) for val in sline]
        nfloats = len(floats)
        i0 = int(istart_str) - 1
        matrix_indexi = np.arange(i0, i0+nfloats)
        matrix_index.append(matrix_indexi)
        matrix_data.append(floats)

    matrix_indexi = np.hstack(matrix_index)
    data = np.hstack(matrix_data)
    ndata = len(data)
    if table_name in TABLES_2D:
        assert ndata % 2 == 0, ndata
        nrows = ndata // 2
        ncols = 2
        matrix = data.reshape((nrows, ncols))
    else:
        cols = np.zeros(len(matrix_data), dtype='int32')
        raise RuntimeError(table_name)
        #matrix = scipy.sparse.coo_matrix(
            #(data, matrix_indexi),
            #shape=(mrows, ncols), dtype='f')
    #log.debug(str(matrix))
    return matrix

def main():  # pragma: no cover
    import sys
    print(sys.argv)
    f06_filename = sys.argv[1]
    real_eigenvalues, tables, matrices = read_f06_matrices(
        f06_filename, log=None, nlines_max=1_000_000)
    for key, mat in matrices.items():
        print(f'{key}:')
        if 1:
            mat2 = mat.todense()
            for row in mat2:
                print(row.tolist())
        if 0:  # pragma: no cover
            for row, col, value in zip(mat.row, mat.col, mat.data):
                print(f'{row}, {col}, {value}')


if __name__ == '__main__':
    main()
