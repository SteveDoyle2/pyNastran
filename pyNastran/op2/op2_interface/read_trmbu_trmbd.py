from __future__ import annotations
from typing import TYPE_CHECKING
import numpy as np

from pyNastran.op2.result_objects.op2_results import TRMBD, TRMBU
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.op2.op2_interface.op2_reader import OP2Reader
    from pyNastran.op2.op2 import OP2

TRMBU_ELEMENT_TYPE_TO_STR: dict[int, str] = {
    300: 'CHEXA',
    301: 'CPENTA',
    302: 'CTETRA',
    303: 'CPYRAM',
    312: 'CTRAX3',
    313: 'CQUADX4',
    314: 'CTRAX6',
    315: 'CQUADX8',
    316: 'CPLSTN3',
    317: 'CPLSTN4',
    318: 'CPLSTN6',
    319: 'CPLSTN8',
    320: 'CPLSTS3',
    321: 'CPLSTS4',
    322: 'CPLSTS6',
    323: 'CPLSTS8',
    341: 'CTRIA3',
    342: 'CQUAD4',
    343: 'CTRIA6',
    344: 'CQUAD8',
    345: 'CTRIAR',
    346: 'CQUADR',
    347: 'CBAR',
    348: 'CBEAM',
    363: 'CROD',
}

TRMBD_ELEMENT_TYPE_TO_STR_NNODES: dict[int, tuple[str, int]] = {
    300: ('CHEXA', 8),
    301: ('CPENTA', 6),
    302: ('CTETRA', 4),
    303: ('CPYRAM', 5),
    312: ('CTRAX3', 3),
    313: ('CQUADX4', 4),
    314: ('CTRAX6', 3),
    315: ('CQUADX8', 4),
    316: ('CPLSTN3', 3),
    317: ('CPLSTN4', 4),
    318: ('CPLSTN6', 3),
    319: ('CPLSTN8', 4),
    320: ('CPLSTS3', 3),
    321: ('CPLSTS4', 4),
    322: ('CPLSTS6', 3),
    323: ('CPLSTS8', 4),
    341: ('CTRIA3', 3),
    342: ('CQUAD4', 4),
    343: ('CTRIA6', 3),
    344: ('CQUAD8', 4),
    345: ('CTRIAR', 3),
    346: ('CQUADR', 4),
    347: ('CBAR', 2),
    348: ('CBEAM', 2),
    363: ('CROD', 2),
}

TRMBU_STR_TO_ELEMENT_TYPE: dict[str, int] = {
    name: etype for etype, name in TRMBU_ELEMENT_TYPE_TO_STR.items()
}
TRMBD_STR_TO_ELEMENT_TYPE: dict[str, tuple[int, int]] = {
    name: (etype, nnodes) for etype, (name, nnodes) in TRMBD_ELEMENT_TYPE_TO_STR_NNODES.items()
}


def read_trmbu(op2_reader: OP2Reader) -> None:
    """
    Reads the TRMBU table

    Table of Euler Angles for transformation from material to basic coordinate system
    in the undeformed configuration

    Record - HEADER
    +------+---------+-------+---------------------------------+
    | Word | Name    | Type  | Description                     |
    +======+=========+=======+=================================+
    |  1   | NAME(2) | CHAR4 | Data block name                 |
    +------+---------+-------+---------------------------------+
    |  3   | WORD    | I     | No Def or Month, Year, One, One |
    +------+---------+-------+---------------------------------+

    Record IDENT
    +---------+------------+-------+---------------------------------------------------+
    | Word    | Name       | Type  | Description                                       |
    +=========+============+=======+===================================================+
    |  1      | ACODE      | I     | Device code + 10*Approach code = 60 + iand        |
    |         |            |       | (print, plot)                                     |
    +---------+------------+-------+---------------------------------------------------+
    |  2      | TCODE      | I     | Table code                                        |
    +---------+------------+-------+---------------------------------------------------+
    |  3      | ELTYPE(C)  | I     | Element type number                               |
    +---------+------------+-------+---------------------------------------------------+
    |  4      | SUBCASE    | I     | Subcase number                                    |
    +---------+------------+-------+---------------------------------------------------+
    | 5       | TIME       | RS    | Time Step                                         |
    +---------+------------+-------+---------------------------------------------------+
    | 6-9     | UNDEF(4)   | None  |                                                   |
    +---------+------------+-------+---------------------------------------------------+
    | 10      | NUMWDE     | I     | Number of words per entry in DATA record          |
    +---------+------------+-------+---------------------------------------------------+
    | 11-50   | UNDEF(40)  | None  |                                                   |
    +---------+------------+-------+---------------------------------------------------+
    | 51-82   | TITLE(32)  | CHAR4 | Title character string (TITLE)                    |
    +---------+------------+-------+---------------------------------------------------+
    | 83-114  | SUBTITL(32)| CHAR4 | Subtitle character string (SUBTITLE)              |
    +---------+------------+-------+---------------------------------------------------+
    | 115-146 | LABEL(32)  | CHAR4 | LABEL character string (LABEL)                    |
    +---------+------------+-------+---------------------------------------------------+

    Record DATA
    +------+------------+-------+---------------------------------------------------+
    | Word | Name       | Type  | Description                                       |
    +======+============+=======+===================================================+
    |  1   | EID        | I     | Element ID * 10 + device code                     |
    +------+------------+-------+---------------------------------------------------+
    |  3   | AX         | RS    | Euler angle X                                     |
    +------+------------+-------+---------------------------------------------------+
    |  3   | AY         | RS    | Euler angle Y                                     |
    +------+------------+-------+---------------------------------------------------+
    |  3   | AZ         | RS    | Euler angle Z                                     |
    +------+------------+-------+---------------------------------------------------+

    Record TRAILER
    +------+------------+-------+---------------------------------------------------+
    | Word | Name       | Type  | Description                                       |
    +======+============+=======+===================================================+
    |  1   | UNDEF(6)   | None  |                                                   |
    +------+------------+-------+---------------------------------------------------+
    """
    #trmbu
    op2: OP2 = op2_reader.op2
    factor = op2_reader.factor

    #is_geometry = op2.is_geometry
    unused_table_name = op2_reader._read_table_name(rewind=False)
    op2_reader.read_markers([-1])
    data = op2_reader._read_record()
    # print(op2_reader.show_data(data, types='ifsqd'))
    # 101, 466286, 15,      1, 1, 180, 0
    # 101, 466286, ncoords, 1, 1, 180, 0
    #if op2_reader.size == 4:
        #idtype = 'int32'
        #fdtype = 'float32'
    #else:
        #idtype = 'int64'
        #fdtype = 'float64'
    assert len(data) == 28 * factor, len(data)

    op2_reader.read_3_markers([-2, 1, 0])
    data = op2_reader._read_record() # CSTM
    # print(self.show_data(data, types='s'))
    # assert len(data) == 8 * factor, len(data)

    op2_reader.read_3_markers([-3, 1, 0])
    itable = -4

    read_record = op2_reader._read_record if op2.read_mode == 2 else op2_reader._skip_record
    blocks = []
    while 1:
        markers = op2_reader.get_nmarkers(1, rewind=True)
        if markers == [0]:
            break
        data = read_record()
        blocks.append(data)
        op2_reader.read_markers([itable, 1, 0])
        itable -= 1
    markers = op2_reader.get_nmarkers(1, rewind=False)

    if op2.read_mode == 1:
        return
    nblocks = len(blocks)

    assert(nblocks % 2 == 0)  # Should be even, first block is IDENT, second block is DATA

    # Collect unique sorted time steps per subcase so multiple element types
    # and multiple subcases map to the right time index.
    subcase_times_set: dict[int, set[float]] = {}
    for i in range(0, nblocks, 2):
        block0 = blocks[i]
        identifiers_int = np.frombuffer(block0, dtype=op2.idtype8)
        identifiers_float = np.frombuffer(block0, dtype=op2.fdtype8)
        isubcase = int(identifiers_int[3])
        time_step = float(identifiers_float[4])
        subcase_times_set.setdefault(isubcase, set()).add(time_step)

    subcase_times: dict[int, np.ndarray] = {}
    subcase_tmap: dict[int, dict[float, int]] = {}
    for isubcase, tset in subcase_times_set.items():
        tarr = np.array(sorted(tset), dtype=op2.fdtype8)
        subcase_times[isubcase] = tarr
        subcase_tmap[isubcase] = {float(t): idx for idx, t in enumerate(tarr)}

    trmbus = op2.op2_results.trmbu

    for i in range(0, nblocks, 2):
        block0 = blocks[i]
        identifiers_int = np.frombuffer(block0, dtype=op2.idtype8)
        identifiers_float = np.frombuffer(block0, dtype=op2.fdtype8)

        approach_code = int(identifiers_int[0])
        tCode = int(identifiers_int[1])
        element_type = int(identifiers_int[2])
        isubcase = int(identifiers_int[3])
        time_step = float(identifiers_float[4])

        tarr = subcase_times[isubcase]
        ntimes = len(tarr)
        itime = subcase_tmap[isubcase][time_step]

        op2.data_code = {}
        op2.subtable_name = ''
        op2.is_table_1 = True
        op2.is_table_2 = False
        int3 = element_type
        op2.element_type = element_type
        op2._set_approach_code(approach_code, tCode, int3, isubcase)
        #------------------------------------------------------------------------

        if isubcase not in trmbus:
            op2._read_title_helper(block0)
            trmbus[isubcase] = TRMBU(ntimes, **op2.data_code)
            trmbus[isubcase].time = tarr.copy()
        trmbu = trmbus[isubcase]

        eid_euler_data = blocks[i+1]
        int_data = np.frombuffer(eid_euler_data, dtype=op2.idtype8)
        float_data = np.frombuffer(eid_euler_data, dtype=op2.fdtype8)
        numwide = 4
        if element_type in TRMBU_ELEMENT_TYPE_TO_STR:
            element = TRMBU_ELEMENT_TYPE_TO_STR[element_type]
        else:
            op2.log.error(op2.code_information())
            raise NotImplementedError(f"Element type {element_type} is not implemented.\n")

        assert numwide == 4, numwide
        nelements = int_data.shape[0] // numwide  # element_id + 3 axis-angle components
        assert int_data.shape[0] % numwide == 0, 'failed eid+3 euler'
        int_data = int_data.reshape(nelements, numwide)
        float_data = float_data.reshape(nelements, numwide)

        eids = (int_data[:, 0] - op2.device_code) // 10
        eulers = float_data[:, 1:]

        if element not in trmbu.eulers:
            trmbu.eulers[element] = np.zeros([ntimes, nelements, 4], dtype=np.float64)

        trmbu.eulers[element][itime, :, 0] = eids
        trmbu.eulers[element][itime, :, 1:] = eulers
    return

def read_trmbd(op2_reader: OP2Reader) -> None:
    """
    Reads the TRMBD table

    Table of Euler Angles for transformation from material to basic coordinate system in the deformed configuration

    Record - HEADER
    +------+---------+-------+---------------------------------+
    | Word | Name    | Type  | Description                     |
    +======+=========+=======+=================================+
    |  1   | NAME(2) | CHAR4 | Data block name                 |
    +------+---------+-------+---------------------------------+
    |  3   | WORD    | I     | No Def or Month, Year, One, One |
    +------+---------+-------+---------------------------------+

    Record IDENT
    +------+------------+-------+---------------------------------------------------+
    | Word | Name       | Type  | Description                                       |
    +======+============+=======+===================================================+
    |  1   | ACODE(C)   | I     | Device code + 10*Approach code = 60 + iand        |
    |      |            |       | (print, plot)                                     |
    +------+------------+-------+---------------------------------------------------+
    |  2   | TCODE      | I     | Table code                                        |
    +------+------------+-------+---------------------------------------------------+
    |  3   | ELTYPE(C)  | I     | Element type number                               |
    +------+------------+-------+---------------------------------------------------+
    |  4   | SUBCASE    | I     | Subcase number                                    |
    +------+------------+-------+---------------------------------------------------+
    | TCODE,1 = 1       | Sort 1                                                    |
    +------+------------+-------+---------------------------------------------------+
    | ACODE,4 = 02      | Real eigenvalues                                          |
    +------+------------+-------+---------------------------------------------------+
    | 5    | UNDEF(5)   | None  |                                                   |
    +------+------------+-------+---------------------------------------------------+
    | ACODE,4 = 06      | Transient                                                 |
    +------+------------+-------+---------------------------------------------------+
    | 5    | TIME       | RS    | Current time step                                 |
    +------+------------+-------+---------------------------------------------------+
    | 6    | UNDEF(4)   | None  |                                                   |
    +------+------------+-------+---------------------------------------------------+
    | ACODE,4 = 10      | Nonlinear statics                                         |
    +------+------------+-------+---------------------------------------------------+
    | 5    | LFTSFQ     | RS    | Load step for SOL401 arc-length only              |
    +------+------------+-------+---------------------------------------------------+
    | 6    | TIME       | RS    | Time for SOL401 arc-length only                   |
    +------+------------+-------+---------------------------------------------------+
    | 7    | AL_TOTAL   | RS    | Accumulated arc-length for SOL401 arc-length only |
    +------+------------+-------+---------------------------------------------------+
    | 8    | UNDEF(2)   | None  |                                                   |
    +------+------------+-------+---------------------------------------------------+
    | End ACODE,4       |       |                                                   |
    +------+------------+-------+---------------------------------------------------+
    | TCODE,1 = 02      | Sort 2                                                    |
    +------+------------+-------+---------------------------------------------------+
    | End TCODE,1       |       |                                                   |
    +------+------------+-------+---------------------------------------------------+
    | 10   | NUMWDE     | I     | Number of words per entry in DATA record          |
    +------+------------+-------+---------------------------------------------------+
    | 11   | UNDEF(40)  | None  |                                                   |
    +------+------------+-------+---------------------------------------------------+
    | 51   | TITLE(32)  | CHAR4 | Title character string (TITLE)                    |
    +------+------------+-------+---------------------------------------------------+
    | 83   | SUBTITL(32)| CHAR4 | Subtitle character string (SUBTITLE)              |
    +------+------------+-------+---------------------------------------------------+
    | 115  | LABEL(32)  | CHAR4 | LABEL character string (LABEL)                    |
    +------+------------+-------+---------------------------------------------------+

    Record DATA
    +------+------------+-------+---------------------------------------------------+
    | Word | Name       | Type  | Description                                       |
    +======+============+=======+===================================================+
    |  1   | ELID       | I     | Element ID * 10 + device code                     |
    +------+------------+-------+---------------------------------------------------+
    |  2   | GRID       | I     | External grid ID                                  |
    +------+------------+-------+---------------------------------------------------+
    |  3   | AX         | RS    | Euler angle X                                     |
    +------+------------+-------+---------------------------------------------------+
    |  3   | AY         | RS    | Euler angle Y                                     |
    +------+------------+-------+---------------------------------------------------+
    |  3   | AZ         | RS    | Euler angle Z                                     |
    +------+------------+-------+---------------------------------------------------+
    | Words 2 thru 5 repeat for each end of corner grid point                       |
    | (for example, 8 grids for CHEXA, 6 grids for XPENTA, 2 grids for CBAR,        |
    | 4 grids for CQUADX4                                                           |
    +------+------------+-------+---------------------------------------------------+

    Record TRAILER
    +------+------------+-------+---------------------------------------------------+
    | Word | Name       | Type  | Description                                       |
    +======+============+=======+===================================================+
    |  1   | UNDEF(6)   | None  |                                                   |
    +------+------------+-------+---------------------------------------------------+
    """
    op2: OP2 = op2_reader.op2
    factor = op2_reader.factor
    #is_geometry = op2.is_geometry

    unused_table_name = op2_reader._read_table_name(rewind=False)
    op2_reader.read_markers([-1])
    data = op2_reader._read_record()
    #print(op2_reader.show_data(data, types='ifsqd'))
    # 101, 466286, 15,      1, 1, 180, 0
    # 101, 466286, ncoords, 1, 1, 180, 0
    header_int = np.frombuffer(data, dtype=op2.idtype8)
    #header_float = np.frombuffer(data, dtype=op2.fdtype8)
    ncoords = header_int[2]
    #print('data =', header_int)
    assert len(data) == 28 * factor, len(data)

    op2_reader.read_3_markers([-2, 1, 0])
    data = op2_reader._read_record() # CSTM
    #assert len(data) == 8 * factor, len(data)

    op2_reader.read_3_markers([-3, 1, 0])

    itable = -4

    blocks = []
    read_record = op2_reader._read_record if op2.read_mode == 2 else op2_reader._skip_record
    while 1:
        markers = op2_reader.get_nmarkers(1, rewind=True)
        if markers == [0]:
            break
        data = read_record()
        blocks.append(data)
        op2_reader.read_markers([itable, 1, 0])
        itable -= 1
    markers = op2_reader.get_nmarkers(1, rewind=False)

    if op2.read_mode == 1:
        return
    nblocks = len(blocks)

    # Should be even, first block is IDENT, second block is DATA
    assert(nblocks % 2 == 0)


    # Collect unique sorted time steps per subcase so multiple element types
    # and multiple subcases map to the right time index.
    subcase_times_set: dict[int, set[float]] = {}
    for i in range(0, nblocks, 2):
        block0 = blocks[i]
        identifiers_int = np.frombuffer(block0, dtype=op2.idtype8)
        identifiers_float = np.frombuffer(block0, dtype=op2.fdtype8)
        isubcase = int(identifiers_int[3])
        time_step = float(identifiers_float[4])
        subcase_times_set.setdefault(isubcase, set()).add(time_step)

    subcase_times: dict[int, np.ndarray] = {}
    subcase_tmap: dict[int, dict[float, int]] = {}
    for isubcase, tset in subcase_times_set.items():
        tarr = np.array(sorted(tset), dtype=op2.fdtype8)
        subcase_times[isubcase] = tarr
        subcase_tmap[isubcase] = {float(t): idx for idx, t in enumerate(tarr)}

    trmbds = op2.op2_results.trmbd

    for i in range(0, nblocks, 2):
        block0 = blocks[i]
        identifiers_int = np.frombuffer(block0, dtype=op2.idtype8)
        identifiers_float = np.frombuffer(block0, dtype=op2.fdtype8)

        approach_code = int(identifiers_int[0])
        tCode = int(identifiers_int[1])
        element_type = int(identifiers_int[2])
        isubcase = int(identifiers_int[3])
        time_step = float(identifiers_float[4])

        tarr = subcase_times[isubcase]
        ntimes = len(tarr)
        itime = subcase_tmap[isubcase][time_step]

        #------------------------------------------------------------------------
        # Read data

        op2.data_code = {}
        op2.subtable_name = ''
        op2.is_table_1 = True
        op2.is_table_2 = False
        int3 = element_type
        op2.element_type = element_type
        op2._set_approach_code(approach_code, tCode, int3, isubcase)

        if isubcase not in trmbds:
            op2._read_title_helper(block0)
            trmbds[isubcase] = TRMBD(**op2.data_code)
            trmbds[isubcase].time = tarr.copy()
        trmbd = trmbds[isubcase]
        #------------------------------------------------------------------------
        block1 = blocks[i+1]
        int_data = np.frombuffer(block1, dtype=op2.idtype8)
        float_data = np.frombuffer(block1, dtype=op2.fdtype8)

        if element_type in TRMBD_ELEMENT_TYPE_TO_STR_NNODES:
            element, nnodes = TRMBD_ELEMENT_TYPE_TO_STR_NNODES[element_type]
        else:
            op2.log.error(op2.code_information())
            raise NotImplementedError(f"Element type {element_type:d} is not implemented.\n")
        nelements, int_data, float_data = reshape_trmbd(
            element, nnodes, int_data, float_data)

        eids = (int_data[:, 0] - op2.device_code) // 10
        index = np.arange(1, 1+nnodes*4, 4)
        grids = int_data[:, index]
        eulers_x = float_data[:, index+1]
        eulers_y = float_data[:, index+2]
        eulers_z = float_data[:, index+3]

        if element not in trmbd.eulersx:
            trmbd.eulersx[element] = np.zeros([ntimes, nelements, eulers_x.shape[1]], dtype=np.float64)
            trmbd.eulersy[element] = np.zeros([ntimes, nelements, eulers_y.shape[1]], dtype=np.float64)
            trmbd.eulersz[element] = np.zeros([ntimes, nelements, eulers_z.shape[1]], dtype=np.float64)
        if element not in trmbd.nodes:
            nodes = np.empty([nelements, grids.shape[1] + 1], dtype='int32')
            nodes[:, 0] = eids
            nodes[:, 1:] = grids
            trmbd.nodes[element] = nodes

        trmbd.eulersx[element][itime, :, :] = eulers_x
        trmbd.eulersy[element][itime, :, :] = eulers_y
        trmbd.eulersz[element][itime, :, :] = eulers_z
    return

def reshape_trmbd(element_name: str, nnodes: int,
                  int_data: np.ndarray,
                  float_data: np.ndarray) -> tuple[int, np.ndarray, np.ndarray]:
    ndata_per_element = 1 + nnodes + 3 * nnodes  # 1+4*(nnnodes) = 1+4*2 = 9
    n_elements = int_data.shape[0] // ndata_per_element  # elid + 2 grid + 3*2 euler angles
    assert int_data.shape[0] % ndata_per_element == 0, f'{element_name}: nnodes={nnodes} int_data.shape={int_data.shape}'

    int_data = int_data.reshape(n_elements, ndata_per_element)
    float_data = float_data.reshape(n_elements, ndata_per_element)
    return n_elements, int_data, float_data
